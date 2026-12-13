"""Additional *local* FullWAVE checks of forward-port crossings.
Use Phase 3 orthogonal vector fields, a rotated TM fundamental and a
negative-control excitation. Strictly serial single-rank FDTD, no MPI.
"""
from common import *
import psutil,re,argparse,msvcrt
from postbeam import NR,read_field
from beam import launch,EXE,block
from functools import lru_cache
P3=EX/'RSoft_OPTICAL_VALIDATION_PHASE3'
sys.path.insert(0,str(P3/'scripts'))
sys.path.insert(0,str(RC/'04_mesh_convergence'))
from p0_run import design_for,native_tmn,optical_results
from convergence_runs import symbols

HOME=S/'fw_check'
DEST=NR/'planar_crossing'/'fullwave_file'
SOLVER=EXE.with_name('fullwave.exe')
FIELDS=Path(os.getenv('SP3D_ORTHO',str(S/'orthogonal_reference_fields')))
EXPECTED=jread(RC/'03_fullwave_angle_sweep/p1_config_lock.json')['input_fingerprint']['auxiliary_sha256']

def original():
    assert len(EXPECTED)==36
    if not all((FIELDS/f).exists() for f in EXPECTED):
        # Alternative: point SP3D_ORTHO at the preserved Phase 3 directory.
        raise FileNotFoundError('need original 36 vector components SP3D_ORTHO')
    assert all(sha(FIELDS/f)==h for f,h in EXPECTED.items())
    return {f:FIELDS/f for f in EXPECTED}

def sector(v,sx,sy):
    return .25*(v+sx*v[:,::-1]+sy*v[::-1]+sx*sy*v[::-1,::-1])

@lru_cache(maxsize=1)
def vector_sources():
    inputs=original(); combos=[]
    names=['ex','ey','ez','hx','hy','hz']
    dest=HOME/'inputs';dest.mkdir(exist_ok=True,parents=True)
    for first,stop,px,tag in [(0,2,1,'tm'),(2,6,-1,'odd')]:
        raw={}
        for k in names:
            raw[k]=np.array([read_field(inputs[f'mode_{k}.m{j:02d}'])[2] for j in range(first,stop)])
        pure=np.array([sector(f,px,1) for f in raw['ey']])
        Y=pure.reshape(len(pure),-1)
        eig,b=np.linalg.eigh(Y@Y.T)
        coeff=b[:,-1].real
        if (coeff@Y).max()<-(coeff@Y).min():coeff*=-1
        if px==1 and (coeff@Y).reshape(pure[0].shape)[96,96]<0:coeff*=-1
        residual={}; flds={}
        for k,(sx,sy) in zip(names,[(-px,-1),(px,1),(px,-1),(px,1),(-px,-1),(-px,1)]):
            a=np.tensordot(coeff,raw[k],(0,0));d=sector(a,sx,sy)
            residual[k]=np.linalg.norm(d-a)/np.linalg.norm(a)
            flds[k]=d
        flux=.5*np.sum((flds['ex']*flds['hy'].conj()-flds['ey']*flds['hx'].conj()).real)*.25**2
        assert .9<flux<1.1,(tag,flux)
        for k,d in flds.items():
            name=f'{tag}_{k}.m00'
            head=inputs[f'mode_{k}.m{first:02d}'].read_text().splitlines()[:4]
            arr=(d.imag if 'IMAG' in head[2] else d.real)/np.sqrt(flux)
            with (dest/name).open('w',encoding='ascii',newline='\n') as f:
                f.write('\n'.join(head)+'\n')
                np.savetxt(f,arr.T,fmt='%.12e')
            assert np.max(abs(read_field(dest/name)[2]-d/np.sqrt(flux)))<1e-12
            inputs[name]=dest/name
        combos.append(dict(label=tag,incident_family=list(range(first,stop)),Ey_x_parity=px,coefficients=coeff.tolist(),
              normalization_before=flux,parity_residual_relative=residual,normalized_flux=1.,
              dominant_Ey_amplitude=float(np.max(abs(flds['ey']))/np.sqrt(flux)),
              Ex_to_Ey_l2_ratio=np.linalg.norm(flds['ex'])/np.linalg.norm(flds['ey'])))
    jwrite(DEST/'sources.json',dict(derived_sources=combos,sha256={n:sha(f) for n,f in inputs.items()}))
    return inputs

def deck(angle,grid,pair=False,mode='tm',full=False,stop=150.,field_style='global',compact=False):
    src=design_for(float(angle),grid,pair)
    if full:
        src=src.replace(b'fdtd_bc_bottom = FDTD_BC_SYMMETRIC\n',b'')
        src=symbols(src,dict(boundary_min_y=-10))
    src=symbols(src,dict(fdtd_stop_time=stop))
    raw=src.decode('ascii')
    assert raw.count('launch_field 1')==1
    cond=dict(launch_pathway=1,launch_type='LAUNCH_FILE',launch_position_z=-14.,launch_file=f'{mode}_ey.m00')
    if mode=='wg':cond=dict(launch_pathway=1,launch_type='LAUNCH_WGMODE',launch_position_z=-14.)
    replace=block('launch_field 1',cond) if field_style in ('both','only_block') else ''
    raw=re.sub(r'launch_field 1\n.*?end launch_field\n',replace,raw,flags=re.S)
    if field_style!='only_block':
        raw='\n'.join(f'{k} = {v}' for k,v in cond.items())+'\n'+raw
    start=max(map(int,re.findall(r'^time_monitor (\d+)',raw,re.M)))
    for z in [-10.,10.]:
        for tag in ['tm','odd']:
            start+=1
            raw+='\n'+block(f'time_monitor {start}',{'profile_type':'PROF_INACTIVE','type':'TIMEMON_EXTENDED',
                  'timeaverage':2,'monitoroutputmask':1024,'phi':0,'overlap_type':1,'monitor_file':tag+'_ey.m00',
                  'begin.x':0,'begin.y':0,'begin.z':z,'begin.width':16,'begin.height':16})
    if compact:
        parts=re.split(r'(?m)(?=^time_monitor \d+\n)',raw)
        chosen=[9,19,20,11,12,31,32,49,50,61,62,63,64]
        out=[parts[0]]
        assert len(parts)==65
        for i,k in enumerate(chosen,3 if pair else 2):
            out.append(re.sub(r'^time_monitor \d+',f'time_monitor {i}',parts[k]))
        raw=''.join(out)
    return raw.encode('ascii')

def run_case(desc,ro=False):
    files=vector_sources()
    design=deck(**desc)
    ident=uid(dict(source_sha=sha(design),fields_sha=jread(DEST/'sources.json')['sha256'],exe_sha=sha(SOLVER)))
    path=HOME/ident[:18]
    tag=label(desc)
    for f in sorted(path.glob('attempt-*/execution.json'),reverse=True):
        r=jread(f)
        if not r['success']:continue
        assert all(sha(f.parent/k)==r['outputs'][k] for k in ('out.tmn','design.ind','log.txt'))
        assert r['design_sha256']==sha(design)==r['outputs']['design.ind']
        return f.parent
    if ro:return
    path.mkdir(parents=True,exist_ok=True)
    jwrite(path/'parameters.json',dict(key=ident,**desc))
    W=S/'queues'/'fw_checked';W.mkdir(exist_ok=True,parents=True)
    grid=desc['grid']
    # Historical memory interpolation with an extra reserve for other queues.
    need=(.18+.135*(.24/grid)**3)*(1.85 if desc.get('full') else 1.)
    while True:
        live=[p.info['name'].lower() for p in psutil.process_iter(['name']) if p.info['name']]
        cpu=psutil.cpu_percent(interval=.5);avail=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
        with (W/'resource.csv').open('a',newline='') as f:
            csv.writer(f).writerow([utc(),cpu,avail,disk,live.count('bsimw32.exe'),live.count('fullwave.exe'),need,tag])
        if (W/'stop').exists():raise SystemExit('fw queue stopped')
        if cpu<88 and avail>1.36+need and disk>10 and not (W/'pause').exists() and not {'fwmpirun.exe','fullwave.exe'}&set(live):break
        time.sleep(18)
    a=path/f'attempt-{time.time_ns()}'
    cpus=psutil.Process().cpu_affinity()
    print(utc(),tag,'launch',round(avail,3),flush=True)
    jwrite(W/'current.json',dict(utc=utc(),cfg=desc,name=tag,dir=a.relative_to(S).as_posix()))
    r=launch(a,design,timeout=10800,exe=SOLVER,threads=1,basis=None,expected=['out.tmn'],data=desc,
             affinity=cpus[28:30] if len(cpus)>=30 else cpus[-2:],auxiliary=files)
    print(utc(),tag,r['success'],r['elapsed_s'],r.get('rss_max'),r['missing'],r['rc'],flush=True)
    with (W/'journal.jsonl').open('a') as f:f.write(json.dumps([utc(),tag,r['success'],r['elapsed_s'],r['rc'],ident])+'\n')
    if not r['success']:raise RuntimeError((tag,r['errors'][:2]))
    return a

def label(d):
    return f"{d['angle']:g}_{d['grid']:.3f}_"+('pair' if d.get('pair') else 'control')+'_'+d.get('mode','tm')+('_full' if d.get('full') else '')+'_'+d.get('field_style','global')+('_compact' if d.get('compact') else '')

def assess(d):
    r=jread(d/'execution.json');desc=r['data'];v=native_tmn(d)
    tab=np.loadtxt(d/'out.tmn',skiprows=3)
    assert np.all(np.isfinite(tab)) and tab[-1,0]>=desc.get('stop',150)-.6 and len(v)==64
    note=(d/'log.txt').read_text(errors='replace')
    assert not any(x in note.lower() for x in ['error:','cannot open','file not found'])
    ct=re.search(r'FDTD Auto Time Step = ([\d.]+)',note)
    assert ct
    one=lambda j:v[j,1024][0]
    total=lambda k,n:sum(one(j) for j in range(k,k+n))
    tm=one(61);odd=one(62);p1=total(49,2);p6=total(49,6)
    out=dict(tag=label(desc),**desc,raw=d.relative_to(S).as_posix(),input_tm=tm,input_odd=odd,input_fund_pair=p1,input_six=p6,
        input_odd_fraction=odd/(tm+odd) if tm+odd>0 else None,fund_pair_fraction=p1/p6 if p6 else None,
        p2_tm=one(63),p2_odd=one(64),p2_fund_pair=total(31,2),p2_six=total(31,6),input_same_source=one(19),
        p2_default=one(11),p2_flux=v[12,128][0],input_flux=v[20,128][0],ct_um=tab[-1,0],cdt_um=float(ct[1]),samples=len(tab),
        elapsed_s=r['elapsed_s'],rss_max=r['rss_max'],design_sha256=r['design_sha256'],monitor_sha256=r['outputs']['out.tmn'])
    return v,out

def analyze(descs,run=False):
    stats=[];results=[];registered={}
    for j,desc in enumerate(descs):
        d=run_case(desc,not run)
        if not d:continue
        v,o=assess(d);stats.append(o)
        print(o['tag'],o['input_tm'],o['input_odd'],o['fund_pair_fraction'],o['input_same_source'],flush=True)
        cwrite(DEST/'attempts.csv',stats)
        (DEST/(label(desc)+'.ind')).write_bytes((d/'design.ind').read_bytes())
        key=tuple(sorted((k,s) for k,s in desc.items() if k!='pair'))
        if not desc['pair']:
            registered[key]=v,o
            continue
        if key not in registered:continue
        control,oc=registered[key]
        for target,Y,X in [('TM_overlap',[63],[61]),('fund_pair',[31,32],[49,50]),('six_relative',list(range(31,37)),list(range(49,55))),('launch_overlap',[11],[19]),('net_flux',[12],[20])]:
            mask=128 if target=='net_flux' else 1024
            def ratio(d,i):return sum(d[k,mask][i] for k in Y)/sum(d[k,mask][i] for k in X)
            def val(i):return -10*np.log10(ratio(v,i)/ratio(control,i))
            q=val(0)
            results.append(dict(tag=label(desc),**desc,observable=target,relative_db=q,tail_change_db=abs(q-val(2)),pair_transmission=ratio(v,0),
                  reference_transmission=ratio(control,0),raw_fund_pair_to_six_min=min(o['fund_pair_fraction'],oc['fund_pair_fraction']),
                  source_sha=o['monitor_sha256'],reference_sha=oc['monitor_sha256']))
        cwrite(DEST/'relative_through.csv',results)
    return stats,results
def plan(stage):
    base=dict(angle=90.,grid=.24,mode='tm',pair=False,full=False)
    cases=[base,dict(base,mode='odd')]
    if stage=='pilot':return cases
    cases.extend([dict(base,pair=True),dict(base,mode='wg'),dict(base,mode='wg',pair=True)])
    if stage=='first':return cases
    for g,angles,full in [(.24,[60.,40.],False),(.18,[90.,60.,40.],False),(.24,[90.],True),
                          (.15,[90.,60.,40.],False),(.12,[90.,60.,40.],False)]:
        for a in angles:
            cases.extend(dict(base,angle=a,grid=g,pair=pair,full=full) for pair in [False,True])
        if stage==str(g) and not full:return cases
    return cases
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage');p.add_argument('--run',action='store_true');a=p.parse_args()
    HOME.mkdir(exist_ok=True,parents=True)
    with (HOME/'lock').open('a+b') as f:
        if not f.tell():f.write(b'X');f.flush()
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        analyze(plan(a.stage),a.run)


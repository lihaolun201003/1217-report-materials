"""Paired local 3-D BPM screens and independent full-vector supermode probes.
The passive arm is also monitored with its index removed. No value from these
finite forward windows is substituted into the whole-route crosstalk matrix.
"""
from beam import *
from spatial import routes,BOARDS,measure,unpack,unit,angle
from scipy.spatial.transform import Rotation
from scipy.optimize import brentq
from functools import lru_cache
import argparse
X=ROOT/'10_crosstalk_validation'
FEM=Path(shutil.which('femsim') or EXE.with_name('femsim.exe'))
TW=S/'xt_native'

@lru_cache(maxsize=2)
def board(tag):return routes(BOARDS[tag])

def line(a,z):
    return np.array(a['p'])+z*np.array(a['t'])

def local_structure(tag,source,other,isp,iop,si,oi,center,armcenter,L,step=10.):
    def get(i,p,j):return measure(unpack(board(tag)[i-1]['parts'][p]))['analytic'][j]
    a=get(source,isp,si); b=get(other,iop,oi)
    # Incident arm is a straight. Transverse basis has x horizontal, y upward.
    assert a['radius_mm'] is None
    t=np.array(a['t']); ex=unit(np.cross([0.,0.,1.],t));ey=np.cross(t,ex)
    frame=np.array([ex,ey,t])
    src=np.array(center)
    s0=t@(src-a['p'])
    assert np.linalg.norm(line(a,s0)-src)<.000001
    assert L*.0005<=s0<=a['s1_mm']-a['s0_mm']-L*.0005
    if b['radius_mm'] is None:
        dist=np.dot(np.subtract(armcenter,b['p']),b['t'])
        def pos(s):return line(b,s)
    else:
        c=np.array(b['center']);axis=np.array(b['normal'])
        dist=b['radius_mm']*math.radians(angle(np.subtract(b['p'],c),np.subtract(armcenter,c)))
        def pos(s):
            return c+Rotation.from_rotvec(axis*s/b['radius_mm']).apply(b['p']-c)
    assert np.linalg.norm(pos(dist)-armcenter)<.000005
    ds=min(.0001,dist/2+1.e-10)
    d=unit(pos(dist+ds)-pos(dist-ds))
    direction=angle(t,d)
    s1=b['s1_mm']-b['s0_mm']
    pts=[]
    for z in np.linspace(-L/2,L/2,1+int(math.ceil(L/step)) if b['radius_mm'] else 2):
        k=brentq(lambda s:1000*t@(pos(s)-src)-z,0,s1,xtol=1.e-13)
        x,y,zz=1000.*frame@(pos(k)-src)
        assert abs(zz-z)<1e-6
        pts.append([x,y,z+L/2])
    segmax=max(math.dist(p,q) for p,q in zip(pts,pts[1:]))
    sag=0 if b['radius_mm'] is None else 1000*b['radius_mm']*(1-math.sqrt(1-(segmax/(2000*b['radius_mm']))**2))
    return dict(tag=tag,source=source,other=other,ipart=isp,jpart=iop,iprim=si,jprim=oi,
        center=src.tolist(),armcenter=list(armcenter),L=L,path=pts,frame=frame.tolist(),
        local_gap_um=1000*math.dist(center,armcenter),physical_directed_angle_deg=direction,
        active_axis_angle_deg=min(direction,180-direction),passive_path_reversed=bool(direction>90),sag_um=sag)

def cases():
    # Nearest points are read from verified event brackets, not rounded figure labels.
    rows={tag:cread(X/(tag+'_spatial_neighbours.csv')) for tag in ['Z1778','Z2177']}
    def evt(tag,i,j):
        ev=min((a for a in rows[tag] if int(a['route_a'])==i and int(a['route_b'])==j),key=lambda r:float(r['upper_um']))
        return json.loads(ev['pt_b_mm']),json.loads(ev['pt_a_mm'])
    g={}
    g['637_75']=local_structure('Z2177',637,75,3,0,0,2,*evt('Z2177',75,637),160)
    g['741_713']=local_structure('Z1778',741,713,1,2,4,1,*evt('Z1778',713,741),180)
    for a,b in [(178,391),(391,178)]:
        p=[44.5,17.14,.025];q=[44.5,17.13563485439135,.075]
        opt=(0,2,p,q) if a==178 else (2,0,q,p)
        g[f'{a}_{b}']=local_structure('Z1778',a,b,*opt[:2],2,2,*opt[2:],6750)
    return g

def design(case,h,dz,pad,active=True,order=0):
    pts=np.array(case['path'])
    def extent(x):return (math.floor(min(min(x),0)/h)-math.ceil(pad/h))*h,(math.ceil(max(max(x),0)/h)+math.ceil(pad/h))*h
    x0,x1=extent(pts[:,0]);y0,y1=extent(pts[:,1])
    deck=make([[case['L'],0,0]],dx=h,dz=dz,lead=0,order=order)
    deck=deck.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE').decode()
    for k,v in dict(boundary_min=x0,boundary_max=x1,boundary_min_y=y0,boundary_max_y=y1).items():
        deck=re.sub('^'+k+r' = .+$',k+' = '+str(v),deck,flags=re.MULTILINE)
    for n,(p,q) in enumerate(zip(pts,pts[1:]),2):
        props={end+'.'+coord:round(float(c),11) for end,pt in [('begin',p),('end',q)] for coord,c in zip('xyz',pt)}
        if not active:props['profile_type']='PROF_INACTIVE'
        deck+='\n'+block(f'segment {n}',props)
    deck+='pathway 2\n'+''.join(f'\t{i}\n' for i in range(2,len(pts)+1))+'end pathway\n'
    for i in range(3):
        deck+=block(f'monitor {8+i}',dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[i],monitor_tilt=1))
    return deck.encode('ascii')

def fullvector(dx,dy,h,pad,cores=2):
    xpad=abs(dx)/2+pad; ypad=abs(dy)/2+pad
    opt=dict(sim_tool='ST_FEMSIM',dimension=3,eim=0,structure='STRUCT_CHANNEL',
       profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,background_index=1.5,
       delta=.0065,width=7,height=7,alpha=0,background_alpha=0,grid_size=h,grid_size_y=h,
       boundary_min=-xpad,boundary_max=xpad,boundary_min_y=-ypad,boundary_max_y=ypad,
       vector=2,bc_type='BC_DIRICHLET',fem_nev=8,fem_nev_output=8)
    deck=attrs(opt)+'\n'
    for i,w in enumerate([-0.5,0.5] if cores==2 else [0.],1):
        deck+='\n'+seg(i,0,100,**{'begin.x':dx*w,'begin.y':dy*w,'end.x':dx*w,'end.y':dy*w})
    return deck.encode('ascii')

def execute_aux(name,deck,data,exe=EXE,args=(),expected=('out.fld','out.mon'),label='xt_native',retry=False,auxiliary=None):
    plan=dict(name=name,settings=data,solver=exe.name,solver_sha256=sha(exe),args=args,design_sha256=sha(deck),expected=expected)
    if exe==EXE:plan['basis']=[sha(BASIS/k) for k in BFILES]
    if auxiliary:plan['auxiliary']={k:sha(f) for k,f in auxiliary.items()}
    key=uid(plan)
    w=S/label/name/key[:16]
    for f in sorted(w.glob('attempt-*/execution.json'),reverse=True):
        m=jread(f)
        if m['success'] or not retry:
            assert all(sha(f.parent/k)==m['outputs'][k] for k in m['outputs'] if k in expected)
            return f.parent,m
    w.mkdir(exist_ok=True,parents=True)
    jwrite(w/'plan.json',plan)
    # All auxiliary runs are serial. Hold for CPU and RAM if needed.
    q=S/'queues'/label;q.mkdir(exist_ok=True,parents=True)
    t0=time.monotonic()
    while True:
        if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
        procs=[p for p in psutil.process_iter(['name']) if p.info['name'].lower() in ['bsimw32.exe','femsim.exe','fullwave.exe']]
        cpu=psutil.cpu_percent(interval=.4); mem=psutil.virtual_memory().available/2**30
        free=shutil.disk_usage(S).free/2**30
        with (q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,free,len(procs),name])
        if (q/'stop').exists():raise SystemExit('stop file')
        nominal=(14 if label in ('vertical_index','junction_native','fraction_probe','fixed_probe') else 13 if label in ['xyz','metric_test','xt_history','bpm_logic','builtin_test',  'xt_arc','joint_index','xt_turnpair','xt_1778','beat_control'] else 12 if label in ['lab','bpm_verified','xt_normal','xt_counter','bpm_low','bpm_align','facet','lab_checks'] else 10)
        # Optional workload handoff for long, single-thread panels only.
        # Keep extra RAM and CPU headroom when the global count exceeds 13.
        limit=q/'limit.txt'
        cap=min(15,int(limit.read_text(encoding='utf-8-sig'))) if limit.exists() and (exe==EXE or label=='fem_precision') else nominal
        admitted=len(procs)<cap and (len(procs)<13 or (cpu<89. and mem>1.68))
        if admitted and cpu<91 and mem>(max(1.55,1.33+float(data.get('reserve_GiB',0))) if label=='bpm_logic' else max(1.85,1.37+float(data.get('reserve_GiB',0))) if exe==FEM else 1.7 if label in ['lab','lab_checks'] else 1.45) and free>10 and not (q/'pause').exists():break
        time.sleep(12)
    p=w/f'attempt-{time.time_ns()}'
    jwrite(q/'current.json',dict(utc=utc(),name=name,started=p.name,wait_s=time.monotonic()-t0))
    cpus=psutil.Process().cpu_affinity()
    first={'beat_control':0,'lab_checks':6,'vertical_index':12,'junction_native':30,'fraction_probe':4,'fixed_probe':6, 'xt_1778':10,'xt_turnpair':2,'joint_index':4,'builtin_test':4,'xt_arc':8,'bpm_logic':8, 'xyz':16,'metric_test':18,'xt_history':18,'bpm_cross':22,'xt_native':20,'facet':20,'fem_control':24,'lab':24,'bpm_verified':26,'bpm_low':26,'xt_normal':30,'xt_counter':30}.get(label,26)
    affinity=cpus[first:first+2] if len(cpus)>=first+2 else cpus[:2]
    m=launch(p,deck,list(args),timeout=(21600 if label in ['lab','xyz','metric_test','xt_history','bpm_logic','builtin_test', 'xt_arc','joint_index','xt_turnpair','xt_1778','beat_control'] else 5400),exe=exe,threads=1,basis=BASIS if exe==EXE else None,expected=expected,data=data,affinity=affinity,auxiliary=auxiliary)
    with (q/'journal.jsonl').open('a') as f:f.write(json.dumps([utc(),name,m['success'],m['rc'],m['elapsed_s'],p.relative_to(S).as_posix()])+'\n')
    print(utc(),name,m['success'],m['rc'],m['elapsed_s'],m['missing'],flush=True)
    return p,m

def run_xt(test=False):
    g=cases()
    jwrite(X/'local_probes.json',g)
    for h,dz,pad,order,names in [(.35,.5,21,0,['637_75','741_713','178_391','391_178']),
                (.25,.25,24,0,['637_75','741_713']),(.25,.5,24,0,['178_391','391_178']),
                (.25,.25,24,1,['637_75','741_713']),(.25,.5,28,0,['178_391'])]:
        for name in names:
            for active in (True,False):
                deck=design(g[name],h,dz,pad,active,order)
                info=dict(case=name,dx=h,dz=dz,pad=pad,pade=order,active=active)
                d,m=execute_aux(f'bp_{name}',deck,info,args=[f'monitor_step_size={dz}'])
                if m['success']:
                    f=np.loadtxt(d/'out.mon',skiprows=5)
                    assert f.shape[1]==11 and np.isfinite(f).all() and abs(f[-1,0]-g[name]['L'])<.01
                elif test:return
            if test:return

def run_fem():
    dxy=cases()['178_391']['path'][0][:2]
    for name,dx,dy,h,pad,n in [('single',0.,0.,.35,21.,1),('178_391',*dxy,.5,18.,2),('178_391',*dxy,.35,21.,2),
            ('977_981',85.,0.,.5,18.,2),('977_981',85.,0.,.35,21.,2),('single',0.,0.,.25,24.,1),
            ('178_391',*dxy,.25,24.,2)]:
        inp=dict(dx=dx,dy=dy,grid=h,pad=pad,cores=n)
        d,m=execute_aux('fem_'+name,fullvector(dx,dy,h,pad,n),inp,exe=FEM,expected=['out.nef','out_ex.m00','out_ey.m00'])
        if (d/'out.nef').exists():
            print(np.loadtxt(d/'out.nef',ndmin=2)[:4,:3].tolist(),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['inspect','test','fem','beam','all'])
    a=p.parse_args()
    if a.mode=='inspect':
        for k,d in cases().items():print(k,d['physical_directed_angle_deg'],d['path'][0],d['path'][-1],d['sag_um'])
    if a.mode in ['test','beam','all']:run_xt(a.mode=='test')
    if a.mode in ['fem','all']:run_fem()


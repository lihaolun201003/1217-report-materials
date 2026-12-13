"""Change a single bend normal while retaining span and curvature magnitude.
Post-pose displacement is computed for every point; these are mechanism
probes, never alternative routes. Input is the *complete* sequence.
"""
from plane_basis import BASE as PLANE_DIR,select,angles
from study_jobs import *
from postbeam import compare,valid_success,read_monitor
import native_queue as nq
from scipy.linalg import expm
from sem_routes import CONFIGS as SC, Solver
from sem_check import guard
import gc
INPUTS=[('Z2177',637),('Z1778',741),('Z2177',139),('Z2177',697),('Z2177',897),('Z1778',593)]
DIR=PLANE_DIR/'orientation'
LABEL='plane_change'
CONTROL=S/'queues'/LABEL
NATIVE=[(637,'aligned'),*( (i,'p90') for _,i in INPUTS ),(637,'m90'),(741,'m90')]
CHECK=[(637,'aligned'),(637,'p90'),(741,'p90'),(139,'p90')]
def pose(seq):
    B=np.eye(4)
    for l,x,y in seq:
        A=np.array([[0.,0.,x,0.],[0.,0.,y,0.],[-x,-y,0.,1.],[0.,0.,0.,0.]])
        B=B@expm(A*l)
    assert np.max(abs(B[:3,:3].T@B[:3,:3]-np.eye(3)))<1.e-10
    return B
def designs():
    centres=jread(G/'centerlines.json')
    places={(r['board'],int(r['route_id'])):r['id'] for r in cread(G/'occurrences.csv')}
    marks={h:(g,j) for h,g,j in select(centres)}
    plans=[];decks=[];items=[]
    for tag,i in INPUTS:
        h=places[tag,i];r=centres[h];grp,j=marks[h]
        a=r['sequence'];p=pose(a)
        last,now,diff=angles(a,j)
        l,x,y=a[j];k=math.hypot(x,y)
        for phi in [*range(-180,180,15),-float(diff)]:
            code='aligned' if type(phi)==float else ('p' if phi>=0 else 'm')+str(abs(phi))
            t=math.radians(phi)
            b=[list(w) for w in a]
            b[j]=[l,x*math.cos(t)-y*math.sin(t),x*math.sin(t)+y*math.cos(t)]
            if phi==0:b=[list(w) for w in a]
            assert abs(k-math.hypot(*b[j][1:]))<1.e-18
            q=pose(b)
            _,_,rotation=angles(b,j)
            d=np.linalg.norm(q[:3,3]-p[:3,3])
            tangent=np.degrees(np.arctan2(np.linalg.norm(np.cross(p[:3,2],q[:3,2])),p[:3,2]@q[:3,2]))
            if phi==0:assert d<1.e-8 and tangent<1.e-8
            else:assert d>.1 or tangent>.0001
            name='plane_'+str(i)+'_'+code
            info=dict(name=name,id=h,board=tag,route_id=i,code=code,family=grp,arc_index=j,initial_rotation_deg=diff,
                  applied_deg=phi,final_rotation_deg=rotation,angle_deg=math.degrees(k*l),radius_mm=.001/k,
                  length_mm=sum(x[0] for x in b)*.001,exit_departure_um=d,exit_tangent_error_deg=tangent,
                  matched_pose=phi==0,sequence_sha256=uid(b))
            items.append(info)
            for level in ['h28w','s28w']+(['h32w'] if code in ('p0','aligned','m90','p90','m180') else []):
                plans.append(dict(meta=info,level=level,seq=b))
            for cfg,picks in [('M',NATIVE),('F',CHECK)]:
                if (i,code) in picks:decks.append(job(name,b,'turn'+cfg,options=CONFIGS[cfg],kind='plane_change'))
    assert len(items)==150 and len(plans)==330 and len(decks)==13
    p=DIR/'protocol.json'
    comparisons=dict(method='Rotate only curvature vector of indicated arc in the transported frame. Fixed length and angle, poses not fixed.',
        inputs=INPUTS,origin='Post hoc. Real entrance orientation and some nominal losses already known.',
        metadata=uid(items),algorithms=[sha(Path(__file__).with_name(z)) for z in ['sem.py','sem_forward.py']],
        variations=uid(plans),native=uid(decks),jobs=[dict(name=q['name'],t=q['tier'],sha=sha(q['design'].encode())) for q in decks])
    comparisons=json.loads(json.dumps(comparisons))
    if p.is_file():assert jread(p)['spec']==comparisons
    else:
        assert not any((S/LABEL).glob('*/*/*/attempt-*/execution.json'))
        jwrite(p,dict(utc=utc(),spec=comparisons));cwrite(DIR/'geometry.csv',items)
    print(utc(),len(plans),len(decks),round(sum(w['settings']['length_um']/w['settings']['dz'] for w in decks)*1e-6,4),'M eq',flush=True)
    return plans,decks
def sem_panel(tasks):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    w=S/'spectral'/'plane_variations';w.mkdir(exist_ok=True,parents=True)
    queue=S/'queues'/'sem_orientation';queue.mkdir(exist_ok=True,parents=True)
    jwrite(queue/'plan.json',[dict(name=r['meta']['name'],level=r['level']) for r in tasks])
    crc=sha(DIR/'protocol.json')
    allrows=[]
    for level in ['h28w','s28w','h32w']:
        levelrows=[]
        q=None
        for r in tasks:
            if r['level']!=level:continue
            u=r['meta'];name=u['name']
            dst=w/(level+'_'+name+'.json')
            if not dst.exists():
                while True:
                    guard()
                    a=psutil.virtual_memory().available/2**30;b=psutil.cpu_percent(.18);space=shutil.disk_usage(S).free/2**30
                    with (queue/'resource.csv').open('a',newline='') as f:
                        csv.writer(f).writerow([utc(),b,a,space,0 if q is None else len(q.events),len(allrows),len(tasks)])
                    if (queue/'stop').exists():raise InterruptedError
                    required=(1.9 if level=='h32w' else 1.79) if q is None else 1.44
                    if b<(88 if q is None else 93) and a>=required and not (queue/'pause').exists():break
                    time.sleep(14.)
                if q is None:q=Solver(SC[level],cache=True,save_min=1)
                t=q.run(r['seq'])
                assert t['maximum_step_gain']<1.e-7 and t['ref_fund']>.997
                assert abs(t['length_um']*.001-u['length_mm'])<1.e-9
                jwrite(dst,dict(meta=u,level=level,protocol=crc,result=t))
            z=jread(dst);assert z['protocol']==crc and z['meta']==u and z['level']==level
            row=dict(**u,level=level,**{k:z['result'][k] for k in ['fund_db','guided_db','window_db','end_x','end_y','ref_fund','maximum_step_gain']})
            allrows.append(row)
            if len(allrows)%5==0:
                jwrite(queue/'checkpoint.json',dict(utc=utc(),total=len(tasks),completed=len(allrows),active=[name] if len(allrows)<len(tasks) else [],failed=[]))
                if len(allrows)%25==0:print(utc(),level,len(allrows),name,flush=True)
        del q;gc.collect()
        cwrite(DIR/'independent.csv',allrows)
def checkfile(tier,name,study):
    root=S/(LABEL if study else 'beam_mode')
    hit=[p for p in (root/name/tier).glob('*/success.json') if name!='A' or jread(p.parent/'input.json')['settings']['length_um']>=75000]
    if not hit:return None
    p,=hit;return valid_success(p)
def inspect(decks,strict):
    docs={r['name']:r for r in cread(DIR/'geometry.csv')}
    rows=[]
    for q in decks:
        name=q['name'];t=q['tier'][-1];meta=docs[name]
        src=checkfile(t,meta['id'],False)
        alt=checkfile(q['tier'],name,True)
        if not alt:continue
        sa,sd,sm=src;aa,ad,am=alt;ra,rd,rm=checkfile(t,'A',False)
        assert uid(aa['sequence'])==meta['sequence_sha256'] and aa['settings']==sa['settings']==q['settings']
        assert am['start_utc']>jread(DIR/'protocol.json')['utc']
        assert sm['basis_sha256']==am['basis_sha256']==rm['basis_sha256']
        assert sm['solver_sha256']==am['solver_sha256']==rm['solver_sha256']
        L=aa['settings']['length_um'];dz=aa['settings']['dz']
        a,b=[compare(d,rd,100,L,dz) for d in (sd,ad)]
        obs=dict(**meta,tier=t,monitor_sha=am['outputs']['out.mon'],reference_sha=rm['outputs']['out.mon'],nominal_sha=sm['outputs']['out.mon'],
             design_sha=am['design_sha256'],field_sha=am['outputs']['out.fld'],path=ad.relative_to(S).as_posix())
        (DIR/(name+'_'+t+'.ind')).write_bytes((ad/'design.ind').read_bytes())
        for sc in ['fund','guided','window']:
            f=sc+'_db';obs['nominal_'+f]=a[f];obs['rotated_'+f]=b[f];obs['change_'+f]=b[f]-a[f]
        obs.update(launch=b['input_fund'],excess=b['max_power_excess'],monitor_span_db=b['monitor_shift_fund_db'])
        print(name,t,round(obs['change_fund_db'],6),round(obs['change_guided_db'],6))
        rows.append(obs)
        read_monitor.cache_clear()
    if strict:
        assert len(rows)==len(decks)
        cwrite(DIR/'native.csv',rows)
    return rows
def summary(strict):
    x=cread(DIR/'independent.csv')
    by={(r['level'],r['name']):r for r in x}
    assert len(x)==len(by)==330
    from sem_analysis import read_level
    out=[]
    for t in ['h28w','s28w','h32w']:
        if t!='h32w':q={r['id']:r for r in read_level(t,'parts')}
        for board,i in INPUTS:
            r=[a for a in x if a['level']==t and a['board']==board and int(a['route_id'])==i]
            base,=[a for a in r if a['code']=='p0']
            if t!='h32w':assert abs(float(q[base['id']]['fund_db'])-float(base['fund_db']))<1.e-7
            for sc in ['fund','guided']:
                get=lambda u:float(u[sc+'_db'])
                a=min(r,key=get);b=max(r,key=get);j=next(y for y in r if y['code']=='aligned')
                out.append(dict(level=t,board=board,route_id=i,n=len(r),scope=sc,observed_db=get(base),
                   aligned_db=get(j),align_change_db=get(j)-get(base),range_db=get(b)-get(a),argmin=a['code'],argmax=b['code'],
                   min_db=get(a),max_db=get(b)))
                if t=='h28w' and sc=='fund':print(board,i,'spread',round(get(b)-get(a),6),'aligned',round(get(j)-get(base),6))
    cwrite(DIR/'summary.csv',out)
    if strict:
        comp=[]
        for obs in cread(DIR/'native.csv'):
            name=obs['name'];k=obs['route_id']
            for sc in ['fund','guided']:
                y=float(obs['change_'+sc+'_db'])
                rec=dict(name=name,id=k,scope=sc,grid=obs['tier'],change_db=y)
                for t in ('s28w','h28w','h32w'):
                    z=float(by[t,name][sc+'_db'])-float(by[t,'plane_'+str(k)+'_p0'][sc+'_db'])
                    rec[t+'_db']=z;rec[t+'_minus_BPM_db']=z-y
                comp.append(rec)
        assert len(comp)==26
        cwrite(DIR/'changes.csv',comp)
if __name__=='__main__':
    tasks,design=designs()
    if '--sem' in sys.argv:sem_panel(tasks)
    if '--native' in sys.argv:
        nq.NROOT=S/LABEL;CONTROL.mkdir(exist_ok=True,parents=True)
        if not (CONTROL/'limit.txt').exists():(CONTROL/'limit.txt').write_text('1')
        with (CONTROL/'lock').open('a+b') as f:
            if not f.tell():f.write(b'X');f.flush()
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            nq.run(design,LABEL,15)
    if '--final' in sys.argv or '--check' in sys.argv:inspect(design,'--final' in sys.argv)
    if '--final' in sys.argv or '--sem' in sys.argv:summary('--final' in sys.argv)


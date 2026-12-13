"""Constant-height planar turn between two conventional vertical S transitions.

Additional feasible D/E/F triplets from the *initial* controlled E/F panel.
The intermediate plateau is a physical 50-um level. No elevated plateau
is invented when a pair cannot fit. Sweep D values are never used to fit E/F.
"""
from common import *
from sweep import SW,measure,unit,devices
from postbeam import NR
from collections import Counter,defaultdict
import argparse
def point(key,c):
    h=c['height'];theta=c['theta'];r=c['R'];t=c['stats']
    assert h>0 and h%50==0 and c['family']=='F'
    # Split into 50 um steps, nearest to half, smaller rise first.
    z1=(h//100)*.05;z2=h*.001-z1
    a=math.radians(theta/2)
    leg=(t['end_mm'][0]-2*r*math.sin(a))/(2*math.cos(a))
    dx=[math.sqrt(4*r*z-z*z) for z in [z1,z2]]
    slack=np.subtract(leg,dx)
    status='one_pitch_only' if h<100 else ('insufficient_straight' if min(slack)<-1.e-10 else 'feasible')
    data=dict(id=key[:-1]+'D',pair=c['pair'],height=h,theta=theta,R=r,status=status,h1_um=z1*1000.,h2_um=z2*1000.,
              available_leg_mm=leg,required_1_mm=dx[0],required_2_mm=dx[1],margin_mm=min(slack))
    if status!='feasible':return data,{}
    start=np.zeros(3);pieces=[]
    u=np.array(t['t_in']);v=np.array(t['t_out'])
    def line(w,d):
        nonlocal start
        if d<1.e-9:return
        q=start+w*d
        pieces.append(dict(kind='line3',start=start.tolist(),end=q.tolist()))
        start=q
    def arc(w,q,k):
        nonlocal start
        a=math.atan2(np.linalg.norm(np.cross(w,q)),w@q)
        center=start+r*unit(q-w*(w@q));end=start+r*math.tan(a/2)*(w+q)
        pieces.append(dict(kind=k,start=start.tolist(),end=end.tolist(),center=center.tolist(),
                           radius_mm=r,sweep_rad=a,axis=unit(np.cross(w,q)).tolist()))
        start=end
    def rise(w,z):
        c=1-z/(2*r);q=w*c+np.array([0.,0.,math.sqrt(1-c*c)])
        arc(w,q,'vertical_arc');arc(q,w,'vertical_arc')
    # Compare two genuine placements for the available straight lengths.
    # Outer slack keeps the transitions contiguous to the central turn.
    # Symmetric slack splits each of those two free lengths into halves.
    result={}
    for frac,suf in [(1.,'D'),(.5,'Dhalf')]:
        start=np.zeros(3);pieces=[]
        line(u,slack[0]*frac);rise(u,z1);line(u,slack[0]*(1-frac))
        arc(u,v,'planar_arc')
        line(v,slack[1]*(1-frac));rise(v,z2);line(v,slack[1]*frac)
        m=measure(pieces);s=m['stats']
        gap=max(math.dist(s[k],t[k]) for k in ('start_mm','end_mm'))
        tg=max(math.dist(s[k],t[k]) for k in ('t_in','t_out'))
        assert gap<1.e-8 and tg<1.e-10 and abs(s['travel_um']-h)<1.e-6
        assert s['n_arcs']==5 and abs(s['r_min_mm']-r)<1.e-9
        data.update(endpoint_error_mm=max(gap,data.get('endpoint_error_mm',0)),tangent_error=max(tg,data.get('tangent_error',0)),
                    length_mm=s['length_mm'],n_arcs=s['n_arcs'],max_slope=s['max_abs_slope'])
        result[key[:-1]+suf]=dict(pair=c['pair'],placement=suf,**m)
    assert np.ptp([m['stats']['length_mm'] for m in result.values()])<1.e-8
    return data,result
def make():
    orig=jread(SW/'initial.json')
    rows=[];cases={}
    for key,c in orig.items():
        if c['family']!='F' or c['height']<=0 or c['run_mm']!=2. or c['peak_to_through_angle_ratio']!=4.:continue
        row,out=point(key,c)
        rows.append(row);cases.update(out)
    print(Counter(r['status'] for r in rows),'structures',len(cases),flush=True)
    cwrite(SW/'D_feasibility.csv',rows);jwrite(SW/'controlled_D.json',cases,None)
    return cases
def jobs(cases):
    from study_jobs import sequence_batch,job
    chosen={r['name'][:-1] for r in sequence_batch('sweepF') if not r['ref']}
    tasks=[]
    for key,c in cases.items():
        pair='s'+c['pair']
        fine=pair in chosen
        # The sensitivity of the placement is fully tested with the two
        # independent solvers, plus native runs for the fine-panel triplets.
        if c['placement']=='D' or fine:tasks.append(job(key,c['sequence'],'M',kind='controlled_D'))
    for key,c in cases.items():
        if ('s'+c['pair']) in chosen:tasks.append(job(key,c['sequence'],'F',kind='controlled_D'))
    # Four E controls with the same theta,height and R have modified entry stubs
    # because the F arm slope changes. Complete their F counterparts as well.
    other={r['name'] for r in sequence_batch('sweepF') if not r['ref']}
    for key,row in devices().items():
        if key[:-1] in chosen and key not in other:
            assert key.endswith('F') and row['stats']['length_mm']<70
            tasks.append(job(key,row['sequence'],'sweepF',kind='sweep_check'))
    return tasks
def independent(cases,labels):
    from sem_check import CONFIGS,Solver,encode,guard
    from sem import CACHE
    targets=dict(devices(),**cases)
    for label in labels:
        cfg=CONFIGS[label]
        assert jread(CACHE/'controls'/(label+'.json'))['identity']==encode(cfg)
        guard();solver=Solver(cfg,cache=True,save_min=1)
        output=[];t0=time.monotonic()
        for k,d in targets.items():
            guard()
            identifier=uid([d['sequence'],encode(cfg)])
            f=CACHE/'controlled'/label/(identifier[:24]+'.json')
            if not f.exists():
                a=solver.run(d['sequence'],detail=False)
                jwrite(f,dict(id=identifier,info=a,when=utc()),None)
            a=jread(f);assert a['id']==identifier
            v=a['info']
            assert v['maximum_step_gain']<1.e-7 and abs(v['length_um']-1000*d['stats']['length_mm'])<1.e-5
            output.append(dict(id=k,pair=d['pair'],family=k[13:],model=label,fund_db=v['fund_db'],
                 guided_db=v['guided_db'],length_mm=d['stats']['length_mm'],identity=identifier,sample_sha=sha(f)))
            if len(output)%25==0:print(utc(),label,len(output),'/',len(targets),round(time.monotonic()-t0,1),flush=True)
        cwrite(SW/('coherent_'+label+'.csv'),output)
        del solver
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--make',action='store_true')
    p.add_argument('--run',action='store_true')
    p.add_argument('--independent',nargs='+')
    a=p.parse_args()
    cases=make() if a.make else jread(SW/'controlled_D.json')
    tasks=jobs(cases)
    print('native',Counter(v['tier'] for v in tasks),sum(r['settings']['length_um']/r['settings']['dz'] for r in tasks),flush=True)
    if a.independent:independent(cases,a.independent)
    if a.run:
        from native_controls import serial
        serial(tasks,'controlled_D',slot=12,solver_cap=12)


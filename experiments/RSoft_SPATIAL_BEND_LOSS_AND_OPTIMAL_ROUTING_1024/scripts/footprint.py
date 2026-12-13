"""Change the number of vertical arcs without changing the end poses.
F3 has no vertical overshoot in tangent angle. F5 has two short return
arcs leading to the same *type* of central constant pitch turn. Each
elevation is solved separately. Nothing here replaces a complete route.
"""
from common import *
from sweep import SW,design
from spatial import measure,unit
from scipy.optimize import brentq
from itertools import product
from collections import Counter
from math import cos,sin,tan,acos,radians
from sem_routes import Solver,CONFIGS as SC
from sem_check import guard
import gc,psutil
DIR=SW/'footprint'
LABEL='footprint'
CONTROL=S/'queues'/LABEL
QUEUE=S/'queues'/'sem_footprint'
R=15.;T=[3.75,5.,7.5,10.,15.,30.,60.,90.];H=[100,300,450];D=[4.,8.,15.]
def basis(theta):
    t=radians(theta)/2
    return np.array([cos(t),-sin(t),0.]),np.array([cos(t),sin(t),0.])
def flight(theta,h,d1,d2,k,rc=R):
    """Distances d1,d2 from the intersection of the two horizontal tangents (mm)."""
    a,b=basis(theta)
    def dz(x):
        return 2*R*(1+(1-2*cos((k-1)*x))/cos(x))+(d1+d2)*tan(x)
    hi=math.atan(.20)/k
    if dz(hi)<abs(h)*.001:return None,'slope'
    y=math.copysign(brentq(lambda v:dz(v)-abs(h)*.001,0.,hi,xtol=5.e-15),h)
    def lift(t,x):return t*cos(x)+[0.,0.,sin(x)]
    u,v=lift(a,y),lift(b,y)
    turn=acos(min(1,max(-1,u@v)))
    def straight(d):return (d-R*abs(2*sin(k*y)-sin(y)))/cos(y)-rc*tan(turn/2)
    l1,l2=straight(d1),straight(d2)
    if min(l1,l2)<1.e-6:return None,'leg'
    p=np.zeros(3);items=[]
    def arc(t,w,kind='vertical_arc'):
        nonlocal p
        r=math.atan2(np.linalg.norm(np.cross(t,w)),t@w)
        radius=rc if kind=='tilted_arc' else R
        c=p+radius*unit(w-(t@w)*t)
        q=p+radius*tan(.5*r)*(t+w)
        items.append(dict(start=p.tolist(),end=q.tolist(),center=c.tolist(),radius_mm=radius,
                         sweep_rad=r,axis=unit(np.cross(t,w)).tolist(),kind=kind))
        p=q
    def line(t,L):
        nonlocal p
        q=p+t*L
        items.append(dict(start=p.tolist(),end=q.tolist(),kind='line3'));p=q
    if k==1:arc(a,u)
    else:arc(a,lift(a,k*y));arc(lift(a,k*y),u)
    z=p[2]
    line(u,l1);arc(u,v,'tilted_arc');line(v,l2)
    central=1000*abs(p[2]-z)
    if k==1:arc(v,b)
    else:arc(v,lift(b,k*y));arc(lift(b,k*y),b)
    m=measure(items)
    err=math.dist(p,d1*a+d2*b+[0.,0.,h*.001])
    assert err<1.e-8 and abs(m['stats']['travel_um']-abs(h))<1.e-5,(err,p,theta,h,y,d1,d2,m['stats']['travel_um'])
    assert abs(m['stats']['theta_xy_net_deg']-theta)<1.e-7
    return dict(k=k,run1_mm=l1,run2_mm=l2,mid_slope=tan(y),central_dz_um=central,
           meets_central_rule=bool(abs(tan(y))>=.0005-1.e-7 and central>=max(50,.25*abs(h))-.0001),**m),'ok'
def recover():
    rows=[]
    for h,r in jread(ROOT/'01_geometry_extraction/centerlines.json').items():
        a=r['stats'];theta=a['theta_xy_net_deg']
        if r['kind']!='through_ramp' or a['n_arcs']!=3 or abs(theta)<1.e-4:continue
        u,v,p,q=map(np.array,[a['t_in'],a['t_out'],a['start_mm'],a['end_mm']])
        d1,d2=np.linalg.solve(np.column_stack([u,v])[:2],(q-p)[:2])
        rc=r['analytic'][2]['radius_mm']
        simple,_=flight(theta,round(a['dz_um']),d1,d2,1)
        alt,note=flight(theta,round(a['dz_um']),d1,d2,1,rc)
        if not alt:raise AssertionError([h,note])
        # Proper rotation only. The same local frame must recover signed curvature.
        c,d=basis(theta);rot=np.column_stack([u,np.cross([0,0,1],u),[0,0,1]])@np.column_stack([c,np.cross([0,0,1],c),[0,0,1]]).T
        edits=np.abs(np.subtract(alt['sequence'],r['sequence']))
        dev=max(math.dist(rot@np.array(x['q'])+p,y['q']) for x,y in zip(alt['analytic'],r['analytic']))
        rows.append(dict(id=h,theta_deg=theta,height_um=a['dz_um'],d1_mm=d1,d2_mm=d2,
            central_radius_mm=rc,forced_r15_max_join_mm=max(math.dist(rot@np.array(x['q'])+p,y['q']) for x,y in zip(simple['analytic'],r['analytic'])),
            max_join_mm=dev,max_length_um=max(edits[:,0]),max_component_per_um=edits[:,1:].max(),
            central=alt['meets_central_rule']))
    print('replay',len(rows),max(r['max_join_mm'] for r in rows),max(r['max_component_per_um'] for r in rows))
    assert len(rows)==7 and all(r['max_join_mm']<1.e-7 and r['max_length_um']<1.e-4 and r['max_component_per_um']<1.e-10 for r in rows)
    return rows
def designs():
    replay=recover()
    rows=[];db={}
    for n,(theta,h,extra) in enumerate(product(T,H,D)):
        d=R*tan(radians(theta)/2)+extra
        arm=design(theta,h,R,'E')
        stub=d-arm['stats']['end_mm'][0]/(2*cos(radians(theta)/2))
        p='foot%02d'%n
        if stub>1.e-7:e,msg=design(theta,h,R,'E',stub=stub),'ok'
        else:e,msg=None,'stub'
        for family,(s,reason) in zip(('E','F3','F5'),((e,msg),flight(theta,h,d,d,1),flight(theta,h,d,d,4))):
            key=p+'_'+family
            row=dict(id=key,pair=p,theta_deg=theta,height_um=h,extra_mm=extra,d_mm=d,family=family,reason=reason)
            if s is not None:
                st=s['stats'];u,v=basis(theta)
                gap=math.dist(st['end_mm'],d*(u+v)+[0,0,h*.001])
                assert max(math.dist(st['t_in'],u),math.dist(st['t_out'],v),gap)<1.e-8
                assert st['r_min_mm']>=R-1.e-9 and st['max_abs_slope']<=.2
                if family=='F5':
                    z=design(theta,h,R,'F',run=s['run1_mm'],ratio=4.)
                    assert np.max(abs(np.subtract(s['sequence'],z['sequence'])))<1.e-5
                row.update(gap_mm=gap,length_mm=st['length_mm'],propagation_db=st['length_mm']*.005,
                   max_slope=st['max_abs_slope'],n_arcs=st['n_arcs'],sequence_sha=uid(s['sequence']),
                   stub_mm=stub if family=='E' else None,run_mm=s.get('run1_mm'),mid_slope=s.get('mid_slope'),
                   central_dz_um=s.get('central_dz_um'),local_shape=s.get('meets_central_rule',True))
                db[key]=dict(meta=row,sequence=s['sequence'],analytic=s['analytic'])
            rows.append(row)
    print(len(rows),len(db),Counter(r['reason'] for r in rows),Counter(r['family'] for r in rows if r.get('local_shape')),flush=True)
    spec=dict(origin='Exploratory after observing route 139 in the installed-site study. No clearance or router tests.',
              radius_mm=R,theta_deg=T,height_um=H,tangent_extra_mm=D,F3_ratio=1,F5_ratio=4,
              geometry_hash=uid(db),selection_table=uid(rows),algorithm=[sha(Path(__file__).with_name(s+'.py')) for s in ['sem','sem_forward','sweep','spatial']])
    if (DIR/'protocol.json').exists():assert jread(DIR/'protocol.json')['spec']==spec
    else:
        jwrite(DIR/'geometry.json',db,None);cwrite(DIR/'geometry.csv',rows);cwrite(DIR/'recovery.csv',replay)
        jwrite(DIR/'protocol.json',dict(spec=spec,utc=utc()))
    return db


def independent(db):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    work=S/'spectral'/'footprint';work.mkdir(exist_ok=True,parents=True)
    QUEUE.mkdir(exist_ok=True,parents=True)
    crc=sha(DIR/'protocol.json');rows=[]
    levels=('s28w','h28w')
    jwrite(QUEUE/'plan.json',[dict(name=i,level=l) for l in levels for i in db])
    for level in levels:
        q=None
        for i,r in db.items():
            path=work/(level+'_'+i+'.json')
            if not path.exists():
                while True:
                    guard()
                    cpu=psutil.cpu_percent(.2);mem=psutil.virtual_memory().available/2**30
                    with (QUEUE/'resource.csv').open('a',newline='') as h:
                        csv.writer(h).writerow([utc(),cpu,mem,shutil.disk_usage(S).free/2**30,0 if q is None else len(q.events),len(rows),len(db)*len(levels)])
                    if (QUEUE/'stop').exists():raise InterruptedError
                    if mem>(1.86 if q is None else 1.47) and cpu<(87 if q is None else 92) and not (QUEUE/'pause').exists():break
                    time.sleep(15.)
                if q is None:q=Solver(SC[level],cache=True,save_min=1)
                z=q.run(r['sequence'])
                assert z['maximum_step_gain']<1e-7 and z['ref_fund']>.997
                assert abs(z['length_um']*.001-r['meta']['length_mm'])<1.e-9
                jwrite(path,dict(id=i,level=level,protocol=crc,response=z))
            m=jread(path);assert (i,level,crc)==(m['id'],m['level'],m['protocol'])
            rows.append(dict(**r['meta'],level=level,**{k:m['response'][k] for k in
                 ['fund_db','guided_db','window_db','end_x','end_y','maximum_step_gain','ref_fund']},result_sha256=sha(path)))
            if len(rows)%4==0:
                jwrite(QUEUE/'checkpoint.json',dict(utc=utc(),completed=len(rows),total=len(db)*len(levels),active=[i] if len(rows)<len(db)*len(levels) else [],failed=[]))
            if len(rows)%24==0:print(utc(),level,len(rows),i,flush=True)
        del q;gc.collect()
        cwrite(DIR/'predictions.csv',rows)
    differences(rows,DIR/'contrast.csv')
def differences(values,path):
    x={(r['level'],r['pair'],r['family']):r for r in values}
    assert len(x)==len(values)
    rows=[]
    for key in sorted({(l,p) for l,p,f in x}):
        for family,ref in [('F3','E'),('F5','E'),('F5','F3')]:
            a=x.get(key+(family,));b=x.get(key+(ref,))
            if a is None or b is None:continue
            for scope in ('fund','guided'):
                def val(r):return float(r[scope+'_db'])
                d=float(a['propagation_db'])-float(b['propagation_db'])
                rows.append(dict(**{k:a[k] for k in ['pair','theta_deg','height_um','extra_mm','level']},
                   both_central=all(str(r['local_shape'])=='True' for r in (a,b)),family=family,minus=ref,scope=scope,
                   value_db=val(a),reference_db=val(b),extra_db=val(a)-val(b),delta_prop_db=d,
                   including_prop_db=val(a)-val(b)+d))
    cwrite(path,rows)
    for k in sorted({(r['level'],r['family'],r['minus'],r['scope']) for r in rows}):
        y=[r['including_prop_db'] for r in rows if (r['level'],r['family'],r['minus'],r['scope'])==k]
        print(*k,len(y),sum(v<0 for v in y),np.round([min(y),mean(y),max(y)],5),flush=True)
    return rows
if __name__=='__main__':
    db=designs()
    if '--sem' in sys.argv:independent(db)
    if '--contrast' in sys.argv:differences(cread(DIR/'predictions.csv'),DIR/'contrast.csv')


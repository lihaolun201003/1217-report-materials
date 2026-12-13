"""Conditional odd-Y probes selected from the full-geometry exposure screen.
One real common straight and one close but diverging pair. No port claim.
"""
from xt_turns import history,point,deck
from xt_eigen import source
from xt_history import OPTIONS,execute_aux,read_field,dB
from exposure import OUT,Green
from common import *
from scipy.integrate import cumulative_trapezoid
LABEL='exposure_checks'
Q=S/'queues'/LABEL
DEST=OUT/'native'
def geometry(i):
    j,L={312:(324,5750.),530:(666,6000.)}[i]
    a=history('Z1778',i)[2,2];b=history('Z1778',j)[(2,2) if i==312 else (1,2)]
    assert a['kind']==b['kind']=='line3'
    u=np.array(a['t']);v=np.array(b['t'])
    dot=u@v
    assert dot>.99996
    s0=0. if i==530 else (np.array(b['p'])-np.array(a['p']))@u
    start=a['s0_mm']+s0
    pts=[];rot=0.
    for z in (0.,L):
        p,t,x,y=point(a,s0+z*.001)
        d=((p-np.array(b['p']))@t)/dot
        r,w,bx,by=point(b,d)
        dv=(r-p)*1000
        assert abs(t@dv)<1.e-7
        rot=max(rot,abs(x@by),abs(y@bx))
        pts.append([dv@x,dv@y,z,d+b['s0_mm'],1.])
    if i==312:
        ref,=[r for r in cread(OUT.parent/'incident/Z1778_h28w_events.csv') if int(r['source'])==312 and int(r['victim'])==324]
        assert max(abs(float(ref[k])-val) for k,val in zip(['entry_mm','receiver_entry_mm','dx_um','dy_um','shared_mm'],
           [start,pts[0][3],pts[0][0],pts[0][1],L*.001]))<1.e-7
    return dict(board='Z1778',source=i,receiver=j,L=L,points=pts,entry_mm=start,exit_mm=start+L*.001,
          heading_difference_deg=math.degrees(math.acos(min(1.,dot))),transverse_cross_dot=rot,
          active_kx_um_inv=0.,active_ky_um_inv=0.,input='extended isolated Y-odd',complete_routes=False)
def calculate(c):
    e=Green.__new__(Green)
    with np.load(OUT/'kernel.npz',allow_pickle=False) as ar:
        for k in ar.files:setattr(e,k,ar[k])
    e.h=.25;e.half=49.;e.residual=None
    rows=[]
    for stride in (10.,2.5):
        z=np.arange(0,c['L']+.001,stride)
        points=np.array(c['points'])
        x,y=[np.interp(z,points[:,2],points[:,i]) for i in (0,1)]
        a=np.array([[v['kxy_um_inv'],v['kyy_um_inv'],v['kmax_odd_um_inv']] for v in [e.evaluate(dx,dy) for dx,dy in zip(x,y)]])
        B=cumulative_trapezoid(a,z,axis=0,initial=0.)
        rows.append((z,x,y,np.sum(B[:,:2]**2,axis=1),B[:,2]**2))
    assert max(abs(dB(rows[0][k][-1]/rows[1][k][-1])) for k in [3,4])<.0001
    return rows[1]
def decks(c,tier,active):
    h,dz,pad=OPTIONS[tier]
    a=deck(c,h,dz,pad,0,active)
    assert a.count(b'launch_file = basis0.dat')==1
    return a.replace(b'launch_file = basis0.dat',b'launch_file = incident.dat')
def check(tier,c,run=False,only_index=False):
    f,info=source(tier)
    h,dz,pad=OPTIONS[tier];L=c['L']
    samples=[];notes=[]
    for active in (True,False):
        src=decks(c,tier,active)
        j='live' if active else 'blank'
        name=f"test_{c['source']}_{tier}_{j}"
        rec=dict(tier=tier,active=active,geometry=c,mode_sha=sha(f),h=h,dz=dz,pad=pad)
        def solve(index):
            q=('index_' if index else 'bpm_')+name
            args=['index_profile=1',f'domain_min={L/2}',f'domain_max={L/2}','slice_display_mode=DISPLAY_CONTOURMAPXY'] if index else [f'monitor_step_size={dz}']
            files=['out.ipf'] if index else ['out.mon','out.fld']
            if run:
                p,r=execute_aux(q,src,rec,args=args,expected=files,label=LABEL,auxiliary={'incident.dat':f})
            else:
                z=[k.parent for k in (S/LABEL/q).glob('*/attempt-*/execution.json') if jread(k)['success'] and jread(k)['design_sha256']==sha(src)]
                if not z:return
                p,=z;r=jread(p/'execution.json')
            assert r['success'] and all(sha(p/k)==r['outputs'][k] for k in files)
            assert sha(f)==sha(p/'incident.dat') and sha(src)==sha(p/'design.ind')
            return p
        p=solve(True)
        if p is None:return
        x,y,n,z=read_field(p/'out.ipf')
        assert abs(z-L/2)<.01 and n.max()<=1.50652 and n.min()>=1.49998
        mid=np.mean(np.asarray(c['points']),axis=0)
        assert abs(n[np.argmin(abs(y)),np.argmin(abs(x))]-1.5065)<.00002
        val=n[np.argmin(abs(y-mid[1])),np.argmin(abs(x-mid[0]))]
        assert abs(val-(1.5065 if active else 1.5))<.00002
        if only_index:continue
        d=solve(False)
        if d is None:return
        a=np.loadtxt(d/'out.mon',skiprows=5)
        assert np.isfinite(a).all() and a.shape[1]==11 and a[0,4]>.99 and abs(a[-1,0]-L)<.01
        samples.append(a)
        (DEST/(name+'.ind')).write_bytes(src)
        notes.append({j+'_'+k:v for k,v in dict(path=d.relative_to(S).as_posix(),ipf=sha(p/'out.ipf'),index=float(val),
                       monitor=sha(d/'out.mon'),output=sha(d/'out.fld'),input=sha(src)).items()})
    if only_index:return
    a,b=samples
    assert np.array_equal(a[:,0],b[:,0])
    p=a[:,8:].sum(axis=1)/a[0,4];ctrl=b[:,8:].sum(axis=1)/b[0,4]
    last=a[:,0]>=L-25
    floor=max(np.ptp(p[last]),ctrl[last].max())
    margin=dB(p[-1]/floor)
    out=dict(source=c['source'],receiver=c['receiver'],tier=tier,L_um=L,**info,active_db=dB(p[-1]),blank_db=dB(ctrl[-1]),
       floor_db=dB(floor),margin_db=margin,odd_input_fraction=a[0,4],peak_blank_db=dB(ctrl.max()),
       along_path_margin_db=dB(p[-1]/ctrl.max()),passes_margin=margin>=10.,**notes[0],**notes[1])
    print(tier,c['source'],out['active_db'],out['margin_db'],out['along_path_margin_db'],flush=True)
    np.savez_compressed(DEST/(f"trace_{c['source']}_{tier}.npz"),live=a,blank=b)
    return out
def study():
    DEST.mkdir(exist_ok=True,parents=True);Q.mkdir(exist_ok=True,parents=True)
    if not (Q/'limit.txt').exists():(Q/'limit.txt').write_text('15')
    shapes={i:geometry(i) for i in (312,530)}
    spec=dict(designs=shapes,tiers=['C','M','F','pad'],selection='312 direct contributor to victim 324 at initial 8-um integral; 530 vs 666 largest simple geometric overestimate',
         approximate='green transfer assumes no longitudinal dephasing, odd-Y basis, isolated interval, no previous field',
         jobs=[(i,t,b,sha(decks(shapes[i],t,b))) for t in ('C','M','F','pad') for i in shapes for b in (True,False)])
    spec=json.loads(json.dumps(spec))
    file=DEST/'plan.json'
    if not file.exists():
        assert not (S/LABEL).exists()
        jwrite(file,dict(utc=utc(),spec=spec))
    else:assert jread(file)['spec']==spec
    jwrite(Q/'plan.json',spec['jobs'])
    if '--geometry' in sys.argv or '--final' in sys.argv:
        for i,q in shapes.items():
            z,x,y,a,b=calculate(q)
            cwrite(DEST/f'{i}_model.csv',[dict(z_um=t,x_um=u,y_um=v,oddY_first_order=m,largest_first_order=w)
                for t,u,v,m,w in zip(z,x,y,a,b)])
            print(i,q['points'],q['transverse_cross_dot'],dB(a[-1]),dB(b[-1]),flush=True)
    if '--run' not in sys.argv and '--final' not in sys.argv:return
    rows=[]
    for tier in ('C','M','F','pad'):
        for i,q in shapes.items():
            r=check(tier,q,'--run' in sys.argv,'--index' in sys.argv)
            if r:
                m=cread(DEST/f'{i}_model.csv')[-1]
                r['green_odd_db']=dB(float(m['oddY_first_order']))
                r['active_minus_green_db']=r['active_db']-r['green_odd_db']
                rows.append(r)
                cwrite(DEST/'results.csv',rows)
    if '--final' in sys.argv:
        assert len(rows)==8
        out=[]
        for i in shapes:
            m=[r for r in rows if r['source']==i]
            spread=np.ptp([r['active_db'] for r in m])
            margin=min(min(r['margin_db'],r['along_path_margin_db']) for r in m)
            out.append(dict(source=i,receiver=shapes[i]['receiver'],spread_db=spread,min_margin_db=margin,
               passes_local_odd_screen=margin>=10 and spread<=3,actual_path_power_db=None,absolute_valid=False))
        cwrite(DEST/'validity.csv',out)
if __name__=='__main__':study()


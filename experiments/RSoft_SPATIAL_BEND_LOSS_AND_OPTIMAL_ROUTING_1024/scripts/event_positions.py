"""Locate each historical crossing on both analytic chains without using the
angle convention, curvature sign, or branch labels as reconstruction inputs.
Track the actual incident-side and exit-side primitives, including joints.
"""
from common import *
from event_trace import D,BOARDS,J,band
from legacy import old_boards,derive
from functools import lru_cache
from collections import defaultdict,Counter
from scipy.spatial.transform import Rotation
import gzip,io
HERE=D/'actual_positions'
FROZEN=RF/'board_results/04_geometry_mapping'
def interpolate(w,s):
    a=w['s0_mm'];b=w['s1_mm']
    if abs(s-a)<1e-10:return np.array(w['p']),np.array(w['t'])
    if abs(s-b)<1e-10:return np.array(w['q']),np.array(w['v'])
    assert a<s<b
    if w['radius_mm'] is None:return np.array(w['p'])+(s-a)*np.array(w['t']),np.array(w['t'])
    rot=Rotation.from_rotvec(np.array(w['normal'])*((s-a)/w['radius_mm']))
    return w['center']+rot.apply(np.subtract(w['p'],w['center'])),rot.apply(w['t'])
def kappa(w):
    if w['radius_mm'] is None:return 0.
    return w['normal'][2]/w['radius_mm'] if w['kind']=='planar_arc' else None
def refine(A,B,s,t):
    # The original RSoft_FINAL table sometimes has 6-place XY coordinates.
    # Solve in both stations before identifying an arc joint or a tangent.
    x0=np.array([s,t])
    w=x0.copy()
    for it in range(6):
        def here(data,u):
            r=min(data,key=lambda a:max(a['s0_mm']-u,u-a['s1_mm'],0))
            return interpolate(r,u)
        p,a=here(A,w[0]);q,b=here(B,w[1])
        if math.dist(p,q)<1e-10:break
        w+=np.linalg.solve(np.column_stack([a,-b])[:2,:],(q-p)[:2])
    assert math.dist(p,q)<2e-9 and np.max(abs(w-x0))<2e-5,(p,q,w,x0)
    return w,(p+q)/2
def local(primitives,s,pos):
    sel=[w for w in primitives if w['s0_mm']-1e-7<=s<=w['s1_mm']+1e-7]
    assert len(sel) in (1,2)
    x,t=interpolate(sel[0],s)
    err=math.dist(x,pos);assert err<2e-6 and abs(t[2])<1e-6,(s,x,pos,t)
    if len(sel)==2:
        y,v=interpolate(sel[-1],s)
        assert math.dist(x,y)<2e-7 and math.dist(t,v)<1e-7
    m,p=sel[0],sel[-1]
    return t,dict(first=m['i'],last=p['i'],before_k=kappa(m),after_k=kappa(p),
       before_um=(s-m['s0_mm'])*1000,after_um=(p['s1_mm']-s)*1000,position_error_um=err*1000,
       before_kind=m['kind'],after_kind=p['kind'],tx=float(t[0]),ty=float(t[1]))
def collect(board,geo):
    events=cread(FROZEN/f'{board}_events.csv')
    seen=defaultdict(list);idx={}
    for v in events:
        for arm in 'ab':
            r=int(v['route_'+arm]);s=float(v['s_'+arm+'_mm']);eid=int(v['event_id'])
            seen[r].append((s,eid))
    for route,st in seen.items():
        st.sort()
        for j,(s,eid) in enumerate(st):
            distances=[(abs(t-s)*1000,i) for t,i in st[max(0,j-1):j+2] if i!=eid]
            idx[eid,route]=min(distances) if distances else (None,None)
    chains={}
    out=[]
    for v in events:
        t={};data={};e=int(v['event_id'])
        pos=np.array([float(v[a+'_mm']) for a in 'xyz'])
        ia,ib=(int(v['route_'+r]) for r in 'ab')
        for i in [ia,ib]:
            if i not in chains:chains[i]=derive(geo[i-1]['parts'])['analytic']
        st,center=refine(chains[ia],chains[ib],float(v['s_a_mm']),float(v['s_b_mm']))
        assert math.dist(center,pos)<2.e-6
        for arm,station in zip('ab',st):
            i=int(v['route_'+arm])
            t[arm],data[arm]=local(chains[i],station,pos)
            a=data[arm]
            orig=float(v['kappa_'+arm+'_mm_inv'])
            if None not in (a['before_k'],a['after_k']):
                assert min(abs(a[k]-orig) for k in ('before_k','after_k'))<1e-7,(v,a)
            a.update(route=i,station_mm=station,station_correction_um=1000*(station-float(v['s_'+arm+'_mm'])),next_separation_um=idx[e,i][0],adjacent_event=idx[e,i][1])
        A=t['a'];B=t['b']
        phi=math.degrees(math.atan2(np.cross(A,B)[2],A@B))
        o=1 if A@B>=0. else -1
        th=math.degrees(math.atan2(np.cross(A,o*B)[2],A@(o*B)))
        if abs(abs(th)-90.)>1.e-5:assert v['branch']==('P3' if o==1 else 'P4'),(v,th)
        assert abs(abs(th)-float(v['angle_deg']))<2e-6,(th,v)
        L=max(50.,26/math.tan(math.radians(abs(th))))
        for arm in 'ab':
            a=data[arm];b=data['b' if arm=='a' else 'a']
            def oriented(k):return None if k is None else o*k
            k1,k2=a['before_k'],a['after_k']
            k3,k4=oriented(b['before_k']),oriented(b['after_k'])
            if o<0:k3,k4=k4,k3
            state='two_sided'
            if None in (k1,k2,k3,k4):state='adjacent_vertical'
            elif min(a['before_um'],a['after_um'])<L-1e-6:state='additional_primary_joint'
            elif min(b['before_um'],b['after_um'])<1.01*np.hypot(L,35.):state='additional_secondary_joint'
            elif not any([k1,k2,k3,k4]):state='straight'
            elif k1==k2 and k3==k4:state='regular'
            cross=any(d is not None and d<2.*L for d in (a['next_separation_um'],b['next_separation_um']))
            out.append(dict(board=board,event=e,arm=arm,source=a['route'],neighbor=b['route'],status=state,shape=v['structure'],branch=v['branch'],
             bin=band(abs(th)),signed_native_deg=phi if arm=='a' else -phi,folded_deg=th if arm=='a' else -th,alignment=o,half_um=L,
             k1_before=k1,k1_after=k2,k2_before=k3,k2_after=k4,close_pair_2L=cross,**{'primary_'+k:x for k,x in a.items()},
             **{'other_'+k:x for k,x in b.items()}))
    print(board,len(out),Counter(v['status'] for v in out),sum(x['close_pair_2L'] for x in out),
             max(v['primary_position_error_um'] for v in out),flush=True)
    return out
def whole():
    HERE.mkdir(exist_ok=True,parents=True)
    (S/'partial').mkdir(exist_ok=True,parents=True)
    data=old_boards()
    out=[]
    for board in BOARDS:
        rows=collect(board,data[board])
        cwrite(S/'partial'/(board+'_geometry_events.csv'),rows)
        out.extend(rows)
    assert len(out)==31232
    index={(r['board'],r['event'],r['source']):r for r in out}
    with gzip.open(D/'event_charges.csv.gz','rt',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            z=index[r['board'],int(r['event']),int(r['source'])]
            assert z['shape']==r['shape'] and z['branch']==r['branch'] and str(z['neighbor'])==r['neighbor']
            assert abs(abs(z['folded_deg'])-float(r['charge_angle_deg']))<1e-6
    with (HERE/'directed.csv.gz').open('wb') as stream,gzip.GzipFile(filename='',fileobj=stream,mode='wb',mtime=0) as z,io.TextIOWrapper(z,encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n')
        w.writeheader();w.writerows(out)
    rows=[]
    for board in BOARDS:
        u=[r for r in out if r['board']==board]
        rows.append(dict(board=board,events=len(u)//2,directions=len(u),max_error_um=max(z['primary_position_error_um'] for z in u),
            max_angle_error_deg=max(abs(abs(r['folded_deg'])-float(r['charge_angle_deg'])) for r in read_charges(board,index)),
            within_2L=sum(z['close_pair_2L'] for z in u),adjacent_lt_1mm=sum((z['primary_next_separation_um'] or math.inf)<1000 for z in u),
            **Counter(z['status'] for z in u)))
    cwrite(HERE/'geometry.csv',rows)
def read_charges(board,index):
    with gzip.open(D/'event_charges.csv.gz','rt',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            if r['board']==board:yield {**r,'folded_deg':index[board,int(r['event']),int(r['source'])]['folded_deg']}
def read_positions():
    with gzip.open(HERE/'directed.csv.gz','rt',encoding='utf-8-sig') as f:yield from csv.DictReader(f)
if __name__=='__main__':whole()

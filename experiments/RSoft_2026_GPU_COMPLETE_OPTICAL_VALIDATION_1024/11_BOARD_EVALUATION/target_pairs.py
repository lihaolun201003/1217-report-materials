"""Re-extract all requested directed pairs, with true source and receiver arclengths."""
from board_base import *
import numpy as np
import gaps as gp
from spatial import derive,unpack
from scipy.optimize import minimize

R=.1
EPS=1e-7  # mm requested numerical enclosure width, not fabrication tolerance
def unit(a):return a/np.linalg.norm(a)
def packaged(r):
    z=derive(r['parts'])
    blocks=[(k,p['kind'],j) for k,p in enumerate(r['parts']) for j,x in enumerate(unpack(p))]
    assert len(z['analytic'])==len(blocks)
    for x,(k,kind,j) in zip(z['analytic'],blocks):
        x.update(part=k,part_kind=kind,primitive=j)
    z.update(route_sha256=uid(r),id=r['route_id'],source=r['source_endpoint'],receiver=r['target_endpoint'])
    return z
def spans(r,desc):
    s=0.; ix=0
    for g in gp.expand(r):
        a=g.arc; L=a.radius*a.angle if a.center else math.dist(a.p,a.q)
        while ix+1<len(desc['analytic']) and s+L*.5>desc['analytic'][ix]['s1_mm']:
            ix+=1
        original=desc['analytic'][ix]
        assert g.tag[1]==original['part'] and s>=original['s0_mm']-1e-6 and s+L<=original['s1_mm']+1e-6
        yield g,s,ix,L
        s+=L
    assert abs(s-desc['stats']['length_mm'])<1e-6
def locate(a,s):
    if a.center is None:
        v=unit(np.subtract(a.q,a.p))
        return np.array(a.p)+s*v,v
    c=np.array(a.center)
    u=unit(np.subtract(a.p,c)); n=unit(np.cross(u,np.subtract(a.q,c)))
    t=np.cross(n,u)
    A=s/a.radius; co,si=math.cos(A),math.sin(A)
    return c+a.radius*(u*co+t*si),t*co-u*si
def recover(a,b,L,M,p,q):
    A=math.dist(a.p,p); B=math.dist(b.p,q)
    if a.center: A=2*a.radius*math.asin(A/(2*a.radius))
    if b.center: B=2*b.radius*math.asin(B/(2*b.radius))
    def cost(w):
        f,df=locate(a,w[0]);g,dg=locate(b,w[1])
        r=f-g
        return .5*np.dot(r,r),[np.dot(r,df),-np.dot(r,dg)]
    if a.center or b.center:
        m=minimize(cost,[A,B],jac=True,method='L-BFGS-B',bounds=[(0,L),(0,M)],
            options={'ftol':1e-15,'gtol':1e-14,'maxiter':100})
        if m.fun<cost((A,B))[0]: A,B=m.x
    f,df=locate(a,A);g,dg=locate(b,B)
    return f,g,df,dg,A,B
def contact(tag,i,j,dirs):
    aa,bb=dirs
    hits=[]
    for x,s,ix,L in aa:
        for y,t,iy,M in bb:
            if max(x.lo-y.hi,y.lo-x.hi)>201:continue
            h=gp.bracket(x.arc,y.arc,R+gp.GUARD,EPS)
            if not h:continue
            lo,hi,p,q=h
            a=x.arc;b=y.arc
            P,Q,u,v,A,B=recover(a,b,L,M,p,q)
            gap=math.dist(P,Q)
            assert lo-2e-9<=gap<=hi+1e-8 and hi-lo<=EPS*1.00001,(lo,gap,hi)
            angle=math.degrees(math.atan2(np.linalg.norm(np.cross(u,v)),u@v))
            parallel=False
            if not a.center and not b.center and min(angle,180-angle)<1e-6:
                offset=np.dot(np.subtract(b.p,a.p),u)
                sg=1 if u@v>0 else -1
                s0=max(0,min(offset,offset+sg*M))
                s1=min(L,max(offset,offset+sg*M))
                if s1-s0>1e-8:
                    parallel=True
                    t0=(s0-offset)*sg;t1=(s1-offset)*sg
                    P,u=locate(a,s0);Q,v=locate(b,t0);A,B=s0,t0
                    assert abs(np.dot(P-Q,u))<1e-8 and abs(math.dist(P,Q)-gap)<1e-8
            if not parallel:s0=s1=A;t0=t1=B
            ex=unit(np.cross([0.,0.,1.],u)); ey=np.cross(u,ex)
            delta=(Q-P)*1000
            hits.append(dict(board=tag,source=i,receiver=j,part_i=x.tag[1],part_j=y.tag[1],piece_i=ix,piece_j=iy,
                lo_um=1000*lo,hi_um=1000*hi,gap_um=1000*gap,angle_deg=angle,
                length_mm=s1-s0,sense=('co' if u@v>0 else 'counter') if parallel else 'angled',
                dx_um=delta@ex,dy_um=delta@ey,dlong_um=delta@u,
                source_s0_mm=s+s0,source_s1_mm=s+s1,receiver_s_at_source0_mm=t+t0,receiver_s_at_source1_mm=t+t1,
                source_xyz_mm=P,receiver_xyz_mm=Q,source_tangent=u,receiver_tangent=v))
    assert hits,(tag,i,j)
    return sorted(hits,key=lambda q:(-q['length_mm'],q['gap_um']))
def run():
    seen={}; inventory=[]; contacts=[]; picked=[]
    for tag,pairs in PRIORITY.items():
        rr=load(tag)
        ids=sorted(set(t for pair in pairs for t in pair))
        ds={i:packaged(rr[i-1]) for i in ids}
        pieces={i:list(spans(rr[i-1],ds[i])) for i in ids}
        seen[tag]=ds
        for i,j in pairs:
            hits=contact(tag,i,j,(pieces[i],pieces[j]))
            for v in hits:
                v['source_kind']=ds[i]['analytic'][v['piece_i']]['part_kind']
                v['receiver_kind']=ds[j]['analytic'][v['piece_j']]['part_kind']
                v['source_primitive']=ds[i]['analytic'][v['piece_i']]['kind']
                v['receiver_primitive']=ds[j]['analytic'][v['piece_j']]['kind']
            contacts+=hits
            v=hits[0]
            w=min(hits,key=lambda q:q['gap_um'])
            assert all(t['lo_um']>=49.998 for t in hits)
            anygap=w['gap_um']
            if tag=='O2' and {i,j}=={387,396}:
                assert v['sense']=='counter' and abs(v['length_mm']-5.75)<1e-7 and abs(v['gap_um']-51.04)<.001
            picked.append({**v,'source_hash':uid(rr[i-1]),'receiver_hash':uid(rr[j-1]),
               'source_before_mm':v['source_s0_mm'],
               'receiver_after_mm':ds[j]['stats']['length_mm']-max(v['receiver_s_at_source0_mm'],v['receiver_s_at_source1_mm']),
               'nearest_anywhere_um':anygap,'nearest_angle_deg':w['angle_deg'],'n_hits':len(hits),
               'selection':'longest_exact_parallel' if v['length_mm']>0 else 'closest_in_domain',
               'same_destination_co_model_eligible':v['sense']=='co',
               'absolute_xt':'UNRESOLVED'})
            print(tag,i,j,v['sense'],round(v['gap_um'],6),round(v['angle_deg'],6),round(v['length_mm'],5),'min',round(anygap,6),flush=True)
    assert len(picked)==14 and len(set((r['board'],r['source'],r['receiver']) for r in picked))==14
    for tag,i,j in [('O2',387,396),('Z2177',367,196)]:
        a,b=[next(r for r in picked if r['board']==tag and (r['source'],r['receiver'])==pair) for pair in [(i,j),(j,i)]]
        assert abs(a['gap_um']-b['gap_um'])<1e-6 and abs(a['length_mm']-b['length_mm'])<1e-7
        assert abs(a['source_s0_mm']-min(b['receiver_s_at_source0_mm'],b['receiver_s_at_source1_mm']))<1e-7
    cwrite('directed_14.csv',picked);cwrite('contact_spans.csv',contacts);jwrite('routes_analytic.json',seen)
    cwrite('sources.csv',manifest([BOARDS[k] for k in PRIORITY]+[ALIAS,SCRIPTS/'spatial.py',SCRIPTS/'gaps.py',Path(gp.ct.__file__),Path(gp.solve.__file__),Path(gp.g.__file__),Path(__file__),HERE/'board_base.py']))
    jwrite('checks.json',dict(directed=len(picked),span_contacts=len(contacts),source_unit='mm',cross_section_unit='um',
                   interval_width_um=max(v['hi_um']-v['lo_um'] for v in contacts),status='COMPLETED',
                   role='direct geometry only',absolute_xt_valid=False))
if __name__=='__main__':run()

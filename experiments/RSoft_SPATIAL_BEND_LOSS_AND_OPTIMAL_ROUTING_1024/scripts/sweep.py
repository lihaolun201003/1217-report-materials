"""Feasible controlled families of inclined biarcs E and through ramps F.
Units in the geometry are mm. Sign is height sign. No symmetry reuse.
The two devices in each pair have the same input/output poses, by construction.
"""
from common import *
from scipy.optimize import brentq
from spatial import measure,angle,unit
from collections import defaultdict
import argparse
SW=ROOT/'04_parameter_sweep'
T0=[5,10,15,30,45,60,75,90]
H0=list(range(50,451,50))
R0=[15,20,25,30,40,50]

def design(theta,h,r,fam,run=2.,ratio=4.,stub=0):
    theta0=math.radians(theta)/2
    t=np.array([math.cos(theta0),-math.sin(theta0),0.])
    v=np.array([t[0],-t[1],0.])
    def up(u,b):
        return np.array([u[0]*math.cos(b),u[1]*math.cos(b),math.sin(b)])
    def rise(beta):
        if fam=='E':
            a=math.acos(math.cos(theta0)*math.cos(beta))
            return 2*r*math.tan(a/2)*math.sin(beta)
        a=ratio*beta
        phi=math.acos(math.sin(beta)**2+math.cos(beta)**2*math.cos(2*theta0))
        return 2*r*(1+math.cos(beta)-2*math.cos(a))+2*(run+r*math.tan(phi/2))*math.sin(beta)
    b=math.copysign(brentq(lambda x:rise(x)-abs(h)/1000,0,.30 if fam=='E' else .25/ratio,xtol=1e-14),h)
    pieces=[]; p=np.zeros(3)
    def line(u,L):
        nonlocal p
        if L<1e-9:return
        q=p+L*u
        pieces.append(dict(start=p.tolist(),end=q.tolist(),kind='line3'));p=q
    def arc(u,w,kind):
        nonlocal p
        cang=np.clip(u@w,-1,1)
        a=math.atan2(np.linalg.norm(np.cross(u,w)),cang)
        assert a>1.e-8 and a<math.pi
        c=p+r*unit(w-cang*u)
        q=p+r*math.tan(.5*a)*(u+w)
        pieces.append(dict(start=p.tolist(),end=q.tolist(),center=c.tolist(),radius_mm=r,sweep_rad=a,
                           kind=kind,axis=unit(np.cross(u,w)).tolist()))
        p=q
    line(t,stub)
    if fam=='E':
        m=up(np.array([1.,0.,0.]),b)
        arc(t,m,'inclined_arc');arc(m,v,'inclined_arc')
    else:
        midt,midv=up(t,b),up(v,b)
        arc(t,up(t,b*ratio),'vertical_arc')
        arc(up(t,b*ratio),midt,'vertical_arc')
        line(midt,run);arc(midt,midv,'tilted_arc');line(midv,run)
        arc(midv,up(v,b*ratio),'vertical_arc')
        arc(up(v,b*ratio),v,'vertical_arc')
    line(v,stub)
    m=measure(pieces)
    assert abs(m['stats']['dz_um']-h)<1.e-6 and abs(p[1])<1.e-8
    assert abs(m['stats']['theta_xy_net_deg']-theta)<1.e-8 and m['stats']['r_min_mm']>=15
    assert m['stats']['max_abs_slope']<.20
    assert max(abs(np.r_[np.subtract(t,m['stats']['t_in']),np.subtract(v,m['stats']['t_out'])]))<1.e-8
    return dict(family=fam,theta=theta,height=h,R=r,stub_mm=stub,run_mm=run if fam=='F' else None,
            peak_to_through_angle_ratio=ratio if fam=='F' else None,mid_slope=math.tan(b),**m)

def matched(theta,h,r,**kw):
    d={fam:design(theta,h,r,fam,**kw) for fam in 'EF'}
    x={k:v['stats']['end_mm'][0] for k,v in d.items()}
    for fam in 'EF':
        delta=(max(x.values())-x[fam])/(2*math.cos(math.radians(theta)/2))
        if delta>1e-9:d[fam]=design(theta,h,r,fam,stub=delta,**kw)
    err=math.dist(*[v['stats']['end_mm'] for v in d.values()])
    assert err<1e-8
    pair=uid([theta,h,r,kw])[:12]
    return {'s'+pair+fam:dict(v,pair=pair,endpoint_gap_mm=err) for fam,v in d.items()}

def initial():
    points=list(dict.fromkeys(
        [(t,h,15) for h in H0 for t in [5,30,60]]+
        [(t,h,15) for t in T0 for h in [50,250,450]]+
        [(30,250,r) for r in R0]+[(60,450,r) for r in R0]+
        [(t,-h,15) for h in [50,250,450] for t in [5,30,60,90]]))
    data={}
    for pt in points:data.update(matched(*pt))
    for kw in [dict(run=.5),dict(run=5.),dict(ratio=2.),dict(ratio=8.)]:
        data.update(matched(30,250,15,**kw))
    return data

def refine(initial_db):
    """Only initial scalar results inform where we request extra native data."""
    groups=defaultdict(list)
    for i,s in initial_db.items():
        f=S/'field'/i/'M'/'result.json'
        assert f.exists(),i
        val=jread(f)['fund_db']
        if s['height']<0 or s['run_mm'] not in [None,2] or s['peak_to_through_angle_ratio'] not in [None,4]:continue
        for k,col in enumerate(['theta','height','R']):
            x=[s[a] for a in ['theta','height','R']]
            u=x.pop(k)
            groups[(k,*x,s['family'])].append((u,val,i))
    records=[]
    for (k,x1,x2,fam),li in groups.items():
        s=sorted({x:y for x,y,i in li if i[1:13]==uid([*([x,x1,x2] if k==0 else [x1,x,x2] if k==1 else [x1,x2,x]),{}])[:12]}.items())
        if len(s)<5:continue
        u=np.array([x for x,y in s])
        v=np.array([y for x,y in s])
        nonmon=np.diff(v)[1:]*np.diff(v)[:-1]<0
        curvature=np.zeros(len(s))
        curvature[1:-1]=abs(v[1:-1]-(v[:-2]*(u[2:]-u[1:-1])+v[2:]*(u[1:-1]-u[:-2]))/(u[2:]-u[:-2]))
        for j in range(len(u)-1):
            center=(float(u[j])+float(u[j+1]))/2
            xyz=[x1,x2]; xyz.insert(k,center)
            score=abs(v[j]-v[j+1])+.75*max(curvature[j:j+2])
            records.append(dict(axis=['theta','height','R'][k],theta=xyz[0],height=xyz[1],R=xyz[2],trigger=fam,
                      jump_db=abs(v[j]-v[j+1]),neighbour_residual_db=max(curvature[j:j+2]),score=score,
                      extremum=any(nonmon[max(j-1,0):j+1])))
    data={}; chosen=set()
    for axis,count in [('theta',10),('height',10),('R',5)]:
        n=0
        for a in sorted((s for s in records if s['axis']==axis),key=lambda r:-r['score']):
            loc=(a['theta'],a['height'],a['R'])
            if loc in chosen or n>=count:continue
            chosen.add(loc);n+=1
            data.update(matched(*loc));a['selected']=True
    cwrite(SW/'refinement.csv',records)
    return data

def save(db,key):
    jwrite(SW/(key+'.json'),db,None)
    cwrite(SW/(key+'.csv'),[dict(id=i,**{k:v for k,v in row.items() if k not in ['sequence','analytic','stats']},
                **row['stats']) for i,row in db.items()])
    print(key,len(db),'devices',round(sum(r['stats']['length_mm'] for r in db.values()),3),'mm',
        'max',max(r['stats']['length_mm'] for r in db.values()),'mm',flush=True)

def devices():
    return {i:r for name in ('initial','adaptive') if (SW/(name+'.json')).exists() for i,r in jread(SW/(name+'.json')).items()}

def scalar(which,workers,tiers):
    from batch import dispatch,task
    db=jread(SW/(which+'.json'))
    jobs=[task(i,t,r['sequence'],False) for t in tiers for i,r in db.items()]
    dispatch(jobs,'sweep_'+which+'_'+'_'.join(tiers),workers)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('which',choices=['initial','adaptive'])
    p.add_argument('--workers',type=int,default=0)
    p.add_argument('--tiers',nargs='+',default=['M'])
    a=p.parse_args()
    if a.which=='initial':data=initial()
    else:data=refine(jread(SW/'initial.json'))
    save(data,a.which)
    if a.workers:scalar(a.which,a.workers,a.tiers)

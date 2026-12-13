"""Independent engineering-exposure replay from the exported line-arc interchange.
No subdivision metadata, witness sets, source stations, solver, or code of
the interval integrator are read. Integrate entire paths without a spatial index.
"""
from common import *
import gzip, argparse
from numpy.polynomial.legendre import leggauss
E=ROOT/'10_crosstalk_validation/modal/exposure'
G=ROOT/'12_robustness/G3'
def norm2(v):return np.einsum('ij,ij->i',v,v)
class Segment:
    def __init__(self,r):
        self.a=a=np.array(r['start'])*1000
        self.b=b=np.array(r['end'])*1000
        self.isline=r['type']=='L'
        if self.isline:
            self.L=np.linalg.norm(b-a);self.t=(b-a)/self.L
        else:
            self.c=np.array(r['center'])*1000
            self.r=r['R']*1000
            self.angle=r['radians']
            assert self.angle>0 and self.angle<2*math.pi
            self.L=self.angle*self.r
            self.n=np.array(r['normal']);self.u=(a-self.c)/self.r
            self.v=np.cross(self.n,self.u)
            assert max(abs(self.point(np.array([self.L]))[0]-b))<.0001
    def point(self,s):
        if self.isline:return self.a+s[:,None]*self.t
        a=s[:,None]/self.r
        return self.c+self.r*(np.cos(a)*self.u+np.sin(a)*self.v)
    def gap2(self,p):
        if self.isline:
            w=p-self.a
            q=np.minimum(self.L,np.maximum(0,w@self.t))
            return norm2(w-q[:,None]*self.t)
        w=p-self.c
        x=w@self.u;y=w@self.v;off=w@self.n
        angle=np.arctan2(y,x)%(2*np.pi)
        projected=(np.hypot(x,y)-self.r)**2+off**2
        return np.where(angle<=self.angle,projected,np.minimum(norm2(p-self.a),norm2(p-self.b)))
def items(r):return [Segment(item) for group in r['parts'] for item in group['curves']]
def integrate(x,y,grid,weights,segments):
    # Three-point Gauss quadrature on panels of at most 'segments' um.
    u,w=leggauss(3)
    total=np.zeros(2)
    closest=np.inf
    for t in x:
        n=max(1,math.ceil(t.L/segments));step=t.L/n
        for first in range(0,n,14000):
            z=(np.arange(first,min(first+14000,n))[:,None]+.5*(1+u))*step
            p=t.point(z.ravel())
            d=np.sqrt(np.minimum.reduce([r.gap2(p) for r in y]))
            closest=min(closest,min(d))
            for h in range(2):
                v=np.interp(np.minimum(d,100.),grid,weights[h]).reshape(-1,3)
                total[h]+=step*.5*np.sum(v@w)
    return total**2,closest
def db(y):return 10*np.log10(y)
def audit(tag):
    with gzip.open(G/(tag+'_line_arc.json.gz'),'rt',encoding='utf-8') as f:body=json.load(f)
    routes=body['routes'];assert len(routes)==1024
    crows=cread(E/'fine_shells.csv')
    grid=np.array([float(r['lower_um']) for r in crows])
    weights=np.array([[float(r[k+'_upper']) for r in crows] for k in ('fund','odd')])
    s=cread(E/(tag+'_limits.csv'))
    q=cread(E/(tag+'_channels.csv'))
    highest=max(q,key=lambda r:float(r['inbound_db']))
    with np.load(E/(tag+'_integrated.npz')) as f:
        m=f['mask'];step=float(f['step_um']);mask=~np.eye(1024,dtype=bool)
        assert np.array_equal(m,mask)
        P=np.array([[f[sc+'_'+k] for sc in ['fund','odd']] for k in ['lower','upper']])
        assert np.all(np.isfinite(P)==mask) and np.all(np.isnan(P[:,:,~mask]))
        assert np.nanmin(P)>0 and np.nanmax(P)<1 and np.all(P[0,:,mask]<=P[1,:,mask]*(1+1.e-10))
    for r in [v for v in s if float(v['step_um'])==step]:
        frac=float(r['fraction'])
        for side,k in enumerate(('lower','upper')):
            estimate=(1-frac)*P[side,0]+frac*P[side,1]
            sums=np.sum(np.where(m,estimate,0.),axis=0,dtype=np.longdouble)
            assert abs(db(sums.max())-float(r['channel_'+k+'_db']))<1.e-8
            assert abs(db(np.nanmax(estimate))-float(r['peak_'+k+'_db']))<1.e-8
            if side==1:
                assert np.argmax(sums)+1==int(r['victim'])
                if frac==.01:
                    row=np.array([float(a['inbound_db']) for a in q])
                    assert max(abs(row-db(sums)))<1.e-8
    a,b=(int(highest[k]) for k in ['main_source','receiver'])
    top=max((r for r in s if float(r['step_um'])==step and float(r['fraction'])==.01),key=len)
    u,v=int(top['source']),int(top['receiver'])
    pairs=[(a,b),(b,a),(u,v),(v,u)]
    if tag in ('Z1778','Z2177'):
        pairs+=[(637,75),(637,452),(741,713),(741,701),(530,666),(666,530),(178,391),(396,393),(323,197),(135,946)]
    rows=[]
    for i,j in dict.fromkeys(pairs):
        assert routes[i-1]['route_id']==i and routes[j-1]['route_id']==j
        x,y=[items(routes[r-1]) for r in (i,j)]
        rough,r0=integrate(x,y,grid,weights,20.)
        fine,r1=integrate(x,y,grid,weights,4.)
        lo=P[0,:,i-1,j-1];hi=P[1,:,i-1,j-1]
        miss=np.maximum(db(lo/fine),db(fine/hi))
        assert max(miss)<1.e-5,(tag,i,j,miss,db(lo),db(fine),db(hi))
        for k,sc in enumerate(('fund','odd')):
            rows.append(dict(board=tag,source=i,receiver=j,mode=sc,sampled_min_um=r1,lower_db=db(lo[k]),gauss_db=db(fine[k]),
                upper_db=db(hi[k]),quadrature_delta_db=db(fine[k]/rough[k]),miss_db=max(0.,miss[k])))
        print(tag,i,j,'within',max(miss),flush=True)
    cwrite(E/(tag+'_audit.csv'),rows)
    print(tag,len(rows),max(abs(r['quadrature_delta_db']) for r in rows))
if __name__=='__main__':
    for name in sys.argv[1:] or ['Z1778','Z2177']:audit(name)


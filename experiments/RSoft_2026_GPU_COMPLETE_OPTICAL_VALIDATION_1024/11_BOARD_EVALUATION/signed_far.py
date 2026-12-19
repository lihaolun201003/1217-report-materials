"""Extended, non-clamped signed straight-guide kernels for local angular integration."""
from board_base import *
from signed_basis import D,REF,DB0,as_mat,unit,Lookup
from scipy.interpolate import RectBivariateSpline
import numpy as np
from numpy.linalg import norm
OUT=JOB/'signed_far'
def schedule():
    return feed('signed_far',[('signed_far','signed_far.py',[],
       ['checks.json','kernel.npz','holdout.csv','sites.csv','sources.csv','catalog_items.json'],
       dict(lane='num',priority=19.15,ram=420,deps=['board_signed_basis']))])
def decay(d,gamma):
    x=np.asarray(d)
    return np.exp(-x[...,None]*gamma)/np.sqrt(x[...,None])
class Tail:
    def __init__(self,path=OUT):
        with np.load(path/'kernel.npz',allow_pickle=False)as z:
            self.r=z['r_um'];self.ang=z['deg'];self.gamma=z['gamma'];self.b=z['beta']
            self.fn=[RectBivariateSpline(self.r,self.ang,v)for v in np.moveaxis(z['scaled'],2,0)]
    def __call__(self,d,x,y):
        assert min(d)>=49.9 and max(d)<=222.
        angle=np.rad2deg(np.arctan2(abs(y),abs(x)))
        values=np.stack([a(d,angle,grid=False)for a in self.fn],axis=1)
        values[:,2]*=np.sign(x)*np.sign(y)
        return values*decay(d,self.gamma)
def run():
    sys.path.insert(0,str(D))
    from spectral import Core
    c=Core(16,96.,True)
    with np.load(DB0/'kernel.npz',allow_pickle=False)as z:
        rs=z['r_um'];angles=z['angle_deg'];signed=z['signed']
    gg=np.array([c.meta[k]['gamma']for k in (0,1,1,1)])
    b=np.array([c.meta[k]['beta']for k in (0,1,1)])
    tail=np.arange(rs[-1]+1.5,224.5,1.5)
    def sample(d,a):
        X=d*np.cos(np.deg2rad(a));Y=d*np.sin(np.deg2rad(a))
        k=c.evaluate(X,Y,n=64)
        if a in (0.,90.):k[2]=0.
        return k
    q=np.array([[sample(d,a)for a in angles]for d in tail])
    vv=np.concatenate([signed,q]);rr=np.r_[rs,tail]
    scaled=vv/decay(rr,gg)[:,None,:]
    np.savez_compressed('kernel.npz',r_um=rr,deg=angles,signed=vv,scaled=scaled,gamma=gg,beta=b)
    model=Tail(Path.cwd());rng=np.random.default_rng(20261220)
    r=rng.uniform(49.95,221.,850);a=rng.uniform(-np.pi,np.pi,len(r));xx=r*np.cos(a);yy=r*np.sin(a)
    direct=np.array([c.evaluate(x,y,n=96)for x,y in zip(xx,yy)])
    def check(d,x,y,t):
        u=model(d,x,y)
        A=as_mat(u);B=as_mat(t);err=norm(A-B,2,axis=(-1,-2))
        sig=np.linalg.svd(B,compute_uv=False)
        dev=abs(u[:,0]/t[:,0]-1.);largest=err/sig[:,0];smallest=err/sig[:,1]
        assert max(dev)<1.e-5 and max(largest)<1.e-5 and max(smallest)<.0005
        return [dict(d_um=d[i],dx_um=x[i],dy_um=y[i],relative_0=dev[i],relative_operator=largest[i],error_over_least_singular=smallest[i])for i in range(len(x))]
    rows=check(r,xx,yy,direct)
    old=cread(REF)
    dx=np.array([float(o['dx_um'])for o in old]);dy=np.array([float(o['dy_um'])for o in old])
    actual=check(np.hypot(dx,dy),dx,dy,np.array([[float(o[k+'_um_inv'])for k in ('k0','kxx','kxy','kyy')]for o in old]))
    for x,y in zip(actual,old):x.update({k:y[k]for k in ('board','event','source','receiver')})
    cwrite('sites.csv',actual);cwrite('holdout.csv',rows)
    maxima={k:max(r[k]for r in rows+actual)for k in ('relative_0','relative_operator','error_over_least_singular')}
    jwrite('checks.json',dict(samples=len(rr)*len(angles),grid_um=[min(rr),max(rr)],grid_angle_deg=angles.tolist(),sem=c.meta,
        scope='spline of K exp(gamma d) sqrt(d), signed local parallel transfer, no physical error estimate',
        holdout=len(rows),same_geometry=len(actual),maxima=maxima,no_radial_clamp=True,absolute_valid=False))
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'signed_basis.py',DB0/'kernel.npz',DB0/'checks.json',REF,D/'spectral.py']))
    jwrite('catalog_items.json',[dict(board='all',section='interguide',kind='far_signed_'+name.split('.')[0],name=name,
      units='um, degrees, reciprocal um',scope='local directional integration, longitudinally varying radius 49.95–220 um',
      tier='theory_signed_orientation',status='PARTIALLY_VALIDATED',notes='Retains exponentially small transfers by interpolation. No radial cutoff claim.')for name in ('kernel.npz','holdout.csv','sites.csv')])
if __name__=='__main__':run()

"""Signed weak-coupling kernel in the local (0, X, Y) gauge. Used only for orientation sensitivity."""
from board_base import *
import numpy as np
from numpy.linalg import norm
from scipy.interpolate import RectBivariateSpline,PchipInterpolator
D=NEW/'04_INTERLAYER_COUPLING'
REF=D/'sem_board/local_coefficients.csv'
RAD=D/'sem_scan/radial_envelope.csv'
DB0=JOB/'signed_basis'
def schedule():
    return feed('signed_basis',[('signed_basis','signed_basis.py',[],
       ['checks.json','kernel.npz','samples.csv','holdout.csv','sites.csv','sources.csv','catalog_items.json'],
       dict(lane='num',priority=18.65,ram=420,deps=['board_sem_kernel']))])
def envelope():
    table=cread(RAD)
    x=np.array([float(r['d'])for r in table])
    y=np.array([[float(r[k])for k in ('max_k0','max_kodd')]for r in table])
    fn=PchipInterpolator(x,np.log(y),axis=0)
    return lambda d:np.exp(fn(d))
def unit(a):
    b=a.copy();b[...,2]*=np.sqrt(2.)
    return norm(b[...,1:],axis=-1)
class Lookup:
    def __init__(self,d=DB0):
        with np.load(d/'kernel.npz',allow_pickle=False)as q:
            self.r=q['r_um'];self.a=q['angle_deg'];self.data=q['scaled']
        self.fn=[RectBivariateSpline(self.r,self.a,v,kx=3,ky=3)for v in np.moveaxis(self.data,2,0)]
        self.env=envelope()
    def __call__(self,d,x,y,relative=True):
        d=np.asarray(d);assert np.all((d>=self.r[0])&(d<=self.r[-1]))
        # Work in the positive quadrant and impose odd parity explicitly.
        ang=np.rad2deg(np.arctan2(abs(y),abs(x)))
        k=np.stack([f(d,ang,grid=False)for f in self.fn],axis=-1)
        k[...,2]*=np.sign(x)*np.sign(y)
        return k if relative else k*self.env(d)[...,[0,1,1,1]]
def as_mat(k):
    return k[...,[1,2,2,3]].reshape(k.shape[:-1]+(2,2))
def run():
    sys.path.insert(0,str(D))
    from spectral import Core
    core=Core(16,96.,True)
    env=envelope()
    rr=np.arange(49.,101.,.5);aa=np.arange(-5.,96.,2.5)
    rows=[];signed=np.empty((len(rr),len(aa),4))
    for row,d in enumerate(rr):
        for col,a in enumerate(aa):
            x=d*np.cos(np.deg2rad(a));y=d*np.sin(np.deg2rad(a))
            k=core.evaluate(x,y,n=64)
            if a in (0.,90.):k[2]=0.
            assert k[0]>0 and k[1]+k[3]<0
            signed[row,col]=k
            rows.append(dict(distance_um=d,azimuth_deg=a,k0_um_inv=k[0],kxx_um_inv=k[1],kxy_um_inv=k[2],kyy_um_inv=k[3]))
    ref=env(rr)
    scaled=signed/ref[:,None,[0,1,1,1]]
    assert np.max(abs(scaled))<1.00001
    np.savez_compressed('kernel.npz',r_um=rr,angle_deg=aa,scaled=scaled,signed=signed,radial_norm=ref)
    cwrite('samples.csv',rows)
    lut=Lookup(Path.cwd());tst=np.random.default_rng(20261219)
    rad=tst.uniform(49.95,100.,541);ang=tst.uniform(-np.pi,np.pi,len(rad))
    xx,yy=rad*np.cos(ang),rad*np.sin(ang)
    ref=np.array([core.evaluate(x,y,n=96)for x,y in zip(xx,yy)])
    def verify(r,x,y,Q):
        out=lut(r,x,y,False)
        E=as_mat(out)-as_mat(Q)
        e0=np.abs(out[:,0]/Q[:,0]-1.)
        e1=norm(E,2,axis=(1,2))/norm(as_mat(Q),2,axis=(1,2))
        sv=np.linalg.svd(as_mat(Q),compute_uv=False)
        ratio=sv[:,0]/sv[:,1]
        e2=e1*ratio
        assert np.max(e0)<1.e-5 and np.max(e1)<1.e-5 and np.max(e2)<5.e-4,(np.max(e0),np.max(e1),np.max(e2))
        return [dict(d_um=r[i],dx_um=x[i],dy_um=y[i],relative_0=e0[i],relative_operator=e1[i],
                   error_over_least_singular=e2[i],odd_condition=ratio[i])for i in range(len(x))]
    random=verify(rad,xx,yy,ref);cwrite('holdout.csv',random)
    rec=cread(REF);dx=np.array([float(r['dx_um'])for r in rec]);dy=np.array([float(r['dy_um'])for r in rec])
    R=np.hypot(dx,dy);assert min(R)>49.95 and max(R)<100.001
    Z=np.array([[float(t[k+'_um_inv'])for k in ('k0','kxx','kxy','kyy')]for t in rec])
    sites=verify(R,dx,dy,Z)
    for r,p in zip(sites,rec):r.update({q:p[q]for q in ('board','source','receiver','event')})
    cwrite('sites.csv',sites)
    cols=['relative_0','relative_operator','error_over_least_singular','odd_condition']
    stats={k:max(v[k] for v in random+sites)for k in cols}
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',RAD,REF,D/'spectral.py',D/'sem_board/meta.json',D/'sem_scan/methods.json']))
    items=[dict(board='all',section='interguide',kind='signed_orientation_'+name.split('.')[0],name=name,
             units='um, degrees, 1/um, dimensionless ratio',scope='conditional local parallel coupling, 49.95–100.00 um',
             tier='theory_signed_orientation',status='PARTIALLY_VALIDATED',
             notes='Signed (0, X, Y) field. Error refers to interpolation, not vector physics or along-track transfer.')for name in ('samples.csv','kernel.npz','holdout.csv','sites.csv')]
    jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(grid_rows=len(rows),grid_d_um=rr.tolist(),grid_azimuth_deg=aa.tolist(),tested_holdout=len(random),
      tested_real_co_sites=len(sites),maximum=stats,sem=core.meta,
      gauge='positive X-odd at +x, positive Y-odd at +y, in each common transported normal plane. Signed reciprocal direct coupling.',
      interpolation='Separate cubic splines of K0/k0max and Kodd/koddmax in radius and first-quadrant angle. Odd xy sign analytically restored.',
      absolute_valid=False))
if __name__=='__main__':run()

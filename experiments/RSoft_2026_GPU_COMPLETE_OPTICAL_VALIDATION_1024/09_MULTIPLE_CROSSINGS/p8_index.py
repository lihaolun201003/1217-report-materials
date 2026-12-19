"""Independent parsing of RSoft index / complex field exports and geometry checks."""
from p8_geometry import *
import numpy as np
def read_field(path):
    with Path(path).open('r',encoding='ascii') as f:
        f.readline();f.readline()
        nx,xa,xb,z,kind,*_=next(f).split()
        ny,ya,yb,*_=next(f).split()
        x=np.linspace(float(xa),float(xb),int(nx))
        y=np.linspace(float(ya),float(yb),int(ny))
        a=np.loadtxt(f).reshape(len(x),len(y),-1).transpose(1,0,2)
    if 'AMP_PHASE' in kind:e=a[:,:,0]*np.exp(1j*np.deg2rad(a[:,:,1]))
    elif 'REAL_IMAG' in kind:e=a[:,:,0]+1j*a[:,:,1]
    elif 'REAL_3D' in kind:e=a[:,:,0]
    else:raise ValueError(kind)
    assert np.isfinite(e).all()
    return x,y,e,float(z)
def check(label):
    rec=[]
    for ix in range(4):
        loc=JOBS/('idx_'+label+str(ix))
        s=jread(loc/'experiment.json');t=jread(loc/'task.json')
        assert sha(loc/'out.ipf')==t['outputs']['out.ipf']
        x,y,n,z=read_field(loc/'out.ipf')
        f=(n-1.5)/.0065
        assert abs(z-s['requested_z_um'])<.05
        for i,q in enumerate(s['expected']):
            a=q['x_um'];h=q['height_um']
            xs=abs(x-a)<5.;ys=abs(y-h)<5.
            core=f[np.ix_(ys,xs)]
            cx=float(np.sum(core*x[xs][None,:])/np.sum(core))
            cy=float(np.sum(core*y[ys][:,None])/np.sum(core))
            w=float(np.median(f[np.ix_(abs(y-h)<2,xs)].sum(axis=1))*(x[1]-x[0])*cos(q['tilt']))
            height=float(np.median(f[np.ix_(ys,abs(x-a)<2)].sum(axis=0))*(y[1]-y[0]))
            ok=max(abs(w-7.),abs(height-7.))<.003 and abs(cx-a)<.01 and abs(cy-h)<.01
            rec.append(dict(id=loc.name,sha256=t['outputs']['out.ipf'],local_arm=i+1,expected_x=a,expected_y=h,observed_x=cx,observed_y=cy,
                     tilt_rad=q['tilt'],z_um=z,normal_width_um=w,normal_height_um=height,geometry_pass=ok))
    save(Path.cwd()/'index.json',rec)
    print('geometry',label,len(rec),sum(r['geometry_pass'] for r in rec))
    assert all(r['geometry_pass'] for r in rec)
if __name__=='__main__':check(sys.argv[1])


"""Verify perpendicular 699/742 junction using the RSoft 2026 index export.
The primary and the transverse arms are offset in y by 10 um for direct observability.
"""
from p8_index import *
from math import pi
def main():
    data=[]
    for i in range(4):
        d=JOBS/('idx_Q'+str(i))
        r=jread(d/'experiment.json');t=jread(d/'task.json')
        assert t['state']=='COMPLETED' and t['inputs']['design.ind']==sha(d/'design.ind')==r['inputs']['design.ind']
        assert t['outputs']['out.ipf']==sha(d/'out.ipf')
        x,y,n,z=read_field(d/'out.ipf')
        f=(n-1.5)/.0065
        assert abs(z-r['requested_z_um'])<.05
        dy=float(y[1]-y[0]);dx=float(x[1]-x[0])
        active=bool(r['secondary_active'])
        for j,h in enumerate([-5.,5.]):
            cols=(abs(x)<4.5)if j==0 else ((abs(x)>5.4)&(abs(x)<9.))
            ys=abs(y-h)<4.5
            sub=f[np.ix_(ys,cols)]
            expected=(j==0 or active)
            w=None;cx=None
            if j==0:
                w=float(np.median(f[np.ix_(abs(y-h)<2.,cols)].sum(axis=1))*dx)
                cx=float(np.sum(sub*x[cols][None,:])/np.sum(sub))
            cy=float(np.sum(sub*y[ys][:,None])/np.sum(sub)) if expected and np.sum(sub)>1e-6 else None
            weight=np.sum(sub,axis=0)*dy
            if j==0:weight=weight[abs(x[cols])<2.]
            hh=float(np.median(weight))
            ok=(not expected and max(abs(weight))<.003)or(expected and max(abs(weight-7.))<.003 and cy is not None and abs(cy-h)<.01)
            if j==0:ok=ok and abs(cx)<.01 and abs(w-7.)<.003
            data.append(dict(id=d.name,sha256=t['outputs']['out.ipf'],local_arm=j+1,expected_x=0. if j==0 else None,
                expected_y=h,observed_x=cx,observed_y=cy,tilt_rad=0. if j==0 else -pi/2,z_um=z,
                normal_width_um=w,normal_height_um=hh,geometry_pass=bool(ok),expected_present=expected,
                through_length_lower_bound_um=6.7 if j==1 else None,through_length_upper_bound_um=7.3 if j==1 else None))
    save(Path.cwd()/'index.json',data)
    assert all(v['geometry_pass']for v in data),data
if __name__=='__main__':main()

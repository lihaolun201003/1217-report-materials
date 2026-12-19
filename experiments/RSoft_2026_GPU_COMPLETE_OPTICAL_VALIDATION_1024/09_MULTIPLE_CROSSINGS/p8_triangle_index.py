"""Compare raw 3-D BeamPROP XY material exports with exact circle bands."""
from p8_common import *
from p8_index import read_field
import numpy as np
def profile(m,xyz):
    x,y,z=xyz;f=m['frame'];lead=m['lead_um']
    centers=[(xc,zc+lead) for xc,zc in f['arc_centers_xz_um'].values()]
    return np.min([abs(np.hypot(x-xc,z-zc)-15000.) for xc,zc in centers],axis=0)
def zones(x,active):
    a=np.flatnonzero(np.diff(np.r_[False,active,False].astype(int)))
    return [[float(x[i]),float(x[j-1])]for i,j in zip(a[::2],a[1::2])]
def read(r):
    folder=ROOT.parent/r['cwd'];t=jread(folder/'task.json');m=jread(folder/'experiment.json')
    assert t['id']==r['id']and t['state']=='COMPLETED'and t['rc']==0 and not t['missing']
    assert t['inputs']['design.ind']==sha(folder/'design.ind')==r['design_sha']
    inp=folder/'out.ipf';assert sha(inp)==t['outputs']['out.ipf']
    x,y,n,z=read_field(inp);step=float(x[1]-x[0]);dy=float(y[1]-y[0])
    assert abs(z-m['requested_z_um'])<.001 and abs(step-.05)<1.e-6 and abs(dy-.1)<1.e-6
    xp=x[:,None]+np.linspace(-.5,.5,41)[None,:]*step
    sub=profile(m,(xp,y,z))
    d=profile(m,(x,y,z))
    ref=np.mean((sub<=3.5).astype(float),axis=1)
    fy=np.clip((3.5+dy/2-abs(y))/dy,0.,1.)
    raw=(n-1.5)/.0065
    center=np.median(raw[abs(y)<2.9,:],axis=0)
    binary_error=(center>.5)!=(d<3.5)
    mask=(abs(d-3.5)>.05)
    support_2d=fy[:,None]*ref[None,:]
    delta=raw-support_2d
    error=abs(delta).sum()*step*dy
    edge_discrepancy=float(np.max(abs(d[binary_error]-3.5)))if np.any(binary_error)else 0.
    interior_peak=float(np.max(abs(center[mask]-ref[mask])))
    gross=int(np.sum(mask&binary_error))
    good=gross==0 and interior_peak<.02 and error<.65
    stats=dict(id=r['id'],route=int(r['route']),section=m['section'],z_um=z,requested_z_um=m['requested_z_um'],
        x_extent=[x[0],x[-1]],dx=step,dy=dy,expected_ranges=zones(x,d<3.5),observed_ranges=zones(x,center>.5),
        prescribed_xspan_um=float(step*np.sum(ref)),measured_xspan_um=float(step*np.sum(center)),
        xspan_difference_um=float(step*np.sum(center-ref)),absolute_integrated_error_um2=float(error),
        signed_area_error_um2=float(np.sum(delta)*step*dy),center_discrepant_cells=int(np.sum(binary_error)),
        interior_discrepant_cells=gross,interior_peak_error=interior_peak,peak_normal_edge_distance_um=edge_discrepancy,
        normal_distance_tolerance_um=.05,area_tolerance_um2=.65,geometry_pass=bool(good),design_sha=r['design_sha'],ipf_sha=sha(inp))
    samples=[]
    for u,t1,t2,td in zip(x,ref,center,d):
        samples.append(dict(id=r['id'],z_um=z,x_um=u,predicted_fraction=t1,observed_fraction=t2,normal_distance_um=td))
    return stats,samples
def main():
    revised='--revised'in sys.argv
    folder=Path.cwd();assert folder.resolve()==(JOBS/('tri_index_final'if revised else'tri_index_read')).resolve()
    checks=[];data=[]
    for row in rows(ROOT/('triangle_690_revised_inputs.csv'if revised else'triangle_690_index_inputs.csv')):
        r,y=read(row);checks.append(r);data.extend(y)
    table(folder/'gates.csv',checks);table(folder/'profiles.csv.gz',data)
    summary=dict(program_sha=sha(Path(__file__)),geometry_sha=sha(ROOT/'triangle_690_geometry.json'),checked=len(checks),
        passed=sum(q['geometry_pass']for q in checks),worst_normal_edge_residual_um=max(q['peak_normal_edge_distance_um']for q in checks),
        max_integrated_error_um2=max(q['absolute_integrated_error_um2']for q in checks),
        all_pass=all(q['geometry_pass']for q in checks),scope='XY export only. No internal Yee tensor or fitted correction.')
    save(folder/'analysis.json',summary);print(summary)
if __name__=='__main__':main()


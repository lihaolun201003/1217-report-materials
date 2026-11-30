"""Sample the actual RSoft index profile through the R15 circular geometry."""
import math
import numpy as np

from convergence_runs import ROOT,basis,symbols
import run_rsoft as rs
from summarize import csv_table,field


if __name__=="__main__":
    rows=[]
    install=rs.install_path(None)
    modes=basis()
    h=700
    theta=math.acos(1-h/(2*rs.RADIUS))
    span=rs.RADIUS*math.sin(theta)
    for g in (.5,.35,.25,.2,.175,.125):
        for offset in (0,.5):
            for q in (.3,.8):
                z=100+q*span
                x=rs.RADIUS-math.sqrt(rs.RADIUS**2-(z-100)**2)
                xmin=-24+g*offset
                xmax=xmin+math.ceil((h+24-xmin)/g)*g
                design=rs.bpm_design(g,1,24,rise=h,project=True)
                design=symbols(design,{"boundary_min":xmin,"boundary_max":xmax,
                                       "boundary_min_y":xmin,
                                       "boundary_max_y":xmin+math.ceil((24-xmin)/g)*g})
                label=f"index_g{g:g}_o{offset:g}_z{q:g}"
                path=rs.run(install,"00_baseline_audit",label,"bsimw32",design,("out.ipf",),0,
                            {"index_profile":1,"domain_min":z,"domain_max":z,
                             "slice_display_mode":"DISPLAY_CONTOURMAPXY"},90,modes)
                if not path:
                    continue
                with (path/"out.ipf").open() as f:
                    header=f.read().splitlines()[:4]
                xx,yy,n=field(path/"out.ipf")
                delta=np.clip((n*n-rs.NCLAD**2)/((rs.NCLAD+rs.DELTA)**2-rs.NCLAD**2),0,None)
                exact_area=rs.CORE**2/math.sqrt(1-(q*span/rs.RADIUS)**2)
                rows.append(dict(height_um=h,projected_z_requested_um=z,expected_center_x_um=x,
                                 native_z=float(header[2].split()[3]),dx_um=g,offset_cell=offset,
                                 simulated_center_error_um=float(np.sum(delta*xx[None,:])/delta.sum()-x),
                                 sampled_core_area_um2=float(delta.sum()*(xx[1]-xx[0])*(yy[1]-yy[0])),
                                 expected_normal_core_projected_area_um2=exact_area,
                                 source=path.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"00_baseline_audit"/"circular_index_discretization.csv",rows)

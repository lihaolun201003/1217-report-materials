"""Probe actual CAD rasterization in the crossing and on the tilted core."""
import math

import numpy as np

from convergence_runs import ROOT, basis, symbols
from crossing import bpm_cross
from crossing_runs import fdtd_design
from run_rsoft import CORE, DELTA, NCLAD, install_path, run
from summarize import csv_table, field


def main():
    install = install_path(None)
    rows = []
    for solver in ("bsimw32", "fullwave"):
        for a in (45,90):
            if solver == "bsimw32" and a == 90:
                continue
            for grid in (.18,.15):
                for offset in (0,.5):
                    for cut in (0,5):
                        center = 26 / math.tan(math.radians(a)) if solver == "bsimw32" else 0
                        if solver == "bsimw32":
                            design = bpm_cross(a,grid,.35,24,True,0,True)
                            data = basis()
                            pad = 50
                        else:
                            design = fdtd_design(a,grid,20,10,2,120,(10,12,14),True,False,True)
                            data = None
                            pad = 20
                        design = design.split(b"time_monitor ",1)[0].split(b"launch_field ",1)[0] if solver == "fullwave" else design
                        design = symbols(design,dict(sim_tool="ST_BEAMPROP",boundary_min=-pad+offset*grid, boundary_max=pad+offset*grid))
                        opts = {"index_profile":1, "domain_min":center+cut, "domain_max":center+cut,
                                "slice_display_mode":"DISPLAY_CONTOURMAPXY"}
                        name = f"cad_{solver}_a{a}_g{grid:g}_o{offset:g}_z{cut}"
                        job = run(install,"01_fullwave_solver_audit",name,"bsimw32",design,("out.ipf",),0,
                                  opts,timeout=70,inputs=data)
                        if job is None:
                            continue
                        x,y,n = field(job/"out.ipf")
                        xi,yi = np.meshgrid(x,y)
                        n = np.real(n)
                        measured = np.maximum(0,(n*n-NCLAD**2)/((NCLAD+DELTA)**2-NCLAD**2))
                        frac = cut * math.sin(math.radians(a))
                        projected = CORE / abs(math.cos(math.radians(a))) if a != 90 else math.inf
                        analytic = (abs(yi)<=CORE/2) & ((abs(xi)<=CORE/2) |
                                   (abs(xi*math.cos(math.radians(a))-frac)<=CORE/2))
                        h = (x[1]-x[0])*(y[1]-y[0])
                        with (job/"out.ipf").open() as f:
                            z = float(f.read().splitlines()[2].split()[3])
                        rows.append(dict(geometry_template=solver,index_engine="BeamPROP CAD",angle_deg=a,grid_um=grid,shift=offset,cut_relative_um=cut,
                                         native_z_um=z,projected_core_width_um=projected if a!=90 else None,
                                         peak_index=float(np.max(n)),center_index=float(n[np.argmin(abs(y)), np.argmin(abs(x))]),
                                         integrated_native_equivalent_area_um2=float(measured.sum()*h),
                                         integrated_analytic_sample_area_um2=float(analytic.sum()*h),
                                         source=job.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"01_fullwave_solver_audit"/"index_rasterization.csv",rows)


if __name__=="__main__":
    main()



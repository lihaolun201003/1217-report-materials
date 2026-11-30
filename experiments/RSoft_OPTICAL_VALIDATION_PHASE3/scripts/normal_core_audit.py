"""Sample a transverse RSoft slice to audit normal core width."""
import argparse
import math

import numpy as np

from convergence_runs import ROOT, basis
from real_crossing import design, select
from run_rsoft import DELTA, NCLAD, install_path, run
from summarize import csv_table, field, native_files
from reduce_crossings import table


def area(path):
    x,y,n=field(path)
    norm=np.maximum(0,(np.real(n)**2 - NCLAD**2)/((NCLAD+DELTA)**2-NCLAD**2))
    return float(norm.sum()*(x[1]-x[0])*(y[1]-y[0]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("routes")
    a=p.parse_args()
    from pathlib import Path
    real={r["event_id"]:r for r in select(Path(a.routes))}
    runs=dict(native_files("01_fullwave_solver_audit"))
    rows=[]
    for key, job in runs.items():
        if key.startswith("normal_"):
            rows.append(dict(model="normal_core_BPM_straight",case=key,area_um2=area(job/"out.ipf"),
                             source=job.relative_to(ROOT).as_posix()))
    install=install_path(None)
    for rr in table(ROOT/"06_real_geometry_crossing"/"representatives.csv"):
        r=real[rr["event_id"]]
        theta=math.radians(abs(r["theta_b_deg"]))
        z=26/math.tan(theta)+8
        for curved,normal,model in ((False,False,"legacy_straight_reference"),
                                    (False,True,"normal_straight_reference"),
                                    (True,True,"curved_reference")):
            key=f"actual_index_e{r['event_id']}_{int(curved)}" + ("_normal" if normal and not curved else "")
            mdl=design(r,.15,.35,25,True,curved,normal)
            job=run(install,"01_fullwave_solver_audit",key,"bsimw32",mdl,("out.ipf",),0,
                    {"index_profile":1,"domain_min":z,"domain_max":z,
                     "slice_display_mode":"DISPLAY_CONTOURMAPXY"},timeout=80,inputs=basis())
            if job:
                rows.append(dict(model=model,
                                 case=key,angle_deg=math.degrees(theta),area_um2=area(job/"out.ipf"),
                                 source=job.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"01_fullwave_solver_audit"/"normal_core_check.csv",rows)


if __name__=="__main__":
    main()



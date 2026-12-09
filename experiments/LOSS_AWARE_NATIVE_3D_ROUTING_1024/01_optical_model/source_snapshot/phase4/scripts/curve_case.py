"""Smallest-angle G4 arc pair, using the frozen Phase 3 arc construction."""
import math
from pathlib import Path
import re

from runtime import P3, ROOT
from run_rsoft import CORE, arc, run, segment
from beamprop_normal_core import bpm_cross, remove_phase
from real_crossing import arc_endpoints
from reduce_crossings import table


def design(row,grid,curved,pair):
    theta=math.radians(float(row["theta_b_deg"]))
    half=26/math.tan(abs(theta))
    text=bpm_cross(abs(math.degrees(theta)),grid,.35,25,pair,0,True).decode("ascii")
    for i,(slope,side) in enumerate(((0.,"a"),(theta,"b")),1):
        k=float(row[f"kappa_{side}_um_inv"]) if curved else 0
        (x0,z0,t0),(x1,z1,t1)=arc_endpoints(slope,k,half)
        ell=abs(math.radians(t1-t0)/k) if k else math.hypot(x1-x0,z1-z0)
        if ell*.55>float(row[f"available_{side}_um"]) or max(abs(x0),abs(x1))>33:
            raise ValueError("Arc leaves the qualified local source segment or the transverse clear span")
        projected=CORE/math.cos(slope)
        extra=arc(1/abs(k),t0,t1) if k else f"\tbegin.width = {projected:.12f}\n\tend.width = {projected:.12f}\n"
        if i==2 and not pair:
            extra+="\tprofile_type = PROF_INACTIVE\n"
        text,count=re.subn(rf"(?ms)^segment {i}\n.*?^end segment",
                           lambda _:segment(i,x0,z0,x1,z1,extra),text)
        if count!=1:
            raise ValueError("Unexpected source segment inventory")
    return remove_phase(text.encode("ascii"))


def main():
    row=next(r for r in table(P3/"06_real_geometry_crossing/local_frames.csv") if r["event_id"]=="581")
    refs=P3/"00_baseline_audit/reference_fields"
    inputs={f"basis{i}.dat":(refs/f"basis{i}.dat").read_bytes() for i in range(3)}
    install=Path(r"C:/Synopsys/PhotonicSolutions/2020.03/RSoft")
    for grid in (.25,.175):
        for curved in (False,True):
            for pair in (False,True):
                name=f"e581_g{grid:g}_{'arc' if curved else 'linear'}_{'pair' if pair else 'control'}"
                if not run(install,"02_crossing_crosstalk",name,"bsimw32",design(row,grid,curved,pair),
                           ("out.mon","out.fld"),0,{"monitor_step_size":4,"num_threads":2},
                           timeout=450,inputs=inputs,estimated_bytes=110*2**20):
                    return


if __name__ == "__main__":
    main()

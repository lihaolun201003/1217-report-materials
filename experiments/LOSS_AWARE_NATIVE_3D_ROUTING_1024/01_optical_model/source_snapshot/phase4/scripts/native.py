"""Bounded new native cases, with cross-phase input-hash deduplication."""
import argparse
import hashlib
import json
from pathlib import Path

from runtime import ROOT, P3
import run_rsoft as rs
from beamprop_normal_core import bpm_cross, normal_width, remove_phase
from convergence_runs import symbols
from crossing_runs import fdtd_design
from normalization import main as normalize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplement", action="store_true")
    args = parser.parse_args()
    normalize()
    install = Path(r"C:/Synopsys/PhotonicSolutions/2020.03/RSoft")
    binaries = json.loads((P3/"logs/environment.json").read_text(encoding="utf-8"))["solvers"]
    for name in ("bsimw32", "fullwave", "fwmpirun"):
        if rs.digest(install/"bin"/f"{name}.exe") != binaries[name]["sha256"]:
            raise ValueError(f"Frozen solver binary changed: {name}")
    frozen = []
    project = ROOT.parents[1]
    for prior in (P3, ROOT.parent/"RSoft_OPTICAL_VALIDATION_PHASE2",
                  project/"仿真"/"RSoft_OPTICAL_VALIDATION_1024"):
        for path in prior.rglob("execution.json"):
            old = json.loads(path.read_text(encoding="utf-8"))
            if old.get("success") and old.get("parameters"):
                frozen.append(old["parameters"])
    refs = P3/"00_baseline_audit"/"reference_fields"
    scalar = {f"basis{i}.dat": (refs/f"basis{i}.dat").read_bytes() for i in range(3)}
    ledger = []

    def solve(name, solver, design, outputs, options, inputs, mpi, estimate):
        params = dict(input_sha256=hashlib.sha256(design).hexdigest(), options=options,
                      solver_sha256=binaries[solver]["sha256"],
                      auxiliary_sha256={key: hashlib.sha256(value).hexdigest() for key, value in inputs.items()})
        duplicate = any(all(old.get(k) == v for k,v in params.items()) for old in frozen)
        result = None if duplicate else rs.run(install,"02_crossing_crosstalk",name,solver,design,outputs,
                                              0,options,timeout=1250,inputs=inputs,mpi=mpi,
                                              estimated_bytes=estimate*2**20)
        ledger.append(dict(case=name, status="frozen_duplicate" if duplicate else
                           "ready" if result else "no_complete_output",
                           source=result.relative_to(ROOT).as_posix() if result else None))
        rs.write_json(ROOT/"logs"/("native_supplement_checkpoint.json" if args.supplement else "native_checkpoint.json"), ledger)
        return bool(result) or duplicate

    bpm_plan = ((15,.10,.35,24),(25,.175,.35,24),(25,.125,.35,24),
                (25,.175,.175,24),(25,.175,.35,30),(30,.10,.35,24))
    for angle, grid, step, pad in (() if args.supplement else bpm_plan):
        for present in (False, True):
            name = f"a{angle}_g{grid:g}_z{step:g}_p{pad}_pa2_" + ("pair" if present else "control")
            model = remove_phase(normal_width(bpm_cross(angle,grid,step,pad,present,0,True),angle))
            if not solve(name,"bsimw32",model,("out.mon","out.fld"),
                         {"monitor_step_size":4,"num_threads":2},scalar,1,110):
                break
    main_plan = ((35,15,20,18),(40,15,20,18),(55,12,18,17),(65,12,18,17),(80,12,18,17),(85,12,18,17))
    extra = ((50,12,18,17),(64.320711,12,18,17),(70,12,18,17))
    for angle, distance, pad, xpad in (extra if args.supplement else main_plan):
        for present in (False, True):
            name = f"fw_a{angle}_g0.24_d{distance}_" + ("pair" if present else "control")
            model = fdtd_design(angle,.24,pad,8,2,145,(distance,),present,False,True)
            model = symbols(model, {"boundary_min":-xpad,"boundary_max":xpad,
                                   "boundary_min_y":0,"fdtd_bc_bottom":"FDTD_BC_SYMMETRIC"})
            if not solve(name,"fullwave",model,("out.tmn",),{}, {},4,385):
                break


if __name__ == "__main__":
    main()

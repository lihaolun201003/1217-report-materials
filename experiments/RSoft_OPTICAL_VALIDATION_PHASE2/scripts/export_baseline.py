"""Verify the prior experiment and export immutable reference inputs used by Phase 2."""
import json
from pathlib import Path
import shutil

from convergence_runs import ROOT,BASE
import run_rsoft as rs
from summarize import basis_inputs


def main():
    out=ROOT/"00_baseline_audit"
    record=json.loads((BASE/"MANIFEST.json").read_text(encoding="utf-8"))["files"]
    for rel,m in record.items():
        path=BASE/rel
        if not path.is_file() or path.stat().st_size!=m["bytes"] or rs.digest(path)!=m["sha256"]:
            raise ValueError(f"Phase 1 input has changed: {rel}")
    r=rs.install_path(None)
    rs.write_json(out/"verified_phase1_manifest.json",{
        "file_count":len(record),"bytes":sum(v["bytes"] for v in record.values()),
        "original_manifest_sha256":rs.digest(BASE/"MANIFEST.json"),
        "rsoft_programs":{n:rs.digest(r/"bin"/f"{n}.exe") for n in ("bsimw32","femsim","fullwave","fwmpirun")}})
    status,=(BASE/"01_mode_analysis"/"g0.25_p24").glob("*/success.json")
    native=status.parent/json.loads(status.read_text(encoding="utf-8"))["attempt"]
    fields=out/"reference_fields"
    fields.mkdir(exist_ok=True)
    for name,data in basis_inputs(native).items():
        (fields/name).write_bytes(data)
    for i in range(6):
        for component in ("ex","ey","ez","hx","hy","hz"):
            shutil.copyfile(native/f"out_{component}.m{i:02d}",fields/f"mode_{component}.m{i:02d}")
    bd=out/"reference_geometry"
    bd.mkdir(exist_ok=True)
    for n in ("routes_geometry.csv","transition_geometry.csv","crossings_geometry.csv","geometry_audit.json",
              "planar_arc_geometry.csv"):
        shutil.copyfile(BASE/"08_board_prediction"/n,bd/n)
    for branch,n in (("03_bending_loss","bend_arc_loss_envelope.csv"),("06_crossing","bpm_crossing.csv"),
                     ("06_crossing","fullwave_pilot.csv"),("05_s_bend_loss","transmission.csv")):
        shutil.copyfile(BASE/branch/n,bd/f"phase1_{n}")


if __name__=="__main__":
    main()

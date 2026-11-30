"""Audit experiment inputs and all cached native crossing project/monitor bytes."""
import argparse
from collections import Counter
import json
from pathlib import Path

from convergence_runs import ROOT, BASE
from run_rsoft import digest, write_json
from summarize import csv_table


def audit(root, name, groups):
    manifest = json.loads((root / "MANIFEST.json").read_text(encoding="utf-8"))["files"]
    rows = []
    for rel, record in manifest.items():
        path = Path(rel)
        if path.parts[0] not in groups or len(path.parts) < 3 or "cross" not in path.parts[0]:
            continue
        if path.name not in {"design.ind","out.mon","out.tmn","execution.json","success.json","stderr.log"}:
            continue
        target = root / path
        if not target.is_file() and not record["in_repository"]:
            rows.append(dict(stage=name, path=rel, bytes=record["bytes"], sha256=record["sha256"],
                             status="archive_required"))
            continue
        verified = (target.is_file() and target.stat().st_size == record["bytes"] and
                    digest(target) == record["sha256"])
        rows.append(dict(stage=name, path=rel, bytes=record["bytes"], sha256=record["sha256"],
                         status="verified" if verified else "missing_or_changed"))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1", type=Path, default=BASE)
    p.add_argument("--phase2", type=Path, default=ROOT.parent / "RSoft_OPTICAL_VALIDATION_PHASE2")
    a = p.parse_args()
    out = ROOT / "00_baseline_audit"
    rows = audit(a.phase1, "Phase1", {"06_crossing"}) + audit(
        a.phase2, "Phase2", {"02_crossing_loss","03_crossing_crosstalk"})
    csv_table(out / "baseline_native_hashes.csv", rows)
    previous = {
        "phase2_sbend_cases.csv": "01_s_bend_convergence/all_cases.csv",
        "phase2_fullwave.csv": "03_crossing_crosstalk/fullwave_convergence.csv",
        "phase2_beamprop.csv": "02_crossing_loss/bpm_convergence.csv",
        "phase2_crossing_summary.csv": "crossing_final.csv",
    }
    whole = json.loads((a.phase2/"MANIFEST.json").read_text(encoding="utf-8"))["files"]
    previous.update({p.relative_to(out).as_posix():p.relative_to(out.parent).as_posix()
                     for folder in ("reference_fields","reference_geometry") for p in (out/folder).iterdir()})
    found = {copied: digest(out/copied) for copied in sorted(previous)}
    for copied, original in previous.items():
        if found[copied] != whole[original]["sha256"]:
            raise ValueError(f"Reference diverged from Phase 2 manifest: {copied}")
    counts = Counter((r["stage"],r["status"]) for r in rows)
    write_json(out / "baseline_status.json",
               {"native_counts": {"/".join(k):v for k,v in counts.items()},
                "pinned_phase2_commit": "c32fa7c7eb32b208424721aaa2611d5937c2359f",
                "reference_sha256": found, "native_hash_audit_all_local": all(r["status"]=="verified" for r in rows)})
    if any(r["status"] == "missing_or_changed" for r in rows):
        raise ValueError("One or more published native artifacts changed")


if __name__ == "__main__":
    main()


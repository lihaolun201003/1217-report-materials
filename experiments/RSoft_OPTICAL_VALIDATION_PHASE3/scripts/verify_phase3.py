"""Verify published Phase 3 provenance, geometry counts and evidence classifications."""
import argparse
from collections import Counter
import json
from pathlib import Path

from convergence_runs import ROOT
from reduce_crossings import table
from run_rsoft import digest


def verify(root,published):
    mfile=root/"MANIFEST.json"
    if mfile.is_file():
        manifest=json.loads(mfile.read_text(encoding="utf-8"))
        for rel,e in manifest["files"].items():
            if published and not e["in_repository"]:
                continue
            file=root/rel
            if not file.is_file() or file.stat().st_size!=e["bytes"] or digest(file)!=e["sha256"]:
                raise ValueError(f"Published/archived artifact failed verification: {rel}")
    cross=table(root/"crossing_geometry_classification.csv")
    unique={tuple(sorted((r["route_a"],r["route_b"]))) for r in cross}
    assert len(cross)==1283 and len(unique)==1221 and len({r["event_id"] for r in cross})==1283
    assert all(r["nearest_straight_reference"] for r in cross)
    assert all(r["tangent_a_x"] and r["tangent_b_y"] for r in cross)
    assert all(5<=float(r["angle_deg"])<=90 for r in cross)
    board=sum(1 for r in table(root/"08_board_prediction"/"board_engineering_budget.csv"))
    summary=json.loads((root/"board_summary.json").read_text(encoding="utf-8"))
    assert board==summary["routes"]==1024 and summary["crossing_events"]==1283
    assert not summary["matrix_ready"] and not (root/"crosstalk_matrix.npz").exists()
    engineering_path = root/"08_board_prediction"/"board_crossing_engineering_budget.csv"
    if engineering_path.is_file():
        engineering = table(engineering_path)
        events = table(root/"08_board_prediction"/"crossing_event_engineering_estimates.csv")
        pairs = table(root/"08_board_prediction"/"board_direct_xt_pairs.csv")
        angles = table(root/"crossing_engineering_database.csv")
        assert len(engineering) == len({r["route_id"] for r in engineering}) == 1024
        assert len(events) == len({(r["event_id"], r["aggressor"], r["scope"]) for r in events}) == 5132
        assert len(pairs) == len({(r["aggressor"], r["victim"], r["scope"]) for r in pairs}) == 4884
        assert len(angles) == 21
        for r in engineering:
            if int(r.get("guided_relative_scenario_missing_events") or 0):
                assert not r["guided_relative_scenario_board_il_db"]
            for scope in ("fund", "guided"):
                if int(r[f"{scope}_crossing_il_missing_events"]):
                    assert not r[f"{scope}_engineering_il_complete_for_crossings_db"]
                if int(r[f"{scope}_direct_xt_missing_events"]):
                    assert not r[f"{scope}_direct_xt_complete_incoherent_db"]
    db=table(root/"crossing_database.csv")
    assert len({float(r["angle_deg"]) for r in db if r["structure"]=="line_line"})>=24
    for r in db:
        source=r["source"]
        if source.startswith(("phase1:","phase2:")):
            continue
        if source and not (root/source/"design.ind").is_file():
            raise ValueError(f"Unknown native source: {source}")
        if r["solver"]=="BeamPROP normal core" and r["backward_xt_db"]:
            raise ValueError("Unidirectional BPM result has backward XT")
        if r["solver"].startswith("FullWAVE") and r["scope"] == "guided":
            if r["raw_il_db"] or r["forward_xt_db"] or r["backward_xt_db"]:
                raise ValueError("Uncalibrated native guided power reached the evidence database")
        if r["solver"].endswith("legacy geometry") and r["il_status"]!="legacy_geometry_excluded":
            raise ValueError("Legacy projection width cannot feed the corrected database")
    print(f"Verified {len(cross)} frozen events, {len(unique)} unique pairs and {board} budget routes.")
    print(Counter(r["il_status"] for r in db))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--published-only",action="store_true")
    a=p.parse_args()
    verify(a.root,a.published_only)


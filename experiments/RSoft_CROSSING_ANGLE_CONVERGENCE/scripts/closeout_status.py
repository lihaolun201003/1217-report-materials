
#!/usr/bin/env python3
"""Generate the case disposition and the hash-based scientific coverage audit."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path


P0 = "04_mesh_convergence/finalization/p0_final_case_audit.jsonl"
P1 = "03_fullwave_angle_sweep/finalization"
P2 = "02_beamprop_angle_sweep/p2_queue.csv"
P3 = "06_boundary_time_port_controls"
P4 = "07_solver_comparison"
CSV_FIELDS = ("phase", "case_id", "solver", "angle_deg", "grid_um", "group", "historical_status",
              "closeout_status", "reason", "pair_identity_sha256", "evidence")


def read_csv(root: Path, name: str):
    with (root / name).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def read_json(root: Path, name: str):
    return json.loads((root / name).read_text(encoding="utf-8-sig"))


def signature(solver, *components) -> str:
    if not all(components):
        return ""
    return hashlib.sha256("|".join((solver, *components)).encode()).hexdigest()


def ff_signature(variants):
    keys = []
    for role in ("control", "pair"):
        variant = variants.get(role, {})
        keys.extend((variant.get("input_sha256"), variant.get("output_sha256", {}).get("out.tmn")))
    return signature("FullWAVE", *keys)


def case(phase, case_id, solver, angle_deg, grid_um, group, original, closeout, reason, evidence, identity=""):
    return dict(zip(CSV_FIELDS, (phase, case_id, solver, angle_deg, grid_um, group, original,
                                 closeout, reason, identity, evidence)))


def p0_rows(root: Path):
    meta = read_json(root, "simulation_manifest.json")
    variants = {r["case_id"]: r.get("variants", {}) for r in meta["cases"]}
    for line in (root / P0).read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        case_id = row["case_id"]
        yield case(
            "P0", case_id, "FullWAVE", row["angle_deg"], row["grid_um"], "mesh",
            row["archived_matrix_status"], row["final_case_status"], row.get("reason", ""), P0,
            ff_signature(variants[case_id]),
        )


def p1_rows(root: Path):
    handoff = {}
    for row in read_csv(root, P1 + "/p1_fit_handoff.csv"):
        chosen = row["case_id"]
        values = [row[f"{role}_{kind}_sha256"]
                  for role in ("control", "pair") for kind in ("input", "native_tmn")]
        candidate = signature("FullWAVE", *values)
        if handoff.setdefault(chosen, candidate) != candidate:
            raise ValueError(f"Inconsistent native identity for {chosen}")
    path = P1 + "/p1_case_disposition.csv"
    for row in read_csv(root, path):
        yield case(
            "P1", row["case_id"], "FullWAVE", row["angle_deg"], row["grid_um"], row["series"],
            row["observed_status"], row["disposition"], row["reason"], path, handoff.get(row["case_id"], ""),
        )


def p2_rows(root: Path):
    for number, row in enumerate(read_csv(root, P2), 2):
        values = [row[f"{role}_{kind}_sha256"]
                  for role in ("control", "pair") for kind in ("design", "monitor")]
        source = ("historical_phase3_pair" if row["control_status"] == "phase3_native"
                  else "current_study_native_pair")
        yield case(
            "P2", f"{row['stage']}:row{number}", "BeamPROP", row["angle_deg"], row["grid_um"],
            row["stage"], row["state"], "observed_paired_native", source, P2,
            signature("BeamPROP", *values),
        )


def p3_rows(root: Path):
    attempts = {r["reference"]: r for r in read_csv(root, P3 + "/p3_closeout_attempts.csv")}
    path = P3 + "/p3_closeout_cases.csv"
    for row in read_csv(root, path):
        values = []
        for attempt in (row["matching_control_attempt"], row["crossing_attempt"]):
            meta = attempts.get(attempt, {})
            values.extend((meta.get("input_sha256"), meta.get("out_tmn_sha256")))
        yield case(
            "P3", row["case_id"], "FullWAVE", row["angle_deg"], row["grid_um"], row["group"],
            row["native_status"], row["closeout_status"], row["reason"], path,
            signature("FullWAVE", *values),
        )


def p4_rows(root: Path):
    path = P4 + "/p4_long_domain_disposition.csv"
    for row in read_csv(root, path):
        yield case("P4", row["condition_id"], "FullWAVE", row["angle_deg"], row["grid_um"],
                   "long_domain", row["previous_scope"], row["disposition"], row["reason"], path)
    path = P4 + "/p4_final_angle_audit.csv"
    for row in read_csv(root, path):
        angle = row.get("angle_deg") or row.get("angle")
        yield case("P4", f"cross_solver@{angle}", "BeamPROP/FullWAVE", angle, "",
                   "cross_solver", "historical_native_reuse", "archive_comparison_only",
                   "FullWAVE is available at 40 and 45 degrees. Shared registered measurement acceptance remains open.", path)


def p5_rows(root: Path):
    yield case("P5", "native_modal_mechanism_audit", "BeamPROP/FullWAVE", "", "",
               "interpretation", "historical_native_reuse", "closed_evidence_and_hypotheses",
               "23 lines of evidence and ten offline native reductions. No new solve.",
               "08_physical_mechanism/P5_EVIDENCE.csv")


def p6_rows(root: Path):
    path = "09_curve_fitting/engineering_model.json"
    for item in read_json(root, path)["segments"]:
        yield case("P6", item["segment_id"], item["solver"], "", item.get("grid_um", ""),
                   item["mode_scope"], "trained_on_audited_native_angles", item["status"],
                   f"{item['angle_min_deg']} to {item['angle_max_deg']} degrees; no extrapolation", path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.study
    sources = (p0_rows, p1_rows, p2_rows, p3_rows, p4_rows, p5_rows, p6_rows)
    rows = [row for reader in sources for row in reader(root)]
    with (root / "EXPERIMENT_STATUS.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=CSV_FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = {}
    accepted = set()
    for phase in ("P0", "P1", "P2", "P3", "P4", "P5", "P6"):
        group = [r for r in rows if r["phase"] == phase]
        status = Counter(row["closeout_status"] for row in group)
        signatures = {r["pair_identity_sha256"] for r in group if r["pair_identity_sha256"]}
        previous_shared = signatures & accepted
        verified = {r["pair_identity_sha256"] for r in group if r["pair_identity_sha256"] and
                    r["closeout_status"] in {"retained_verified", "accepted_matched",
                                             "observed_paired_native", "strict_reuse"}}
        accepted.update(verified)
        summary[phase] = {
            "condition_or_planning_rows": len(group), "dispositions": status,
            "unique_pairs_with_native_hashes": len(signatures),
            "native_pairs_also_in_prior_accepted_groups": len(previous_shared),
            "unique_verified_matched_pairs": len(verified),
        }
    (root / "evidence" / "case_status_summary.json").write_text(json.dumps({
        "scope": "Pair identities represent ordered, role-specific native input and monitor hashes. Planning rows and historical pairs may recur across stages.",
        "phases": summary,
        "unique_verified_matched_pairs_p0_to_p3": len(accepted),
    }, indent=2) + "\n", encoding="utf-8")
    print(f"Indexed {len(rows)} candidate, experiment and control rows")


if __name__ == "__main__":
    main()

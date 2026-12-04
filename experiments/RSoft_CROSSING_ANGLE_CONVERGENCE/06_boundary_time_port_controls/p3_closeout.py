"""Record the narrowed P3 closeout from existing hashed evidence without scheduling work."""
import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path

from p3_archived_port_audit import require, verify_file
from p3_coordinator_envelope import NATIVE, OUTPUT, prep

HERE = Path(__file__).resolve().parent
TIME_CASE = "a60_g0.24_time_1.5"
ROLES = ("control", "pair")
CASE_FIELDS = (
    "case_id", "group", "factor", "level", "angle_deg", "grid_um", "historical_population",
    "closeout_status", "native_status", "joint_screen", "reason", "source_index",
    "matching_control_attempt", "crossing_attempt", "archive_diagnostic_case",
)
ATTEMPT_FIELDS = (
    "reference", "source_phase", "case_ids", "roles", "uses", "counted_in_p3_native_seconds",
    "wall_seconds", "execution_sha256", "input_sha256", "out_tmn_sha256", "native_log_sha256",
)
GROUPS = {
    "baseline": "reference", "lattice_phase_xz": "grid_shift", "yaw_deg": "rotation",
    "conformal_mesh": "interface_discretization", "index_diagnostic": "interface_discretization",
    "stop_multiplier": "termination", "pml_um": "pml", "domain_multiplier": "domain",
    "y_boundary": "symmetry_boundary", "monitor_distance_um": "ports", "monitor_aperture_um": "ports",
    "complex_field_capture": "ports", "port_coordinates": "ports", "mode_projection": "ports",
    "power_normalization": "ports",
}
GROUP_FIELDS = (
    "group", "registered_history", "closed_unrun", "strict_reuse_rows",
    "native_pairs_completed", "joint_screen_failed", "extra_port_diagnostic_reuses",
)


def load(path):
    return json.loads(path.read_bytes())


def ref(info):
    return f"{info['root']}:{info['attempt']}"


def normalized_original(info):
    return dict(root=info["root"], attempt=info["relative_attempt"],
                files_sha256={"design.ind": info["design_sha256"], "out.tmn": info["trace_sha256"],
                              "log.txt": info["log_sha256"]})


def inventory(envelope, ports, time):
    entries = []

    def add(reference, source, cid, role, use):
        entries.append((reference, source, cid, role, use))

    for cid, archived in ports["native_pairs"].items():
        for role in ROLES:
            add(normalized_original(archived[role]), archived["source"], cid, role, "archived_port_diagnostic")
    for cid, row in envelope["cases"].items():
        if row["readiness"] == "verified_reuse":
            for role in ROLES:
                add(row["roles"][role]["archived_attempt"], "P0", cid, role, "strict_p0_reuse")
    for role in ROLES:
        add(time["evidence"]["baseline"][role], "P0", TIME_CASE, role, "time_control_baseline")
        add(time["evidence"]["extended"][role], "P3", TIME_CASE, role, "time_control_extended")
    return entries


def attempt_rows(entries, roots):
    dedup = {}
    for info, source, cid, role, use in entries:
        relative = Path(info["attempt"])
        require(not relative.is_absolute() and ".." not in relative.parts, f"Unsafe archive path {relative}")
        directory = (roots[info["root"]] / relative).resolve(strict=True)
        if directory not in dedup:
            meta_path = directory / "execution.json"
            raw = meta_path.read_bytes()
            data = json.loads(raw)
            files = info["files_sha256"]
            for filename in ("design.ind", "out.tmn", "log.txt"):
                verify_file(directory / filename, files[filename])
            require(data["success"] and data["return_code"] == 0
                    and data["parameters"]["input_sha256"] == files["design.ind"],
                    f"Invalid successful execution metadata {meta_path}")
            elapsed = Decimal(str(data["time_s"]))
            require(elapsed.is_finite() and elapsed > 0, f"Missing actual runtime {meta_path}")
            dedup[directory] = dict(reference=ref(info), source_phase=source, case_ids=set(), roles=set(),
                                    uses=set(), counted_in_p3_native_seconds="yes" if source == "P3" else "no",
                                    wall_seconds=elapsed, execution_sha256=prep.digest(raw),
                                    input_sha256=files["design.ind"], out_tmn_sha256=files["out.tmn"],
                                    native_log_sha256=files["log.txt"])
        item = dedup[directory]
        require(item["source_phase"] == source and item["reference"] == ref(info), "Conflicting native attempt provenance")
        for field, filename in (("input_sha256", "design.ind"), ("out_tmn_sha256", "out.tmn"),
                                ("native_log_sha256", "log.txt")):
            require(item[field] == info["files_sha256"][filename], f"Mismatched archive reference {cid}/{role}")
        if "execution_sha256" in info:
            require(item["execution_sha256"] == info["execution_sha256"], f"Execution hash changed {cid}/{role}")
        if info.get("execution_seconds") is not None:
            require(item["wall_seconds"] == Decimal(str(info["execution_seconds"])), "Archived runtime changed")
        item["case_ids"].add(cid)
        item["roles"].add(role)
        item["uses"].add(use)
    rows = sorted(dedup.values(), key=lambda r: (r["source_phase"], r["reference"]))
    for item in rows:
        for f in ("case_ids", "roles", "uses"):
            item[f] = "|".join(sorted(item[f]))
    return rows


def case_rows(envelope, archived, time):
    results = []
    for cid, row in envelope["cases"].items():
        source = "p3_coordinator_envelope.json"
        status, native, joint = "closed_unrun", "no_native_attempt", "unmeasured"
        explanation = row["readiness"]
        references = {}
        if cid == TIME_CASE:
            status, native, joint = "native_complete_joint_screen_failed", "completed_pair", "failed_8_and_12_um_fund"
            explanation = "10 um IL screen passed; all directional XT below conditional resolution"
            references = time["evidence"]["extended"]
            source = "p3_time_60_g024_acceptance.json"
        elif row["readiness"] == "verified_reuse":
            status, native, joint = "strict_reuse", "archived_p0_pair", "baseline_or_alias"
            explanation = ("default conformal baseline alias" if row["factor"] == "conformal_mesh"
                           else "verified paired physical baseline")
            references = {role: row["roles"][role]["archived_attempt"] for role in ROLES}
        results.append(dict(
            case_id=cid, group=GROUPS[row["factor"]], factor=row["factor"], level=row["level"],
            angle_deg=row["angle_deg"], grid_um=row["grid_um"], historical_population=row["population"],
            closeout_status=status, native_status=native, joint_screen=joint,
            reason=explanation, source_index=source,
            matching_control_attempt=ref(references["control"]) if references else "",
            crossing_attempt=ref(references["pair"]) if references else "",
            archive_diagnostic_case=row["baseline_id"] if row["baseline_id"] in archived else "",
        ))
    return results


def group_rows(cases, archived_count):
    totals = []
    for group in dict.fromkeys(GROUPS.values()):
        group_cases = [r for r in cases if r["group"] == group]
        counter = Counter(r["closeout_status"] for r in group_cases)
        totals.append(dict(group=group, registered_history=len(group_cases),
                           closed_unrun=counter["closed_unrun"], strict_reuse_rows=counter["strict_reuse"],
                           native_pairs_completed=counter["native_complete_joint_screen_failed"],
                           joint_screen_failed=counter["native_complete_joint_screen_failed"],
                           extra_port_diagnostic_reuses=archived_count if group == "ports" else 0))
    return totals


def save(name, rows, fields, write):
    result = prep.records_csv(rows, fields)
    path = HERE / f"p3_closeout_{name}.csv"
    if write:
        path.write_bytes(result.encode())
    else:
        require(path.read_text(encoding="utf-8") == result, f"Closeout snapshot differs: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--p1-runs", type=Path, required=True)
    parser.add_argument("--p3-runs", type=Path, default=NATIVE / "runs",
                        help="path to original P3 native runs for hash verification")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    time = load(HERE / "p3_time_60_g024_acceptance.json")
    require(time["acceptance"]["all_sampled_planes_relative_il"] == "exceeds"
            and time["acceptance"]["declared_geometry_and_single_factor"] == "verified",
            "The closeout decision requires the verified time-control results")
    archive = load(HERE / "p3_archived_port_evidence.json")
    envelope = load(OUTPUT)
    roots = {"p0-history": args.history / "02_fullwave_convergence",
             "p0-runs": args.p0_native / "runs", "p0-benchmark": args.p0_native / "cpu_benchmark",
             "p1-runs": args.p1_runs, "p3-native-runs": args.p3_runs}
    attempts = attempt_rows(inventory(envelope, archive, time), roots)
    cases = case_rows(envelope, archive["native_pairs"], time)
    require(len(cases) == 371 and sum(c["historical_population"] == "original_328" for c in cases) == 328,
            "Historical inventory denominator changed")
    groups = group_rows(cases, len(archive["native_pairs"]))
    save("cases", cases, CASE_FIELDS, args.write)
    save("attempts", attempts, ATTEMPT_FIELDS, args.write)
    save("groups", groups, GROUP_FIELDS, args.write)
    phase_counts = Counter(r["source_phase"] for r in attempts)
    phase_seconds = {source: str(sum(r["wall_seconds"] for r in attempts if r["source_phase"] == source))
                     for source in phase_counts}
    print(json.dumps(dict(cases=Counter(r["closeout_status"] for r in cases),
                          unique_native_attempts=phase_counts, unique_native_wall_seconds=phase_seconds,
                          archived_port_diagnostic_cases=len(archive["native_pairs"])), indent=2))


if __name__ == "__main__":
    main()

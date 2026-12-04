"""Recompute the port-plane sensitivity of pinned FullWAVE evidence, without native writes."""
import argparse
from collections import Counter
from io import BytesIO
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "05_grid_shift_rotation"))
from p3_prepare import P0, digest, read_csv, records_csv, study_blob
from p0_run import design_for, optical_results
from reduce_crossings import native_tmn

P1 = "6e445e54ea0aa268ac4a9f25e32cbf99c702525f"
P4 = "c58cbc9c8c60c2a29e63517e0bd1acd3d1b79d87"
DISTANCES = (8, 10, 12)
FIELDS = ("excess_il_db", "tail_delta_db", "xt_candidate_db", "conditional_xt_threshold_db",
          "native_input_overlap_min", "pair_tail_ratio", "control_tail_ratio", "observed_floor")
DETAIL = ("case_id", "source", "angle_deg", "grid_um", "distance_um", "port", "scope", "status",
          "monitor_ordinals", "center_x_um", "center_y_um", "center_z_um", "phi_deg",
          "aperture_width_um", "aperture_height_um", "nominal_clearance_to_other_core_um") + FIELDS
SPANS = ("case_id", "source", "angle_deg", "grid_um", "port", "scope", "threshold_db",
         "value_8_db", "value_10_db", "value_12_db", "status_8", "status_10", "status_12",
         "observed_planes", "available_span_db", "span_status", "abs_delta_8_10_db",
         "abs_delta_8_12_db", "abs_delta_10_12_db")
COVERAGE = ("source_stage", "case_id", "angle_deg", "grid_um", "archive_status", "review_status")
INDEX = {
    "p0_manifest": (P0, "simulation_manifest.json"),
    "p0_table": (P0, "04_mesh_convergence/p0_native_observables.csv"),
    "p1_checkpoint": (P1, "03_fullwave_angle_sweep/p1_native_checkpoint.json"),
    "p1_table": (P1, "03_fullwave_angle_sweep/p1_same_grid_center_observables.csv"),
    "p4_evidence": (P4, "07_solver_comparison/p4_40_evidence.json"),
    "p4_table": (P4, "07_solver_comparison/p4_40_fullwave_ports.csv"),
    "p4_comparison": (P4, "07_solver_comparison/p4_40_comparison.csv"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sources():
    payloads, references = {}, {}
    for name, (commit, path) in INDEX.items():
        data = study_blob(commit, path)
        references[name] = dict(commit=commit, path=path, sha256=digest(data))
        payloads[name] = read_csv(data.decode()) if path.endswith(".csv") else json.loads(data)
    return payloads, references


def in_p1_scope(angle):
    return angle == 40 or 55 <= angle <= 65


def case_inventory(data):
    candidates, coverage = {}, []
    for stage, cases in (("P0", data["p0_manifest"]["cases"]), ("P1", data["p1_checkpoint"]["cases"])):
        for case in cases:
            cid = case["case_id"]
            angle, grid = map(float, cid[1:].split("_g"))
            if stage == "P1" and not in_p1_scope(angle):
                continue
            status = case["status"]
            if stage == "P0" and status in {"new_native", "strict_history", "mixed_native_strict_history"}:
                review = "recomputed"
            elif stage == "P1" and status == "p1_matched_verified":
                review = "recomputed"
            elif stage == "P1" and status == "p0_reuse_verified":
                require(cid in candidates, f"P1 repeated P0 input unavailable: {cid}")
                review = "already_counted_as_P0"
            elif stage == "P0" and status == "failed_quality":
                review = "native_quality_rejected"
            else:
                review = "no_qualifying_native_pair_in_snapshot"
            if review == "recomputed":
                candidates[cid] = (stage, case, angle, grid)
            coverage.append(dict(source_stage=stage, case_id=cid, angle_deg=angle,
                                 grid_um=f"{grid:.2f}", archive_status=status, review_status=review))
    return candidates, coverage


def verify_file(path, expected):
    data = path.read_bytes()
    require(digest(data) == expected, f"Hash mismatch: {path}")
    return data


def variant(stage, cid, role, info, angle, grid, roots):
    prefix = ("p1-runs" if stage == "P1" else
              {"strict_history": "p0-history", "cpu_benchmark": "p0-benchmark",
               "new_native": "p0-runs"}[info.get("evidence_root", info["source"])])
    relative = Path(info["evidence_path"])
    require(not relative.is_absolute() and ".." not in relative.parts, f"Unsafe archive entry: {cid}")
    folder = roots[prefix] / relative
    deck = verify_file(folder / "design.ind", info["input_sha256"])
    require(deck == design_for(angle, grid, role == "pair"), f"Unexpected {role} input for {cid}")
    trace = verify_file(folder / "out.tmn", info["output_sha256"]["out.tmn"])
    log = verify_file(folder / "log.txt", info["native_log_sha256"])
    cdt = re.search(rb"FDTD Auto Time Step = ([\d.]+)", log)
    require(cdt and float(cdt[1]) == info["time_step_ct_um"], f"cDt mismatch for {cid}, {role}")
    first_three = trace.decode("ascii").splitlines()[:3]
    ordinals, masks, ids = (list(map(int, line.split(":", 1)[1].split())) for line in first_three)
    require(ordinals == list(range(1, 61)) and len(masks) == len(ids) == 60
            and len(set(ids)) == 60, f"Unexpected native monitor IDs for {cid}, {role}")
    blocks = {int(key): dict(re.findall(r"(?m)^\t([\w.]+) = ([^\n]+)$", body))
              for key, body in re.findall(r"(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor", deck.decode())}
    monitors = {i: blocks[j] for i, mask, j in zip(ordinals, masks, ids, strict=True)
                if int(blocks[j]["monitoroutputmask"]) == mask}
    require(len(monitors) == 60, f"Monitor masks do not match the native deck for {cid}, {role}")
    observed = np.loadtxt(BytesIO(trace), skiprows=3, ndmin=2)
    times = observed[:, 0]
    require(observed.shape[1] == 61 and np.isfinite(observed).all()
            and np.all(np.diff(times) > 0) and 149 < times[-1] < 151
            and abs(times[-1] - info["final_ct_um"]) < 1e-6, f"Invalid trace for {cid}, {role}")
    power = native_tmn(folder)
    evidence = dict(root=prefix, relative_attempt=relative.as_posix(), design_sha256=info["input_sha256"],
                    trace_sha256=info["output_sha256"]["out.tmn"], log_sha256=info["native_log_sha256"],
                    final_ct_um=float(times[-1]), time_step_ct_um=float(cdt[1]),
                    native_grid_dimensions=info["nx_ny_nz_nt"], trace_samples=len(times))
    return monitors, times, power, evidence


def coordinates(row, monitors, angle):
    scope, port, distance = row["scope"], row["port"], row["distance_um"]
    if row["status"] == "monitor_not_acquired":
        return {}
    offset = 10 * DISTANCES.index(distance)
    keys = tuple(range(31, 37)) if scope == "guided_relative_only" else (
        offset + {"P2": 1, "P3": 3, "P4": 5}[port],)
    geometry = ("begin.x", "begin.y", "begin.z", "phi", "begin.width", "begin.height")
    vectors = {tuple(float(monitors[key][prop]) for prop in geometry) for key in keys}
    require(len(vectors) == 1, f"Inconsistent mode bank geometry: {row}")
    x, y, z, phi, width, height = vectors.pop()
    require(math.isclose(math.hypot(x, z), distance, abs_tol=1e-9), f"Incorrect plane: {row}")
    theta = math.radians(angle)
    clearance = distance * math.sin(theta) - width/2 * abs(math.cos(theta)) - 3.5
    return dict(monitor_ordinals=" ".join(map(str, keys)), center_x_um=x, center_y_um=y, center_z_um=z,
                phi_deg=phi, aperture_width_um=width, aperture_height_um=height,
                nominal_clearance_to_other_core_um=clearance)


def analyze(candidates, roots):
    detail, evidence = [], {}
    for cid, (stage, case, angle, grid) in candidates.items():
        variants = {role: variant(stage, cid, role, info, angle, grid, roots)
                    for role, info in case["variants"].items()}
        pm, pt, pp, pe = variants["pair"]
        cm, ct, cp, ce = variants["control"]
        require(pm == cm and np.array_equal(pt, ct) and pe["time_step_ct_um"] == ce["time_step_ct_um"]
                and (pe["native_grid_dimensions"] is None or ce["native_grid_dimensions"] is None
                     or pe["native_grid_dimensions"] == ce["native_grid_dimensions"]),
                f"Mismatched native evidence for {cid}")
        evidence[cid] = dict(source=stage, pair=pe, control=ce)
        observed = optical_results(pp, cp)
        observed.extend(dict(port="P2", scope="guided_relative_only", distance_um=d,
                             status="monitor_not_acquired") for d in (8, 12))
        for row in observed:
            detail.append(dict(case_id=cid, source=stage, angle_deg=angle, grid_um=f"{grid:.2f}",
                               **row, **coordinates(row, pm, angle)))
    order = lambda r: (r["source"], float(r["angle_deg"]), -float(r["grid_um"]),
                       float(r["distance_um"]), r["port"], r["scope"])
    return sorted(detail, key=order), evidence


def span(rows):
    first = rows[0]
    port = first["port"]
    data_key = "excess_il_db" if port == "P2" else "xt_candidate_db"
    threshold = .005 if port == "P2" else 1
    indexed = {int(row["distance_um"]): row for row in rows}
    values = {d: indexed[d].get(data_key) for d in DISTANCES}
    available = [v for v in values.values() if v is not None]
    observed = max(available) - min(available) if len(available) >= 2 else None
    if observed is None:
        status = "unassessable_fewer_than_two_values"
    elif observed > threshold:
        status = "exceeds_complete" if len(available) == 3 else "exceeds_among_resolved_planes"
    elif len(available) == 3:
        status = "within_at_all_three_planes"
    else:
        status = "within_among_resolved_only"
    diffs = {(a, b): abs(values[a] - values[b]) if values[a] is not None and values[b] is not None else None
             for a, b in ((8, 10), (8, 12), (10, 12))}
    return dict(
        **{k: first[k] for k in ("case_id", "source", "angle_deg", "grid_um", "port", "scope")},
        threshold_db=threshold, **{f"value_{d}_db": values[d] for d in DISTANCES},
        **{f"status_{d}": indexed[d]["status"] for d in DISTANCES}, observed_planes=len(available),
        available_span_db=observed, span_status=status,
        **{f"abs_delta_{a}_{b}_db": v for (a, b), v in diffs.items()},
    )


def make_spans(detail):
    grouped = {}
    for row in detail:
        key = (row["case_id"], row["port"], row["scope"])
        grouped.setdefault(key, []).append(row)
    return [span(rows) for rows in grouped.values()]


def compare_pins(data, rows, candidates):
    def key(r):
        return r["case_id"], int(float(r["distance_um"])), r["port"], r["scope"]

    primary = {key(r): r for r in rows}
    checked = Counter()
    for table in ("p0_table", "p1_table"):
        for item in data[table]:
            if item["case_id"] not in candidates:
                continue
            row = primary[key(item)]
            require(item["status"] == row["status"], f"Archived status changed: {key(item)} in {table}")
            for field in set(item) & set(FIELDS):
                pinned = item[field]
                current = row.get(field)
                if pinned:
                    require(current is not None and math.isclose(float(pinned), current, abs_tol=1e-12),
                            f"Archived value changed: {key(item)}, {field} in {table}")
                elif field in ("excess_il_db", "xt_candidate_db", "conditional_xt_threshold_db"):
                    require(current is None, f"Unexpected formerly blank value: {key(item)}, {field}")
            checked[table] += 1
    cid = "a40_g0.24"
    case = data["p4_evidence"]["fullwave_case"]
    require(case["variants"] == candidates[cid][1]["variants"], "P4 does not reference the same P1 native pair")
    for item in data["p4_table"]:
        if item["port"] not in {"P2", "P3", "P4"}:
            continue
        status = "below_resolution" if item["status"] == "conditional_floor" else item["status"]
        row = primary[cid, int(item["distance_um"]), item["port"], "fund"]
        require(row["status"] == status, "P4 status disagrees")
        for pin, new in (("fundamental_extra_il_db", "excess_il_db"),
                         ("conditional_xt_threshold_db", "conditional_xt_threshold_db")):
            if item[pin]:
                require(math.isclose(float(item[pin]), row[new], abs_tol=1e-12), f"P4 {pin} disagrees")
        checked["p4_table"] += 1
    p4_center = next(r for r in data["p4_comparison"] if r["observable"] == "P2_fullwave_six_mode_relative_IL")
    verify = primary[cid, 10, "P2", "guided_relative_only"]["excess_il_db"]
    require(math.isclose(float(p4_center["fullwave_result"]), verify, abs_tol=1e-12), "P4 six-mode value disagrees")
    checked["p4_comparison"] += 1
    return dict(checked)


def save(name, value, write):
    path = HERE / f"p3_archived_port_{name}"
    if write:
        path.write_bytes(value.encode())
    else:
        require(path.read_text(encoding="utf-8") == value, f"Artifact differs: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--p0-history", type=Path, required=True)
    parser.add_argument("--p1-runs", type=Path, required=True)
    parser.add_argument("--write", action="store_true", help="Record the reproducible outputs in this P3 directory")
    args = parser.parse_args()
    data, pins = sources()
    candidates, coverage = case_inventory(data)
    roots = {"p0-runs": args.p0_native / "runs", "p0-benchmark": args.p0_native / "cpu_benchmark",
             "p0-history": args.p0_history / "02_fullwave_convergence", "p1-runs": args.p1_runs}
    detail, evidence = analyze(candidates, roots)
    spans = make_spans(detail)
    crosschecks = compare_pins(data, detail, candidates)
    save("planes.csv", records_csv(detail, DETAIL), args.write)
    save("spans.csv", records_csv(spans, SPANS), args.write)
    save("coverage.csv", records_csv(coverage, COVERAGE), args.write)
    index = dict(index_sources=pins, mode="read_only_recompute", new_native_runs=0,
                 p1_archive_rows_considered=sum(r["source_stage"] == "P1" for r in coverage),
                 archived_comparisons_checked=crosschecks, native_pairs=evidence)
    save("evidence.json", json.dumps(index, indent=2) + "\n", args.write)
    summary = Counter((r["source"], r["port"], r["scope"], r["span_status"]) for r in spans)
    print(json.dumps(dict(cases=len(candidates), crosschecks=crosschecks,
                          status_counts={" / ".join(k): v for k, v in sorted(summary.items())}), indent=2))


if __name__ == "__main__":
    main()

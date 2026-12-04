"""Reduce verified Task K BeamPROP monitors against matched no-branch controls."""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parent
STATE = ROOT / "native_queue_summary.json"
KINDS = ("R0", "A", "B", "C", "AB", "AC", "BC", "ABC")
NATIVE = ("m0", "m1", "m2", "total_window")
WINDOW_NEAR_UM = 6
WINDOW_FAR_UM = 12
# Conditioning screen for a relative transmission ratio. This is not a modal noise floor.
MIN_R0_Q = 0.10
# Seven significant digits in out.mon. This is a rounding allowance, not a convergence bound.
MONITOR_ROUNDING_DB = 3e-5
# Preserve tiny raw outputs while withholding physical interpretation of trace-level projections.
TRACE_POWER_SCREEN = 1e-12
MONITOR_TYPES = ["FILE_POWER", "FILE_POWER", "FILE_POWER", "TOTAL_POWER"]
COMMON_SETTINGS = (
    "main_pieces", "origin_mm", "forward", "transverse", "traversal", "launch_mode",
    "branches", "window_x_um", "window_y_um", "window_z_um", "grid_um", "step_um",
    "boundary", "pade_order", "wavelength_um", "n_core", "n_clad", "core_um",
    "attenuation_modeled", "basis_sha256", "version", "executable_sha256",
)
GROUP_FIELDS = (
    "group", "family", "variant", "traversal", "launch_mode", "scheme", "main_route",
    "event_ids", "event_intervals_um",
)
TRACE_FIELDS = (
    "job", "case", "queue_status", "data_status", "detail", "source_job",
    "raw_dir", "input_key", "monitor_sha256",
)
CASE_POWERS = (*NATIVE, "tracked_sum")
ENDPOINT_FIELDS = (
    *GROUP_FIELDS, *TRACE_FIELDS, "solver_version", "grid_um", "step_um", "boundary",
    "samples", "z_initial_um", "z_endpoint_um", "samples_6_to_12_um",
    *(f"{prefix}_{key}" for prefix in ("initial", "endpoint", "mean_6_to_12_um") for key in CASE_POWERS),
)
JOINT_FIELDS = (
    *GROUP_FIELDS, "evaluation", "joint_case", "control_cases", "metric", "receiver",
    "status", "evidence", "detail", "paths", "q_r0", "q_a", "q_b", "q_c", "q_joint",
    "q_ab", "t_a", "t_b", "t_c", "t_ab", "t_joint", "t_independent", "t_joint_minus_independent",
    "il_joint_db", "il_independent_db", "delta_il_db",
)
SENSITIVITY_FIELDS = (
    *GROUP_FIELDS, "joint_case", "control_cases", "metric", "receiver", "status",
    "evidence", "window_6_to_12_um_n", "window_min_delta_il_db", "window_max_delta_il_db",
    "window_max_abs_change_db", "endpoint_delta_il_db", "window_mean_delta_il_db",
    "endpoint_vs_window_mean_db", "base_endpoint_delta_il_db", "variant_minus_base_db",
    "matched_other_variants", "max_abs_matched_variant_change_db", "observed_sensitivity_db",
    "detail",
)
POWER_FIELDS = (
    *GROUP_FIELDS, *TRACE_FIELDS, "receiver", "scope", "endpoint_raw_power",
    "mean_6_to_12_um_raw_power", "z0_total_window_power", "endpoint_over_z0_total",
    "mean_6_to_12_um_over_z0_total", "matched_r0_job", "endpoint_minus_r0_over_z0_total",
    "evidence", "column_status", "local_cascade_power", "phase_calibrated_amplitude",
    "forward_absolute_crosstalk", "reverse_absolute_crosstalk",
)


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def display_list(values):
    return ";".join(map(str, values))


def grouped_name(job):
    group, _, kind = job.rpartition("_")
    return (group, kind) if kind in KINDS else (job, "")


def group_fields(group, meta):
    label, direction, mode = group.rsplit("_", 2)
    family, _, variant = label.partition("_")
    return dict(group=group, family=meta.get("family", family), variant=meta.get("variant", variant),
                traversal=1 if direction == "fwd" else -1, launch_mode=int(mode[1:]),
                scheme=meta.get("scheme"), main_route=meta.get("main_route"),
                event_ids=display_list(meta.get("event_ids", [])),
                event_intervals_um=display_list(meta.get("inter_event_arclength_um", [])))


def parse_monitor(path):
    lines = path.read_text(encoding="ascii").splitlines()
    header = [line.partition(":")[2].split() for line in lines[:5]]
    if len(header) != 5 or header[1:4] != [["1", "1", "1", "0"], MONITOR_TYPES, ["1", "1", "1", "0"]]:
        raise ValueError("unexpected monitor paths/types/tilt")
    samples = [tuple(map(float, line.split())) for line in lines[5:] if line.strip()]
    if len(samples) < 5 or any(len(row) != 5 for row in samples):
        raise ValueError("unexpected monitor row count or width")
    positions = [row[0] for row in samples]
    if any(b <= a for a, b in zip(positions, positions[1:])) or abs(positions[0]) > 1e-8:
        raise ValueError("invalid monitor stations")
    if any(not math.isfinite(v) for row in samples for v in row):
        raise ValueError("non-finite monitor values")
    if samples[0][-1] <= 0 or any(v < -1e-12 for row in samples for v in row[1:]):
        raise ValueError("invalid window launch power or negative monitor power")
    return samples


def powers(sample):
    return dict(zip(CASE_POWERS, (*sample[1:], sum(sample[1:4]))))


def mean_powers(samples):
    if samples:
        return powers(tuple(fmean(values) for values in zip(*samples)))
    return {}


def checked_case(trace, entry):
    path = (ROOT / entry["path"]).resolve()
    path.relative_to(ROOT / "native")
    result = load(path / "result.json")
    if not result["success"] or result["input_key"] != entry["input_key"]:
        raise ValueError("queue/result key or success mismatch")
    checksums = result["checksums"]
    for name in ("case.json", "out.mon"):
        if hashlib.sha256((path / name).read_bytes()).hexdigest() != checksums[name]:
            raise ValueError(f"checksum mismatch for {name}")
    meta = load(path / "case.json")
    if meta["input_key"] != entry["input_key"]:
        raise ValueError("queue/case key mismatch")
    samples = parse_monitor(path / "out.mon")
    monitor_check = result["monitor_verification"]
    if len(samples) != monitor_check["samples"] or [list(samples[0]), list(samples[-1])] != monitor_check["first_and_last_rows"]:
        raise ValueError("monitor sample provenance mismatch")
    endpoint = samples[-1][0]
    if not 0 <= meta["window_z_um"][1] - endpoint + .03 <= 2.04 + meta["step_um"]:
        raise ValueError("terminal monitor does not reach the defined port")
    window = {row[0]: row for row in samples if
              WINDOW_NEAR_UM - 1e-8 <= endpoint - row[0] <= WINDOW_FAR_UM + 1e-8}
    initial = powers(samples[0])
    final = powers(samples[-1])
    mean = mean_powers(window.values())
    trace.update(data_status="verified_monitor", source_job=meta["group"] + "_" + meta["case"],
                 monitor_sha256=checksums["out.mon"])
    observed = dict(solver_version=meta["version"], grid_um=meta["grid_um"], step_um=meta["step_um"],
                    boundary=meta["boundary"], samples=len(samples), z_initial_um=samples[0][0],
                    z_endpoint_um=endpoint, samples_6_to_12_um=len(window))
    for prefix, values in (("initial", initial), ("endpoint", final), ("mean_6_to_12_um", mean)):
        observed.update({f"{prefix}_{name}": power for name, power in values.items()})
    return dict(trace=trace, meta=meta, initial=initial, final=final, mean=mean, window=window, observed=observed)


def collect():
    planned = {}
    for plan in sorted(ROOT.glob("native_plan_*.json"), key=lambda p: p.stat().st_mtime_ns):
        planned.update(load(plan))
    queue = load(STATE)
    entries = queue["native_cases"]
    planned_groups = {meta["group"] for meta in planned.values() if meta.get("case")}
    groups, endpoints = {}, []
    for job in dict.fromkeys((*planned, *entries, *queue["remaining"])):
        candidate = planned.get(job, {})
        group, kind = grouped_name(job)
        group = candidate.get("group", group)
        case = candidate.get("case", kind)
        entry = entries.get(job, {})
        queue_status = entry.get("status", "pending" if job in queue["remaining"] else "unrecorded")
        trace = dict(job=job, case=case, queue_status=queue_status, data_status="missing",
                     detail=entry.get("detail", candidate.get("reason")), raw_dir=entry.get("path"),
                     input_key=entry.get("input_key"))
        record = dict(trace=trace)
        if queue_status in ("completed", "cache_hit"):
            try:
                record = checked_case(trace, entry)
            except (OSError, ValueError, KeyError) as exc:
                trace.update(data_status="invalid_monitor", detail=str(exc))
        meta = candidate if "event_ids" in candidate else record.get("meta", candidate)
        fields = group_fields(group, meta)
        cases = groups.setdefault(group, dict(fields=fields, cases={}, withheld=None))
        if case:
            if "event_ids" in meta:
                cases["fields"] = fields
            cases["cases"][case] = record
        elif group in planned_groups:
            trace.update(queue_status="superseded_preflight", data_status="historical_geometry_gate")
        else:
            cases["withheld"] = trace
        endpoints.append({**fields, **trace, **record.get("observed", {})})
    return queue, groups, endpoints


def is_checked(record):
    return record is not None and record["trace"]["data_status"] == "verified_monitor"


def signature(record):
    return tuple(record["meta"][key] for key in COMMON_SETTINGS)


def match(cases, kinds):
    missing = []
    for kind in kinds:
        record = cases.get(kind)
        if not is_checked(record):
            status = record["trace"]["data_status"] if record else "missing"
            queue_status = record["trace"]["queue_status"] if record else "unplanned"
            missing.append(f"{kind}:{queue_status}/{status}")
    if missing:
        return None, display_list(missing)
    records = [cases[kind] for kind in kinds]
    reference = records[0]
    if any(signature(record) != signature(reference) for record in records[1:]):
        return None, "common reference geometry/solver/basis mismatch"
    if any(record["observed"]["z_endpoint_um"] != reference["observed"]["z_endpoint_um"]
           for record in records[1:]):
        return None, "terminal monitor stations differ"
    return records, None


def ratio_values(records, values, receiver, controls):
    raw_q = [obs[receiver] / rec["initial"]["total_window"] for rec, obs in zip(records, values)]
    row = dict(q_r0=raw_q[0], q_joint=raw_q[-1])
    row.update({f"q_{char}": q for char, q in zip((case.lower() for case in controls), raw_q[1:-1])})
    if raw_q[0] < MIN_R0_Q:
        return row, "R0 below 0.10 of native window launch power; relative ratio ill-conditioned"
    if any(q <= TRACE_POWER_SCREEN for q in raw_q[1:]):
        return row, "trace-level or nonpositive monitored power; relative result unresolved"
    turns = [q / raw_q[0] for q in raw_q[1:-1]]
    predicted = math.prod(turns)
    actual = raw_q[-1] / raw_q[0]
    # Log per term to preserve the signed difference when a product is very small.
    predicted_il = -10 * sum(math.log10(t) for t in turns)
    joint_il = -10 * math.log10(actual)
    row.update({f"t_{char}": t for char, t in zip((case.lower() for case in controls), turns)})
    row.update(t_joint=actual, t_independent=predicted, t_joint_minus_independent=actual - predicted,
               il_joint_db=joint_il, il_independent_db=predicted_il, delta_il_db=joint_il - predicted_il)
    return row, None


def compare(group):
    fields, cases = group["fields"], group["cases"]
    if group["withheld"]:
        missing = group["withheld"]
        row = dict(fields, evaluation="endpoint", status=missing["queue_status"],
                   evidence="E", detail=missing["detail"])
        return [row], []
    launch_mode = fields["launch_mode"]
    receivers = [("receiver_m0", "m0"), ("tracked_sum_m0_m1_m2", "tracked_sum"),
                 ("total_window_diagnostic", "total_window")]
    if launch_mode:
        receivers.append(("emitted_mode", f"m{launch_mode}"))
    hypotheses = [("AB", ("A", "B"))]
    if "ABC" in cases:
        hypotheses += [("AC", ("A", "C")), ("BC", ("B", "C")),
                       ("ABC", ("A", "B", "C")), ("ABC", ("AB", "C"))]
    comparisons, sensitivities = [], []
    for joint, controls in hypotheses:
        kinds = ("R0", *controls, joint)
        records, missing = match(cases, kinds)
        for metric, receiver in receivers:
            base = dict(fields, joint_case=joint, control_cases=display_list(controls),
                        metric=metric, receiver=receiver)
            if missing:
                comparisons.append(dict(base, evaluation="endpoint", status="missing_matched_case",
                                        evidence="E", detail=missing))
                sensitivities.append(dict(base, status="missing_matched_case", evidence="E", detail=missing))
                continue
            paths = display_list(record["trace"]["raw_dir"] for record in records)
            final, final_issue = ratio_values(records, [record["final"] for record in records], receiver, controls)
            matching_stations = sorted(set.intersection(*(set(record["window"]) for record in records)))
            data = [[powers(record["window"][z]) for z in matching_stations] for record in records]
            mean, mean_issue = {}, "fewer than three matched stations in 6–12 um sample window"
            if len(matching_stations) >= 3:
                means = [{key: fmean(s[key] for s in series) for key in CASE_POWERS} for series in data]
                mean, mean_issue = ratio_values(records, means, receiver, controls)
            endpoint_delta = final.get("delta_il_db")
            mean_delta = mean.get("delta_il_db")
            point_deltas = []
            for values in zip(*data):
                point, _ = ratio_values(records, values, receiver, controls)
                if "delta_il_db" in point:
                    point_deltas.append(point["delta_il_db"])
            window_max_change = None
            if endpoint_delta is not None and len(point_deltas) >= 3:
                window_max_change = max(abs(value - endpoint_delta) for value in point_deltas)
            for label, values, issue in (("endpoint", final, final_issue), ("mean_6_to_12_um", mean, mean_issue)):
                comparisons.append(dict(base, evaluation=label, paths=paths, **values,
                                        detail=issue, status="unresolved" if issue else "computed"))
            sensitivities.append(dict(
                base, status="unresolved" if final_issue or mean_issue else "computed",
                window_6_to_12_um_n=len(matching_stations),
                window_min_delta_il_db=min(point_deltas, default=None),
                window_max_delta_il_db=max(point_deltas, default=None),
                window_max_abs_change_db=window_max_change, endpoint_delta_il_db=endpoint_delta,
                window_mean_delta_il_db=mean_delta, detail=final_issue or mean_issue,
                endpoint_vs_window_mean_db=(endpoint_delta - mean_delta
                                            if endpoint_delta is not None and mean_delta is not None else None),
            ))
    return comparisons, sensitivities


def grading(comparisons, sensitivities):
    by_metric = {}
    for row in sensitivities:
        if row.get("evidence") == "E":
            continue
        key = tuple(row[name] for name in ("family", "traversal", "launch_mode",
                                          "joint_case", "control_cases", "metric"))
        by_metric.setdefault(key, []).append(row)

    details = {}
    for variants in by_metric.values():
        usable = {row["variant"]: row["endpoint_delta_il_db"] for row in variants
                  if row["endpoint_delta_il_db"] is not None and row["variant"] != "pilot"}
        for row in variants:
            endpoint = row["endpoint_delta_il_db"]
            baseline = usable.get("base")
            variants_to_compare = {name: value for name, value in usable.items() if name != row["variant"]}
            change = None
            if endpoint is not None and variants_to_compare:
                change = max(abs(value - endpoint) for value in variants_to_compare.values())
            measured = (row["window_max_abs_change_db"], change)
            observed = max(MONITOR_ROUNDING_DB, *(v for v in measured if v is not None)) if any(
                v is not None for v in measured
            ) else None
            flags = [row["detail"]] if row["detail"] else []
            grade = "D"
            if row["metric"] == "total_window_diagnostic":
                flags.append("whole-window computational power; no guided or branch-port interpretation")
            elif endpoint is not None and row["status"] == "computed" and observed is not None:
                if abs(endpoint) > observed:
                    grade = "B"
                else:
                    flags.append("signed residual within observed numerical sensitivity")
            elif endpoint is not None and observed is None:
                flags.append("insufficient matched window samples to assess endpoint sensitivity")
            if not variants_to_compare:
                flags.append("no matched nonpilot numerical variant")
            row.update(evidence=grade, observed_sensitivity_db=observed, detail=display_list(flags),
                       base_endpoint_delta_il_db=baseline,
                       variant_minus_base_db=endpoint-baseline if endpoint is not None and baseline is not None else None,
                       matched_other_variants=display_list(sorted(variants_to_compare)),
                       max_abs_matched_variant_change_db=change)
            details[tuple(row[name] for name in ("group", "joint_case", "control_cases", "metric"))] = row
    for row in comparisons:
        if row.get("evidence") == "E":
            continue
        check = details[tuple(row[name] for name in ("group", "joint_case", "control_cases", "metric"))]
        row["evidence"] = check["evidence"]
        if row["status"] == "unresolved":
            row["evidence"] = "D"
        elif check["observed_sensitivity_db"] is not None and abs(row["delta_il_db"]) <= check["observed_sensitivity_db"]:
            row["evidence"] = "D"
            row["detail"] = "signed residual within observed numerical sensitivity"
        if not row["detail"]:
            row["detail"] = check["detail"]


def power_columns(group):
    fields, cases = group["fields"], group["cases"]
    rows = []
    for kind, record in cases.items():
        trace = record["trace"]
        available = is_checked(record)
        matched, _ = match(cases, ("R0", kind))
        for receiver in CASE_POWERS:
            row = dict(fields, **trace, receiver=receiver, scope="whole_window" if receiver == "total_window"
                       else "same_main_route_end_port", evidence="E",
                       column_status="missing_native_monitor")
            if available:
                pin = record["initial"]["total_window"]
                endpoint = record["final"][receiver]
                mean = record["mean"].get(receiver)
                raw_trace = endpoint / pin <= TRACE_POWER_SCREEN
                row.update(endpoint_raw_power=endpoint, mean_6_to_12_um_raw_power=mean,
                           z0_total_window_power=pin, endpoint_over_z0_total=endpoint/pin,
                           mean_6_to_12_um_over_z0_total=mean/pin if mean is not None else None,
                           evidence="D" if receiver == "total_window" or raw_trace else "B",
                           column_status="whole_window_diagnostic" if receiver == "total_window"
                           else "trace_level_projection_unresolved" if raw_trace
                           else "observed_main_route_end_port_partial_column")
            if matched:
                reference = matched[0]
                q_ref = reference["final"][receiver] / reference["initial"]["total_window"]
                row.update(matched_r0_job=reference["trace"]["job"],
                           endpoint_minus_r0_over_z0_total=row["endpoint_over_z0_total"] - q_ref)
            rows.append(row)
    return rows


def write_csv(name, fields, rows):
    path = ROOT / name
    temporary = path.with_suffix(".csv.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    queue, groups, endpoints = collect()
    comparisons, sensitivities, columns = [], [], []
    for group in groups.values():
        results, variations = compare(group)
        comparisons.extend(results)
        sensitivities.extend(variations)
        columns.extend(power_columns(group))
    grading(comparisons, sensitivities)
    for name, fields, rows in (
        ("native_endpoints.csv", ENDPOINT_FIELDS, endpoints),
        ("joint_comparison.csv", JOINT_FIELDS, comparisons),
        ("numerical_sensitivity.csv", SENSITIVITY_FIELDS, sensitivities),
        ("power_columns.csv", POWER_FIELDS, columns),
    ):
        write_csv(name, fields, rows)
    print(json.dumps(dict(queue_status=queue["status"], checkpoint_utc=queue["updated_utc"],
                          native_verified=sum(row["data_status"] == "verified_monitor" for row in endpoints),
                          endpoints=len(endpoints), comparisons=len(comparisons),
                          sensitivities=len(sensitivities), power_columns=len(columns))))


if __name__ == "__main__":
    main()

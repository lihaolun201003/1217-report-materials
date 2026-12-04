"""Audit the archived 60-degree 1.5x time-control pair without changing its run state."""
import argparse
from io import BytesIO
import json
import math
from pathlib import Path
import re

import numpy as np

from p3_archived_port_audit import DISTANCES, coordinates, require, verify_file
from p3_coordinator_envelope import ARCHIVED_PORT, NATIVE, OUTPUT, prep

HERE = Path(__file__).resolve().parent
CASE = "a60_g0.24_time_1.5"
BASELINE = "a60_g0.24_baseline"
ROLES = ("control", "pair")
IL_LIMIT = .005
XT_LIMIT = 1


def materialize(folder, record, fingerprint):
    files = record["files_sha256"]
    deck = verify_file(folder / "design.ind", files["design.ind"])
    trace = verify_file(folder / "out.tmn", files["out.tmn"])
    log = verify_file(folder / "log.txt", files["log.txt"])
    for name, sha in files.items():
        if name not in ("design.ind", "out.tmn", "log.txt"):
            verify_file(folder / name, sha)
    execution_bytes = (folder / "execution.json").read_bytes()
    execution = json.loads(execution_bytes)
    require(execution["success"] and execution["return_code"] == 0
            and execution["parameters"] == dict(fingerprint, input_sha256=files["design.ind"])
            and execution.get("threads_per_rank") in (None, 1), f"Execution fingerprint mismatch: {folder}")
    if "execution_sha256" in record:
        require(prep.digest(execution_bytes) == record["execution_sha256"],
                f"Corrupt archived execution file: {folder}")
    for filename, sha in fingerprint["auxiliary_sha256"].items():
        verify_file(folder / filename, sha)
    dt = float(re.search(rb"FDTD Auto Time Step = ([\d.]+)", log)[1])
    grid = tuple(map(int, re.search(rb"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)", log).groups()))
    ordinals, masks, ids = [tuple(map(int, line.split(b":", 1)[1].split()))
                            for line in trace.splitlines()[:3]]
    expected_masks = (1024, 128)*15 + (1024,)*30
    require(ordinals == tuple(range(1, 61)) and masks == expected_masks and len(set(ids)) == 60,
            f"Unexpected native time monitor header: {folder}")
    blocks = {int(key): dict(re.findall(r"(?m)^\t([\w.]+) = ([^\n]+)$", body))
              for key, body in re.findall(r"(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor", deck.decode())}
    monitors = {i: blocks[j] for i, mask, j in zip(ordinals, masks, ids, strict=True)
                if int(blocks[j]["monitoroutputmask"]) == mask}
    require(len(monitors) == 60, f"Monitor geometry and native output mismatch: {folder}")
    samples = np.loadtxt(BytesIO(trace), skiprows=3, ndmin=2)
    last = float(samples[-1, 0])
    require(samples.shape[1] == 61 and np.isfinite(samples).all() and np.all(np.diff(samples[:, 0]) > 0)
            and last == record["achieved_ct_um"] and dt == record["achieved_cdt_um"],
            f"Native trace invalid: {folder}")
    evidence = dict(root=record["root"], attempt=record["attempt"], files_sha256=files,
                    execution_sha256=prep.digest(execution_bytes), cdt_um=dt, grid_xyz_nt=grid,
                    first_ct_um=float(samples[0, 0]), final_monitor_ct_um=last,
                    samples=len(samples), wall_seconds=execution["time_s"],
                    launch_argv=execution["command"][1:], threads_per_rank=execution.get("threads_per_rank"),
                    logical_cpu_affinity=execution.get("logical_cpu_affinity"))
    return deck, monitors, samples, evidence


def raw_records(history, evidence):
    baseline, after = {}, {}
    data = json.loads(OUTPUT.read_bytes())
    state_path = NATIVE / "state" / f"{CASE}.json"
    state_bytes = state_path.read_bytes()
    state = json.loads(state_bytes)
    require(state["status"] == "paired_native_trace_verified" and state["case_id"] == CASE,
            "P3 worker has not verified this trace pair")
    # Git normalizes text-file newlines; the worker pinned the live envelope file bytes.
    require(prep.digest(OUTPUT.read_bytes()) == state["envelope_sha256"]
            or prep.digest(OUTPUT.read_bytes().replace(b"\r\n", b"\n")) == state["envelope_sha256"],
            "Candidate envelope changed")
    common = data["shared_input_fingerprint"]
    for role in ROLES:
        archived = data["cases"][BASELINE]["roles"][role]["archived_attempt"]
        require(archived["root"] == "p0-history", "The 60-degree baseline archive root changed")
        baseline[role] = materialize(history / "02_fullwave_convergence" / archived["attempt"], archived, common)
        done = state["variants"][role]
        require(done["input_sha256"] == data["cases"][CASE]["roles"][role]["input_sha256"],
                f"Input does not match the locked new candidate: {role}")
        record = dict(root="p3-native-runs", attempt=done["evidence_path"],
                      files_sha256={**done["output_sha256"], "design.ind": done["input_sha256"],
                                    "log.txt": done["native_log_sha256"]},
                      achieved_ct_um=done["achieved_ct_um"], achieved_cdt_um=done["achieved_cdt_um"])
        after[role] = materialize(NATIVE / "runs" / record["attempt"], record, common)
        old_d, old_m, old_t, _ = baseline[role]
        new_d, new_m, new_t, _ = after[role]
        old_s, new_s = b"fdtd_stop_time = 150.0\n", b"fdtd_stop_time = 225.0\n"
        require(old_d.count(old_s) == 1 and new_d.count(new_s) == 1
                and old_d.replace(old_s, new_s) == new_d, f"Unplanned deck difference: {role}")
        require(old_m == new_m, f"Monitor placement changed: {role}")
        require(np.array_equal(old_t, new_t[:len(old_t)]), f"Baseline samples do not match the continuation: {role}")
    for group in (baseline, after):
        control_deck, control_monitors, control_t, _ = group["control"]
        crossing_deck, crossing_monitors, crossing_t, _ = group["pair"]
        no_cross = re.sub(rb"(?ms)^segment 2\n.*?^end segment\n\n", b"", crossing_deck)
        renumbered = re.sub(rb"(?m)^time_monitor (\d+)$",
                            lambda m: f"time_monitor {int(m[1])-1}".encode(), no_cross)
        require(renumbered == control_deck and crossing_monitors == control_monitors
                and np.array_equal(crossing_t[:, 0], control_t[:, 0]), "Crossing and straight reference mismatch")
    all_runs = [run[3] for group in (baseline, after) for run in group.values()]
    require(len({tuple(a["launch_argv"]) for a in all_runs}) == 1
            and {a["cdt_um"] for a in all_runs} == {.109167}
            and {a["grid_xyz_nt"][:3] for a in all_runs} == {(167, 51, 167)}
            and {a["grid_xyz_nt"][3] for a in all_runs} == {1374, 2061},
            "Realized time step or physical grid dimensions differ")
    evidence.update(state_sha256=prep.digest(state_bytes), envelope_sha256=state["envelope_sha256"],
                    exact_common_trace_prefix=True, unique_deck_difference="fdtd_stop_time: 150.0 -> 225.0",
                    matching_reference_difference="cross guide plus CAD monitor renumbering",
                    source_p0_commit=prep.P0, threshold_il_db=IL_LIMIT, threshold_xt_db=XT_LIMIT,
                    baseline={role: baseline[role][3] for role in ROLES},
                    extended={role: after[role][3] for role in ROLES})
    return baseline, after


def window(role_samples, interval):
    mask = (role_samples[:, 0] >= interval[0]) & (role_samples[:, 0] < interval[1])
    t = role_samples[mask, 0]
    require(len(t) >= 3, f"Missing samples in {interval}")
    return dict(samples=len(t), first_ct_um=float(t[0]), last_ct_um=float(t[-1])), (
        np.square(role_samples[mask, 1:]).mean(axis=0))


def sums(window_data, columns):
    return float(sum(window_data[i-1] for i in columns))


def relative_bounds(final):
    return ((.65*final, .82*final), (.82*final, 1.001*final))


def observe(group, phase, bounds):
    windows, meta = {}, {}
    for role, (_, _, trace, _) in group.items():
        captures = [window(trace, interval) for interval in bounds]
        meta[role] = [m for m, _ in captures]
        windows[role] = [p for _, p in captures]
    monitored = group["pair"][1]
    rows = []
    for j, distance in enumerate(DISTANCES):
        base = j*10
        incoming = {role: [sums(w, (base+9,)) for w in windows[role]] for role in ROLES}
        require(min(incoming["pair"] + incoming["control"]) >= .01, "Incident quality threshold failed")
        definitions = [("P2", "fund", (base+1,), (base+9,)),
                       ("P3", "fund", (base+3,), (base+9,)),
                       ("P4", "fund", (base+5,), (base+9,))]
        if distance == 10:
            definitions.append(("P2", "guided_relative_only", range(31, 37), range(49, 55)))
        for port, scope, output, denominator in definitions:
            ratios = {role: [sums(w, output)/sums(w, denominator) for w in windows[role]] for role in ROLES}
            c0, c1 = ratios["control"]
            p0, p1 = ratios["pair"]
            measurement = dict(window_scheme=phase, port=port, scope=scope, distance_um=distance,
                               minimum_incident_overlap=min(incoming["pair"]+incoming["control"]),
                               straight_reference_ratio_early=c0, straight_reference_ratio_tail=c1,
                               crossing_ratio_early=p0, crossing_ratio_tail=p1)
            measurement.update(coordinates(dict(measurement, status="observed"), monitored, 60))
            if port == "P2":
                early, late = -10 * math.log10(p0/c0), -10 * math.log10(p1/c1)
                measurement.update(early_il_db=early, tail_il_db=late, tail_minus_early_il_db=late-early)
            else:
                floors = (c1, abs(p1-p0), abs(c1-c0))
                resolution = 10*max(floors)
                accepted = p1 >= resolution
                margin = 10*math.log10(p1/resolution)
                measurement.update(
                    straight_blank_linear=floors[0], pair_window_drift_linear=floors[1],
                    straight_window_drift_linear=floors[2], conditional_xt_threshold_db=10*math.log10(resolution),
                    signal_to_conditional_threshold_db=margin,
                    accepted_xt_db=10*math.log10(p1) if accepted else None,
                    xt_status="resolved_in_configuration" if accepted else "below_resolution",
                )
            rows.append(measurement)
    return dict(requested_ct_intervals_um=bounds, realized_by_role=meta), rows


def differences(left, right, name):
    comparisons = []
    for base, ext in zip(left, right, strict=True):
        identity = {field: base[field] for field in ("port", "scope", "distance_um")}
        require(all(ext[k] == v for k, v in identity.items()), "Comparison label mismatch")
        metric = dict(comparison=name, **identity)
        if identity["port"] == "P2":
            delta = ext["tail_il_db"] - base["tail_il_db"]
            metric.update(signed_extended_minus_baseline_db=delta, screen="within" if abs(delta) <= IL_LIMIT else "exceeds")
        else:
            a, b = base["accepted_xt_db"], ext["accepted_xt_db"]
            delta = b-a if a is not None and b is not None else None
            metric.update(signed_extended_minus_baseline_db=delta,
                          screen=("unassessable_below_resolution" if delta is None else
                                  "within" if abs(delta) <= XT_LIMIT else "exceeds"),
                          baseline_xt_status=base["xt_status"], extended_xt_status=ext["xt_status"])
        comparisons.append(metric)
    return comparisons


def report(history):
    evidence = {}
    baseline, extended = raw_records(history, evidence)
    common = ((97.5, 123), (123, 150))
    choices = (
        ("baseline_shared_fixed", baseline, common),
        ("extended_shared_fixed", extended, common),
        ("extended_late_fixed", extended, ((172.5, 198), (198, 225))),
        ("baseline_own_relative", baseline, relative_bounds(baseline["pair"][3]["final_monitor_ct_um"])),
        ("extended_own_relative", extended, relative_bounds(extended["pair"][3]["final_monitor_ct_um"])),
    )
    metadata, measurements = {}, {}
    for name, run, bounds in choices:
        metadata[name], measurements[name] = observe(run, name, bounds)
    comparisons = []
    for lo, hi, name in (
        ("baseline_shared_fixed", "extended_shared_fixed", "identical_absolute_windows"),
        ("baseline_shared_fixed", "extended_late_fixed", "equal_duration_terminal_windows"),
        ("baseline_own_relative", "extended_own_relative", "own_fractional_terminal_windows"),
    ):
        comparisons.extend(differences(measurements[lo], measurements[hi], name))
    primary = [row for row in comparisons
               if row["comparison"] == "equal_duration_terminal_windows"]
    center = [r for r in primary if r["port"] == "P2" and r["distance_um"] == 10]
    outside = [r for r in primary if r["port"] == "P2" and r["distance_um"] != 10]
    acceptance = dict(
        declared_geometry_and_single_factor="verified",
        central_10_um_relative_il="within_provisional_threshold"
        if all(r["screen"] == "within" for r in center) else "exceeds",
        all_sampled_planes_relative_il="exceeds"
        if any(r["screen"] == "exceeds" for r in outside) else "within",
        directional_xt="unassessable_below_resolution"
        if all(r["screen"] == "unassessable_below_resolution" for r in primary if r["port"] != "P2")
        else "see_per_monitor_results",
    )
    return dict(case_id=CASE, evidence=evidence, windows=metadata, observations=measurements,
                comparisons=comparisons, acceptance=acceptance, new_native_runs=0,
                guided_8_and_12="not_acquired", raw_material_grid="not_exported",
                raw_complex_fields="not_exported")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = report(args.history)
    path = HERE / "p3_time_60_g024_acceptance.json"
    data = json.dumps(results, indent=2) + "\n"
    if args.write:
        path.write_bytes(data.encode("utf-8"))
    else:
        require(path.read_text(encoding="utf-8") == data, "Time-control evidence changed")
    for row in results["comparisons"]:
        print(row)
    for name in ("baseline_shared_fixed", "extended_late_fixed", "extended_own_relative"):
        for row in results["observations"][name]:
            quantity = row.get("tail_minus_early_il_db", row.get("signal_to_conditional_threshold_db"))
            print(name, row["distance_um"], row["port"], row["scope"], quantity)


if __name__ == "__main__":
    main()

"""Run the P0 matched FullWAVE matrix with the frozen Phase 3 generator."""
import argparse
import hashlib
import json
import math
import msvcrt
from pathlib import Path
import re
import sys

import psutil

STUDY = Path(__file__).resolve().parents[1]
PHASE3 = STUDY.parent / "RSoft_OPTICAL_VALIDATION_PHASE3"
sys.path.insert(0, str(PHASE3 / "scripts"))

from convergence_runs import symbols
from crossing_runs import fdtd_design
from reduce_crossings import native_tmn
import run_rsoft as rs

ANGLES = (60.0, 75.0, 45.0, 90.0)
GRIDS = (.32, .30, .25, .24, .20, .18, .15, .12, .10, .08)
PRIORITY = (
    [(a, g) for g in (.18, .15, .12, .10, .08) for a in ANGLES[:2]]
    + [(a, g) for g in (.24, .18) for a in ANGLES[2:]]
    + [(a, g) for g in (.15, .12, .10, .08) for a in ANGLES[2:]]
    + [(a, g) for g in (.24, .20, .25, .30, .32) for a in ANGLES]
)
MATRIX = list(dict.fromkeys([(a, .24) for a in ANGLES[:2]] + PRIORITY))
PORTS = (8.0, 10.0, 12.0)
MPI = 4


def signature(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def design_for(angle, grid, pair):
    design = fdtd_design(angle, grid, 18.0, 10, 2, 150.0, PORTS, pair, True, True, True)
    return symbols(design, dict(boundary_min=-18.0, boundary_max=18.0,
                                boundary_min_y=0, fdtd_bc_bottom="FDTD_BC_SYMMETRIC"))


def legacy_name(angle, grid, role):
    tag = f"a{angle:.9g}_g{grid:g}_p18_y10_pml2_t150_ports8-10-12_half1_m0_s0_dt0_mpi4_ortho"
    return f"a{angle:.6g}_g{grid:g}_{signature(tag.encode())[:12]}_{role}"


def case_name(angle, grid):
    return f"a{angle:g}_g{grid:.2f}"


def parameters(install, inputs):
    return dict(solver_sha256=rs.digest(install / "bin/fullwave.exe"),
                launcher_sha256=rs.digest(install / "bin/fwmpirun.exe"), mpi=MPI,
                auxiliary_sha256={name: signature(data) for name, data in inputs.items()},
                options={}, expected=["out.tmn"])


def native_state(root, name, action, expected):
    for marker in sorted((root / name).glob("*/success.json")):
        claim = read_json(marker)
        path = marker.parent / claim["attempt"]
        meta = read_json(path / "execution.json")
        if (meta.get("success") is not True or meta.get("parameters") != expected
                or not (path / "design.ind").is_file()
                or rs.digest(path / "design.ind") != expected["input_sha256"]):
            continue
        hashes = claim["output_sha256"]
        if "out.tmn" not in hashes or not all(
                (path / key).is_file() and rs.digest(path / key) == value
                for key, value in hashes.items()):
            continue
        return path, dict(source=action, evidence_path=path.relative_to(root).as_posix(),
                          input_sha256=expected["input_sha256"], output_sha256=hashes,
                          mpi_ranks=expected["mpi"], logical_cpu_affinity=meta.get("logical_cpu_affinity"),
                          execution_seconds=meta.get("time_s"),
                          sampled_rank_rss_bytes=meta.get("sampled_mpi_rank_aggregate_rss_bytes"),
                          job_peak_commit_bytes=(meta.get("final_job_sample") or {}).get("peak_job_commit_bytes"))
    return None, {}


def validate_trace(path):
    with (path / "out.tmn").open(encoding="ascii") as f:
        for _ in range(3):
            next(f)
        last = None
        for row in f:
            if row.strip():
                last = float(row.split()[0])
    if last is None or last < 149.0 or last > 151.0:
        raise ValueError(f"FullWAVE trace cT is incomplete: {last}")
    native_log = (path / "log.txt").read_text(errors="replace")
    step = re.search(r"FDTD Auto Time Step = ([\d.]+)", native_log)
    cells = re.search(r"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)", native_log)
    if not step:
        raise ValueError("FullWAVE native log lacks realized time-step evidence")
    rank_x = re.findall(r"Rank (\d+): NX=(\d+)", native_log)
    return native_tmn(path), dict(final_ct_um=last, time_step_ct_um=float(step[1]),
                                  nx_ny_nz_nt=[int(x) for x in cells.groups()] if cells else None,
                                  native_grid_line_status="present" if cells else "missing_global_grid_line",
                                  reported_rank_nx={rank: int(nx) for rank, nx in rank_x},
                                  native_log_sha256=rs.digest(path / "log.txt"))


def optical_results(pair, control):
    def power(data, columns, window):
        return sum(data[i, 1024][window] for i in columns)

    result = []
    for j, distance in enumerate(PORTS):
        incident = (10 * j + 9,)
        minimum = min(power(data, incident, k) for data in (pair, control) for k in (0, 2))
        for port, offset in (("P2", 1), ("P3", 3), ("P4", 5)):
            scopes = [("fund", (10 * j + offset,), incident)]
            if distance == 10.0 and port == "P2":
                scopes.append(("guided_relative_only", range(31, 37), range(49, 55)))
            for scope, output, input_ in scopes:
                row = dict(port=port, distance_um=distance, scope=scope,
                           native_input_overlap_min=minimum, status="invalid_incident")
                result.append(row)
                if minimum < .01:
                    continue
                pins = [power(d, input_, k) for d in (pair, control) for k in (0, 2)]
                if min(pins) <= 0 or not all(map(math.isfinite, pins)):
                    continue
                p, p0, c, c0 = [
                    power(d, output, k) / pin
                    for ((d, k), pin) in zip(((pair, 0), (pair, 2), (control, 0), (control, 2)), pins)
                ]
                if min(p, p0, c, c0) < 0 or not all(map(math.isfinite, (p, p0, c, c0))):
                    row.update(status="invalid_output")
                    continue
                floor = max(c, abs(p - p0), abs(c - c0))
                row.update(pair_tail_ratio=p, control_tail_ratio=c, observed_floor=floor)
                if port == "P2" and min(p, p0, c, c0) > 0:
                    value = -10 * math.log10(p / c)
                    row.update(excess_il_db=value, tail_delta_db=abs(value + 10 * math.log10(p0 / c0)),
                               status="relative_candidate")
                elif port == "P2":
                    row.update(status="invalid_output")
                elif floor > 0:
                    resolved = p >= 10 * floor
                    row.update(conditional_xt_threshold_db=10 * math.log10(10 * floor),
                               status="resolved_in_configuration" if resolved else "below_resolution")
                    if resolved:
                        row.update(xt_candidate_db=10 * math.log10(p))
                else:
                    row.update(status="no_resolution_estimate")
    return result


def select_native(args, fingerprint, angle, grid, role, profiles):
    cid = case_name(angle, grid)
    deck = design_for(angle, grid, role == "pair")
    expected = dict(fingerprint, input_sha256=signature(deck))
    path, evidence = native_state(args.native_root / "runs", f"{cid}_{role}", "new_native", expected)
    if path is not None:
        return path, evidence
    bench_root = args.native_root / "cpu_benchmark"
    cohort_root = bench_root / "coarse_pair_concurrency" / cid / role / "runs"
    path, evidence = native_state(cohort_root, cid, "new_native", expected)
    if path is not None:
        return path, dict(evidence, evidence_root="cpu_benchmark",
                          evidence_path=path.relative_to(bench_root).as_posix(),
                          cpu_profile="validated_coarse_concurrency")
    for label in profiles:
        name = f"a{angle:g}_g{grid:.2f}_{label}_{role}"
        path, evidence = native_state(args.native_root / "cpu_benchmark", name, "new_native", expected)
        if path is not None:
            return path, dict(evidence, evidence_root="cpu_benchmark", cpu_profile=label)
    return native_state(args.history / "02_fullwave_convergence",
                        legacy_name(angle, grid, role), "strict_history", expected)


def process_case(args, inputs, fingerprint, angle, grid, historical_only):
    cid = case_name(angle, grid)
    row = dict(case_id=cid, angle_deg=angle, grid_um=grid, status="not_run", variants={})
    state = args.native_root / "state" / (cid + ".json")
    old = read_json(state) if state.is_file() else {}
    attempts = old.get("attempt_history", [])
    row["attempt_history"] = attempts
    traces = {}
    roles = ("control", "pair")
    profiles = list(dict.fromkeys((args.cpu_profile, "legacy4")))
    preferred = dict(fingerprint, mpi=args.selected_ranks)
    legacy = {role: select_native(args, fingerprint, angle, grid, role, profiles) for role in roles}
    selected = legacy if preferred == fingerprint else {
        role: select_native(args, preferred, angle, grid, role, profiles) for role in roles
    }
    # Keep an already completed matched pair, or finish an existing reference
    # with the same MPI decomposition before applying the measured new profile.
    if any(path is not None for path, _ in legacy.values()) and not all(
            path is not None for path, _ in selected.values()):
        preferred, selected = fingerprint, legacy
    for role in roles:
        deck = design_for(angle, grid, role == "pair")
        expected = dict(preferred, input_sha256=signature(deck))
        name = f"{cid}_{role}"
        path, evidence = selected[role]
        if path is None and historical_only:
            if row["variants"]:
                row.update(status="native_reference_only", reason="Crossing variant remains to be run.")
                rs.write_json(state, row)
            return
        if path is None:
            # This estimate follows the frozen Phase 3 runner. The separate reserve
            # and sustained memory-pressure checks are enforced by its Windows budget.
            cells = math.ceil(40 / grid) ** 2 * math.ceil(12 / grid)
            params = dict(role=role, expected_input_sha256=expected["input_sha256"],
                          estimated_cells=cells, prelaunch_available_bytes=psutil.virtual_memory().available)
            if any(p.info["name"].casefold() in ("fullwave.exe", "fwmpirun.exe")
                   for p in psutil.process_iter(["name"]) if p.info["name"]):
                row.update(status="resource_deferred", reason="Other FullWAVE process present")
                attempts.append(dict(params, status=row["status"], reason=row["reason"]))
                rs.write_json(state, row)
                return
            job = args.native_root / "runs" / name
            previous_deferrals = {item: item.stat().st_mtime_ns for item in job.glob("*/deferred.json")}
            row.update(status="running", active_variant=role)
            rs.write_json(state, row)
            try:
                ranks = preferred["mpi"]
                previous_launch = rs.budget.launch
                if args.use_physical_placement and (ranks == args.selected_ranks or args.verified_performance4):
                    from p0_cpu_bench import instrumented_launch, physical_cpu_ids
                    rs.budget.launch = instrumented_launch(previous_launch, physical_cpu_ids()[:ranks], {})
                try:
                    estimate = 95 * cells + 250 * 2**20
                    if args.use_physical_placement:
                        estimate = max(estimate, 130 * cells + (420 + 32 * max(ranks - 4, 0)) * 2**20)
                    rs.run(args.install, "runs", name, "fullwave", deck, ("out.tmn",), args.retries,
                           timeout=args.timeout, inputs=inputs, mpi=ranks, estimated_bytes=estimate)
                finally:
                    rs.budget.launch = previous_launch
            except Exception as error:
                row.update(status="failed_dispatch", reason=type(error).__name__)
                attempts.append(dict(params, status=row["status"], reason=row["reason"]))
                rs.write_json(state, row)
                print("dispatch exception", cid, role, error, flush=True)
                return
            path, evidence = native_state(args.native_root / "runs", name, "new_native", expected)
            if path is None:
                events = []
                for item in sorted(job.glob("*/attempt-*/execution.json")):
                    meta = read_json(item)
                    events.append(dict(path=item.relative_to(args.native_root).as_posix(),
                                       return_code=meta.get("return_code"), seconds=meta.get("time_s"),
                                       timed_out=bool(meta.get("timed_out")), cancelled=bool(meta.get("cancelled")),
                                       missing_outputs=meta.get("missing_outputs"), native_error_count=len(meta.get("solver_errors", []))))
                deferred = any(item.stat().st_mtime_ns != previous_deferrals.get(item)
                               for item in job.glob("*/deferred.json"))
                status = "resource_deferred" if deferred else "failed_native"
                reason = "Dispatch headroom check" if deferred else "Native run without a verified success marker"
                row.update(status=status, reason=reason)
                attempts.append(dict(params, status=status, reason=reason, native_events=events))
                rs.write_json(state, row)
                print(status, cid, role, flush=True)
                return
        try:
            traces[role], official = validate_trace(path)
        except (ValueError, KeyError, OSError) as error:
            row.update(status="failed_trace", reason=type(error).__name__)
            row["variants"][role] = evidence
            rs.write_json(state, row)
            print("invalid trace", cid, role, str(error), flush=True)
            return
        row["variants"][role] = dict(evidence, **official)
        row.pop("active_variant", None)
        rs.write_json(state, row)
    row["status"] = ("strict_history" if all(v["source"] == "strict_history" for v in row["variants"].values())
                     else "new_native" if all(v["source"] == "new_native" for v in row["variants"].values())
                     else "mixed_native_strict_history")
    row["observables"] = optical_results(traces["pair"], traces["control"])
    if not any(r["scope"] == "fund" and r["port"] == "P2" and r["distance_um"] == 10.0
               and r["status"] == "relative_candidate" for r in row["observables"]):
        row.update(status="failed_quality", reason="Central incident or through overlap invalid")
    rs.write_json(state, row)
    print(row["status"], cid, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--native-root", type=Path, required=True)
    ap.add_argument("--history", type=Path, required=True)
    ap.add_argument("--install", type=Path, required=True)
    ap.add_argument("--cases", nargs="+", metavar="CASE")
    ap.add_argument("--audit-history", action="store_true")
    ap.add_argument("--measured-cpu-profile", action="store_true",
                    help="Use the validated winning profile from the 45 degree P0 throughput benchmark.")
    ap.add_argument("--retries", type=int, choices=(0, 1), default=1)
    ap.add_argument("--timeout", type=float, default=10800)
    args = ap.parse_args()
    args.native_root = args.native_root.resolve()
    args.history = args.history.resolve(strict=True)
    args.install = args.install.resolve(strict=True)
    if args.native_root == args.history or args.history in args.native_root.parents:
        ap.error("The native work directory must be outside historical inputs.")
    args.native_root.mkdir(parents=True, exist_ok=True)
    (args.native_root / "state").mkdir(exist_ok=True)
    (args.native_root / "logs").mkdir(exist_ok=True)
    rs.ROOT = args.native_root
    fields = args.history / "00_baseline_audit/orthogonal_reference_fields"
    inputs = {p.name: p.read_bytes() for p in sorted(fields.glob("mode_*"))}
    if len(inputs) != 36:
        raise ValueError("Expected 36 frozen orthogonal reference fields")
    fingerprint = parameters(args.install, inputs)
    args.cpu_profile = "legacy4"
    args.selected_ranks = MPI
    args.use_physical_placement = False
    args.verified_performance4 = False
    if args.measured_cpu_profile:
        trial_set = read_json(args.native_root / "cpu_benchmark/a45_g0.24.json")
        profiles = {trial["label"]: trial for trial in trial_set["trials"]}
        winner = profiles[trial_set["best_trial"]]
        args.cpu_profile, args.selected_ranks = winner["label"], winner["mpi_ranks"]
        args.use_physical_placement = winner["label"] != "legacy4"
        args.verified_performance4 = profiles.get("performance4", {}).get("decision") in (
            "improved_throughput", "no_meaningful_speedup")
    requested = set(args.cases or [case_name(a, g) for a, g in MATRIX])
    if requested - {case_name(a, g) for a, g in MATRIX}:
        ap.error("Unknown P0 case")
    with (args.native_root / "p0.lock").open("a+b") as lock:
        if not lock.tell():
            lock.write(b"0")
            lock.flush()
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            ap.error("P0 native root already has an active runner.")
        rs.write_json(args.native_root / "fingerprint.json", fingerprint)
        for angle, grid in MATRIX:
            if case_name(angle, grid) in requested:
                if (args.native_root / "PAUSED").exists():
                    break
                process_case(args, inputs, fingerprint, angle, grid, args.audit_history)


if __name__ == "__main__":
    main()

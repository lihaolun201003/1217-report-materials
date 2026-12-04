"""Check two independent coarse FullWAVE variants on disjoint CPU allocations."""
import argparse
import ctypes
from ctypes import wintypes
import msvcrt
from pathlib import Path
import subprocess
import sys
import time

import psutil

from p0_cpu_bench import instrumented_launch, physical_cpu_ids
from p0_run import design_for, native_state, optical_results, parameters, read_json, signature, validate_trace
import run_rsoft as rs
import windows_budget as budget

BASELINE = "a45_g0.24"
ROLES = ("control", "pair")


def worker(args):
    case = f"a{args.angle:g}_g{args.grid:.2f}"
    root = args.native_root / "cpu_benchmark" / "coarse_pair_concurrency" / case / args.role
    (root / "logs").mkdir(parents=True, exist_ok=True)
    rs.ROOT = root
    source = args.history / "00_baseline_audit/orthogonal_reference_fields"
    fields = {p.name: p.read_bytes() for p in sorted(source.glob("mode_*"))}
    if len(fields) != 36:
        raise ValueError("Missing frozen reference fields.")
    deck = design_for(args.angle, args.grid, args.role == "pair")
    fp = dict(parameters(args.install, fields), mpi=args.ranks, input_sha256=signature(deck))
    launcher = budget.launch
    budget.launch = instrumented_launch(launcher, args.cpus, {})
    try:
        rs.run(args.install, "runs", case, "fullwave", deck, ("out.tmn",), 0,
               timeout=1800, inputs=fields, mpi=args.ranks, estimated_bytes=args.estimated_bytes)
    finally:
        budget.launch = launcher
    path, evidence = native_state(root / "runs", case, "native_cohort_benchmark", fp)
    if path is None:
        rs.write_json(root / "result.json", dict(status="native_or_resource_failure"))
        return
    _, native = validate_trace(path)
    accounting = read_json(path / "benchmark_accounting.json")
    rs.write_json(root / "result.json", dict(
        status="success", **evidence, **native, **accounting,
        root_relative_attempt=path.relative_to(args.native_root).as_posix(),
        output_bytes=sum(p.stat().st_size for p in path.glob("out.*")),
    ))


def commit_headroom_bytes():
    class PerformanceInfo(ctypes.Structure):
        _fields_ = [("size", wintypes.DWORD)] + [(name, ctypes.c_size_t) for name in (
            "commit_total", "commit_limit", "commit_peak", "physical_total", "physical_available",
            "system_cache", "kernel_total", "kernel_paged", "kernel_nonpaged", "page_size"
        )] + [("handles", wintypes.DWORD), ("processes", wintypes.DWORD), ("threads", wintypes.DWORD)]

    info = PerformanceInfo()
    info.size = ctypes.sizeof(info)
    if not ctypes.windll.psapi.GetPerformanceInfo(ctypes.byref(info), info.size):
        return None
    return (info.commit_limit - info.commit_total) * info.page_size


def supervise(args):
    archive = args.native_root / "cpu_benchmark"
    case = f"a{args.angle:g}_g{args.grid:.2f}"
    baseline_data = read_json(archive / f"{BASELINE}.json")
    if args.production:
        probe = read_json(archive / f"{BASELINE}_concurrency.json")
        if probe["decision"] != "improved_throughput":
            raise ValueError("A verified throughput improvement is required for concurrent production.")
    serial = next(row for row in baseline_data["trials"] if row["label"] == baseline_data["best_trial"])
    ranks = serial["mpi_ranks"]
    ids = physical_cpu_ids()
    record = dict(trial="coarse_production" if args.production else "same_decks_disjoint_cpu_allocations",
                  angle_deg=args.angle, grid_um=args.grid,
                  serial_configuration=serial["label"], serial_pair_seconds=serial["paired_seconds"],
                  ranks_per_native_variant=ranks, concurrent_variants=2)
    result_path = archive / f"{case}_concurrency.json"
    if result_path.is_file() and read_json(result_path)["decision"] != "resource_deferred":
        print("Existing coarse cohort already measured.", flush=True)
        return
    estimated = max(max(m["job_peak_commit_bytes"] for m in serial["members"]) * (.24 / args.grid) ** 3 + 128 * 2**20, 800 * 2**20)
    estimated = int(estimated)
    memory = psutil.virtual_memory()
    record.update(initial_available_phys_bytes=memory.available, estimated_bytes_per_job=estimated,
                  disk_free_before_bytes=psutil.disk_usage(str(args.native_root)).free)
    reasons = []
    if args.production:
        failures = [
            item.name for item in sorted(archive.glob("a*_concurrency.json"))
            if item != result_path and read_json(item).get("trial") == "coarse_production"
            and read_json(item).get("decision") == "native_or_resource_failure"
        ]
        if failures:
            reasons.append("prior_production_cohort_failed")
            record["prior_failed_cohorts"] = failures
    if len(ids) < 2 * ranks:
        reasons.append("insufficient_disjoint_physical_cores")
    if memory.available < 2 * estimated + .24 * memory.total:
        reasons.append("insufficient_memory_headroom")
    commit_available = commit_headroom_bytes()
    record["initial_system_commit_headroom_bytes"] = commit_available
    if commit_available is not None and commit_available < 2 * estimated:
        reasons.append("insufficient_system_commit_headroom")
    if record["disk_free_before_bytes"] < 2**30:
        reasons.append("insufficient_disk_headroom")
    if psutil.cpu_percent(interval=2) > 65:
        reasons.append("busy_host_before_dispatch")
    if reasons:
        rs.write_json(result_path, dict(record, decision="resource_deferred", reasons=reasons))
        return
    with (args.native_root / "p0.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        if (args.native_root / "PAUSED").exists() or any(
                (p.info["name"] or "").casefold() in ("fullwave.exe", "fwmpirun.exe")
                for p in psutil.process_iter(["name"])):
            raise RuntimeError("P0 coarse benchmark requires an idle solver dispatch boundary.")
        start = time.monotonic()
        proc = []
        try:
            for i, role in enumerate(ROLES):
                cpus = [str(c) for c in ids[i * ranks:(i + 1) * ranks]]
                proc.append(subprocess.Popen([
                    sys.executable, "-B", str(Path(__file__).resolve()), "--native-root", str(args.native_root),
                    "--history", str(args.history), "--install", str(args.install),
                    "--role", role, "--angle", str(args.angle), "--grid", str(args.grid),
                    "--ranks", str(ranks), "--estimated-bytes", str(estimated), "--cpus", *cpus,
                ]))
            samples = []
            while any(p.poll() is None for p in proc):
                cpu = psutil.cpu_percent(interval=2)
                avail = psutil.virtual_memory().available
                samples.append((cpu, avail, psutil.swap_memory().used))
        finally:
            for p in proc:
                p.wait()
        elapsed = time.monotonic() - start
    record.update(wall_seconds=elapsed, speedup=None if args.production else serial["paired_seconds"] / elapsed,
                  mean_host_cpu_percent=sum(x[0] for x in samples) / len(samples),
                  peak_host_cpu_percent=max(x[0] for x in samples),
                  min_available_phys_bytes=min(x[1] for x in samples),
                  max_system_swap_used_bytes=max(x[2] for x in samples),
                  disk_free_after_bytes=psutil.disk_usage(str(args.native_root)).free)
    rows, raw = {}, {}
    for p, role in zip(proc, ROLES):
        status = archive / "coarse_pair_concurrency" / case / role / "result.json"
        rows[role] = read_json(status) if p.returncode == 0 and status.is_file() else dict(status="worker_failed")
        if rows[role]["status"] == "success":
            raw[role], _ = validate_trace(args.native_root / rows[role]["root_relative_attempt"])
    record["members"] = rows
    if len(raw) == 2:
        starts = [int(Path(x["root_relative_attempt"]).name.split("-")[-1]) / 1e9 for x in rows.values()]
        ends = [start + x["execution_seconds"] for start, x in zip(starts, rows.values())]
        overlap = max(0., min(ends) - max(starts))
        record.update(native_solver_overlap_seconds=overlap, native_variant_elapsed_span_seconds=max(ends) - min(starts))
        observations = optical_results(raw["pair"], raw["control"])
        relative = {r["scope"]: r["excess_il_db"] for r in observations if r["distance_um"] == 10 and "excess_il_db" in r}
        xt = {r["port"]: r.get("xt_candidate_db") for r in observations
              if r["distance_um"] == 10 and r["port"] in ("P3", "P4")}
        if args.production:
            if len(relative) != 2:
                decision = "invalid_production_observables"
            else:
                root_alias = args.native_root / "cpu_benchmark"
                variants = {}
                for role, item in rows.items():
                    fields = ("input_sha256", "output_sha256", "mpi_ranks", "logical_cpu_affinity",
                              "execution_seconds", "sampled_rank_rss_bytes", "job_peak_commit_bytes",
                              "final_ct_um", "time_step_ct_um", "nx_ny_nz_nt", "native_grid_line_status",
                              "reported_rank_nx", "native_log_sha256")
                    attempt = args.native_root / item["root_relative_attempt"]
                    variants[role] = dict({k: item.get(k) for k in fields}, source="new_native",
                                          evidence_root="cpu_benchmark",
                                          evidence_path=attempt.relative_to(root_alias).as_posix(),
                                          cpu_profile="validated_coarse_concurrency")
                ledger = args.native_root / "state" / f"{case}.json"
                rs.write_json(ledger, dict(case_id=case, angle_deg=args.angle, grid_um=args.grid,
                                           variants=variants, status="new_native", observables=observations,
                                           attempt_history=[]))
                decision = ("validated_coarse_production" if record["min_available_phys_bytes"] >= .20 * memory.total
                            else "validated_coarse_production_under_memory_pressure")
            record.update(center_relative_il_db=relative, center_resolved_xt_db=xt)
            rs.write_json(result_path, dict(record, decision=decision))
            print(decision, round(elapsed, 3), flush=True)
            return
        ref_il = serial["center_relative_il_db"]
        ref_xt = serial["center_resolved_xt_db"]
        il_delta = {key: abs(relative[key] - ref_il[key]) for key in relative.keys() & ref_il.keys()}
        xt_delta = {k: abs(v - xt[k]) for k, v in ref_xt.items() if v is not None and xt.get(k) is not None}
        detection_changes = any((v is None) != (xt.get(k) is None) for k, v in ref_xt.items())
        record.update(center_relative_il_db=relative, center_resolved_xt_db=xt,
                      relative_il_abs_change_db=il_delta, xt_abs_change_db=xt_delta)
        if len(il_delta) != 2 or max(il_delta.values()) > .001 or detection_changes or any(v > .2 for v in xt_delta.values()):
            decision = "optical_replay_difference"
        elif overlap <= 0:
            decision = "no_measured_concurrent_overlap"
        elif record["min_available_phys_bytes"] < .20 * memory.total:
            decision = "memory_pressure"
        else:
            decision = "improved_throughput" if record["speedup"] > 1.05 else "no_meaningful_speedup"
    else:
        decision = "native_or_resource_failure"
    rs.write_json(result_path, dict(record, decision=decision))
    print(decision, round(elapsed, 3), record["speedup"], flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native-root", type=Path, required=True)
    p.add_argument("--history", type=Path, required=True)
    p.add_argument("--install", type=Path, required=True)
    p.add_argument("--role", choices=ROLES)
    p.add_argument("--angle", type=float, default=45.)
    p.add_argument("--grid", type=float, default=.24)
    p.add_argument("--production", action="store_true")
    p.add_argument("--ranks", type=int)
    p.add_argument("--cpus", type=int, nargs="+")
    p.add_argument("--estimated-bytes", type=int)
    args = p.parse_args()
    args.native_root = args.native_root.resolve(strict=True)
    if args.grid < .24:
        p.error("This cohort is limited to grids of 0.24 um or coarser.")
    if args.production and args.angle == 45 and args.grid == .24:
        p.error("The scientific 45-degree baseline has already been measured.")
    if not args.production and not args.role and (args.angle, args.grid) != (45., .24):
        p.error("Use the benchmark fixture or an explicitly requested coarse production case.")
    if args.role:
        if not (args.ranks and args.cpus and args.estimated_bytes):
            p.error("Incomplete worker configuration.")
        worker(args)
    else:
        supervise(args)


if __name__ == "__main__":
    main()

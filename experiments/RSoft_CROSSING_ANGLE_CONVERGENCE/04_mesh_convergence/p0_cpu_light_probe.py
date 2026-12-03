"""Check two independent coarse FullWAVE variants on disjoint CPU allocations."""
import argparse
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

ANGLE, GRID = 45.0, .24
CASE = "a45_g0.24"
ROLES = ("control", "pair")


def worker(args):
    root = args.native_root / "cpu_benchmark" / "coarse_pair_concurrency" / args.role
    (root / "logs").mkdir(parents=True, exist_ok=True)
    rs.ROOT = root
    source = args.history / "00_baseline_audit/orthogonal_reference_fields"
    fields = {p.name: p.read_bytes() for p in sorted(source.glob("mode_*"))}
    if len(fields) != 36:
        raise ValueError("Missing frozen reference fields.")
    deck = design_for(ANGLE, GRID, args.role == "pair")
    fp = dict(parameters(args.install, fields), mpi=args.ranks, input_sha256=signature(deck))
    launcher = budget.launch
    budget.launch = instrumented_launch(launcher, args.cpus, {})
    try:
        rs.run(args.install, "runs", CASE, "fullwave", deck, ("out.tmn",), 0,
               timeout=1800, inputs=fields, mpi=args.ranks, estimated_bytes=args.estimated_bytes)
    finally:
        budget.launch = launcher
    path, evidence = native_state(root / "runs", CASE, "native_cohort_benchmark", fp)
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


def supervise(args):
    archive = args.native_root / "cpu_benchmark"
    baseline_data = read_json(archive / f"{CASE}.json")
    serial = next(row for row in baseline_data["trials"] if row["label"] == baseline_data["best_trial"])
    ranks = serial["mpi_ranks"]
    ids = physical_cpu_ids()
    record = dict(trial="same_decks_disjoint_cpu_allocations", angle_deg=ANGLE, grid_um=GRID,
                  serial_configuration=serial["label"], serial_pair_seconds=serial["paired_seconds"],
                  ranks_per_native_variant=ranks, concurrent_variants=2)
    result_path = archive / f"{CASE}_concurrency.json"
    estimated = max(max(m["job_peak_commit_bytes"] for m in serial["members"]) + 128 * 2**20, 800 * 2**20)
    memory = psutil.virtual_memory()
    record.update(initial_available_phys_bytes=memory.available, estimated_bytes_per_job=estimated,
                  disk_free_before_bytes=psutil.disk_usage(str(args.native_root)).free)
    reasons = []
    if len(ids) < 2 * ranks:
        reasons.append("insufficient_disjoint_physical_cores")
    if memory.available < 2 * estimated + .24 * memory.total:
        reasons.append("insufficient_memory_headroom")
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
                    "--role", role, "--ranks", str(ranks), "--estimated-bytes", str(estimated), "--cpus", *cpus,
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
    record.update(wall_seconds=elapsed, speedup=serial["paired_seconds"] / elapsed,
                  mean_host_cpu_percent=sum(x[0] for x in samples) / len(samples),
                  peak_host_cpu_percent=max(x[0] for x in samples),
                  min_available_phys_bytes=min(x[1] for x in samples),
                  max_system_swap_used_bytes=max(x[2] for x in samples),
                  disk_free_after_bytes=psutil.disk_usage(str(args.native_root)).free)
    rows, raw = {}, {}
    for p, role in zip(proc, ROLES):
        status = archive / "coarse_pair_concurrency" / role / "result.json"
        rows[role] = read_json(status) if p.returncode == 0 and status.is_file() else dict(status="worker_failed")
        if rows[role]["status"] == "success":
            raw[role], _ = validate_trace(args.native_root / rows[role]["root_relative_attempt"])
    record["members"] = rows
    if len(raw) == 2:
        observations = optical_results(raw["pair"], raw["control"])
        relative = {r["scope"]: r["excess_il_db"] for r in observations if r["distance_um"] == 10 and "excess_il_db" in r}
        xt = {r["port"]: r.get("xt_candidate_db") for r in observations
              if r["distance_um"] == 10 and r["port"] in ("P3", "P4")}
        ref_il = serial["center_relative_il_db"]
        ref_xt = serial["center_resolved_xt_db"]
        il_delta = {key: abs(relative[key] - ref_il[key]) for key in relative.keys() & ref_il.keys()}
        xt_delta = {k: abs(v - xt[k]) for k, v in ref_xt.items() if v is not None and xt.get(k) is not None}
        detection_changes = any((v is None) != (xt.get(k) is None) for k, v in ref_xt.items())
        record.update(center_relative_il_db=relative, center_resolved_xt_db=xt,
                      relative_il_abs_change_db=il_delta, xt_abs_change_db=xt_delta)
        if len(il_delta) != 2 or max(il_delta.values()) > .001 or detection_changes or any(v > .2 for v in xt_delta.values()):
            decision = "optical_replay_difference"
        elif record["min_available_phys_bytes"] < .20 * memory.total:
            decision = "memory_pressure"
        else:
            decision = "improved_throughput" if record["speedup"] > 1.05 else "no_meaningful_speedup"
    else:
        decision = "native_or_resource_failure"
    rs.write_json(result_path, dict(record, decision=decision))
    print(decision, round(elapsed, 3), round(record["speedup"], 3), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native-root", type=Path, required=True)
    p.add_argument("--history", type=Path, required=True)
    p.add_argument("--install", type=Path, required=True)
    p.add_argument("--role", choices=ROLES)
    p.add_argument("--ranks", type=int)
    p.add_argument("--cpus", type=int, nargs="+")
    p.add_argument("--estimated-bytes", type=int)
    args = p.parse_args()
    args.native_root = args.native_root.resolve(strict=True)
    if args.role:
        if not (args.ranks and args.cpus and args.estimated_bytes):
            p.error("Incomplete worker configuration.")
        worker(args)
    else:
        supervise(args)


if __name__ == "__main__":
    main()

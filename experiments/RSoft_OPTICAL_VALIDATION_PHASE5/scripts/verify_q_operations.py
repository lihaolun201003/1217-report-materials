"""Verify Q logs, output hashes and actual host state after the foreground queue exits."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import statistics

from q_scheduler import PHASE, Queue, digest, production_jobs, read_json, write_json


def rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8-sig") as source:
        return list(csv.DictReader(source))


def extrema(data: list[dict[str, str]], field: str, reduction, convert=int):
    values = [convert(row[field]) for row in data if row.get(field)]
    return reduction(values) if values else None


def observed_resources(samples: list[dict[str, str]]) -> dict:
    return {
        "sample_count": len(samples),
        "mean_host_cpu_percent": extrema(samples, "host_cpu_percent", statistics.mean, float),
        "peak_host_cpu_percent": extrema(samples, "host_cpu_percent", max, float),
        "samples_at_or_over_80_percent": sum(float(row["host_cpu_percent"]) >= 80 for row in samples),
        "minimum_available_ram_bytes": extrema(samples, "host_available_bytes", min),
        "minimum_disk_free_bytes": extrema(samples, "disk_free_bytes", min),
        "peak_sampled_job_rss_bytes": extrema(samples, "process_rss_bytes", max),
        "peak_sampled_native_solvers": extrema(samples, "native_solver_count", max),
    }


def verify(queue: Queue) -> dict:
    state = queue.status()
    execution = rows(queue.runtime / "execution_index.csv")
    resource = rows(queue.runtime / "resource_usage.csv")
    runtime_checkpoint = state["checkpoint"] or {}
    global_checkpoint = read_json(queue.global_checkpoint, {})
    evidence = {}
    checks = {
        "checkpoint_completed_and_no_remaining_jobs": runtime_checkpoint.get("status") == "completed"
        and runtime_checkpoint.get("queue_status") == "foreground_batch_closed"
        and runtime_checkpoint.get("scheduler_pid") is None
        and runtime_checkpoint.get("remaining") == [],
        "historical_checkpoint_keys_preserved": all(
            f"task_{letter}" in global_checkpoint for letter in "BCDEFGHIJKLMNOP"
        ),
        "global_checkpoint_matches_runtime": global_checkpoint.get("task_Q", {}).get("operational")
        == runtime_checkpoint,
        "global_lock_free": state["global_queue_lock"] == "free",
        "no_native_solver_processes_observed": state["native_solvers"] == [],
        "no_phase5_scheduler_processes_observed": not any(
            state[name] for name in ("historical_schedulers", "q_schedulers", "q_board_processes")
        ),
        "python_process_command_lines_available": state["python_command_line_unavailable"] == [],
        "resource_samples_present_and_no_native_solver_observed": bool(resource)
        and not any(int(row["native_solver_count"]) for row in resource),
    }
    for job in queue.jobs:
        events = [row for row in execution if row["job"] == job.title]
        last = events[-1] if events else {}
        key = last.get("input_key")
        completed = [row for row in events if row["input_key"] == key and row["status"] == "completed"]
        root = queue.runtime / "attempts" / job.title / key if key else None
        success = read_json(root / "success.json", {}) if root else {}
        current_key, current_inputs = queue.manifest(job)
        saved_inputs = read_json(root / "inputs.json", {}) if root else {}
        checks[f"{job.title}_recorded_inputs_match_current_sources"] = (
            current_key == key and current_inputs == saved_inputs
        )
        attempt = root / success["attempt"] if root and success.get("attempt") else None
        outputs = {
            name: digest(queue.phase / "board_results" / name) for name in job.outputs
            if (queue.phase / "board_results" / name).is_file()
        }
        checks[f"{job.title}_completed_verified_and_reused"] = (
            last.get("status") == "cache_hit"
            and len(completed) >= 1
            and success.get("input_key") == key
            and success.get("outputs_sha256") == outputs
            and set(outputs) == set(job.outputs)
        )
        evidence[job.title] = {
            "last_status": last.get("status"), "last_input_key": key, "successful_attempt": success.get("attempt"),
            "event_counts": dict(Counter(row["status"] for row in events)),
            "published_output_sha256": outputs,
            "retained_local_attempt_log_sha256": {
                name: digest(attempt / name) for name in ("stdout.log", "stderr.log", "result.json")
                if attempt and (attempt / name).is_file()
            },
        }
    return {
        "observed_utc": state["utc"], "checks": checks, "passed": sum(checks.values()),
        "total": len(checks), "scientific_native_launches_in_Q": 0,
        "license_requests_in_Q": 0, "concurrent_production_jobs_limit": 1,
        "scheduler_cache_key": "file SHA-256, Python/dependency versions and frozen RSoft evidence version",
        "sampling_note": "Recorded snapshots are sampled estimates, not CPU time-weighted utilization.",
        "combined_run_resource_observations": observed_resources(resource),
        "run_events": dict(Counter(row["status"] for row in execution)), "jobs": evidence,
        "closeout": {key: state[key] for key in (
            "control", "global_queue_lock", "native_solvers", "historical_schedulers",
            "q_schedulers", "q_board_processes", "python_command_line_unavailable", "resources"
        )},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save an audited JSON snapshot in Phase 5 logs")
    args = parser.parse_args()
    report = verify(Queue(PHASE, production_jobs(PHASE)))
    if args.write:
        write_json(PHASE / "logs/Q_OPERATIONS_ACCEPTANCE.json", report)
    print(f"Q operational checks: {report['passed']}/{report['total']}")
    if report["passed"] != report["total"]:
        print("Pending or failed: " + ", ".join(name for name, state in report["checks"].items() if not state))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

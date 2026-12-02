"""Foreground Phase 5 Q scheduler for local reductions and acceptance tests."""
from __future__ import annotations

import argparse
from contextlib import contextmanager, suppress
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

import psutil


PHASE = Path(__file__).resolve().parents[1]
GIB = 1024**3
FAILURE_LIMIT = 2
SOLVERS = {
    "fem", "femsim", "femsimw32", "beamprop", "bpm", "bsim", "bsimw32",
    "fullwave", "fullwavew32", "fw", "fw32", "fwmpi", "fwmpirun", "simul",
}
HISTORICAL_SCHEDULERS = {
    "scheduler_b.py", "native_b.py", "scheduler_d.py", "native_e.py", "run_e.py",
    "queue_f.py", "queue_g.py", "queue_h.py", "queue_i.py", "native_j.py", "native_k.py",
    "run_m.py", "run_n.py", "run_o.py", "queue_p.py",
}
ENV = {
    **os.environ,
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTHONUTF8": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
}
PYTHON = (sys.executable, "-X", "utf8", "-B", "-u")
BOARD_OUTPUTS = (
    "Q_scheme_inventory.csv", "Q_board_summary.csv", "Q_route_loss.csv",
    "Q_loss_component_coverage.csv", "Q_crossing_coverage.csv",
    "Q_crosstalk_coverage.csv", "Q_sensitivity.csv", "Q_crosstalk_route_mask.csv",
    "Q_engineering_diagnostics.csv", "Q_BOARD_COMPARISON_REPORT.md", "Q_board_verification.json",
)
EXEC_FIELDS = ("utc", "stage", "job", "status", "input_key", "attempt", "detail")
RESOURCE_FIELDS = (
    "utc", "stage", "job", "pid", "host_cpu_percent", "host_available_bytes",
    "process_rss_bytes", "disk_free_bytes", "output_bytes", "native_solver_count",
)


@dataclass(frozen=True)
class Job:
    title: str
    command: tuple[str, ...]
    inputs: tuple[str, ...] = ()
    list_command: tuple[str, ...] = ()
    outputs: tuple[str, ...] = ()
    timeout_s: int = 600


def restored_provenance(phase: Path) -> Path | None:
    manifest = phase / "archive/PUBLISH_ALLOWLIST.csv"
    probes = {
        "00_audit/geometry_evidence.json",
        "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
        "M_single_channel_budget/board_per_route_loss_v2.csv",
        "M_single_channel_budget/route_component_intervals.csv",
    }
    if not manifest.is_file():
        return None
    with manifest.open(newline="", encoding="utf-8-sig") as source:
        matches = {row["restore_as"]: row for row in csv.DictReader(source)
                   if row.get("restore_as") in probes
                   and row.get("transformation") == "portable_workspace_provenance"}
    for probe in sorted(matches, key=lambda name: (phase / name).stat().st_size
                        if (phase / name).is_file() else 0):
        target = phase / probe
        row = matches[probe]
        if target.is_file() and row["restored_sha256"] != row["source_sha256"]:
            if digest(target) == row["restored_sha256"]:
                return manifest
    return None


def production_jobs(phase: Path) -> tuple[Job, ...]:
    board = (str(phase / "scripts/evaluate_q_boards.py"),)
    portable_manifest = restored_provenance(phase)
    portable_args = ("--portable-provenance", str(portable_manifest)) if portable_manifest else ()
    portable_inputs = ("archive/PUBLISH_ALLOWLIST.csv",) if portable_manifest else ()
    library = (str(phase / "scripts/build_optical_db_v2.py"),)
    database = "optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/database.json"
    return (
        Job("board", board + ("--output", "{output}") + portable_args, inputs=portable_inputs,
            list_command=board + ("--list-inputs",),
            outputs=BOARD_OUTPUTS, timeout_s=1800),
        Job("library_check", library + ("--check",), inputs=(database,),
            list_command=library + ("--list-inputs",)),
        Job("board_tests", ("-m", "unittest", "discover", "-s", "tests", "-p", "test_q_boards.py"),
            inputs=("tests/test_q_boards.py", *(f"board_results/{name}" for name in BOARD_OUTPUTS)),
            list_command=board + ("--list-inputs",)),
        Job("api_tests", ("-m", "unittest", "discover", "-s", "tests", "-p", "test_optical_model_v2.py"),
            inputs=("tests/test_optical_model_v2.py", "api/optical_model_v2.py", database),
            list_command=library + ("--list-inputs",)),
        Job("scheduler_tests", ("-m", "unittest", "discover", "-s", "tests", "-p", "test_q_scheduler.py"),
            inputs=("tests/test_q_scheduler.py",)),
    )


def utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def read_json(path: Path, fallback=None):
    try:
        return json.loads(path.read_text(encoding="utf-8-sig"))
    except FileNotFoundError:
        return fallback


def write_json(path: Path, value) -> None:
    temp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    temp.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                    encoding="utf-8")
    os.replace(temp, path)


def write_root_q_state(path: Path, state: dict) -> None:
    # Preserve the raw A–P JSON members, including historical duplicate keys and line endings.
    original = path.read_bytes().decode("utf-8") if path.exists() else "{}\n"
    checkpoint = json.loads(original.removeprefix("\ufeff"))
    line_end = "\r\n" if "\r\n" in original else "\n"
    marker = f'{line_end}  "task_Q": '
    closing = original.rfind("}")
    if "task_Q" in checkpoint:
        position = original.rfind(marker, 0, closing)
        if position < 0 or set(json.loads("{" + original[position:])) != {"task_Q"}:
            raise ValueError("Expected task_Q as the terminal root checkpoint member")
        prefix = original[:position]
    else:
        prefix = original[:closing].rstrip() + ("," if checkpoint else "")
    q_member = {**checkpoint.get("task_Q", {}), "operational": state}
    encoded = json.dumps(q_member, ensure_ascii=False, indent=2, allow_nan=False)
    temporary = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    temporary.write_bytes((prefix + marker + encoded.replace("\n", line_end + "  ")
                           + line_end + original[closing:]).encode("utf-8"))
    os.replace(temporary, path)


def append_csv(path: Path, fields: tuple[str, ...], row: tuple) -> None:
    with path.open("a", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        if stream.tell() == 0:
            writer.writerow(fields)
        writer.writerow(row)


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


@contextmanager
def queue_lock(path: Path, *, read_only: bool = False):
    if read_only and not path.exists():
        yield
        return
    with path.open("rb" if read_only else "a+b") as handle:
        handle.seek(0)
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            try:
                yield
            finally:
                fcntl.flock(handle, fcntl.LOCK_UN)


def process_inventory() -> dict:
    rows = {"native_solvers": [], "historical_schedulers": [], "q_schedulers": [],
            "q_board_processes": [], "python_command_line_unavailable": []}
    for process in psutil.process_iter(("pid", "name", "cmdline"), ad_value=None):
        pid, image, arguments = (process.info[k] for k in ("pid", "name", "cmdline"))
        if pid == os.getpid():
            continue
        name = Path(image or "").stem.casefold()
        if name in SOLVERS:
            rows["native_solvers"].append({"pid": pid, "name": name})
        if not name.startswith("python"):
            continue
        if arguments is None:
            rows["python_command_line_unavailable"].append(pid)
            continue
        files = {Path(arg).name.casefold() for arg in arguments}
        if files & HISTORICAL_SCHEDULERS:
            rows["historical_schedulers"].append(pid)
        if "q_scheduler.py" in files and files & {"run", "resume"}:
            rows["q_schedulers"].append(pid)
        if "evaluate_q_boards.py" in files and "--list-inputs" not in files:
            rows["q_board_processes"].append(pid)
    return rows


def resource_snapshot(phase: Path, *, cpu_interval: float | None = None) -> dict:
    vm = psutil.virtual_memory()
    return {
        "host_cpu_percent": psutil.cpu_percent(interval=cpu_interval), "host_available_bytes": vm.available,
        "host_memory_total_bytes": vm.total, "disk_free_bytes": shutil.disk_usage(phase).free,
        "host_logical_cpus": psutil.cpu_count(), "host_physical_cores": psutil.cpu_count(logical=False),
    }


def owned_processes(worker: subprocess.Popen) -> list[psutil.Process]:
    if worker.poll() is None:
        with suppress(psutil.NoSuchProcess):
            parent = psutil.Process(worker.pid)
            return [*reversed(parent.children(recursive=True)), parent]
    return []


def worker_rss(group: list[psutil.Process]) -> int:
    total = 0
    for process in group:
        with suppress(psutil.NoSuchProcess, psutil.AccessDenied):
            total += process.memory_info().rss
    return total


def terminate_worker(worker: subprocess.Popen, tracked: dict[int, psutil.Process]) -> None:
    tracked.update((member.pid, member) for member in owned_processes(worker))
    group = [member for member in tracked.values() if member.is_running()]
    for member in group:
        with suppress(psutil.NoSuchProcess):
            member.terminate()
    _, remaining = psutil.wait_procs(group, timeout=3)
    for member in remaining:
        with suppress(psutil.NoSuchProcess):
            member.kill()
    _, remaining = psutil.wait_procs(remaining, timeout=3)
    if remaining:
        raise OSError("Known Q child did not exit")
    worker.wait(timeout=5)


def selected_versions() -> dict[str, str]:
    versions = {"python": platform.python_version(), "rsoft_evidence": "2020.03"}
    for library in ("numpy", "scipy", "psutil", "shapely"):
        try:
            versions[library] = importlib.metadata.version(library)
        except importlib.metadata.PackageNotFoundError:
            continue
    return versions


class Queue:
    def __init__(self, phase: Path, jobs: tuple[Job, ...]):
        self.phase = phase.resolve()
        self.repo = self.phase.parents[1]
        self.jobs = jobs
        self.runtime = self.phase / "logs/q_scheduler"
        self.lock = self.phase / ".phase5_queue.lock"
        self.control = self.runtime / "control.json"
        self.checkpoint = self.runtime / "checkpoint.json"
        self.global_checkpoint = self.phase / "checkpoint.json"

    def request(self, action: str) -> None:
        self.runtime.mkdir(parents=True, exist_ok=True)
        write_json(self.control, {"action": action, "utc": utc()})

    def signal(self) -> str:
        return read_json(self.control, {}).get("action", "run")

    def state(self, status: str, jobs: list[str], active: str | None = None,
              detail: str | None = None) -> None:
        state = {
            "stage": "Q", "status": status,
            "queue_status": "foreground_running" if status == "running" else "foreground_batch_closed",
            "scheduler_pid": os.getpid() if status == "running" else None,
            "active_job": active, "remaining": jobs, "updated_utc": utc(),
            "native_launches": 0, "detail": detail,
            "runtime_index": "logs/q_scheduler/execution_index.csv",
            "runtime_telemetry": "logs/q_scheduler/resource_usage.csv",
        }
        write_json(self.checkpoint, state)
        write_root_q_state(self.global_checkpoint, state)

    def record(self, job: str, state: str, key: str = "", attempt: str = "", detail: str = "") -> None:
        row = (utc(), "Q", job, state, key, attempt, detail)
        append_csv(self.runtime / "execution_index.csv", EXEC_FIELDS, row)
        print(f"Q {job} {state} {detail}".rstrip(), flush=True)

    def status(self) -> dict:
        if not self.lock.exists():
            lock = "absent"
        else:
            try:
                with queue_lock(self.lock, read_only=True):
                    lock = "free"
            except OSError:
                lock = "held_or_inaccessible"
        return {"utc": utc(), "stage": "Q", "control": self.signal(), "global_queue_lock": lock,
                "checkpoint": read_json(self.checkpoint), **process_inventory(),
                "resources": resource_snapshot(self.phase, cpu_interval=.25)}

    def manifest(self, job: Job) -> tuple[str, dict]:
        source_paths = {Path(__file__).resolve(), *(self.phase / name for name in job.inputs)}
        if job.list_command:
            result = subprocess.run([*PYTHON, *job.list_command], cwd=self.phase, env=ENV,
                                    capture_output=True, text=True, encoding="utf-8", timeout=120,
                                    check=True)
            paths = json.loads(result.stdout)
            if not isinstance(paths, list) or not all(isinstance(name, str) for name in paths):
                raise ValueError("Manifest command must return a JSON array of repository-relative paths")
            source_paths.update(self.repo / name for name in paths)
        file_hashes = {}
        for path in sorted(source_paths):
            path = path.resolve()
            try:
                portable_name = path.relative_to(self.repo).as_posix()
            except ValueError:
                if path != Path(__file__).resolve():
                    raise ValueError("Q scheduler input lies outside repository") from None
                portable_name = "scripts/q_scheduler.py"  # Scheduler exercised against a test workspace.
            file_hashes[portable_name] = digest(path)
        data = {"job": job.title, "versions": selected_versions(), "inputs_sha256": file_hashes,
                "output_names": list(job.outputs)}
        key = hashlib.sha256(json.dumps(data, sort_keys=True).encode("ascii")).hexdigest()
        return key, data

    def headroom(self) -> bool:
        sample = resource_snapshot(self.phase)
        return (sample["host_available_bytes"] >= 2 * GIB and sample["disk_free_bytes"] >= 5 * GIB
                and sample["host_cpu_percent"] < 90)

    def run_worker(self, job: Job, attempt: Path) -> tuple[str, str | None]:
        output = attempt / "output"
        output.mkdir()
        command = [item.replace("{output}", str(output)) for item in job.command]
        work_start = time.monotonic()
        with (attempt / "stdout.log").open("wb") as out, (attempt / "stderr.log").open("wb") as err:
            worker = subprocess.Popen([*PYTHON, *command], cwd=self.phase, env=ENV, stdout=out, stderr=err,
                                      creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            tracked = {}
            try:
                while worker.poll() is None:
                    group = owned_processes(worker)
                    tracked.update((member.pid, member) for member in group)
                    sample = resource_snapshot(self.phase)
                    current_bytes = 0
                    for path in output.iterdir():
                        with suppress(FileNotFoundError):
                            if path.is_file():
                                current_bytes += path.stat().st_size
                    row = (utc(), "Q", job.title, worker.pid, sample["host_cpu_percent"],
                           sample["host_available_bytes"], worker_rss(group), sample["disk_free_bytes"],
                           current_bytes, len(process_inventory()["native_solvers"]))
                    append_csv(self.runtime / "resource_usage.csv", RESOURCE_FIELDS, row)
                    if self.signal() == "stop":
                        return "interrupted", "operator_stop"
                    if time.monotonic() - work_start > job.timeout_s:
                        return "failed", "timeout"
                    time.sleep(.75)
                if worker.returncode:
                    return "failed", f"exit_{worker.returncode}"
                if any(not (output / name).is_file() for name in job.outputs):
                    return "failed", "expected_output_missing"
                destination = self.phase / "board_results"
                if job.outputs:
                    destination.mkdir(parents=True, exist_ok=True)
                for name in job.outputs:
                    os.replace(output / name, destination / name)
                return "completed", None
            finally:
                terminate_worker(worker, tracked)

    def execute_job(self, job: Job) -> str:
        key, manifest = self.manifest(job)
        root = self.runtime / "attempts" / job.title / key
        root.mkdir(parents=True, exist_ok=True)
        write_json(root / "inputs.json", manifest)
        target = self.phase / "board_results"
        success_path = root / "success.json"
        try:
            cached = read_json(success_path, {})
            if not isinstance(cached, dict):
                raise ValueError("Cache marker must be a JSON object")
        except (ValueError, UnicodeError):
            os.replace(success_path, success_path.with_name(f"invalid-success-{time.time_ns()}.json"))
            self.record(job.title, "cache_rejected", key, detail="invalid_cache_marker")
            cached = {}
        outputs = cached.get("outputs_sha256", {})
        if cached.get("input_key") == key and isinstance(outputs, dict) and set(outputs) == set(job.outputs) and all(
            (target / name).is_file() and digest(target / name) == value for name, value in outputs.items()
        ):
            self.record(job.title, "cache_hit", key)
            return "completed"
        past = sorted(root.glob("attempt-*"))
        failed_attempts = 0
        for path in past:
            result_path = path / "result.json"
            prior = read_json(result_path)
            if prior is None:
                prior = {"status": "indeterminate", "reason": "no_prior_terminal_record", "utc": utc()}
                write_json(result_path, prior)
                self.record(job.title, "indeterminate", key, path.name, prior["reason"])
            failed_attempts += prior["status"] not in ("interrupted", "completed")
        ordinal = len(past)
        while failed_attempts < FAILURE_LIMIT:
            if self.signal() in ("pause", "stop"):
                return "paused" if self.signal() == "pause" else "stopped"
            if not self.headroom():
                self.record(job.title, "resources_deferred", key)
                return "resources_deferred"
            ordinal += 1
            attempt = root / f"attempt-{ordinal:04d}"
            attempt.mkdir()
            self.record(job.title, "started", key, attempt.name)
            start = time.monotonic()
            try:
                status, reason = self.run_worker(job, attempt)
            except KeyboardInterrupt:
                status, reason = "interrupted", "keyboard_interrupt"
            except OSError as error:
                status, reason = "failed", type(error).__name__
            write_json(attempt / "result.json", {"status": status, "reason": reason, "utc": utc(),
                       "wall_seconds": time.monotonic() - start})
            self.record(job.title, status, key, attempt.name, reason or "")
            if status == "completed":
                write_json(success_path, {"input_key": key, "attempt": attempt.name,
                           "outputs_sha256": {name: digest(target / name) for name in job.outputs}})
                return status
            if status == "interrupted":
                return "stopped"
            failed_attempts += 1
        self.record(job.title, "retry_exhausted", key)
        return "failed"

    def execute(self, action: str, group: str) -> int:
        self.runtime.mkdir(parents=True, exist_ok=True)
        with queue_lock(self.lock):
            psutil.cpu_percent(interval=.25)
            inventory = process_inventory()
            blocked = inventory["native_solvers"] or inventory["historical_schedulers"] or inventory["q_board_processes"]
            if blocked:
                print("Phase 5 reduction or solver already running. Check status before resuming.", file=sys.stderr)
                return 75
            if action == "resume":
                self.request("run")
            jobs = [job for job in self.jobs if group == "all" or (group == "board") == (job.title == "board")]
            remaining = [job.title for job in jobs]
            status, detail = "completed", None
            try:
                for job in jobs:
                    if self.signal() != "run":
                        status = "paused" if self.signal() == "pause" else "stopped"
                        break
                    self.state("running", remaining, job.title)
                    status = self.execute_job(job)
                    if status != "completed":
                        break
                    remaining.pop(0)
            except KeyboardInterrupt:
                status = "interrupted"
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                status, detail = "failed", type(error).__name__
                self.record(remaining[0] if remaining else "queue", status, detail=detail)
                print(error, file=sys.stderr)
            finally:
                self.state(status, remaining, detail=detail)
            return 0 if status == "completed" else (1 if status == "failed" else 75)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "pause", "resume", "stop", "status"))
    parser.add_argument("group", nargs="?", choices=("all", "board", "verify"), default="all")
    args = parser.parse_args()
    jobs = production_jobs(PHASE) if args.action in ("run", "resume") else ()
    queue = Queue(PHASE, jobs)
    if args.action == "status":
        print(json.dumps(queue.status(), ensure_ascii=False, indent=2))
        return 0
    if args.action in ("pause", "stop"):
        queue.request(args.action)
        print(f"Phase 5 Q {args.action} requested.")
        return 0
    try:
        return queue.execute(args.action, args.group)
    except OSError as error:
        print(f"Phase 5 Q lock or workspace unavailable ({type(error).__name__}).", file=sys.stderr)
        return 75


if __name__ == "__main__":
    raise SystemExit(main())

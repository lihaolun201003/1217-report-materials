
#!/usr/bin/env python3
"""Inventory local RSoft evidence, export portable records, and audit native attempts."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re


TEXT_EVIDENCE = {
    ".csv", ".dataindex", ".ind", ".json", ".jsonl", ".log", ".md", ".mon",
    ".pfd", ".pmn", ".pmr", ".ps1", ".ptm", ".py", ".tmn", ".txt", ".vdt",
}
PROTECTED_FILES = {".bat", ".cmd", ".dll", ".exe", ".key", ".lic", ".pem", ".pfx"}
TRANSIENT_FILES = {".lock", ".pid", ".pyc"}
USER_ROOT = re.compile(rb"(?i)(?:[a-z]:(?:\\+|/)Users|/(?:Users|home))(?:\\+|/)[\w.-]+")
SECRET_VALUE = re.compile(
    rb"-----BEGIN (?:[A-Z0-9 ]+ )?PRIVATE KEY-----|"
    rb"\b(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,}|"
    rb"AKIA[A-Z0-9]{16})\b|"
    rb"(?i:\b(?:password|api[_-]?key|access[_-]?token)\s*[:=]\s*['" + b'"]?[A-Za-z0-9_-]{16,})'
)
ROLE_NAME = re.compile(r"_(control|pair)(?:_|$)", re.IGNORECASE)
PHASES = {"p0": "P0", "p1": "P1", "p2": "P2", "p3": "P3",
          "p3-prepared": "P3", "p4-prepared": "P4", "p4": "P4",
          "phase5-historical": "Phase5 historical"}
PUBLIC_PHASE2 = "02_beamprop_angle_sweep/native_local"
TARGET = "evidence/native"


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha_file(path: Path) -> str:
    with path.open("rb") as file:
        digest = hashlib.sha256()
        for block in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def to_csv(path: Path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def safe_text(raw: bytes) -> bytes | None:
    if b"\x00" in raw or SECRET_VALUE.search(raw):
        return None
    return USER_ROOT.sub(b"<recovery-root>", raw)


def set_output(path: Path, raw: bytes, previous_sha: str):
    if path.is_file():
        existing_sha = sha_file(path)
        if existing_sha == sha_bytes(raw):
            return
        if existing_sha != previous_sha:
            raise ValueError(f"Archive export mismatch at {path.as_posix()}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)


def attempt(root_id: str, rel: Path, raw: bytes, by_path):
    try:
        data = json.loads(raw)
    except (ValueError, UnicodeError):
        return None
    if not isinstance(data, dict) or not any(name.startswith("attempt-") for name in rel.parts):
        return None
    parents = rel.parts[:-1]
    attempt_dir = rel.parent.as_posix()
    stamp = next(name.removeprefix("attempt-") for name in reversed(parents) if name.startswith("attempt-"))
    first = next((name for name in reversed(parents) if ROLE_NAME.search(name)), "")
    role = ROLE_NAME.search(first).group(1).lower() if first else ""
    params = data.get("parameters") or {}
    if not isinstance(params, dict):
        params = {}
    role = params.get("variant", role)
    if role not in ("control", "pair"):
        role = {"straight": "control", "crossing": "pair"}.get(str(role), "")
    row_path = f"{root_id}/{attempt_dir}"
    design = by_path.get(f"{row_path}/design.ind", {})
    monitor_filename = "out.mon" if root_id == "p2" else "out.tmn"
    monitor = by_path.get(f"{row_path}/{monitor_filename}", {})
    solver = "BeamPROP" if monitor_filename == "out.mon" else "FullWAVE"
    if root_id == "p4":
        for candidate, candidate_solver in [("out.mon", "BeamPROP"), ("out.tmn", "FullWAVE")]:
            file = by_path.get(f"{row_path}/{candidate}", {})
            if file:
                monitor = file
                solver = candidate_solver
                break
    success = data.get("success") is True
    status = data.get("status") or ("success" if success else "native_failed_or_interrupted")
    row = {
        "phase": PHASES[root_id], "root_id": root_id, "solver": solver, "source_attempt": attempt_dir,
        "role": role, "status": status, "success": success, "return_code": data.get("return_code"),
        "input_sha256": design.get("sha256", ""), "monitor_sha256": monitor.get("sha256", ""),
        "execution_sha256": sha_bytes(raw), "attempt_start_unix_ns": stamp if stamp.isdigit() else "",
        "solver_elapsed_seconds": data.get("wall_s", data.get("time_s")),
        "recorded_process_cpu_seconds": data.get("cpu_s"),
        "subset": "cpu_benchmark" if "cpu_benchmark" in rel.parts else
                  "quality_repeat" if "quality-repeat" in rel.parts else
                  "reference_replay" if "reference_replay" in rel.parts else "scientific",
    }
    keys = [row["solver"], row["role"], row["input_sha256"], row["monitor_sha256"]]
    row["native_identity_sha256"] = sha_bytes("|".join(keys).encode()) if success and all(keys) else ""
    return row


def write_attempts(target: Path, roots: dict[str, Path], files):
    by_path = {f"{r['root_id']}/{r['relative_path']}": r for r in files}
    attempts = []
    seen_attempt_ids = set()
    identities_by_phase = {}
    duplicates = []
    for row in files:
        rel = Path(row["relative_path"])
        root_id = row["root_id"]
        if rel.name != "execution.json":
            continue
        raw = (roots[root_id] / rel).read_bytes()
        if sha_bytes(raw) != row["sha256"]:
            raise RuntimeError(f"Execution record changed while indexing {root_id}/{rel.as_posix()}")
        record = attempt(root_id, rel, raw, by_path)
        if record is None:
            continue
        attempt_id = (record["solver"], record["attempt_start_unix_ns"], record["role"], record["execution_sha256"])
        if attempt_id in seen_attempt_ids and attempt_id[1]:
            continue
        seen_attempt_ids.add(attempt_id)
        identity = record["native_identity_sha256"]
        if identity:
            first = identities_by_phase.setdefault(identity, f"{root_id}/{rel.parent.as_posix()}")
            if first != f"{root_id}/{rel.parent.as_posix()}":
                duplicates.append({"native_identity_sha256": identity, "first": first,
                                   "repeat_or_copy": f"{root_id}/{rel.parent.as_posix()}"})
        attempts.append(record)
    if not attempts:
        raise ValueError("No execution records found in the supplied roots")
    to_csv(target / "native_attempts.csv", attempts[0].keys(), attempts)
    to_csv(target / "native_identity_duplicates.csv",
           ("native_identity_sha256", "first", "repeat_or_copy"), duplicates)
    rollup = {}
    for row in attempts:
        name = row["phase"]
        item = rollup.setdefault(name, {
            "execution_records": 0, "completed_attempts": 0, "failed_or_interrupted_attempts": 0,
            "records_with_elapsed_seconds": 0, "sum_attempt_elapsed_seconds": 0.0,
            "elapsed_for_completed_attempts_seconds": 0.0,
            "elapsed_for_failed_or_interrupted_attempts_seconds": 0.0,
            "records_with_process_cpu_seconds": 0, "sum_recorded_process_cpu_seconds": 0.0,
            "recorded_attempt_window_start_unix_ns": None, "recorded_attempt_window_end_unix_ns": None,
            "unique_successful_native_identities": set(),
        })
        item["execution_records"] += 1
        success = row["success"]
        item["completed_attempts" if success else "failed_or_interrupted_attempts"] += 1
        wall = row["solver_elapsed_seconds"]
        if isinstance(wall, (int, float)):
            item["records_with_elapsed_seconds"] += 1
            item["sum_attempt_elapsed_seconds"] += wall
            item["elapsed_for_completed_attempts_seconds" if success else
                 "elapsed_for_failed_or_interrupted_attempts_seconds"] += wall
        cpu = row["recorded_process_cpu_seconds"]
        if isinstance(cpu, (int, float)):
            item["records_with_process_cpu_seconds"] += 1
            item["sum_recorded_process_cpu_seconds"] += cpu
        if row["attempt_start_unix_ns"] and isinstance(wall, (int, float)):
            start = int(row["attempt_start_unix_ns"])
            end = start + round(wall * 1e9)
            previous_start = item["recorded_attempt_window_start_unix_ns"]
            previous_end = item["recorded_attempt_window_end_unix_ns"]
            item["recorded_attempt_window_start_unix_ns"] = start if previous_start is None else min(start, previous_start)
            item["recorded_attempt_window_end_unix_ns"] = end if previous_end is None else max(end, previous_end)
        if row["native_identity_sha256"]:
            item["unique_successful_native_identities"].add(row["native_identity_sha256"])
    for item in rollup.values():
        item["unique_successful_native_identities"] = len(item["unique_successful_native_identities"])
        for key, value in item.items():
            if isinstance(value, float):
                item[key] = round(value, 3)
        if not item["records_with_process_cpu_seconds"]:
            item["sum_recorded_process_cpu_seconds"] = None
        start, end = (item[f"recorded_attempt_window_{key}_unix_ns"] for key in ("start", "end"))
        item["recorded_attempt_window_elapsed_hours"] = round((end - start) / 3.6e12, 6) if start else None
    applicable = [r for r in attempts if PHASES[r["root_id"]] != "Phase5 historical"]
    timed = [r for r in applicable if isinstance(r["solver_elapsed_seconds"], (int, float))]
    starts = [int(r["attempt_start_unix_ns"]) for r in timed if r["attempt_start_unix_ns"]]
    ended = [int(r["attempt_start_unix_ns"]) + round(r["solver_elapsed_seconds"] * 1e9)
             for r in timed if r["attempt_start_unix_ns"]]
    elapsed = round(sum(r["solver_elapsed_seconds"] for r in timed), 3)
    (target / "native_runtime_summary.json").write_text(json.dumps({
        "scope": "Local indexed native execution.json records including recorded failed attempts and benchmarks",
        "elapsed_semantics": "Solver elapsed time summed per logged attempt. Parallel jobs overlap; the sum is not calendar duration.",
        "window_semantics": "First attempt directory timestamp to last attempt timestamp plus recorded solver wall time. Scheduling, idle time and concurrency are included.",
        "cpu_semantics": "Only resource records with an explicit cpu_s field contribute; aggregate MPI CPU time is unavailable.",
        "identity_semantics": "Solver, native role, input-deck SHA256 and native monitor SHA256. Distinct attempts, such as repeat trials, retain runtime even when their successful data hashes coincide.",
        "current_study": {
            "execution_records": len(applicable),
            "completed_attempts": sum(r["success"] for r in applicable),
            "failed_or_interrupted_attempts": sum(not r["success"] for r in applicable),
            "records_with_elapsed_seconds": len(timed),
            "attempt_elapsed_seconds": elapsed,
            "unique_successful_native_variant_identities": len({r["native_identity_sha256"] for r in applicable if r["native_identity_sha256"]}),
            "recorded_attempt_window_elapsed_hours": round((max(ended) - min(starts)) / 3.6e12, 6) if starts else None,
        },
        "stages": rollup,
    }, indent=2) + "\n", encoding="utf-8")


def archive(study: Path, roots: dict[str, Path]):
    target = study / "evidence"
    inventory_path = target / "native_file_inventory.csv"
    previous = {}
    if inventory_path.is_file():
        with inventory_path.open(encoding="utf-8", newline="") as source:
            previous = {row["repository_path"]: row["repository_sha256"] for row in csv.DictReader(source)
                        if row["repository_path"]}
    files = []
    skipped = Counter()
    totals = Counter()
    for root_id, root in roots.items():
        if not root.is_dir():
            raise ValueError(f"Required recovery root is unavailable: {root_id}")
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(root)
            suffix = path.suffix.lower()
            if suffix in TRANSIENT_FILES:
                skipped[root_id] += 1
                continue
            artifact = {
                "root_id": root_id, "relative_path": rel.as_posix(),
                "bytes": path.stat().st_size, "sha256": "",
                "store": "local_original", "repository_path": "", "repository_sha256": "",
            }
            copies = []
            if root_id == "p2":
                copies.append(study / PUBLIC_PHASE2 / rel)
                if rel.parts[0] == "p2_closeout":
                    copies.append(study / "02_beamprop_angle_sweep/closeout_package" / Path(*rel.parts[1:]))
            if root_id == "p0" and rel.parts[:2] == ("coordination", "p0_final_archive"):
                copies.append(study / "04_mesh_convergence/finalization" / Path(*rel.parts[2:]))
            matched_copy = next((copy for copy in copies if copy.is_file() and sha_file(copy) == sha_file(path)), None)
            verified_export = suffix in TEXT_EVIDENCE and artifact["bytes"] < 8 * 1024 * 1024
            if matched_copy is not None:
                digest = sha_file(matched_copy)
                artifact.update(sha256=digest, store="repository_original",
                                repository_path=matched_copy.relative_to(study).as_posix(), repository_sha256=digest)
            elif verified_export:
                raw = path.read_bytes()
                artifact["sha256"] = sha_bytes(raw)
                portable = safe_text(raw)
                if portable is not None:
                    repo_path = f"{TARGET}/{root_id}/{rel.as_posix()}"
                    set_output(study / repo_path, portable, previous.get(repo_path, ""))
                    artifact.update(
                        store="repository_original" if portable == raw else "repository_redacted_copy",
                        repository_path=repo_path,
                        repository_sha256=sha_bytes(portable),
                    )
            else:
                artifact["sha256"] = sha_file(path)
            if path.stat().st_size != artifact["bytes"]:
                raise RuntimeError(f"Native evidence changed while indexing {root_id}/{rel.as_posix()}")
            if suffix in PROTECTED_FILES:
                artifact["store"] = "local_protected"
            files.append(artifact)
            totals[root_id] += artifact["bytes"]
    if not files:
        raise ValueError("The supplied recovery roots contained no native evidence")
    to_csv(inventory_path, files[0].keys(), files)
    write_attempts(target, roots, files)
    (target / "native_inventory_summary.json").write_text(json.dumps({
        "files_by_root": Counter(r["root_id"] for r in files),
        "bytes_by_root": totals, "files_by_store": Counter(r["store"] for r in files),
        "skipped_ephemeral_process_or_lock_files": skipped
    }, indent=2) + "\n", encoding="utf-8")


def verify(study: Path, roots):
    checked = 0
    with (study / "evidence/native_file_inventory.csv").open(encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            if row["repository_path"] and sha_file(study / row["repository_path"]) != row["repository_sha256"]:
                raise ValueError("Repository evidence SHA256 mismatch for " + row["repository_path"])
            root = roots.get(row["root_id"])
            if root and sha_file(root / row["relative_path"]) != row["sha256"]:
                raise ValueError("Recovery source SHA256 mismatch for " + row["root_id"] + "/" + row["relative_path"])
            checked += 1
    print(f"Verified {checked} indexed files against available sources")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--root", action="append", default=[], metavar="ID=LOCAL_PATH")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    roots = {}
    for value in args.root:
        root_id, sep, root = value.partition("=")
        if not sep or root_id not in PHASES or root_id in roots or not root:
            parser.error("Each --root requires one recognized, distinct ID=LOCAL_PATH pair")
        roots[root_id] = Path(root).resolve()
    if args.verify:
        verify(args.study, roots)
    elif roots:
        archive(args.study, roots)
    else:
        parser.error("Supply native --root arguments or use --verify")


if __name__ == "__main__":
    main()

"""Resume released P1 cases serially and publish independently replayed batches."""
import argparse
from decimal import Decimal
import msvcrt
from pathlib import Path
import subprocess
import sys

from p1_archive import archive
from p1_first_wave import NATIVE_ROOT, native_preflight
from p1_prep import HERE, P0_STUDY, file_digest, matrix, read_json, read_official_manifest, require, rs, verify_matrix

WORKTREE = HERE.parents[2]
BRANCH = "codex/rsoft-crossing-angle-convergence-p1"
COMPLETE = {"p0_reuse_verified", "p1_matched_verified"}
ARCHIVE_FILES = ("P1_HANDOFF.md", "p1_native_checkpoint.json", "p1_same_grid_center_observables.csv")


def git(*args, check=True):
    options = dict(cwd=WORKTREE, encoding="utf-8", errors="replace", capture_output=True,
                   creationflags=subprocess.CREATE_NO_WINDOW, timeout=60)
    result = subprocess.run(["git", *args], **options)
    if args[0] == "diff" and result.returncode == 0xC000013A:
        result = subprocess.run(["git", *args], **options)
    if check:
        result.check_returncode()
    return result


def commit_archive(push):
    require(git("symbolic-ref", "--short", "HEAD").stdout.strip() == BRANCH,
            "Won't publish from another worktree")
    require(git("remote", "get-url", "origin").stdout.strip()
            == "https://github.com/lihaolun201003/1217-report-materials.git",
            "Origin does not match the study repository")
    require(not git("diff", "--cached", "--name-only").stdout.strip(), "Index contains pre-existing changes")
    paths = [(HERE / path).relative_to(WORKTREE).as_posix() for path in ARCHIVE_FILES]
    git("add", "--", *paths)
    git("diff", "--cached", "--check")
    staged = set(git("diff", "--cached", "--name-only").stdout.splitlines())
    require(staged <= set(paths), "Archive staging contains unrelated changes")
    if staged:
        git("-c", "user.name=Codex", "-c", "user.email=codex@users.noreply.github.com",
            "commit", "-m", "Archive verified P1 FullWAVE batch")
    if not push:
        print(f"Local archive {git('rev-parse', 'HEAD').stdout.strip()}", flush=True)
        return
    destination = f"HEAD:refs/heads/{BRANCH}"
    result = git("push", "--porcelain", "origin", destination, check=False)
    record = dict(commit=git("rev-parse", "HEAD").stdout.strip(), destination=destination,
                  returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
    rs.write_json(NATIVE_ROOT / "last_publish.json", record)
    print(f"Publish {record['commit']} exit={result.returncode}", flush=True)
    if result.returncode:
        print(result.stderr, file=sys.stderr, flush=True)


def verify_and_publish(args):
    require(archive(args) == 0, "A native evidence check failed; inspect the checkpoint")
    if args.commit or args.publish:
        commit_archive(args.publish)
    return {r["case_id"]: r["status"] for r in read_json(HERE / "p1_native_checkpoint.json")["cases"]}


def run_cases(args):
    lock = read_json(HERE / "p1_config_lock.json")
    read_official_manifest(lock, args.p0_manifest)
    rows = matrix()
    verify_matrix(rows)
    statuses = verify_and_publish(args)
    limit = {"neighborhood": 1, "base": 2, "integer": 3}[args.scope]
    profile = lock["dispatch_profile"]
    queue = NATIVE_ROOT / "queue_state.json"
    history = read_json(queue) if queue.is_file() else {}
    log_root = NATIVE_ROOT / "dispatch"
    log_root.mkdir(exist_ok=True)
    attempt = 0
    for row in rows:
        cid, grid = row["case_id"], row["grid_um"]
        if row["wave"] > limit or statuses[cid] in COMPLETE:
            continue
        if (NATIVE_ROOT / "PAUSED").exists():
            break
        dependencies = [d for d in row["dependencies"].split(";") if d in statuses]
        if any(statuses[d] not in COMPLETE for d in dependencies):
            continue
        resource = native_preflight(Decimal(grid), profile)
        if not resource["ready"]:
            history[cid] = dict(status="resource_deferred", resources=resource)
            rs.write_json(queue, history)
            print(f"{cid}: resource_deferred {resource['checks']}", flush=True)
            if resource["active_native_names"]:
                break
            continue
        resource_keys = ("p0_manifest", "p0_native", "history", "install", "fields")
        options = [token for k in resource_keys for token in ("--" + k.replace("_", "-"), str(getattr(args, k)))]
        stem = f"{cid}-{len(list(log_root.glob(cid + '-*.log'))) + 1:03d}"
        log_path = log_root / (stem + ".log")
        command = [sys.executable, "-B", str(HERE / "p1_first_wave.py"), "--case", cid,
                   "--dispatch", "--window-released", *options]
        print(f"{cid}: starting sequential pair", flush=True)
        with log_path.open("xb") as log:
            finished = subprocess.run(command, cwd=WORKTREE, stdout=log, stderr=subprocess.STDOUT)
        history[cid] = dict(status="native_command_completed" if finished.returncode == 0 else "native_command_failed",
                            returncode=finished.returncode, dispatch_log=log_path.relative_to(NATIVE_ROOT).as_posix(),
                            dispatch_log_sha256=file_digest(log_path))
        rs.write_json(queue, history)
        attempt += 1
        if finished.returncode == 0:
            statuses[cid] = "p1_matched_verified"
        if attempt % args.batch_size == 0 or finished.returncode:
            statuses = verify_and_publish(args)
    statuses = verify_and_publish(args)
    pending = [r["case_id"] for r in rows if r["wave"] <= limit and statuses[r["case_id"]] not in COMPLETE]
    print(f"Released scope {args.scope}: {len(pending)} cases still pending", flush=True)
    return int(bool(pending))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p0-manifest", type=Path, default=P0_STUDY / "simulation_manifest.json")
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--install", type=Path, required=True)
    parser.add_argument("--fields", type=Path, required=True)
    parser.add_argument("--scope", choices=("neighborhood", "base", "integer"), default="base")
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--commit", action="store_true", help="Commit verified batches locally")
    parser.add_argument("--publish", action="store_true")
    parser.add_argument("--window-released", action="store_true", required=True)
    args = parser.parse_args()
    require(args.batch_size > 0, "Batch size must be positive")
    require(NATIVE_ROOT.resolve().is_relative_to(HERE), "P1 native root escaped the P1 worktree")
    NATIVE_ROOT.mkdir(parents=True, exist_ok=True)
    with (NATIVE_ROOT / "queue.lock").open("a+b") as gate:
        if not gate.tell():
            gate.write(b"0")
            gate.flush()
        gate.seek(0)
        msvcrt.locking(gate.fileno(), msvcrt.LK_NBLCK, 1)
        return run_cases(args)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as error:
        if isinstance(error, subprocess.CalledProcessError):
            print(error.stderr, file=sys.stderr)
        raise SystemExit(f"P1 batch halted: {error}")

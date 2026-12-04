
#!/usr/bin/env python3
"""Collect the historical crossing study snapshots without mutating their refs."""
from __future__ import annotations

import argparse
import csv
import io
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tarfile


STUDY = "experiments/RSoft_CROSSING_ANGLE_CONVERGENCE"
PHASE5 = "experiments/RSoft_OPTICAL_VALIDATION_PHASE5"
BASE = "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3"
SOURCES = {
    "P0": ("codex/rsoft-crossing-angle-convergence", "a126185ffbc610d494368a7a914739bc673230d7"),
    "P1": ("codex/rsoft-crossing-angle-convergence-p1", "2ee8e2d6dd6770c7753550d9d9f04128bae2f306"),
    "P2": ("codex/rsoft-crossing-angle-convergence-p2", "db049187d471e78d94a993780cc4e890180a6260"),
    "P3": ("codex/rsoft-crossing-angle-convergence-p3", "8a5d40c1f5efecb2c2ab3d750feb63020942c9ad"),
    "P4": ("codex/rsoft-crossing-angle-convergence-p4", "8535ac7257eead9e3bd53212b93f06db6c769e91"),
    "phase5_reference": ("codex/rsoft-phase5-optical-validation", BASE),
    "phase5_local_snapshot": ("phase5-release-20261203-clean", "27a1c011858c0da46501a6cb1b1f9445b00f1a91"),
}

PRIVATE_WINDOWS_ROOT = re.compile(rb"(?i)[a-z]:(?:\\+|/)Users(?:\\+|/)[\w.-]+")
SECRET = re.compile(
    rb"-----BEGIN (?:[A-Z0-9 ]+ )?PRIVATE KEY-----|"
    rb"\b(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,})\b"
)


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", *args])


def branch_files(ref: str, directory: str):
    with subprocess.Popen(["git", "-c", "core.autocrlf=false", "archive", "--format=tar", ref, directory], stdout=subprocess.PIPE) as proc:
        with tarfile.open(fileobj=proc.stdout, mode="r|") as archive:
            for member in archive:
                if member.isfile():
                    yield member.name, archive.extractfile(member).read()
        if proc.wait():
            raise RuntimeError(f"git archive failed for {ref}")


def blobs_for(ref: str, directory: str) -> dict[str, str]:
    blobs = {}
    for entry in git("ls-tree", "-rz", ref, "--", directory).split(b"\0"):
        if not entry:
            continue
        head, path = entry.decode().split("\t", 1)
        mode, kind, sha = head.split()
        if (mode, kind) != ("100644", "blob") and (mode, kind) != ("100755", "blob"):
            raise ValueError(f"Unexpected entry {head} {path}")
        blobs[path] = sha
    return blobs


def write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() != data:
        raise RuntimeError(f"A different file already exists at {path.as_posix()}")
    path.write_bytes(data)


def import_history(repo: Path):
    assigned: dict[str, dict[str, str]] = {}
    records = []
    for stage, (branch, ref) in SOURCES.items():
        if stage == "phase5_reference":
            continue
        directory = PHASE5 if stage == "phase5_local_snapshot" else STUDY
        commit_blobs = blobs_for(ref, directory)
        for source, raw in branch_files(ref, directory):
            blob = commit_blobs[source]
            blob_check = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
            if blob != blob_check:
                raise ValueError(f"Git archive altered the raw bytes of {stage} {source}")
            source_versions = assigned.setdefault(source, {})
            dest = source_versions.get(blob)
            action = "identical_existing_blob"
            if dest is None:
                if directory == STUDY and source.removeprefix(STUDY + "/") in ("README.md", "SPEC.md"):
                    dest = f"{STUDY}/evidence/historical/{stage}/{source.removeprefix(STUDY + '/')}"
                elif source_versions:
                    dest = f"{STUDY}/evidence/historical/{stage}/{source.removeprefix(STUDY + '/')}"
                else:
                    dest = source
                if SECRET.search(raw):
                    raise ValueError(f"Inspect credential-like content in {stage} {source}")
                data = raw
                if Path(source).suffix.lower() in {".md", ".py", ".ps1", ".txt", ".csv", ".json"}:
                    data = PRIVATE_WINDOWS_ROOT.sub(b"<recovery-root>", raw)
                action = "copied" if data == raw else "path_redacted"
                write(repo / dest, data)
                source_versions[blob] = dest
            records.append((stage, branch, ref, source, blob, dest, action))
    target = repo / STUDY / "evidence"
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("phase", "source_ref_label", "source_commit", "source_path", "source_git_blob", "archive_path", "action"))
    writer.writerows(records)
    write(target / "history_import.csv", out.getvalue().encode())
    write(target / "source_refs.json", (json.dumps({"frozen_main": BASE, "sources": SOURCES}, indent=2) + "\n").encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    args = parser.parse_args()
    import_history(args.repo.resolve())


if __name__ == "__main__":
    main()

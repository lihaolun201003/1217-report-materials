
#!/usr/bin/env python3
"""Build and verify the public closeout manifest against checked-out file bytes."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess


STUDY = "experiments/RSoft_CROSSING_ANGLE_CONVERGENCE"
PHASE5 = "experiments/RSoft_OPTICAL_VALIDATION_PHASE5"
TRACKED_SCOPE = (STUDY, PHASE5, "README.md", "experiments/INDEX.md")
MANIFEST = f"{STUDY}/MANIFEST.json"
LARGE_BLOB = 99 * 1024 * 1024
PRIVATE_DATA = re.compile(
    rb"(?i)(?:[a-z]:(?:\\+|/)Users|/(?:Users|home))(?:\\+|/)[\w.-]+"
    rb"|-----BEGIN (?:[A-Z0-9 ]+ )?PRIVATE KEY-----"
    rb"|\b(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,}|AKIA[A-Z0-9]{16})\b"
)
TEXT = {".csv", ".dataindex", ".ind", ".json", ".jsonl", ".log", ".md", ".mon", ".ps1",
        ".ptm", ".py", ".svg", ".tmn", ".txt"}
PROTECTED_FILES = {".dll", ".exe", ".key", ".lic", ".lock", ".pem", ".pfx", ".pid", ".pyc"}


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digests(path: Path, scan=True, normalize_lf=False):
    data = path.read_bytes()
    if normalize_lf:
        data = data.replace(b"\r\n", b"\n")
    if len(data) >= LARGE_BLOB:
        raise ValueError(f"File is too large for the regular Git payload: {path.name}")
    if path.suffix.lower() in PROTECTED_FILES:
        raise ValueError(f"Protected file type in publishable scope: {path.name}")
    if scan and path.suffix.lower() in TEXT and PRIVATE_DATA.search(data):
        raise ValueError(f"Local user path or credential-like literal in {path.name}")
    return {
        "bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
        "git_blob_sha": hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest(),
    }


def staged_paths(repo: Path):
    output = subprocess.check_output(["git", "ls-files", "--stage", "-z", "--", *TRACKED_SCOPE], cwd=repo)
    for line in output.decode().split("\0"):
        if not line:
            continue
        meta, path = line.split("\t", 1)
        _, sha, stage = meta.split()
        if stage != "0":
            raise RuntimeError("Unmerged file index entry " + path)
        if path != MANIFEST:
            yield path, sha


def build(repo: Path):
    files = {}
    for path, sha in sorted(staged_paths(repo)):
        try:
            normalize_lf = path in ("README.md", "experiments/INDEX.md")
            info = digests(repo / path, normalize_lf=normalize_lf)
            if info["git_blob_sha"] != sha:
                raise ValueError("The staged Git object differs from the checked-out bytes")
        except ValueError as exc:
            raise ValueError(path + " · " + str(exc)) from exc
        files[path] = info
    archive = repo / STUDY / "evidence"
    with (archive / "producer_overlays.csv").open(encoding="utf-8", newline="") as stream:
        producers = {r["producer"]: r["source_commit"] for r in csv.DictReader(stream)}
    content = {
        "schema_version": 1,
        "scope": "Crossing-angle closeout and preserved detached Phase 5 snapshot",
        "base_and_historical_sources": read_json(archive / "source_refs.json"),
        "producer_commit_pins": producers,
        "archive_file_count": len(files),
        "archive_bytes": sum(f["bytes"] for f in files.values()),
        "files": files,
        "local_native_index": f"{STUDY}/evidence/native_file_inventory.csv",
    }
    path = repo / MANIFEST
    path.write_text(json.dumps(content, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Recorded {len(files)} archive files")


def verify(repo: Path):
    manifest = read_json(repo / MANIFEST)
    for path, expected in manifest["files"].items():
        relative = Path(path)
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Unexpected manifest path")
        normalize_lf = path in ("README.md", "experiments/INDEX.md")
        if digests(repo / relative, scan=False, normalize_lf=normalize_lf) != expected:
            raise ValueError("Published bytes do not match the manifest: " + path)
    print(f"Verified {len(manifest['files'])} files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    (verify if args.verify else build)(args.repo)


if __name__ == "__main__":
    main()

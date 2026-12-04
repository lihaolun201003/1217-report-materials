
#!/usr/bin/env python3
"""Import a verified producer delta into the independent closeout archive."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import subprocess

from import_history import PRIVATE_WINDOWS_ROOT, SECRET, STUDY, git


def public_copy(path: str, raw: bytes) -> bytes:
    if SECRET.search(raw):
        raise ValueError(f"Review credential-like content in {path}")
    if Path(path).suffix.lower() in {".md", ".py", ".ps1", ".txt", ".csv", ".json", ".jsonl"}:
        return PRIVATE_WINDOWS_ROOT.sub(b"<recovery-root>", raw)
    return raw


def import_delta(repo: Path, label: str, base: str, head: str, paths: list[str]):
    sha = git("rev-parse", "--verify", f"{head}^{{commit}}").decode().strip()
    base_sha = git("rev-parse", "--verify", f"{base}^{{commit}}").decode().strip()
    subprocess.run(["git", "merge-base", "--is-ancestor", base_sha, sha], check=True)
    raw_diff = git("diff", "--name-status", "-z", "--no-renames", base_sha, sha, "--", *paths)
    names = raw_diff.decode().split("\0")
    edits = list(zip(names[::2], names[1::2]))
    index = repo / STUDY / "evidence" / "producer_overlays.csv"
    previous = []
    if index.exists():
        with index.open(encoding="utf-8", newline="") as file:
            previous = list(csv.reader(file))[1:]
    expected = []
    operations = []
    for status, path in edits:
        target = repo / path
        if not path.startswith(STUDY + "/") or status not in {"A", "M"}:
            raise ValueError(f"Check producer change outside the supported scope: {status} {path}")
        raw = git("show", f"{sha}:{path}")
        data = public_copy(path, raw)
        actual = target.read_bytes() if target.is_file() else None
        old = public_copy(path, git("show", f"{base_sha}:{path}")) if status == "M" else None
        # Git archive may apply the source worktree CRLF attribute to a text blob.
        old_with_crlf = old.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n") if old is not None else None
        if actual not in (data, old, old_with_crlf):
            raise ValueError(f"Conflicting archive changes at {path}")
        if actual != data:
            operations.append((target, data))
        original_blob = git("rev-parse", f"{sha}:{path}").decode().strip()
        expected.append([label, base_sha, sha, status, path, original_blob,
                         "unchanged_bytes" if data == raw else "path_redacted"])
    for target, data in operations:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    merged_rows = [*previous, *(row for row in expected if row not in previous)]
    with index.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("producer", "baseline_commit", "source_commit", "source_status",
                         "archive_path", "source_git_blob", "publication_action"))
        writer.writerows(merged_rows)
    print(f"{label}: {len(edits)} source paths, {len(operations)} copied")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("base")
    parser.add_argument("head")
    parser.add_argument("paths", nargs="+")
    args = parser.parse_args()
    import_delta(Path.cwd(), args.label, args.base, args.head, args.paths)


if __name__ == "__main__":
    main()

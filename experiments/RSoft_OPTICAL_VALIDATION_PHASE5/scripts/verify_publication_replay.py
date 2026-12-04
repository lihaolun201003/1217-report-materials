"""Replay the reviewed Phase 5 payload in isolation using the frozen Git base."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import tempfile

import phase5_publication as publication

PHASE = publication.ROOT
REPO = PHASE.parents[1]
BASE = "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3"
BASE_INPUTS = (
    "REAL512_TOPOLOGY_MIGRATION_20H_R15",
    "experiments/RSoft_FINAL",
    "experiments/RSoft_OPTICAL_VALIDATION_PHASE4/scripts/analytic_geometry.py",
    "experiments/variable_bend_radius_1024/00_baseline_frozen/routes_l3d.json",
    "experiments/variable_bend_radius_1024/comparison.csv",
    "experiments/variable_bend_radius_1024/routes_l3d.json",
)


def frozen_checkout(destination):
    cmd = ["git", "archive", "--format=tar", BASE, "--", *BASE_INPUTS]
    with subprocess.Popen(cmd, cwd=REPO, stdout=subprocess.PIPE) as process:
        with tarfile.open(fileobj=process.stdout, mode="r|") as snapshot:
            for member in snapshot:
                name = PurePosixPath(member.name)
                if name.is_absolute() or ".." in name.parts or any("\\" in part or ":" in part for part in name.parts):
                    raise ValueError(f"invalid frozen path: {member.name}")
                target = destination.joinpath(*name.parts)
                if member.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                elif member.isfile():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with snapshot.extractfile(member) as source, target.open("xb") as output:
                        shutil.copyfileobj(source, output)
                else:
                    raise ValueError(f"unexpected frozen archive entry: {member.name}")
        for _ in iter(lambda: process.stdout.read(publication.BLOCK), b""):
            pass
        if process.wait():
            raise RuntimeError("could not extract the verified Git base")


def run(phase, *arguments):
    subprocess.run([sys.executable, "-X", "utf8", "-B", *arguments], cwd=phase, check=True)


def replay():
    rows = list(publication.verified_rows())
    with tempfile.TemporaryDirectory(prefix="phase5-release-replay-") as temporary:
        scratch = Path(temporary).resolve()
        frozen_checkout(scratch)
        phase = scratch / publication.GIT_PREFIX
        for row, source in rows:
            target = scratch / row["git_path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
        shutil.copyfile(publication.MANIFEST, phase / "archive/PUBLISH_ALLOWLIST.csv")
        run(phase, "scripts/phase5_publication.py", "verify")
        run(phase, "scripts/phase5_publication.py", "restore")
        run(phase, "scripts/build_optical_db_v2.py", "--check")
        output = phase / "board_results/independent_portable_replay"
        run(phase, "scripts/evaluate_q_boards.py", "--portable-provenance", "--output", str(output))
        verified = json.loads((output / "Q_board_verification.json").read_bytes())
        original = json.loads((phase / "board_results/Q_board_verification.json").read_bytes())
        if original["outputs"] != verified["outputs"]:
            diff = sorted(name for name, digest in original["outputs"].items()
                          if verified["outputs"].get(name) != digest)
            raise ValueError(f"portable replay changed scientific artifacts: {diff}")
        if original["inputs"] != verified["inputs"] or len(verified["portable_input_receipts"]) != 4:
            raise ValueError("portable replay lost frozen-source or portable-input provenance")
        run(phase, "-m", "unittest", "discover", "-s", "tests", "-p", "test_optical_model_v2.py")
        run(phase, "-m", "unittest", "discover", "-s", "tests", "-p", "test_q_boards.py")
        return {
            "status": "passed",
            "frozen_commit": BASE,
            "native_originals_required_for_derived_replay": False,
            "scientific_output_sha256": verified["outputs"],
            "portable_input_count": len(verified["portable_input_receipts"]),
            "publication_manifest_sha256_at_test": hashlib.sha256(publication.MANIFEST.read_bytes()).hexdigest(),
            "verified": ["publication_hashes", "replay_restore", "formal_database_bytes",
                         "q_output_byte_equality", "q_portable_provenance", "api_tests", "board_tests"],
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = replay()
    body = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.write:
        path = PHASE / "logs/Q_PUBLICATION_REPLAY_VERIFICATION.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(body, encoding="utf-8", newline="\n")
    print(body)


if __name__ == "__main__":
    main()

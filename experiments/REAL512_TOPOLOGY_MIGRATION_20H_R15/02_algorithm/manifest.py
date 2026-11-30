"""Build or verify artifact fingerprints and pinned upstream provenance."""
from __future__ import annotations

import argparse
import hashlib
import platform
import subprocess

from common import *
from report import BASE, BRANCH, UPSTREAM

IGNORE = ("__pycache__", ".pytest_cache")


def artifact_entries():
    files = []
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if (path.is_file() and rel.name != "MANIFEST.json" and not any(p in IGNORE for p in rel.parts)
                and path.suffix not in (".pyc", ".tmp")):
            files.append(dict(path=rel.as_posix(), sha256=sha(path), bytes=path.stat().st_size))
    return files


def source_entry(path):
    raw = path.read_bytes()
    return dict(path=path.relative_to(MATERIALS).as_posix(),
                sha256_normalized_lf=hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest())


def main(check=False):
    p = ROOT / "MANIFEST.json"
    if check:
        manifest = read_json(p)
        assert manifest["input_fingerprint"] == frozen()[2]
        assert manifest["files"] == artifact_entries()
        print(f"Verified {len(manifest['files'])} local files", flush=True)
        return
    snapshot_modules = (
        "fslw/ports.py", "fslw/validate_fslw.py", "geometry.py", "l3d/world.py",
        "fsd25d/path3d.py", "fanout1024/layer2d.py", "fanout1024/nonc4/assign_opt.py",
        "fanout1024/coldstart20/bootstrap.py", "fanout1024/coldstart20/model20.py",
        "fanout1024/native3d/excursion2.py", "fanout1024/native3d/transition.py",
        "fanout1024/native3d/validate_native3d.py", "fanout1024/reheight21/validate21.py",
        "fanout1024/xyzrouter/optimizer.py", "fanout1024/xyzrouter/local_reroute.py",
        "fanout1024/xyzrouter/g4/joint_world.py", "fanout1024/xyzrouter/g5/validate_g5_angle.py",
        "fanout1024/xyzrouter/g6/geometry.py", "fanout1024/xyzrouter/g7/sa.py",
        "fanout1024/xyzrouter/g7/engine.py", "fanout1024/xyzrouter/g7/frozen.py")
    commit = subprocess.run(["git", "-C", str(MATERIALS), "rev-parse", "HEAD"],
                            check=True, text=True, capture_output=True).stdout.strip()
    if commit != UPSTREAM:
        raise ValueError(f"Expected 1130 snapshot commit {UPSTREAM}, found {commit}")
    frozen_input = frozen()[2]
    best = read_json(ROOT / "04_best_valid/best_solution_manifest.json")
    phases = {key: read_json(stage(key) / "validation.json").get("routes_export_sha256")
              for key in ("E1", "E2", "E3", "E4")}
    data = dict(schema="real512_migration_manifest_v1", local_branch=BRANCH,
                data_commit=best["data_commit"], import_base_commit=BASE,
                input_fingerprint=frozen_input, stages=phases, best_stage=best["selected_stage"],
                best_sha256=best["routes_sha256"], upstream_1130_commit=commit,
                source_files=[source_entry(SNAPSHOT/"four_side_1024"/name) for name in snapshot_modules],
                python=platform.python_version(), system=platform.platform(),
                remote_visibility="public", push_performed=False, files=artifact_entries())
    json_out(p, data)
    print("Manifest files", len(data["files"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    main(parser.parse_args().check)

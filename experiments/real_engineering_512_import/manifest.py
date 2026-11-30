"""Hash the local experiment artifacts and the router code they exercise."""
import argparse
import platform

import ezdxf
import matplotlib
import numpy
import shapely

from experiment_io import ROOT, SNAPSHOT, read_json, sha, write_json

PINNED_FILES = (
    "four_side_1024/geometry.py",
    "four_side_1024/fslw/validate_fslw.py",
    "four_side_1024/fanout1024/xyzrouter/paths.py",
    "four_side_1024/fanout1024/xyzrouter/route_state.py",
)


def build_manifest():
    entries = []
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if (path.is_file() and rel.name != "MANIFEST.json"
                and not any(part.startswith("__pycache__") or part.startswith(".venv") for part in rel.parts)):
            entries.append(dict(path=rel.as_posix(), bytes=path.stat().st_size, sha256=sha(path)))
    return dict(schema="real_engineering_512_import_manifest_v1",
                publication_repository="lihaolun201003/1217-report-materials",
                publication_branch="experiment/real-engineering-512-import",
                repository_base_commit="8c753955674958172792ae50ba9fdd66ea056739",
                g7_algorithm_commit="4cf5b3e",
                reference_environment=dict(python=platform.python_version(), ezdxf=ezdxf.__version__,
                    numpy=numpy.__version__, shapely=shapely.__version__, matplotlib=matplotlib.__version__),
                router_snapshot={p: sha(SNAPSHOT / p) for p in PINNED_FILES}, entries=entries)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare current files with the saved manifest")
    args = parser.parse_args()
    path = ROOT / "MANIFEST.json"
    actual = build_manifest()
    if args.check:
        expected = read_json(path)
        want = {r["path"]: r for r in expected["entries"]}
        got = {r["path"]: r for r in actual["entries"]}
        different = sorted(p for p in want.keys() | got.keys() if want.get(p) != got.get(p))
        if different or expected["router_snapshot"] != actual["router_snapshot"]:
            raise SystemExit(f"Manifest mismatch, experiment files: {different}, "
                             f"router snapshot changed: {expected['router_snapshot'] != actual['router_snapshot']}")
        print(f"Verified {len(want)} experiment files and {len(PINNED_FILES)} router files.")
    else:
        write_json(path, actual)


if __name__ == "__main__":
    main()

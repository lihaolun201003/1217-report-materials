"""Check original 1024 archive bytes against hashes recorded by Phase 5."""

import argparse
from collections import Counter
from pathlib import Path
import json

from build_evidence_archive import PHASE, STUDIES, digest, historic_locator, js, read_rows


def original_checks():
    checks = {}
    stage = ""

    def source(name):
        return PHASE / STUDIES[stage][0] / name

    def register(locator, name, expected):
        hit = historic_locator(locator, "1024")
        if not hit or hit[0] != "1024" or hit[1].startswith("native/"):
            return
        if not expected or "/" in name or "\\" in name:
            return
        key = stage, hit[1], name
        if key in checks and checks[key] != expected:
            raise ValueError(f"Conflicting expected hashes for {key}")
        checks[key] = expected

    stage = "D"
    for row in read_rows(source("curvature_mode_properties.csv")):
        if row["source_kind"] == "historical":
            register(row["source"], "design.ind", row["input_sha256"])

    stage = "F"
    for row in read_rows(source("off_grid_raw_power.csv")):
        if row["record_type"] == "native_original":
            for name, field in (("design.ind", "cad_sha256"), ("out.mon", "monitor_sha256"), ("out.fld", "field_sha256")):
                register(row["path"], name, row[field])

    stage = "I"
    for row in read_rows(source("historical_original_port_recalculation.csv")):
        for arm in ("crossing", "blank"):
            for name, field in (("design.ind", "deck_sha256"), ("out.tmn", "tmn_sha256")):
                register(row[f"{arm}_original_path"], name, row[f"{arm}_{field}"])

    stage = "B"
    for pair in js(source("historical_inputs_audit.json"))["pairs"]:
        for arm in ("arc", "straight"):
            register(pair[arm]["source"], "design.ind", pair[arm]["design_sha256"])
            register(pair[arm]["source"], "out.mon", pair[arm]["monitor_sha256"])

    stage = "E"
    for group in js(source("source_hashes.json")).values():
        if isinstance(group, dict) and "path" in group:
            for name, expected in (group.get("files") or {}).items():
                if isinstance(expected, str) and len(expected) == 64:
                    register(group["path"], name, expected)

    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical_root", type=Path, help="user-designated read-only 1024 archive root")
    args = parser.parse_args()
    checks = original_checks()
    passed = Counter()
    errors = []
    for (stage, locator, name), expected in sorted(checks.items()):
        file = args.historical_root / locator / name
        actual = digest(file) if file.is_file() else None
        if actual != expected:
            errors.append({"stage": stage, "path": f"{locator}/{name}", "expected": expected, "actual": actual})
        else:
            passed[stage] += 1
    print(json.dumps({
        "root_alias": "user_designated_rsoft_1024_archive",
        "checks": len(checks),
        "unique_files": len({(locator, name) for _, locator, name in checks}),
        "matches_by_stage": dict(sorted(passed.items())),
        "missing_or_mismatched": errors,
        "status": "failed" if errors else "passed",
    }, indent=2))
    return bool(errors)


if __name__ == "__main__":
    raise SystemExit(main())

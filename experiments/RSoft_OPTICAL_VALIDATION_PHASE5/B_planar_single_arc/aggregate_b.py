"""Build the B handoff database and validation tables from completed attempt records."""
import csv
import json
import math
import os
from collections import Counter
from pathlib import Path

from native_b import LEVELS as NATIVE_LEVELS, PHASE, ROOT, sha, write_json
from local_b import STANDARD_ANGLES, STANDARD_RADII

CHANNELS = ("fundamental", "guided", "window")
RESOLVED = ("resolved_base", "resolved_step", "resolved_grid", "resolved_fine",
            "resolved_window", "resolved_cap")
ABS_BUDGET = {"fundamental": 0.002, "guided": 0.001, "window": 0.002}


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_csv(path, rows):
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def recover(paths, native=False):
    result = {}
    for path in sorted(paths, key=lambda item: item.stat().st_mtime_ns):
        item = read(path)
        radius = item["radius_mm"] if native else item["parameters"]["radius_mm"]
        result[(radius, item["angle_deg"], item["level"])] = (item, path.relative_to(ROOT).as_posix())
    return result


def assess(item, variants, native):
    required = set(RESOLVED) <= variants.keys()
    value = item["contrast_db"] if item else {}
    spread = {}
    if required:
        for channel in CHANNELS:
            candidates = [variants[level][0]["contrast_db"][channel] for level in RESOLVED]
            spread[channel] = max(candidates) - min(candidates)
    differences = {}
    if native and item:
        for index, channel in enumerate(CHANNELS[:2]):
            differences[channel] = abs(value[channel] - native[0]["contrast_db"][index])
    return required, spread, differences


def actual_coverage(pairs, engineering, accepted):
    counts = {}
    source = PHASE / "00_audit" / "REAL_GEOMETRY_REQUIREMENTS.csv"
    with source.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["record_type"] != "single_arc":
                continue
            stats = counts.setdefault(row["scheme"], {"total": 0, "computed": 0, "both_B_or_better": 0, "both_A": 0})
            pair = float(row["radius_mm"]), abs(float(row["signed_angle_deg"]))
            stats["total"] += 1
            stats["computed"] += pair in pairs
            stats["both_B_or_better"] += pair in engineering
            stats["both_A"] += pair in accepted
    return counts


def database(local, native, plan):
    grid = {(r, a) for r in STANDARD_RADII for a in STANDARD_ANGLES}
    grid.update((r["radius_mm"], a) for r in plan["supplemental"] for a in r["angles_deg"])
    grid.add((15, 2))
    data, studies, accepted = [], [], set()
    for radius, angle in sorted(grid):
        variants = {key[2]: result for key, result in local.items() if key[:2] == (radius, angle)}
        best = next((variants[level] for level in ("resolved_fine", "resolved_grid", "resolved_step",
                                                    "resolved_base", "fine", "base") if level in variants), None)
        item, path = best or (None, "")
        n = native.get((radius, angle, "wide"))
        complete, spread, model_difference = assess(item, variants, n)
        statuses = {}
        for channel in CHANNELS[:2]:
            value = item["contrast_db"][channel] if item else None
            if value is None:
                statuses[channel] = "E"
            elif (complete and spread[channel] <= ABS_BUDGET[channel]
                  and value > 3 * spread[channel]):
                statuses[channel] = "B"
            else:
                statuses[channel] = "D"
        whole = max(statuses.values())
        reason = {
            "B": "numerical gates passed for scalar estimate; transfer/operator and vector port validation pending",
            "D": ("axis spread exceeds budget or signal does not clear the resolution test" if complete
                  else "screening result only; independent numerical refinements pending"),
            "E": "scheduled geometry has no completed qualified solver pair",
        }[whole]
        raw = item["contrast_db"] if item else {}
        conversion = item["arc"]["mode_powers"][1:] if item else None
        row = dict(radius_mm=radius, angle_deg=angle, arc_length_mm=radius*math.radians(angle),
                   reference_length_mm=radius*math.radians(angle)+0.6,
                   fundamental_loss_db=raw.get("fundamental") if statuses["fundamental"] == "B" else "",
                   guided_loss_db=raw.get("guided") if statuses["guided"] == "B" else "",
                   modal_conversion=json.dumps({"odd_x": conversion[0], "odd_y": conversion[1]}) if conversion else "",
                   uncertainty_db=max(spread.values()) if complete else "",
                   convergence_status={"B": "scalar_converged", "D": "unresolved_or_screened", "E": "not_computed"}[whole],
                   source=path or "real_geometry_samples.json",
                   validity="isolated weak-guidance scalar forward ports; excluded from v2 release",
                   evidence_grade=whole, fundamental_grade=statuses["fundamental"], guided_grade=statuses["guided"],
                   reason=reason, native_pair_source=n[1] if n else "",
                   native_case_status="native_pair_available" if n else (
                       "fixed_axis_unqualified_for_angle" if angle > 5 else "not_scheduled_native"),
                   diagnostic_fundamental_db=raw.get("fundamental", ""),
                   diagnostic_guided_db=raw.get("guided", ""),
                   diagnostic_window_db=raw.get("window", ""),
                   diagnostic_fixed_36um_window_db=raw.get("window_fixed_36um", ""),
                   higher_order_power=item["arc"]["higher_order"] if item else "",
                   uncertainty_fundamental_db=spread.get("fundamental", ""),
                   uncertainty_guided_db=spread.get("guided", ""),
                   uncertainty_window_db=spread.get("window", ""),
                   local_native_fundamental_difference_db=model_difference.get("fundamental", ""),
                   local_native_guided_difference_db=model_difference.get("guided", ""))
        data.append(row)
        if radius == 15 and angle in (2, 5, 90):
            if variants:
                for level, (v, src) in variants.items():
                    studies.append(dict(solver="local_scalar", radius_mm=radius, angle_deg=angle, level=level,
                                        fundamental_db=v["contrast_db"]["fundamental"],
                                        guided_db=v["contrast_db"]["guided"],
                                        window_db=v["contrast_db"]["window"],
                                        arc_higher_order=v["arc"]["higher_order"], source=src))
            for level in NATIVE_LEVELS:
                run = native.get((radius, angle, level))
                if run:
                    v, src = run
                    x = v["contrast_db"]
                    studies.append(dict(solver="BeamPROP_2020.03", radius_mm=radius, angle_deg=angle, level=level,
                                        fundamental_db=x[0], guided_db=x[1], window_db=x[2],
                                        arc_higher_order=sum(v["members"]["arc"]["power"]["output"]["mode_powers"][1:]), source=src))
    calculated = {(r["radius_mm"], r["angle_deg"]) for r in data if r["evidence_grade"] != "E"}
    engineering = {(row["radius_mm"], row["angle_deg"]) for row in data if row["evidence_grade"] == "B"}
    return data, studies, actual_coverage(calculated, engineering, accepted)


def main():
    local = recover((ROOT / "local").glob("*/*.json"))
    native = recover(ROOT.glob("native_pair_*.json"), native=True)
    plan = read(ROOT / "real_geometry_samples.json")
    rows, studies, coverage = database(local, native, plan)
    assert len(rows) == len({(v["radius_mm"], v["angle_deg"]) for v in rows})
    assert all(v["fundamental_grade"] == "B" or v["fundamental_loss_db"] == "" for v in rows)
    assert all(v["guided_grade"] == "B" or v["guided_loss_db"] == "" for v in rows)
    assert all(math.isclose(v["reference_length_mm"]-v["arc_length_mm"], 0.6, abs_tol=1e-12) for v in rows)
    write_csv(ROOT / "planar_single_arc_loss.csv", rows)
    if studies:
        write_csv(ROOT / "paired_convergence.csv", studies)
    statuses = dict(Counter(v["evidence_grade"] for v in rows))
    full_statuses = {}
    for angle in (2, 5, 90):
        full_statuses[str(angle)] = {key: value for key, value in next(
            row for row in rows if row["radius_mm"] == 15 and row["angle_deg"] == angle).items()
            if not key.startswith("reference")}
    checked = {}
    for angle in (2, 90):
        base = local.get((15, angle, "base"))
        if base and "validation" in base[0]:
            tests = base[0]["validation"]
            assert max(tests["segment_field_l2_error"], tests["reflection_field_l2_error"]) < 1e-8
            assert all(value == 0 for value in tests["straight_identity_contrast_db"].values())
            checked[str(angle)] = tests
    for v, path in local.values():
        for label in ("arc", "straight"):
            port = v[label]
            assert math.isclose(sum(port["mode_powers"]), port["guided"], abs_tol=2e-12)
            assert port["guided"] <= port["window"] + 1e-10
        assert abs(v["control_length_um"] - v["arc_length_um"] - 600) < 1e-9
    for v, path in native.values():
        target = ROOT / path
        for member in v["members"].values():
            directory = ROOT / member["path"]
            files = read(directory.parent / "success.json")["outputs"]
            assert all(sha(directory / file) == digest for file, digest in files.items())
    smoke = [read(p) for p in (ROOT / "native_smoke").glob("*/result.json")]
    result = dict(total_planned_geometries=len(rows), standard_grid_count=len(STANDARD_RADII)*len(STANDARD_ANGLES),
                  evidence_counts=statuses, numerical_A_release_count=0,
                  local_pairs_with_level=len(local), native_pairs_with_level=len(native),
                  native_completed_members=2*len(native), official_smoke_runs=len(smoke),
                  actual_geometry_exact_coverage=coverage, acceptance_budget_db=ABS_BUDGET,
                  structural_checks=checked, R15=full_statuses,
                  scientific_status="incomplete_qualified_full_arc_database")
    diagnostics = ("native_field_checks.json", "native_oblique_straight_calibration.json",
                   "historical_inputs_audit.json")
    result["diagnostic_files"] = {name: sha(ROOT / name) for name in diagnostics if (ROOT / name).is_file()}
    cal = ROOT / "native_oblique_straight_calibration.json"
    if cal.is_file():
        obs = read(cal)
        case_results = obs["cases"]
        launch_passes = sum(v["input_fundamental_fraction"] >= obs["criterion_for_launch"] for v in case_results)
        for test in case_results:
            target = ROOT / test["path"]
            file_hashes = read(target.parent / "success.json")["outputs"]
            assert all(sha(target / name) == digest for name, digest in file_hashes.items())
        result["native_oblique_calibration"] = {"completed": len(case_results), "launch_passes": launch_passes,
                                                "status": "launch_gate_failed" if launch_passes == 0 else "launch_gate_partly_validated"}
    result["actual_geometry_exact_totals"] = {
        key: sum(v[key] for v in coverage.values()) for key in ("total", "computed", "both_B_or_better", "both_A")
    }
    result["data_files"] = {name: sha(ROOT / name) for name in
                            ("planar_single_arc_loss.csv", "paired_convergence.csv", "real_geometry_samples.json")
                            if (ROOT / name).is_file()}
    write_json(ROOT / "B_coverage_and_validation.json", result)
    print(json.dumps({key: value for key, value in result.items() if key != "R15"}, indent=2))


if __name__ == "__main__":
    main()


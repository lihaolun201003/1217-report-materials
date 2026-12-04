"""Verify P0 public rows against frozen generation and local native evidence."""
import argparse
import csv
import math
from pathlib import Path
import re

import numpy as np

from p0_run import MATRIX, PORTS, STUDY, case_name, design_for, read_json, signature
from run_rsoft import digest


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def windows(path):
    # Inspect ASCII columns directly so this replay does not use native_tmn().
    with path.open(encoding="ascii") as f:
        nums = list(map(int, f.readline().split(":")[1].split()))
        masks = list(map(int, f.readline().split(":")[1].split()))
        next(f)
        time_and_fields = np.loadtxt(f)
    assert len(nums) == len(masks) == time_and_fields.shape[1] - 1
    ctime = time_and_fields[:, 0]
    assert ctime[-1] >= 149 and np.all(np.diff(ctime) > 0)
    end = ctime[-1]
    slices = ((ctime >= 0.82 * end) & (ctime <= end), (ctime >= 0.65 * end) & (ctime < .82 * end))
    overlap_cols = {monitor: col for col, (monitor, mask) in enumerate(zip(nums, masks), 1) if mask == 1024}
    return [{monitor: float(np.square(time_and_fields[sel, col]).mean())
             for monitor, col in overlap_cols.items()} for sel in slices]


def expected_value(p, c, scope, plane):
    through = 10 * PORTS.index(plane) + 1
    incident = through + 8
    numerator, denominator = ((through,), (incident,)) if scope == "fund" else (range(31, 37), range(49, 55))
    cross = sum(p[idx] for idx in numerator) / sum(p[idx] for idx in denominator)
    straight = sum(c[idx] for idx in numerator) / sum(c[idx] for idx in denominator)
    return 10 * math.log10(straight / cross)


def verify_crosstalk(pair, control, row):
    base = 10 * PORTS.index(float(row["distance_um"]))
    incident = base + 9
    output = base + {"P3": 3, "P4": 5}[row["port"]]
    minimum = min(window[incident] for variant in (pair, control) for window in variant)
    assert math.isclose(minimum, float(row["native_input_overlap_min"]), rel_tol=1e-12)
    if minimum < .01:
        assert row["status"] == "invalid_incident"
        assert not row["xt_candidate_db"] and not row["conditional_xt_threshold_db"]
        return
    p_tail, p_early = (window[output] / window[incident] for window in pair)
    c_tail, c_early = (window[output] / window[incident] for window in control)
    floor = max(c_tail, abs(p_tail - p_early), abs(c_tail - c_early))
    for field, value in (("pair_tail_ratio", p_tail), ("control_tail_ratio", c_tail), ("observed_floor", floor)):
        assert math.isclose(value, float(row[field]), rel_tol=1e-12)
    if floor == 0:
        assert row["status"] == "no_resolution_estimate"
        assert not row["xt_candidate_db"] and not row["conditional_xt_threshold_db"]
        return
    threshold = 10 * math.log10(10 * floor)
    assert math.isclose(threshold, float(row["conditional_xt_threshold_db"]), abs_tol=1e-12)
    if p_tail >= 10 * floor:
        assert row["status"] == "resolved_in_configuration"
        assert math.isclose(10 * math.log10(p_tail), float(row["xt_candidate_db"]), abs_tol=1e-12)
    else:
        assert row["status"] == "below_resolution"
        assert not row["xt_candidate_db"]


def verify_quality_repeats(root, case):
    checked = 0
    for attempt in case["attempts"]:
        if attempt["status"] != "native_quality_repeat":
            continue
        for role, info in attempt["variants"].items():
            relative = Path(info["evidence_path"])
            assert not relative.is_absolute() and ".." not in relative.parts
            native = root / relative
            original = case["variants"][role]
            assert digest(native / "design.ind") == info["input_sha256"] == original["input_sha256"]
            assert all(digest(native / name) == sha for name, sha in info["output_sha256"].items())
            assert (info["output_sha256"]["out.tmn"] == original["output_sha256"]["out.tmn"]) == info[
                "monitor_sha_matches_original"]
            meta = read_json(native / "execution.json")
            assert meta["success"] and meta["parameters"]["mpi"] == info["mpi_ranks"] == original["mpi_ranks"]
            for window, expected in zip(windows(native / "out.tmn"), info["center_incident_tail_early"], strict=True):
                assert math.isclose(window[19], expected, rel_tol=1e-12)
            checked += 1
    return checked


def verify_decks():
    for angle, grid in MATRIX:
        pair = design_for(angle, grid, True).decode("ascii")
        straight = design_for(angle, grid, False).decode("ascii")
        root_settings = (
            f"grid_size = {grid:g}", "free_space_wavelength = 1.31", "background_index = 1.5",
            "delta = 0.0065", "width = 7.0", "height = 7.0", "boundary_min = -18.0",
            "boundary_max = 18.0", "boundary_min_y = 0", "boundary_max_y = 10",
            "domain_min = -18.0", "domain_max = 18.0", "launch_position_z = -14.0",
            "fdtd_pml_width_x = 2", "fdtd_pml_width_y = 2", "fdtd_pml_width_z = 2",
            "fdtd_bc_bottom = FDTD_BC_SYMMETRIC", "fdtd_stop_time = 150.0", "fdtd_time_step_auto = 1",
        )
        assert all(item in pair and item in straight for item in root_settings)
        segment = re.search(r"(?ms)^segment 2\n(.*?)^end segment", pair)[1]
        ends = [float(v) for v in re.findall(r"(?:begin|end)\.[xz] = ([\d.-]+)", segment)]
        assert math.isclose(ends[0], -ends[2], abs_tol=1e-11)
        assert math.isclose(ends[1], -ends[3], abs_tol=1e-11)
        measured_angle = math.degrees(math.atan2(ends[2] - ends[0], ends[3] - ends[1]))
        assert math.isclose(angle, measured_angle, abs_tol=1e-9)
        assert "segment 2\n" not in straight
        assert pair.count("\ntime_monitor ") == straight.count("\ntime_monitor ") == 60


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-root", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    args = parser.parse_args()
    verify_decks()
    manifest = read_json(STUDY / "simulation_manifest.json")
    matrix = read_csv(STUDY / "experiment_matrix.csv")
    observables = read_csv(STUDY / "04_mesh_convergence/p0_native_observables.csv")
    comparisons = read_csv(STUDY / "04_mesh_convergence/p0_adjacent_mesh_checks.csv")
    assert [row["case_id"] for row in matrix] == [case_name(a, g) for a, g in MATRIX]
    assert len(matrix) == len({r["case_id"] for r in matrix}) == 40
    assert len(comparisons) == 4 * 9 * 4
    roots = {"new_native": args.native_root / "runs", "cpu_benchmark": args.native_root / "cpu_benchmark",
             "strict_history": args.history / "02_fullwave_convergence"}
    cases = {row["case_id"]: row for row in matrix}
    replayed = 0
    crosstalk_replayed = 0
    checked_repeats = 0
    checked_variants = 0
    for record in manifest["cases"]:
        case = cases[record["case_id"]]
        assert case["status"] == record["status"]
        checked_repeats += verify_quality_repeats(args.native_root, record)
        native = {}
        for role, item in record["variants"].items():
            relative = Path(item["evidence_path"])
            assert not relative.is_absolute() and ".." not in relative.parts
            path = roots[item.get("evidence_root", item["source"])] / relative
            expected = design_for(float(case["angle_deg"]), float(case["grid_um"]), role == "pair")
            assert digest(path / "design.ind") == item["input_sha256"] == signature(expected)
            assert all(digest(path / name) == checksum for name, checksum in item["output_sha256"].items())
            assert digest(path / "log.txt") == item["native_log_sha256"]
            meta = read_json(path / "execution.json")
            reference = dict(manifest["input_fingerprint"], input_sha256=item["input_sha256"],
                             mpi=item.get("mpi_ranks", 4))
            assert meta["success"] and meta["parameters"] == reference
            native[role] = windows(path / "out.tmn")
            checked_variants += 1
        if set(native) == {"pair", "control"}:
            rows = [row for row in observables if row["case_id"] == case["case_id"]]
            expected_keys = {(plane, port, "fund") for plane in PORTS for port in ("P2", "P3", "P4")}
            expected_keys.add((10.0, "P2", "guided_relative_only"))
            assert len(rows) == len(expected_keys)
            assert {(float(row["distance_um"]), row["port"], row["scope"]) for row in rows} == expected_keys
            for row in rows:
                if row["port"] in ("P3", "P4"):
                    verify_crosstalk(native["pair"], native["control"], row)
                    crosstalk_replayed += 1
                    continue
                if not row["excess_il_db"]:
                    continue
                scope = row["scope"]
                plane = float(row["distance_um"])
                full = expected_value(native["pair"][0], native["control"][0], scope, plane)
                early = expected_value(native["pair"][1], native["control"][1], scope, plane)
                assert math.isclose(full, float(row["excess_il_db"]), abs_tol=1e-12)
                assert math.isclose(abs(full - early), float(row["tail_delta_db"]), abs_tol=1e-12)
                replayed += 1
    print(f"80 decks, 40 conditions, 144 grid comparisons, {checked_variants} main native variants, "
          f"{checked_repeats} repeat variants, {replayed} IL and "
          f"{crosstalk_replayed} crosstalk replays verified.")


if __name__ == "__main__":
    main()

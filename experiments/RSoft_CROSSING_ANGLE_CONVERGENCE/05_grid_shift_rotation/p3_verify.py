"""Non-native regression checks and reproducible preparation artifacts for P3."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

import p3_geometry as geometry
import p3_prepare as prep

sys.path.insert(0, str(prep.OTHER))
from p3_trace_audit import deembed, flux_rotation_check, trace_windows

HERE = prep.HERE
EXPECTED_GLOBAL = {
    "lattice_phase_xz": {"boundary_min", "boundary_max", "domain_min", "domain_max"},
    "stop_multiplier": {"fdtd_stop_time"},
    "pml_um": {"fdtd_pml_width_x", "fdtd_pml_width_y", "fdtd_pml_width_z"},
    "domain_multiplier": {"boundary_min", "boundary_max", "boundary_max_y", "domain_min", "domain_max"},
    "y_boundary": {"boundary_min_y", "fdtd_bc_bottom"},
}
MONITORS = rb"(?ms)^time_monitor \d+\n.*?^end time_monitor$"


def close(a, b, tolerance=1e-9):
    return math.isclose(a, b, abs_tol=tolerance, rel_tol=0)


def globals_of(deck):
    lines = re.findall(rb"(?m)^(\w+) = ([^\r\n]+)$", deck)
    result = {}
    for key, value in lines:
        key, value = key.decode(), value.decode()
        try:
            value = float(value)
        except ValueError:
            pass
        result[key] = value
    return result


def deck_delta(row, baseline, updated):
    factor, level = row["factor"], row["level"]
    old, new = globals_of(baseline), globals_of(updated)
    changed = {key for key in old.keys() | new.keys() if old.get(key) != new.get(key)}
    allowed = EXPECTED_GLOBAL.get(factor, set())
    if factor == "lattice_phase_xz":
        x, z = map(float, level.split(","))
        expected = ({"boundary_min", "boundary_max"} if x else set())
        if z:
            expected |= {"domain_min", "domain_max"}
        assert changed == expected, (row, changed)
        g = float(row["grid_um"])
        for field, shift in (("boundary_min", x), ("boundary_max", x),
                             ("domain_min", z), ("domain_max", z)):
            assert close(new[field] - old[field], shift*g)
    else:
        assert changed == allowed, (row, changed)
    old_monitors = re.findall(MONITORS, baseline)
    new_monitors = re.findall(MONITORS, updated)
    if factor == "complex_field_capture":
        assert new_monitors[:60] == old_monitors
        assert len(new_monitors) == 64
        assert all(b"complexmonitor = 1" in i and b"fieldoutputmask = 127" in i
                   for i in new_monitors[60:])
        assert updated.startswith(baseline.rstrip())
    elif factor == "monitor_aperture_um":
        assert len(old_monitors) == len(new_monitors) == 60
        assert not any(i != j for i, j in zip(old_monitors, [
            re.sub(rb"(?m)^(\tbegin\.(?:width|height) = )" + level.encode() + rb"$",
                   rb"\g<1>16", item) for item in new_monitors], strict=True))
    elif factor == "monitor_distance_um":
        assert len(old_monitors) == len(new_monitors) == 60
        assert old_monitors[:30] == new_monitors[:30]
        for a, b in zip(old_monitors[30:], new_monitors[30:], strict=True):
            pattern = rb"(?m)^\tbegin\.[xz] = (-?[\d.]+)$"
            assert re.sub(pattern, b"", a) == re.sub(pattern, b"", b)
            for before, after in zip(re.findall(pattern, a), re.findall(pattern, b), strict=True):
                assert close(float(before)*float(level)/10, float(after))
    else:
        assert old_monitors == new_monitors
    geometry_sections = rb"(?ms)^segment \d+\n.*?^end segment$"
    old_segments = re.findall(geometry_sections, baseline)
    new_segments = re.findall(geometry_sections, updated)
    if factor == "domain_multiplier":
        grid = float(row["grid_um"])
        for key in allowed:
            delta = (new[key] - old[key]) / grid
            assert close(delta, round(delta))
        for j, segment in enumerate(new_segments):
            pattern = rb"(?m)^\t(?:begin|end)\.[xz] = (-?[\d.]+)$"
            x0, z0, x1, z1 = map(float, re.findall(pattern, segment))
            assert close(x0, -x1) and close(z0, -z1)
            expected = row["angle_deg"] if j else 0
            assert close(math.degrees(math.atan2(x1, z1)), expected)
            assert close(max(abs(x1), abs(z1)), new["boundary_max"] + 3)
    else:
        assert old_segments == new_segments
    launch_pattern = rb"(?ms)^launch_field \d+\n.*?^end launch_field$"
    assert re.findall(launch_pattern, baseline) == re.findall(launch_pattern, updated)
    assert new["width"] == new["height"] == 7
    assert new["fdtd_time_step_auto"] == 1


def rotations():
    rows, maximum = 0, 0
    for angle in prep.ANGLES:
        for yaw in (0, 15, 22.5, 30, 45):
            intent = prep.rotation_geometry(angle, yaw)
            assert close(prep.vector_dot(*intent["guide_axes"]), math.cos(math.radians(angle)))
            assert close(math.dist((0, 0, 0), intent["launch_center_xyz_um"]), 14)
            assert prep.vector_dot(intent["launch_center_xyz_um"], intent["launch_axis"]) < 0
            assert close(prep.vector_dot(intent["launch_axis"], intent["launch_tm_axis"]), 0)
            assert intent["port_specs"] == intent["reference_port_specs"]
            for port in intent["port_specs"]:
                coords, axis = port["center_xyz_um"], port["normal"]
                signed = prep.vector_dot(coords, axis)
                sign = -1 if port["port"] == "P1" else 1
                assert close(signed, sign * port["distance_um"])
                assert close(prep.vector_dot(axis, port["transverse_u"]), 0)
                assert close(prep.vector_dot(axis, port["transverse_v"]), 0)
                for side in (-8, 8):
                    corner = [v + side*u for v, u in zip(coords, port["transverse_u"])]
                    assert max(abs(corner[0]), abs(corner[2])) < 18
            maximum = max(maximum, flux_rotation_check(yaw))
            rows += 1
    assert maximum < 1e-12
    return rows, maximum


def historical_files(lock, history, native):
    if not history or not native:
        return {}
    count, sixty = 0, {}
    for cid, variants in lock["p0_anchor_baselines"].items():
        for role, info in variants.items():
            if info["source"] == "strict_history":
                directory = history / "02_fullwave_convergence"
            else:
                directory = native / info.get("evidence_root", "runs")
            evidence = directory / info["evidence_path"]
            files = dict(info["output_sha256"], **{"design.ind": info["input_sha256"]})
            for filename, sha in files.items():
                assert prep.digest((evidence / filename).read_bytes()) == sha, (cid, role, filename)
                count += 1
            if cid == "a60_g0.18":
                sixty[role] = evidence / "out.tmn"
    pair, ref = (trace_windows(sixty[r], 150) for r in ("pair", "control"))
    observed = deembed(pair[1], ref[1])
    assert observed["status"] == "relative_candidate"
    pick = next(row for row in prep.p1_neighborhood() if row["case_id"] == "a60_g0.18"
                and row["port"] == "P2" and row["scope"] == "fund")
    assert abs(observed["fundamental_excess_db"] - float(pick["excess_il_db"])) < 5e-5
    return dict(historical_files_verified=count, fixed_window_a60_g0_18=observed)


def metrics_digest(angle, yaw, grid):
    axes, volumes = geometry.synthetic(angle, yaw, grid)
    result = geometry.metrics(axes, volumes, angle, yaw)
    for key in ("straight", "cross"):
        assert abs(result[key]["normal_width_equivalent_um"] - 7) < 2*grid
        assert abs(result[key]["normal_section_equivalent_area_um2"] - 49) < 14*grid
    assert abs(result["overlap_error_um3"]) < .08*result["overlap_expected_um3"]
    assert result["intermediate_contrast_sample_volume_um3"] == 0
    assert result["overlap_negative_equivalent_um3"] == 0
    return round(result["overlap_error_um3"], 10)


def checks(rows, lock, history, native):
    assert len({row["case_id"] for row in rows}) == len(rows)
    counts = Counter(row["prep_status"] for row in rows)
    assert sum(row["priority"] == "first_024" for row in rows) == 6
    assert sum(row["priority"] == "confirm_018" for row in rows) == 6
    made = 0
    for row in rows:
        angle, grid = row["angle_deg"], float(row["grid_um"])
        for role, paired in (("pair", True), ("control", False)):
            baseline = prep.design_for(angle, grid, paired)
            assert prep.digest(baseline) == lock["p0_anchor_baselines"][row["baseline_id"]][role]["input_sha256"]
            if row["prep_status"] in {"deck_prepared", "pinned_baseline"}:
                deck_delta(row, baseline, prep.deck_for(row, paired))
                made += 1
            else:
                try:
                    prep.deck_for(row, paired)
                except ValueError:
                    continue
                raise AssertionError(f"Unverified row unexpectedly produced a deck: {row['case_id']}")
    rotation_count, max_flux_error = rotations()
    synthetic_overlap_errors = {f"a{a}_yaw{y}_g{g:.2f}": metrics_digest(a, y, g)
                                for a, y, g in ((60, 0, .24), (60, 22.5, .18), (90, 45, .24))}
    return dict(matrix_rows=len(rows), statuses=dict(sorted(counts.items())), in_memory_decks=made,
                p0_deck_sha_matches=2*len(lock["p0_anchor_baselines"]),
                p1_pinned_observations=len(prep.p1_neighborhood()),
                rotation_geometry_tests=rotation_count, max_synthetic_flux_rotation_error=round(max_flux_error, 15),
                synthetic_overlap_errors_um3=synthetic_overlap_errors,
                new_native_runs=0, dispatch_status="held",
                **historical_files(lock, history, native))


def put(path, content, record):
    expected = content.encode("utf-8")
    if record:
        path.write_bytes(expected)
    elif path.read_bytes().replace(b"\r\n", b"\n") != expected:
        raise ValueError(f"Committed artifact differs from reproducible output: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Regenerate derived P3 files in this worktree")
    parser.add_argument("--history", type=Path)
    parser.add_argument("--p0-native", type=Path)
    parser.add_argument("--install", type=Path)
    args = parser.parse_args()
    if args.record and not all((args.history, args.p0_native, args.install)):
        parser.error("Recording prep evidence requires --history, --p0-native and --install")
    lock = prep.locked_inputs()
    prep.verify_files(lock, args.install, args.history)
    rows = list(prep.matrix())
    results = checks(rows, lock, args.history, args.p0_native)
    results.update(executables_checked=2 if args.install else 0,
                   input_mode_fields_checked=36 if args.history else 0)
    lock["manual_sha256"] = {
        "fullwave.pdf": "0244edc00ad3c2cbfb57823320d646e970222bff5c5a98ca4e289f0aec0ecbbe",
        "rsoftcad.pdf": "55295ca1a4afbd1c26a4bb4bb0956f76f48c097dfe194475fb2fbb50ac99a7b5",
    }
    if args.install:
        for name, sha in lock["manual_sha256"].items():
            assert prep.digest((args.install / "docs" / name).read_bytes()) == sha
    for name, selected in (
        ("p3_grid_rotation_matrix.csv", {"baseline", "lattice_phase_xz", "yaw_deg",
                                        "conformal_mesh", "index_diagnostic"}),
        ("p3_boundary_time_port_matrix.csv", set(prep.CHECKS) -
         {"lattice_phase_xz", "yaw_deg", "conformal_mesh", "index_diagnostic"}),
    ):
        folder = HERE if name.startswith("p3_grid") else prep.OTHER
        put(folder / name, prep.records_csv(
            (row for row in rows if row["factor"] in selected), prep.MATRIX_FIELDS), args.record)
    table = prep.p1_neighborhood()
    put(HERE / "p3_p1_neighborhood.csv", prep.records_csv(table, table[0]), args.record)
    put(HERE / "p3_config_lock.json", json.dumps(lock, indent=2) + "\n", args.record)
    if args.record or (args.install and args.history and args.p0_native):
        put(HERE / "p3_prep_checks.json", json.dumps(results, indent=2) + "\n", args.record)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

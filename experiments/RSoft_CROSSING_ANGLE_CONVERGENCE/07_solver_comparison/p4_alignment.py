"""Offline P4 alignment and power checks for independently reduced native data."""
import argparse
import json
import math
from pathlib import Path

from p4_evidence import require


def match_ports(expected, realized, coordinate_tolerance_um, normal_tolerance_deg):
    require(0 < coordinate_tolerance_um <= 0.125 and 0 < normal_tolerance_deg <= 1,
            "declare a tolerance no larger than a coarse half cell and 1 degree")
    require(set(expected) == set(realized), "different port or diagnostic sets")
    for name, target in expected.items():
        actual = realized[name]
        for vector in ("point_xyz_um", "normal_xyz"):
            require(len(target[vector]) == len(actual[vector]) == 3
                    and all(map(math.isfinite, target[vector] + actual[vector])),
                    f"{name}: invalid {vector}")
        require(math.dist(target["point_xyz_um"], actual["point_xyz_um"]) <= coordinate_tolerance_um,
                f"{name}: realized plane center differs from registered center")
        t, a = target["normal_xyz"], actual["normal_xyz"]
        require(all(math.isclose(math.hypot(*n), 1, abs_tol=1e-7) for n in (t, a)),
                f"{name}: invalid normal length")
        require(sum(x*y for x, y in zip(t, a)) >= math.cos(math.radians(normal_tolerance_deg)),
                f"{name}: realized plane normal or power sign differs")


def deembed(pair_in, pair_out, control_in, control_out):
    require(all(math.isfinite(p) and p > 0 for p in (pair_in, pair_out, control_in, control_out)),
            "de-embedding requires finite positive power in both runs")
    return -10 * math.log10((pair_out/pair_in) / (control_out/control_in))


def p3_reading(pair_tail, control_tail, *, available, valid_incident):
    if not available:
        return {"status": "unavailable", "value_db": None, "conditional_threshold_db": None}
    if not valid_incident:
        return {"status": "invalid_incident", "value_db": None, "conditional_threshold_db": None}
    require(len(pair_tail) == len(control_tail) and len(pair_tail) >= 2,
            "P3 needs a matched pair of finite diagnostic windows or samples")
    require(all(math.isfinite(x) and x >= 0 for x in (*pair_tail, *control_tail)),
            "P3 input must be linear directional power normalized by its own incident mode")
    floor = max(control_tail[-1], max(pair_tail)-min(pair_tail), max(control_tail)-min(control_tail))
    if floor == 0:
        return {"status": "no_resolution_estimate", "value_db": None, "conditional_threshold_db": None}
    limit = 10 * floor
    return {"status": "resolved_in_configuration" if pair_tail[-1] >= limit else "conditional_floor",
            "value_db": 10*math.log10(pair_tail[-1]) if pair_tail[-1] >= limit else None,
            "conditional_threshold_db": 10*math.log10(limit)}


def check_mode_map(modes):
    require(len(modes) == 3 and modes[0]["beamprop_id"] == "basis0.dat"
            and {m["beamprop_id"] for m in modes} == {f"basis{i}.dat" for i in range(3)},
            "three matched optical modes with the launched fundamental are required")
    require(len({m["fdtd_id"] for m in modes}) == 3
            and all(m["evidence"] and m["accepted"] for m in modes),
            "common subset needs a documented one-to-one field-based mapping")


def run_self_test():
    expected = {
        "P2": {"point_xyz_um": [0, 0, 30], "normal_xyz": [0, 0, 1]},
        "P3": {"point_xyz_um": [25, 0, 30], "normal_xyz": [0.6, 0, 0.8]},
    }
    match_ports(expected, expected, .1, .5)
    for wrong in ({"point_xyz_um": [25, 0, 31], "normal_xyz": [0.6, 0, 0.8]},
                  {"point_xyz_um": [25, 0, 30], "normal_xyz": [0, 0, 1]},
                  {"point_xyz_um": [25, 0, 30], "normal_xyz": [-0.6, 0, -0.8]}):
        try:
            match_ports(expected, dict(expected, P3=wrong), .1, .5)
        except ValueError:
            pass
        else:
            raise ValueError("port misregistration accepted")
    require(math.isclose(deembed(2, 0.9*2, 4, 0.96*4), -10*math.log10(.9/.96), abs_tol=1e-15),
            "wrong reference de-embedding")
    resolved = p3_reading([1.01e-5, 1e-5], [1e-7, 2e-7], available=True, valid_incident=True)
    require(math.isclose(resolved["value_db"], -50) and
            math.isclose(resolved["conditional_threshold_db"], 10*math.log10(2e-6)), "wrong P3 resolution")
    for inputs, state in (([True, False], "invalid_incident"), ([False, True], "unavailable")):
        got = p3_reading([], [], available=inputs[0], valid_incident=inputs[1])
        require(got["status"] == state and got["value_db"] is None, "missing P3 became numeric")
    got = p3_reading([0, 0], [0, 0], available=True, valid_incident=True)
    require(got["status"] == "no_resolution_estimate" and got["value_db"] is None, "unmeasured floor became zero")
    got = p3_reading([4e-7, 5e-7], [1e-7, 2e-7], available=True, valid_incident=True)
    require(got["status"] == "conditional_floor" and got["value_db"] is None, "censored P3 became numeric")
    mapping = [dict(beamprop_id=f"basis{i}.dat", fdtd_id=f"fdtd_{i}", evidence="synthetic",
                    accepted=True) for i in range(3)]
    check_mode_map(mapping)
    mapping[2]["fdtd_id"] = mapping[1]["fdtd_id"]
    try:
        check_mode_map(mapping)
    except ValueError:
        pass
    else:
        raise ValueError("non-bijective modal map accepted")
    print("Passed synthetic position, normal/sign, modal identity, relative normalization and P3 resolution checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--self-test", action="store_true")
    action.add_argument("--check-ports", type=Path, help="JSON plane sets in the shared centered frame")
    action.add_argument("--check-modes", type=Path, help="JSON list of documented matched mode identities")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
    elif args.check_ports:
        match_ports(**json.loads(args.check_ports.read_text(encoding="utf-8")))
        print("Port alignment passed")
    else:
        check_mode_map(json.loads(args.check_modes.read_text(encoding="utf-8")))
        print("Mode mapping declaration passed")


if __name__ == "__main__":
    main()

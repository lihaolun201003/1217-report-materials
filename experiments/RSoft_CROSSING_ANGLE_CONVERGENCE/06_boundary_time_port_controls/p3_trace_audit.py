"""Review prepared P3 port/time traces and test vector-flux rotation offline."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "05_grid_shift_rotation"))
from p3_prepare import digest, rotate


def normal_flux(electric, magnetic, normal):
    return np.real(np.cross(electric, np.conj(magnetic)) @ normal) / 2


def flux_rotation_check(yaw):
    electric = (1+2j, 0.4+0.2j, -0.35j)
    magnetic = (0.3j, 2-0.5j, 0.17+0.4j)
    normal = (0, 0, 1)
    base = normal_flux(electric, magnetic, normal)
    transformed = normal_flux(rotate(electric, yaw), rotate(magnetic, yaw), rotate(normal, yaw))
    return float(abs(base - transformed))


def read_trace(path):
    with path.open(encoding="ascii") as stream:
        indices = [int(v) for v in stream.readline().split(":", 1)[1].split()]
        masks = [int(v) for v in stream.readline().split(":", 1)[1].split()]
        next(stream)
        values = np.loadtxt(stream, ndmin=2)
    keys = list(zip(indices, masks, strict=True))
    if (values.shape[1] != len(keys) + 1 or len(set(keys)) != len(keys)
            or not np.isfinite(values).all() or np.any(np.diff(values[:, 0]) <= 0)):
        raise ValueError(f"Invalid native trace layout: {path}")
    return values[:, 0], {key: values[:, col] for col, key in enumerate(keys, 1)}


def trace_windows(path, stop):
    times, raw = read_trace(path)
    if not stop - .6 <= times[-1] <= stop + .6:
        raise ValueError(f"Incomplete or mismatched cT; expected {stop:g}, found {times[-1]:g}: {path}")
    # Compare runs on the exact same pre-150 windows as well as equal-duration late windows.
    windows = ((97.5, 123), (123, 150), (stop - 52.5, stop - 27), (stop - 27, stop))
    result = []
    for lo, hi in windows:
        mask = (lo <= times) & (times < hi)
        if mask.sum() < 3:
            raise ValueError(f"Too few native samples in {(lo, hi)}")
        powers = {}
        for key, value in raw.items():
            value = value[mask]
            powers[key] = float(np.mean(value**2 * (np.sign(value) if key[1] == 128 else 1)))
        result.append(dict(window_ct_um=(lo, hi), samples=int(mask.sum()), powers=powers))
    return result


def deembed(pair, control, distance=10):
    """FullWAVE reports sequential native monitor IDs in both variants."""
    def average(role, key):
        return (pair, control)[role]["powers"][1 + key, 1024]

    bank = {8: 0, 10: 10, 12: 20}[distance]
    incoming = [average(role, bank + 8) for role in (0, 1)]
    if min(incoming) < .01:
        return {"status": "invalid_incident", "native_input_overlap_min": min(incoming)}
    ratios = {}
    for scope, out_bank, in_bank in (("fundamental", (bank,), (bank + 8,)),
                                     ("six_mode_relative", range(30, 36), range(48, 54))):
        ratios[scope] = [sum(average(role, k) for k in out_bank) /
                         sum(average(role, k) for k in in_bank) for role in (0, 1)]
    if any(min(values) <= 0 for values in ratios.values()):
        return {"status": "invalid_output", "native_input_overlap_min": min(incoming)}
    # Directional crosstalk still needs the P0 tail/noise floor test before assigning dB.
    directional = {port: [average(role, key) / incoming[role] for role in (0, 1)]
                   for port, key in (("P3", bank + 2), ("P4", bank + 4))}
    return dict(status="relative_candidate", native_input_overlap_min=min(incoming),
                fundamental_excess_db=-10*math.log10(ratios["fundamental"][0]/ratios["fundamental"][1]),
                six_mode_relative_excess_db=-10*math.log10(ratios["six_mode_relative"][0]/ratios["six_mode_relative"][1]),
                directional_linear_pair_and_control=directional)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair", type=Path, required=True, help="Verified pair out.tmn")
    parser.add_argument("--control", type=Path, required=True, help="Verified straight out.tmn")
    parser.add_argument("--stop", type=float, required=True, choices=(150, 225, 300, 450))
    parser.add_argument("--distance", type=int, choices=(8, 10, 12), default=10,
                        help="Through bank and actual center of the six-mode bank")
    args = parser.parse_args()
    windows = []
    pair = trace_windows(args.pair, args.stop)
    control = trace_windows(args.control, args.stop)
    for p, c in zip(pair, control, strict=True):
        windows.append(dict(window_ct_um=p["window_ct_um"], pair_samples=p["samples"],
                            reference_samples=c["samples"], **deembed(p, c, args.distance)))
    for early, tail in zip(windows[::2], windows[1::2], strict=True):
        if early["status"] != "relative_candidate" or tail["status"] != "relative_candidate":
            continue
        directional = {}
        for port, (p, c) in tail["directional_linear_pair_and_control"].items():
            p0, c0 = early["directional_linear_pair_and_control"][port]
            floor = max(c, abs(p-p0), abs(c-c0))
            resolved = floor > 0 and p >= 10 * floor
            directional[port] = dict(
                candidate_db=10*math.log10(p) if resolved else None,
                threshold_db=10*math.log10(10*floor) if floor > 0 else None,
                status=("resolved_in_configuration" if resolved else
                        "below_resolution" if floor > 0 else "no_resolution_estimate"))
        tail.update(directional=directional)
    print(json.dumps(dict(distance_um=args.distance, source="specified_P0_layout_native_monitor_traces",
                          pair_sha256=digest(args.pair.read_bytes()),
                          control_sha256=digest(args.control.read_bytes()),
                          six_mode_absolute_calibration="open",
                          windows=windows), indent=2))


if __name__ == "__main__":
    main()

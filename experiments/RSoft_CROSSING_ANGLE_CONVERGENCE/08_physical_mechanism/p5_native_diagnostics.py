"""Recompute P5 diagnostics from existing P2 native field and monitor files."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np


P2 = Path("experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/02_beamprop_angle_sweep")
HISTORY = Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE3")
STAGE_BY_ANGLE = {
    0.25: "baseline", 0.5: "baseline", 0.75: "baseline", 1.0: "baseline",
    1.75: "small_peak_neighbor", 2.0: "baseline", 3.0: "baseline",
    4.0: "baseline", 5.0: "baseline", 7.5: "baseline",
}
THROUGH = [1, 3, 4]
OBLIQUE = [5, 6, 7]
CORE_HALF_HEIGHT_UM = 3.5


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validated_attempt(row, role, p2_root, history_root):
    relative = Path(row[f"{role}_evidence"])
    root = history_root if relative.is_relative_to(HISTORY) else p2_root
    attempt = root / relative
    success = json.loads((attempt.parent / "success.json").read_text(encoding="utf-8"))
    if success["attempt"] != attempt.name:
        raise ValueError(f"Attempt differs from success record: {attempt}")
    hashes = {filename: sha256(attempt / filename)
              for filename in ("design.ind", "log.txt", "out.mon", "out.fld")}
    for field, filename in (("design", "design.ind"), ("log", "log.txt"),
                            ("monitor", "out.mon")):
        if hashes[filename] != row[f"{role}_{field}_sha256"]:
            raise ValueError(f"{filename} differs from source table: {attempt}")
    for filename in ("out.mon", "out.fld"):
        if hashes[filename] != success["output_sha256"][filename]:
            raise ValueError(f"{filename} differs from native success record: {attempt}")
    return attempt, hashes


def monitor(path):
    with path.open(encoding="ascii") as stream:
        header = [next(stream).split() for _ in range(5)]
        values = np.loadtxt(stream)
    if header[1][-7:] != ["1", "0", "1", "1", "2", "2", "2"]:
        raise ValueError(f"Unexpected path mapping: {path}")
    if header[2][-7:] != ["FILE_POWER", "TOTAL_POWER"] + ["FILE_POWER"] * 5:
        raise ValueError(f"Unexpected observable mapping: {path}")
    if values.ndim != 2 or values.shape[1] != 8 or not np.isfinite(values).all():
        raise ValueError(f"Invalid native monitor values: {path}")
    return values


def exit_field(path, angle, length):
    with path.open(encoding="ascii") as stream:
        if next(stream).strip() != "/rn,a,b/nx0/ls1":
            raise ValueError(f"Unexpected field serialization: {path}")
        next(stream)
        nx, xmin, xmax, z_um, fmt, wavelength = next(stream).split()
        ny, ymin, ymax = next(stream).split()
        if fmt != "OUTPUT_AMP_PHASE_3D" or wavelength != "Wavelength=1.31":
            raise ValueError(f"Expected scalar amplitude and phase: {path}")
        values = np.loadtxt(stream)
    nx, ny, z_um = int(nx), int(ny), float(z_um)
    if values.shape != (nx, 2 * ny) or not np.isfinite(values).all():
        raise ValueError(f"Invalid field sample count or values: {path}")
    intensity = values[:, 0::2].T ** 2
    x = np.linspace(float(xmin), float(xmax), nx)
    y = np.linspace(float(ymin), float(ymax), ny)
    branch_x = (z_um - length / 2) * math.tan(angle)
    if branch_x < 20:
        raise ValueError(f"Field is sampled before the ports separate: {path}")
    y_core = np.abs(y) <= CORE_HALF_HEIGHT_UM
    straight_core = np.abs(x) <= CORE_HALF_HEIGHT_UM
    branch_core = np.abs(x - branch_x) <= CORE_HALF_HEIGHT_UM / math.cos(angle)
    core_straight_signal = float(intensity[np.ix_(y_core, straight_core)].sum())
    core_branch_signal = float(intensity[np.ix_(y_core, branch_core)].sum())
    branch_fraction = core_branch_signal / (core_straight_signal + core_branch_signal)
    return z_um, branch_x, branch_fraction


def recorded_equal(label, actual, recorded):
    if not math.isclose(actual, float(recorded), rel_tol=2e-9, abs_tol=1e-11):
        raise ValueError(f"Native result differs from source table for {label}: {actual}")


def reduce_row(row, p2_root, history_root):
    pair_path, pair_hash = validated_attempt(row, "pair", p2_root, history_root)
    control_path, control_hash = validated_attempt(row, "control", p2_root, history_root)
    pair = monitor(pair_path / "out.mon")
    control = monitor(control_path / "out.mon")
    if pair.shape != control.shape or not np.allclose(pair[:, 0], control[:, 0], atol=1e-7, rtol=0):
        raise ValueError(f"Pair and reference have different propagation samples: {pair_path}")
    pair_end = pair[-1] / pair[0, 1]
    control_end = control[-1] / control[0, 1]
    p2_total = float(pair_end[THROUGH].sum())
    p3_total = float(pair_end[OBLIQUE].sum())
    fund_loss = -10 * math.log10(pair_end[1] / control_end[1])
    guided_loss = -10 * math.log10(p2_total / control_end[THROUGH].sum())
    for field, value in (
        ("output_monitor_z_um", pair[-1, 0]),
        ("fund_extra_il_db", fund_loss),
        ("guided_extra_il_db", guided_loss),
        ("guided_p3_power", p3_total),
        ("p2_mode0_power_per_input", pair_end[1]),
        ("p2_mode1_power_per_input", pair_end[3]),
        ("p2_mode2_power_per_input", pair_end[4]),
    ):
        recorded_equal(field, value, row[field])
    angle = math.radians(float(row["angle_deg"]))
    length = float(row["length_um"])
    signed_separation = (pair[:, 0] - length / 2) * math.tan(angle)
    p3_trace = pair[:, OBLIQUE].sum(axis=1) / pair[0, 1]
    separated_upstream = p3_trace[signed_separation <= -20]
    separated_downstream = p3_trace[signed_separation >= 20]
    if not len(separated_upstream) or not len(separated_downstream):
        raise ValueError(f"Native trace lacks separated upstream or downstream samples: {pair_path}")
    z_um, branch_x, branch_fraction = exit_field(pair_path / "out.fld", angle, length)
    return {
        "angle_deg": row["angle_deg"],
        "source_stage": row["stage"],
        "grid_um": row["grid_um"],
        "step_um": row["step_um"],
        "length_um": f"{length:.10f}",
        "p2_mode0_per_input": f"{pair_end[1]:.12g}",
        "p2_mode1_per_input": f"{pair_end[3]:.12g}",
        "p2_mode2_per_input": f"{pair_end[4]:.12g}",
        "p2_three_mode_per_input": f"{p2_total:.12g}",
        "p3_three_mode_per_input": f"{p3_total:.12g}",
        "separated_upstream_samples": len(separated_upstream),
        "p3_upstream_max_per_input": f"{separated_upstream.max():.12g}",
        "separated_downstream_samples": len(separated_downstream),
        "p3_downstream_min_per_input": f"{separated_downstream.min():.12g}",
        "p3_downstream_max_per_input": f"{separated_downstream.max():.12g}",
        "p3_status": row["guided_p3_status"],
        "fund_extra_il_db": f"{fund_loss:.12g}",
        "guided_extra_il_db": f"{guided_loss:.12g}",
        "fund_minus_guided_db": f"{fund_loss - guided_loss:.12g}",
        "field_z_um_from_input": f"{z_um:.9g}",
        "field_core_separation_um": f"{branch_x:.10f}",
        "field_p3_fraction_of_two_core_intensity": f"{branch_fraction:.12g}",
        "pair_evidence": row["pair_evidence"],
        "pair_field_sha256": pair_hash["out.fld"],
        "pair_monitor_sha256": pair_hash["out.mon"],
        "control_evidence": row["control_evidence"],
        "control_monitor_sha256": control_hash["out.mon"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p2-root", type=Path, required=True,
                        help="Root containing the P2 experiment directory and archived native files")
    parser.add_argument("--history-root", type=Path, required=True,
                        help="Root containing experiments/RSoft_OPTICAL_VALIDATION_PHASE3")
    parser.add_argument("--output", type=Path,
                        help="Write the CSV to this path. The default prints to stdout.")
    parser.add_argument("--verify", type=Path,
                        help="Compare the generated table with a recorded CSV.")
    args = parser.parse_args()
    table = args.p2_root / P2 / "p2_queue.csv"
    with table.open(newline="", encoding="utf-8-sig") as stream:
        selected = [
            row for row in csv.DictReader(stream)
            if row["stage"] == STAGE_BY_ANGLE.get(float(row["angle_deg"]))
            and row["state"] == "paired_native"
        ]
    if sorted(float(row["angle_deg"]) for row in selected) != sorted(STAGE_BY_ANGLE):
        raise ValueError("Selected angles must have exactly one independently solved row each.")
    rows = [reduce_row(row, args.p2_root, args.history_root)
            for row in sorted(selected, key=lambda row: float(row["angle_deg"]))]
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    contents = buffer.getvalue()
    if args.verify:
        if args.verify.read_text(encoding="utf-8") != contents:
            raise ValueError(f"CSV differs from recomputation: {args.verify}")
        print(f"Verified {len(rows)} native diagnostics.")
    elif args.output:
        args.output.write_text(contents, encoding="utf-8", newline="\n")
    else:
        print(contents, end="")


if __name__ == "__main__":
    main()

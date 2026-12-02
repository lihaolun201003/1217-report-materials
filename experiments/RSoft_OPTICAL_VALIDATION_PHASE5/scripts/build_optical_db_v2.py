"""Build the scoped Phase 5 evidence database from accepted, hashed sources."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile


PHASE = Path(__file__).resolve().parents[1]
ROOT = PHASE.parents[1]
FINAL = PHASE.parent / "RSoft_FINAL" / "optical_database"
H = PHASE / "H_crossing_loss_convergence"
F = PHASE / "F_s_bend_extension"
NAME = "RSoft_7um_1310nm_OpticalDB_v2.0"
OUTPUT = PHASE / "optical_database" / NAME / "database.json"
H_FILES = (
    "crossing_loss_final_v2.csv", "convergence_checks.csv", "native_paired_power.csv",
    "independent_trace_verification.csv", "raw_data_index.csv", "off_grid_validation.csv",
)
FINAL_FILES = (
    "material_parameters.json", "propagation_loss.json", "s_bend_loss_final.csv",
    "crossing_loss_final.csv", "crossing_crosstalk_final.csv",
)
INPUTS = (
    FINAL / "database_manifest.json", *(FINAL / name for name in FINAL_FILES),
    H / "H_verification.json", *(H / name for name in H_FILES),
    F / "F_verification.json", F / "frozen_A_raw_power.csv",
)
HISTORICAL_GEOMETRY = "experiments/RSoft_OPTICAL_VALIDATION_PHASE3/"


def path_id(path):
    return path.relative_to(ROOT).as_posix()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def equal(actual, expected, context):
    require(math.isclose(actual, expected, abs_tol=2e-12, rel_tol=0), context)


def verified_sources():
    inherited = load(FINAL / "database_manifest.json")["files"]
    stage = load(H / "H_verification.json")
    for directory, hashes, names in (
        (FINAL, inherited, FINAL_FILES), (H, stage["artifact_sha256"], H_FILES),
    ):
        for name in names:
            require(digest(directory / name) == hashes[name], f"source hash mismatch: {name}")
    require(stage["H_finished"] and not stage["solver_processes"], "H verification not closed")


def key(row):
    return float(row["angle_deg"]), row["mode_scope"]


def raw_key(row):
    return row["pair"], row["control"], row["observable"]


def native_files(locator, index, verify_native):
    paths = []
    for filename in ("case.json", "design.ind", "out.mon", "result.json"):
        path = f"{locator}/{filename}"
        entry = index[path]
        if verify_native:
            require(digest(ROOT / path) == entry["sha256"], f"native artifact hash mismatch: {path}")
        paths.append({"path": path, "sha256": entry["sha256"]})
    return paths


def crossing_rows(verify_native):
    selection = H / "crossing_loss_final_v2.csv"
    final = {
        key(row): row for row in rows(FINAL / "crossing_loss_final.csv")
        if row["precision_state"] == "A" and row["validity"] == "applicable"
    }
    convergence = {
        key(row): row for row in rows(H / "convergence_checks.csv") if row["solver"] == "BeamPROP"
    }
    native = {raw_key(row): row for row in rows(H / "native_paired_power.csv") if row["solver"] == "BeamPROP"}
    traces = {
        raw_key(row): row for row in rows(H / "independent_trace_verification.csv")
        if row["solver"] == "BeamPROP"
    }
    index = {row["locator"]: row for row in rows(H / "raw_data_index.csv")}
    additions = {(angle, mode) for angle in (7.5, 12.5, 25.0) for mode in ("fund", "guided")}
    counts = {"inherited_A": set(), "eligible_new_A": set()}
    result = []
    for line, row in enumerate(rows(selection), start=2):
        admission = row["release_admission"]
        if admission not in counts:
            continue
        coordinate = key(row)
        require(coordinate not in counts[admission], f"duplicate crossing key {coordinate}")
        counts[admission].add(coordinate)
        require(
            row["evidence_grade"] == "A" and row["solver"] == "BeamPROP"
            and row["geometry"] == "coplanar_line_line_same_z_true_normal_7um"
            and row["record_type"] == (
                "native_paired_derived" if admission == "eligible_new_A" else "native_solve_derived"
            )
            and row["absolute_six_mode_grade"] == "E", f"invalid H scope at {coordinate}",
        )
        pair, control = row["pair_source"], row["straight_reference"]
        value = float(row["excess_il_db"])
        uncertainty = float(row["uncertainty_db"])
        equal(float(row["raw_il_db"]) - float(row["control_raw_il_db"]), value, f"H contrast {coordinate}")
        observed_low, observed_high = float(row["observed_low_db"]), float(row["observed_high_db"])
        require(observed_low <= value <= observed_high, f"H reported interval {coordinate}")
        native_sources = []
        raw_power = None
        if admission == "eligible_new_A":
            equal(observed_low, value - uncertainty, f"H new interval {coordinate}")
            equal(observed_high, value + uncertainty, f"H new interval {coordinate}")
            gate = convergence[coordinate]
            require(gate["full_h_numeric_gate"] == "True" and gate["outcome"] == "fully_checked",
                    f"H convergence gate failed at {coordinate}")
            equal(float(gate["summed_factor_excursions_db"]), uncertainty, f"H uncertainty {coordinate}")
            observable = "guided_scalar_three" if coordinate[1] == "guided" else "fund"
            lookup = (pair, control, observable)
            power, trace = native[lookup], traces[lookup]
            require(trace["verified"] == "True" and float(trace["max_abs_linear_power_delta"]) <= 1e-12,
                    f"H monitor trace failed at {coordinate}")
            raw_power = {
                name: float(power[name]) for name in (
                    "cross_output_power", "cross_input_power", "straight_output_power",
                    "straight_input_power", "port_z_um",
                )
            }
            ratio = (raw_power["cross_output_power"] / raw_power["cross_input_power"]) / (
                raw_power["straight_output_power"] / raw_power["straight_input_power"]
            )
            equal(-10 * math.log10(ratio), value, f"H native readback {coordinate}")
            native_sources = native_files(pair, index, verify_native) + native_files(control, index, verify_native)
        else:
            old = final[coordinate]
            equal(float(old["value_db"]), value, f"frozen H value changed at {coordinate}")
            equal(float(old["observed_sensitivity_db"]), uncertainty, f"frozen H sensitivity {coordinate}")
            if not control.startswith("experiments/"):
                control = HISTORICAL_GEOMETRY + control
        result.append({
            "angle_deg": coordinate[0], "mode_scope": coordinate[1], "grade": "A",
            "admission": admission, "solver": row["solver"], "solver_version": row["solver_version"],
            "value_db": value, "record_type": row["record_type"], "power_definition": row["power_definition"],
            "observed_sensitivity_db": uncertainty, "uncertainty_kind": row["uncertainty_kind"],
            "observed_interval_db": [observed_low, observed_high],
            "sources": [f"{path_id(selection)}:{line}", pair, control],
            "native_artifacts": native_sources, "raw_power": raw_power,
        })
    require(counts["inherited_A"] == final.keys() and counts["eligible_new_A"] == additions
            and not counts["inherited_A"] & counts["eligible_new_A"], "H release set differs from audited set")
    return result


def lift_rows():
    source = FINAL / "s_bend_loss_final.csv"
    inherited = rows(source)
    require(inherited == rows(F / "frozen_A_raw_power.csv"), "F inherited rows differ from FINAL")
    verified = load(F / "F_verification.json")
    require(verified["final_A_rows"] == len(inherited) == 10 and verified["v2_admitted_new_rows"] == 0,
            "F accepted range differs from frozen rows")
    result = []
    for line, row in enumerate(inherited, start=2):
        require(row["precision_state"] == "A" and row["validity"] == "applicable"
                and row["status"] in {"tested_controls_within_target", "tested_nearby_controls_within_target"}
                and float(row["radius_mm"]) == 15,
                f"invalid lift source row {line}")
        for scope in ("fund", "guided"):
            value, numerator, denominator = map(float, (
                row[f"l{scope}_db"], row[f"bend_{scope}"], row[f"straight_{scope}"],
            ))
            equal(-10 * math.log10(numerator / denominator), value, f"F matched readback {line}/{scope}")
            result.append({
                "height_um": float(row["height_um"]), "radius_mm": 15, "mode_scope": scope, "grade": "A",
                "admission": "inherited_A", "value_db": value, "verification_scope": row["status"],
                "observed_sensitivity_db": float(row[f"observed_{scope}_uncertainty_db"]),
                "uncertainty_kind": "inherited_observed_sensitivity",
                "sources": [f"{path_id(source)}:{line}", row["path_bend"], row["path_straight"]],
                "raw_power": {"bend_output": numerator, "straight_output": denominator},
            })
    return result


def historical_receiver_rows():
    source = FINAL / "crossing_crosstalk_final.csv"
    result = []
    for line, row in enumerate(rows(source), start=2):
        if row["precision_state"] != "A" or row["validity"] != "applicable":
            continue
        require(row["direction"] == "P3" and row["solver"] == "BeamPROP",
                f"unsupported archived receiver readout at row {line}")
        equal(10 * math.log10(float(row["reported_power"])), float(row["value_db"]),
              f"historical receiver readback at {line}")
        result.append({
            "angle_deg": float(row["angle_deg"]), "mode_scope": row["mode_scope"], "port": row["direction"],
            "grade": "A", "admission": "inherited_A", "value_db": float(row["value_db"]),
            "observed_sensitivity_db": float(row["observed_sensitivity_db"]),
            "uncertainty_kind": "inherited_observed_sensitivity",
            "sources": [f"{path_id(source)}:{line}", *row["source"].split(" | ")],
            "raw_power": {"receiver_projection": float(row["reported_power"]),
                          "blank_receiver_projection": float(row["background_power"])},
        })
    require(len(result) == 10, "historical P3 scalar release set changed")
    return result


def database(verify_native):
    verified_sources()
    material = load(FINAL / "material_parameters.json")
    propagation = load(FINAL / "propagation_loss.json")
    require(propagation["alpha_db_per_cm"] == 0.05, "frozen nominal coefficient changed")
    return {
        "database_version": NAME,
        "source_sha256": {path_id(path): digest(path) for path in INPUTS},
        "frozen_material_source": path_id(FINAL / "material_parameters.json"),
        "frozen_material": material,
        "propagation_nominal": {
            "alpha_db_per_cm": 0.05,
            "source": path_id(FINAL / "propagation_loss.json"),
            "material_uncertainty": None,
        },
        "isolated_scalar_crossing_loss": crossing_rows(verify_native),
        "isolated_r15_dual_arc_lift": lift_rows(),
        "historical_p3_scalar_receiver_projection": historical_receiver_rows(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify published DB bytes without writing")
    parser.add_argument("--list-inputs", action="store_true", help="print JSON array of build inputs")
    parser.add_argument("--verify-native", action="store_true", help="also read and verify indexed local H files")
    args = parser.parse_args()
    if args.list_inputs:
        print(json.dumps([path_id(path) for path in (*INPUTS, Path(__file__).resolve())]))
        return
    encoded = (json.dumps(database(args.verify_native), indent=2, allow_nan=False) + "\n").encode()
    if OUTPUT.is_file() and OUTPUT.read_bytes() == encoded:
        print(f"Verified {path_id(OUTPUT)}")
        return
    if args.check:
        raise SystemExit(f"Missing or stale archive: {path_id(OUTPUT)}")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=OUTPUT.parent, delete=False, suffix=".tmp") as stream:
        stream.write(encoded)
        temporary = Path(stream.name)
    try:
        temporary.replace(OUTPUT)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"Built {path_id(OUTPUT)}")


if __name__ == "__main__":
    main()


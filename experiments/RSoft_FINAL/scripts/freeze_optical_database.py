"""Freeze the final local-optics database from archived tables without invoking RSoft."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


FINAL = Path(__file__).resolve().parents[1]
EXPERIMENTS = FINAL.parent
VERSION = "RSoft_7um_1310nm_OpticalDB_v1.0"
P1_NAME = "RSoft_OPTICAL_VALIDATION_1024"
P3_NAME = "RSoft_OPTICAL_VALIDATION_PHASE3"
P4_NAME = "RSoft_OPTICAL_VALIDATION_PHASE4"
MATERIAL = {
    "software": {"name": "RSoft", "version": "2020.03",
                 "solvers": ["BeamPROP", "FemSIM", "FullWAVE"]},
    "wavelength_nm": 1310,
    "core_width_um": 7,
    "core_height_um": 7,
    "core_index": 1.5065,
    "cladding_index": 1.5000,
    "index_difference": 0.0065,
    "index_profile": "step_index",
    "minimum_design_radius_mm": 15,
    "routing_occupancy_width_um": 50,
    "centreline_spacing": "Measured locally between centre lines; geometry-dependent.",
    "physical_layer_pitch_um": 50,
    "nominal_alpha_db_per_cm": 0.05,
    "board_size_mm": [150, 150],
    "main_channel_count": 1024,
    "material_basis": "Nominal simulation inputs; device fabrication and measurements are pending.",
}


def freeze(phase1, output):
    roots = {"phase1": phase1, "phase3": EXPERIMENTS / P3_NAME,
             "phase4": EXPERIMENTS / P4_NAME}
    names = {"phase1": P1_NAME, "phase3": P3_NAME, "phase4": P4_NAME}
    sources = {}
    artifacts = []

    def source(phase, path):
        return f"experiments/{names[phase]}/{path}"

    def load(phase, path):
        file = roots[phase] / path
        sources[source(phase, path)] = hashlib.sha256(file.read_bytes()).hexdigest()
        if file.suffix == ".json":
            return json.loads(file.read_text(encoding="utf-8-sig"))
        if file.suffix == ".md":
            return file.read_text(encoding="utf-8-sig")
        with file.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    def trace(token, default):
        # Preserve the original references even when Phase 4 writes bare Phase 3 paths.
        parts = []
        for item in token.split(" | "):
            phase, delimiter, path = item.partition(":")
            if delimiter and phase in names:
                parts.append(source(phase, path))
            elif item.startswith(("02_fullwave", "05_crossing", "04_cross_solver")):
                parts.append(source("phase3", item))
            elif "/" in item and item:
                parts.append(source(default, item))
            else:
                parts.append(item)
        return " | ".join(parts)

    def meta(origin, method, unit, state, kind, validity, applicability):
        return {
            "data_version": VERSION, "wavelength_nm": 1310, "normal_core_um": "7 x 7",
            "core_index": 1.5065, "cladding_index": 1.5000, "unit": unit,
            "method": method, "source": origin, "precision_state": state,
            "record_type": kind, "validity": validity, "applicability": applicability,
        }

    def write(name, value):
        path = output / name
        if path.suffix == ".json":
            path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)
                            + "\n", encoding="utf-8", newline="\n")
        elif path.suffix == ".csv":
            columns = list(dict.fromkeys(key for row in value for key in row))
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, columns, lineterminator="\n")
                writer.writeheader()
                writer.writerows(value)
        artifacts.append(name)

    output.mkdir(parents=True, exist_ok=True)
    load("phase1", "README.md")
    write("material_parameters.json", dict(MATERIAL, **meta(
        source("phase1", "README.md"), "experiment_specification", "named_by_field",
        "nominal_input", "nominal_input", "applicable", "final nominal study configuration")))

    path = "01_mode_analysis/femsim_modes.csv"
    modes = []
    for row in load("phase1", path):
        if row["guided_vs_cladding"] != "True":
            continue
        baseline = row["source"] == "g0.25_p24"
        payload = {key: value for key, value in row.items() if key != "source"}
        modes.append(dict(payload, configuration=row["source"], basis="full_vector", baseline=baseline,
                          mode_index=row["vector_index"], normalization="axial Poynting flux; raw integral retained",
                          **meta(source("phase1", row["path"]), "FemSIM vector FEM", "dimensionless neff",
                                 "guided_eigenstate", "native_simulation", "applicable",
                                 "isolated straight waveguide; near-degenerate basis can rotate")))
    path = "01_mode_analysis/weak_guidance_basis.json"
    scalar = load("phase1", path)
    for index, neff in enumerate(scalar["neff"]):
        modes.append(dict(
            basis="weak_guidance_scalar", baseline=True, mode_index=index,
            configuration="g0.25_p24", effective_index=neff, guided_vs_cladding=True,
            normalization="discrete L2 orthonormal projection basis; Gram max residual 4.44e-16",
            **meta(source("phase1", path), "basis derived from FemSIM seed fields",
                   "dimensionless neff", "derived_basis", "derived", "applicable",
                   "one-polarization fundamental plus two odd spatial modes")))
    write("mode_properties.csv", modes)

    path = "02_propagation_loss/attenuation_fit.json"
    fit = load("phase1", path)
    pairs = list(zip(fit["lengths_mm"], fit["paired_material_increments_db"], fit["sources"]))
    transmission_path = "02_propagation_loss/transmission.csv"
    transmission = load("phase1", transmission_path)
    write("propagation_loss.json", {
        "alpha_db_per_cm": MATERIAL["nominal_alpha_db_per_cm"],
        "formula": "loss_db = alpha_db_per_cm * length_mm / 10",
        "material_uncertainty_db_per_cm": None,
        **meta(source("phase1", path), "nominal length budget; validation by paired BeamPROP",
               "dB/cm", "nominal_input", "nominal_input", "applicable",
               "all geometric centerline path lengths, including arcs and elevations"),
        "beamprop_validation": {
            "slope_db_per_cm": fit["slope_db_per_cm"], "offset_db": fit["offset_db"],
            "max_abs_residual_db": fit["max_abs_residual_db"],
            "paired_readouts": [
                dict(length_mm=length, measured_model_increment_db=loss,
                     **meta(trace(run, "phase1"), "BeamPROP matched alpha on/off", "dB",
                            "input_validation", "native_solve_derived", "applicable",
                            "straight waveguide; numerical input check"))
                for length, loss, run in pairs
            ],
            "straight_runs": [
                dict({key: value for key, value in row.items()
                      if key not in {"historic_l00_db", "historic_lguided_db", "path"}},
                     **meta(trace(row["path"], "phase1"), "BeamPROP straight guide", "dB; power ratio",
                            "input_validation", "native_solve_derived", "applicable",
                            "configuration readout; absolute numerical baseline applies"))
                for row in transmission
            ],
        },
    })

    path = "03_bending_loss/bend_arc_loss_envelope.csv"
    bend = [
        dict(row, **meta(source("phase1", path), "FemSIM curvilinear vector FEM; maximum |Im(neff)|",
                         "dB; dB/cm", "D", "resolution_envelope", "envelope_only",
                         "planar single-radius arc; observed configuration envelope"))
        for row in load("phase1", path)
    ]
    write("planar_bending_loss.csv", bend)

    path = "04_mode_mismatch/fundamental_overlap.csv"
    junctions = [("straight", "positive_arc"), ("positive_arc", "negative_arc"),
                 ("negative_arc", "straight")]
    write("local_mode_mismatch.csv", [
        dict({key: value for key, value in row.items() if key != "historical_9um_mismatch_db"},
             radius_mm=15, input_geometry=junctions[index][0], output_geometry=junctions[index][1],
             **meta(source("phase1", path), "FemSIM vector unit-power flux overlap", "dB",
                    "local_overlap_estimate", "native_solve_derived", "diagnostic_only",
                    "one isolated R15 transition; excluded from route loss sum"))
        for index, row in enumerate(load("phase1", path))
    ])

    path = "s_bend_final.csv"
    data = load("phase3", path)
    write("s_bend_loss_final.csv", [
        dict(row, radius_mm=15,
             **meta(source("phase3", path), "BeamPROP matched-length control and modal projection",
                    "dB", "A", "native_solve_derived", "applicable",
                    "complete R15 double arc; fundamental or three scalar guided spatial modes"))
        for row in data
    ])

    path = "crossing_database_final.csv"
    angular = load("phase4", path)
    xt_selection_path = "03_final_crossing_database/selection.json"
    selection = load("phase4", xt_selection_path)
    il = []
    xt = []
    for row in angular:
        for scope in ("fund", "guided"):
            prefix = f"{scope}_il"
            status = row[f"{prefix}_state"]
            solver = row[f"{prefix}_solver"]
            il.append(dict(
                angle_deg=row["angle_deg"], mode_scope=scope, geometry_type="line_line",
                value_db=row[f"{prefix}_db"], solver=solver, source_status=status,
                observed_sensitivity_db=row[f"{prefix}_uncertainty_db"],
                angular_table=source("phase4", path),
                **meta(trace(row[f"{prefix}_source"], "phase3") or source("phase4", path),
                       "paired-control excess insertion loss", "dB",
                       "A" if status == "forward_converged_tested_controls" else "B",
                       "interpolated_estimate" if "interpolated" in status else "native_solve_derived",
                       "applicable" if status == "forward_converged_tested_controls" else "candidate",
                       "true normal 7 µm; fundamental" if scope == "fund" else
                       "true normal 7 µm; BeamPROP scalar sum or FullWAVE relative overlap scenario")))
            for port in ("P3", "P4"):
                prefix = f"{scope}_{port}"
                state = row[f"{prefix}_state"]
                method = row[f"{prefix}_method"]
                xt.append(dict(
                    angle_deg=row["angle_deg"], mode_scope=scope, direction=port,
                    value_db=row[f"{prefix}_xt_db"], solver=row[f"{prefix}_solver"],
                    reported_power=row[f"{prefix}_measured_power"],
                    background_power=row[f"{prefix}_background_power"],
                    resolution_db=row[f"{prefix}_resolution_db"],
                    observed_sensitivity_db=row[f"{prefix}_config_spread_db"],
                    angular_table=source("phase4", path),
                    **meta(trace(row[f"{prefix}_source"], "phase4") or source("phase4", path),
                           method, "dB", state,
                           {"C": "strict_upper_bound", "D": "resolution_line", "E": "missing"}.get(
                               state, "interpolated_estimate" if "interpolation" in method or
                               "proxy" in method else "native_solve_derived"),
                           {"A": "applicable", "B": "candidate", "C": "bound_only",
                            "D": "resolution_only", "E": "missing"}[state],
                           "independent port; true normal 7 µm; guided absolute FDTD scale unavailable")))
    write("crossing_loss_final.csv", il)
    write("crossing_crosstalk_final.csv", xt)
    knots = []
    for row in selection:
        knots.append(dict(row, source=trace(row.get("source") or "", "phase4"), evidence=meta(
            source("phase4", xt_selection_path), row.get("method", ""), "dB", row["state"],
            {"D": "resolution_line", "E": "missing"}.get(row["state"], "native_solve_derived"),
            "interpolation_knot" if row["value_db"] is not None else "blocks_interpolation",
            "selector knots for final target angle range 5–90 degrees")))
    write("crossing_crosstalk_selection.json", knots)

    overlap = "07_interlayer_coupling/parallel_green_overlap.csv"
    green = load("phase1", overlap)
    parallel = []
    path = "07_interlayer_coupling/parallel_supermodes.csv"
    supermodes = load("phase1", path)
    for row in supermodes:
        resolved = bool(row["kappa_um_inv"])
        parallel.append(dict(row, **meta(
            trace(row["path"], "phase1"), "FemSIM paired even/odd mode split", "µm⁻¹",
            "B" if resolved else "D", "native_solve_derived" if resolved else "resolution_line",
            "candidate" if resolved else "resolution_only",
            "identical parallel cores; centre-to-centre separation")))
    for row in green:
        payload = {key: value for key, value in row.items() if key != "source"}
        parallel.append(dict(payload, center_spacing_um=row["spacing_um"], **meta(
            source("phase1", overlap), "scalar Green-field overlap", "µm⁻¹",
            "B", "engineering_model", "candidate",
            "identical phase-matched parallel cores; centre-to-centre separation")))
    write("parallel_coupling.csv", parallel)

    interlayer = [
        dict({key: value for key, value in row.items() if key != "source"},
             same_x_y_projection=True, layer_pitch_um=50,
             **meta(source("phase1", overlap), "scalar Green-field overlap", "µm⁻¹",
                    "B", "engineering_model", "candidate",
                    "separation sweep for vertical pair with coincident lateral centre lines"))
        for row in green
    ]
    for row in supermodes:
        if float(row["center_spacing_um"]) == 50:
            interlayer.append(dict(row, layer_pitch_um=50, **meta(
                trace(row["path"], "phase1"), "FemSIM even/odd splitting", "µm⁻¹",
                "D", "resolution_line", "resolution_only",
                "50 µm pair; displayed equal neff does not establish zero coupling")))
    for filename, method, applicability in (
        ("bpm_crossing.csv", "BeamPROP matched projection crossing",
         "50 µm two-layer crossing; forward diagnostic only"),
        ("sbend_neighbor_probe.csv", "BeamPROP adjacent straight guide and R15 S-bend probe",
         "50 µm neighbour probe or matched no-neighbour background"),
    ):
        path = f"07_interlayer_coupling/{filename}"
        for row in load("phase1", path):
            interlayer.append(dict(row, layer_pitch_um=50, **meta(
                trace(row["path"], "phase1"), method, "power fraction; dB", "D",
                "resolution_line", "resolution_only", applicability)))
    write("interlayer_coupling.csv", interlayer)

    phases = [
        ("phase3", "06_real_geometry_crossing/paired_curvature_sensitivity.csv"),
        ("phase4", "04_geometry_mapping/minimum_angle_curvature_control.csv"),
    ]
    local_frames = {row["event_id"]: row for row in
                    load("phase3", "06_real_geometry_crossing/local_frames.csv")}
    curve = []
    for phase, path in phases:
        for row in load(phase, path):
            frame = local_frames[row["event_id"]]
            geometry = {key: frame[key] for key in ("route_a", "route_b", "structure",
                                                    "curvature_a_mm_inv", "curvature_b_mm_inv")}
            curve.append(dict(row, **geometry, evidence_phase=phase, direction="P3",
                              **meta(source(phase, path), "BeamPROP matched curved/linear pair", "dB",
                                     "B", "native_solve_derived", "candidate",
                                     "G4 geometry and launched A side; local pair only")))
    write("real_curvature_crossing.csv", curve)

    # Verify the final source sets before committing a database manifest.
    assert len(data) == 10 and {float(row["height_um"]) for row in data} == {
        50, 100, 150, 200, 250, 300, 350, 400, 450, 700}
    assert len(angular) == 21 and len(il) == 42 and len(xt) == 84
    assert not any(row["value_db"] for row in xt if row["precision_state"] in {"D", "E"})
    assert Counter(row["basis"] for row in modes if row["baseline"]) == {
        "full_vector": 6, "weak_guidance_scalar": 3}
    assert any(abs(float(row["difference_il_db"])) > 0.4442 for row in curve)
    if (output / "database_schema.md").is_file():
        artifacts.append("database_schema.md")
    files = {name: hashlib.sha256((output / name).read_bytes()).hexdigest()
             for name in sorted(artifacts)}
    write("database_manifest.json", {
        "version": VERSION, "hash_algorithm": "SHA256", "files": files,
        "source_sha256": dict(sorted(sources.items())),
        "source_path_note": "Phase 1 is under 仿真 in the local research workspace; "
                            "references use canonical repository experiments paths.",
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    phase1 = EXPERIMENTS / P1_NAME
    if not phase1.is_dir():
        phase1 = EXPERIMENTS.parent / "仿真" / P1_NAME
    parser.add_argument("--phase1", type=Path, default=phase1)
    parser.add_argument("--output", type=Path, default=FINAL / "optical_database")
    args = parser.parse_args()
    freeze(args.phase1, args.output)


if __name__ == "__main__":
    main()

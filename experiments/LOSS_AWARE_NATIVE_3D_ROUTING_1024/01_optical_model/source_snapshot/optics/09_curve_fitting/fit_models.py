"""Fit candidate P6 models and regenerate every machine-readable deliverable."""

import argparse
import csv
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import sys

import numpy as np
from scipy import __version__ as scipy_version
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar

from model_api import evaluate_model
from native_inputs import CANONICAL_ANGLES, extract, read_sources, sensitivity_rows

HERE = Path(__file__).resolve().parent
MODELS = {
    "power": 3,
    "exponential": 3,
    "inverse_sine": 2,
    "inverse_sine_power": 3,
    "inverse_sine_quadratic": 3,
    "rational": 3,
    "piecewise_linear": 5,
    "pchip": None,
}
SERIES = {
    "bpm_025": ("BeamPROP", "beamprop_nominal", 0.25, ("fundamental", "guided_3mode_bpm"), True),
    "fw_018": ("FullWAVE", "fullwave_0.18_center10", 0.18, ("fundamental", "guided_6mode_fullwave"), True),
    "fw_010": ("FullWAVE", "fullwave_0.10_center10", 0.10, ("fundamental", "guided_6mode_fullwave"), False),
}
TRAINING_USE = "fit_native"
MESH_REVIEW_LIMIT_DB = 0.005
DENSE_FULLWAVE_COMPLEXITY_ALLOWANCE_DB = 0.00025


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                    encoding="utf-8", newline="\n")


def model_basis(name, theta, scale, knots, shape=None):
    x = theta / scale
    csc = 1 / np.sin(np.deg2rad(theta)) - 1
    one = np.ones_like(x)
    if name == "power":
        return np.column_stack((one, x ** (-shape)))
    if name == "exponential":
        return np.column_stack((one, np.exp(-shape * x)))
    if name == "inverse_sine":
        return np.column_stack((one, csc))
    if name == "inverse_sine_power":
        return np.column_stack((one, (csc + 1) ** shape - 1))
    if name == "inverse_sine_quadratic":
        return np.column_stack((one, csc, csc**2))
    if name == "rational":
        return np.column_stack((one, x)) / (1 + shape * x[:, None])
    if name == "piecewise_linear":
        return np.column_stack((one, x, *(np.maximum(theta - knot, 0) / scale for knot in knots)))
    raise ValueError(name)


def fit_model(name, theta, loss, limits):
    if name == "pchip":
        interpolant = PchipInterpolator(theta, loss, extrapolate=False)
        return {"knots_deg": theta.tolist(), "coefficients_descending": interpolant.c.T.tolist()}

    lo, hi = limits
    scale = (lo + hi) / 2
    knots = [lo + fraction * (hi - lo) for fraction in (0.25, 0.50, 0.75)]

    def regress(shape=None):
        basis = model_basis(name, theta, scale, knots, shape)
        coefficients = np.linalg.lstsq(basis, loss, rcond=None)[0]
        error = np.sum((basis @ coefficients - loss) ** 2)
        return float(error), coefficients.tolist()

    bounds = {"power": (0.025, 6.0), "exponential": (0.025, 30.0),
              "inverse_sine_power": (0.025, 6.0), "rational": (0.0, 30.0)}
    p = {"scale_deg": scale}
    if name in bounds:
        shapes = np.linspace(*bounds[name], 51)
        errors = [regress(shape)[0] for shape in shapes]
        index = int(np.argmin(errors))
        left, right = shapes[max(index - 1, 0)], shapes[min(index + 1, len(shapes) - 1)]
        optimum = minimize_scalar(lambda v: regress(v)[0], method="bounded", bounds=(left, right),
                                  options={"xatol": 1e-10})
        possibilities = [float(optimum.x), float(shapes[index])]
        shape = min(possibilities, key=lambda v: regress(v)[0])
        p["coefficients"] = [*regress(shape)[1], shape]
        p["shape_search_limits"] = list(bounds[name])
    else:
        p["coefficients"] = regress()[1]
    if name == "piecewise_linear":
        p["knots_deg"] = knots
    return p


def measures(rows, expected):
    valid = [r for r in rows if r["residual_db"] is not None]
    if not valid:
        return {"n_expected": expected, "n_predicted": 0}
    error = np.array([r["residual_db"] for r in valid])
    actual = np.array([r["observed_db"] for r in valid])
    total = float(np.sum((actual - actual.mean()) ** 2))
    return {"n_expected": expected, "n_predicted": len(valid),
            "r2": 1 - float(np.sum(error**2)) / total if total else None,
            "rmse_db": float(np.sqrt(np.mean(error**2))),
            "mae_db": float(np.mean(abs(error))), "max_abs_db": float(max(abs(error))),
            "mean_residual_db": float(error.mean()), "residual_p05_db": float(np.quantile(error, 0.05)),
            "median_residual_db": float(np.median(error)), "residual_p95_db": float(np.quantile(error, 0.95))}


def audit_angles(training):
    theta = np.array([r["angle_deg"] for r in training])
    loss = np.array([r["value_db"] for r in training])
    if len(theta) < 7 or not np.all(np.diff(theta) > 0) or not np.all(np.isfinite(loss)):
        raise ValueError("A fitted series needs unique, ordered native angles and finite loss values")
    return theta, loss


def compare_segment(segment_id, training, targeted):
    theta, loss = audit_angles(training)
    limits = (float(theta[0]), float(theta[-1]))
    indexes = np.arange(len(theta))
    n_blocks = 5 if len(theta) >= 20 else 3
    tests = [("train", "all", indexes)]
    tests += [("leave_angle_out", f"a{theta[i]:g}", [i]) for i in indexes[1:-1]]
    tests += [("leave_contiguous_block_out", f"block_{i + 1}", test)
              for i, test in enumerate(np.array_split(indexes[1:-1], n_blocks))]
    tests += [("edge_extrapolation_stress", f"a{theta[i]:g}", [i]) for i in (0, len(theta) - 1)]
    metrics, residuals, parameters = [], [], {}
    scores = []
    for name, complexity in MODELS.items():
        params = fit_model(name, theta, loss, limits)
        parameters[name] = params
        dx = np.linspace(*limits, 1201)
        y = [evaluate_model(name, params, float(x)) for x in dx]
        viable = min(y) >= -1e-10
        rows = []
        meta = {"segment_id": segment_id, "model_type": name,
                "complexity": complexity if complexity is not None else len(training),
                "grid_curve_min_db": min(y), "grid_curve_max_db": max(y)}
        for test_name, fold, test in tests:
            keep = indexes if test_name == "train" else np.setdiff1d(indexes, test)
            fitted = params if test_name == "train" else fit_model(name, theta[keep], loss[keep], limits)
            for i in test:
                angle = float(theta[i])
                observed = float(loss[i])
                in_span = theta[keep[0]] <= angle <= theta[keep[-1]]
                predicted = evaluate_model(name, fitted, angle) if in_span or name != "pchip" else None
                rows.append({**meta, "validation": test_name, "fold": fold, "angle_deg": angle,
                             "in_training_span": bool(in_span), "n_train_angles": len(keep),
                             "observed_db": observed, "predicted_db": predicted,
                             "residual_db": predicted - observed if predicted is not None else None,
                             "case_id": training[i]["case_id"], "source": training[i]["source"]})
        for actual in targeted:
            angle = actual["angle_deg"]
            predicted = evaluate_model(name, params, angle)
            rows.append({**meta, "validation": "targeted_neighbor_holdout", "fold": "held_as_group",
                         "angle_deg": angle, "in_training_span": True, "n_train_angles": len(theta),
                         "observed_db": actual["value_db"], "predicted_db": predicted,
                         "residual_db": predicted - actual["value_db"], "case_id": actual["case_id"],
                         "source": actual["source"]})
        stats = {}
        for kind in dict.fromkeys(row["validation"] for row in rows):
            subset = [r for r in rows if r["validation"] == kind]
            stats[kind] = measures(subset, len(subset))
        score = (stats["leave_angle_out"]["rmse_db"] +
                 stats["leave_contiguous_block_out"]["rmse_db"]) / 2
        if viable:
            scores.append((meta["complexity"], score, name))
        metrics.extend({**meta, "validation": kind, **values, "selection_score_db": score,
                        "domain_nonnegative": viable} for kind, values in stats.items())
        residuals.extend(rows)
    best_score = min(score for _, score, _ in scores)
    # The dense FullWAVE series resolves the trend, while its sub-millidecibel
    # fluctuations are below demonstrated grid/port effects. Prefer fewer fit
    # parameters if the CV penalty is at most 5% of the 0.005 dB control screen.
    allowance = (DENSE_FULLWAVE_COMPLEXITY_ALLOWANCE_DB if segment_id.startswith("fw_018_")
                 else 0.10 * best_score)
    _, _, selected = min(entry for entry in scores if entry[1] <= best_score + allowance)
    for row in metrics:
        row["selected"] = row["model_type"] == selected
    for row in residuals:
        row["selected"] = row["model_type"] == selected
    return selected, parameters, metrics, residuals


def mesh_validation(native):
    """Test mesh transfer against holdout angles, targeting the finite 0.10 µm grid."""
    native_fw = {(r["angle_deg"], r["grid_um"], r["mode_scope"]): r for r in native
                 if r["solver"] == "FullWAVE" and r["use"] == "fit_native"}
    scopes = sorted({key[2] for key in native_fw})
    rows, summary = [], []
    for scope in scopes:
        angles = {key[0] for key in native_fw if key[2] == scope and key[1] == 0.10}
        for grid in (0.12, 0.15, 0.18, 0.24):
            paired = [a for a in sorted(angles) if (a, grid, scope) in native_fw]
            fitting = np.array([a for a in paired if a in CANONICAL_ANGLES])
            testing = [a for a in paired if a not in CANONICAL_ANGLES]
            if len(fitting) != 4:
                raise ValueError("Expected all four P0 mesh transfer anchors")

            def values(a):
                return (native_fw[a, grid, scope]["value_db"], native_fw[a, 0.10, scope]["value_db"])

            coarse, fine = np.array([values(a) for a in fitting]).T
            bias = float(np.mean(coarse - fine))
            ratio = float(np.dot(coarse, fine) / np.dot(coarse, coarse))
            design = np.column_stack((np.ones(len(fitting)), 1 / np.sin(np.deg2rad(fitting)) - 1))
            b, a = (float(v) for v in np.linalg.lstsq(design, coarse - fine, rcond=None)[0])
            for method in ("uncorrected", "constant_bias", "proportional", "inverse_sine_bias"):
                subset = []
                for angle in [*fitting, *testing]:
                    raw, target = values(angle)
                    feature = float(1 / np.sin(np.deg2rad(angle)) - 1)
                    predictions = {"uncorrected": raw, "constant_bias": raw - bias,
                                   "proportional": raw * ratio, "inverse_sine_bias": raw - (b + a * feature)}
                    pred = predictions[method]
                    row = {"mode_scope": scope, "coarse_grid_um": grid, "target_grid_um": 0.10,
                           "method": method, "partition": "fit_P0" if angle in CANONICAL_ANGLES else "holdout_P1",
                           "angle_deg": float(angle), "coarse_native_db": raw, "observed_db": target,
                           "predicted_db": pred, "residual_db": pred - target,
                           "coarse_case_id": native_fw[angle, grid, scope]["case_id"],
                           "target_case_id": native_fw[angle, 0.10, scope]["case_id"],
                           "bias_db": bias if method == "constant_bias" else b if method == "inverse_sine_bias" else None,
                           "csc_coefficient_db": a if method == "inverse_sine_bias" else None,
                           "ratio": ratio if method == "proportional" else None}
                    rows.append(row)
                    if angle not in CANONICAL_ANGLES:
                        subset.append(row)
                stats = measures(subset, len(testing))
                passes = bool(len(testing) >= 3 and method != "uncorrected"
                              and stats["max_abs_db"] <= MESH_REVIEW_LIMIT_DB
                              and all(abs(r["residual_db"]) < abs(r["coarse_native_db"] - r["observed_db"])
                                      for r in subset))
                summary.append({"mode_scope": scope, "coarse_grid_um": grid, "target_grid_um": 0.10,
                                "method": method, "heldout_angle_min_deg": min(testing) if testing else None,
                                "heldout_angle_max_deg": max(testing) if testing else None,
                                **stats, "passes_local_error_screen": passes,
                                "published_to_engineering": False})
    return rows, summary


def process(repo, output, git_snapshots, p1_file, pinned_input_manifest=None):
    output.mkdir(parents=True, exist_ok=True)
    pins = json.loads(pinned_input_manifest.read_text(encoding="utf-8"))["inputs"] if pinned_input_manifest else None
    sources, input_manifest = read_sources(repo, p1_file, git_snapshots, pins)
    if pins:
        for name, recorded in pins.items():
            if input_manifest[name]["source_sha256"] != recorded["source_sha256"]:
                raise ValueError(f"Input digest disagrees with pinned manifest: {name}")
    native, xt = extract(sources, input_manifest)
    sensitivity = sensitivity_rows(native, sources)
    mesh_rows, mesh_metrics = mesh_validation(native)
    segments, predictions, candidates, metrics, residuals, training_all = [], [], [], [], [], []
    all_parameters = {}
    for key, (solver, series, grid, scopes, primary) in SERIES.items():
        for scope in scopes:
            segment_id = f"{key}_{scope}"
            rows = [r for r in native if r["series"] == series and r["mode_scope"] == scope]
            training = sorted((r for r in rows if r["use"] == TRAINING_USE), key=lambda r: r["angle_deg"])
            training_all.extend({"segment_id": segment_id, **row} for row in training)
            targeted = [r for r in rows if r["use"] == "targeted_holdout"]
            selected, parameters, segment_metrics, segment_residuals = compare_segment(segment_id, training, targeted)
            all_parameters[segment_id] = parameters
            metrics.extend(segment_metrics)
            residuals.extend(segment_residuals)
            lo, hi = training[0]["angle_deg"], training[-1]["angle_deg"]
            evidence = [r for r in sensitivity if r["solver"] == solver and r["mode_scope"] == scope
                        and r["grid_um"] == grid and lo <= r["angle_deg"] <= hi]
            components = {
                control: max(r["abs_change_db"] for r in evidence if r["control"] == control)
                for control in sorted({r["control"] for r in evidence})
            }
            span = max(components.values(), default=None)
            segment = {"segment_id": segment_id, "solver": solver, "mode_scope": scope,
                       "geometry_type": "straight_crossing", "grid_um": grid,
                       "step_um": 0.35 if solver == "BeamPROP" else None,
                       "angle_min_deg": lo, "angle_max_deg": hi, "model_type": selected,
                       "parameters": parameters[selected], "numerical_sensitivity_db": span,
                       "numerical_sensitivity_components_db": components, "status": "candidate",
                       "primary_in_solver": primary, "n_training_angles": len(training),
                       "cv_summary": {r["validation"]: {k: r.get(k) for k in
                                      ("n_predicted", "r2", "rmse_db", "mae_db", "max_abs_db")}
                                      for r in segment_metrics if r["selected"]},
                       "source": sorted({r["source"] for r in training}),
                       "source_sha256": sorted({r["source_sha256"] for r in training})}
            segments.append(segment)
            plotted = sorted(set(np.arange(lo, hi + 0.01, 0.25)) | {r["angle_deg"] for r in training + targeted})
            for name, params in parameters.items():
                for degrees in plotted:
                    angle = float(degrees)
                    prediction = evaluate_model(name, params, angle)
                    if not isfinite(prediction):
                        raise ValueError(f"Non-finite curve prediction at {angle}")
                    row = {"segment_id": segment_id, "solver": solver, "mode_scope": scope, "grid_um": grid,
                           "angle_deg": angle, "predicted_db": prediction, "model_type": name,
                           "status": "candidate" if name == selected else "comparison",
                           "numerical_sensitivity_db": span, "data_kind": "model_prediction",
                           "primary_in_solver": primary}
                    candidates.append(row)
                    if name == selected:
                        predictions.append(row)

    spec = {"schema_version": "1.0", "units": {"angle": "degree", "loss": "dB"},
            "wavelength_nm": 1310, "core_width_um": 7, "core_height_um": 7,
            "core_index": 1.5065, "cladding_index": 1.5000,
            "launch": "fundamental", "status": "candidate",
            "continuous_5_to_90_solver_independent": False,
            "mesh_transfer_published": False, "directional_crosstalk": "exact_angle_configuration_lookup",
            "numerical_sensitivity_interpretation": "maximum observed control change; incomplete coverage; not a bound",
            "segments": segments}
    write_json(output / "engineering_model.json", spec)
    write_json(output / "model_parameters.json", all_parameters)
    tables = {
        "native_observations.csv": native, "native_training.csv": training_all,
        "xt_lookup.csv": xt, "numerical_sensitivity.csv": sensitivity,
        "engineering_predictions.csv": predictions, "model_candidate_predictions.csv": candidates,
        "model_residuals.csv": residuals, "model_metrics.csv": metrics,
        "mesh_correction_validation.csv": mesh_rows, "mesh_correction_metrics.csv": mesh_metrics,
        "cross_solver_overlap.csv": sources["cross_solver"],
    }
    for name, rows in tables.items():
        write_csv(output / name, rows)
    generated = [*tables, "engineering_model.json", "model_parameters.json"]
    write_json(output / "input_manifest.json", {
        "inputs": input_manifest, "python": sys.version.split()[0], "numpy": np.__version__,
        "scipy": scipy_version, "sha256": {f: sha256((output / f).read_bytes()).hexdigest() for f in generated}})
    return segments


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[2])
    parser.add_argument("--output", type=Path, default=HERE)
    parser.add_argument("--git-snapshots", action="store_true", help="Read the dedicated experimental refs")
    parser.add_argument("--p1-file", type=Path, help="Override the canonical P1 center-port extract with a newer audit")
    parser.add_argument("--pinned-input-manifest", type=Path, help="Reproduce documented source revisions and hashes")
    args = parser.parse_args()
    for segment in process(args.repo.resolve(), args.output.resolve(), args.git_snapshots, args.p1_file,
                           args.pinned_input_manifest):
        print(segment["segment_id"], segment["model_type"], segment["n_training_angles"],
              f"{segment['angle_min_deg']:g}-{segment['angle_max_deg']:g} deg")


if __name__ == "__main__":
    main()

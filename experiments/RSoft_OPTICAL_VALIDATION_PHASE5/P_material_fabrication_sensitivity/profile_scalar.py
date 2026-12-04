"""Phase 5 P4 straight-core scalar profile screening. No native solver calls."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import time

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import psutil
import scipy
from scipy.sparse import diags, kronsum
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
L_PATH = HERE.parent / "L_interlayer_proximity" / "fem" / "scalar" / "scalar_cases.csv"
LAMBDA = 1.31
NCLAD = 1.5
DELTA = 0.0065
K0 = 2.0 * math.pi / LAMBDA
BOUNDARY = 20.0
SUBCELLS = 8
TOP_MODES = 6
PROFILES = {
    "square_step": "Delta_n inside |x|, |y| <= 3.5 um",
    "square_cosine_graded": "Delta_n*cos^2(pi*x/7)*cos^2(pi*y/7) inside same support",
    "ellipse_step": "Delta_n inside (x/3.5)^2 + (y/2.75)^2 <= 1",
    "square_linear_asymmetric": "Delta_n*(0.75+0.25*x/3.5) inside same square support",
}
ANALYTIC_MOMENTS = (
    (49.0, 49.0),
    (49.0 / 4, 49.0 * 9 / 64),
    (math.pi * 3.5 * 2.75,) * 2,
    (49.0 * 0.75, 49.0 * (0.75 ** 2 + 0.25 ** 2 / 3)),
)
CONFIGS = (("coarse", 0.4, BOUNDARY), ("mid", 0.3125, BOUNDARY),
           ("fine", 0.25, BOUNDARY), ("wide", 0.25, 25.0), ("wider", 0.25, 30.0))
REFERENCE = "wider"
EFFECT_FLOORS = {"neff": 1e-5, "mfd_x_um": 0.05, "mfd_y_um": 0.05,
                 "centroid_x_um": 0.05}
ANALYTIC_INTEGRAL = {
    name: 2 * NCLAD * DELTA * f1 + DELTA ** 2 * f2
    for name, (f1, f2) in zip(PROFILES, ANALYTIC_MOMENTS)
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(name, records):
    target = HERE / name
    partial = target.with_suffix(".csv.tmp")
    with partial.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    partial.replace(target)


def sample_material(profile, axis, step):
    if profile == "ellipse_step":
        support = np.zeros((len(axis), len(axis)))
        offsets = step * ((np.arange(SUBCELLS) + 0.5) / SUBCELLS - 0.5)
        for dy in offsets:
            for dx in offsets:
                x = axis[None, :] + dx
                y = axis[:, None] + dy
                support += (x / 3.5) ** 2 + (y / 2.75) ** 2 <= 1
        support /= SUBCELLS ** 2
        return DELTA * (2 * NCLAD + DELTA) * support, support

    a = np.clip(axis - step / 2, -3.5, 3.5)
    b = np.clip(axis + step / 2, -3.5, 3.5)
    plain = (b - a) / step
    support = np.outer(plain, plain)
    if profile == "square_step":
        first = second = support
    elif profile == "square_cosine_graded":
        k = math.pi / 7
        sinusoid = (np.sin(2 * k * b) - np.sin(2 * k * a)) / (4 * k)
        fine_sinusoid = (np.sin(4 * k * b) - np.sin(4 * k * a)) / (32 * k)
        cos2 = 0.5 * plain + sinusoid / step
        cos4 = 0.375 * plain + (sinusoid + fine_sinusoid) / step
        first, second = np.outer(cos2, cos2), np.outer(cos4, cos4)
    elif profile == "square_linear_asymmetric":
        slope = 0.25 / 3.5
        first_x = 0.75 * plain + slope * (b ** 2 - a ** 2) / (2 * step)
        second_x = (0.75 ** 2 * plain + 0.75 * slope * (b ** 2 - a ** 2) / step
                    + slope ** 2 * (b ** 3 - a ** 3) / (3 * step))
        first, second = np.outer(plain, first_x), np.outer(plain, second_x)
    else:
        raise ValueError(profile)
    return 2 * NCLAD * DELTA * first + DELTA ** 2 * second, support


def solve(profile, tag, grid, window, process):
    started = time.perf_counter()
    system_cpu_before = psutil.cpu_percent()
    available_start = psutil.virtual_memory().available
    size = round(2 * window / grid)
    axis = (np.arange(1, size) * grid) - window
    contrast, support = sample_material(profile, axis, grid)
    potential = K0 ** 2 * contrast
    second_deriv = diags((1.0, -2.0, 1.0), (-1, 0, 1),
                         shape=(len(axis), len(axis)), format="csc") / grid ** 2
    operator = kronsum(second_deriv, second_deriv, format="csc") + diags(
        potential.ravel(), format="csc")
    analytic_ceiling = K0 ** 2 * ((NCLAD + DELTA) ** 2 - NCLAD ** 2)
    q, vectors = eigsh(operator, k=TOP_MODES, sigma=analytic_ceiling + 0.15,
                       which="LM", v0=np.random.default_rng(483).normal(size=potential.size),
                       tol=1e-11)
    rows = []
    for rank, j in enumerate(np.argsort(q)[::-1]):
        value = float(q[j])
        u = vectors[:, j].reshape(contrast.shape) / grid
        intensity = u ** 2
        weight = intensity * grid ** 2
        mx = float(np.sum(weight * axis[None, :]))
        my = float(np.sum(weight * axis[:, None]))
        sx = float(np.sqrt(np.sum(weight * (axis[None, :] - mx) ** 2)))
        sy = float(np.sqrt(np.sum(weight * (axis[:, None] - my) ** 2)))
        padded = np.pad(u, 1)
        applied = (padded[:-2, 1:-1] + padded[2:, 1:-1] + padded[1:-1, :-2]
                   + padded[1:-1, 2:] - 4 * u) / grid ** 2 + potential * u
        residual = float(np.linalg.norm(applied - value * u) * grid)
        energy = float(np.sum(u * applied) * grid ** 2)
        rows.append({
            "profile": profile, "configuration": tag, "grid_um": grid,
            "half_window_um": window, "interior_nodes_per_axis": len(axis),
            "material_cell_average": "ellipse_midpoint_8x8" if profile == "ellipse_step" else "analytic",
            "mode_index_descending_q": rank,
            "q_um_inv2": value, "neff": math.sqrt(NCLAD ** 2 + value / K0 ** 2),
            "mfd_x_um": 4 * sx, "mfd_y_um": 4 * sy, "centroid_x_um": mx,
            "centroid_y_um": my, "sampled_support_scalar_power": float(np.sum(weight * support)),
            "unit_l2_residual": abs(float(np.sum(weight)) - 1),
            "independent_stencil_residual_um_inv2": residual,
            "independent_rayleigh_abs_difference_um_inv2": abs(energy - value),
            "index_squared_contrast_integral_um2": float(np.sum(contrast) * grid ** 2),
            "analytic_index_squared_contrast_integral_um2": ANALYTIC_INTEGRAL[profile],
        })
    finished = time.perf_counter()
    monitoring = {
        "profile": profile, "configuration": tag, "process_id": process.pid,
        "elapsed_s": finished - started,
        "sampled_host_cpu_before_percent": system_cpu_before,
        "sampled_host_cpu_over_case_percent": psutil.cpu_percent(),
        "sampled_memory_available_before_bytes": available_start,
        "sampled_memory_available_after_bytes": psutil.virtual_memory().available,
        "process_working_set_at_end_bytes": process.memory_info().rss,
        "process_peak_working_set_to_date_bytes": process.memory_info().peak_wset,
    }
    return rows, monitoring


def summarize(rows):
    table = {(r["profile"], r["configuration"], r["mode_index_descending_q"]): r
             for r in rows}
    result = []
    for profile in PROFILES:
        for metric, floor in EFFECT_FLOORS.items():
            reference = table[("square_step", REFERENCE, 0)][metric]
            principal = table[(profile, REFERENCE, 0)][metric]
            prof_values = [table[(profile, c[0], 0)][metric] for c in CONFIGS]
            main_values = [table[("square_step", c[0], 0)][metric] for c in CONFIGS]
            differences = np.subtract(prof_values, main_values)
            numerical_span = float(np.ptp(differences))
            threshold = max(floor, 2 * numerical_span)
            if profile == "square_step":
                outcome = "reference"
            elif np.min(differences) > threshold or np.max(differences) < -threshold:
                outcome = "resolved_in_scalar_profile_screen"
            else:
                outcome = "below_screening_threshold"
            result.append({
                "profile": profile, "metric": metric, "reference_grid_window": REFERENCE,
                "reference_step": reference, "alternative": principal,
                "delta_vs_reference": principal - reference, "delta_min": float(np.min(differences)),
                "delta_max": float(np.max(differences)), "observed_paired_numerical_span": numerical_span,
                "engineering_screening_floor": floor, "significance_threshold": threshold,
                "screening_outcome": outcome,
                "integral_relative_to_nominal": ANALYTIC_INTEGRAL[profile] / ANALYTIC_INTEGRAL["square_step"],
            })
    return table, result


def main():
    process = psutil.Process()
    if psutil.virtual_memory().available < 2 * 1024 ** 3:
        raise MemoryError("Available memory fell below 2 GiB before P4 started")
    records, resources = [], []
    for profile in PROFILES:
        for tag, grid, window in CONFIGS:
            if psutil.virtual_memory().available < 2 * 1024 ** 3:
                raise MemoryError("Available memory fell below 2 GiB during P4")
            modes, sample = solve(profile, tag, grid, window, process)
            records.extend(modes)
            resources.append(sample)
            write_csv("profile_raw_modes.csv", records)
            write_csv("profile_resource_samples.csv", resources)
    table, summary = summarize(records)
    write_csv("profile_summary.csv", summary)

    max_residual = max(r["independent_stencil_residual_um_inv2"] for r in records)
    max_rayleigh = max(r["independent_rayleigh_abs_difference_um_inv2"] for r in records)
    max_norm = max(r["unit_l2_residual"] for r in records)
    max_quadrature = max(abs(r["index_squared_contrast_integral_um2"]
                             / r["analytic_index_squared_contrast_integral_um2"] - 1)
                         for r in records)
    if max_residual > 1e-8 or max_rayleigh > 1e-9 or max_norm > 1e-10 or max_quadrature > 0.003:
        raise ValueError("P4 numerical closure exceeded its declared validation thresholds")

    with L_PATH.open(encoding="utf-8-sig", newline="") as handle:
        l_ref = next(float(row["neff"]) for row in csv.DictReader(handle)
                     if row["case"] == "g0.25_p24" and row["axis"] == "y" and row["d_um"] == "50")
    scalar = table[("square_step", REFERENCE, 0)]["neff"]
    if abs(l_ref - scalar) > 3e-5:
        raise ValueError("Nominal anchor exceeded the declared scalar/FemSIM discrepancy gate")
    q_cladding_screen = 3e-4
    guided_counts = {}
    for profile in PROFILES:
        cases = [tuple(table[(profile, c[0], i)]["q_um_inv2"] for i in range(TOP_MODES))
                 for c in CONFIGS]
        if not all(case[-1] < 0 for case in cases):
            raise ValueError("Computed eigenspectrum does not bracket the cladding cutoff")
        guided_counts[profile] = {
            "per_configuration": {c[0]: sum(q > q_cladding_screen for q in case)
                                  for c, case in zip(CONFIGS, cases)},
            "near_cutoff_modes": {c[0]: sum(abs(q) <= q_cladding_screen for q in case)
                                  for c, case in zip(CONFIGS, cases)},
        }
    evidence = {
        "status": "verified_scalar_engineering_comparison",
        "evidence_grade": "B_scoped_scalar_comparison",
        "nominal_model": {"lambda_um": LAMBDA, "n_cladding": NCLAD, "peak_delta_n": DELTA,
                          "support_um": [7, 7], "profile": "square_step"},
        "profiles": PROFILES,
        "profile_parameters_are": "hypothetical; fixed peak contrast, integrated material loading varies",
        "operator": "scalar 2D five-point Helmholtz, q=beta^2-k0^2*nclad^2",
        "boundary": "zero Dirichlet at square transverse window",
        "longitudinal_step": None,
        "pml": None,
        "launch_and_output": "straight real transverse eigenmodes; no ports or powered propagation",
        "reported_mode_count": "resolved scalar spatial modes in the tested window; vector polarization multiplicity absent",
        "q_cutoff_screen_um_inv2": q_cladding_screen,
        "guided_counts": guided_counts,
        "mfd": "four times intensity standard deviation after centroid removal, axis-specific",
        "integral": "integral of n^2-nclad^2; exact via moments of normalized Delta_n profile",
        "confined_power": "scalar L2 fraction weighted by geometric support indicator",
        "max_abs_stencil_residual_um_inv2": max_residual,
        "max_abs_rayleigh_difference_um_inv2": max_rayleigh,
        "max_unit_normalization_error": max_norm,
        "maximum_material_quadrature_relative_deviation": max_quadrature,
        "material_quadrature": "cell-exact for square support; 8x8 subcell midpoint for ellipse",
        "nominal_independent_L_FemSIM_Ey_neff": l_ref,
        "nominal_scalar_neff": scalar,
        "nominal_neff_scalar_minus_native": scalar - l_ref,
        "cases": len(resources),
        "raw_eigenmodes": len(records),
        "single_process_with_one_blas_thread": True,
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "v2_admissions": 0,
        "source_sha256": {str(L_PATH.relative_to(HERE.parent)): digest(L_PATH)},
        "output_sha256": {n: digest(HERE / n) for n in (
            "profile_raw_modes.csv", "profile_summary.csv", "profile_resource_samples.csv")},
    }
    path = HERE / "profile_verification.json"
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
    temp.replace(path)
    print(json.dumps({"guided_counts": guided_counts, "nominal_neff": scalar,
                      "residual": max_residual, "material_quadrature": max_quadrature}))


if __name__ == "__main__":
    main()

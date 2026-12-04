"""Compare Task J native scalar monitor data with output-field modal projections."""
import argparse
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path

# Use a single analysis thread while native solvers are running.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parent
ORIGINAL = ROOT.parents[3] / "\u4eff\u771f" / "RSoft_OPTICAL_VALIDATION_1024"
MEMBERS = ("real_cross", "real_isolated", "straight_cross", "straight_isolated")
TRAVERSALS = ("A_forward", "A_reverse", "B_sign_flip")
METRICS = ("A_fund", "A_three_scalar_templates")


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def field(path):
    """Read the native x-major field layout used by the Task B consistency check."""
    with path.open(encoding="ascii") as stream:
        stream.readline()
        stream.readline()
        nx, xmin, xmax, z, kind, *_ = stream.readline().split()
        ny, ymin, ymax, *_ = stream.readline().split()
        nx, ny = int(nx), int(ny)
        x = np.linspace(float(xmin), float(xmax), nx)
        y = np.linspace(float(ymin), float(ymax), ny)
        values = np.loadtxt(stream).reshape(nx, ny, -1).transpose(1, 0, 2)
    if kind == "OUTPUT_AMP_PHASE_3D":
        f = values[..., 0] * np.exp(1j * np.deg2rad(values[..., 1]))
    elif kind == "OUTPUT_REAL_IMAG_3D":
        f = values[..., 0] + 1j * values[..., 1]
    elif kind == "OUTPUT_REAL_3D":
        f = values[..., 0]
    else:
        raise ValueError(f"Unsupported field encoding {kind}")
    if not np.isfinite(f).all():
        raise ValueError(f"Non-finite samples in {path.name}")
    return x, y, float(z), f


def scalar_integral(a, delta):
    return float(np.vdot(a, a).real * delta)


@lru_cache
def bent_fundamental(native_radius):
    folder = ORIGINAL / "03_bending_loss" / f"fund_r{native_radius}_g0.35_p42_pml12"
    status, = folder.glob("*/success.json")
    info = read(status)
    run = status.parent / info["attempt"]
    probe_paths = ["out.nef", *(f"out_{p}.m{i:02d}" for i in (2, 3) for p in ("ey", "ex"))]
    hashes = {name: sha(run / name) for name in probe_paths}
    if any(h != info["output_sha256"][name] for name, h in hashes.items()):
        raise ValueError("Original bent FemSIM hashes did not match the solver manifest")
    neff = np.loadtxt(run / "out.nef", ndmin=2)
    records = []
    for num in (2, 3):
        x, y, _, ey = field(run / f"out_ey.m{num:02d}")
        _, _, _, ex = field(run / f"out_ex.m{num:02d}")
        delta = (x[1] - x[0]) * (y[1] - y[0])
        ey_power = scalar_integral(ey, delta)
        records.append((ey_power/(ey_power + scalar_integral(ex, delta)), num, x, y, ey, ey_power))
    fraction, num, x, y, f, power = max(records, key=lambda row: row[0])
    f = f / math.sqrt(power)
    centroid = float((abs(f)**2).sum(axis=0) @ x / (abs(f)**2).sum())
    n, ni = neff[num, 1:]
    if np.sign(centroid) != np.sign(native_radius) or ni > 1e-9 or fraction < .99:
        raise ValueError("Archived curved fundamental failed shape, leakage, or polarization check")
    details = {"original_run": run.relative_to(ORIGINAL).as_posix(), "manifest_sha256": sha(status),
               "sha256": hashes, "simulated_bend_radius_um": native_radius, "mode_index": num,
               "neff_real_imag": [float(n), float(ni)], "Ey_fraction_of_Ex_Ey": fraction,
               "Ey_intensity_centroid_x_um": centroid}
    return (x, y, f, float(n)), details


def arm_at_z(shape, distance):
    angle0 = math.radians(shape["center_theta_deg"])
    k = shape["kappa_um_inv"]
    angle = math.asin(math.sin(angle0) + distance*k)
    return distance*math.tan((angle + angle0)/2), angle


def template(x, y, center, theta, shape, wavelength, order, phase_sign):
    bx, by, basis, neff = shape
    offset = x - center
    xn = offset*math.cos(theta)
    interpolator = RectBivariateSpline(by, bx, basis.real, kx=order, ky=order)
    profile = interpolator(y, xn).astype(complex)
    if np.iscomplexobj(basis):
        profile += 1j*RectBivariateSpline(by, bx, basis.imag, kx=order, ky=order)(y, xn)
    profile *= (y[:, None] >= by[0]) & (y[:, None] <= by[-1])
    profile *= (xn[None, :] >= bx[0]) & (xn[None, :] <= bx[-1])
    profile *= np.exp(1j*phase_sign*(2*np.pi/wavelength)*neff*math.sin(theta)*offset)
    return profile.ravel()


def project(x, y, e, arms, profiles, wavelength, delta, incident, field_scale, order, phase_sign):
    columns = [template(x, y, center, theta, profile, wavelength, order, phase_sign)
               for (center, theta), group in zip(arms.values(), profiles.values(), strict=True)
               for profile in group]
    a = np.column_stack(columns)
    coeffs, _, rank, singular_values = np.linalg.lstsq(a, e, rcond=None)
    if rank < a.shape[1]:
        raise ValueError(f"Rank-deficient projection ({rank} / {a.shape[1]})")
    gram = (a.conj().T @ a) * delta
    axial_norms = np.sqrt(gram.diagonal().real)
    norm_gram = gram / np.outer(axial_norms, axial_norms)
    off_diag = norm_gram - np.eye(len(columns))
    reconstructed = a @ coeffs
    total = scalar_integral(e, delta)
    row = {"fit_scalar_window_fraction": scalar_integral(reconstructed, delta)/total,
           "residual_scalar_window_fraction": scalar_integral(e-reconstructed, delta)/total,
           "condition_unit_axial_gram": float(np.linalg.cond(norm_gram)),
           "condition_design": float(singular_values[0]/singular_values[-1]),
           "max_abs_unit_axial_gram_off_diagonal": float(np.abs(off_diag).max()),
           "arms": {}}
    for i, (arm, (_, theta)) in enumerate(arms.items()):
        start, end = 3*i, 3*(i+1)
        arm_coeffs = coeffs[start:end]
        raw = abs(arm_coeffs)**2
        projection = a[:, start:end] @ arm_coeffs
        coherent_axial = scalar_integral(projection, delta)/incident
        unit_axial_individual = abs(a[:, start:end].conj().T @ e)**2 * delta**2 / axial_norms[start:end]**2
        row["arms"][arm] = {
            "coeff_re_im_in_native_basis_gauge": [[float(v.real), float(v.imag)] for v in arm_coeffs],
            "abs_coeff_sq_native_field_units": raw.tolist(),
            "abs_coeff_sq_per_launch_window_power": (raw/incident).tolist(),
            "abs_coeff_sq_window_calibrated_per_launch": (raw/(incident*field_scale)).tolist(),
            "coherent_reconstruction_axial_integral_per_launch": coherent_axial,
            "coherent_reconstruction_scalar_cos_adjusted_per_launch": coherent_axial * math.cos(theta),
            "coherent_reconstruction_scalar_cos_adjusted_window_calibrated_per_launch":
                coherent_axial * math.cos(theta) / field_scale,
            "one_at_a_time_unit_axial_overlap_sq_per_launch": (unit_axial_individual/incident).tolist(),
            "coefficient_square_sum_per_launch": float(raw.sum()/incident),
            "coefficient_square_sum_window_calibrated_per_launch": float(raw.sum()/(incident*field_scale)),
            "template_axial_integral": (axial_norms[start:end]**2).tolist(),
            "max_within_arm_gram_off_diagonal": float(np.abs(off_diag[start:end, start:end]).max()),
        }
    if len(arms) == 2:
        row["max_between_arm_gram_off_diagonal"] = float(np.abs(off_diag[:3, 3:]).max())
    return row


def last_monitor(path):
    with path.open(encoding="ascii") as stream:
        header = [stream.readline().split(":", 1)[1].split() for _ in range(5)]
        data = np.loadtxt(stream, ndmin=2)
    if (data.shape[1] != 8 or len(data) < 5 or not np.isfinite(data).all()
            or not np.all(np.diff(data[:, 0]) > 0)):
        raise ValueError("Invalid native power trace")
    if header[1] != ["1", "0", "1", "1", "2", "2", "2"]:
        raise ValueError("Unexpected native monitor pathway order")
    return header, data[[0, -2, -1]]


def check(folder, neff):
    result = read(folder / "result.json")
    names = ["case.json", "out.mon", "out.fld", *(f"basis{i}.dat" for i in range(3))]
    hashes = {name: sha(folder / name) for name in names}
    if any(h != result["checksums"][name] for name, h in hashes.items()):
        raise ValueError("Case output differs from finalized native output hashes")
    c = read(folder / "case.json")
    header, trace = last_monitor(folder / "out.mon")
    x, y, z, f = field(folder / "out.fld")
    delta = (x[1] - x[0])*(y[1] - y[0])
    launch = float(trace[0, 2])
    last = trace[-1]
    if launch <= 0 or last[2] <= 0:
        raise ValueError("Invalid native incident or final integrated power")
    if abs(z - c["window_z_um"][1]) > c["step_um"] + 0.01:
        raise ValueError("Native field slice is outside the end-port solver-step tolerance")
    if not result["success"]:
        path = folder / "validation_recheck.json"
        revisit = read(path) if path.is_file() else {}
        if not (revisit.get("success") and revisit.get("trace_sha256") == hashes["out.mon"]
                and revisit.get("previous_result_sha256") == sha(folder / "result.json")):
            raise ValueError("Native result is awaiting a monitor-sampling validation recheck")
    straight = []
    for i, n in enumerate(neff):
        bx, by, _, b = field(folder / f"basis{i}.dat")
        straight.append((bx, by, b, n))
    arms = {label: arm_at_z(c["shape"][num], z - c["crossing_z_um"])
            for label, num in (("A", "1"), ("B", "2")) if label == "A" or c["kind"].endswith("cross")}
    profiles = {label: straight for label in arms}
    curved_profiles, curved_source = {}, {}
    for label, num in (("A", "1"), ("B", "2")):
        if label not in arms:
            continue
        k = c["shape"][num]["kappa_um_inv"]
        if k and math.isclose(abs(k), 1/15000, rel_tol=1e-6):
            profile, source = bent_fundamental(-15000 if k > 0 else 15000)
            curved_profiles[label] = [profile, *straight[1:]]
            curved_source[label] = source
        elif not k:
            curved_profiles[label] = straight
    variants = {"straight_cubic": (profiles, 3, 1), "straight_linear": (profiles, 1, 1),
                "straight_untilted_phase": (profiles, 3, 0)}
    if len(curved_profiles) == len(arms):
        variants["bent_fundamental_cubic"] = (curved_profiles, 3, 1)
    field_norm = scalar_integral(f, delta)
    field_scale = field_norm/float(last[2])
    return {"event_id": c["event_id"], "scheme": c["scheme"], "kind": c["kind"],
            "launch_mode": c["launch_mode"], "variant": c["variant"], "traversal": c["traversal"],
            "path": folder.relative_to(ROOT).as_posix(), "input_key": c["key"], "sha256": hashes,
            "source_solver_result_sha256": sha(folder / "result.json"),
            "monitor_recheck_sha256": sha(folder / "validation_recheck.json")
            if not result["success"] else None,
            "expected_final_z_um": c["window_z_um"][1], "field_z_um": z,
            "monitor_z_um": float(last[0]), "field_minus_last_monitor_z_um": float(z - last[0]),
            "grid_shape_xy": [len(x), len(y)], "grid_cell_area_um2": float(delta),
            "field_scalar_window_integral": field_norm,
            "field_scalar_window_per_launch": field_norm/launch,
            "field_to_monitor_window_ratio": field_scale,
            "monitor_header": header, "monitor_trace_columns": "z A0 total A1 A2 B0 B1 B2",
            "monitor_entry_penultimate_final": trace.tolist(), "launch_total_linear": launch,
            "monitor_end_A_fund_and_A_three_template_per_launch":
                [float(last[1]/launch), float(last[[1, 3, 4]].sum()/launch)],
            "monitor_A_delta_last_step_fund_and_three_template_per_launch":
                [float((last[1]-trace[-2, 1])/launch),
                 float((last[[1, 3, 4]]-trace[-2, [1, 3, 4]]).sum()/launch)],
            "field_arm_center_x_um_and_theta_deg":
                {k: [v[0], math.degrees(v[1])] for k, v in arms.items()},
            "bent_fundamental_source": curved_source,
            "fits": {name: project(x, y, f.ravel(), arms, model, c["wavelength_um"],
                                   delta, launch, field_scale, order, phase_sign)
                     for name, (model, order, phase_sign) in variants.items()}}


def db(numerator, denominator):
    return -10*math.log10(numerator/denominator)


def contrasts(members, method):
    throughput = []
    for name in MEMBERS:
        row = members[name]
        if method == "native_monitor":
            throughput.append(row["monitor_end_A_fund_and_A_three_template_per_launch"])
        else:
            a = row["fits"][method]["arms"]["A"]
            throughput.append([a["abs_coeff_sq_per_launch_window_power"][0],
                               a["coefficient_square_sum_per_launch"],
                               a["coherent_reconstruction_scalar_cos_adjusted_per_launch"]])
    result = {}
    metrics = METRICS if method == "native_monitor" else (*METRICS, "A_coherent_scalar_subspace")
    for metric, (rc, ri, sc, si) in zip(metrics, zip(*throughput), strict=True):
        native_index = 0 if metric == "A_fund" else 1
        native_throughput = [members[name]["monitor_end_A_fund_and_A_three_template_per_launch"][native_index]
                             for name in MEMBERS]
        if min(native_throughput) <= .01 or min(rc, ri, sc, si) <= 0:
            result[metric] = {"raw_real_vs_straight_cross_db": None, "isolated_real_vs_straight_db": None,
                              "real_cross_relative_db": None, "straight_cross_relative_db": None,
                              "crossing_excess_db": None, "grade": "D",
                              "reason": "Near-zero through-mode reference. Raw linear projections retained."}
            continue
        real = db(rc, ri)
        straight = db(sc, si)
        result[metric] = {"raw_real_vs_straight_cross_db": db(rc, sc),
                          "isolated_real_vs_straight_db": db(ri, si),
                          "real_cross_relative_db": real, "straight_cross_relative_db": straight,
                          "crossing_excess_db": real - straight}
    return result


def cache_matches(folder, prior):
    if sha(folder / "result.json") != prior["source_solver_result_sha256"]:
        return False
    if any(sha(folder / name) != h for name, h in prior["sha256"].items()):
        return False
    if prior["monitor_recheck_sha256"] and sha(folder / "validation_recheck.json") != prior["monitor_recheck_sha256"]:
        return False
    for archived in prior["bent_fundamental_source"].values():
        _, current = bent_fundamental(archived["simulated_bend_radius_um"])
        if current != archived:
            return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--event", type=int, default=581)
    parser.add_argument("--variant", action="append", default=[])
    parser.add_argument("--all-events", action="store_true")
    args = parser.parse_args()
    neff_path = ORIGINAL / "01_mode_analysis/weak_guidance_basis.json"
    neff = read(neff_path)["neff"]
    if len(neff) != 3:
        raise ValueError("Expected three archived same-polarization scalar reference templates")
    summary = read(ROOT / "native_queue_summary.json")
    neff_hash, script_hash = sha(neff_path), sha(Path(__file__))
    target = ROOT / "field_checks_j.json"
    prior = read(target) if target.is_file() else {}
    cache = {row["path"]: row for row in prior.get("cases", {}).values()} if (
        prior.get("source_script_sha256") == script_hash and prior.get("neff_original_source_sha256") == neff_hash
    ) else {}
    checks, unavailable, family = {}, {}, {}
    by_path = {}
    for name, state in sorted(summary["native_cases"].items()):
        traversal, = (v for v in TRAVERSALS if f"_{v}_" in name)
        prefix, case_label = name.split(f"_{traversal}_", 1)
        _, event = prefix.rsplit("_", 1)
        if not args.all_events and int(event) != args.event:
            continue
        variant, arm_type, family_type = case_label.rsplit("_", 2)
        kind = f"{arm_type}_{family_type}"
        if args.variant and variant not in args.variant:
            continue
        if not state["path"]:
            unavailable[name] = state["detail"]
            continue
        folder = ROOT / state["path"]
        try:
            if folder not in by_path:
                prior_row = cache.get(state["path"])
                by_path[folder] = prior_row if prior_row and cache_matches(folder, prior_row) else check(folder, neff)
            row = dict(by_path[folder], queue_status=state["status"], requested_variant=variant,
                       requested_traversal=traversal)
        except (OSError, KeyError, ValueError, np.linalg.LinAlgError) as exc:
            unavailable[name] = str(exc)
            continue
        checks[name] = row
        family.setdefault(name.rsplit("_", 2)[0], {})[kind] = row
    quartets = {}
    for name, members in family.items():
        if set(members) != set(MEMBERS):
            continue
        shared_fits = set.intersection(*(set(row["fits"]) for row in members.values()))
        quartets[name] = {method: contrasts(members, method)
                          for method in ["native_monitor", *sorted(shared_fits)]}
    publication = {
        "method": "Unweighted complex least squares on the native axial scalar field slice; uniform cell area used for power accounting",
        "evidence": "Scalar projection consistency and mode-reference sensitivity diagnostics only",
        "unavailable": ["maxwell_normal_poynting_flux", "full_vector_mode_power", "native_backward_directional_power"],
        "neff_original_source_relative_path": neff_path.relative_to(ORIGINAL).as_posix(),
        "neff_original_source_sha256": neff_hash, "straight_template_neff": neff,
        "normalization": "Input divisor is the native total-power monitor at z=0. Template norm is one in its normal plane. Raw coefficient squares are modal scalar proxies in field output units, which differ from monitor units. Window-calibrated powers divide by the measured field-integral/final-monitor ratio in each case. The final monitor and field can be slightly offset in z. Field quartet contrasts use raw field units with launch normalization, so they do not depend on output monitor calibration. The coherent A subspace proxy retains Gram cross terms and multiplies the axial integral by cos(theta_A) to account for the slice geometry. This scalar proxy does not use E and H. Here theta_A is the actual field-slice tangent. Coefficients use the phase gauge of their source field and the case output plane.",
        "curved_reference": "Physical curvature toward +x has an outer side at -x. Archived FemSIM radius sign selects the outward Ey centroid. Use the dominant-Ey low-leakage +/-15 mm fundamental at matching curvature direction. Keep straight odd-x and odd-y templates for sensitivity only. No bent launch run is implied.",
        "untilted_phase_reference": "Same translated and foreshortened templates with the tangential phase factor suppressed. This tests projection sensitivity.",
        "selector": {"event": None if args.all_events else args.event, "variants": args.variant,
                     "native_summary_updated_utc": summary["updated_utc"]},
        "source_script_sha256": script_hash, "cases": checks,
        "unavailable_cases": unavailable, "quartets": quartets,
    }
    temp = target.with_suffix(".tmp")
    temp.write_text(json.dumps(publication, indent=2, allow_nan=False)+'\n', encoding="utf-8")
    temp.replace(target)
    print(f"{len(checks)} cases, {len(quartets)} complete quartets, {len(unavailable)} unavailable cases")
    for name, methods in quartets.items():
        print(name, {method: [round(row[k]["crossing_excess_db"], 6) if row[k]["crossing_excess_db"] is not None else None for k in METRICS]
                     for method, row in methods.items()})


if __name__ == "__main__":
    main()


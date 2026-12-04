"""Reduce isolated FemSIM evidence using signed flux and paired numerical controls."""
import csv
from collections import defaultdict
from pathlib import Path
import math

import numpy as np

from queue_p import ROOT, read_json, write_csv, write_json

NCLAD = 1.5
NEFF_REQ = 5e-6
NEFF_CUTOFF_FLOOR = 1e-5
MFD_REQ = .05
CONFINEMENT_REQ = .003
LAYER_FLOOR = 1.2e-7


def axis(line):
    count, lower, upper = line.split()[:3]
    return np.linspace(float(lower), float(upper), int(count))


def field(path):
    with path.open(encoding="ascii") as stream:
        next(stream)
        next(stream)
        header = next(stream)
        x = axis(header)
        y = axis(next(stream))
        encoding = header.split()[4]
        data = np.fromstring(stream.read(), dtype=float, sep=" ").reshape(x.size, y.size, -1)
    first = data[..., 0].T
    if "REAL_IMAG" in encoding:
        value = first + 1j*data[..., 1].T
    elif "AMP_PHASE" in encoding:
        value = first*np.exp(1j*np.deg2rad(data[..., 1].T))
    elif "OUTPUT_IMAG" in encoding:
        value = 1j*first
    elif "OUTPUT_REAL" in encoding:
        value = first
    else:
        raise ValueError(f"Unexpected field encoding {encoding}: {path}")
    return x, y, value


def cells(axis):
    return np.r_[axis[0], (axis[1:] + axis[:-1])/2, axis[-1]]


def axis_intersection(bounds, low, high):
    return np.maximum(0., np.minimum(bounds[1:], high) - np.maximum(bounds[:-1], low))


def stats(attempt, i, config):
    x, y, data = field(attempt / f"out_sz.m{i:02d}")
    data = data.real
    xb, yb = cells(x), cells(y)
    dx, dy = np.diff(xb), np.diff(yb)
    total_weights = dy[:, None] * dx
    signed = data * total_weights
    den = signed.sum()
    if den <= 0:
        raise ValueError(f"{attempt} mode {i} has nonpositive flux")
    xc = (signed*x).sum()/den
    yc = (signed*y[:, None]).sum()/den
    mfx = 4*math.sqrt((signed*(x-xc)**2).sum()/den)
    mfy = 4*math.sqrt((signed*(y[:, None]-yc)**2).sum()/den)
    wx = axis_intersection(xb, -config["width_um"]/2, config["width_um"]/2)
    centers = (0,) if not config["spacing_um"] else (-config["spacing_um"]/2, config["spacing_um"]/2)
    hy = config["height_um"]/2
    wy = sum(axis_intersection(yb, center - hy, center + hy) for center in centers)
    frac = (data * wy[:, None] * wx).sum() / den
    ix = axis_intersection(xb, x[0]+3, x[-1]-3)
    iy = axis_intersection(yb, y[0]+3, y[-1]-3)
    edge = (np.abs(data)*(total_weights-iy[:, None]*ix)).sum()/(np.abs(data)*total_weights).sum()
    negative = -signed[signed < 0].sum()/den
    return dict(mfd_x_um=mfx, mfd_y_um=mfy, confinement=frac, flux=.5*den,
                edge_fraction=edge, negative_flux_fraction=negative, centroid_x_um=xc, centroid_y_um=yc)


def order_modes(rows):
    return sorted(rows, key=lambda row: row["neff_real"], reverse=True)


def mode_summary(rows):
    modes = order_modes(rows)
    fund = modes[:2]
    return dict(neff=float(np.mean([m["neff_real"] for m in fund])),
                mfd_x=float(np.mean([m["mfd_x_um"] for m in fund])),
                mfd_y=float(np.mean([m["mfd_y_um"] for m in fund])),
                confinement=float(np.mean([m["confinement"] for m in fund])),
                polarization_splitting=abs(fund[0]["neff_real"]-fund[1]["neff_real"]),
                edge_max=max(m["edge_fraction"] for m in fund),
                negatives_max=max(m["negative_flux_fraction"] for m in fund),
                n_above=sum(m["neff_real"] > NCLAD for m in modes),
                n_guided=sum(m["neff_real"]-NCLAD > NEFF_CUTOFF_FLOOR and
                             m["confinement"] > .10 and m["edge_fraction"] < .02 for m in modes),
                n_clear_box=sum(m["neff_real"]-NCLAD < -NEFF_CUTOFF_FLOOR for m in modes))


def level_span(models, metric):
    return max(m[metric] for m in models.values())-min(m[metric] for m in models.values())


def straight_reduction(cases, modes):
    candidates = defaultdict(dict)
    for c in cases:
        if c["family"] == "straight" and c["case_id"] in modes:
            candidates[c["scenario"]][c["level"]] = mode_summary(modes[c["case_id"]])
    rows = []
    controls = candidates["nominal"]
    thresholds = {"neff": NEFF_REQ, "mfd_x": MFD_REQ, "mfd_y": MFD_REQ, "confinement": CONFINEMENT_REQ,
                  "polarization_splitting": NEFF_REQ}
    for c in [t for t in cases if t["family"] == "straight" and t["level"] == "base"]:
        scenario = c["scenario"]
        levels = candidates[scenario]
        row = {k: c[k] for k in ("scenario", "wavelength_um", "delta_n", "width_um", "height_um")}
        row["settings_available"] = ";".join(levels)
        complete = set(levels) == set(controls) == {"base", "grid", "window"}
        all_levels = ("base", "grid", "window")
        model = levels.get("grid", levels.get("base", levels.get("window", {})))
        for metric, threshold in thresholds.items():
            values = {l: levels[l][metric]-controls[l][metric] for l in all_levels
                      if l in levels and l in controls}
            delta = values.get("grid", values.get("base", values.get("window")))
            if complete:
                u_delta = max(values.values())-min(values.values())
                limit = max(threshold, 3*u_delta)
                sign = scenario != "nominal" and all(np.sign(v) == np.sign(delta) for v in values.values())
                significant = bool(sign and abs(delta) > limit)
            else:
                u_delta, limit, significant = None, None, None
            row.update({metric: model.get(metric), f"{metric}_delta": delta,
                        f"{metric}_delta_base": values.get("base"), f"{metric}_delta_grid": values.get("grid"),
                        f"{metric}_delta_window": values.get("window"),
                        f"{metric}_scenario_span": level_span(levels, metric) if len(levels) > 1 else None,
                        f"{metric}_delta_span": u_delta, f"{metric}_threshold": limit,
                        f"{metric}_significant": significant})
        counts = [levels[l]["n_guided"] for l in all_levels if l in levels]
        last_is_box = complete and all(levels[l]["n_clear_box"] >= 1 for l in all_levels)
        agree = complete and len(set(counts)) == 1
        count_disagreement = not agree or not last_is_box
        row.update(n_guided_base=levels.get("base",{}).get("n_guided"),
                   n_guided_grid=levels.get("grid",{}).get("n_guided"),
                   n_guided_window=levels.get("window",{}).get("n_guided"),
                   n_guided_reportable=(counts[0] if not count_disagreement else None),
                   raw_n_above_cladding=model.get("n_above"),
                   mode_count_status="stable_observed_eigenmodes" if not count_disagreement else "conditional_cutoff_or_truncation",
                   edge_max=model.get("edge_max"), negatives_max=model.get("negatives_max"))
        stable = (complete and all(row[f"{x}_scenario_span"] <= thresholds[x] for x in
                                  ("neff", "mfd_x", "mfd_y", "confinement"))
                  and row["edge_max"] < .005 and row["negatives_max"] < .001)
        row["fundamental_grade"] = "A" if stable else ("B" if model else "E")
        row["mode_count_grade"] = "B" if not count_disagreement else ("D" if model else "E")
        rows.append(row)
    return rows


def bend_and_layer_raw(cases, modes):
    out = []
    for c in cases:
        if c["family"] == "straight" or c["case_id"] not in modes:
            continue
        data = order_modes(modes[c["case_id"]])
        row = c.copy()
        if c["family"] == "bend":
            localized = sorted((m for m in data if m["confinement"] >= .2),
                               key=lambda m: m["confinement"], reverse=True)[:2]
            factor = 20 * 2*math.pi / (math.log(10)*c["wavelength_um"])
            arc = c["radius_um"]*math.pi/2
            row.update(localized_modes=";".join(str(m["mode"]) for m in localized),
                       arc_um=arc, raw_imag_0=localized[0]["neff_imag"] if localized else None,
                       raw_imag_1=localized[1]["neff_imag"] if len(localized)==2 else None,
                       local_arc_pml_envelope_db=(factor*arc*max(abs(m["neff_imag"]) for m in localized)
                                                  if len(localized) == 2 else None),
                       real_n_splitting=None, pol_splitting=None, cross_shift_min=None,
                       top_modes_even=None, lower_modes_odd=None)
        else:
            n = np.array([m["neff_real"] for m in data[:4]])
            a, b = n[:2], n[2:]
            # Scalar parity of the dominant transverse E component for each mode.
            parity = []
            for m in data[:4]:
                attempt = ROOT / m["attempt_path"]
                vectors = [field(attempt / f"out_{s}.m{m['mode']:02d}")[2] for s in ("ex", "ey")]
                dominant = max(vectors, key=lambda v: np.vdot(v, v).real)
                parity.append(float(np.vdot(dominant, dominant[::-1,:]).real/
                                    np.vdot(dominant, dominant).real))
            row.update(localized_modes=None, arc_um=None, raw_imag_0=None, raw_imag_1=None,
                       local_arc_pml_envelope_db=None,
                       real_n_splitting=float(a.mean()-b.mean()),
                       pol_splitting=float(max(np.ptp(a), np.ptp(b))),
                       cross_shift_min=min(m["confinement"] for m in data[:4]),
                       top_modes_even=min(parity[:2]), lower_modes_odd=max(parity[2:]))
        out.append(row)
    return out


def bend_and_layer_summary(raw, cases):
    rows = []
    for c in (c for c in cases if c["family"] != "straight" and c["level"] == "base"):
        group = [r for r in raw if r["family"] == c["family"] and r["scenario"] == c["scenario"]]
        row = {k: c[k] for k in ("family", "scenario", "radius_um", "spacing_um", "wavelength_um",
                                  "delta_n", "width_um", "height_um")}
        row["settings_available"] = ";".join(m["level"] for m in group)
        pml = [r["local_arc_pml_envelope_db"] for r in group
               if r["local_arc_pml_envelope_db"] is not None]
        splits = [r["real_n_splitting"] for r in group if r["real_n_splitting"] is not None]
        row.update(pml_envelope_db_min=min(pml) if pml else None,
                   pml_envelope_db_max=max(pml) if pml else None,
                   native_split_min=min(splits) if splits else None,
                   native_split_max=max(splits) if splits else None,
                   split_resolution_floor=None, kappa_um_inv=None,
                   exact_overlap_mm=108.75 if c["family"]=="layer" else None,
                   modeled_parallel_power_at_reference_overlap=None, directional_crosstalk=None)
        if c["family"] == "bend":
            grade = "D" if pml else "E"
            row.update(grade=grade, status="local_PML_envelope_no_transfer_derivative" if pml else "missing")
        else:
            floor = (max(LAYER_FLOOR, max(r["pol_splitting"] for r in group),
                         max(splits)-min(splits)) if splits else None)
            resolved = (len(group) == 3 and min(splits) > 2*floor
                        and all(r["top_modes_even"] > .7 and r["lower_modes_odd"] < -.7
                                and r["cross_shift_min"] > .2 for r in group))
            row["split_resolution_floor"] = floor
            if resolved:
                selected = next(r for r in group if r["level"] == "grid")
                kappa = math.pi * selected["real_n_splitting"] / c["wavelength_um"]
                row.update(kappa_um_inv=kappa,
                           modeled_parallel_power_at_reference_overlap=math.sin(kappa*108750)**2)
            row.update(grade="B" if resolved else ("D" if splits else "E"),
                       status="resolved_ideal_identical_guide_splitting" if resolved else
                              ("conditional_eigenvalue_floor" if splits else "missing"))
        rows.append(row)
    return rows


def reduce():
    plan_file = read_json(ROOT/"native_plan.json")
    cases = plan_file["cases"]
    configs = {c["case_id"]: c for c in cases}
    modes = {}
    with (ROOT/"execution_index.csv").open(encoding="utf-8", newline="") as stream:
        index = list(csv.DictReader(stream))
    for row in index:
        if row["status"] not in ("completed", "reused"):
            continue
        path = ROOT / row["attempt_path"]
        raw = np.loadtxt(path/"out.nef", ndmin=2)
        c = configs[row["case_id"]]
        modes[row["case_id"]] = [
            dict(case_id=row["case_id"], family=c["family"], scenario=c["scenario"], level=c["level"],
                 mode=int(i), neff_real=r, neff_imag=im, attempt_path=row["attempt_path"], **stats(path,int(i),c))
            for i, r, im in raw
        ]
    mode_rows = [m for data in modes.values() for m in data]
    if mode_rows:
        write_csv(ROOT/"modal_raw.csv", mode_rows[0].keys(), mode_rows)
    modal = straight_reduction(cases, modes)
    write_csv(ROOT/"modal_sensitivity.csv", modal[0].keys(), modal)
    extra_raw = bend_and_layer_raw(cases, modes)
    if extra_raw:
        write_csv(ROOT/"bend_layer_femsim_raw.csv", extra_raw[0].keys(), extra_raw)
    extra = bend_and_layer_summary(extra_raw, cases)
    write_csv(ROOT/"bend_layer_femsim_summary.csv", extra[0].keys(), extra)
    grade_counts = {family: dict((g, sum(r["grade"] == g for r in extra if r["family"] == family))
                                  for g in "BDE") for family in ("bend", "layer")}
    write_json(ROOT/"femsim_reduction.json", {"valid_cases": len(modes), "planned_cases": len(cases),
               "modal_raw_rows": len(mode_rows), "straight_scenarios": len(modal),
               "straight_fundamental_A": sum(r["fundamental_grade"]=="A" for r in modal),
               "straight_stable_count_rows": sum(r["mode_count_grade"]=="B" for r in modal),
               "significant_by_metric": {name: [r["scenario"] for r in modal if r[f"{name}_significant"]]
                    for name in ("neff", "mfd_x", "mfd_y", "confinement", "polarization_splitting")},
               "bend_layer_grade_counts": grade_counts, "new_v2_admitted_rows": 0})


if __name__ == "__main__":
    reduce()

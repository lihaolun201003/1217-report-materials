"""Independent readback of Stage P FemSIM eigenpairs and transverse flux maps."""
import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "independent_modes_verification.json"
MODE_COUNT = 8
NEFF_TOL = 2e-9
MFD_TOL = 2e-6
FRACTION_TOL = 2e-7
FLUX_RTOL = 2e-7
MODAL_METRICS = (
    "neff_real", "neff_imag", "mfd_x_um", "mfd_y_um",
    "confinement", "flux", "edge_fraction", "negative_flux_fraction",
)
NATIVE_EXPECTED = ["out.nef", "out.dataindex", "log.txt"] + [
    f"out_{component}.m{mode:02d}"
    for mode in range(MODE_COUNT)
    for component in ("sz", "ex", "ey", "hx", "hy")
]
SUSPECT_LOG = re.compile(r"fatal|error:|licen[cs]e.*(?:fail|denied|unavailable)", re.I)
COMPLETED_LOG = re.compile(r"fem\s*sim\s*=\s*[\d.]+\s*sec", re.I)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def deck_settings(path):
    text = path.read_text(encoding="ascii")
    settings = {}
    for line in text.splitlines():
        if line.strip().lower().startswith("segment "):
            break
        if "=" in line:
            key, value = line.split("=", 1)
            settings[key.strip()] = value.strip()
    return settings


def necessary_native_files(folder):
    return [folder / name for name in (
        "design.ind", "execution.json", "out.nef", "log.txt",
        *(f"out_sz.m{mode:02d}" for mode in range(MODE_COUNT)),
    )]


def paths_and_identity(index_row, plan_case, solver_hash):
    path = (ROOT / index_row["attempt_path"]).resolve()
    family_path = ROOT / "native" / plan_case["case_id"]
    if not path.is_relative_to(family_path) or not path.name.startswith("attempt-"):
        raise ValueError("execution index path is outside this native case")
    manifest_path = path.parent / "success.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    if manifest["attempt"] != path.name:
        raise ValueError("execution index and success marker point to different attempts")
    files = manifest["files"]
    for name, expected in files.items():
        if Path(name).name != name or not re.fullmatch("[0-9a-f]{64}", expected):
            raise ValueError(f"invalid success manifest entry: {name}")
        if sha256(path/name) != expected:
            raise ValueError(f"success manifest SHA-256 differs for {name}")
    required = [file.name for file in necessary_native_files(path)]
    if not set(required).issubset(files):
        raise ValueError("success manifest lacks essential files")
    execution = json.loads((path/"execution.json").read_text(encoding="utf-8-sig"))
    if (execution["status"] != "qualified_output" or execution["case"] != plan_case
            or execution["software_version"] != "2020.03"
            or execution["solver_sha256"] != solver_hash
            or execution["design_sha256"] != files["design.ind"]
            or execution["key"] != index_row["key"]
            or str(execution["return_code"]) != index_row["return_code"]
            or execution["return_code"] not in (0, 3221225477, -1073741819)):
        raise ValueError("execution metadata differs from plan, file hashes or index")
    args = execution["argv"][1:]
    if args[:4] != ["-hide", "design.ind", "prefix=out", "wait=0"]:
        raise ValueError("FemSIM command line differs from the declared solver invocation")
    signature = json.dumps([solver_hash, "2020.03", args, NATIVE_EXPECTED], separators=(",", ":")).encode()
    native_key = hashlib.sha256((path/"design.ind").read_bytes()+signature).hexdigest()
    if native_key != execution["key"]:
        raise ValueError("FemSIM input identity did not reproduce independently")
    return path, execution, manifest_path, len(files)


def sz_map(path, neff, wavelength):
    with path.open(encoding="ascii") as stream:
        next(stream)
        next(stream)
        x_head, y_head = (next(stream).split() for _ in range(2))
        data = np.loadtxt(stream, ndmin=2)
    x = np.linspace(float(x_head[1]), float(x_head[2]), int(x_head[0]))
    y = np.linspace(float(y_head[1]), float(y_head[2]), int(y_head[0]))
    if (len(x_head) < 8 or x_head[4] != "OUTPUT_REAL_3D"
            or abs(float(x_head[5])-neff[0]) > NEFF_TOL
            or abs(float(x_head[6])-neff[1]) > NEFF_TOL
            or not x_head[7].startswith("Wavelength=")
            or abs(float(x_head[7].split("=", 1)[1])-wavelength) > 1e-9):
        raise ValueError(f"field header differs from eigenpair or input: {path.name}")
    if (data.shape != (x.size, y.size) or not np.isfinite(data).all()
            or x.size < 3 or y.size < 3 or x[1] <= x[0] or y[1] <= y[0]):
        raise ValueError(f"invalid field raster: {path.name}")
    return x, y, data


def integrate(x, y, density):
    return float(np.trapezoid(np.trapezoid(density, x=y, axis=1), x=x))


def core_overlap(axis, half_width):
    pitch = axis[1] - axis[0]
    return np.clip(np.minimum(axis+pitch/2, half_width)
                   - np.maximum(axis-pitch/2, -half_width), 0., pitch) / pitch


def moments(x, y, density, width, height, edge_um):
    flux = integrate(x, y, density)
    if flux <= 0:
        raise ValueError("nonpositive longitudinal flux")
    xbar = integrate(x, y, density*x[:, None]) / flux
    ybar = integrate(x, y, density*y[None, :]) / flux
    vx = integrate(x, y, density*(x[:, None]-xbar)**2) / flux
    vy = integrate(x, y, density*(y[None, :]-ybar)**2) / flux
    if min(vx, vy) <= 0:
        raise ValueError("nonpositive flux variance")
    magnitude = np.abs(density)
    absolute_flux = integrate(x, y, magnitude)
    interior_x = core_overlap(x-(x[0]+x[-1])/2, (x[-1]-x[0])/2-edge_um)
    interior_y = core_overlap(y-(y[0]+y[-1])/2, (y[-1]-y[0])/2-edge_um)
    interior_flux = integrate(x, y, magnitude*interior_x[:, None]*interior_y[None, :])
    core = core_overlap(x, width/2)[:, None] * core_overlap(y, height/2)[None, :]
    return {
        "mfd_x_um": 4*math.sqrt(vx),
        "mfd_y_um": 4*math.sqrt(vy),
        "confinement": integrate(x, y, density*core) / flux,
        "flux": flux,
        "edge_fraction": max(0., (absolute_flux-interior_flux) / absolute_flux),
        "negative_flux_fraction": integrate(x, y, np.maximum(-density, 0.)) / flux,
    }

def verify_native(index_row, plan_case, rows, solver_hash):
    case_id = plan_case["case_id"]
    folder, execution, manifest, hashes_checked = paths_and_identity(index_row, plan_case, solver_hash)
    log = (folder/"log.txt").read_text(encoding="ascii", errors="replace")
    if not COMPLETED_LOG.search(log) or SUSPECT_LOG.search(log):
        raise ValueError("native FemSIM log fails completion/license check")
    for name in ("stdout.log", "stderr.log"):
        path = folder/name
        if path.is_file() and SUSPECT_LOG.search(path.read_text(errors="replace")):
            raise ValueError(f"native solver/license failure in {name}")
    settings = deck_settings(folder/"design.ind")
    if (settings["sim_tool"] != "ST_FEMSIM" or settings["profile_type"] != "PROF_STEPINDEX"
            or settings["bc_type"] != "BC_DIRICHLET" or float(settings["background_index"]) != 1.5
            or float(settings["alpha"]) != 0 or float(settings["background_alpha"]) != 0):
        raise ValueError("unexpected FemSIM material, boundary or loss configuration")
    wavelength, contrast, width, height, grid = (
        float(settings[key]) for key in ("free_space_wavelength", "delta", "width", "height", "grid_size")
    )
    deck = (folder/"design.ind").read_text(encoding="ascii")
    if (len(re.findall(r"^\s*segment\s+\d+", deck, re.M)) != 1
            or float(settings.get("simulated_bend_radius", 0)) != 0
            or float(settings.get("pml_width_x", 0)) != 0
            or int(settings["dimension"]) != 3 or int(settings["vector"]) != 2
            or int(settings["fem_nev"]) != MODE_COUNT or int(settings["fem_nev_output"]) != MODE_COUNT):
        raise ValueError("native geometry is outside the straight single-core full-vector fit")
    for name, actual in zip(("wavelength_um", "delta_n", "width_um", "height_um", "grid_um"),
                            (wavelength, contrast, width, height, grid)):
        if not math.isclose(plan_case[name], actual, abs_tol=1e-12):
            raise ValueError(f"native deck differs from planned {name}")
    neff = np.loadtxt(folder/"out.nef", ndmin=2)
    if (neff.shape != (MODE_COUNT, 3)
            or not np.isfinite(neff).all()
            or not np.array_equal(neff[:, 0], np.arange(MODE_COUNT))
            or np.any(np.diff(neff[:, 1]) > NEFF_TOL)
            or np.any(neff[:, 1] > 1.5+contrast+NEFF_TOL)
            or np.any(np.abs(neff[:, 2]) > NEFF_TOL)):
        raise ValueError("invalid native eigenpair table")
    if sorted(int(row["mode"]) for row in rows) != list(range(MODE_COUNT)):
        raise ValueError("CSV has missing/duplicate modes")
    maximum_errors = defaultdict(float)
    computed = []
    for row in sorted(rows, key=lambda item: int(item["mode"])):
        if (row["attempt_path"] != index_row["attempt_path"] or row["family"] != "straight"
                or row["level"] != plan_case["level"] or row["scenario"] != plan_case["scenario"]):
            raise ValueError("raw CSV does not reference this execution")
        mode = int(row["mode"])
        x, y, density = sz_map(folder/f"out_sz.m{mode:02d}", neff[mode, 1:], wavelength)
        values = moments(x, y, density, width, height, 3.)
        values.update(neff_real=float(neff[mode, 1]), neff_imag=float(neff[mode, 2]))
        values["flux"] *= .5
        for key in MODAL_METRICS:
            present = float(row[key])
            expected = values[key]
            difference = abs(present-expected)
            tolerance = {
                "neff_real": NEFF_TOL, "neff_imag": NEFF_TOL,
                "mfd_x_um": MFD_TOL, "mfd_y_um": MFD_TOL,
                "confinement": FRACTION_TOL, "edge_fraction": FRACTION_TOL,
                "negative_flux_fraction": FRACTION_TOL,
                "flux": max(abs(expected)*FLUX_RTOL, FLUX_RTOL),
            }[key]
            if not math.isfinite(present) or difference > tolerance:
                raise ValueError(f"{mode=} {key} CSV={present:.12g} native={expected:.12g}")
            maximum_errors[key] = max(maximum_errors[key], difference)
        computed.append(values)
    shell = [mode["edge_fraction"] for mode in computed]
    margins = [mode["neff_real"]-1.5 for mode in computed]
    return {
        "case_id": case_id,
        "scenario": plan_case["scenario"],
        "level": plan_case["level"],
        "input_key": execution["key"],
        "solver_sha256": execution["solver_sha256"],
        "success_manifest_sha256": sha256(manifest),
        "wavelength_um": wavelength,
        "index_contrast": contrast,
        "width_um": width,
        "height_um": height,
        "grid_um": grid,
        "output_half_span_um": min(-float(x[0]), float(x[-1]), -float(y[0]), float(y[-1])),
        "path": folder.relative_to(ROOT).as_posix(),
        "execution_sha256": sha256(folder/"execution.json"),
        "deck_sha256": sha256(folder/"design.ind"),
        "neff_sha256": sha256(folder/"out.nef"),
        "mode_map_sha256": [sha256(folder/f"out_sz.m{mode:02d}") for mode in range(MODE_COUNT)],
        "manifest_hashes_checked": hashes_checked,
        "maximum_raw_csv_absolute_error": dict(maximum_errors),
        "candidate_neff_margins": margins,
        "candidate_shell_fractions": shell,
        "modes": computed,
    }


def mode_coverage(cases):
    params = ("wavelength_um", "index_contrast", "width_um", "height_um")
    nominal = (1.31, .0065, 7., 7.)
    grouped = defaultdict(list)
    for case in cases:
        key = tuple(case[name] for name in params)
        grouped[key].append(case)
    controls = {
        (1.31, .0065, 7., 7.),
        *((wl, .0065, 7., 7.) for wl in (1.29, 1.30, 1.32, 1.33)),
        *((1.31, .0065*scale, 7., 7.) for scale in (.9, .95, 1.05, 1.1)),
        *((1.31, .0065, width, 7.) for width in (6.50, 6.75, 7.25, 7.50)),
        *((1.31, .0065, 7., height) for height in (6.50, 6.75, 7.25, 7.50)),
    }
    coverage = {
        name: sorted({key[i] for key in grouped if sum(
            not math.isclose(value, target, abs_tol=1e-12)
            for value, target in zip(key, nominal)
        ) <= 1})
        for i, name in enumerate(params)
    }
    nominal_cases = grouped.get(nominal, [])
    coverage["nominal_independent_meshes"] = sorted({case["grid_um"] for case in nominal_cases})
    coverage["nominal_independent_window_spans"] = sorted({
        (case["grid_um"], case["output_half_span_um"]) for case in nominal_cases
    })
    coverage["missing_expected_scan_points"] = sorted(
        target for target in controls if not any(
            np.allclose(target, observed, rtol=0., atol=1e-12) for observed in grouped
        )
    )
    coverage["non_ofat_material_points"] = [
        key for key in grouped if sum(abs(value-target) > 1e-12 for value, target in zip(key, nominal)) > 1
    ]
    return coverage, grouped


def modal_metrics(case):
    data = case["modes"]
    return {
        "neff": (data[0]["neff_real"]+data[1]["neff_real"])/2,
        "mfd_x": (data[0]["mfd_x_um"]+data[1]["mfd_x_um"])/2,
        "mfd_y": (data[0]["mfd_y_um"]+data[1]["mfd_y_um"])/2,
        "confinement": (data[0]["confinement"]+data[1]["confinement"])/2,
        "polarization_splitting": abs(data[0]["neff_real"]-data[1]["neff_real"]),
        "n_guided": sum(m["neff_real"]-1.5 > 1e-5 and m["confinement"] > .10
                        and m["edge_fraction"] < .02 for m in data),
        "n_above": sum(m["neff_real"] > 1.5 for m in data),
        "n_clear_box": sum(m["neff_real"]-1.5 < -1e-5 for m in data),
        "edge_max": max(m["edge_fraction"] for m in data[:2]),
        "negatives_max": max(m["negative_flux_fraction"] for m in data[:2]),
    }


def summarize_check(path, result):
    rows = table(path)
    cases = defaultdict(dict)
    for case in result["case_records"]:
        cases[case["scenario"]][case["level"]] = modal_metrics(case)
    expected = set(result["independent_scenario_diagnostics"])
    scenarios = {row["scenario"] for row in rows}
    result["summary_row_count"] = len(rows)
    result["summary_scenarios_read"] = sorted(scenarios)
    if len(rows) != 17 or len(scenarios) != 17 or not expected.issubset(scenarios):
        result["issues"].append("Modal sensitivity table lacks the complete distinct scenario set")
    nominal = cases["nominal"]
    tiers = ("base", "grid", "window")
    floors = {"neff": 5e-6, "mfd_x": .05, "mfd_y": .05, "confinement": .003,
              "polarization_splitting": 5e-6}
    discrepancies, significant = [], defaultdict(list)
    verified = 0
    for row in rows:
        name = row["scenario"]
        if name not in expected or set(nominal) != set(tiers):
            continue
        branch = cases[name]
        acceptable = True
        def actual(field, value):
            present = row[field]
            if value is None:
                return not present
            if isinstance(value, (str, bool)):
                return present == str(value)
            return math.isclose(float(present), value, abs_tol=2e-6 if field.startswith("mfd") else 3e-8,
                                rel_tol=1e-9)
        def check(fields):
            nonlocal acceptable
            for field, value in fields.items():
                try:
                    ok = actual(field, value)
                except (KeyError, ValueError):
                    ok = False
                if not ok:
                    discrepancies.append({"scenario": name, "column": field,
                                          "observed": row.get(field), "independent": value})
                    acceptable = False
        spans = {}
        for metric, floor in floors.items():
            values = [branch[t][metric] for t in tiers]
            delta = [value-nominal[t][metric] for t, value in zip(tiers, values)]
            spread = max(delta)-min(delta)
            threshold = max(floor, 3*spread)
            resolved = min(delta) > 0 or max(delta) < 0
            resolved = resolved and abs(delta[1]) > threshold
            if resolved:
                significant[metric].append(name)
            spans[metric] = max(values)-min(values)
            check({metric: values[1], f"{metric}_delta": delta[1],
                   f"{metric}_delta_base": delta[0], f"{metric}_delta_grid": delta[1],
                   f"{metric}_delta_window": delta[2], f"{metric}_scenario_span": spans[metric],
                   f"{metric}_delta_span": spread, f"{metric}_threshold": threshold,
                   f"{metric}_significant": resolved})
        counts = [branch[t]["n_guided"] for t in tiers]
        count_stable = len(set(counts)) == 1 and all(branch[t]["n_clear_box"] for t in tiers)
        fund_stable = (all(spans[m] <= floors[m] for m in ("neff", "mfd_x", "mfd_y", "confinement"))
                       and branch["grid"]["edge_max"] < .005 and branch["grid"]["negatives_max"] < .001)
        check({"n_guided_base": counts[0], "n_guided_grid": counts[1], "n_guided_window": counts[2],
               "n_guided_reportable": counts[1] if count_stable else None,
               "raw_n_above_cladding": branch["grid"]["n_above"],
               "mode_count_status": "stable_observed_eigenmodes" if count_stable else "conditional_cutoff_or_truncation",
               "edge_max": branch["grid"]["edge_max"], "negatives_max": branch["grid"]["negatives_max"],
               "fundamental_grade": "A" if fund_stable else "B", "mode_count_grade": "B" if count_stable else "D"})
        verified += acceptable
    result["summary_rows_reproduced"] = verified
    result["summary_discrepancies"] = discrepancies
    result["significant_summary_scenarios"] = dict(significant)
    if discrepancies:
        result["issues"].append(f"Modal summary disagrees in {len(discrepancies)} fields")
    if verified != 17:
        result["issues"].append(f"Modal summary has {verified}/17 fully reproduced rows")


def cross_axis_invariance(records):
    by_inputs = {
        (case["width_um"], case["height_um"], case["level"]): modal_metrics(case)
        for case in records
        if case["wavelength_um"] == 1.31 and case["index_contrast"] == .0065
    }
    controls = {"neff": 5e-7, "mfd_x_to_y_um": .03, "mfd_y_to_x_um": .03, "confinement": .003}
    rows = []
    for offset in (6.50, 6.75, 7.25, 7.50):
        for level in ("base", "grid", "window"):
            horizontal = by_inputs.get((offset, 7., level))
            vertical = by_inputs.get((7., offset, level))
            if not horizontal or not vertical:
                continue
            differences = {
                "neff": abs(horizontal["neff"]-vertical["neff"]),
                "mfd_x_to_y_um": abs(horizontal["mfd_x"]-vertical["mfd_y"]),
                "mfd_y_to_x_um": abs(horizontal["mfd_y"]-vertical["mfd_x"]),
                "confinement": abs(horizontal["confinement"]-vertical["confinement"]),
            }
            count_equal = horizontal["n_guided"] == vertical["n_guided"]
            rows.append({
                "size_um": offset, "level": level, "absolute_differences": differences,
                "tier_screen_guided_count_equal": count_equal,
                "pass": count_equal and all(value <= controls[name] for name, value in differences.items()),
            })
    return {"pass": len(rows) == 12 and all(row["pass"] for row in rows), "thresholds": controls, "rows": rows}

def scenario_diagnostics(grouped):
    nominal_key = (1.31, .0065, 7., 7.)
    nominal = {case["level"]: case for case in grouped.get(nominal_key, [])}
    tiers = ("base", "grid", "window")
    floors = {"neff_real": 5e-8, "mfd_x_um": .02, "mfd_y_um": .02, "confinement": .002}
    diagnostics = {}
    for param, copies in grouped.items():
        levels = {case["level"]: case for case in copies}
        if set(levels) != set(tiers):
            continue
        any_near_cutoff = False
        qualified_count = 0
        for index in range(MODE_COUNT):
            modes = [levels[tier]["modes"][index] for tier in tiers]
            indices = [mode["neff_real"] for mode in modes]
            numerical_margin = max(2e-6, 3*(max(indices)-min(indices)))
            confined = all(mode["confinement"] >= .10 and mode["edge_fraction"] < .01 for mode in modes)
            guided = confined and (min(indices)-1.5) > numerical_margin
            qualified_count += guided
            any_near_cutoff |= max(indices) > 1.5 and not guided
        scenario = levels["grid"]["scenario"]
        diagnostic = {
            "retained_modes": qualified_count,
            "candidates_near_or_unresolved": any_near_cutoff,
            "all_tiers_read": True,
            "fundamental_pair": {},
        }
        for field, floor in floors.items():
            means = {
                tier: float(np.mean([mode[field] for mode in levels[tier]["modes"][:2]]))
                for tier in tiers
            }
            record = {"tier_means": means, "tier_span": max(means.values())-min(means.values())}
            if set(nominal) == set(tiers):
                differences = {
                    tier: means[tier]-float(np.mean([mode[field] for mode in nominal[tier]["modes"][:2]]))
                    for tier in tiers
                }
                nominal_values = [float(np.mean([mode[field] for mode in nominal[tier]["modes"][:2]]))
                                  for tier in tiers]
                threshold = max(floor, record["tier_span"], max(nominal_values)-min(nominal_values),
                                max(differences.values())-min(differences.values()))
                record.update(delta_by_tier=differences, gate=threshold,
                              separates_from_nominal=all(value > threshold for value in differences.values())
                              or all(value < -threshold for value in differences.values()))
            diagnostic["fundamental_pair"][field] = record
        diagnostics[scenario] = diagnostic
    return diagnostics


def run():
    raw_path = ROOT/"modal_raw.csv"
    summary_path = ROOT/"modal_sensitivity.csv"
    index_path = ROOT/"execution_index.csv"
    plan_path = ROOT/"native_plan.json"
    paths = (plan_path, index_path, raw_path, summary_path)
    result = {
        "scope": "Stage P straight single-core full-vector FemSIM modal perturbations",
        "native_profile": "7 um x 7 um nominal, 1310 nm nominal, step index, 1.5000 cladding",
        "method": (
            "Re-read native eigenpair table and longitudinal Sz rasters independently. "
            "Whole-window trapezoids for moments/signed flux, signed trapezoid core cell overlap, "
            "absolute flux in the union outer 3 um band. Use rank diagnostics over three numerical tiers "
            "and average the fundamental polarization pair when comparing perturbations."
        ),
        "local_guided_mode_screen": (
            "For a numerical rank, all tiers must show >=10% core flux and <1% absolute outer-band flux; "
            "the minimum n_eff minus 1.5 must exceed max(2e-6, 3*rank-specific tier spread). "
            "This local screen does not independently establish eigenvector identity for nearly degenerate modes."
        ),
        "issues": [],
        "case_records": [],
    }
    issues = result["issues"]
    hashes = {path.name: sha256(path) for path in paths if path.is_file()}
    result["sha256_inputs"] = hashes
    if len(hashes) != len(paths):
        issues.append("Missing inputs: " + ", ".join(path.name for path in paths if not path.is_file()))
        return result
    plan = json.loads(plan_path.read_text(encoding="utf-8-sig"))
    if plan["rsoft_version"] != "2020.03":
        issues.append("Unexpected RSoft release in plan")
    straight = {case["case_id"]: case for case in plan["cases"] if case["family"] == "straight"}
    last_available = {}
    for row in table(index_path):
        if row["case_id"] in straight and row["status"] in ("completed", "reused"):
            last_available[row["case_id"]] = row
    raw = defaultdict(list)
    for row in table(raw_path):
        if row["case_id"].startswith("straight_"):
            raw[row["case_id"]].append(row)
    if unexpected := sorted(raw.keys()-straight.keys()):
        issues.append(f"Unexpected straight IDs in raw CSV: {unexpected}")
    records = result["case_records"]
    for case_id, case in sorted(straight.items()):
        try:
            if case_id not in last_available:
                raise ValueError("execution index lacks qualified attempt")
            if not raw[case_id]:
                raise ValueError("raw CSV has no modes")
            records.append(verify_native(last_available[case_id], case, raw[case_id], plan["solver_sha256"]))
        except (OSError, ValueError, KeyError, TypeError, IndexError, StopIteration) as error:
            issues.append(f"{case_id}: {error}")
    result["planned_straight_cases"] = len(straight)
    result["qualified_straight_index_rows"] = len(last_available)
    result["reproduced_straight_cases"] = len(records)
    result["reproduced_straight_mode_rows"] = len(records)*MODE_COUNT
    coverage, grouped = mode_coverage(records)
    result["scan_coverage"] = coverage
    result["independent_scenario_diagnostics"] = scenario_diagnostics(grouped)
    if len(straight) != 51 or len(result["independent_scenario_diagnostics"]) != 17:
        issues.append("Expected 17 scenarios with three numerical tiers each")
    if coverage["missing_expected_scan_points"] or coverage["non_ofat_material_points"]:
        issues.append("Straight OFAT parameter coverage differs from required ranges")
    summarize_check(summary_path, result)
    symmetry = cross_axis_invariance(records)
    result["rectangular_axis_swap_invariance"] = symmetry
    if not symmetry["pass"]:
        issues.append("Rectangular x/y exchange partly missing or outside independent tolerances")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help=f"save {REPORT.name} under P")
    args = parser.parse_args()
    try:
        result = run()
    except (OSError, ValueError, KeyError, TypeError, IndexError, StopIteration) as error:
        result = {"issues": [str(error)], "case_records": []}
    result["pass"] = not result["issues"]
    result["new_v2_rows_admitted"] = 0
    if args.write:
        temp = REPORT.with_suffix(".tmp")
        temp.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)+"\n",
                        encoding="utf-8")
        temp.replace(REPORT)
    print(json.dumps({k: v for k, v in result.items() if k in (
        "pass", "planned_straight_cases", "reproduced_straight_cases",
        "reproduced_straight_mode_rows", "issues",
    )}, ensure_ascii=False))
    return 0 if result["pass"] else 2


if __name__ == "__main__":
    sys.exit(main())

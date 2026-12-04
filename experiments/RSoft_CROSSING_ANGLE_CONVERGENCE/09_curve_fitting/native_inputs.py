"""Read checked native extracts and preserve the source digest on every row."""

import csv
from hashlib import sha256
from io import StringIO
from math import log10
from pathlib import Path
import subprocess

STUDY = Path("experiments/RSoft_CROSSING_ANGLE_CONVERGENCE")
BRANCH = "codex/rsoft-crossing-angle-convergence"
SOURCES = {
    "p0": (0, "04_mesh_convergence/p0_native_observables.csv"),
    "p0_attempts": (0, "04_mesh_convergence/p0_native_attempts.csv"),
    "p1": (1, "03_fullwave_angle_sweep/p1_same_grid_center_observables.csv"),
    "p1_fit_audit": (1, "03_fullwave_angle_sweep/finalization/p1_fit_handoff.csv"),
    "bpm": (2, "02_beamprop_angle_sweep/beamprop_baseline_native.csv"),
    "bpm_neighbors": (2, "02_beamprop_angle_sweep/beamprop_peak_neighbors_native.csv"),
    "bpm_controls": (2, "02_beamprop_angle_sweep/beamprop_convergence_native.csv"),
    "port_spans": (3, "06_boundary_time_port_controls/p3_archived_port_spans.csv"),
    "cross_solver": (4, "07_solver_comparison/p4_40_mesh_comparison.csv"),
}
FULLWAVE_SCOPE = {"fund": "fundamental", "guided_relative_only": "guided_6mode_fullwave"}
BPM_SCOPE = {"fund": "fundamental", "guided": "guided_3mode_bpm"}
CANONICAL_ANGLES = {45.0, 60.0, 75.0, 90.0}
XT_RESOLVED = {"resolved_in_configuration", "candidate_above_background"}


def number(value):
    return float(value) if value not in (None, "") else None


def read_sources(repo, p1_file, git_snapshots, pins=None):
    """Prefer integrated files by default, or resolve explicitly selected Git snapshots."""
    sources = {}
    manifest = {}
    for name, (stage, rel_path) in SOURCES.items():
        path = STUDY / rel_path
        if name == "p1" and p1_file:
            raw = p1_file.read_bytes()
            revision = "override"
        elif (pins or {}).get(name, {}).get("revision", "workspace") not in {"workspace", "override"}:
            revision = pins[name]["revision"]
            raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path.as_posix()}"])
        elif git_snapshots:
            ref = BRANCH if stage == 0 else f"{BRANCH}-p{stage}"
            revision = subprocess.check_output(
                ["git", "-C", str(repo), "rev-parse", ref], text=True
            ).strip()
            raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path.as_posix()}"])
        else:
            raw = (repo / path).read_bytes()
            revision = "workspace"
        digest = sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
        sources[name] = list(csv.DictReader(StringIO(raw.decode("utf-8-sig"))))
        manifest[name] = {"source": path.as_posix(), "source_sha256": digest,
                          "bytes_sha256": sha256(raw).hexdigest(), "revision": revision,
                          "rows": len(sources[name])}
    return sources, manifest


def base_row(row, metadata, case_id, solver, mode_scope, series):
    return {
        "angle_deg": float(row["angle_deg"]), "solver": solver,
        "mode_scope": mode_scope, "grid_um": float(row["grid_um"]),
        "step_um": number(row.get("step_um")), "case_id": case_id, "series": series,
        "source": metadata["source"], "source_sha256": metadata["source_sha256"],
        "pair_monitor_sha256": row.get("pair_monitor_sha256"),
        "control_monitor_sha256": row.get("control_monitor_sha256"),
        "pair_evidence": row.get("pair_evidence"), "control_evidence": row.get("control_evidence"),
        "evidence_revision": metadata["revision"],
    }


def xt_row(common, direction, status, observed=None, threshold=None, blank=None, tail=None, distance=None):
    """Keep absolute values, the resolution threshold, and blanks separate."""
    return {
        **common, "direction": direction, "distance_um": distance,
        "candidate_db": observed if status in XT_RESOLVED else None,
        "observed_db": observed, "conditional_threshold_db": threshold,
        "blank_power_ratio": blank, "tail_floor_power_ratio": tail, "status": status,
    }


def extract(sources, manifest):
    native = []
    xt = []
    seen = set()
    attempts = {}
    p1_audits = {(r["case_id"], r["port"], r["scope"]): r for r in sources["p1_fit_audit"]
                 if float(r["distance_um"]) == 10 and r["matched_native_verified"] == "True"}
    for row in sources["p0_attempts"]:
        if row["status"] == "success":
            attempts.setdefault(row["case_id"], {})[row["variant"]] = row["input_sha256"]
    for name in ("p1", "p0"):
        for r in sources[name]:
            if float(r["distance_um"]) != 10 or r["scope"] not in FULLWAVE_SCOPE:
                continue
            # P1 labels the nominal extraction recipe, including exact P0 reuses.
            canonical = name == "p0" or r["series"] == (
                f"fullwave_g{float(r['grid_um']):.2f}_p0_auto_ct150_center10"
            )
            if not canonical:
                continue
            key = (float(r["angle_deg"]), float(r["grid_um"]), r["port"], r["scope"])
            if key in seen:
                if name == "p1":
                    raise ValueError(f"Duplicate nominal P1 observation: {key}")
                continue
            seen.add(key)
            series = f"fullwave_{float(r['grid_um']):.2f}_center10"
            common = base_row(r, manifest[name], r["case_id"], "FullWAVE", FULLWAVE_SCOPE[r["scope"]], series)
            common.update(native_origin=r.get("source") or r["case_status"],
                          pair_input_sha256=attempts.get(r["case_id"], {}).get("pair"),
                          control_input_sha256=attempts.get(r["case_id"], {}).get("control"))
            audit = p1_audits.get((r["case_id"], r["port"], r["scope"])) if name == "p1" else None
            if name == "p1" and not audit:
                raise ValueError(f"P1 center row lacks matched native audit: {r['case_id']}, {r['port']}, {r['scope']}")
            if audit:
                if (audit["status"] != r["status"] or
                        number(audit["excess_il_db"]) != number(r["excess_il_db"]) or
                        number(audit["xt_candidate_db"]) != number(r["xt_candidate_db"]) or
                        number(audit["conditional_xt_threshold_db"]) != number(r["conditional_xt_threshold_db"])):
                    raise ValueError(f"P1 audit disagrees with the center table: {r['case_id']}")
                for role in ("pair", "control"):
                    common.update({f"{role}_input_sha256": audit[f"{role}_input_sha256"],
                                   f"{role}_monitor_sha256": audit[f"{role}_native_tmn_sha256"],
                                   f"{role}_evidence": audit[f"{role}_evidence_path"]})
            status = r["status"]
            if r["port"] == "P2":
                valid = status == "relative_candidate"
                even = common["angle_deg"] in CANONICAL_ANGLES or name == "p1"
                use = "fit_native" if valid and even else "context"
                if not valid:
                    use = "quality_reject"
                native.append({**common, "use": use, "status": status, "distance_um": 10.0,
                               "value_db": number(r["excess_il_db"]) if valid else None,
                               "tail_sensitivity_db": number(r["tail_delta_db"]) if valid else None,
                               "native_input_overlap_min": number(r["native_input_overlap_min"])})
                if common["mode_scope"] == "guided_6mode_fullwave":
                    for direction in ("P3", "P4"):
                        xt.append(xt_row(common, direction, "unavailable_calibrated_vector_scope" if valid
                                         else status, distance=10.0))
            elif r["port"] in {"P3", "P4"}:
                xt.append(xt_row(common, r["port"], status, number(r["xt_candidate_db"]),
                                 number(r["conditional_xt_threshold_db"]),
                                 number((audit or r).get("control_tail_ratio")), distance=10.0))

    for name in ("bpm", "bpm_neighbors", "bpm_controls"):
        for r in sources[name]:
            if r["state"] != "paired_native":
                continue
            for prefix, scope in BPM_SCOPE.items():
                series = "beamprop_nominal" if name != "bpm_controls" else "beamprop_controls"
                case_id = f"a{r['angle_deg']}_{r['stage']}"
                common = base_row(r, manifest[name], case_id, "BeamPROP", scope, series)
                angle = common["angle_deg"]
                use = "fit_native" if name == "bpm" and angle >= 5 else "small_angle_observation"
                if name == "bpm_neighbors" and angle >= 5:
                    use = "targeted_holdout"
                elif name == "bpm_controls":
                    use = "numerical_control"
                common.update(native_origin=r["pair_status"], stage=r["stage"],
                              boundary=r["boundary"], pade_order=r["pade_order"],
                              pad_um=r["pad_um"], grid_shift_fraction_xy=r["grid_shift_fraction_xy"])
                native.append({**common, "use": use, "status": r["state"],
                               "distance_um": None, "value_db": float(r[f"{prefix}_extra_il_db"]),
                               "tail_sensitivity_db": number(r[f"{prefix}_tail_span_il_db"]),
                               "change_from_nominal_db": number(r.get(f"{prefix}_change_from_baseline_db"))})
                if name != "bpm_controls":
                    floor = number(r[f"{prefix}_p3_floor_power"])
                    threshold = 10 * log10(10 * floor) if floor and floor > 0 else None
                    xt.append(xt_row(common, "P3", r[f"{prefix}_p3_status"],
                                     number(r[f"{prefix}_p3_candidate_db"]), threshold,
                                     number(r[f"{prefix}_p3_blank_power"]),
                                     number(r[f"{prefix}_p3_tail_span_power"])))
                    xt.append(xt_row(common, "P4", r["p4_status"]))

    # Preserve P4 alternate port planes as controls, without duplicating the nominal center plane.
    for r in sources["cross_solver"]:
        if r["quantity"] != "fundamental_directional_XT" or r["distance_um"] == "10":
            continue
        for tag in ("024", "018"):
            grid = int(tag) / 100
            common = base_row({"angle_deg": 40, "grid_um": grid}, manifest["cross_solver"],
                              f"p4_a40_g{grid:.2f}", "FullWAVE", "fundamental", "fullwave_port_control")
            xt.append(xt_row(common, r["port"], r[f"fullwave_{tag}_status"],
                             number(r[f"fullwave_{tag}_db"]), number(r[f"fullwave_{tag}_floor_db"]),
                             distance=float(r["distance_um"])))

    keys = ("solver", "grid_um", "angle_deg", "mode_scope", "series", "case_id")
    order = lambda row: tuple(row[key] for key in keys)
    return sorted(native, key=order), sorted(xt, key=lambda row: (order(row), row["direction"]))


def sensitivity_rows(native, sources):
    """Project observed changes only within matched solver and modal scope."""
    result = []
    nominal = {(r["angle_deg"], r["grid_um"], r["mode_scope"]): r for r in native
               if r["solver"] == "FullWAVE" and r["use"] == "fit_native"}
    for r in native:
        if r["use"] == "fit_native" and r["tail_sensitivity_db"] is not None:
            result.append({"solver": r["solver"], "mode_scope": r["mode_scope"], "grid_um": r["grid_um"],
                           "angle_deg": r["angle_deg"], "control": "monitor_tail",
                           "abs_change_db": abs(r["tail_sensitivity_db"]), "source": r["source"]})
        elif r["use"] == "numerical_control" and r["change_from_nominal_db"] is not None:
            result.append({"solver": "BeamPROP", "mode_scope": r["mode_scope"], "grid_um": 0.25,
                           "angle_deg": r["angle_deg"], "control": r["stage"],
                           "abs_change_db": abs(r["change_from_nominal_db"]), "source": r["source"]})
    for (angle, grid, scope), r in nominal.items():
        compare = 0.12 if grid == 0.10 else 0.10
        other = nominal.get((angle, compare, scope))
        if other:
            result.append({"solver": "FullWAVE", "mode_scope": scope, "grid_um": grid, "angle_deg": angle,
                           "control": f"same_config_grid_{compare:.2f}",
                           "abs_change_db": abs(r["value_db"] - other["value_db"]), "source": other["source"]})
    for r in sources["port_spans"]:
        if (r["port"] == "P2" and r["scope"] in FULLWAVE_SCOPE and r["available_span_db"]
                and int(r["observed_planes"]) >= 2):
            result.append({"solver": "FullWAVE", "mode_scope": FULLWAVE_SCOPE[r["scope"]],
                           "grid_um": float(r["grid_um"]), "angle_deg": float(r["angle_deg"]),
                           "control": "observed_port_plane_span", "abs_change_db": float(r["available_span_db"]),
                           "source": (STUDY / SOURCES["port_spans"][1]).as_posix()})
    planes = {}
    for r in sources["cross_solver"]:
        if r["quantity"] == "fundamental_relative_IL":
            for tag in ("024", "018"):
                planes.setdefault(int(tag) / 100, []).append(float(r[f"fullwave_{tag}_db"]))
    for grid, loss in planes.items():
        result.append({"solver": "FullWAVE", "mode_scope": "fundamental",
                       "grid_um": grid, "angle_deg": 40.0, "control": "observed_port_plane_span",
                       "abs_change_db": max(loss) - min(loss),
                       "source": (STUDY / SOURCES["cross_solver"][1]).as_posix()})
    return result

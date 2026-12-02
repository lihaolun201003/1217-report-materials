"""Read-only independent inspection of P representative scalar evidence."""
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path

import psutil

HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
REPO = PHASE.parent.parent
SOURCE = {
    "bend": PHASE / "00_audit" / "EXPERIMENT_PRIORITY.json",
    "lift": PHASE / "F_s_bend_extension" / "coverage_matrix.csv",
    "cross": PHASE / "J_real_geometry_crossing" / "solver_frames_j.json",
}
NOMINAL = dict(wavelength_um=1.31, delta_n=0.0065, width_um=7.0, height_um=7.0)


def json_record(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode("utf-8")).hexdigest()


def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def validated_raw(path, current_sha):
    record = json_record(path)
    metadata = record["inputs"]
    if metadata["dependencies"]["driver_sha256"] != current_sha:
        return None
    payload_hash = record.pop("payload_sha256")
    assert payload_hash == digest(record), path
    assert record["input_key"] == digest(metadata), path
    assert metadata["dependencies"]["kernel_sha256"] == file_digest(PHASE / "B_planar_single_arc" / "local_b.py")
    assert metadata["dependencies"]["source_sha256"] == file_digest(SOURCE[metadata["kind"]])
    material_changes = {name for name, value in metadata["material"].items() if value != NOMINAL[name]}
    geometry_changes = set(metadata["parameters"])
    assert (len(material_changes) + len(geometry_changes)) == (metadata["label"] != "nominal")
    assert record["directional_xt_db"] is None and record["alpha_db_cm"] == 0, path
    for state in ("output", "straight"):
        powers = record[state]["modal_power"]
        from_amplitudes = [real * real + imag * imag for real, imag in record[state]["modal_amplitudes_re_im"]]
        assert all(math.isclose(a, b, abs_tol=1e-12) for a, b in zip(powers, from_amplitudes, strict=True))
        assert math.isclose(math.fsum(powers), record[state]["guided_power"], abs_tol=1e-12)
        assert 0.0 <= record[state]["fundamental_power"] <= record[state]["guided_power"] <= record[state]["domain_power"] + 5e-10
        assert record[state]["domain_power"] <= 1 + 5e-9
    for metric, db in record["contrast_db"].items():
        field = metric.removesuffix("_db") + "_power"
        numerator, denominator = (record[state][field] for state in ("output", "straight"))
        expected = (10 / math.log(10)) * (math.log(denominator) - math.log(numerator))
        assert math.isclose(db, expected, abs_tol=1e-12)
    return record


def audit_sources(raw):
    database = json_record(REPO / "experiments/variable_bend_radius_1024/00_baseline_frozen/routes_l3d.json")
    selected_routes = {r["route_id"]: r for r in database["routes"] if r["route_id"] in (5, 11)}
    primitive = selected_routes[5]["parts"][2]["primitives"][3]
    lift_info = selected_routes[11]["parts"][3]
    lift_expected = 1000 * lift_info["length_mm"] + 200
    bend_expected = 1000 * abs(primitive["sweep"]) * primitive["radius"] + 600
    j_case = next(row for row in json_record(PHASE / "J_real_geometry_crossing/geometry_cases.json")["cases"]
                  if row["scheme"] == "G4" and row["event_id"] == "662")
    assert j_case["path_a"]["native_primitive"]["kind"] == "line"
    assert j_case["path_a"]["position_mm"] == j_case["path_b"]["position_mm"]
    assert j_case["path_b"]["native_primitive"]["radius"] == 15.0
    a, b = (j_case[f"path_{branch}"]["tangent_native"] for branch in ("a", "b"))
    angle = math.degrees(math.atan2(a[0] * b[1] - a[1] * b[0], math.fsum(x * y for x, y in zip(a, b))))
    output = dict()
    for kind, expected in (("bend", bend_expected), ("lift", lift_expected), ("cross", 320.0)):
        record = raw.get((kind, "nominal", "base"))
        if record:
            assert math.isclose(record["length_um"], expected, abs_tol=1e-8)
            if kind == "lift":
                assert math.isclose(record["geometry"]["height_um"], 1000 * lift_info["dz_mm"], abs_tol=1e-8)
                assert math.isclose(record["geometry"]["axial_span_um"], 1000 * lift_info["footprint_mm"], abs_tol=1e-8)
            if kind == "cross":
                assert math.isclose(record["geometry"]["angle_deg"], angle, abs_tol=1e-8)
            output[kind] = dict(nominal_length_um=expected, exact_source_geometry_consistent=True)
    return output


def audit_comparators(raw):
    bend = next(row for row in rows(PHASE / "B_planar_single_arc/planar_single_arc_loss.csv")
                if row["radius_mm"] == "15" and row["angle_deg"] == "90")
    lift = next(row for row in rows(PHASE / "F_s_bend_extension/frozen_A_raw_power.csv")
                if row["height_um"] == "50")
    cross = next(row for row in rows(PHASE / "J_real_geometry_crossing/curvature_effect_validation.csv")
                 if row["scheme"] == "G4" and row["event_id"] == "662" and row["traversal"] == "A_forward"
                 and row["variant"] == "aligned" and row["mode_scope"] == "fund"
                 and row["port_selection"] == "end")
    references = {
        "bend": (bend["fundamental_loss_db"], "B converged forward scalar, matched port length"),
        "lift": (lift["lfund_db"], "F accepted BeamPROP scalar nominal cell"),
        "cross": (cross["real_excess_il_db"], "J BeamPROP scalar engineering candidate, different port planes and discretization"),
    }
    return {kind: dict(previous_fundamental_db=float(valor), previous_scope=scope,
                       scalar_fundamental_db=rec["contrast_db"]["fundamental_db"],
                       signed_scalar_minus_previous_db=rec["contrast_db"]["fundamental_db"] - float(valor))
            for kind, (valor, scope) in references.items()
            if (rec := raw.get((kind, "nominal", "base")))}


def audit_summary(summary, raw):
    metrics = ("fundamental_db", "guided_db", "domain_db")
    assert len(summary) % len(metrics) == 0
    grades = Counter()
    for rec in summary:
        kind, label, metric = (rec[key] for key in ("structure", "scenario", "metric"))
        assert metric in metrics and rec["v2_admitted"] == "False"
        grade = rec["evidence_grade"]
        grades[grade] += 1
        fetch = lambda name, level: raw.get((kind, name, level))
        nominal = fetch("nominal", "base")
        base = fetch(label, "base")
        if not base:
            assert grade == "E" and not rec["base_db"]
            continue
        gain = lambda val: val["contrast_db"][metric]
        assert rec["input_key"] == base["input_key"]
        assert math.isclose(float(rec["base_db"]), gain(base), abs_tol=1e-12)
        if not nominal:
            continue
        response = gain(base) - gain(nominal)
        assert math.isclose(float(rec["delta_vs_nominal_db"]), response, abs_tol=1e-12)
        grid_0, grid_1 = (fetch(name, "grid") for name in ("nominal", label))
        step, window = (fetch("nominal", level) for level in ("step", "window"))
        if not all((grid_0, grid_1, step, window)):
            assert grade in ("D", "E")
            continue
        numerical = abs(gain(step) - gain(nominal)) + abs(gain(window) - gain(nominal))
        numerical += abs(gain(grid_1) - gain(grid_0) - response) if label != "nominal" else abs(gain(grid_0) - gain(nominal))
        assert math.isclose(float(rec["sampled_numerical_change_db"]), numerical, abs_tol=1e-12)
        if metric == "guided_db" and len(base["neff_paraxial"]) != len(nominal["neff_paraxial"]):
            assert grade == "D"
        if kind == "cross" and metric == "domain_db":
            assert grade == "D"
        if grade == "B":
            assert numerical <= .005 and (label == "nominal" or abs(response) >= max(.005, 3 * numerical))
    return grades


def main():
    stage = json_record(HERE / "geometry_run_status.json")
    assert stage["active"] is False and stage["execution_pid"] is None
    source_name = HERE / "geometry_sensitivity.py"
    current = file_digest(source_name)
    raw = {}
    stale = 0
    for path in sorted((HERE / "geometry_cases").glob("*.json")):
        record = validated_raw(path, current)
        if record is None:
            stale += 1
            continue
        identity = record["inputs"]
        key = identity["kind"], identity["label"], identity["tier"]
        assert key not in raw
        raw[key] = record
    source_values = audit_sources(raw)
    summary = list(rows(HERE / "geometry_sensitivity.csv"))
    grades = audit_summary(summary, raw)
    comparators = audit_comparators(raw)
    monitoring = list(rows(HERE / "geometry_resource_usage.csv"))
    assert len(raw) == stage["raw_count"] and stage["v2_admitted"] == 0
    matching_workers = [p.pid for p in psutil.process_iter(["name", "cmdline"])
                        if p.info["name"] and p.info["name"].lower() == "python.exe"
                        and any(token.endswith("geometry_sensitivity.py") for token in (p.info["cmdline"] or []))]
    assert not matching_workers
    output = dict(stage="P", arithmetic_validated=True, current_raw_records=len(raw),
                  planned_expanded_raw_records=62, expanded_plan_complete=len(raw) == 62 and len(summary) == 84,
                  source_sha256={kind: file_digest(path) for kind, path in SOURCE.items()},
                  historical_pilot_records_excluded=stale, summary_rows=len(summary),
                  grades=grades, verified_source_geometry=source_values,
                  previous_solver_references=comparators, resource_sample_count=len(monitoring),
                  peak_sampled_cpu_pct=max(float(row["cpu_percent"]) for row in monitoring),
                  lowest_sampled_available_memory_bytes=min(int(row["available_bytes"]) for row in monitoring),
                  peak_sampled_geometry_worker_rss_bytes=max(int(row["rss_bytes"]) for row in monitoring),
                  lowest_sampled_free_disk_bytes=min(int(row["free_disk_bytes"]) for row in monitoring),
                  solver_worker_active=False, v2_admitted=0,
                  limits="Quantifies sampled spread only. Through-port forward scalar observables, no calibrated vector scattering.",
                  output_sha256={name: file_digest(HERE / name) for name in ("geometry_sensitivity.csv", "geometry_sensitivity.py",
                                                                          "geometry_run_status.json", "geometry_resource_usage.csv")})
    path = HERE / "geometry_verification.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()


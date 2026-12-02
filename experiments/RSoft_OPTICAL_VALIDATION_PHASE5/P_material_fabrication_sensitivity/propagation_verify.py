"""Independently verify P6 power, route geometry, summaries and prior-source agreement."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median, quantiles

HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
GEOMETRY = PHASE / "00_audit" / "REAL_GEOMETRY_REQUIREMENTS.csv"
M_DIR = PHASE / "M_single_channel_budget"
M_TABLE = M_DIR / "board_per_route_loss_v2.csv"
FINAL = PHASE.parent / "RSoft_FINAL" / "board_results" / "board_per_route_final.csv"
RAW = HERE / "propagation_per_route.csv"
SUMMARY = HERE / "propagation_summary.csv"
OUTPUT = HERE / "propagation_verification.json"
ALPHAS = {0.03, 0.04, 0.05, 0.06, 0.07}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            yield reader.line_num, row


def require(test, description):
    if not test:
        raise ValueError(description)


def primitive_length(row):
    members = json.loads(row["members"])
    kind = row["record_type"]
    require(kind == members["kind"], "Primitive kind differs from its geometry")
    if kind == "line":
        xy = math.dist(members["p0"], members["p1"])
        return math.hypot(xy, float(row["z_b_mm"]) - float(row["z_a_mm"]))
    if kind == "arc":
        return abs(members["sweep"]) * members["radius"]
    horizontal = math.dist(members["start"], members["end"])
    vertical = abs(members["z1"] - members["z0"])
    return 4.0 * members["radius_mm"] * math.atan2(vertical, horizontal)


def verify():
    f_path = PHASE / "F_s_bend_extension" / "F_verification.json"
    f_evidence = json.loads(f_path.read_text(encoding="utf-8-sig"))
    m_evidence = json.loads((M_DIR / "M_verification.json").read_text(encoding="utf-8-sig"))
    hashes = {str(path.relative_to(PHASE.parent)): sha256(path)
              for path in (GEOMETRY, M_TABLE, FINAL, RAW, SUMMARY)}
    require(hashes[str(GEOMETRY.relative_to(PHASE.parent))]
            == f_evidence["source_sha256"][GEOMETRY.name], "A source hash differs from F")
    require(hashes[str(M_TABLE.relative_to(PHASE.parent))]
            == m_evidence["hashes_checked"][M_TABLE.name], "M source hash mismatch")

    declared = {}
    primitives = defaultdict(list)
    for line, row in rows(GEOMETRY):
        key = row["scheme"], row["route_a"]
        kind = row["record_type"]
        if kind in {"line", "arc", "transition"}:
            primitives[key].append(primitive_length(row))
        elif kind == "route":
            require(key not in declared, f"Duplicate A route {key}")
            declared[key] = float(row["length_mm"]), line
    require(set(primitives) == set(declared), "A primitive and declared rosters differ")
    require(len(declared) == 7168, "Expected 7,168 physical routes")
    lengths = {key: math.fsum(parts) for key, parts in primitives.items()}
    geometry_error = max(abs(lengths[key] - declared[key][0]) for key in lengths)
    require(geometry_error < 1e-8, f"Primitive Euclidean/arc length deviation {geometry_error}")

    m_routes = {}
    for _, row in rows(M_TABLE):
        if row["scenario"] == "M0_to_M0" and row["geometry_status"] == "physical_typed_3d":
            key = row["scheme"], row["route_id"]
            require(key not in m_routes, f"Duplicate M route {key}")
            m_routes[key] = float(row["path_length_3d_mm"]), float(row["nominal_propagation_db"])
    require(set(m_routes) == set(lengths), "M and A physical route rosters differ")
    m_length_error = max(abs(lengths[key] - value[0]) for key, value in m_routes.items())
    m_nominal_error = max(abs(value[1] - lengths[key] / 200) for key, value in m_routes.items())
    require(m_length_error < 1e-8 and m_nominal_error < 1e-10, "M length or nominal loss mismatch")

    final_nominal_errors = []
    for _, row in rows(FINAL):
        key = "G4", row["route_id"]
        expected = declared[key][0]
        require(abs(float(row["length_mm"]) - expected) < 1e-8,
                f"FINAL G4 route length mismatch {key}")
        final_nominal_errors.append(abs(float(row["propagation_db"]) - expected / 200))
    require(len(final_nominal_errors) == 1024 and max(final_nominal_errors) < 1e-10,
            "FINAL nominal propagation comparison failed")

    seen = set()
    loss_error = delta_error = transmission_error = 0.0
    by_group = defaultdict(list)
    for _, row in rows(RAW):
        key = row["scheme"], row["route_id"]
        alpha = float(row["alpha_db_cm"])
        record = (*key, alpha)
        require(alpha in ALPHAS and record not in seen, f"Bad or repeated scenario {record}")
        seen.add(record)
        length, source_line = declared[key]
        require(float(row["length_3d_mm"]) == length and int(row["A_geometry_line"]) == source_line,
                f"Raw geometry identity mismatch for {key}")
        path_cm = lengths[key] / 10
        loss = float(row["propagation_loss_db"])
        delta = float(row["delta_vs_nominal_db"])
        transmission = float(row["propagation_transmission_linear"])
        t_ref = math.exp(-math.log(10) * alpha * path_cm / 10)
        loss_error = max(loss_error, abs(loss + 10 * math.log10(t_ref)))
        delta_error = max(delta_error, abs(delta - loss + m_routes[key][1]))
        transmission_error = max(transmission_error, abs(transmission - t_ref))
        by_group[(key[0], alpha)].append((length, loss, delta))
    require(len(seen) == len(lengths) * len(ALPHAS), "Per-route alpha scenarios incomplete")
    require(max(loss_error, delta_error, transmission_error) < 1e-10, "Raw power check failed")

    checked_groups = set()
    summary_error = 0.0
    for _, row in rows(SUMMARY):
        group = row["scheme"], float(row["alpha_db_cm"])
        values = by_group[group]
        require(group not in checked_groups, f"Duplicate summary group {group}")
        checked_groups.add(group)
        require(len(values) == int(row["n_routes"]), f"Wrong count in group {group}")
        for prefix, column in zip(("length_3d_mm", "propagation_db", "delta_vs_nominal_db"),
                                  zip(*values)):
            expected = {
                "min": min(column), "mean": mean(column), "median": median(column),
                "p95": quantiles(column, n=20, method="inclusive")[18], "max": max(column),
            }
            for metric, number in expected.items():
                summary_error = max(summary_error, abs(float(row[f"{prefix}_{metric}"]) - number))
    require(checked_groups == set(by_group) and len(by_group) == 45, "Summary groups incomplete")
    require(summary_error < 1e-11, f"Summary statistics differ by {summary_error}")

    evidence = {
        "status": "verified_analytic_conditional",
        "scope": "propagation only, frozen modeled 3D route geometry, hypothetical common alpha",
        "nominal_alpha_db_cm": 0.05,
        "alpha_scenarios_db_cm": sorted(ALPHAS),
        "physical_routes": len(lengths),
        "source_primitives": sum(len(parts) for parts in primitives.values()),
        "layouts": len({k[0] for k in lengths}),
        "per_route_scenarios": len(seen),
        "summary_groups": len(checked_groups),
        "geometry_max_recalculation_abs_mm": geometry_error,
        "m_length_max_abs_mm": m_length_error,
        "m_nominal_max_abs_db": m_nominal_error,
        "final_g4_routes_checked": len(final_nominal_errors),
        "final_g4_nominal_max_abs_db": max(final_nominal_errors),
        "p6_loss_max_recalculation_abs_db": loss_error,
        "p6_delta_max_recalculation_abs_db": delta_error,
        "p6_linear_transmission_max_abs": transmission_error,
        "p6_summary_max_recalculation_abs": summary_error,
        "excluded_layouts": {"512_E0": "missing physical 3D geometry",
                             "512_best": "byte-identical alias of 512_E4"},
        "alpha_measurement_uncertainty_db_cm": None,
        "v2_admissions": 0,
        "solvers_started": 0,
        "sha256": {key.replace("\\", "/"): value for key, value in hashes.items()},
    }
    temp = OUTPUT.with_suffix(".json.tmp")
    temp.write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
    temp.replace(OUTPUT)
    print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    verify()

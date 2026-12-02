"""Verify and archive the Phase 4 engineering budgets without calling RSoft."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil

import numpy as np


FINAL = Path(__file__).resolve().parents[1]
PHASE4 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE4"
SCHEMES = ("G4", "variable_radius", "G5", "G6", "G7")
SCOPES = ("fund", "guided")
FILES = [
    "board_per_route_final.csv", "board_summary.json", "crossing_event_mapping.csv",
    "board_direct_crosstalk_matrix.npz", "board_crosstalk_validity_mask.npz",
    "scheme_comparison.csv", "05_board_prediction/coverage.csv",
    "05_board_prediction/adjacent_layer_parallel_scenario.csv",
    "04_geometry_mapping/G4_parallel_neighbours.csv",
    "06_scheme_comparison/summary.json",
] + [
    f"04_geometry_mapping/{scheme}_{suffix}"
    for scheme in SCHEMES for suffix in ("geometry.json", "events.csv")
] + [f"06_scheme_comparison/{scheme}_routes.csv" for scheme in SCHEMES]


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def close(actual, expected):
    if not np.allclose(actual, expected, rtol=1e-10, atol=1e-15, equal_nan=True):
        raise ValueError("Mismatched numeric result")


def stats(values):
    return dict(zip(
        ("min", "mean", "median", "p95", "p99", "max"),
        map(float, (np.min(values), np.mean(values), np.median(values),
                    np.percentile(values, 95), np.percentile(values, 99), np.max(values))),
    ))


def verify(path):
    summary = read_json(path / "board_summary.json")
    rows = table(path / "board_per_route_final.csv")
    ids = [int(r["route_id"]) for r in rows]
    assert ids == list(range(1, 1025))
    events = table(path / "crossing_event_mapping.csv")
    geometry = read_json(path / "04_geometry_mapping/G4_geometry.json")
    physical_events = table(path / "04_geometry_mapping/G4_events.csv")
    assert len(physical_events) == int(summary["events"]) == 1283
    assert len(events) == int(summary["directed_events"]) == 2566
    unordered_pairs = {tuple(sorted((r["route_a"], r["route_b"]))) for r in physical_events}
    assert len(unordered_pairs) == 1221
    assert Counter(r["structure"] for r in physical_events) == {
        "line_line": 136, "line_arc": 751, "arc_arc": 396}
    assert sum(len(r["elevation"]) for r in geometry["routes"].values()) == 1950
    lengths = np.array([float(r["length_mm"]) for r in rows])
    assert round(float(lengths.sum()), 6) == 156597.221522
    close([float(row["propagation_db"]) for row in rows], lengths * 0.005)
    metrics = {"length_mm": float(lengths.sum()), "scopes": {}}
    with np.load(path / "board_direct_crosstalk_matrix.npz") as matrices, np.load(
        path / "board_crosstalk_validity_mask.npz"
    ) as masks:
        np.testing.assert_array_equal(matrices["route_ids"], ids)
        np.testing.assert_array_equal(masks["route_ids"], ids)
        for scope in SCOPES:
            counts = np.zeros((1024, 1024), dtype=np.uint16)
            absent = counts.copy()
            partial = np.full(counts.shape, np.nan)
            crossing = np.zeros(1024)
            for event in events:
                i = int(event["source_route"]) - 1
                j = int(event["destination_route"]) - 1
                counts[i, j] += 1
                crossing[i] += float(event[f"{scope}_il_db"])
                raw = event[f"{scope}_xt_power_out"]
                if not raw:
                    absent[i, j] += 1
                    continue
                local = float(event[f"{scope}_xt_local_db"])
                distance = float(event["source_s_mm"]) + lengths[j] - float(event["destination_s_mm"])
                power = 10 ** ((local - distance * 0.005) / 10)
                close(power, float(raw))
                partial[i, j] = np.nansum([partial[i, j], power])
            measured = (counts > 0) & (absent == 0)
            for field, expected in (("total_count", counts), ("missing_count", absent),
                                    ("valid", measured), ("has_crossing", counts > 0),
                                    ("missing", absent > 0)):
                np.testing.assert_array_equal(masks[f"{scope}_{field}"], expected)
            close(matrices[f"{scope}_partial_power"], partial)
            close(matrices[f"{scope}_power"], np.where(measured, partial, np.nan))
            covered = int(counts.sum() - absent.sum())
            assert covered == summary[f"{scope}_xt_covered_events"]
            assert int(measured.sum()) == summary[f"{scope}_xt_complete_pairs"]
            columns = ["propagation_db", "planar_envelope_db", f"{scope}_s_bend_db",
                       f"{scope}_crossing_covered_db"]
            close([float(r[columns[-1]]) for r in rows], crossing)
            parts = np.array([[float(r[k]) for k in columns] for r in rows])
            total = parts.sum(axis=1)
            close([float(r[f"{scope}_total_engineering_db"]) for r in rows], total)
            metrics["scopes"][scope] = {
                "summary": stats(total), "worst_route_id": ids[int(total.argmax())],
                "worst_route_terms_db": dict(zip(columns, map(float, parts[total.argmax()]))),
                "mean_terms_db": dict(zip(columns, map(float, parts.mean(axis=0)))),
                "xt_event_coverage": covered, "xt_complete_ordered_pairs": int(measured.sum()),
            }
            for key, value in stats(total).items():
                close(value, summary[f"{scope}_loss"][key])

    for scheme in table(path / "scheme_comparison.csv"):
        name = scheme["geometry"]
        scheme_rows = table(path / f"06_scheme_comparison/{name}_routes.csv")
        scheme_events = table(path / f"04_geometry_mapping/{name}_events.csv")
        assert len(scheme_rows) == 1024
        assert len(scheme_events) == int(scheme["events"])
        close(min(float(r["angle_deg"]) for r in scheme_events), float(scheme["min_angle_deg"]))
        for scope in SCOPES:
            for key, value in stats([float(r[f"{scope}_total_engineering_db"]) for r in scheme_rows]).items():
                close(value, float(scheme[f"{scope}_loss_{key}"]))
            for side in ("lo", "hi"):
                mean = np.mean([float(r[f"{scope}_loss_stress_{side}_db"]) for r in scheme_rows])
                close(mean, float(scheme[f"{scope}_mean_stress_{side}_db"]))
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase4", type=Path, default=PHASE4)
    parser.add_argument("--check", action="store_true", help="validate the existing archive")
    args = parser.parse_args()
    archive = FINAL / "board_results"
    if args.check:
        verify(archive)
        sources = read_json(archive / "source_manifest.json")
        for name, item in sources.items():
            assert hashlib.sha256((archive / name).read_bytes()).hexdigest() == item["sha256"]
        print("Board budgets, matrix/masks, five schemes and source hashes verified.")
        return
    metrics = verify(args.phase4)
    sources = {}
    for name in FILES:
        source = args.phase4 / name
        dest = archive / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
        sources[name] = {"source": f"experiments/RSoft_OPTICAL_VALIDATION_PHASE4/{name}",
                         "sha256": hashlib.sha256(source.read_bytes()).hexdigest()}
    for filename, payload in (("source_manifest.json", sources), ("verified_metrics.json", metrics)):
        (archive / filename).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(metrics, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

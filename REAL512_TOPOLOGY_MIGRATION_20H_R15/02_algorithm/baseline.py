"""Materialize E0 artifacts from the frozen imported CAD evidence."""
from __future__ import annotations

from collections import Counter
import math

from common import *


def main():
    destination = stage("E0")
    frozen_metrics = read_json(IMPORT / "baseline_metrics.json")
    imported = read_json(IMPORT / "validation.json")
    geometry = read_json(IMPORT / "real_512_original_geometry.json")
    b = frozen_metrics["overall_same_layer"]
    csv = read_csv(IMPORT / "baseline_contacts.csv")
    events = [row for row in csv if row["scope"] in ("layer1", "layer2") and row["class_name"] == "crossing"]
    routes = read_csv(IMPORT / "baseline_per_route.csv")
    assert sum(int(r["crossing"]) for r in routes) == 2 * len(events)
    assert len(events) == b["inter_route_contacts"]["crossing"] == 30542
    angle = [float(row["angle_deg"]) for row in events]
    radii = [p["radius"] for r in geometry["routes"] for p in r["primitives"] if p["kind"] == "arc"]
    bend = sum(math.degrees(abs(p["sweep"])) for r in geometry["routes"]
               for p in r["primitives"] if p["kind"] == "arc")
    source_paths = ["baseline_metrics.json", "real_512_original_geometry.json", "validation.json",
                    "baseline_contacts.csv", "baseline_per_route.csv"]
    inputs = {name: sha(IMPORT / name) for name in source_paths}
    json_out(destination / "routes_l3d.json", dict(
        schema="cad_original_geometry_reference", units="mm", input_fingerprint=None,
        physical_z_known=False, source_geometry="../" * 3 +
        "real_engineering_512_import/real_512_original_geometry.json",
        source_sha256=inputs["real_512_original_geometry.json"]))
    csv_out(destination / "crossing_events.csv", events)
    csv_out(destination / "per_route_metrics.csv", routes)
    layers = []
    for layer, values in frozen_metrics["by_layer"].items():
        layers.append(dict(source_layer=layer, z_mm=None, routes=values["routes"],
                           crossings=values["inter_route_contacts"]["crossing"],
                           crossing_pairs=values["inter_route_unique_pairs"]["crossing"]))
    csv_out(destination / "per_layer_metrics.csv", layers)
    csv_out(destination / "layer_assignment.csv",
            [dict(route_id=r["route_id"], source_layer=r["source_layer"], z_mm=None) for r in routes])
    cross = dict(events=len(events), pairs=b["inter_route_unique_pairs"]["crossing"],
                 projected_cross_height_events=None,
                 projected_cross_source_layer_events=frozen_metrics["inter_layer_projection_only"]["contacts"]["crossing"],
                 per_route=b["crossings_per_route"], angles_deg=b["crossing_angles_deg"],
                 angles_below={str(n): sum(x < n for x in angle) for n in (10, 20, 30, 45)},
                 angles_histogram=b["crossing_angle_bins_deg"])
    json_out(destination / "crossing_stats.json", cross)
    transitions = dict(logical=None, rises=None, falls=None, vertical_arcs=None,
                       source_layers=2, reason="CAD来源层没有物理Z；无升降验收数据")
    json_out(destination / "transition_stats.json", transitions)
    csv_out(destination / "optimization_history.csv",
            [dict(status="not_applicable", reason="inherited CAD baseline, no rerouting")])
    json_out(destination / "runtime.json", dict(seconds=None, stop="frozen prior CAD baseline"))
    summary = dict(stage="E0", routed=512, routes=512, complete=True,
                   input_fingerprint=None, geometry_pass=None, final_legal_full=None,
                   used_heights=None, length_mm=b["total_mm"],
                   inside_mm=b["inside_mm"], length=b["lengths_mm"], min_radius_mm=min(radii),
                   min_3d_mm=None, min_non_crossing_mm=None,
                   original_near_disjoint_mm=b["near_disjoint_centerline_mm"]["min"],
                   arc_count=len(radii), absolute_bend_deg=bend, **cross, **transitions)
    json_out(destination / "validation.json", dict(stage="E0", passed=imported["passed"],
                                                   frozen_CAD_extraction_validation=True,
                                                   validated_under_migration_rules=False,
                                                   input_sha256=inputs, summary=summary))
    atomic_text(destination / "report.md", """# E0 原始工程基线

冻结的 CAD 源数据给出 512/512 路、30,542 次同来源层交叉、29,605 对交叉线路。原板面为 120 mm × 362 mm，总长度 170,537.272 mm，板内长度 119,327.663 mm，原始圆弧半径 8–20 mm。按 CAD 文件记录划分两个来源层，物理 Z 和制造配置未标定。已继承原导入验收；该验收覆盖 CAD 提取和基线复核。详见 [冻结基线](../../../real_engineering_512_import/baseline_metrics.json) 和 [导入验证](../../../real_engineering_512_import/validation.json)。
""")


if __name__ == "__main__":
    main()

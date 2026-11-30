"""Check the archived DXFs independently of the extraction module."""
from collections import Counter
import csv
import math

import ezdxf
from ezdxf.math import Vec3
import numpy as np
from shapely import box, LineString, STRtree

from experiment_io import CSV_FIELDS, ROOT, ROLES, SOURCES, read_csv, read_json, sha, write_json
from router_adapter import load, load_geometry
from four_side_1024.fanout1024.xyzrouter.route_state import heading_index

INPUT_HASHES = {
    1: "c2ce1caa1d7b9b13334ef1eba7e42068f3ca3b5cbc46abfdf2de1239fc930f97",
    2: "1fb351dcfc524452f204032927766d337acd9d28f40d735707e5adbe9c1a73fc",
}
SAMPLE_SAGITTA_MM = .0001


def need(condition, message):
    if not condition:
        raise ValueError(message)


def signature(entity):
    return tuple(tuple(map(float, p)) for p in entity.get_points())


def xy(vector):
    return vector.x, vector.y


def native_shape(entity):
    """Read ezdxf LINE/ARC virtual entities and orient them by native vertex order."""
    vertices = [Vec3(p[0], p[1], entity.dxf.elevation) for p in entity]
    pairs = [(i, a, b) for i, (a, b) in enumerate(zip(vertices, vertices[1:])) if a != b]
    virtual = [e for e in entity.virtual_entities()
               if e.dxftype() != "LINE" or e.dxf.start != e.dxf.end]
    need(len(pairs) == len(virtual), f"{entity.dxf.handle}: virtual primitive coverage")
    result = []
    for (i, a, b), e in zip(pairs, virtual):
        if e.dxftype() == "LINE":
            need(a.isclose(e.dxf.start) and b.isclose(e.dxf.end),
                 f"{entity.dxf.handle}:{i} native LINE order")
            direction = (b - a).normalize()
            result.append((i, e, [a, b], a.distance(b), direction, direction))
        else:
            reverse = a.distance(e.end_point) < a.distance(e.start_point)
            first, last = (e.end_point, e.start_point) if reverse else (e.start_point, e.end_point)
            need(a.distance(first) < 3e-8 and b.distance(last) < 3e-8,
                 f"{entity.dxf.handle}:{i} native ARC order")
            samples = list(e.flattening(SAMPLE_SAGITTA_MM))
            if reverse:
                samples.reverse()
            samples[0], samples[-1] = a, b
            center = e.ocs().to_wcs(e.dxf.center)
            normal = Vec3(e.dxf.extrusion)
            sign = -1 if reverse else 1
            directions = [sign * normal.cross(v - center).normalize() for v in (a, b)]
            magnitude = (e.dxf.end_angle - e.dxf.start_angle) % 360
            result.append((i, e, samples, e.dxf.radius * math.radians(magnitude), *directions))
    return result


def point_count(geometry):
    if geometry.is_empty:
        return 0
    if geometry.geom_type == "Point":
        return 1
    return sum(point_count(g) for g in getattr(geometry, "geoms", []))


def main():
    stages = []
    try:
        verify(stages)
    except Exception as exc:
        write_json(ROOT / "validation.json", dict(passed=False, checks=stages,
                   failure=f"{type(exc).__name__}: {exc}"))
        raise
    write_json(ROOT / "validation.json", dict(passed=True, checks=stages,
                production_3d_reroute_validated=False, manufacturing_legality=None))


def verify(checks):
    source = {}
    all_entities = {}
    outlines = {}
    for layer, name in SOURCES.items():
        path = ROOT / "original" / name
        need(sha(path) == INPUT_HASHES[layer], f"source SHA-256 mismatch: {name}")
        doc = ezdxf.readfile(path)
        need(doc.units == 4 and not doc.audit().errors, f"DXF audit: {name}")
        lines = doc.modelspace().query("LWPOLYLINE")
        source[layer] = {e.dxf.handle: (name, e) for e in lines if not e.closed}
        layouts = {layout.layout_key: layout.name for layout in doc.layouts}
        for block in doc.blocks:
            scope = layouts.get(block.layout_key, block.name)
            for e in block:
                all_entities[name, e.dxf.handle] = (scope, e.dxftype(), e.dxf.layer)
        closed = [e for e in lines if e.closed]
        need(len(closed) == 1 and len(closed[0]) == 4, f"CAD outline coverage: {name}")
        outlines[layer] = closed[0]
    need([len(g) for g in source.values()] == [256, 256], "Original route counts differ from 256+256")
    checks.append(dict(name="original_sha256_ezdxf_audit_and_open_entities", passed=True,
                       counts={str(k): len(v) for k, v in source.items()}, sha256=INPUT_HASHES))

    geometry = read_json(ROOT / "real_512_original_geometry.json")["routes"]
    links = read_csv(ROOT / "real_512_connections.csv")
    map_rows = read_csv(ROOT / "dxf_entity_mapping.csv")
    mapped_entities = {(r["source_file"], r["handle"]): (r["scope"], r["entity_type"], r["cad_layer"])
                       for r in map_rows}
    need(mapped_entities == all_entities and len(mapped_entities) == len(map_rows),
         "DXF layer, block or entity inventory mismatch")
    need(not any(r["classification"] == "unresolved" for r in map_rows),
         "Unresolved entities require confirmation")
    ports_list = read_csv(ROOT / "real_512_ports.csv")
    geometry_by_id = {str(r["route_id"]): r for r in geometry}
    link_by_id = {r["route_id"]: r for r in links}
    ports = {p["endpoint_id"]: p for p in ports_list}
    mapping = {r["route_id"]: r for r in map_rows if r["classification"] == "waveguide"}
    csv_partitions = []
    for layer in SOURCES:
        path = ROOT / f"real_256_layer{layer}.csv"
        rows = read_csv(path)
        need(len(rows) == 256 and all(int(mapping[r["route_id"]]["source_layer"]) == layer
                                     for r in rows), f"layer {layer}: wrong CSV partition")
        csv_partitions.extend(rows)
    combined_path = ROOT / "real_512_combined.csv"
    with combined_path.open(encoding="utf-8-sig", newline="") as file:
        need(tuple(csv.DictReader(file).fieldnames) == CSV_FIELDS, "Wrong router CSV header")
    rows = read_csv(combined_path)
    ids = {r["route_id"] for r in rows}
    need(rows == csv_partitions and ids == set(mapping) == set(geometry_by_id) == set(link_by_id),
         "CSV partitions, geometry, mapping and links disagree")
    need(len(ids) == len(rows) == len(geometry) == len(links) == 512, "Route ID duplicate or loss")
    need(sum(r["classification"] == "waveguide" for r in map_rows) == 512, "Mapping duplicated")
    need(len(ports) == len(ports_list) == 1024, "Port ID duplicate or loss")
    frames = read_json(ROOT / "coordinate_transform.json")["files"]
    need(len(frames) == 2, "Missing CAD frame")
    for layer, entity in outlines.items():
        frame = frames[SOURCES[layer]]
        vertices = signature(entity)
        xmin, xmax = min(p[0] for p in vertices), max(p[0] for p in vertices)
        ymin, ymax = min(p[1] for p in vertices), max(p[1] for p in vertices)
        need(frame["source_layer"] == layer and frame["physical_z_mm"] is None
             and frame["board_cad_bounds_mm"] == [xmin, ymin, xmax, ymax]
             and frame["board_engineering_bounds_mm"] == [0, 0, xmax - xmin, ymax - ymin],
             f"CAD board transform/bounds: {layer}")
        need(np.array_equal(np.asarray(frame["cad_to_engineering"])
                           @ np.asarray(frame["engineering_to_cad"]), np.eye(3)),
             f"CAD matrices are not inverses: {layer}")
    checks.append(dict(name="connectivity_csv_coverage_and_outline", passed=True,
        routes=512, explicit_ports=1024, audited_dxf_entities=len(all_entities),
        original_physical_z_known=False))

    read_routes, read_ports, read_bounds = load()
    geometries = load_geometry()
    for layer in SOURCES:
        subset, subset_ports, subset_bounds = load(ROOT / f"real_256_layer{layer}.csv")
        need(len(subset) == 256 and len(subset_ports) == 512 and layer in subset_bounds
             and {rec["source_layer"] for rec in subset.values()} == {layer},
             f"existing CSV reader and adapter subset: {layer}")
    port_usage, pairs, route_shapes = Counter(), set(), {}
    seen_handles, seen_physical_ports, zero_segments = set(), set(), []
    max_roundtrip, max_arc_xy, max_length_delta = 0.0, 0.0, 0.0
    for row in rows:
        rid = row["route_id"]
        route, con, mapped = geometry_by_id[rid], link_by_id[rid], mapping[rid]
        need({k: con[k] for k in CSV_FIELDS} == row, f"{rid}: connection columns")
        for key in ("source_file", "source_layer", "cad_layer", "handle"):
            need(str(route[key]) == con[key] == mapped[key], f"{rid}: provenance {key}")
        layer, handle = route["source_layer"], route["handle"]
        name, e = source[layer][handle]
        need(route["source_file"] == name and route["cad_layer"] == e.dxf.layer,
             f"{rid}: DXF entity identity")
        need((layer, handle) not in seen_handles, f"{rid}: duplicate handle")
        seen_handles.add((layer, handle))
        verts = signature(e)
        need(verts == tuple(map(tuple, route["vertices_xyseb"])), f"{rid}: CAD vertices changed")
        need(route["physical_z_mm"] is None and not con["physical_z_mm"], f"{rid}: assumed physical z")
        forward = np.asarray(frames[name]["cad_to_engineering"])
        inverse = np.asarray(frames[name]["engineering_to_cad"])
        local = [tuple((forward @ [v[0], v[1], 1])[:2]) for v in verts]
        for v, point in zip(verts, local):
            max_roundtrip = max(max_roundtrip, math.dist(v[:2], (inverse @ [*point, 1])[:2]))
        parts = route["primitives"]
        need(len(parts) == len(verts) - 1, f"{rid}: lost CAD segment")
        for i, p in enumerate(parts):
            need(p["cad_segment_index"] == i and tuple(p["p0"]) == local[i]
                 and tuple(p["p1"]) == local[i+1], f"{rid}: segment indexing/direction {i}")
            if local[i] == local[i+1]:
                need(p["kind"] == "line" and verts[i][4] == 0, f"{rid}: invalid degenerate arc")
                zero_segments.append((int(rid), handle, i))
        expected = native_shape(e)
        chain = geometries[int(rid)]
        need(len(expected) == len(chain.prims), f"{rid}: prepared primitive count")
        native_jumps = {}
        for first, second in zip(expected, expected[1:]):
            a, b = first[5], second[4]
            turn = math.degrees(math.atan2(a.cross(b).magnitude, a.dot(b)))
            if turn > 1e-4:
                native_jumps[second[0]] = turn
        imported_jumps = {j["cad_vertex_index"]: j["angle_deg"]
                          for j in route["continuity"]["tangent_jumps"]}
        need(native_jumps.keys() == imported_jumps.keys()
             and all(abs(v - imported_jumps[k]) < 1e-7 for k, v in native_jumps.items()),
             f"{rid}: tangent continuity")
        for (i, native, samples, nlength, t0, t1), prim in zip(expected, chain.prims):
            p = parts[i]
            need(p["kind"] == native.dxftype().lower(), f"{rid}: primitive type at {i}")
            if p["kind"] == "arc":
                c = native.ocs().to_wcs(native.dxf.center)
                sweep = math.radians((native.dxf.end_angle - native.dxf.start_angle) % 360)
                need(math.isclose(prim.radius, native.dxf.radius, abs_tol=1e-8)
                     and math.isclose(prim.sweep, math.copysign(sweep, verts[i][4]), abs_tol=1e-9),
                     f"{rid}: CAD arc radius or signed sweep at {i}")
                max_arc_xy = max(max_arc_xy, math.dist(prim.center, (forward @ [c.x, c.y, 1])[:2]))
            max_length_delta = max(max_length_delta, abs(prim.length - nlength))
            need(math.dist(prim.tangent(0), xy(t0)) < 1e-8 and math.dist(prim.tangent(1), xy(t1)) < 1e-8,
                 f"{rid}: prepared tangents at {i}")
        for role, vi, direction in (("source", 0, expected[0][4]), ("target", -1, expected[-1][5])):
            key = con[f"{role}_endpoint"]
            port = ports[key]
            port_usage[key] += 1
            physical_record = (layer, *verts[vi][:2])
            need(physical_record not in seen_physical_ports, f"{rid}: duplicate CAD endpoint")
            seen_physical_ports.add(physical_record)
            rid_int = int(rid)
            view = read_routes[rid_int]
            adapted_port = read_ports[key]
            need(port["route_id"] == rid and port["role"] == role and port["handle"] == handle
                 and int(port["source_layer"]) == layer and port["source_file"] == name
                 and not port["physical_z_mm"] and port["cad_layer"] == e.dxf.layer, f"{rid}: port provenance")
            need(tuple(float(port[f"cad_{a}_mm"]) for a in "xy") == verts[vi][:2]
                 and float(port["cad_z_mm"]) == e.dxf.elevation
                 and view[f"{role}_endpoint"] == key
                 and view[f"{role}_xy"] == adapted_port["routing_xy"] == local[vi],
                 f"{rid}: shifted or swapped endpoint {role}")
            need(math.dist(tuple(float(port[f"tangent_{a}"]) for a in "xy"), xy(direction)) < 1e-8
                 and math.dist(view[f"{role}_inward"], xy(direction if vi == 0 else -direction)) < 1e-8,
                 f"{rid}: wrong port direction")
            need(view["source_layer"] == layer and view["z_mm"] is None
                 and view["source_file"] == name and read_bounds[layer] == tuple(frames[name]["board_engineering_bounds_mm"]),
                 f"{rid}: adapter provenance/board")
        pair = frozenset(con[f"{role}_endpoint"] for role in ROLES)
        need(len(pair) == 2 and pair not in pairs, f"{rid}: duplicate port pair")
        pairs.add(pair)
        coords = [xy(v) for j, (_, _, samples, *_) in enumerate(expected)
                  for v in samples[int(j > 0):]]
        route_shapes[int(rid)] = (layer, LineString(coords))
        max_length_delta = max(max_length_delta,
            abs(route["length_mm"] - math.fsum(seg[3] for seg in expected)))
    need(set(port_usage) == set(ports) and set(port_usage.values()) == {1}, "Endpoint coverage")
    need(max(max_roundtrip, max_arc_xy, max_length_delta) < 1e-7, "CAD numerical cross-check")
    checks.append(dict(name="ordered_port_and_geometry_roundtrip_against_native_dxf", passed=True,
        max_xy_roundtrip_mm=max_roundtrip, max_arc_center_error_mm=max_arc_xy,
        max_length_error_mm=max_length_delta, preserved_degenerate_segments=zero_segments))
    checks.append(dict(name="pinned_g7_csv_reader_and_existing_geometry_contract", passed=True,
        routes=len(read_routes), ports=len(read_ports), prepared_routes=len(geometries),
        accepted_cardinal_headings=sum(heading_index(p["inward"]) in range(4) for p in read_ports.values()),
        legacy_fixed_lattice_entry_used=False))

    for layer, src in source.items():
        file = ROOT / "plots" / f"redrawn_layer{layer}_cad.dxf"
        doc = ezdxf.readfile(file)
        need(doc.units == 4 and not doc.audit().errors, f"redraw audit: {layer}")
        lines = doc.modelspace().query("LWPOLYLINE")
        need(Counter((e.dxf.layer, signature(e)) for e in lines if not e.closed)
             == Counter((e.dxf.layer, signature(e)) for _, e in src.values()), f"redraw raw signatures: {layer}")
        need([signature(e) for e in lines if e.closed] == [signature(outlines[layer])],
             f"redraw board outline: {layer}")
    checks.append(dict(name="read_back_dxf_redraw_matches_native_order_bulges_and_contours", passed=True,
                       drawings=2, routes=512))

    evidence = read_csv(ROOT / "baseline_contacts.csv")
    actual = read_json(ROOT / "baseline_metrics.json")
    baseline_routes = {int(r["route_id"]): r for r in read_csv(ROOT / "baseline_per_route.csv")}
    need(set(baseline_routes) == set(route_shapes), "Per-route metrics coverage")
    max_clip_error = 0.0
    for layer in SOURCES:
        shapes = {rid: geom for rid, (l, geom) in route_shapes.items() if l == layer}
        contour = box(*frames[SOURCES[layer]]["board_cad_bounds_mm"])
        for rid, shape in shapes.items():
            row = baseline_routes[rid]
            max_clip_error = max(max_clip_error,
                abs(float(row["inside_mm"]) - shape.intersection(contour).length))
            need(abs(float(row["split_residual_mm"])) < 1e-8 and int(row["source_layer"]) == layer,
                 f"{rid}: length partition residual or wrong layer")
        ids = list(shapes)
        geoms = list(shapes.values())
        measured = {}
        for ia, ib in zip(*STRtree(geoms).query(geoms, predicate="intersects")):
            if ia < ib:
                measured[ids[ia], ids[ib]] = point_count(geoms[ia].intersection(geoms[ib]))
        analytic = Counter((int(e["route_a"]), int(e["route_b"])) for e in evidence
                           if e["scope"] == f"layer{layer}" and e["class_name"] == "crossing"
                           and e["route_a"] != e["route_b"])
        discrepancies = {f"{a}/{b}": [analytic[a, b], measured.get((a, b), 0)]
                         for a, b in (set(analytic) | set(measured))
                         if analytic[a, b] != measured.get((a, b), 0)}
        details = dict(name=f"same_layer{layer}_intersection_crosscheck_ezdxf_geos",
                       native_dxf_sampling_sagitta_mm=SAMPLE_SAGITTA_MM,
                       analytic_events=analytic.total(), sampled_events=sum(measured.values()),
                       different_route_pairs=discrepancies)
        checks.append(dict(details, passed=not discrepancies))
        need(not discrepancies, f"Layer {layer}: analytic/sampled intersection discrepancy")
        need(analytic.total() == actual["by_layer"][f"L{layer}"]["inter_route_contacts"]["crossing"],
             f"Layer {layer}: counts and evidence disagree")
        participation = Counter()
        for (a, b), events in analytic.items():
            participation[a] += events
            participation[b] += events
        need(all(int(baseline_routes[rid]["crossing"]) == participation[rid] for rid in shapes),
             f"Layer {layer}: per-route event attribution mismatch")
    need(max_clip_error < 0.01, "CAD sampled board length split differs from analytical result")
    checks.append(dict(name="board_inside_length_crosscheck_ezdxf_geos", passed=True,
        native_dxf_sampling_sagitta_mm=SAMPLE_SAGITTA_MM, max_inside_length_delta_mm=max_clip_error))


if __name__ == "__main__":
    main()

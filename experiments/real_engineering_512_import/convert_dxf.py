"""Extract intact CAD LWPOLYLINE routes, with no inferred joints or port snapping."""
from collections import Counter
import math

import ezdxf
from ezdxf.math import bulge_to_arc

from experiment_io import CSV_FIELDS, PORT_FIELDS, ROOT, ROLES, SOURCES, sha, write_csv, write_json

# Rectangles are identified by geometry. Values below classify bank membership only.
EXPECTED_END_LEAD_MM = 50
BANK_CLASSIFICATION_TOL_MM = 0.5
TOL = 1e-8
G1_TOL_DEG = 1e-4


def rectangle(entity):
    if entity.dxftype() != "LWPOLYLINE" or not entity.closed or len(entity) != 4:
        return None
    points = list(entity.get_points("xyb"))
    if any(p[2] for p in points):
        return None
    xmin, ymin = min(p[0] for p in points), min(p[1] for p in points)
    xmax, ymax = max(p[0] for p in points), max(p[1] for p in points)
    corners = {(0, 0), (0, 1), (1, 0), (1, 1)}
    for x, y, _ in points:
        if min(abs(x - xmin), abs(x - xmax)) > TOL or min(abs(y - ymin), abs(y - ymax)) > TOL:
            return None
        corners.discard((int(abs(x - xmax) < TOL), int(abs(y - ymax) < TOL)))
    axis_aligned = all(min(abs(a[0] - b[0]), abs(a[1] - b[1])) < TOL
                       for a, b in zip(points, points[1:] + points[:1]))
    return [float(v) for v in (xmin, ymin, xmax, ymax)] if not corners and axis_aligned else None


def side(x, bounds):
    if abs(x - (bounds[0] - EXPECTED_END_LEAD_MM)) < BANK_CLASSIFICATION_TOL_MM:
        return "W"
    if abs(x - (bounds[2] + EXPECTED_END_LEAD_MM)) < BANK_CLASSIFICATION_TOL_MM:
        return "E"
    return None


def planar(e):
    return (tuple(e.dxf.extrusion) == (0, 0, 1) and e.dxf.elevation == 0
            and not e.has_width)


def primitives(vertices, origin):
    result = []
    for i, (first, second) in enumerate(zip(vertices, vertices[1:])):
        p0, p1 = ([p[0] - origin[0], p[1] - origin[1]] for p in (first, second))
        if p0 == p1 and first[4]:
            raise ValueError("zero-chord arc")
        primitive = dict(kind="line", p0=p0, p1=p1, cad_segment_index=i)
        if first[4]:
            center, _, _, radius = bulge_to_arc(p0, p1, first[4])
            start = math.atan2(p0[1] - center.y, p0[0] - center.x)
            primitive.update(kind="arc", center=list(center), radius=radius,
                             start_angle=start, sweep=4 * math.atan(first[4]))
        result.append(primitive)
    return result


def tangent(primitive, end):
    if primitive["kind"] == "line":
        dx, dy = (b - a for a, b in zip(primitive["p0"], primitive["p1"]))
        length = math.hypot(dx, dy)
        return [dx / length, dy / length]
    sweep = primitive["sweep"]
    angle = primitive["start_angle"] + end * sweep
    sign = math.copysign(1, sweep)
    return [-sign * math.sin(angle), sign * math.cos(angle)]


def record_route(entity, layer, name, bounds):
    if not planar(entity):
        raise ValueError("non-planar or nonzero-width polyline")
    vertices = [list(map(float, point)) for point in entity.get_points("xyseb")]
    if len(vertices) < 2:
        raise ValueError("fewer than two vertices")
    sides = [side(vertices[index][0], bounds) for index in (0, -1)]
    if set(sides) != {"W", "E"} or not all(
        bounds[1] - TOL <= vertices[index][1] <= bounds[3] + TOL for index in (0, -1)
    ):
        raise ValueError("polyline endpoints do not identify opposite observed port banks")
    segments = primitives(vertices, bounds[:2])
    effective = [p for p in segments if p["p0"] != p["p1"]]
    if not effective:
        raise ValueError("no nonzero-length geometry")
    zero_segments = [p["cad_segment_index"] for p in segments if p["p0"] == p["p1"]]
    tangent_jumps = []
    for first, second in zip(effective, effective[1:]):
        a, b = tangent(first, 1), tangent(second, 0)
        delta = math.degrees(math.atan2(abs(a[0] * b[1] - a[1] * b[0]), math.fsum(x*y for x, y in zip(a, b))))
        if delta > G1_TOL_DEG:
            tangent_jumps.append(dict(cad_vertex_index=second["cad_segment_index"], angle_deg=delta))
    length = math.fsum(abs(p["sweep"]) * p["radius"] if p["kind"] == "arc"
                       else math.dist(p["p0"], p["p1"]) for p in segments)
    return dict(source_file=name, source_layer=layer, physical_z_mm=None, cad_layer=entity.dxf.layer,
                handle=entity.dxf.handle, vertices_xyseb=vertices, cad_z_mm=entity.dxf.elevation,
                extrusion=list(entity.dxf.extrusion), primitives=segments, length_mm=length,
                continuity=dict(max_vertex_gap_mm=0.0, tangent_jump_tolerance_deg=G1_TOL_DEG,
                                tangent_jumps=tangent_jumps),
                zero_length_segment_indices=zero_segments,
                start_side=sides[0], end_side=sides[1], start_tangent=tangent(effective[0], 0),
                end_tangent=tangent(effective[-1], 1),
                start_xy=segments[0]["p0"], end_xy=segments[-1]["p1"])


def inspect_drawing(layer, name):
    path = ROOT / "original" / name
    doc = ezdxf.readfile(path)
    if doc.units != 4:
        raise ValueError(f"{name}: expected explicit DXF millimetres, got {doc.units}")
    model = doc.modelspace()
    rectangles = [(e, rectangle(e)) for e in model]
    rectangles = [(e, b) for e, b in rectangles if b is not None and planar(e)]
    if len(rectangles) != 1:
        raise ValueError(f"{name}: expected one supported board outline, found {len(rectangles)}")
    board, bounds = rectangles[0]
    layouts = {layout.layout_key: layout.name for layout in doc.layouts}
    files = dict(source_file=name, source_layer=layer, physical_z_mm=None,
                 sha256=sha(path), version=doc.dxfversion, insunits=doc.units,
                 measurement=doc.header.get("$MEASUREMENT"), insbase=list(doc.header["$INSBASE"]),
                 extmin=list(doc.header["$EXTMIN"]), extmax=list(doc.header["$EXTMAX"]),
                 layers=[dict(name=e.dxf.name, color=e.color, linetype=e.dxf.linetype,
                              is_off=e.is_off(), is_frozen=e.is_frozen(),
                              is_locked=e.is_locked(), plot=bool(e.dxf.plot)) for e in doc.layers],
                 layouts={e.name: dict(Counter(v.dxftype() for v in e)) for e in doc.layouts},
                 blocks={b.name: dict(Counter(e.dxftype() for e in b)) for b in doc.blocks},
                 audit_errors=[str(item.message) for item in doc.audit().errors],
                 board_handle=board.dxf.handle, board_cad_bounds_mm=bounds,
                 board_cad_vertices_xyseb=[list(map(float, p)) for p in board.get_points("xyseb")],
                 board_engineering_bounds_mm=[0, 0, bounds[2] - bounds[0], bounds[3] - bounds[1]])
    routes, mapping, unresolved, annotations = [], [], [], []
    for block in doc.blocks:
        model_block = layouts.get(block.layout_key) == "Model"
        scope = layouts.get(block.layout_key, block.name)
        for entity in block:
            kind = entity.dxftype()
            row = dict(source_file=name, source_layer=layer, scope=scope, handle=entity.dxf.handle,
                       entity_type=kind, cad_layer=entity.dxf.layer, classification="", route_id=None,
                       evidence="")
            if not model_block:
                row.update(classification="outside_model", evidence="paper space or block definition")
            elif entity is board:
                row.update(classification="board_outline", evidence="unique closed axis-aligned rectangle")
            elif kind in ("TEXT", "MTEXT"):
                row.update(classification="annotation", evidence="CAD text; no per-port assignment")
                annotations.append(dict(handle=entity.dxf.handle, text=entity.plain_text(),
                                        cad_insert=list(entity.dxf.insert)))
            elif kind == "LWPOLYLINE" and not entity.closed:
                try:
                    route = record_route(entity, layer, name, bounds)
                except ValueError as exc:
                    row.update(classification="unresolved", evidence=str(exc))
                else:
                    routes.append(route)
                    row.update(classification="waveguide", evidence="one intact open entity joining W/E banks")
                    if route["zero_length_segment_indices"]:
                        row["evidence"] += " with preserved zero-length line"
            else:
                row.update(classification="unresolved", evidence="unsupported model-space geometry")
            if row["classification"] == "unresolved":
                unresolved.append(row.copy())
            mapping.append(row)
    files["annotations"] = annotations
    files["route_count"] = len(routes)
    return files, routes, mapping, unresolved


def build_tables(routes):
    ports = []
    for route in routes:
        for role, vertex, end in (("source", 0, "start"), ("target", -1, "end")):
            x, y = route[f"{end}_xy"]
            dx, dy = route[f"{end}_tangent"]
            cx, cy = route["vertices_xyseb"][vertex][:2]
            ports.append(dict(route_id=route["route_id"], role=role, source_file=route["source_file"],
                              source_layer=route["source_layer"], handle=route["handle"],
                              cad_layer=route["cad_layer"], side=route[f"{end}_side"],
                              x_mm=x, y_mm=y, tangent_x=dx, tangent_y=dy,
                              inward_x=dx if vertex == 0 else -dx,
                              inward_y=dy if vertex == 0 else -dy,
                              cad_x_mm=cx, cad_y_mm=cy, cad_z_mm=route["cad_z_mm"],
                              physical_z_mm=None, original_port_id=None))
    lookup = {}
    for layer in SOURCES:
        for bank in ("W", "E"):
            group = sorted((p for p in ports if p["source_layer"] == layer and p["side"] == bank),
                           key=lambda p: (p["y_mm"], p["x_mm"], p["route_id"]))
            for rank, port in enumerate(group, 1):
                connector = f"{bank}_CAD_L{layer}"
                port.update(connector=connector, row=1, column=rank, channel=rank,
                            endpoint_id=f"{connector}:1:{rank}", local_port_rank=rank)
                lookup[port["route_id"], port["role"]] = port
    connections, compatible = [], []
    for route in routes:
        rid = route["route_id"]
        row = dict(route_id=rid, relation="opposite")
        extra = {key: route[key] for key in
                 ("source_file", "source_layer", "cad_layer", "handle", "physical_z_mm")}
        for role in ROLES:
            port = lookup[rid, role]
            row.update({f"{role}_{field}": port[field] for field in PORT_FIELDS})
            extra[f"{role}_endpoint"] = port["endpoint_id"]
        connections.append(row | extra)
        compatible.append({field: row[field] for field in CSV_FIELDS})
    return ports, connections, compatible


def main():
    files, routes, mapping, unresolved = [], [], [], []
    for layer, name in SOURCES.items():
        file, extracted, mapped, ambiguous = inspect_drawing(layer, name)
        files.append(file)
        routes.extend(sorted(extracted, key=lambda route: int(route["handle"], 16)))
        mapping.extend(mapped)
        unresolved.extend(ambiguous)
    by_handle = {}
    for rid, route in enumerate(routes, 1):
        route["route_id"] = rid
        by_handle[route["source_file"], route["handle"]] = rid
    for row in mapping:
        row["route_id"] = by_handle.get((row["source_file"], row["handle"]))
    ports, connections, compatible = build_tables(routes)
    for layer in SOURCES:
        ids = {r["route_id"] for r in routes if r["source_layer"] == layer}
        write_csv(ROOT / f"real_256_layer{layer}.csv",
                  [row for row in compatible if row["route_id"] in ids], CSV_FIELDS)
    write_csv(ROOT / "real_512_combined.csv", compatible, CSV_FIELDS)
    write_csv(ROOT / "real_512_connections.csv", connections)
    write_csv(ROOT / "real_512_ports.csv", ports)
    write_csv(ROOT / "dxf_entity_mapping.csv", mapping)
    write_json(ROOT / "extraction_evidence.json", dict(files=files, unresolved=unresolved))
    write_json(ROOT / "real_512_original_geometry.json", dict(units="mm", routes=routes))
    frames = {}
    for file in files:
        x, y = file["board_cad_bounds_mm"][:2]
        frames[file["source_file"]] = dict(source_layer=file["source_layer"],
            cad_to_engineering=[[1, 0, -x], [0, 1, -y], [0, 0, 1]],
            engineering_to_cad=[[1, 0, x], [0, 1, y], [0, 0, 1]],
            board_cad_bounds_mm=file["board_cad_bounds_mm"],
            board_engineering_bounds_mm=file["board_engineering_bounds_mm"],
            physical_z_mm=None)
    write_json(ROOT / "coordinate_transform.json", dict(
        units="mm", convention="2D homogeneous column vector [x,y,1]; CAD elevation kept separately",
        registration_status="board_lower_left_xy_analysis_overlay_only",
        files=frames))


if __name__ == "__main__":
    main()

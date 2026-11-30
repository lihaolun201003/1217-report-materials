"""Explicit endpoint ingress for the pinned router snapshot and 2-D geometry reader.

No legacy port lattice or manufacturing configuration is applied here.
"""
import sys

from experiment_io import PORT_FIELDS, ROOT, ROLES, SNAPSHOT, read_csv, read_json

if str(SNAPSHOT) not in sys.path:
    sys.path.insert(0, str(SNAPSHOT))

from four_side_1024.fanout1024.xyzrouter.paths import read_csv_rows
from four_side_1024.fslw.validate_fslw import prepare_route


def load(connectivity=ROOT / "real_512_combined.csv", root=ROOT):
    ports = {}
    for row in read_csv(root / "real_512_ports.csv"):
        key = row["endpoint_id"]
        if key in ports:
            raise ValueError(f"Duplicate explicit port {key}")
        if row["physical_z_mm"]:
            raise ValueError(f"Unexpected manufacturing height on {key}")
        ports[key] = dict(
            endpoint_id=key, connector=row["connector"], side=row["side"],
            **{field: int(row[field]) for field in ("row", "column", "channel")},
            routing_xy=tuple(float(row[key]) for key in ("x_mm", "y_mm")),
            inward=tuple(float(row[key]) for key in ("inward_x", "inward_y")),
            source_layer=int(row["source_layer"]), source_file=row["source_file"],
            z_mm=None, plane=None, mode="explicit_cad",
        )
    frames = read_json(root / "coordinate_transform.json")["files"]
    board_by_layer = {frame["source_layer"]: tuple(frame["board_engineering_bounds_mm"])
                      for frame in frames.values()}
    routes, usage, selected_ports = {}, set(), {}
    for row in read_csv_rows(connectivity):
        rid = int(row["route_id"])
        if rid in routes:
            raise ValueError(f"Duplicate route ID {rid}")
        route = dict(row, route_id=rid)
        for role in ROLES:
            key = ":".join(row[f"{role}_{field}"] for field in ("connector", "row", "column"))
            port = ports[key]
            if key in usage or any(str(port[field]) != row[f"{role}_{field}"] for field in PORT_FIELDS):
                raise ValueError(f"Inconsistent explicit port {key} on route {rid}")
            usage.add(key)
            selected_ports[key] = port
            route.update({f"{role}_{field}": port[field] for field in PORT_FIELDS})
            route.update({f"{role}_endpoint": key, f"{role}_xy": port["routing_xy"],
                          f"{role}_inward": port["inward"]})
        start, end = (selected_ports[route[f"{role}_endpoint"]] for role in ROLES)
        if ((start["source_file"], start["source_layer"]) != (end["source_file"], end["source_layer"])
                or start["side"] == end["side"] or row["relation"] != "opposite"):
            raise ValueError(f"Inconsistent pairing on route {rid}")
        routes[rid] = dict(route, source_file=start["source_file"],
                           source_layer=start["source_layer"], plane=None, z_mm=None,
                           pair="".join(sorted((start["side"], end["side"]))))
    return routes, selected_ports, board_by_layer


def load_geometry(root=ROOT):
    result = {}
    for route in read_json(root / "real_512_original_geometry.json")["routes"]:
        rid = route["route_id"]
        if rid in result:
            raise ValueError(f"Duplicate geometry for {rid}")
        # A literal duplicate CAD vertex is kept in the archive and redraw.
        # The existing finite-geometry reader requires each primitive to have a tangent.
        active = [p for p in route["primitives"] if p["p0"] != p["p1"] or p["kind"] != "line"]
        result[rid] = prepare_route(active, rid)
    return result

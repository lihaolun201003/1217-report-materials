"""Extract continuous planar motifs from the two archived 1024-route snapshots."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
BASE = REPO / "experiments/variable_bend_radius_1024"
SOURCES = {"G4": BASE / "00_baseline_frozen/routes_l3d.json",
           "variable_radius": BASE / "routes_l3d.json"}
EPS = 1e-7
PRIORITY = [("G4", 2, "2:1", "2:2"), ("G4", 156, "0:1", "0:4")]


def distance(a, b):
    return math.dist(a, b)


def primitive(p, segment, z):
    start, end = p["p0"], p["p1"]
    arc = p["kind"] == "arc"
    if arc:
        r, angle, sweep = p["radius"], p["start_angle"], p["sweep"]
        center = p["center"]
        def point(phi):
            return [center[0] + r * math.cos(phi), center[1] + r * math.sin(phi)]

        def tangent(phi):
            sign = math.copysign(1, sweep)
            return [-sign * math.sin(phi), sign * math.cos(phi)]

        geometry_error = max(distance(start, point(angle)), distance(end, point(angle + sweep)))
        length = r * abs(sweep)
        tangents = tangent(angle), tangent(angle + sweep)
        kappa = math.copysign(1 / r, sweep)
    else:
        length = distance(start, end)
        if length <= 1e-10:
            return None
        direction = [(b - a) / length for a, b in zip(start, end)]
        tangents = direction, direction
        geometry_error, kappa = 0.0, 0.0
    assert geometry_error < EPS
    return dict(p, segment=segment, z_mm=z, tangent_in=tangents[0], tangent_out=tangents[1],
                length_mm=length, kappa_mm_inv=kappa, endpoint_residual_mm=geometry_error)


def record(scheme, route, pieces, before, after, scope):
    arcs = [p for p in pieces if p["kind"] == "arc"]
    turns = [p["sweep"] for p in arcs]
    start, end = pieces[0], pieces[-1]
    t = start["tangent_in"]
    dx, dy = (b - a for a, b in zip(start["p0"], end["p1"]))
    longitudinal, lateral = dx*t[0] + dy*t[1], -dx*t[1] + dy*t[0]
    net, total = sum(turns), sum(map(abs, turns))
    tags = []
    if scope == "consecutive" and len(arcs) == 2:
        tags.append("double_same" if turns[0]*turns[1] > 0 else "double_reverse")
    elif scope == "consecutive":
        tags += {1: ["single"],
                 3: ["three"], 4: ["four"]}.get(len(arcs), ["five_plus"])
    if len(arcs) == 2 and turns[0]*turns[1] < 0 and abs(net) < EPS and abs(lateral) > EPS:
        tags.append("S" if scope == "consecutive" else "Z")
    if abs(abs(net) - math.pi) < EPS and abs(lateral) > EPS:
        tags.append("U")
    if scope == "arc_line_arc":
        tags.append("arc_line_arc")
    if len({p["radius"] for p in arcs}) > 1:
        tags.append("unequal")
    if len(arcs) >= 4:
        tags.append("complex")
    pos = max((distance(a["p1"], b["p0"]) for a, b in zip(pieces, pieces[1:])), default=0)
    direction = max((distance(a["tangent_out"], b["tangent_in"])
                     for a, b in zip(pieces, pieces[1:])), default=0)
    sid = f"{scheme}_r{route}_{start['segment'].replace(':','p')}_{end['segment'].replace(':','p')}"
    leads = []
    for neighbour, connection, point, tangent in (
        (before, "p1", start["p0"], start["tangent_in"]),
        (after, "p0", end["p1"], end["tangent_out"]),
    ):
        endpoint_ok = neighbour and neighbour["kind"] == "line" and distance(neighbour[connection], point) < EPS
        tangent_key = "tangent_out" if connection == "p1" else "tangent_in"
        leads.append(neighbour["length_mm"] if endpoint_ok and
                     distance(neighbour[tangent_key], tangent) < EPS else 0.0)
    return dict(id=sid, scheme=scheme, route_id=route, scope=scope, tags=tags, pieces=pieces,
                lead_available_mm=leads, length_mm=sum(p["length_mm"] for p in pieces),
                net_rad=net, sum_absolute_rad=total, longitudinal_mm=longitudinal, lateral_mm=lateral,
                max_join_position_mm=pos, max_join_tangent_error=direction,
                source_valid=(pos < EPS and direction < EPS))


def motifs(scheme, routes):
    for route in routes:
        rid = route["route_id"]
        for j, part in enumerate(route["parts"]):
            if part["kind"] != "flat":
                continue
            primitives = [primitive(p, f"{j}:{i}", part["z_mm"]) for i, p in enumerate(part["primitives"])]
            shapes = [p for p in primitives if p]
            for i, start in enumerate(shapes):
                if start["kind"] != "arc":
                    continue
                before = shapes[i-1] if i else None
                for k in range(i, len(shapes)):
                    if shapes[k]["kind"] != "arc":
                        break
                else:
                    k = len(shapes)
                if before is None or before["kind"] != "arc":
                    yield record(scheme, rid, shapes[i:k], before,
                                 shapes[k] if k < len(shapes) else None, "consecutive")
                line = k
                if i == line-1 and line+1 < len(shapes) and shapes[line+1]["kind"] == "arc":
                    yield record(scheme, rid, shapes[i:line+2], before,
                                 shapes[line+2] if line+2 < len(shapes) else None, "arc_line_arc")


def geometry():
    inventory = {}
    all_motifs = []
    sources = {}
    for scheme, path in SOURCES.items():
        raw = path.read_bytes()
        routes = json.loads(raw.decode("utf-8-sig"))["routes"]
        assert len(routes) == len({r["route_id"] for r in routes}) == 1024
        actual = list(motifs(scheme, routes))
        all_motifs.extend(actual)
        sources[scheme] = dict(path=path.relative_to(REPO).as_posix(), sha256=hashlib.sha256(raw).hexdigest())
        inventory[scheme] = dict(routes=len(routes), motifs=len(actual),
                                 valid=sum(m["source_valid"] for m in actual),
                                 invalid_examples=[m["id"] for m in actual if not m["source_valid"]][:10],
                                 tags=collections.Counter(tag for m in actual if m["source_valid"] for tag in m["tags"]))
    selected = []
    for scheme, rid, first, last in PRIORITY:
        m = next(m for m in all_motifs if (m["scheme"], m["route_id"], m["pieces"][0]["segment"],
                                          m["pieces"][-1]["segment"]) == (scheme, rid, first, last))
        selected.append(m)
    priority_file = OUT.parent / "00_audit/EXPERIMENT_PRIORITY.json"
    documented = json.loads(priority_file.read_text(encoding="utf-8"))["selected_planar_samples"]
    audit_matches = {}
    with (OUT.parent / "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv").open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            key = (row["scheme"],row["route_a"],row["segment_a"],row["segment_b"])
            if row["record_type"] != "compound_arc":
                continue
            if key in {(s,str(r),a,b) for s,r,a,b in PRIORITY}:
                audit_matches[key] = row
                if len(audit_matches) == len(PRIORITY):
                    break
    for m, au in zip(selected, (documented["C_G4_two_arcs"], documented["C_G4_four_arcs"])):
        key = (m["scheme"], str(m["route_id"]), m["pieces"][0]["segment"], m["pieces"][-1]["segment"])
        row = audit_matches[key]
        assert row["members"] == au["members"] and row["length_mm"] == au["length_mm"]
        assert m["source_valid"] and abs(m["length_mm"] - float(au["length_mm"])) < EPS
        for p, (seg, r, angle) in zip(m["pieces"], json.loads(au["members"])):
            assert p["segment"] == seg and p["radius"] == r and abs(math.degrees(p["sweep"]) - angle) < EPS
        m["audit_s_mm"] = [float(row["s_a_mm"]), float(row["s_a_end_mm"])]
        m["selection_reason"] = "Task A priority; signed members reproduced from archive"
    tags = ("single", "double_same", "double_reverse", "S", "U", "Z", "three", "four",
            "five_plus", "arc_line_arc", "unequal", "complex")
    for tag in tags:
        if any(tag in m["tags"] for m in selected):
            continue
        eligible = [m for m in all_motifs if m["source_valid"] and tag in m["tags"]]
        if eligible:
            m = min(eligible, key=lambda m: (min(m["lead_available_mm"]) < 0.3, m["length_mm"], m["id"]))
            m["selection_reason"] = f"Shortest verified {tag} motif, preferring two real 0.3 mm leads"
            selected.append(m)
    for m in selected:
        m["lead_model_mm"] = [0.3, 0.3]
        m["lead_extension_mm"] = [max(0, 0.3 - v) for v in m["lead_available_mm"]]
        first, last = m["pieces"][0], m["pieces"][-1]
        m["port_in_xy_mm"] = [x - 0.3*t for x,t in zip(first["p0"], first["tangent_in"])]
        m["port_out_xy_mm"] = [x + 0.3*t for x,t in zip(last["p1"], last["tangent_out"])]
    return {"sources": sources, "scope": "all 1024 typed routes per archived snapshot; maximal consecutive groups and contiguous arc-line-arc triples; categories overlap",
            "inventory": inventory, "missing_tags": [t for t in tags if not any(t in m["tags"] for m in selected)],
            "category_definitions": {"S": "opposite equal angles with no gap", "Z": "opposite equal angles with nonzero straight gap",
                                     "U": "net 180 degree reversal with nonzero offset", "complex": "four or more arcs"},
            "samples": selected}


if __name__ == "__main__":
    result = geometry()
    print(json.dumps(result["inventory"]))
    print(json.dumps([{k:v for k,v in m.items() if k != "pieces"} for m in result["samples"]], indent=2))
    (OUT / "planar_structure_geometry.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


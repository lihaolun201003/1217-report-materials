"""Reconstruct Task J route frames and local spacing from frozen native centerlines."""
import argparse
import csv
import hashlib
import json
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
AUDIT = OUT.parent / "00_audit"
INDEX = AUDIT / "REAL_GEOMETRY_REQUIREMENTS.csv"
SCHEMES = ("G4", "variable_radius")
THRESHOLDS_UM = (7, 14)
SCAN_MM = 0.004
CAP_MM = 5.0
CONTEXT_MM = 1.0
POSITION_TOL_MM = 2e-6
CHECK_CASES = {
    ("G4", "581"): ("anchor", True, "Shallowest G4 crossing; historical curvature comparator."),
    ("G4", "423"): ("independent_check", True, "Shallow opposite native signs; disjoint from the anchor and other new specimens."),
    ("G4", "662"): ("frequency_check", True, "Representative shallow frequent line–arc group at 10.475 degrees, P3."),
    ("G4", "535"): ("paired_frequency_check", True, "Same frequent angle group as 662, P4 with distinct route IDs."),
    ("G4", "778"): ("independent_check", True, "Shallow negative-curvature arc–line, P3."),
    ("G4", "427"): ("legacy_comparator", True, "Legacy event retained for reconstruction and applicability review."),
    ("G4", "542"): ("geometry_reserve", False, "Two negative native curvatures; shares route 699 with case 535."),
    ("variable_radius", "101"): ("independent_check", True, "Shallow 50 mm arc–line; new native curvature magnitude."),
    ("variable_radius", "417"): ("independent_check", True, "Shallow unequal radii 17.5/20 mm; distinct from all other new specimens."),
    ("G4", "138"): ("outside_shallow_scalar_scope", False, "Steep high-frequency class, 64.321 degrees."),
    ("G4", "857"): ("outside_shallow_scalar_scope", False, "Steep high-frequency arc–arc, 48.721 degrees."),
    ("G4", "610"): ("outside_shallow_scalar_scope", False, "Orthogonal line–line group, 90 degrees."),
    ("G4", "161"): ("joint_geometry_only", False, "Event lies at a native curvature joint."),
    ("G4", "558"): ("lift_geometry_only", False, "Lift boundary is only about 493 um from the event on one arm."),
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def save_json(name, payload):
    target = OUT / name
    temp = target.with_suffix(".json.tmp")
    temp.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(target)


def save_csv(name, rows):
    fields = list(rows[0])
    target = OUT / name
    temp = target.with_suffix(".csv.tmp")
    with temp.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(target)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(a, factor):
    return tuple(x * factor for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit(a):
    return scale(a, 1 / math.hypot(*a))


@dataclass(frozen=True)
class Piece:
    token: str
    kind: str
    start: float
    length: float
    origin: tuple
    u: tuple
    v: tuple
    radius: float | None
    kappa: float

    @property
    def end(self):
        return self.start + self.length

    def position(self, local):
        if self.radius is None:
            return add(self.origin, scale(self.v, local))
        angle = local / self.radius
        radial = add(scale(self.u, math.cos(angle)), scale(self.v, math.sin(angle)))
        return add(self.origin, scale(radial, self.radius))

    def tangent(self, local):
        if self.radius is None:
            return self.v
        angle = local / self.radius
        return add(scale(self.u, -math.sin(angle)), scale(self.v, math.cos(angle)))

    def distance(self, point):
        relative = sub(point, self.origin)
        if self.radius is None:
            local = min(self.length, max(0.0, dot(relative, self.v)))
        else:
            angle = math.atan2(dot(relative, self.v), dot(relative, self.u)) % math.tau
            local = angle * self.radius
            if local > self.length:
                return min(math.dist(point, self.position(0)), math.dist(point, self.position(self.length)))
        return math.dist(point, self.position(local))


def flat_piece(primitive, token, z, station):
    if primitive["kind"] == "line":
        start = (*primitive["p0"], z)
        delta = sub((*primitive["p1"], z), start)
        length = math.hypot(*delta)
        if length <= 1e-8:
            return None
        return Piece(token, "line", station, length, start, (0., 0., 0.), unit(delta), None, 0.)
    if primitive["kind"] != "arc":
        raise ValueError(f"Unsupported flat primitive kind {primitive['kind']}")
    phase, radius = primitive["start_angle"], primitive["radius"]
    radial = (math.cos(phase), math.sin(phase), 0.)
    sense = math.copysign(1, primitive["sweep"])
    length = radius * abs(primitive["sweep"])
    if length <= 1e-8:
        return None
    tangent = scale((-radial[1], radial[0], 0.), sense)
    return Piece(token, "arc", station, length, (*primitive["center"], z), radial, tangent, radius, sense / radius)


def lift_pieces(part, token, station):
    radius = part["radius_mm"]
    half_length = radius * abs(part["theta_rad"])
    horizontal = unit((*part["direction"], 0.))
    up = (0., 0., math.copysign(1, part["z1"] - part["z0"]))
    point = (*part["start"], part["z0"])
    first = Piece(token, "transition", station, half_length, add(point, scale(up, radius)),
                  scale(up, -1), horizontal, radius, 0.)
    mid = first.position(half_length)
    radial = add(scale(horizontal, -math.sin(half_length / radius)), scale(up, math.cos(half_length / radius)))
    second = Piece(token, "transition", first.end, half_length, sub(mid, scale(radial, radius)),
                   radial, first.tangent(half_length), radius, 0.)
    if math.dist(second.position(half_length), (*part["end"], part["z1"])) > POSITION_TOL_MM:
        raise ValueError(f"Transition {token} disagrees with its native endpoint")
    return first, second


class Route:
    def __init__(self, record):
        station = 0.0
        self.pieces = []
        self.flat = {}
        self.lifts = []
        self.joints = []
        for index, part in enumerate(record["parts"]):
            if part["kind"] == "transition":
                added = lift_pieces(part, f"{index}:0", station)
                self.lifts.append((added[0].start, added[1].end))
                self.pieces.extend(added)
                station = added[-1].end
                continue
            if part["kind"] != "flat":
                raise ValueError(f"Unsupported native part kind {part['kind']}")
            for offset, primitive in enumerate(part["primitives"]):
                piece = flat_piece(primitive, f"{index}:{offset}", part["z_mm"], station)
                if piece is None:
                    continue
                self.flat[piece.token] = (piece, primitive)
                self.pieces.append(piece)
                station = piece.end
        for previous, current in zip(self.pieces, self.pieces[1:]):
            if (abs(previous.kappa - current.kappa) > 1e-8 or
                    "transition" in (previous.kind, current.kind)):
                self.joints.append(current.start)
        self.starts = [piece.start for piece in self.pieces]
        if abs(station - record["length_mm"]) > POSITION_TOL_MM:
            raise ValueError(f"Route {record['route_id']} disagrees with native chainage")
        self.length = station

    def position(self, station):
        piece = self.pieces[max(0, bisect_right(self.starts, station) - 1)]
        return piece.position(min(piece.length, max(0., station - piece.start)))

    def distance(self, point):
        return min(piece.distance(point) for piece in self.pieces)

    def describe_arm(self, route_id, token, station):
        piece, primitive = self.flat[token]
        local = min(piece.length, max(0., station - piece.start))
        if abs(piece.start + local - station) > POSITION_TOL_MM:
            raise ValueError(f"Event station {station} outside route {route_id} / {token}")
        nearest_joint = min(self.joints, key=lambda value: abs(value - station), default=None)
        nearest_lift = min(self.lifts, key=lambda bounds: max(bounds[0] - station, station - bounds[1], 0.), default=None)
        return {
            "route_id": route_id, "segment": token, "station_mm": station,
            "position_mm": piece.position(local), "tangent_native": piece.tangent(local),
            "kind": piece.kind, "kappa_native_mm_inv": piece.kappa, "radius_mm": piece.radius,
            "segment_start_mm": piece.start, "segment_end_mm": piece.end,
            "available_um": 1000 * min(local, piece.length - local),
            "nearest_joint_station_mm": nearest_joint,
            "nearest_joint_um": abs(nearest_joint - station) * 1000 if nearest_joint is not None else None,
            "nearest_lift_stations_mm": nearest_lift,
            "nearest_lift_um": max(nearest_lift[0] - station, station - nearest_lift[1], 0.) * 1000 if nearest_lift else None,
            "native_primitive": primitive,
        }


def read_sources():
    entries = read_json(AUDIT / "geometry_evidence.json")["schemes"]
    routes = {}
    provenance = {}
    for scheme in SCHEMES:
        entry = entries[scheme]
        path = ROOT / entry["source"]
        current_hash = sha256(path)
        if current_hash != entry["sha256"] or not entry["frozen_hash_match"]:
            raise ValueError(f"Frozen source hash mismatch for {scheme}: {path}")
        routes[scheme] = {r["route_id"]: Route(r) for r in read_json(path)["routes"]}
        provenance[scheme] = {
            "route_path": path.relative_to(ROOT).as_posix(),
            "route_sha256": current_hash,
            "routes": len(routes[scheme]),
            "expected_events": entry["matched_released_crossing_ids"],
        }
    return routes, provenance


def read_crossings():
    counts = Counter()
    rows = []
    with INDEX.open(encoding="utf-8-sig", newline="") as stream:
        for record in csv.DictReader(stream):
            counts[record["scheme"], record["record_type"]] += 1
            if record["scheme"] in SCHEMES and record["record_type"] == "crossing":
                rows.append(record)
    return rows, counts


def directed_angle(a, b):
    return math.degrees(math.atan2(a[0] * b[1] - a[1] * b[0], dot(a, b)))


def describe_event(raw, routes, counts):
    a, b = (routes[int(raw[f"route_{key}"])].describe_arm(
        int(raw[f"route_{key}"]), raw[f"segment_{key}"], float(raw[f"s_{key}_mm"])) for key in "ab")
    for arm, key in ((a, "a"), (b, "b")):
        expected = (float(raw["x_mm"]), float(raw["y_mm"]), float(raw[f"z_{key}_mm"]))
        if math.dist(arm["position_mm"], expected) > POSITION_TOL_MM:
            raise ValueError(f"{raw['scheme']}:{raw['id']} arm {key} differs from the audit crossing XYZ")
        if abs(arm["kappa_native_mm_inv"] - float(raw[f"kappa_{key}_mm_inv"])) > 1e-10:
            raise ValueError(f"{raw['scheme']}:{raw['id']} arm {key} differs from the audit curvature")
    ta, tb = a["tangent_native"], b["tangent_native"]
    acute = math.degrees(math.acos(min(1.0, abs(dot(ta, tb)))))
    if abs(acute - float(raw["angle_deg"])) > 2e-6:
        raise ValueError(f"{raw['scheme']}:{raw['id']} angle differs from the audit")
    # The audit direction resolves any roundoff ambiguity at orthogonal crossings.
    orientation_b = -1 if raw["direction"] == "P4" else 1
    ka, kb = a["kappa_native_mm_inv"], b["kappa_native_mm_inv"]
    double_arc = a["kind"] == b["kind"] == "arc"
    role, solve, reason = CHECK_CASES.get((raw["scheme"], raw["id"]), ("geometry_inventory", False, ""))
    return {
        "scheme": raw["scheme"], "event_id": raw["id"],
        "path_a": a, "path_b": b, "angle_deg": acute,
        "signed_native_angle_deg": directed_angle(ta, tb),
        "theta_b_deg": directed_angle(ta, scale(tb, orientation_b)),
        "orientation_b_aligned": orientation_b, "frozen_branch": raw["direction"],
        "structure_ordered": a["kind"] + "_" + b["kind"],
        "structure_audit_unordered": raw["structure"],
        "arc_signs_native": ("same" if ka * kb > 0 else "opposite") if double_arc else None,
        "arc_signs_aligned": ("same" if ka * kb * orientation_b > 0 else "opposite") if double_arc else None,
        "radius_relation": ("equal" if abs(a["radius_mm"] - b["radius_mm"]) <= 1e-6 else "unequal") if double_arc else None,
        "equal_marker_group_frequency": counts[raw["scheme"], round(float(raw["angle_deg"]), 3), raw["structure"]],
        "clearance_um": math.dist(a["position_mm"], b["position_mm"]) * 1000,
        "within_1mm_of_joint": any(arm["nearest_joint_um"] is not None and arm["nearest_joint_um"] <= 1000 * CONTEXT_MM for arm in (a, b)),
        "within_1mm_of_lift": any(arm["nearest_lift_um"] is not None and arm["nearest_lift_um"] <= 1000 * CONTEXT_MM for arm in (a, b)),
        "case_role": role, "run_scalar": solve and acute <= 30 and min(a["available_um"], b["available_um"]) > 0,
        "selection_reason": reason,
    }


def interaction_intervals(primary, other, station):
    """Find first sampled threshold exit on each side, then refine analytically."""
    output = {threshold: {} for threshold in THRESHOLDS_UM}
    for direction, side in ((-1, "start"), (1, "end")):
        route_limit = station if direction < 0 else primary.length - station
        limit = min(CAP_MM, route_limit)
        unresolved = set(THRESHOLDS_UM)
        previous = 0.0
        while previous < limit and unresolved:
            current = min(limit, previous + SCAN_MM)
            separation = other.distance(primary.position(station + direction * current))
            for threshold in sorted(unresolved):
                threshold_mm = threshold / 1000
                if separation <= threshold_mm:
                    continue
                lo, hi = previous, current
                for _ in range(17):
                    middle = (lo + hi) / 2
                    if other.distance(primary.position(station + direction * middle)) <= threshold_mm:
                        lo = middle
                    else:
                        hi = middle
                output[threshold][side + "_mm"] = station + direction * (lo + hi) / 2
                output[threshold][side + "_status"] = "threshold_exit"
                unresolved.remove(threshold)
            previous = current
        for threshold in unresolved:
            output[threshold][side + "_mm"] = station + direction * limit
            output[threshold][side + "_status"] = "route_end" if route_limit <= CAP_MM else "search_cap"
    return output


def near_pair_row(scheme, route_id, first, second):
    a, side_a = first
    b, side_b = second
    row = {
        "scheme": scheme, "shared_route": route_id,
        "event_1": a["event_id"], "event_2": b["event_id"],
        "shared_arm_1": side_a, "shared_arm_2": side_b,
        "event_1_station_mm": a["path_" + side_a]["station_mm"],
        "event_2_station_mm": b["path_" + side_b]["station_mm"],
    }
    row["center_spacing_um"] = (row["event_2_station_mm"] - row["event_1_station_mm"]) * 1000
    for label, event, side in (("1", a, side_a), ("2", b, side_b)):
        arm = event["path_" + side]
        other = event["path_b" if side == "a" else "path_a"]
        row.update({
            "other_route_" + label: other["route_id"],
            "angle_deg_" + label: event["angle_deg"],
            "signed_branch_" + label: event["frozen_branch"],
            "native_kappa_shared_mm_inv_" + label: arm["kappa_native_mm_inv"],
            "native_kappa_other_mm_inv_" + label: other["kappa_native_mm_inv"],
            "nearest_joint_shared_um_" + label: arm["nearest_joint_um"],
            "nearest_joint_other_um_" + label: other["nearest_joint_um"],
            "nearest_lift_shared_um_" + label: arm["nearest_lift_um"],
            "nearest_lift_other_um_" + label: other["nearest_lift_um"],
            "crossing_residual_um_" + label: event["clearance_um"],
        })
    for threshold in THRESHOLDS_UM:
        interval_a = a["path_" + side_a]["interaction"][threshold]
        interval_b = b["path_" + side_b]["interaction"][threshold]
        for number, interval in ((1, interval_a), (2, interval_b)):
            for field, value in interval.items():
                row[f"t{threshold}_event_{number}_{field}"] = value
        bounded = interval_a["end_status"] != "search_cap" and interval_b["start_status"] != "search_cap"
        row[f"t{threshold}_edge_gap_um"] = (interval_b["start_mm"] - interval_a["end_mm"]) * 1000 if bounded else None
    return row


def inventory_row(event):
    row = {name: value for name, value in event.items() if name not in ("path_a", "path_b")}
    for side in "ab":
        arm = event["path_" + side]
        for key, value in arm.items():
            if key not in ("interaction", "native_primitive"):
                row[f"{side}_{key}"] = json.dumps(value) if isinstance(value, tuple) else value
        for threshold, interval in arm["interaction"].items():
            for key, value in interval.items():
                row[f"{side}_t{threshold}_{key}"] = value
    return row


def exercise_geometry(routes):
    # Analytic straight reference: a 7 um distance corresponds to 14 um
    # along either arm at 30 degrees. Validate bracketing and route chainage.
    for scheme_routes in routes.values():
        assert scheme_routes
    piece_a = Piece("0:0", "line", 0, 2, (-1., 0., 0.), (0., 0., 0.), (1., 0., 0.), None, 0.)
    tangent_b = (math.sqrt(3) / 2, 0.5, 0.)
    piece_b = Piece("0:0", "line", 0, 2, scale(tangent_b, -1), (0., 0., 0.), tangent_b, None, 0.)
    a = Route.__new__(Route)
    b = Route.__new__(Route)
    for route, piece in ((a, piece_a), (b, piece_b)):
        route.pieces, route.starts, route.length = [piece], [0.], 2.
    intervals = interaction_intervals(a, b, 1.)
    for thickness, interval in intervals.items():
        half_mm = 2 * thickness / 1000
        assert abs(interval["start_mm"] - (1 - half_mm)) < 4e-8
        assert abs(interval["end_mm"] - (1 + half_mm)) < 4e-8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases-only", action="store_true", help="write selected geometry frames without computing neighbor intervals")
    args = parser.parse_args()
    routes, provenance = read_sources()
    exercise_geometry(routes)
    raw, audit_counts = read_crossings()
    counts = Counter((r["scheme"], round(float(r["angle_deg"]), 3), r["structure"]) for r in raw)
    events = [describe_event(r, routes[r["scheme"]], counts) for r in raw]
    by_key = {(event["scheme"], event["event_id"]): event for event in events}
    if len(by_key) != len(events):
        raise ValueError("Duplicate released event key")
    for scheme, source in provenance.items():
        assert sum(event["scheme"] == scheme for event in events) == source["expected_events"]
    selected = [by_key[key] for key in CHECK_CASES]
    frames = [{
        "scheme": event["scheme"], "event_id": int(event["event_id"]),
        "theta_b_deg": event["theta_b_deg"],
        "kappa_a_um_inv": event["path_a"]["kappa_native_mm_inv"] / 1000,
        "kappa_b_um_inv": event["path_b"]["kappa_native_mm_inv"] * event["orientation_b_aligned"] / 1000,
        "available_a_um": event["path_a"]["available_um"], "available_b_um": event["path_b"]["available_um"],
        "route_a": event["path_a"]["route_id"], "route_b": event["path_b"]["route_id"],
        "run_scalar": event["run_scalar"],
    } for event in selected]
    save_json("solver_frames_j.json", frames)
    meta = {
        "sources": provenance,
        "orientation": "Native signs follow increasing route station and CCW XY as positive. B alignment flips its tangent and signed curvature for P4; theta_b_deg is measured from increasing A to aligned B.",
        "frequency": "Count per scheme, unordered primitive structure and audit angle rounded to 0.001 degrees; each released event counted once.",
        "threshold_context": "The 1 mm join/lift distance is a roster screening threshold in route chainage.",
    }
    if args.cases_only:
        save_json("geometry_cases.json", {**meta, "cases": selected})
        print(f"Wrote {len(frames)} solver frames for {len(events)} hash-verified crossing records.")
        return
    per_route = defaultdict(list)
    roster_counts = Counter()
    for event in events:
        scheme_routes = routes[event["scheme"]]
        for key, second in (("a", "b"), ("b", "a")):
            arm = event[f"path_{key}"]
            other = event[f"path_{second}"]
            arm["interaction"] = interaction_intervals(scheme_routes[arm["route_id"]],
                                                       scheme_routes[other["route_id"]], arm["station_mm"])
            per_route[event["scheme"], arm["route_id"]].append((event, key))
        bins = (5, 7.5, 12, 20, 30, 45, 60, 75, 91)
        maximum = next(value for value in bins if event["angle_deg"] < value)
        roster_counts[event["scheme"], maximum, event["structure_ordered"], event["arc_signs_native"],
                      event["radius_relation"], event["within_1mm_of_joint"], event["within_1mm_of_lift"]] += 1
    pair_rows = []
    for (scheme, route_id), neighbors in sorted(per_route.items()):
        ordered = sorted(neighbors, key=lambda pair: (pair[0]["path_" + pair[1]]["station_mm"], pair[0]["event_id"]))
        pair_rows.extend(near_pair_row(scheme, route_id, first, second) for first, second in zip(ordered, ordered[1:]))
    pair_rows.sort(key=lambda row: (row["scheme"], row["center_spacing_um"], row["shared_route"]))
    save_csv("geometry_inventory.csv", [inventory_row(event) for event in events])
    save_csv("k_neighbor_intervals.csv", pair_rows)
    save_json("geometry_cases.json", {**meta, "cases": selected})
    handoff = {
        "from_stage": "J", "target_stage": "K", "target_stage_started": False, **meta,
        "source_audit_index": INDEX.relative_to(ROOT).as_posix(),
        "source_audit_index_sha256": sha256(INDEX),
        "geometry_inventory": "geometry_inventory.csv",
        "all_adjacent_pair_geometry": "k_neighbor_intervals.csv",
        "counts": {
            "verified_crossings": len(events), "adjacent_pairs": len(pair_rows),
            "audit_same_layer_crossings_by_scheme": {scheme: count for (scheme, kind), count in audit_counts.items() if kind == "crossing"},
            "audit_projected_crossings_by_scheme": {scheme: count for (scheme, kind), count in audit_counts.items() if kind == "projected_crossing"},
            "negative_edge_gaps": {str(t): sum(row[f"t{t}_edge_gap_um"] is not None and row[f"t{t}_edge_gap_um"] < 0 for row in pair_rows) for t in THRESHOLDS_UM},
            "unbounded_edge_gaps": {str(t): sum(row[f"t{t}_edge_gap_um"] is None for row in pair_rows) for t in THRESHOLDS_UM},
        },
        "interaction_definition": {
            "thresholds_um": THRESHOLDS_UM, "coarse_scan_um": SCAN_MM * 1000, "per_side_search_cap_mm": CAP_MM,
            "method": "First interval around the released crossing within the selected minimum 3D centerline separation from any finite native primitive of the other route. Circles, lines and two-arc lifts are evaluated analytically; scan finds an exit, then bisection locates it. Sub-scan disconnects can be missed. Values are geometric screening distances with threshold sensitivity, without an optical coupling interpretation.",
            "edge_gap": "Along increasing shared-route arclength, second interval start minus first interval end. A negative signed gap denotes overlap. A search cap leaves that edge gap null.",
            "scope": "Adjacent coplanar released intersections of G4 and variable_radius. Projected or other-board events are only counted in the source summary. Native and simulation ports are separate coordinates.",
        },
        "reported_roster_strata": [
            {"scheme": key[0], "angle_upper_deg_exclusive": key[1], "ordered_structure": key[2],
             "native_signs": key[3], "radius_relation": key[4], "within_1mm_of_joint": key[5], "within_1mm_of_lift": key[6], "count": count}
            for key, count in sorted(roster_counts.items())
        ],
        "g4_event_581_neighbors": [row for row in pair_rows if row["scheme"] == "G4" and "581" in (row["event_1"], row["event_2"])],
        "closest_adjacent_by_scheme": {scheme: [row for row in pair_rows if row["scheme"] == scheme][:6] for scheme in SCHEMES},
        "notes_for_k": "Retain event ordering, both thresholds and geometry before building paired structures. Check third-arm proximity and boundaries when choosing a simulation window. No optical evidence is asserted by these geometry records.",
    }
    save_json("K_HANDOFF.json", handoff)
    print(f"Verified {len(events)} events, {len(pair_rows)} adjacent pairs and {len(selected)} selected cases.")


if __name__ == "__main__":
    main()


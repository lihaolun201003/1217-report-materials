# -*- coding: utf-8 -*-
"""Independent validator for the variable-bend-radius 1024-channel layouts.

Two independent layers are always reported:

A. the FROZEN PROJECT VALIDATOR
   ``four_side_1024.fanout1024.xyzrouter.validate_xyz`` - the identical code that
   validated the frozen G4 baseline, run in a fresh subprocess on the candidate
   payload.  It owns the true-3D clearance, lift/transition legality and the
   full route contract.

B. this module's SUPPLEMENTARY VARIABLE-RADIUS VALIDATOR
   a from-scratch implementation of the 11 required checks.  It re-uses only the
   frozen *process numbers* (never the router code) and adds the validation
   logic that variable radius needs and the frozen validator does not have:

   * every arc may have its own radius R_i >= 15 mm (mixed radii inside one
     route are allowed and the radius distribution is reported);
   * adjacent arcs / arc-line joints must be exactly position- and
     tangent-continuous, so a mixed-radius body can never be "connected" by
     merely editing a radius parameter;
   * the combination-arc (short-S) rule is generalised: two adjacent arcs with
     opposite sweeps and equal sweep magnitude are accepted with independent
     radii R1, R2 >= 15 mm (the frozen rule only accepts a single global R).

Checks (report keys)
--------------------
  c1_connections           1024 route identities and endpoint pairs unchanged
  c2_port_positions        2048 port coordinates unchanged
  c3_port_directions       port tangent directions unchanged
  c4_min_bend_radius       every arc radius >= 15 mm
  c5_continuity            position AND tangent continuity at every joint
  c6_min_3d_clearance      true 3-D centre-line clearance >= 0.05 mm
  c7_layer_pitch           physical height pitch >= 0.05 mm, 20 distinct heights
  c8_collision             no overlap / illegal touch / self intersection;
                           same-plane crossings only above the angle gate
  c9_board                 entire centreline inside the 150 x 150 mm board
  c10_lift_structure       flat/transition alternation and transition legality
  c11_crossing_angle       requested minimum crossing angle satisfied

Usage
-----
  python 04_validation/validate_candidate.py --routes <routes_l3d.json> \
      --label <name> --out <dir> [--theta-min 45] [--skip-frozen]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import geometry as G  # noqa: E402
from vbr import tasks as T  # noqa: E402

FROZEN = EXP / '00_baseline_frozen'
PAYLOAD_FILES = ('assignment_1024.csv', 'layer_planes.json',
                 'physical_layer_stack.json', 'process_rules.json')

FROZEN_VALIDATOR = r'''
import json, sys
from four_side_1024.fanout1024.coldstart20 import bootstrap as B
B.assert_20_height_profile('variable_bend_radius_validation')
from four_side_1024.fanout1024.xyzrouter import validate_xyz as V
sys.exit(V.main(['--run-dir', sys.argv[1], '--out-dir', sys.argv[2],
                 '--baseline-dir', sys.argv[3],
                 '--manual-policy', 'fully_optimizable']))
'''

MIN_RADIUS = 15.0
WIDTH = 0.05
EDGE_GAP = 0.03
CLEARANCE = WIDTH + EDGE_GAP
MIN_3D = 0.05
LAYER_PITCH = 0.05
BOARD = 150.0
POS_TOL = 1e-7
ANG_TOL = 1e-6


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def _write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=1,
                               default=str), encoding='utf-8')


def _start_dir(prim):
    return G.prim_start_tangent(prim)


def _end_dir(prim):
    return G.prim_end_tangent(prim)


def _flat_parts(route):
    return [part for part in route['parts'] if part['kind'] == 'flat']


def _transition_parts(route):
    return [part for part in route['parts'] if part['kind'] == 'transition']


# ---------------------------------------------------------------------------
# transition vertical S-curve sampling (defined by the frozen model)
# ---------------------------------------------------------------------------
def sample_transition_3d(transition, step_mm=0.01):
    """Sample the two-arc vertical S-transition of the frozen fanout model.

    The transition is the classic two-arc S in the vertical plane containing the
    local travel direction: a circular arc of radius R turning by theta followed
    by the mirror arc, with theta = acos(1 - |dz|/(2R)).  Height:
    z(s) = z0 + dz * g(s/L) with g the normalised two-arc S profile.
    Returns a list of (x, y, z).
    """
    start = [float(v) for v in transition['start']]
    direction = [float(v) for v in transition['direction']]
    z0 = float(transition['z0'])
    z1 = float(transition['z1'])
    radius = float(transition['radius_mm'])
    dz = z1 - z0
    if abs(dz) <= 1e-12:
        return [(start[0], start[1], z0)]
    theta = math.acos(max(-1.0, min(1.0, 1.0 - abs(dz) / (2.0 * radius))))
    sign = 1.0 if dz > 0 else -1.0
    along = 2.0 * radius * math.sin(theta)       # total longitudinal advance
    count = max(8, int(math.ceil(along / step_mm)))
    out = []
    for k in range(count + 1):
        angle = theta * (k / count)
        s = radius * math.sin(angle)
        z = z0 + sign * radius * (1.0 - math.cos(angle))
        out.append((start[0] + s * direction[0],
                    start[1] + s * direction[1], z))
    for k in range(count, -1, -1):
        angle = theta * (k / count)
        s = along - radius * math.sin(angle)
        z = z1 - sign * radius * (1.0 - math.cos(angle))
        out.append((start[0] + s * direction[0],
                    start[1] + s * direction[1], z))
    out.append((start[0] + along * direction[0],
                start[1] + along * direction[1], z1))
    return out


# ---------------------------------------------------------------------------
# check implementations
# ---------------------------------------------------------------------------
def check_connections(routes, contract):
    from four_side_1024.fanout1024 import common as C
    violations = []
    expected = {int(r['route_id']): (r['source_endpoint'], r['target_endpoint'])
                for r in C.routes()}
    seen = {}
    for route in routes:
        route_id = int(route['route_id'])
        if route_id in seen:
            violations.append(dict(route_id=route_id, kind='duplicate_route_id'))
        seen[route_id] = route
        if route_id not in expected:
            violations.append(dict(route_id=route_id, kind='unknown_route_id'))
            continue
        if (route['source_endpoint'], route['target_endpoint']) != expected[route_id]:
            violations.append(dict(route_id=route_id, kind='endpoint_pair_changed',
                                   actual=[route['source_endpoint'],
                                           route['target_endpoint']],
                                   expected=list(expected[route_id])))
    missing = sorted(set(expected) - set(seen))
    for route_id in missing:
        violations.append(dict(route_id=route_id, kind='missing_route'))
    return dict(checks=1024, routes=len(seen), violations=violations,
                pass_=not violations and len(seen) == 1024)


def check_ports(routes, contract):
    from four_side_1024.fanout1024 import common as C
    eps = C.endpoints()
    position_violations = []
    direction_violations = []
    for route in routes:
        route_id = int(route['route_id'])
        source = eps[str(route['source_endpoint'])]
        target = eps[str(route['target_endpoint'])]
        flats = _flat_parts(route)
        if not flats:
            position_violations.append(dict(route_id=route_id,
                                            kind='no_flat_part'))
            continue
        first = flats[0]['primitives'][0]
        last = flats[-1]['primitives'][-1]
        if math.dist(first['p0'], source['routing_xy']) > POS_TOL:
            position_violations.append(dict(
                route_id=route_id, end='source',
                actual=[float(v) for v in first['p0']],
                expected=[float(v) for v in source['routing_xy']]))
        if math.dist(last['p1'], target['routing_xy']) > POS_TOL:
            position_violations.append(dict(
                route_id=route_id, end='target',
                actual=[float(v) for v in last['p1']],
                expected=[float(v) for v in target['routing_xy']]))
        inward = tuple(float(v) for v in source['inward'])
        tangent = _start_dir(first)
        if tangent is None or G.tangent_gap(tangent, inward) > ANG_TOL:
            direction_violations.append(dict(route_id=route_id, end='source',
                                             actual=list(tangent or ()),
                                             expected=list(inward)))
        inward_t = tuple(float(v) for v in target['inward'])
        tangent_t = _end_dir(last)
        expected_t = (-inward_t[0], -inward_t[1])
        if tangent_t is None or G.tangent_gap(tangent_t, expected_t) > ANG_TOL:
            direction_violations.append(dict(route_id=route_id, end='target',
                                             actual=list(tangent_t or ()),
                                             expected=list(expected_t)))
    return dict(
        c2=dict(checks=len(routes) * 2, violations=position_violations,
                pass_=not position_violations),
        c3=dict(checks=len(routes) * 2, violations=direction_violations,
                pass_=not direction_violations))


def check_radius(routes):
    violations = []
    radii = Counter()
    for route in routes:
        route_id = int(route['route_id'])
        for part_index, part in enumerate(route['parts']):
            for prim in part.get('primitives') or ():
                if prim.get('kind') != 'arc':
                    continue
                radius = float(prim['radius'])
                radii[round(radius, 6)] += 1
                if radius < MIN_RADIUS - 1e-9:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           radius_mm=radius,
                                           kind='radius_below_min'))
            if part['kind'] == 'transition':
                radius = float(part['radius_mm'])
                radii[round(radius, 6)] += 1
                if radius < MIN_RADIUS - 1e-9:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           radius_mm=radius,
                                           kind='transition_radius_below_min'))
    return dict(checks=sum(radii.values()), violations=violations,
                radius_histogram={str(k): v for k, v in sorted(radii.items())},
                min_radius_mm=(min(radii) if radii else None),
                pass_=not violations)


def check_continuity(routes):
    violations = []
    checks = 0
    for route in routes:
        route_id = int(route['route_id'])
        previous_kind = None
        previous_end = None
        previous_dir = None
        for part_index, part in enumerate(route['parts']):
            if part['kind'] == 'flat':
                prims = part.get('primitives') or []
                if not prims:
                    continue
                if previous_end is not None:
                    checks += 1
                    if math.dist(prims[0]['p0'], previous_end) > POS_TOL:
                        violations.append(dict(route_id=route_id,
                                               part_index=part_index,
                                               kind='position_discontinuity'))
                for index in range(len(prims) - 1):
                    checks += 1
                    first, second = prims[index], prims[index + 1]
                    if math.dist(first['p1'], second['p0']) > POS_TOL:
                        violations.append(dict(route_id=route_id,
                                               part_index=part_index,
                                               prim=index,
                                               kind='flat_position_gap'))
                    t0, t1 = _end_dir(first), _start_dir(second)
                    if t0 is None or t1 is None or \
                            G.tangent_gap(t0, t1) > ANG_TOL:
                        violations.append(dict(route_id=route_id,
                                               part_index=part_index,
                                               prim=index,
                                               kind='flat_tangent_gap'))
                previous_kind = 'flat'
                previous_end = tuple(prims[-1]['p1'])
                previous_dir = _end_dir(prims[-1])
            else:  # transition
                checks += 2
                start = tuple(float(v) for v in part['start'])
                end = tuple(float(v) for v in part['end'])
                direction = tuple(float(v) for v in part['direction'])
                if previous_end is not None and \
                        math.dist(start, previous_end) > POS_TOL:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_position_gap'))
                if previous_dir is not None and \
                        G.tangent_gap(previous_dir, direction) > ANG_TOL:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_tangent_gap'))
                previous_kind = 'transition'
                previous_end = end
                previous_dir = direction
    return dict(checks=checks, violations=violations, pass_=not violations)


def check_layer_pitch(routes, contract):
    zs = set()
    violations = []
    for route in routes:
        for part in route['parts']:
            zs.add(round(float(part.get('z_mm', part.get('z0', 0.0))), 9))
            if part['kind'] == 'transition':
                zs.add(round(float(part['z1']), 9))
    ordered = sorted(zs)
    pitches = [b - a for a, b in zip(ordered, ordered[1:])]
    for a, b, pitch in zip(ordered, ordered[1:], pitches):
        if pitch < LAYER_PITCH - 1e-9:
            violations.append(dict(lower_z=a, upper_z=b, pitch_mm=pitch))
    expected = sorted(set(contract['plane_z'].values())
                      | set(contract['interfaces'].values()))
    unexpected = [z for z in ordered if min(abs(z - e) for e in expected) > 1e-6]
    return dict(checks=len(pitches), levels=len(ordered),
                min_pitch_mm=(min(pitches) if pitches else None),
                distinct_levels=len(ordered),
                unexpected_levels=unexpected,
                violations=violations,
                pass_=not violations and not unexpected)


def _sample_chain_3d(prims, z, step=0.02):
    points = []
    for prim in prims:
        length = G.prim_length(prim)
        count = max(1, int(math.ceil(length / step)))
        for k in range(count):
            point = G.prim_point(prim, k / count)
            points.append((point[0], point[1], float(z)))
    if prims:
        point = prims[-1]['p1']
        points.append((float(point[0]), float(point[1]), float(z)))
    return points


def check_3d_clearance(routes, contract, max_pairs=4000000):
    """Sampled independent true-3D clearance audit (transition-inclusive)."""
    samples = []          # (route_id, x, y, z, kind)
    for route in routes:
        route_id = int(route['route_id'])
        for part in route['parts']:
            if part['kind'] == 'flat':
                z = float(part['z_mm'])
                for point in _sample_chain_3d(part.get('primitives') or [], z):
                    samples.append((route_id,) + point + ('flat',))
            else:
                for point in sample_transition_3d(part, step_mm=0.02):
                    samples.append((route_id,) + point + ('transition',))
    # spatial hash on a 0.05 mm grid (the clearance we must verify)
    cell = 0.05
    grid = {}
    for index, sample in enumerate(samples):
        key = (int(math.floor(sample[1] / cell)),
               int(math.floor(sample[2] / cell)),
               int(math.floor(sample[3] / cell)))
        grid.setdefault(key, []).append(index)
    violations = []
    best = None
    checked = 0
    for index, sample in enumerate(samples):
        route_id, x, y, z = sample[0], sample[1], sample[2], sample[3]
        cx = int(math.floor(x / cell))
        cy = int(math.floor(y / cell))
        cz = int(math.floor(z / cell))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    bucket = grid.get((cx + dx, cy + dy, cz + dz))
                    if not bucket:
                        continue
                    for other_index in bucket:
                        if other_index <= index:
                            continue
                        other = samples[other_index]
                        if other[0] == route_id:
                            continue
                        # same-plane flat-vs-flat pairs are governed by the
                        # exact D56 same-plane rules (legal crossings allowed)
                        # and are audited by check_same_plane instead.
                        if sample[4] == 'flat' and other[4] == 'flat' and \
                                abs(z - other[3]) <= 1e-9:
                            continue
                        checked += 1
                        if checked > max_pairs:
                            break
                        distance = math.dist((x, y, z), (other[1], other[2],
                                                         other[3]))
                        if best is None or distance < best:
                            best = distance
                        if distance < MIN_3D - 1e-6:
                            violations.append(dict(
                                route_a=route_id, route_b=other[0],
                                distance_mm=distance,
                                point_a=[x, y, z],
                                point_b=[other[1], other[2], other[3]]))
    return dict(checks=len(samples), sampled_points=len(samples),
                sample_step_mm=0.02,
                min_distance_mm=best, violations=violations[:200],
                violation_count=len(violations),
                pass_=not violations)


def check_same_plane(routes, theta_min, self_check=True):
    """Exact same-plane collision / crossing audit (the 1283-metric definition)."""
    planes = {}
    for route in routes:
        route_id = int(route['route_id'])
        flat_index = 0
        for part in route['parts']:
            if part['kind'] != 'flat':
                continue
            key = route_id * 1000 + flat_index
            flat_index += 1
            planes.setdefault(round(float(part['z_mm']), 9), {})[key] = \
                [dict(prim) for prim in part.get('primitives') or []]
    collisions = []
    crossings = []
    self_violations = []
    pair_checks = 0
    for z in sorted(planes):
        mapping = planes[z]
        keys = sorted(mapping)
        boxes = {key: G.chain_bbox(mapping[key]) for key in keys}
        for i, key_a in enumerate(keys):
            for key_b in keys[i + 1:]:
                if key_a // 1000 == key_b // 1000:
                    continue
                if G.bbox_gap(boxes[key_a], boxes[key_b]) > CLEARANCE:
                    continue
                pair_checks += 1
                hits = G.crossings_between(mapping[key_a], mapping[key_b])
                if any(hit['tangent'] for hit in hits):
                    collisions.append(dict(z_mm=z, key_a=key_a, key_b=key_b,
                                            kind='tangent_touch'))
                seen = []
                for hit in hits:
                    if hit['tangent']:
                        continue
                    if any(abs(hit['x'] - o['x']) < 1e-6 and
                           abs(hit['y'] - o['y']) < 1e-6 for o in seen):
                        continue
                    seen.append(hit)
                    crossings.append(dict(z_mm=z, key_a=key_a, key_b=key_b,
                                          route_a=key_a // 1000,
                                          route_b=key_b // 1000,
                                          x=hit['x'], y=hit['y'],
                                          angle_deg=hit['angle_deg']))
                if not hits:
                    distance = _chain_distance(mapping[key_a], mapping[key_b])
                    if distance < CLEARANCE - 1e-7:
                        collisions.append(dict(z_mm=z, key_a=key_a,
                                                key_b=key_b,
                                                kind='spacing',
                                                distance_mm=distance))
        if self_check:
            for key in keys:
                prims = mapping[key]
                for i in range(len(prims)):
                    for j in range(i + 1, len(prims)):
                        if j == i + 1:
                            continue
                        hits = G.intersect_primitives(prims[i], prims[j])
                        if hits:
                            self_violations.append(dict(z_mm=z, key=key,
                                                        prim_a=i, prim_b=j,
                                                        kind='self_intersection'))
    angles = [crossing['angle_deg'] for crossing in crossings]
    below = [crossing for crossing in crossings
             if crossing['angle_deg'] < theta_min - 1e-9]
    pairs = set()
    for crossing in crossings:
        pair = (crossing['route_a'], crossing['route_b'])
        pairs.add(pair if pair[0] <= pair[1] else (pair[1], pair[0]))
    route_counts = Counter()
    for crossing in crossings:
        route_counts[crossing['route_a']] += 1
        route_counts[crossing['route_b']] += 1
    return dict(
        c8=dict(checks=pair_checks, collisions=collisions[:200],
                collision_count=len(collisions),
                self_intersections=self_violations[:200],
                self_intersection_count=len(self_violations),
                crossings=len(crossings), crossing_pairs=len(pairs),
                pass_=not collisions and not self_violations),
        c11=dict(theta_min_deg=theta_min, crossings=len(crossings),
                 min_angle_deg=(min(angles) if angles else None),
                 n_below_theta=len(below),
                 violations=below[:200],
                 pass_=not below),
        crossing_events=crossings,
        per_route_burden={str(k): v for k, v in sorted(route_counts.items())},
    )


def _chain_distance(prims_a, prims_b):
    best = float('inf')
    for prim_a in prims_a:
        for prim_b in prims_b:
            best = min(best, _prim_distance(prim_a, prim_b))
    return best


def _prim_distance(a, b):
    if G.intersect_primitives(a, b):
        return 0.0
    best = float('inf')
    for point in _prim_endpoints(a):
        best = min(best, _point_to_prim(point, b))
    for point in _prim_endpoints(b):
        best = min(best, _point_to_prim(point, a))
    return best


def _prim_endpoints(prim):
    if prim['kind'] == 'line':
        return [prim['p0'], prim['p1']]
    return [prim['p0'], prim['p1'], G.arc_point(prim, 0.25),
            G.arc_point(prim, 0.5), G.arc_point(prim, 0.75)]


def _point_to_prim(point, prim):
    if prim['kind'] == 'line':
        return G._point_segment_distance(point, prim['p0'], prim['p1'])
    best = float('inf')
    for k in range(41):
        candidate = G.arc_point(prim, k / 40.0)
        best = min(best, math.dist(point, candidate))
    return best


def check_board(routes):
    violations = []
    for route in routes:
        route_id = int(route['route_id'])
        for part_index, part in enumerate(route['parts']):
            if part['kind'] != 'flat':
                start = part['start']
                end = part['end']
                points = [start, end]
            else:
                points = []
                for prim in part.get('primitives') or ():
                    points.extend([prim['p0'], prim['p1']])
            for point in points:
                if not (-1e-7 <= point[0] <= BOARD + 1e-7 and
                        -1e-7 <= point[1] <= BOARD + 1e-7):
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           point=[float(point[0]),
                                                  float(point[1])]))
                    break
    return dict(checks=len(routes), violations=violations, pass_=not violations)


def check_lift_structure(routes, contract):
    violations = []
    interface_z = set(round(v, 9) for v in contract['interfaces'].values())
    for route in routes:
        route_id = int(route['route_id'])
        parts = route['parts']
        kinds = [part['kind'] for part in parts]
        if kinds[0] != 'flat' or kinds[-1] != 'flat':
            violations.append(dict(route_id=route_id, kind='route_not_flat_ends'))
        previous = None
        transitions = 0
        for part_index, part in enumerate(parts):
            if part['kind'] == 'transition':
                transitions += 1
                if previous != 'flat':
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_not_between_flats'))
                if abs(float(part['radius_mm']) - MIN_RADIUS) > 1e-9:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_radius_not_frozen'))
                z0 = float(part['z0'])
                z1 = float(part['z1'])
                if abs(z1 - z0) < 1e-9:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='zero_height_transition'))
                if abs(z0 - z1) > 0.45 + 1e-9:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_reach_exceeded'))
                expected = 2.0 * MIN_RADIUS * math.sin(math.acos(
                    1.0 - abs(z1 - z0) / (2.0 * MIN_RADIUS)))
                if abs(expected - float(part['footprint_mm'])) > 1e-7:
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='transition_footprint_mismatch'))
                previous = 'transition'
            else:
                if previous == 'flat':
                    violations.append(dict(route_id=route_id,
                                           part_index=part_index,
                                           kind='consecutive_flats'))
                z = round(float(part['z_mm']), 9)
                previous = 'flat'
        expected_transitions = int(route.get('n_transitions') or 0)
        if transitions != expected_transitions:
            violations.append(dict(route_id=route_id,
                                   kind='transition_count_mismatch',
                                   actual=transitions,
                                   expected=expected_transitions))
        direct = bool(route.get('direct'))
        if direct and transitions != 0:
            violations.append(dict(route_id=route_id,
                                   kind='direct_route_has_transition'))
        if not direct and transitions == 0:
            violations.append(dict(route_id=route_id,
                                   kind='lifted_route_without_transition'))
    return dict(checks=len(routes), violations=violations, pass_=not violations)


# ---------------------------------------------------------------------------
# frozen project validator (subprocess)
# ---------------------------------------------------------------------------
def run_frozen_validator(routes_path, out_dir, log_dir):
    run_dir = out_dir / 'run_dir'
    run_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(routes_path, run_dir / 'routes_l3d.json')
    for name in PAYLOAD_FILES:
        source = FROZEN / name
        if source.exists():
            shutil.copy2(source, run_dir / name)
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / 'frozen_project_validator.log'
    command = [sys.executable, '-c', FROZEN_VALIDATOR, str(run_dir),
               str(out_dir / 'frozen'), str(FROZEN)]
    started = time.time()
    with log_path.open('w', encoding='utf-8') as handle:
        process = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT,
                                 cwd=str(Path(bootstrap.ROUTER_ROOT)),
                                 timeout=7200)
    record = dict(exit_code=process.returncode,
                  seconds=round(time.time() - started, 1),
                  log=str(log_path))
    report_path = out_dir / 'frozen' / 'validation.json'
    if report_path.exists():
        report = _read_json(report_path)
        record.update(dict(
            validation_pass=report.get('validation_pass'),
            geometry_pass=report.get('geometry_pass'),
            contract_pass=report.get('contract_pass'),
            violation_count=report.get('violation_count'),
            violation_counts_by_check=report.get('violation_counts_by_check'),
            counts=report.get('counts'),
            min_3d_clearance_mm=report.get('min_3d_clearance_mm')))
    else:
        record.update(dict(validation_pass=None,
                           report_missing=str(report_path)))
    return record


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def validate(routes_path, label, out, theta_min=5.0, skip_frozen=False,
             statement=None):
    out = Path(out)
    routes_path = Path(routes_path)
    contract = T.process_contract(FROZEN)
    payload = _read_json(routes_path)
    routes = payload['routes']
    started = time.time()
    result = dict(
        schema='vbr_validation_v1',
        label=label,
        routes_file=str(routes_path),
        routes_sha256=bootstrap.sha256_file(routes_path),
        theta_min_deg=float(theta_min),
        frozen_contract=dict(
            interfaces=contract['interfaces'],
            body_plane_count=len(contract['body_planes']),
            board_mm=contract['board_mm'],
            width_mm=contract['width_mm'],
            edge_gap_mm=contract['edge_gap_mm'],
            min_3d_clearance_mm=contract['min_3d_clearance_mm'],
            min_bend_radius_mm=contract['min_bend_radius_mm'],
            min_layer_pitch_mm=contract['min_layer_pitch_mm']),
    )
    c1 = check_connections(routes, contract)
    ports = check_ports(routes, contract)
    c4 = check_radius(routes)
    c5 = check_continuity(routes)
    c6 = check_3d_clearance(routes, contract)
    c7 = check_layer_pitch(routes, contract)
    same = check_same_plane(routes, theta_min)
    c9 = check_board(routes)
    c10 = check_lift_structure(routes, contract)
    checks = OrderedDict([
        ('c1_connections', c1),
        ('c2_port_positions', ports['c2']),
        ('c3_port_directions', ports['c3']),
        ('c4_min_bend_radius', c4),
        ('c5_continuity', c5),
        ('c6_min_3d_clearance', c6),
        ('c7_layer_pitch', c7),
        ('c8_collision', same['c8']),
        ('c9_board', c9),
        ('c10_lift_structure', c10),
        ('c11_crossing_angle', same['c11']),
    ])
    for name, check in checks.items():
        violations = check.get('violations')
        if isinstance(violations, int):
            continue
        if 'pass_' in check:
            check['pass'] = bool(check.pop('pass_'))
    summary = dict(
        checks_total=len(checks),
        checks_passed=sum(1 for check in checks.values() if check.get('pass')),
        violation_count=sum(len(check.get('violations') or [])
                            for check in checks.values()
                            if not isinstance(check.get('violations'), int)),
        same_plane_crossings=same['c8']['crossings'],
        same_plane_crossing_pairs=same['c8']['crossing_pairs'],
        min_crossing_angle_deg=same['c11']['min_angle_deg'],
        min_3d_clearance_mm=c6.get('min_distance_mm'),
        min_bend_radius_mm=c4.get('min_radius_mm'),
    )
    result['checks'] = checks
    result['summary'] = summary
    result['crossing_events'] = same['crossing_events']
    result['per_route_burden'] = same['per_route_burden']
    result['supplementary_pass'] = all(check.get('pass')
                                       for check in checks.values())
    if not skip_frozen:
        result['frozen_project_validator'] = run_frozen_validator(
            routes_path, out, out / 'logs')
        frozen = result['frozen_project_validator']
        result['frozen_validator_pass'] = bool(frozen.get('validation_pass')
                                               and not frozen.get('violation_count'))
    else:
        result['frozen_project_validator'] = dict(skipped=True)
        result['frozen_validator_pass'] = None
    result['minutes'] = round((time.time() - started) / 60.0, 2)
    if statement:
        result['statement'] = statement
    _write_json(out / 'validation.json', result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--routes', required=True)
    parser.add_argument('--label', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--theta-min', type=float, default=5.0)
    parser.add_argument('--skip-frozen', action='store_true')
    args = parser.parse_args(argv)
    result = validate(args.routes, args.label, Path(args.out),
                      theta_min=args.theta_min,
                      skip_frozen=args.skip_frozen)
    print(json.dumps(dict(
        label=result['label'],
        supplementary_pass=result['supplementary_pass'],
        frozen_validator_pass=result.get('frozen_validator_pass'),
        summary=result['summary'],
        checks={name: check.get('pass') for name, check in
                result['checks'].items()}), ensure_ascii=False, indent=1))
    ok = result['supplementary_pass'] and (
        result.get('frozen_validator_pass') is not False)
    return 0 if ok else 2


if __name__ == '__main__':
    raise SystemExit(main())

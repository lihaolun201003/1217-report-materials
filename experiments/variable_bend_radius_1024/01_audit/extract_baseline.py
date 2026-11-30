# -*- coding: utf-8 -*-
"""Frozen-baseline audit for the 1024-channel variable-bend-radius experiment.

Reads the frozen G4 1024-channel / 20-height / 1283-crossing payload (copied into
``00_baseline_frozen`` with SHA256SUMS.csv), and

  1. verifies the payload hashes against the frozen manifest,
  2. re-derives the complete route inventory (1024 connections, frozen port
     positions/directions, 20 physical heights, per-route layer assignment,
     frozen fanout/transition geometry),
  3. independently RECOUNTS the same-plane D56 crossing events, route pairs,
     per-plane counts, per-route burden and crossing-angle distribution with the
     frozen strict D56 index, and refuses to continue if they do not reproduce
     the published 1283 / 1221 numbers,
  4. extracts, for every planar body part, the frozen start/end pose ("landing")
     that a variable-radius body must still connect, and classifies the arc
     structure of the frozen geometry,
  5. writes ``inventory.json``, ``tasks_by_plane.json`` and the audit CSV tables.

Nothing in this script writes outside ``01_audit`` and nothing touches the frozen
baseline.  Run with the project virtual environment:

    .venv\\Scripts\\python.exe experiments\\variable_bend_radius_1024\\01_audit\\extract_baseline.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
DEFAULT_ROUTER_ROOT = Path(r'C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D')
ROUTER_ROOT = Path(os.environ.get('WAVEGUIDE_ROUTER_ROOT', str(DEFAULT_ROUTER_ROOT))).resolve()
if str(ROUTER_ROOT) not in sys.path:
    sys.path.insert(0, str(ROUTER_ROOT))

FROZEN = EXP / '00_baseline_frozen'
AUDIT = EXP / '01_audit'

# published frozen baseline numbers (BEST_VALID.json / crossing_stats.json)
PUBLISHED = dict(routes=1024, failed=0, crossings=1283, crossing_pairs=1221,
                 routes_with_crossings=647, max_route_crossings=17,
                 total_length_mm=156597.221522,
                 routes_sha256='35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753')


# --------------------------------------------------------------------------- io
def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path, obj, indent=1):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=indent,
                               default=_json_default), encoding='utf-8')
    return path


def _json_default(value):
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (set, tuple)):
        return list(value)
    try:
        import numpy as np
        if isinstance(np.integer):
            return int(value)
        if isinstance(value, np.floating):
            return float(value)
    except Exception:
        pass
    return str(value)


def write_csv(path, rows, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open('w', newline='', encoding='utf-8-sig') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    return path


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _round(value, digits=9):
    return None if value is None else round(float(value), digits)


# ------------------------------------------------------------------------ main
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--radius', type=float, default=15.0,
                        help='FROZEN construction radius of the baseline payload')
    parser.add_argument('--min-cross-angle', type=float, default=5.0,
                        help='frozen D56 construction threshold (deg)')
    args = parser.parse_args(argv)

    from four_side_1024.fanout1024 import common as C
    from four_side_1024.d56.index import D56Index, prepare as d56_prepare
    from four_side_1024.fslw import config as FS
    from four_side_1024.fanout1024 import layer2d

    failures = []
    def check(condition, message):
        if not condition:
            failures.append(message)
        return bool(condition)

    # ---------------------------------------------------------- 1 hash check
    sums_path = FROZEN / 'SHA256SUMS.csv'
    hash_records = []
    frozen_manifest = {}
    for row in csv.DictReader(sums_path.read_text(encoding='utf-8-sig').splitlines()):
        frozen_manifest[row['file']] = row
    for name in sorted(frozen_manifest):
        path = FROZEN / name
        actual = sha256_file(path) if path.exists() else None
        ok = actual == frozen_manifest[name]['sha256']
        hash_records.append(dict(file=name, bytes=int(frozen_manifest[name]['bytes']),
                                 sha256=actual, matches_frozen_manifest=ok))
        check(ok, f'frozen payload hash mismatch: {name}')

    # ------------------------------------------------------ 2 load inventory
    payload = read_json(FROZEN / 'routes_l3d.json')
    routes = payload['routes']
    layer_planes = read_json(FROZEN / 'layer_planes.json')
    frozen_assignment = list(csv.DictReader(
        (FROZEN / 'assignment_1024.csv').read_text(encoding='utf-8-sig').splitlines()))
    published_stats = read_json(FROZEN / 'crossing_stats.json')
    frozen_validation = read_json(FROZEN / 'validation.json')

    check(len(routes) == 1024, 'frozen payload does not contain 1024 routes')
    check(int(payload.get('routed', 0)) == 1024, 'frozen payload routed != 1024')
    check(int(payload.get('failed', 0)) == 0, 'frozen payload failed != 0')
    check(len(frozen_assignment) == 1024, 'assignment_1024.csv row count != 1024')
    check(sha256_file(FROZEN / 'routes_l3d.json') == PUBLISHED['routes_sha256'],
          'routes_l3d.json sha256 does not match BEST_VALID.json')

    # physical heights: 20 planes (18 body + 2 interface), 50 um pitch
    body_planes = OrderedDict((int(k), float(v)) for k, v in
                              layer_planes['body_planes'].items())
    interfaces = {str(k): v for k, v in layer_planes['interfaces'].items()}
    plane_z = dict(body_planes)
    plane_label = {}
    for entry in layer_planes['planes']:
        plane_z[int(entry['plane_id'])] = float(entry['z_mm'])
        plane_label[int(entry['plane_id'])] = entry['label']
    z_values = sorted({round(float(z), 9) for z in plane_z.values()}
                      | {round(float(interfaces['z1']), 9),
                         round(float(interfaces['z2']), 9)})
    pitch = min(b - a for a, b in zip(z_values, z_values[1:]))
    check(len(body_planes) == 18, f'expected 18 body planes, got {len(body_planes)}')
    check(len(z_values) == 20, f'expected 20 distinct physical heights, got {len(z_values)}')
    check(pitch >= C.MIN_LAYER_PITCH_MM - 1e-9,
          f'physical height pitch {pitch} below 0.05 mm')

    # ------------------------------------------------- 3 port / endpoint check
    endpoints = C.endpoints()
    check(len(endpoints) == 2048, f'expected 2048 ports, got {len(endpoints)}')
    connectivity = {int(r['route_id']): (r['source_endpoint'], r['target_endpoint'])
                    for r in C.routes()}
    check(len(connectivity) == 1024, 'connectivity table is not 1024')

    port_errors = []
    for route in routes:
        rid = int(route['route_id'])
        want = connectivity.get(rid)
        if want is None:
            port_errors.append(dict(route_id=rid, error='unknown_route_id'))
            continue
        if (route['source_endpoint'], route['target_endpoint']) != want:
            port_errors.append(dict(route_id=rid, error='endpoint_pair_changed'))
            continue
        source = endpoints[route['source_endpoint']]
        target = endpoints[route['target_endpoint']]
        flat = [p for p in route['parts'] if p['kind'] == 'flat']
        first = flat[0]['primitives'][0]
        last = flat[-1]['primitives'][-1]
        p0 = first['p0']
        p1 = last['p1']
        expected_s = source['routing_xy']
        expected_t = target['routing_xy']
        if math.dist(p0, expected_s) > 1e-9:
            port_errors.append(dict(route_id=rid, error='source_xy_changed',
                                    actual=list(p0), expected=list(expected_s)))
        if math.dist(p1, expected_t) > 1e-9:
            port_errors.append(dict(route_id=rid, error='target_xy_changed',
                                    actual=list(p1), expected=list(expected_t)))
        # initial tangent must be the port inward direction (works for a line
        # lead as well as for the 15 interface-direct routes that start with an
        # arc directly at the port)
        d0 = _start_tangent(first)
        inward = tuple(float(v) for v in source['inward'])
        if d0 is None or math.dist(d0, inward) > 1e-9:
            port_errors.append(dict(route_id=rid, error='source_direction_wrong',
                                    actual=list(d0 or ()), expected=list(inward)))
        d1 = _end_tangent(last)
        inward_t = tuple(float(v) for v in target['inward'])
        expected_end = (-inward_t[0], -inward_t[1])
        if d1 is None or math.dist(d1, expected_end) > 1e-9:
            port_errors.append(dict(route_id=rid, error='target_direction_wrong',
                                    actual=list(d1 or ()),
                                    expected=list(expected_end)))
    check(not port_errors, f'{len(port_errors)} port position/direction errors')

    # --------------------------------------------- 4 flat-part / pose census
    assignment = {r['source_endpoint'] + '|' + r['target_endpoint']: r
                  for r in frozen_assignment}
    parts = []          # every flat part
    body_tasks = []     # flat parts on body planes -> the variable-radius task
    transition_records = []
    per_route = []
    for route in routes:
        rid = int(route['route_id'])
        z_if = float(interfaces[str(route['plane'])])
        part_index = 0
        for index, part in enumerate(route['parts']):
            if part['kind'] == 'transition':
                transition_records.append(dict(
                    route_id=rid, part_index=index, z0_mm=float(part['z0']),
                    z1_mm=float(part['z1']), dz_mm=float(part['dz_mm']),
                    radius_mm=float(part['radius_mm']),
                    footprint_mm=float(part['footprint_mm']),
                    theta_rad=float(part['theta_rad']),
                    start=[float(v) for v in part['start']],
                    end=[float(v) for v in part['end']],
                    direction=[float(v) for v in part['direction']],
                    length_mm=float(part['length_mm'])))
                continue
            prims = part['primitives']
            if not prims:
                continue
            z = float(part['z_mm'])
            is_body = abs(z - float(interfaces['z1'])) > 1e-9 and \
                abs(z - float(interfaces['z2'])) > 1e-9
            start = prims[0]['p0']
            end = prims[-1]['p1']
            d_start = _start_tangent(prims[0])
            d_end = _end_tangent(prims[-1])
            arcs = [p for p in prims if p['kind'] == 'arc']
            radii = sorted({round(float(p['radius']), 9) for p in arcs})
            sweep_total = sum(abs(float(p['sweep'])) for p in arcs)
            j_kappa = sum(abs(float(p['sweep'])) / float(p['radius']) for p in arcs
                          if float(p['radius']) > 0)
            length = sum(_prim_length(p) for p in prims)
            record = dict(
                route_id=rid, part_index=part_index, z_mm=z,
                is_body_plane=is_body,
                plane_role=('interface' if not is_body else 'body'),
                A=list(start), dA=list(d_start), B=list(end), dB=[-d_end[0], -d_end[1]],
                end_direction=list(d_end),
                n_primitives=len(prims), n_lines=len(prims) - len(arcs),
                n_arcs=len(arcs), arc_radii_mm=radii,
                min_radius_mm=(min(radii) if radii else None),
                cumulative_abs_sweep_rad=_round(sweep_total),
                j_kappa=round(j_kappa, 12), length_mm=round(length, 9),
                start_pose_A=route['parts'][index]['primitives'][0]['p0'],
                structure=_structure_of(prims, layer2d),
                multi_arc_regions=len(layer2d.local_multi_arc_regions(prims)),
            )
            parts.append(record)
            if is_body:
                body_tasks.append(record)
            part_index += 1
        flat_parts = [p for p in parts if p['route_id'] == rid]
        per_route.append(dict(
            route_id=rid, plane=route['plane'],
            source_side=route['source_side'], target_side=route['target_side'],
            relation=route['relation'], manual_group=route.get('manual_group') or '',
            layer_role=route.get('layer_role'),
            target_layer=int(route['target_layer']),
            target_z_mm=float(route['target_z_mm']),
            needs_transition=bool(route.get('needs_transition')),
            n_transitions=int(route['n_transitions']),
            n_flat_parts=len(flat_parts),
            n_body_parts=sum(1 for p in flat_parts if p['is_body_plane']),
            length_mm=float(route['length_mm']),
            xy_length_mm=float(route['xy_length_mm']),
            z_span_mm=float(route['z_span_mm']),
            start_z_mm=float(route['start_z_mm']),
            end_z_mm=float(route['end_z_mm']),
            lead_source_mm=route.get('lead_source_mm'),
            lead_target_mm=route.get('lead_target_mm')))

    check(len(parts) > 0, 'no flat parts found')
    direct_ids = set(int(r['route_id']) for r in routes if r.get('direct'))
    flat_counts = {}
    for part in parts:
        flat_counts[part['route_id']] = flat_counts.get(part['route_id'], 0) + 1
    weird = [r for r in per_route
             if ((r['n_body_parts'] < 1) if r['needs_transition']
                 else (r['n_body_parts'] != 0))]
    check(not weird, 'every lifted route must have at least one planar body part '
                     'and every interface-direct route none; '
                     f'{len(weird)} routes deviate')
    direct_bodies = [p for p in parts if not p['is_body_plane']
                     and p['route_id'] in direct_ids]
    intermediate = [p for p in parts
                    if not p['is_body_plane']
                    and p['route_id'] not in direct_ids
                    and 0 < p['part_index'] < flat_counts[p['route_id']] - 1]
    movable_parts = [p for p in parts if p['is_body_plane']] + direct_bodies + \
        intermediate
    check(len(movable_parts) == 1110,
          f'expected 1110 movable planar bodies, got {len(movable_parts)}')
    bad_radius = [p for p in parts if p['min_radius_mm'] is not None
                  and p['min_radius_mm'] < args.radius - 1e-9]
    check(not bad_radius, f'{len(bad_radius)} flat parts below the frozen radius')

    # frozen transitions: two-arc R15 S-curves, footprint formula
    check(all(abs(t['radius_mm'] - args.radius) <= 1e-12 for t in transition_records),
          'a frozen transition is not at the frozen radius')
    transition_errors = []
    for t in transition_records:
        expected = 2.0 * args.radius * math.sin(
            math.acos(1.0 - abs(t['dz_mm']) / (2.0 * args.radius)))
        if abs(expected - t['footprint_mm']) > 1e-7:
            transition_errors.append(t['route_id'])
    check(not transition_errors, 'transition footprint formula mismatch')

    # --------------------------------- 5 independent crossing recount (D56)
    groups = defaultdict(lambda: defaultdict(dict))   # z -> key -> primitives
    key_of = {}
    for part in parts:
        key = int(part['route_id']) * 1000 + int(part['part_index'])
        groups[round(part['z_mm'], 9)][key] = part
        key_of[key] = part
    events = []
    per_part_cross = Counter()
    plane_summary = []
    for z in sorted(groups):
        index = D56Index(width=FS.WIDTH_MM, gap=FS.EDGE_GAP_MM,
                         sagitta=FS.SAGITTA_MM,
                         min_cross_angle_deg=args.min_cross_angle,
                         crossing_policy='strict')
        # rebuild original primitives for each part in this plane
        raw = {}
        for key in groups[z]:
            part = groups[z][key]
            raw[key] = _part_primitives(payload, part)
            index.add(key, d56_prepare(raw[key]))
        plane_events = 0
        plane_pairs = set()
        for key in sorted(groups[z]):
            evaluation = index.evaluate(d56_prepare(raw[key]), exclude=(key,))
            if not evaluation.valid:
                failures.append(f'D56 recount invalid at z={z} key={key}: '
                                f'{evaluation.reason}')
                break
            for crossing in evaluation.crossings:
                other = int(crossing['other'])
                if key < other:
                    events.append(dict(z_mm=z, key_a=key, key_b=other,
                                       route_a=key // 1000, route_b=other // 1000,
                                       x=crossing['x'], y=crossing['y'],
                                       angle_deg=crossing['angle_deg']))
                    plane_events += 1
                    plane_pairs.add((key, other))
                    per_part_cross[key] += 1
                    per_part_cross[other] += 1
        plane_summary.append(dict(z_mm=z, parts=len(groups[z]),
                                  crossings=plane_events, crossing_pairs=len(plane_pairs)))
    n_events = len(events)
    n_pairs = len({(e['route_a'], e['route_b']) if e['route_a'] <= e['route_b']
                   else (e['route_b'], e['route_a']) for e in events})
    route_cross = Counter()
    for e in events:
        route_cross[e['route_a']] += 1
        route_cross[e['route_b']] += 1
    angles = [e['angle_deg'] for e in events]
    angle_buckets = OrderedDict([
        ('lt_15', sum(1 for a in angles if a < 15.0)),
        ('lt_30', sum(1 for a in angles if a < 30.0)),
        ('lt_45', sum(1 for a in angles if a < 45.0)),
        ('lt_60', sum(1 for a in angles if a < 60.0)),
        ('lt_90', sum(1 for a in angles if a < 90.0)),
    ])
    recount = dict(published_crossings=PUBLISHED['crossings'],
                   recomputed_crossings=n_events,
                   published_crossing_pairs=PUBLISHED['crossing_pairs'],
                   recomputed_crossing_pairs=n_pairs,
                   published_routes_with_crossings=PUBLISHED['routes_with_crossings'],
                   recomputed_routes_with_crossings=len(route_cross),
                   published_max_route_crossings=PUBLISHED['max_route_crossings'],
                   recomputed_max_route_crossings=(max(route_cross.values())
                                                   if route_cross else 0),
                   min_angle_deg=min(angles) if angles else None,
                   angle_thresholds=angle_buckets,
                   reproduces_published=(n_events == PUBLISHED['crossings']
                                         and n_pairs == PUBLISHED['crossing_pairs']
                                         and len(route_cross)
                                         == PUBLISHED['routes_with_crossings']
                                         and (max(route_cross.values())
                                              if route_cross else 0)
                                         == PUBLISHED['max_route_crossings']))
    check(recount['reproduces_published'],
          'independent crossing recount does NOT reproduce the published '
          f"1283/1221 numbers (events={n_events}, pairs={n_pairs})")
    # published per-plane comparison
    published_planes = {round(float(p['z_mm']), 9): p
                        for p in published_stats.get('planes') or []}
    plane_rows = []
    for row in plane_summary:
        pub = published_planes.get(round(row['z_mm'], 9), {})
        plane_rows.append(dict(z_mm=row['z_mm'],
                               label=plane_label.get(_plane_id_for(z=row['z_mm'],
                                                                   plane_z=plane_z), ''),
                               parts=row['parts'],
                               recomputed_crossings=row['crossings'],
                               published_crossings=pub.get('crossings'),
                               recomputed_pairs=row['crossing_pairs'],
                               published_pairs=pub.get('crossing_pairs'),
                               matches=(pub.get('crossings') == row['crossings'])))
        check(pub.get('crossings') == row['crossings'],
              f"per-plane crossing mismatch at z={row['z_mm']}")

    # --------------------------------------------- 6 per-route crossing load
    route_rows = []
    for record in per_route:
        rid = record['route_id']
        route_rows.append(dict(
            route_id=rid,
            crossings=route_cross.get(rid, 0),
            plane=record['plane'],
            target_layer=record['target_layer'],
            target_z_mm=record['target_z_mm'],
            relation=record['relation'],
            manual_group=record['manual_group'],
            n_transitions=record['n_transitions'],
            length_mm=record['length_mm']))
    counts = [row['crossings'] for row in route_rows]
    counts_with = [value for value in counts if value > 0]
    counts_sorted = sorted(counts)
    p95 = counts_sorted[int(round(0.95 * (len(counts_sorted) - 1)))]
    route_stats = dict(
        routes=len(counts), routes_with_crossings=len(counts_with),
        mean_over_all=round(sum(counts) / len(counts), 9),
        mean_over_with_crossings=round(sum(counts_with) / max(1, len(counts_with)), 9),
        p95=p95, max=max(counts),
        histogram={str(k): v for k, v in sorted(Counter(counts).items())})

    # ------------------------------------------------- 7 structure inventory
    structure_counts = Counter(p['structure'] for p in body_tasks)
    multi_arc_routes = sum(1 for p in body_tasks if p['multi_arc_regions'] > 0)
    arc_count_hist = Counter(p['n_arcs'] for p in body_tasks)
    transition_stats = dict(
        total=len(transition_records),
        per_route=dict(Counter(r['n_transitions'] for r in per_route)),
        radius_mm=sorted({t['radius_mm'] for t in transition_records}),
        dz_values=sorted({round(t['dz_mm'], 9) for t in transition_records}),
        total_footprint_mm=round(sum(t['footprint_mm'] for t in transition_records), 9))

    # -------------------------------------------------------------- 8 output
    tasks_by_plane = OrderedDict()
    for part in body_tasks:
        layer_id = int(round(_plane_id_for(z=part['z_mm'], plane_z=plane_z)))
        entry = tasks_by_plane.setdefault(str(layer_id), dict(
            layer_id=layer_id, z_mm=plane_z[layer_id],
            label=plane_label.get(layer_id, ''), tasks=[]))
        entry['tasks'].append(dict(
            route_id=part['route_id'], part_index=part['part_index'],
            A=part['A'], dA=part['dA'], B=part['B'], dB=part['dB'],
            length_mm=part['length_mm'], n_arcs=part['n_arcs'],
            n_primitives=part['n_primitives'],
            min_radius_mm=part['min_radius_mm'],
            j_kappa=part['j_kappa'],
            cumulative_abs_sweep_rad=part['cumulative_abs_sweep_rad'],
            structure=part['structure']))
    tasks_by_plane = OrderedDict(
        (key, dict(entry, tasks=sorted(entry['tasks'], key=lambda t: t['route_id'])))
        for key, entry in sorted(tasks_by_plane.items(), key=lambda kv: int(kv[0])))
    n_body_task = sum(len(e['tasks']) for e in tasks_by_plane.values())
    check(n_body_task == len(body_tasks),
          f'expected {len(body_tasks)} movable body tasks, got {n_body_task}')

    inventory = dict(
        schema='variable_bend_radius_baseline_inventory_v1',
        generated_by='01_audit/extract_baseline.py',
        router_root=str(ROUTER_ROOT),
        frozen_payload=dict(directory=str(FROZEN), files=hash_records,
                            all_hashes_match=all(r['matches_frozen_manifest']
                                                 for r in hash_records)),
        connectivity=dict(routes=1024, ports=len(endpoints),
                          port_position_errors=port_errors,
                          port_contract_unchanged=not port_errors),
        height_model=dict(interface_z_mm=interfaces,
                          body_planes_mm={str(k): v for k, v in body_planes.items()},
                          plane_labels={str(k): v for k, v in plane_label.items()},
                          body_plane_count=len(body_planes),
                          distinct_physical_heights=len(z_values),
                          min_pitch_mm=round(pitch, 12),
                          min_pitch_required_mm=C.MIN_LAYER_PITCH_MM),
        process=dict(board_mm=FS.BOARD_MM, width_mm=FS.WIDTH_MM,
                     edge_gap_mm=FS.EDGE_GAP_MM, clearance_mm=FS.CLEARANCE_MM,
                     sagitta_mm=FS.SAGITTA_MM, frozen_radius_mm=args.radius,
                     min_cross_angle_deg=args.min_cross_angle),
        routes=dict(count=len(routes), failed=int(payload['failed']),
                    total_length_mm=round(sum(r['length_mm'] for r in per_route), 9),
                    published_total_length_mm=PUBLISHED['total_length_mm'],
                    transitions=transition_stats,
                    n_flat_parts=len(parts),
                    n_body_parts=len(body_tasks),
                    n_movable_parts=len(movable_parts),
                    n_body_plane_parts=sum(1 for p in parts
                                           if p['is_body_plane']),
                    n_direct_interface_bodies=len(direct_bodies),
                    n_intermediate_interface_bodies=len(intermediate),
                    n_frozen_leads=(len(parts) - len(movable_parts))),
        crossings=dict(recount=recount, per_plane=plane_rows,
                       per_route=route_stats, events=events),
        structures=dict(structure_counts=dict(structure_counts),
                        arc_count_histogram={str(k): v for k, v in
                                             sorted(arc_count_hist.items())},
                        planar_multi_arc_routes=multi_arc_routes,
                        published_multi_arc_routes=658),
        frozen_validation=dict(
            validation_pass=frozen_validation.get('validation_pass'),
            geometry_pass=frozen_validation.get('geometry_pass'),
            contract_pass=frozen_validation.get('contract_pass'),
            violation_count=frozen_validation.get('violation_count'),
            min_3d_clearance_mm=((frozen_validation.get('counts') or {})
                                 .get('min_3d_clearance_mm')),
            min_non_crossing_centerline_mm=((frozen_validation.get('counts') or {})
                                            .get('min_non_crossing_centerline_mm')),
            radius_audit=((frozen_validation.get('checks') or {})
                          .get('radius')),
            same_plane_crossings=((frozen_validation.get('counts') or {})
                                  .get('same_plane_crossings'))),
        audit_failures=failures,
    )
    write_json(AUDIT / 'inventory.json', inventory)
    write_json(AUDIT / 'tasks_by_plane.json', dict(
        schema='variable_bend_radius_frozen_body_tasks_v1',
        note='Frozen poses of every planar body part.  A variable-radius body '
             'must connect A (tangent dA) to B (arriving with tangent -dB) on '
             'the given physical plane; z is NEVER changed by experiments 1-3.',
        process=inventory['process'],
        planes=tasks_by_plane))
    write_csv(AUDIT / 'audit_parts.csv', parts)
    write_csv(AUDIT / 'audit_routes.csv', route_rows)
    write_csv(AUDIT / 'audit_plane_crossings.csv', plane_rows)
    write_csv(AUDIT / 'audit_crossing_events.csv', events)
    write_csv(AUDIT / 'audit_hash_check.csv', hash_records)

    print(json.dumps(dict(
        ok=not failures,
        failures=failures,
        routes=len(routes),
        body_tasks=len(body_tasks),
        crossings=recount['recomputed_crossings'],
        crossing_pairs=recount['recomputed_crossing_pairs'],
        reproduces_published=recount['reproduces_published'],
        min_angle_deg=recount['min_angle_deg'],
        angle_thresholds=recount['angle_thresholds'],
        per_route=route_stats,
        structures=dict(structure_counts),
        multi_arc_routes=multi_arc_routes,
        transitions=transition_stats,
        min_pitch_mm=pitch,
        frozen_validation=inventory['frozen_validation']), ensure_ascii=False, indent=1))
    return 0 if not failures else 1


# ---------------------------------------------------------------- helpers
def _prim_length(prim):
    if prim['kind'] == 'line':
        return math.hypot(prim['p1'][0] - prim['p0'][0],
                          prim['p1'][1] - prim['p0'][1])
    return abs(float(prim['sweep'])) * float(prim['radius'])


def _start_tangent(prim):
    if prim['kind'] == 'line':
        dx = prim['p1'][0] - prim['p0'][0]
        dy = prim['p1'][1] - prim['p0'][1]
        norm = math.hypot(dx, dy)
        return (dx / norm, dy / norm) if norm > 1e-15 else (0.0, 0.0)
    angle = float(prim['start_angle'])
    sweep = float(prim['sweep'])
    sign = 1.0 if sweep >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def _end_tangent(prim):
    if prim['kind'] == 'line':
        return _start_tangent(prim)
    angle = float(prim['start_angle']) + float(prim['sweep'])
    sweep = float(prim['sweep'])
    sign = 1.0 if sweep >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def _structure_of(primitives, layer2d):
    """Frozen patent-structure classes of a body chain (existing classifier)."""
    try:
        kinds = sorted(layer2d.structure_types_of_primitives(primitives))
        return '+'.join(kinds) if kinds else 'plain'
    except Exception:
        return 'unclassified'


_ROUTE_PRIM_CACHE = None


def _part_primitives(payload, part):
    """Return the exact primitives of one frozen flat part."""
    global _ROUTE_PRIM_CACHE
    if _ROUTE_PRIM_CACHE is None:
        _ROUTE_PRIM_CACHE = {}
        by_id = {}
        for route in payload['routes']:
            by_id[int(route['route_id'])] = route
        _ROUTE_PRIM_CACHE['routes'] = by_id
    route = _ROUTE_PRIM_CACHE['routes'][int(part['route_id'])]
    flat_index = 0
    for candidate in route['parts']:
        if candidate['kind'] != 'flat':
            continue
        if flat_index == int(part['part_index']):
            return candidate['primitives']
        flat_index += 1
    raise KeyError(f"flat part {part['part_index']} of route {part['route_id']} "
                   "not found")


def _plane_id_for(z, plane_z):
    for plane_id, value in plane_z.items():
        if abs(float(value) - float(z)) <= 1e-9:
            return int(plane_id)
    interfaces = {1001: 0.025, 1002: 0.525}
    for plane_id, value in interfaces.items():
        if abs(float(value) - float(z)) <= 1e-9:
            return int(plane_id)
    return None


if __name__ == '__main__':
    raise SystemExit(main())

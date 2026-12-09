# -*- coding: utf-8 -*-
"""Frozen planar model: tasks and fixed obstacles for the radius experiments.

The experiment freezes the entire Z structure (fanout / layer transitions), the
1024 connections, the 2048 port positions and directions, the board, the 20
physical heights, the layer assignment and the process rules.  The ONLY degree
of freedom is the geometry of every *planar body part*: for each of them the
frozen start pose ``A`` (tangent ``dA``) and end pose ``B`` (arrival tangent
``-dB``) are read out of the frozen payload and must be reproduced exactly.

Body parts
----------
A frozen route is a sequence  ``flat, transition, flat, ..., transition, flat``
The first and the last flat part of a lifted route are the fixed port *leads*
(they belong to the frozen fanout and are kept bit-identical).  Every other
flat part - including the whole body of the 92 interface-direct routes - is a
**movable planar body** and is the unit of every experiment in this study.

Frozen leads are inserted into the same-plane D56 index as immutable blockers,
so re-routed bodies must still respect the original same-layer rules against
them.

Nothing here changes the frozen payload; this module is read-only.
"""
from __future__ import annotations

import csv
import math
import json
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

from . import geometry as G

EXPECTED = dict(routes=1024, ports=2048, crossings=1283, crossing_pairs=1221,
                body_planes=18, physical_heights=20, movable_parts=1110)


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path, obj, indent=1):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=indent,
                               default=_default), encoding='utf-8')
    return path


def _default(value):
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (set, tuple)):
        return list(value)
    try:
        import numpy as np
        if isinstance(np.integer):
            return int(value)
        if isinstance(np.floating):
            return float(value)
        if isinstance(np.ndarray):
            return value.tolist()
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


# ---------------------------------------------------------------------------
# process constants (single source of truth: the frozen payload itself)
# ---------------------------------------------------------------------------
def process_contract(frozen_dir):
    frozen_dir = Path(frozen_dir)
    payload = read_json(frozen_dir / 'routes_l3d.json')
    layer_planes = read_json(frozen_dir / 'layer_planes.json')
    rules = read_json(frozen_dir / 'process_rules.json')
    interfaces = {str(k): float(v) for k, v in layer_planes['interfaces'].items()}
    body = OrderedDict((int(k), float(v)) for k, v in
                       layer_planes['body_planes'].items())
    plane_z = dict(body)
    plane_z[int(1001)] = interfaces['z1']
    plane_z[int(1002)] = interfaces['z2']
    label = {}
    for entry in layer_planes['planes']:
        label[int(entry['plane_id'])] = entry['label']
    contract = dict(
        frozen_dir=str(frozen_dir),
        payload=payload,
        layer_planes=layer_planes,
        process_rules=rules,
        interfaces=interfaces,
        body_planes=body,
        plane_z=plane_z,
        plane_label=label,
        board_mm=float(rules.get('board_mm', 150.0)),
        width_mm=float(rules.get('waveguide_width_mm', 0.05)),
        edge_gap_mm=float(rules.get('min_edge_gap_mm', 0.03)),
        clearance_mm=float(rules.get('min_centerline_clearance_mm', 0.08)),
        min_3d_clearance_mm=float(rules.get('min_3d_clearance_mm', 0.05)),
        min_layer_pitch_mm=float(rules.get('min_layer_pitch_mm', 0.05)),
        min_bend_radius_mm=float(rules.get('min_bend_radius_mm', 15.0)),
        frozen_radius_mm=float(layer_planes.get('frozen_radius_mm', 15.0)),
        sagitta_mm=0.0005,
        min_cross_angle_deg=5.0,
    )
    return contract


# ---------------------------------------------------------------------------
# flat-part model
# ---------------------------------------------------------------------------
def build_planar_model(contract):
    """Split every frozen route into (frozen lead | movable planar body) parts."""
    payload = contract['payload']
    interfaces = set(round(v, 9) for v in contract['interfaces'].values())
    parts = []
    for route in payload['routes']:
        route_id = int(route['route_id'])
        flats = [part for part in route['parts'] if part['kind'] == 'flat']
        for flat_counter, part in enumerate(flats):
            prims = part.get('primitives') or []
            if not prims:
                continue
            index = [i for i, candidate in enumerate(route['parts'])
                     if candidate is part][0]
            z = float(part['z_mm'])
            on_interface = round(z, 9) in interfaces
            is_first = flat_counter == 0
            is_last = flat_counter == len(flats) - 1
            direct = bool(route.get('direct'))
            movable = direct or not (is_first or is_last)
            record = dict(
                key=route_id * 1000 + flat_counter,
                route_id=route_id, flat_index=flat_counter,
                part_index=index, z_mm=z, on_interface=on_interface,
                movable=bool(movable), direct=direct,
                primitives=[dict(p) for p in prims],
                A=list(prims[0]['p0']),
                dA=list(G.prim_start_tangent(prims[0])),
                B=list(prims[-1]['p1']),
                dB=[-v for v in _end_dir(prims)],
                end_direction=list(_end_dir(prims)),
                length_mm=G.path_length(prims),
                n_arcs=G.n_arcs(prims),
                n_lines=G.n_lines(prims),
                arc_radii_mm=G.arc_radii(prims),
                min_radius_mm=G.min_radius(prims),
                cumulative_abs_sweep_rad=G.cumulative_abs_sweep(prims),
                j_kappa=G.j_kappa(prims),
                n_transitions=int(route.get('n_transitions') or 0),
                relation=route.get('relation'),
                manual_group=route.get('manual_group') or '',
                target_layer=int(route['target_layer']),
                plane=route['plane'],
                source_side=route.get('source_side'),
                target_side=route.get('target_side'),
            )
            parts.append(record)
    planes = OrderedDict()
    for part in parts:
        key = round(part['z_mm'], 9)
        entry = planes.setdefault(key, dict(
            z_mm=part['z_mm'], movable=[], frozen=[], n_movable=0,
            n_frozen=0))
        if part['movable']:
            entry['movable'].append(part)
        else:
            entry['frozen'].append(part)
    for entry in planes.values():
        entry['n_movable'] = len(entry['movable'])
        entry['n_frozen'] = len(entry['frozen'])
        entry['movable'].sort(key=lambda item: item['route_id'])
        entry['frozen'].sort(key=lambda item: item['key'])
    return dict(parts=parts, planes=planes,
                n_movable=sum(1 for p in parts if p['movable']),
                n_frozen=sum(1 for p in parts if not p['movable']),
                routes=payload['routes'])


def _end_dir(prims):
    tangent = G.prim_end_tangent(prims[-1])
    if tangent is None:
        raise ValueError('degenerate end primitive')
    return tangent


# ---------------------------------------------------------------------------
# tasks handed to the radius router
# ---------------------------------------------------------------------------
def task_of(part, contract):
    """A router task: frozen pose + the frozen topology (if decomposable)."""
    from . import patterns as P
    decomposed = None
    try:
        decomposed = P.decompose(part['primitives'])
    except Exception:
        decomposed = None
    task = dict(
        key=part['key'], route_id=part['route_id'],
        flat_index=part['flat_index'], z_mm=part['z_mm'],
        A=part['A'], dA=part['dA'], B=part['B'], dB=part['dB'],
        end_direction=part['end_direction'],
        relation=part['relation'], manual_group=part['manual_group'],
        source_side=part['source_side'], target_side=part['target_side'],
        target_layer=part['target_layer'],
        frozen_primitives=part['primitives'],
        reference_primitives=part['primitives'],
        poses_match_frozen=True,
        frozen_metrics=dict(length_mm=part['length_mm'],
                            n_arcs=part['n_arcs'],
                            n_lines=part['n_lines'],
                            min_radius_mm=part['min_radius_mm'],
                            cumulative_abs_sweep_rad=part['cumulative_abs_sweep_rad'],
                            j_kappa=part['j_kappa']),
        target_z_mm=part['z_mm'],
    )
    if decomposed is not None:
        pattern, lengths, radii = decomposed
        task['frozen_pattern'] = pattern
        task['frozen_lengths'] = lengths
        task['frozen_group_radii'] = radii
    return task


def build_tasks(contract):
    model = build_planar_model(contract)
    planes = OrderedDict()
    for z in sorted(model['planes']):
        entry = model['planes'][z]
        if not entry['movable']:
            continue
        planes[z] = dict(
            z_mm=z,
            tasks=[task_of(part, contract) for part in entry['movable']],
            frozen=[dict(key=part['key'], primitives=part['primitives'],
                         route_id=part['route_id'], z_mm=z)
                    for part in entry['frozen']],
        )
    return planes


# ---------------------------------------------------------------------------
# E4: re-place every body after a re-optimised layer assignment
# ---------------------------------------------------------------------------
def footprint_mm(dz_mm, radius=15.0):
    dz = abs(float(dz_mm))
    if dz <= 0.0:
        return 0.0
    if dz >= 2.0 * radius:
        raise ValueError('layer change exceeds the two-arc transition reach')
    return 2.0 * radius * math.sin(math.acos(1.0 - dz / (2.0 * radius)))


def save_planes(planes, path):
    """Persist a plane-task model (used by the E4 layer-assignment override)."""
    payload = OrderedDict()
    for key, entry in planes.items():
        payload[str(key)] = dict(
            z_mm=float(entry['z_mm']),
            tasks=entry['tasks'], frozen=entry['frozen'])
    return write_json(path, payload)


def load_planes(path):
    raw = read_json(path)
    planes = OrderedDict()
    for key, entry in raw.items():
        planes[round(float(key), 9)] = dict(
            z_mm=float(entry['z_mm']), tasks=list(entry['tasks']),
            frozen=list(entry['frozen']))
    return planes


def reassignable_routes(contract):
    """Routes whose body plane may be re-optimised (hard constraints frozen).

    Frozen: the 368 manual-U routes, the 92 interface-direct routes and the 36
    native multi-excursion routes (4 or 6 transitions).  Everything else - the
    single-body-plane routes with 2 transitions - may change plane.
    """
    payload = contract['payload']
    allowed = sorted(int(layer) for layer in contract['body_planes'])
    out = OrderedDict()
    for route in payload['routes']:
        route_id = int(route['route_id'])
        if bool(route.get('direct')):
            continue
        if int(route.get('n_transitions') or 0) != 2:
            continue
        if str(route.get('manual_group') or '').strip():
            continue
        plane = str(route['plane'])
        out[route_id] = dict(
            route_id=route_id, plane=plane,
            domain=list(allowed),
            frozen_layer=int(route['target_layer']),
            source_endpoint=route['source_endpoint'],
            target_endpoint=route['target_endpoint'],
            source_side=route.get('source_side'),
            target_side=route.get('target_side'),
            relation=route.get('relation'),
            lead_source_mm=float(route.get('lead_source_mm') or 0.0),
            lead_target_mm=float(route.get('lead_target_mm') or 0.0),
        )
    return out


def body_part_by_route(model):
    """Map ``route_id -> movable body part`` for one-body-plane routes."""
    mapping = {}
    counts = Counter()
    for part in model['parts']:
        if not part['movable']:
            continue
        counts[part['route_id']] += 1
        mapping[part['route_id']] = part
    return dict((rid, part) for rid, part in mapping.items() if counts[rid] == 1)


def build_tasks_for_assignment(contract, assignment):
    """Build the plane tasks under a new ``{route_id: target_layer}`` map."""
    from four_side_1024.fanout1024 import common as C
    model = build_planar_model(contract)
    planes = build_tasks(contract)
    payload = {int(r['route_id']): r for r in contract['payload']['routes']}
    body_by_route = body_part_by_route(model)
    eps = C.endpoints()
    plane_z = contract['plane_z']
    changed = 0
    new_tasks = OrderedDict()
    for z in sorted(planes):
        new_tasks[z] = dict(z_mm=planes[z]['z_mm'], tasks=[], frozen=planes[z]['frozen'])
    for z in sorted(planes):
        for task in planes[z]['tasks']:
            route_id = int(task['route_id'])
            target_layer = assignment.get(route_id)
            part = body_by_route.get(route_id)
            if target_layer is None or part is None:
                new_tasks[z]['tasks'].append(task)
                continue
            target_z = float(plane_z[int(target_layer)])
            if abs(target_z - float(task['z_mm'])) < 1e-9:
                new_tasks[z]['tasks'].append(task)
                continue
            route = payload[route_id]
            source = eps[str(route['source_endpoint'])]
            target = eps[str(route['target_endpoint'])]
            p_s = (float(source['routing_xy'][0]), float(source['routing_xy'][1]))
            p_t = (float(target['routing_xy'][0]), float(target['routing_xy'][1]))
            d_s = (float(source['inward'][0]), float(source['inward'][1]))
            d_t = (float(target['inward'][0]), float(target['inward'][1]))
            interface = contract['interfaces'][str(route['plane'])]
            dz = target_z - interface
            drop_s = footprint_mm(dz) + float(route.get('lead_source_mm') or 0.0)
            drop_t = footprint_mm(dz) + float(route.get('lead_target_mm') or 0.0)
            A = (p_s[0] + drop_s * d_s[0], p_s[1] + drop_s * d_s[1])
            B = (p_t[0] + drop_t * d_t[0], p_t[1] + drop_t * d_t[1])
            updated = dict(task)
            updated.update(dict(A=list(A), dA=list(d_s), B=list(B),
                                dB=list(d_t),
                                end_direction=[-v for v in d_t],
                                z_mm=target_z, target_z_mm=target_z,
                                target_layer=int(target_layer),
                                poses_match_frozen=False,
                                frozen_primitives=None,
                                reassigned_from_z_mm=float(task['z_mm'])))
            new_tasks[round(target_z, 9)]['tasks'].append(updated)
            changed += 1
    for z in new_tasks:
        new_tasks[z]['tasks'].sort(key=lambda item: item['key'])
    return OrderedDict((z, new_tasks[z]) for z in sorted(new_tasks) if
                       new_tasks[z]['tasks']), changed


# ---------------------------------------------------------------------------
# frozen crossing audit (shared by every experiment)
# ---------------------------------------------------------------------------
def plane_crossing_audit(planes_primitives, z_mm, width, gap, sagitta,
                         min_cross_angle_deg):
    """Exact same-plane D56 crossing audit using the frozen strict index.

    ``planes_primitives`` maps ``key -> primitives`` for one physical plane.
    Returns ``(events, per_part_stats, violations)``.
    """
    from four_side_1024.d56.index import D56Index, prepare
    index = D56Index(width=width, gap=gap, sagitta=sagitta,
                     min_cross_angle_deg=min_cross_angle_deg,
                     crossing_policy='strict')
    prepared = {}
    for key, prims in planes_primitives.items():
        prepared[key] = prepare(prims)
        index.add(key, prepared[key])
    events = []
    violations = []
    for key in sorted(planes_primitives):
        evaluation = index.evaluate(prepared[key], exclude=(key,))
        if not evaluation.valid:
            violations.append(dict(key=key, reason=evaluation.reason,
                                   blockers=evaluation.blockers[:20]))
            continue
        for crossing in evaluation.crossings:
            other = int(crossing['other'])
            if key < other:
                events.append(dict(
                    z_mm=z_mm, key_a=key, key_b=other,
                    route_a=key // 1000, route_b=other // 1000,
                    x=crossing['x'], y=crossing['y'],
                    angle_deg=round(float(crossing['angle_deg']), 9)))
    stats = dict(evaluations=index.evaluations)
    return events, stats, violations


def crossing_angle_summary(events):
    angles = [float(event['angle_deg']) for event in events]
    pairs = set()
    for event in events:
        key = (event['route_a'], event['route_b'])
        pairs.add(key if key[0] <= key[1] else (key[1], key[0]))
    route_counts = Counter()
    for event in events:
        route_counts[event['route_a']] += 1
        route_counts[event['route_b']] += 1
    values = sorted(route_counts.values())
    total_events = len(events)
    per_route_full = [route_counts.get(rid, 0) for rid in range(1, 1025)]
    per_route_full_sorted = sorted(per_route_full)
    return dict(
        crossings=total_events,
        crossing_pairs=len(pairs),
        routes_with_crossings=len(route_counts),
        mean_crossings_per_route=(total_events * 2.0 / 1024.0),
        mean_crossings_per_route_with_crossings=(
            total_events * 2.0 / len(route_counts) if route_counts else 0.0),
        max_crossings_per_route=(max(route_counts.values())
                                if route_counts else 0),
        p95_crossings_per_route=per_route_full_sorted[
            int(round(0.95 * (len(per_route_full_sorted) - 1)))],
        min_angle_deg=(min(angles) if angles else None),
        mean_angle_deg=(sum(angles) / len(angles) if angles else None),
        angle_thresholds=OrderedDict([
            ('lt_15', sum(1 for a in angles if a < 15.0)),
            ('lt_30', sum(1 for a in angles if a < 30.0)),
            ('lt_45', sum(1 for a in angles if a < 45.0)),
            ('lt_60', sum(1 for a in angles if a < 60.0)),
            ('lt_90', sum(1 for a in angles if a < 90.0)),
        ]),
        per_route=dict((str(rid), count) for rid, count in sorted(route_counts.items())),
    )


def assemble_plane_primitives(planes, routed=None):
    """Map ``z -> {key: primitives}`` for a full planar layout.

    ``routed`` is ``{(z, key): primitives}`` for the movable bodies; any key not
    present falls back to the frozen primitives (used for the baseline replay).
    """
    models = {}
    for z, entry in planes.items():
        mapping = OrderedDict()
        for part in entry['frozen']:
            mapping[part['key']] = part['primitives']
        for task in entry['tasks']:
            key = task['key']
            prims = None if routed is None else routed.get((z, key))
            mapping[key] = prims if prims is not None else task['frozen_primitives']
        models[z] = mapping
    return models

# ---------------------------------------------------------------------------
# frozen transition obstacle samples (shared by every plane router)
# ---------------------------------------------------------------------------
_TRANSITION_SAMPLES = {}


def transition_samples(contract, step_mm=0.02):
    """3-D samples of ALL frozen layer transitions, with their route ids.

    The transitions are frozen by the experiment contract, so this list is
    identical for every arm and every random seed; it is cached per process.
    """
    key = (id(contract), float(step_mm))
    cached = _TRANSITION_SAMPLES.get(key)
    if cached is not None:
        return cached
    samples = []
    for route in contract['payload']['routes']:
        route_id = int(route['route_id'])
        for part in route['parts']:
            if part['kind'] != 'transition':
                continue
            for point in G.sample_transition_3d(part, step_mm=step_mm):
                samples.append(dict(x=point[0], y=point[1], z=point[2],
                                    route_id=route_id))
    _TRANSITION_SAMPLES.clear()
    _TRANSITION_SAMPLES[key] = samples
    return samples

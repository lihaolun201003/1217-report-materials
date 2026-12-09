# -*- coding: utf-8 -*-
"""Experiment driver: frozen-model loading, policy execution and layout audit.

This module is the only place where a full layout is produced.  Every
experiment (E1 fixed-radius sweep, E2 variable strategies, E3 structures,
E4 joint layer assignment, E5 angle constraints) calls :func:`run_batch` with a
different configuration, and every result is audited with the same exact
functions, so the comparison is controlled by construction.

Execution model
---------------
A full layout run is 20 independent per-plane problems.  ``run_batch`` runs a
list of jobs (configuration + random seed) over a process pool; every worker
loads the frozen model once and keeps the radius-candidate LRU cache, so paired
random seeds reuse the exact same candidate geometry.  The parent process then
performs the authoritative same-plane crossing audit on every assembled layout.
"""
from __future__ import annotations

import math
import os
import time
from collections import Counter, OrderedDict
from pathlib import Path

from . import geometry as G
from . import patterns as P
from . import router as R
from . import tasks as T

_WORKER = {}


# ---------------------------------------------------------------------------
# configuration -> policy
# ---------------------------------------------------------------------------
def make_policy(config):
    kind = str(config.get('policy') or 'fixed').strip().lower()
    radii = config.get('radii_mm') or [15.0]
    radius = float(config.get('radius_mm', radii[0] if radii else 15.0))
    options = dict(config.get('policy_options') or {})
    if kind == 'frozen':
        return R.FrozenPolicy(**options)
    if kind in ('fixed', 'fixed_radius'):
        return R.FixedRadiusPolicy(radius, **options)
    if kind in ('v1', 'big_first', 'v1_big_first_fallback'):
        return R.BigFirstFallbackPolicy(radii, **options)
    if kind in ('v2', 'multi_radius', 'v2_multi_radius_scored'):
        return R.MultiRadiusPolicy(radii, **options)
    if kind in ('v3', 'per_route', 'v3_per_route_adaptive'):
        return R.PerRouteAdaptivePolicy(radii, **options)
    if kind in ('v4', 'per_segment', 'v4_per_segment_adaptive'):
        return R.PerSegmentAdaptivePolicy(radii, **options)
    if kind in ('v5', 'continuous', 'v5_continuous'):
        return R.ContinuousPolicy(radii, **options)
    raise ValueError(f'unknown radius policy {kind!r}')


def load_frozen(exp_dir):
    frozen_dir = Path(exp_dir) / '00_baseline_frozen'
    contract = T.process_contract(frozen_dir)
    planes = T.build_tasks(contract)
    return contract, planes


# ---------------------------------------------------------------------------
# one plane
# ---------------------------------------------------------------------------
def run_one_plane(contract, plane, config, seed=0, log=None):
    mode = str(config.get('mode') or 'router').lower()
    min_angle = config.get('min_cross_angle_deg')
    budget = int(config.get('budget', 160))
    pool = int(config.get('pool', 24))
    polish_rounds = int(config.get('polish_rounds', 0))
    top_k = config.get('top_k')
    max_patterns = int(config.get('max_patterns', 90))
    max_groups = int(config.get('max_groups', 4))
    weights = config.get('score_weights')
    policy = make_policy(config)
    if str(config.get('policy') or '').lower().startswith('v3'):
        # V3 needs a per-route local-density signal: the number of other bodies
        # of this plane whose frozen bounding box overlaps the route's own.
        boxes = [G.chain_bbox(task.get('reference_primitives')
                              or task.get('frozen_primitives'))
                 for task in plane['tasks']]
        for index, task in enumerate(plane['tasks']):
            count = 0
            for other_index, box in enumerate(boxes):
                if other_index == index:
                    continue
                if G.bbox_gap(boxes[index], box) <= 0.0:
                    count += 1
            task['_density'] = count
    plane_router = R.PlaneRouter(
        plane, contract, policy, weights=weights,
        min_cross_angle_deg=min_angle, budget=budget,
        max_patterns=max_patterns, max_groups=max_groups,
        structure_filter=config.get('structure_filter'))
    if mode == 'frozen':
        plane_router.seed_frozen()
        result = plane_router.result()
    elif mode == 'rescale':
        result = plane_router.run_rescale(
            float(config.get('radius_mm', 15.0)),
            repair=bool(config.get('repair', True)), seed=seed, log=log)
    elif mode == 'router':
        result = plane_router.run_from_scratch(
            seed=seed, polish_rounds=polish_rounds,
            top_k=int(top_k if top_k is not None else 24), log=log)
    elif mode == 'rescale_then_router':
        result = plane_router.run_rescale(
            float(config.get('radius_mm', 15.0)), repair=True, seed=seed,
            log=log)
        if polish_rounds:
            result = plane_router.run_polish(
                rounds=polish_rounds,
                top_k=int(top_k if top_k is not None else 24),
                seed=seed, log=log)
    elif mode == 'best_effort':
        result = plane_router.run_best_effort(config, seed=seed, log=log)
    elif mode == 'init_router':
        result = plane_router.run_init_then_search(config, seed=seed, log=log)
    elif mode == 'angle_repair':
        result = plane_router.run_angle_repair(
            rounds=polish_rounds,
            top_k=(int(top_k) if top_k is not None else None),
            seed=seed, pool=pool, log=log,
            theta_deg=float(min_angle if min_angle is not None else 5.0))
    else:
        raise ValueError(f'unknown mode {mode!r}')
    placed = OrderedDict((int(key), [dict(p) for p in prims])
                         for key, prims in result['placed'].items())
    failed_keys = [int(record['key']) for record in result['failed_records']]
    summary = dict(
        z_mm=float(plane['z_mm']), tasks=result['tasks'],
        routed=result['routed'], failed=result['failed'],
        crossings=result['crossings'],
        counters=dict(result['counters']),
        seconds=result.get('seconds'),
        rescale=result.get('rescale'),
        failed_keys=failed_keys,
        failed_records=[dict(record) for record in result['failed_records']])
    return placed, summary


def _job_planes(contract, config):
    planes = _WORKER.get('planes')
    if planes is None:
        planes = T.build_tasks(contract)
        _WORKER['planes'] = planes
    return planes


# ---------------------------------------------------------------------------
# worker plumbing (process pool)
# ---------------------------------------------------------------------------
def _init_worker(exp_dir_str, router_root_str, planes_path=None):
    import sys
    exp_dir = Path(exp_dir_str)
    engine = str(exp_dir / '02_engine')
    if engine not in sys.path:
        sys.path.insert(0, engine)
    import bootstrap
    bootstrap.setup(exp_dir, router_root_str or None)
    contract, planes = load_frozen(exp_dir)
    if planes_path:
        planes = T.load_planes(planes_path)
    _WORKER.clear()
    _WORKER['contract'] = contract
    _WORKER['planes'] = planes
    _WORKER['exp_dir'] = exp_dir


def _plane_task(payload):
    job_id, config, seed, z = payload
    contract = _WORKER['contract']
    planes = _WORKER['planes']
    plane = planes[round(float(z), 9)] if round(float(z), 9) in planes \
        else planes[float(z)]
    placed, summary = run_one_plane(contract, plane, config, seed=seed)
    return job_id, round(float(z), 9), placed, summary


# ---------------------------------------------------------------------------
# batch entry point
# ---------------------------------------------------------------------------
def run_batch(exp_dir, jobs, workers=1, router_root=None, log=None,
              planes_path=None):
    """Run a list of jobs ``[{id, config, seed}]``; return ``{id: result}``."""
    exp_dir = Path(exp_dir)
    contract, planes = load_frozen(exp_dir)
    if planes_path:
        planes = T.load_planes(planes_path)
    _WORKER['contract'] = contract
    _WORKER['planes'] = planes
    z_values = [round(float(z), 9) for z in sorted(planes)]
    payloads = []
    for job in jobs:
        for z in z_values:
            payloads.append((job['id'], dict(job['config']),
                             int(job.get('seed') or 0), z))
    started = time.time()
    raw = OrderedDict()
    if workers and workers > 1:
        import multiprocessing as mp
        ctx = mp.get_context('spawn')
        with ctx.Pool(processes=int(workers),
                      initializer=_init_worker,
                      initargs=(str(exp_dir),
                                str(router_root) if router_root else '',
                                str(planes_path) if planes_path else None)) as pool:
            for job_id, z, placed, summary in pool.imap_unordered(
                    _plane_task, payloads, chunksize=1):
                raw.setdefault(job_id, []).append((z, placed, summary))
    else:
        _WORKER['contract'] = contract
        _WORKER['planes'] = planes
        for payload in payloads:
            job_id, z, placed, summary = _plane_task(payload)
            raw.setdefault(job_id, []).append((z, placed, summary))
    elapsed = time.time() - started
    results = OrderedDict()
    for job in jobs:
        job_id = job['id']
        chunks = sorted(raw.get(job_id) or [], key=lambda item: item[0])
        results[job_id] = _assemble_result(
            contract, planes, job, chunks, elapsed)
    return results, elapsed


def _assemble_result(contract, planes, job, chunks, elapsed):
    config = dict(job['config'])
    mode = str(config.get('mode') or 'router').lower()
    routed = OrderedDict()
    plane_results = []
    failures = []
    excluded = set()
    for z, placed, summary in chunks:
        for key, prims in placed.items():
            routed[(z, int(key))] = prims
        for key in summary.get('failed_keys') or []:
            excluded.add((z, int(key)))
        for record in summary.get('failed_records') or []:
            failures.append(dict(record, z_mm=z))
        plane_results.append(summary)
    model = T.build_planar_model(contract)
    final = _final_planar_primitives(model, routed, excluded=excluded)
    audit = audit_layout(contract, final, routed=routed)
    expected = sum(len(planes[z]['tasks']) for z in planes)
    job_seconds = sum(float((summary.get('seconds') or 0.0))
                      for _z, _placed, summary in chunks)
    result = dict(
        id=job['id'], name=job.get('name') or job['id'],
        config=config, mode=mode, seed=int(job.get('seed') or 0),
        policy=make_policy(config).describe(),
        routed_bodies=len(routed), expected_bodies=expected,
        failed=len(failures), failures=failures,
        plane_results=plane_results, audit=audit, routed=routed,
        seconds=round(job_seconds, 3))
    result.update(_extra_metrics(result))
    return result


def _final_planar_primitives(model, routed, excluded=None):
    excluded = excluded or set()
    final = OrderedDict()
    for part in model['parts']:
        z = round(part['z_mm'], 9)
        key = part['key']
        if (z, key) in excluded:
            continue
        prims = routed.get((z, key))
        final[key] = prims if prims is not None else part['primitives']
    return final


# ---------------------------------------------------------------------------
# layout audit (the single authoritative metric computation)
# ---------------------------------------------------------------------------
def audit_layout(contract, final_primitives, routed=None, include_frozen=True):
    """Exact same-plane crossing audit + geometric census of one layout."""
    events = []
    violations = []
    by_plane = OrderedDict()
    plane_prims = OrderedDict()
    model = T.build_planar_model(contract)
    for part in model['parts']:
        z = round(part['z_mm'], 9)
        prims = final_primitives.get(part['key'])
        if prims is None:
            continue
        plane_prims.setdefault(z, OrderedDict())[part['key']] = prims
    for z in sorted(plane_prims):
        mapping = plane_prims[z]
        plane_events, stats, plane_violations = T.plane_crossing_audit(
            mapping, z, contract['width_mm'], contract['edge_gap_mm'],
            contract['sagitta_mm'], contract['min_cross_angle_deg'])
        events.extend(plane_events)
        for violation in plane_violations:
            violations.append(dict(z_mm=z, **violation))
        by_plane[round(z, 9)] = dict(
            z_mm=z, parts=len(mapping),
            crossings=len(plane_events),
            crossing_pairs=len({(e['key_a'], e['key_b'])
                                for e in plane_events}),
            violations=len(plane_violations))
    summary = T.crossing_angle_summary(events)
    lengths = []
    sweep = []
    jkappa = []
    radii = Counter()
    for key, prims in final_primitives.items():
        lengths.append(G.path_length(prims))
        sweep.append(G.cumulative_abs_sweep(prims))
        jkappa.append(G.j_kappa(prims))
        for prim in prims:
            if prim['kind'] == 'arc':
                radii[round(float(prim['radius']), 6)] += 1
    lengths_sorted = sorted(lengths)
    geom = dict(
        planar_bodies=len(final_primitives),
        total_body_length_mm=round(sum(lengths), 9),
        mean_body_length_mm=round(sum(lengths) / max(1, len(lengths)), 9),
        p95_body_length_mm=(lengths_sorted[
            int(round(0.95 * (len(lengths_sorted) - 1)))] if lengths_sorted else 0),
        max_body_length_mm=max(lengths) if lengths else 0,
        cumulative_abs_sweep_rad=round(sum(sweep), 9),
        j_kappa=round(sum(jkappa), 12),
        arc_count=sum(radii.values()),
        radius_histogram={str(k): v for k, v in sorted(radii.items())},
        min_radius_mm=(min(radii) if radii else None),
        mean_radius_mm=(sum(k * v for k, v in radii.items())
                        / max(1, sum(radii.values())) if radii else None),
    )
    summary['geometry'] = geom
    summary['per_plane'] = [by_plane[z] for z in sorted(by_plane)]
    summary['violations'] = violations
    summary['events'] = events
    summary['valid'] = not violations
    return summary


def _extra_metrics(result):
    """Derived metrics that need the whole layout (bending-angle, radius use)."""
    audit = result['audit']
    geom = audit['geometry']
    routed = result['routed']
    radii_used = Counter()
    per_segment_mixed = 0
    arc_count = 0
    for prims in routed.values():
        local = sorted({round(float(p['radius']), 6) for p in prims
                        if p['kind'] == 'arc'})
        arc_count += len([p for p in prims if p['kind'] == 'arc'])
        if len(local) > 1:
            per_segment_mixed += 1
        for value in local:
            radii_used[value] += 1
    total_evals = sum((summary.get('counters') or {}).get('d56_evaluations', 0)
                      for summary in result['plane_results'])
    total_candidates = sum((summary.get('counters') or {}).get(
        'candidates_generated', 0) for summary in result['plane_results'])
    total_legal = sum((summary.get('counters') or {}).get(
        'legal_candidates', 0) for summary in result['plane_results'])
    accepted = sum((summary.get('counters') or {}).get(
        'local_search_improved', 0) for summary in result['plane_results'])
    return dict(
        same_plane_crossings=audit['crossings'],
        crossing_pairs=audit['crossing_pairs'],
        radii_used_body_histogram={str(k): v for k, v in sorted(radii_used.items())},
        bodies_with_mixed_radii=per_segment_mixed,
        arc_segments=arc_count,
        d56_evaluations=total_evals,
        candidates_generated=total_candidates,
        legal_candidates=total_legal,
        accepted_moves=accepted,
        total_body_length_mm=geom['total_body_length_mm'],
        cumulative_abs_sweep_rad=geom['cumulative_abs_sweep_rad'],
        j_kappa=geom['j_kappa'],
        min_radius_mm=geom['min_radius_mm'],
        mean_radius_mm=(round(geom['mean_radius_mm'], 6)
                        if geom['mean_radius_mm'] else None),
    )


# ---------------------------------------------------------------------------
# route payload assembly (frozen transitions + new planar bodies)
# ---------------------------------------------------------------------------
def assemble_routes(contract, routed, layer_planes=None, label='variable_radius',
                    assignment_rows=None):
    """Rebuild a full ``routes_l3d.json`` payload with the new planar bodies.

    All transitions, interface leads and Z structure stay bit-identical to the
    frozen payload; only the primitives of the movable flat parts are replaced.
    """
    payload = contract['payload']
    model = T.build_planar_model(contract)
    mobility = {}
    for part in model['parts']:
        mobility[(round(part['z_mm'], 9), part['key'])] = part['movable']
    routes = []
    changed = set()
    for route in payload['routes']:
        route = _deep_copy(route)
        flat_index = 0
        for part in route['parts']:
            if part['kind'] != 'flat':
                continue
            key = int(route['route_id']) * 1000 + flat_index
            flat_index += 1
            new_prims = routed.get((round(float(part['z_mm']), 9), key))
            if new_prims is None:
                continue
            if mobility.get((round(float(part['z_mm']), 9), key)):
                if not _same_primitives(part['primitives'], new_prims):
                    changed.add(int(route['route_id']))
                part['primitives'] = [dict(p) for p in new_prims]
                part['length_mm'] = round(G.path_length(new_prims), 12)
        # refresh the route-level cached lengths so the frozen validator's
        # metadata consistency check stays exact
        planar = 0.0
        total = 0.0
        for part in route['parts']:
            if part['kind'] == 'flat':
                planar += G.path_length(part['primitives'])
                total += G.path_length(part['primitives'])
            else:
                planar += float(part['footprint_mm'])
                total += float(part['length_mm'])
        route['xy_length_mm'] = round(planar, 12)
        route['length_mm'] = round(total, 12)
        routes.append(route)
    out = OrderedDict(payload)
    out['routes'] = routes
    out['route_count'] = len(routes)
    out['routed'] = sum(1 for route in routes if route['parts'])
    out['failed'] = int(payload.get('failed') or 0)
    out['label'] = label
    return out, sorted(changed)


def assemble_routes_for_assignment(contract, routed, assignment,
                                   label='e4_joint'):
    """Like :func:`assemble_routes` but also re-targets the layer transitions.

    Used by E4, where the body plane - and therefore the fanout transition -
    changes for the re-assigned routes.  The transition geometry is regenerated
    analytically with the frozen two-arc S-curve model
    (``footprint = 2R sin(acos(1-|dz|/2R))``, length ``2 R theta``), which is
    exactly the frozen fanout formula; the frozen transitions of every
    non-reassigned route stay bit-identical.
    """
    payload, changed = assemble_routes(contract, routed, label=label)
    plane_z = contract['plane_z']
    interface = contract['interfaces']
    rr = T.reassignable_routes(contract)
    targets = dict()
    for route_id, layer in (assignment or {}).items():
        if int(route_id) in rr:
            targets[int(route_id)] = (int(layer), float(plane_z[int(layer)]))
    if not targets:
        return payload, changed
    radius = contract['frozen_radius_mm']
    for route in payload['routes']:
        route_id = int(route['route_id'])
        if route_id not in targets:
            continue
        layer, target_z = targets[route_id]
        z_interface = float(interface[str(route['plane'])])
        route['target_layer'] = int(layer)
        route['target_z_mm'] = target_z
        route['target_plane_label'] = contract['plane_label'].get(int(layer), '')
        levels = []
        for part in route['parts']:
            if part['kind'] == 'flat':
                levels.append(float(part['z_mm']))
            else:
                z0 = float(part['z0'])
                z1 = target_z if abs(z0 - z_interface) <= 1e-9 else z_interface
                part['z1'] = z1
                part['dz_mm'] = z1 - z0
                dz = abs(z1 - z0)
                if dz > 2.0 * radius:
                    raise ValueError('layer change exceeds transition reach')
                theta = math.acos(max(-1.0, min(1.0, 1.0 - dz / (2.0 * radius))))
                part['theta_rad'] = theta
                part['footprint_mm'] = 2.0 * radius * math.sin(theta)
                part['length_mm'] = 2.0 * radius * theta
                direction = [float(v) for v in part['direction']]
                start = [float(v) for v in part['start']]
                part['end'] = [start[0] + part['footprint_mm'] * direction[0],
                               start[1] + part['footprint_mm'] * direction[1]]
                levels.append(z1)
        route['layer_sequence'] = _dedupe_levels(route.get('layer_sequence'))
        route['layer_z_sequence'] = levels
        route['start_z_mm'] = levels[0]
        route['end_z_mm'] = levels[-1]
        route['z_span_mm'] = max(levels) - min(levels)
    payload['routed'] = sum(1 for route in payload['routes'] if route['parts'])
    return payload, changed


def _dedupe_levels(sequence):
    if not sequence:
        return sequence
    out = [sequence[0]]
    for value in sequence[1:]:
        if value != out[-1]:
            out.append(value)
    return out


def _same_primitives(first, second, tol=1e-9):
    if len(first) != len(second):
        return False
    for a, b in zip(first, second):
        if a['kind'] != b['kind']:
            return False
        for key in ('p0', 'p1'):
            if max(abs(float(a[key][0]) - float(b[key][0])),
                   abs(float(a[key][1]) - float(b[key][1]))) > tol:
                return False
        if a['kind'] == 'arc':
            if max(abs(float(a['radius']) - float(b['radius'])),
                   abs(float(a['sweep']) - float(b['sweep']))) > tol:
                return False
    return True


def _deep_copy(value):
    import copy
    return copy.deepcopy(value)


# ---------------------------------------------------------------------------
# comparison tables
# ---------------------------------------------------------------------------
def summarize(result, name=None):
    audit = result['audit']
    geom = audit['geometry']
    policy = result['policy']
    return OrderedDict([
        ('experiment', name or result.get('name') or result.get('id')),
        ('mode', result['mode']),
        ('policy', policy.get('policy')),
        ('radius_mm', policy.get('radius_mm')),
        ('radii_mm', ','.join(str(v) for v in
                              (policy.get('radius_candidates_mm') or
                               policy.get('radius_order_mm') or
                               policy.get('coarse_radii_mm') or []))),
        ('seed', result['seed']),
        ('routed_bodies', result['routed_bodies']),
        ('expected_bodies', result['expected_bodies']),
        ('failed_bodies', result['failed']),
        ('routed_all', result['routed_bodies'] == result['expected_bodies']),
        ('crossings', audit['crossings']),
        ('crossing_pairs', audit['crossing_pairs']),
        ('routes_with_crossings', audit['routes_with_crossings']),
        ('max_crossings_per_route', audit['max_crossings_per_route']),
        ('p95_crossings_per_route', audit['p95_crossings_per_route']),
        ('mean_crossings_per_route', round(audit['mean_crossings_per_route'], 6)),
        ('min_crossing_angle_deg', audit['min_angle_deg']),
        ('n_lt_15', audit['angle_thresholds']['lt_15']),
        ('n_lt_30', audit['angle_thresholds']['lt_30']),
        ('n_lt_45', audit['angle_thresholds']['lt_45']),
        ('n_lt_60', audit['angle_thresholds']['lt_60']),
        ('total_body_length_mm', geom['total_body_length_mm']),
        ('mean_body_length_mm', geom['mean_body_length_mm']),
        ('p95_body_length_mm', geom['p95_body_length_mm']),
        ('max_body_length_mm', geom['max_body_length_mm']),
        ('cumulative_abs_sweep_rad', geom['cumulative_abs_sweep_rad']),
        ('j_kappa', geom['j_kappa']),
        ('arc_segments', result['arc_segments']),
        ('bodies_with_mixed_radii', result['bodies_with_mixed_radii']),
        ('min_radius_mm', geom['min_radius_mm']),
        ('mean_radius_mm', result.get('mean_radius_mm')),
        ('d56_evaluations', result['d56_evaluations']),
        ('candidates_generated', result['candidates_generated']),
        ('legal_candidates', result['legal_candidates']),
        ('accepted_moves', result['accepted_moves']),
        ('plane_violations', len(audit['violations'])),
        ('seconds', result['seconds']),
    ])

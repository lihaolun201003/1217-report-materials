# -*- coding: utf-8 -*-
"""E4 support: chord-crossing conflict graph and layer-assignment annealing.

The frozen pipeline assigns every route to one physical body height.  For E4 the
layer assignment is unfrozen for the routes that are NOT hard-constrained
(manual-U groups, native multi-excursion routes and interface-direct routes stay
frozen), and re-optimised with simulated annealing on the **exact port-chord
crossing graph** - exactly the surrogate the original pipeline used.

The report is explicit that a chord crossing is only a surrogate: the true
same-plane crossing count of the produced geometry is ALWAYS re-measured with
the exact D56 crossing audit, and both numbers are reported side by side.
"""
from __future__ import annotations

import math
import random
from collections import Counter, OrderedDict

import numpy as np


# ---------------------------------------------------------------------------
# chord geometry
# ---------------------------------------------------------------------------
def _orientation(ax, ay, bx, by, cx, cy):
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)


def chords_cross(p1, p2, q1, q2, tol=1e-9):
    """Exact proper-intersection test for two segments (no shared endpoints)."""
    o1 = _orientation(p1[0], p1[1], p2[0], p2[1], q1[0], q1[1])
    o2 = _orientation(p1[0], p1[1], p2[0], p2[1], q2[0], q2[1])
    o3 = _orientation(q1[0], q1[1], q2[0], q2[1], p1[0], p1[1])
    o4 = _orientation(q1[0], q1[1], q2[0], q2[1], p2[0], p2[1])
    if abs(o1) <= tol or abs(o2) <= tol or abs(o3) <= tol or abs(o4) <= tol:
        return False
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def chord_conflict_matrix(routes, indices, ports):
    """Boolean ``W[i][j]``: chord of route i crosses chord of route j."""
    n = len(indices)
    start = np.zeros((n, 2), dtype=float)
    end = np.zeros((n, 2), dtype=float)
    for position, route_id in enumerate(indices):
        info = routes[route_id]
        start[position] = ports[info['source_endpoint']]
        end[position] = ports[info['target_endpoint']]
    matrix = np.zeros((n, n), dtype=bool)
    for i in range(n):
        matrix[i] = _crosses_batch(start[i], end[i], start, end)
    np.fill_diagonal(matrix, False)
    matrix = matrix | matrix.T
    return matrix


def _crosses_batch(p1, p2, q1, q2, tol=1e-9):
    """Vectorised proper-intersection test of one segment against many."""
    ax, ay = float(p1[0]), float(p1[1])
    bx, by = float(p2[0]), float(p2[1])
    qx, qy = q1[:, 0], q1[:, 1]
    rx, ry = q2[:, 0], q2[:, 1]
    o1 = (bx - ax) * (qy - ay) - (by - ay) * (qx - ax)
    o2 = (bx - ax) * (ry - ay) - (by - ay) * (rx - ax)
    ux, uy = rx - qx, ry - qy
    o3 = ux * (ay - qy) - uy * (ax - qx)
    o4 = ux * (by - qy) - uy * (bx - qx)
    ok = np.abs(o1) > tol
    ok &= np.abs(o2) > tol
    ok &= np.abs(o3) > tol
    ok &= np.abs(o4) > tol
    ok &= (o1 > 0) != (o2 > 0)
    ok &= (o3 > 0) != (o4 > 0)
    return ok


# ---------------------------------------------------------------------------
# problem instance
# ---------------------------------------------------------------------------
def build_instance(contract):
    """Build the layer-assignment problem for the re-assignable routes."""
    from four_side_1024.fanout1024 import common as C
    from . import tasks as T

    reassignable = T.reassignable_routes(contract)
    model = T.build_planar_model(contract)
    payload = {int(r['route_id']): r for r in contract['payload']['routes']}
    endpoints = C.endpoints()
    ports = {}
    for key, endpoint in endpoints.items():
        ports[key] = (float(endpoint['routing_xy'][0]),
                      float(endpoint['routing_xy'][1]))
    # frozen routes: everything that is not re-assignable and has a body plane
    frozen_by_plane = {}
    moved_keys = set(reassignable)
    part_of_route = {}
    for part in model['parts']:
        if part['movable']:
            part_of_route[part['route_id']] = part
    for route in contract['payload']['routes']:
        route_id = int(route['route_id'])
        if route_id in moved_keys:
            continue
        part = part_of_route.get(route_id)
        if part is None:
            continue
        frozen_by_plane.setdefault(int(route['target_layer']), []).append(route_id)
    indices = sorted(reassignable)
    position = {route_id: index for index, route_id in enumerate(indices)}
    W = chord_conflict_matrix(reassignable, indices, ports)
    planes = sorted({layer for info in reassignable.values()
                     for layer in info['domain']})
    plane_index = {layer: index for index, layer in enumerate(planes)}
    # fixed cost: chord conflicts against the frozen routes already on a plane
    fixed = np.zeros((len(indices), len(planes)), dtype=np.int32)
    for layer, route_ids in frozen_by_plane.items():
        if layer not in plane_index:
            continue
        column = plane_index[layer]
        for other in route_ids:
            other_chord = (ports[payload[other]['source_endpoint']],
                           ports[payload[other]['target_endpoint']])
            for index, route_id in enumerate(indices):
                info = reassignable[route_id]
                chord = (ports[info['source_endpoint']],
                         ports[info['target_endpoint']])
                if chords_cross(chord[0], chord[1], other_chord[0],
                                other_chord[1]):
                    fixed[index, column] += 1
    domains = np.array([[plane_index[layer] for layer in
                         reassignable[route_id]['domain']]
                        for route_id in indices], dtype=np.int32)
    initial = np.array([plane_index[reassignable[route_id]['frozen_layer']]
                        for route_id in indices], dtype=np.int32)
    return dict(routes=reassignable, indices=indices, position=position,
                W=W, planes=planes, plane_index=plane_index,
                fixed=fixed, domains=domains, initial=initial,
                frozen_by_plane=frozen_by_plane)


def total_cost(instance, state):
    """Chord-crossing pairs of one layer assignment."""
    W = instance['W']
    planes = len(instance['planes'])
    cost = int(instance['fixed'][np.arange(len(state)), state].sum())
    for plane in range(planes):
        members = np.where(state == plane)[0]
        if len(members) > 1:
            block = W[np.ix_(members, members)]
            cost += int(block.sum() // 2)
    return int(cost)


# ---------------------------------------------------------------------------
# simulated annealing
# ---------------------------------------------------------------------------
def anneal(instance, seed=0, iterations=80000, t_start=2.0, t_end=0.02,
           log=None):
    """Simulated annealing on the chord-crossing conflict graph."""
    rng = random.Random(int(seed))
    W = instance['W']
    fixed = instance['fixed']
    domains = instance['domains']
    planes = len(instance['planes'])
    n = len(instance['indices'])
    state = instance['initial'].copy()
    members = [set(int(i) for i in np.where(state == plane)[0])
               for plane in range(planes)]
    current = total_cost(instance, state)
    best_state = state.copy()
    best_cost = current
    history = []
    ratio = (float(t_end) / float(t_start)) ** (1.0 / max(1, iterations - 1))
    temperature = float(t_start)
    accepted = 0
    for step in range(int(iterations)):
        index = rng.randrange(n)
        old_plane = int(state[index])
        options = domains[index]
        new_plane = int(options[rng.randrange(len(options))])
        if new_plane == old_plane:
            temperature *= ratio
            continue
        neighbours_old = members[old_plane] - {index}
        conflict_old = int(W[index, list(neighbours_old)].sum()) \
            if neighbours_old else 0
        conflict_new = int(W[index, list(members[new_plane])].sum()) \
            if members[new_plane] else 0
        delta = (conflict_new - conflict_old
                 + int(fixed[index, new_plane]) - int(fixed[index, old_plane]))
        if delta <= 0 or rng.random() < math.exp(-delta / max(1e-12, temperature)):
            members[old_plane].discard(index)
            members[new_plane].add(index)
            state[index] = new_plane
            current += delta
            accepted += 1
            if current < best_cost:
                best_cost = current
                best_state = state.copy()
        temperature *= ratio
        if step % max(1, iterations // 20) == 0:
            history.append(dict(step=step, cost=current, best=best_cost,
                                temperature=round(temperature, 6)))
    assignment = {}
    for index, route_id in enumerate(instance['indices']):
        assignment[route_id] = int(instance['planes'][best_state[index]])
    return dict(assignment=assignment, chord_crossings=int(best_cost),
                initial_chord_crossings=int(total_cost(instance,
                                                       instance['initial'])),
                accepted=int(accepted), iterations=int(iterations),
                seed=int(seed), history=history)


def multi_seed(instance, seeds=(0, 1, 2, 3, 4), iterations=80000,
               log=None):
    runs = []
    for seed in seeds:
        result = anneal(instance, seed=seed, iterations=iterations, log=log)
        runs.append(result)
        if log:
            log(f'[layer SA] seed {seed}: chord crossings '
                f'{result["initial_chord_crossings"]} -> '
                f'{result["chord_crossings"]} (accepted {result["accepted"]})')
    best = min(runs, key=lambda item: (item['chord_crossings'],
                                       -item['iterations']))
    return dict(best=best, runs=runs,
                initial_chord_crossings=runs[0]['initial_chord_crossings'])

# -*- coding: utf-8 -*-
"""Move-grammar pattern generator with exact pose closure.

A *body pattern* is an ordered list of moves

    ``('L', None)``                      free straight segment (length solved)
    ``('Q', sign)``                      quarter circular arc, radius R / R_i
    ``('S', shift)``                     two-arc short-S, lateral shift ``shift``
    ``('H', sign)``                      two adjacent quarter arcs (half turn)

with the same primitives the frozen D56 grammar uses.  For a prescribed radius
(or per-arc radius list) the pattern's heading change is fixed by the arc
signs, and its *position* is a LINEAR function of the straight-segment lengths:

    B - A - D_curves = sum_j l_j * u_j

where ``u_j`` is the travel direction of the ``j``-th straight (fixed by the
arc sequence) and ``D_curves`` is the translation-invariant displacement of all
arc groups.  Therefore any pattern with m straight segments is a linear
system (2 equations, m unknowns):

* ``m = 0``: closure is a point equation -> generically infeasible;
* ``m = 1``: 2 equations, 1 unknown -> generically infeasible (over-determined);
* ``m >= 2`` and rank 2: always solvable, with an ``m - 2`` dimensional family
  of solutions (curvature-preserving shape freedom);
* rank < 2: the arc displacement must already satisfy the missing direction.

This is exactly the geometric-feasibility analysis the report asks for: a
single circular arc cannot connect two arbitrary oriented endpoints, while a
two-arc or multi-arc pattern with at least two straights can (up to
non-negativity of the straight lengths).

Everything here is exact: the solved pattern is rendered into real D56
primitives, so position/tangent continuity is guaranteed by construction and
re-checked by :func:`four_side_...vbr_geometry.chain_errors`.
"""
from __future__ import annotations

import math

import numpy as np

from . import geometry as G

TAU = 2.0 * math.pi
SOLVE_TOL = 1e-7


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------
def render(pattern, start, heading, lengths, radius, group_radii=None):
    """Render a move pattern with explicit straight lengths and radii.

    ``pattern`` moves: ``('L', None) | ('Q', sign) | ('S', shift) | ('H', sign)``
    ``lengths``: list of the straight lengths in move order.
    ``radius``: scalar fallback radius.
    ``group_radii``: optional dict ``move_index -> radius`` for the arc moves.
    """
    cursor = (float(start[0]), float(start[1]))
    vector = G.unit(heading)
    prims = []
    line_index = 0
    for index, move in enumerate(pattern):
        kind = move[0]
        if kind == 'L':
            length = float(lengths[line_index])
            line_index += 1
            if length > 1e-12:
                end = G.add(cursor, G.scale(vector, length))
                prims.append(G.line(cursor, end))
                cursor = end
            continue
        r = float((group_radii or {}).get(index, radius))
        if kind == 'Q':
            sign = 1.0 if move[1] >= 0 else -1.0
            centre = G.add(cursor, G.scale(G.rot90(vector), sign * r))
            phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
            sweep = sign * math.pi / 2.0
            end = _on_circle(centre, r, phi0 + sweep)
            prims.append(G.arc(cursor, end, centre, r, phi0, sweep))
            cursor = end
            vector = G.rot(vector, sweep)
        elif kind == 'H':
            sign = 1.0 if move[1] >= 0 else -1.0
            for _ in range(2):
                centre = G.add(cursor, G.scale(G.rot90(vector), sign * r))
                phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
                sweep = sign * math.pi / 2.0
                end = _on_circle(centre, r, phi0 + sweep)
                prims.append(G.arc(cursor, end, centre, r, phi0, sweep))
                cursor = end
                vector = G.rot(vector, sweep)
        elif kind == 'X':
            sign = 1.0 if move[1] >= 0 else -1.0
            for step in (sign, -sign):
                centre = G.add(cursor, G.scale(G.rot90(vector), step * r))
                phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
                sweep = step * math.pi / 2.0
                end = _on_circle(centre, r, phi0 + sweep)
                prims.append(G.arc(cursor, end, centre, r, phi0, sweep))
                cursor = end
                vector = G.rot(vector, sweep)
        elif kind == 'S':
            pieces, end, vector = G.short_s(cursor, vector, float(move[1]), r)
            if pieces is None:
                return None
            prims.extend(pieces)
            cursor = end
        else:  # pragma: no cover
            raise ValueError(f'unknown move {kind!r}')
    return prims


def _on_circle(centre, radius, angle):
    return (centre[0] + radius * math.cos(angle),
            centre[1] + radius * math.sin(angle))


def pattern_heading_change(pattern):
    total = 0.0
    for move in pattern:
        if move[0] == 'Q':
            total += (1.0 if move[1] >= 0 else -1.0) * math.pi / 2.0
        elif move[0] == 'H':
            total += (1.0 if move[1] >= 0 else -1.0) * math.pi
    return total


def pattern_line_count(pattern):
    return sum(1 for move in pattern if move[0] == 'L')


def pattern_arc_count(pattern):
    count = 0
    for move in pattern:
        if move[0] in ('Q', 'H'):
            count += 1 if move[0] == 'Q' else 2
        elif move[0] == 'X':
            count += 2
        elif move[0] == 'S':
            count += 2
    return count


# ---------------------------------------------------------------------------
# curve displacement of a pattern (translation invariant)
# ---------------------------------------------------------------------------
def curve_displacement(pattern, heading0, radius, group_radii=None):
    """Return (D_curves, line_directions, final_heading) with lines of length 0."""
    cursor = (0.0, 0.0)
    vector = G.unit(heading0)
    curve_disp = (0.0, 0.0)
    line_dirs = []
    for index, move in enumerate(pattern):
        kind = move[0]
        if kind == 'L':
            line_dirs.append(vector)
            continue
        r = float((group_radii or {}).get(index, radius))
        if kind == 'Q':
            sign = 1.0 if move[1] >= 0 else -1.0
            centre = G.add(cursor, G.scale(G.rot90(vector), sign * r))
            phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
            sweep = sign * math.pi / 2.0
            end = _on_circle(centre, r, phi0 + sweep)
            curve_disp = G.add(curve_disp, G.sub(end, cursor))
            cursor = end
            vector = G.rot(vector, sweep)
        elif kind == 'H':
            sign = 1.0 if move[1] >= 0 else -1.0
            for _ in range(2):
                centre = G.add(cursor, G.scale(G.rot90(vector), sign * r))
                phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
                sweep = sign * math.pi / 2.0
                end = _on_circle(centre, r, phi0 + sweep)
                curve_disp = G.add(curve_disp, G.sub(end, cursor))
                cursor = end
                vector = G.rot(vector, sweep)
        elif kind == 'X':
            sign = 1.0 if move[1] >= 0 else -1.0
            for step in (sign, -sign):
                centre = G.add(cursor, G.scale(G.rot90(vector), step * r))
                phi0 = math.atan2(cursor[1] - centre[1], cursor[0] - centre[0])
                sweep = step * math.pi / 2.0
                end = _on_circle(centre, r, phi0 + sweep)
                curve_disp = G.add(curve_disp, G.sub(end, cursor))
                cursor = end
                vector = G.rot(vector, sweep)
        elif kind == 'S':
            pieces, end, _dir = G.short_s(cursor, vector, float(move[1]), r)
            if pieces is None:
                return None
            curve_disp = G.add(curve_disp, G.sub(end, cursor))
            cursor = end
    return curve_disp, line_dirs, vector


# ---------------------------------------------------------------------------
# exact linear solve for the straight lengths
# ---------------------------------------------------------------------------
def solve_pattern(pattern, start, heading0, target, heading1, radius,
                  group_radii=None, preference=None, nullspace_coeffs=None):
    """Solve the straight lengths so the rendered pattern hits (target, heading1).

    Returns ``(lengths, info)`` or ``(None, reason)``.
    ``info`` records the linear-system rank and the solution family dimension,
    which is used by the geometric-feasibility tables.
    """
    result = curve_displacement(pattern, heading0, radius, group_radii)
    if result is None:
        return None, 'short_s_infeasible'
    curve_disp, line_dirs, final_heading = result
    if G.tangent_gap(final_heading, heading1) > 1e-9:
        return None, 'heading_mismatch'
    m = len(line_dirs)
    b = G.sub((float(target[0]), float(target[1])),
              G.add((float(start[0]), float(start[1])), curve_disp))
    if m == 0:
        if math.hypot(*b) <= SOLVE_TOL:
            return [], dict(rank=0, family_dim=0, pattern_lines=0)
        return None, 'closure_overdetermined'
    A = np.array([[u[0] for u in line_dirs],
                  [u[1] for u in line_dirs]], dtype=float)
    b_vec = np.array([b[0], b[1]], dtype=float)
    # minimal-norm particular solution
    l_particular, residues, rank, singular = np.linalg.lstsq(A, b_vec, rcond=None)
    residual = A @ l_particular - b_vec
    if float(np.hypot(*residual)) > SOLVE_TOL:
        return None, 'closure_overdetermined'
    # nullspace basis
    if rank == 0:
        basis = np.eye(m)
    else:
        _, _, vh = np.linalg.svd(A)
        basis = vh[rank:].T if rank < m else np.zeros((m, 0))
    family_dim = int(basis.shape[1])
    lengths = l_particular.copy()
    if family_dim:
        if preference is None:
            base = l_particular
        else:
            base = np.array(preference, dtype=float)
        # choose nullspace coefficients that pull the solution towards base
        direction = base - l_particular
        if float(np.linalg.norm(basis)) > 0:
            coeffs, *_ = np.linalg.lstsq(basis, direction, rcond=None)
            lengths = l_particular + basis @ coeffs
        if nullspace_coeffs:
            lengths = lengths + basis @ np.array(nullspace_coeffs, dtype=float)
    lengths = [float(v) for v in lengths]
    if any(v < -1e-7 for v in lengths):
        return None, 'negative_straight_length'
    lengths = [max(0.0, v) for v in lengths]
    info = dict(rank=int(rank), family_dim=family_dim,
                pattern_lines=m,
                singular_values=[float(s) for s in np.atleast_1d(singular)],
                lengths=lengths)
    return lengths, info


# ---------------------------------------------------------------------------
# pattern library
# ---------------------------------------------------------------------------
#: turn groups used to build patterns; each is a tuple of moves.
TURN_GROUPS = {
    'q+': (('Q', 1),),
    'q-': (('Q', -1),),
    'h+': (('H', 1),),
    'h-': (('H', -1),),
    'x+': (('X', 1),),
    'x-': (('X', -1),),
    'u+': (('S', '+'),),     # S with a positive lateral shift (free magnitude)
    'u-': (('S', '-'),),
}

GROUP_TURN = {
    'q+': math.pi / 2, 'q-': -math.pi / 2,
    'h+': math.pi, 'h-': -math.pi,
    'x+': 0.0, 'x-': 0.0,
    'u+': 0.0, 'u-': 0.0,
}

#: cheap-to-realise groups first so the candidate stream starts with the
#: simplest geometry that can close the pose.
_GROUP_ORDER = ('q+', 'q-', 'h+', 'h-', 'x+', 'x-', 'u+', 'u-')

_PATTERN_CACHE = {}


def _normalise_turn(angle):
    return (angle + math.pi) % TAU - math.pi


def _turn_gap(a, b):
    return abs(_normalise_turn(a - b))


def patterns_for_turn(net_turn, max_groups=4):
    """Group sequences whose net turn matches ``net_turn`` (cached).

    The list is ordered by (number of groups, number of arcs, lexicographic
    group order) so the candidate stream is deterministic and starts with the
    simplest geometry that can realise the required heading change.
    """
    key = (round(float(_normalise_turn(net_turn)), 9), int(max_groups))
    if key in _PATTERN_CACHE:
        return _PATTERN_CACHE[key]
    out = []
    frontier = [((), 0.0)]
    for _depth in range(1, max_groups + 1):
        next_frontier = []
        for sequence, turn in frontier:
            for group in _GROUP_ORDER:
                new_turn = turn + GROUP_TURN[group]
                extended = sequence + (group,)
                next_frontier.append((extended, new_turn))
                if _turn_gap(new_turn, key[0]) <= 1e-9:
                    out.append(extended)
        frontier = next_frontier
    unique = [list(sequence) for sequence in dict.fromkeys(out)]

    def rank(sequence):
        arc_count = sum(2 if group.startswith(('h', 'x', 'u')) else 1
                        for group in sequence)
        return (len(sequence), arc_count, tuple(_GROUP_ORDER.index(g)
                                                for g in sequence))

    unique.sort(key=rank)
    _PATTERN_CACHE[key] = unique
    return unique


def build_pattern(groups, shift_value=0.0, shift_sign=1.0):
    """Interleave straights between the turn groups of ``groups``."""
    moves = [('L', None)]
    for key in groups:
        for move in TURN_GROUPS[key]:
            if move[0] == 'S':
                sign = 1.0 if move[1] == '+' else -1.0
                moves.append(('S', sign * shift_sign * float(shift_value)))
            else:
                moves.append(move)
        moves.append(('L', None))
    return moves


def shift_slots(pattern):
    return [index for index, move in enumerate(pattern) if move[0] == 'S']


# ---------------------------------------------------------------------------
# decomposition of an existing chain into the move grammar
# ---------------------------------------------------------------------------
def decompose(prims, tol=1e-6):
    """Recover ``(pattern, lengths, radii)`` from a rendered chain.

    Recognised building blocks (the frozen grammar):

    * a straight line                         -> ``('L', length)``
    * ``|sweep| == pi/2`` (quarter arc)       -> ``('Q', sign)``
    * two adjacent identical-radius arcs with
      ``|sweep| = theta < pi/2`` and opposite signs, no line between
                                             -> ``('S', signed shift)``
    * two adjacent quarter arcs (same sign)   -> ``('H', sign)``
    * two adjacent quarter arcs (opposite)    -> ``('X', sign)``

    The sign of an ``S`` shift is the *signed lateral displacement*
    ``cross(travel, end - start)`` (positive = to the left of the travel
    direction), which is exactly the convention of :func:`G.short_s`.

    Returns ``None`` when the chain is not in the grammar (then the caller must
    fall back to an explicit-primitive candidate).
    """
    pattern = []
    lengths = []
    radii = []
    index = 0
    count = len(prims)
    while index < count:
        prim = prims[index]
        if prim['kind'] == 'line':
            pattern.append(('L', None))
            lengths.append(G.prim_length(prim))
            index += 1
            continue
        radius = float(prim['radius'])
        sweep = float(prim['sweep'])
        travel = G.prim_start_tangent(prim)
        if abs(abs(sweep) - math.pi / 2.0) <= tol:
            if index + 1 < count and prims[index + 1]['kind'] == 'arc' and \
                    abs(float(prims[index + 1]['radius']) - radius) <= 1e-9 and \
                    abs(math.dist(prim['p1'], prims[index + 1]['p0'])) <= 1e-9:
                other = prims[index + 1]
                other_sweep = float(other['sweep'])
                if abs(abs(other_sweep) - math.pi / 2.0) <= tol:
                    if (sweep > 0) == (other_sweep > 0):
                        pattern.append(('H', 1 if sweep > 0 else -1))
                    else:
                        pattern.append(('X', 1 if sweep > 0 else -1))
                    radii.append(radius)
                    index += 2
                    continue
            pattern.append(('Q', 1 if sweep > 0 else -1))
            radii.append(radius)
            index += 1
            continue
        if abs(sweep) < math.pi / 2.0 - tol:
            if index + 1 >= count or prims[index + 1]['kind'] != 'arc':
                return None
            other = prims[index + 1]
            if abs(math.dist(prim['p1'], other['p0'])) > 1e-9:
                return None
            if abs(float(other['radius']) - radius) > 1e-9:
                return None
            if abs(abs(float(other['sweep'])) - abs(sweep)) > tol:
                return None
            if (sweep > 0) == (float(other['sweep']) > 0):
                return None
            delta = G.sub(other['p1'], prim['p0'])
            shift = G.cross(travel, delta)
            if abs(abs(shift) - 2.0 * radius
                   * (1.0 - math.cos(abs(sweep)))) > 1e-6:
                return None
            pattern.append(('S', float(shift)))
            radii.append(radius)
            index += 2
            continue
        return None
    return pattern, lengths, radii


def pattern_signature(pattern):
    return '|'.join(move[0] if move[0] != 'Q' else
                    ('q+' if move[1] > 0 else 'q-') for move in pattern)


# ---------------------------------------------------------------------------
# curve metrics of a rendered chain
# ---------------------------------------------------------------------------
def chain_metrics(prims):
    arcs = [p for p in prims if p['kind'] == 'arc']
    return dict(
        length_mm=G.path_length(prims),
        n_arcs=len(arcs),
        n_lines=len(prims) - len(arcs),
        cumulative_abs_sweep_rad=G.cumulative_abs_sweep(prims),
        j_kappa=G.j_kappa(prims),
        min_radius_mm=(min(float(p['radius']) for p in arcs) if arcs else None),
        arc_radii_mm=G.arc_radii(prims),
    )

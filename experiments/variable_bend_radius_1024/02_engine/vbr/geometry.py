# -*- coding: utf-8 -*-
"""Exact planar geometry kernel for the variable-bend-radius experiment.

This module is deliberately self-contained: it only needs the project's
*process constants* (board size, waveguide width, edge gap, min bend radius).
It implements

* the D56 primitive set (axis-aligned straight line, circular arc) in exactly
  the same dictionary schema the frozen router uses, so every downstream tool
  (``d56.index``, ``fslw.validate_fslw``, ``xyzrouter.validate_xyz``) can read
  it unchanged,
* exact pose / tangent / length bookkeeping,
* exact analytic primitive-primitive intersection (line-line, line-arc,
  arc-arc) with the crossing angle, used by the INDEPENDENT crossing audit,
* path sampling for figures and for arc-length positions,
* chain-level geometry validation (position continuity, tangent continuity,
  minimum radius, board containment, self-intersection).

No heuristic, no tolerance-relaxation: every check here is an exact
closed-form test with an explicit numerical tolerance (``EPS``).
"""
from __future__ import annotations

import math

EPS = 1e-9
POS_TOL = 1e-7
ANG_TOL = 1e-7


# ---------------------------------------------------------------------------
# primitives
# ---------------------------------------------------------------------------
def line(p0, p1):
    return dict(kind='line', p0=[float(p0[0]), float(p0[1])],
                p1=[float(p1[0]), float(p1[1])], layer=0)


def arc(p0, p1, center, radius, start_angle, sweep):
    return dict(kind='arc', p0=[float(p0[0]), float(p0[1])],
                p1=[float(p1[0]), float(p1[1])],
                center=[float(center[0]), float(center[1])],
                radius=float(radius), start_angle=float(start_angle),
                sweep=float(sweep), layer=0)


def prim_kind(prim):
    return prim['kind']


def prim_length(prim):
    if prim['kind'] == 'line':
        return math.hypot(prim['p1'][0] - prim['p0'][0],
                          prim['p1'][1] - prim['p0'][1])
    return abs(float(prim['sweep'])) * float(prim['radius'])


def path_length(prims):
    return float(sum(prim_length(p) for p in prims))


def prim_start_tangent(prim):
    if prim['kind'] == 'line':
        dx = prim['p1'][0] - prim['p0'][0]
        dy = prim['p1'][1] - prim['p0'][1]
        norm = math.hypot(dx, dy)
        return None if norm <= 1e-15 else (dx / norm, dy / norm)
    angle = float(prim['start_angle'])
    sweep = float(prim['sweep'])
    sign = 1.0 if sweep >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def prim_end_tangent(prim):
    if prim['kind'] == 'line':
        return prim_start_tangent(prim)
    angle = float(prim['start_angle']) + float(prim['sweep'])
    sweep = float(prim['sweep'])
    sign = 1.0 if sweep >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def chain_length(prims):
    return path_length(prims)


def cumulative_abs_sweep(prims):
    return float(sum(abs(float(p['sweep'])) for p in prims if p['kind'] == 'arc'))


def j_kappa(prims):
    """J_kappa = sum |theta_i| / R_i  (radians / mm) over the arc segments.

    This is the *geometric curvature surrogate* J = \\int kappa(s)^2 ds of the
    report.  It is NOT an optical loss value.
    """
    value = 0.0
    for prim in prims:
        if prim['kind'] != 'arc':
            continue
        radius = float(prim['radius'])
        if radius <= 0:
            continue
        value += abs(float(prim['sweep'])) / radius
    return float(value)


def arc_radii(prims):
    return sorted({round(float(p['radius']), 9) for p in prims
                   if p['kind'] == 'arc'})


def min_radius(prims):
    radii = [float(p['radius']) for p in prims if p['kind'] == 'arc']
    return min(radii) if radii else None


def n_arcs(prims):
    return sum(1 for p in prims if p['kind'] == 'arc')


def n_lines(prims):
    return sum(1 for p in prims if p['kind'] == 'line')


# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------
def rot(vector, angle):
    c, s = math.cos(angle), math.sin(angle)
    return (vector[0] * c - vector[1] * s, vector[0] * s + vector[1] * c)


def rot90(vector):
    return (-vector[1], vector[0])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def scale(vector, factor):
    return (vector[0] * factor, vector[1] * factor)


def unit(vector):
    norm = math.hypot(vector[0], vector[1])
    if norm <= 1e-15:
        raise ValueError('zero vector has no direction')
    return (vector[0] / norm, vector[1] / norm)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def tangent_gap(a, b):
    """Angle between two unit-ish directions (radians, in [0, pi])."""
    na = math.hypot(*a)
    nb = math.hypot(*b)
    if na <= 1e-12 or nb <= 1e-12:
        return math.pi
    value = dot(a, b) / (na * nb)
    return math.acos(max(-1.0, min(1.0, value)))


def signed_turn(prim):
    return math.radians(0.0) if prim['kind'] == 'line' else float(prim['sweep'])


# ---------------------------------------------------------------------------
# chain validation (exact)
# ---------------------------------------------------------------------------
def chain_errors(prims, start=None, start_dir=None, end=None, end_dir=None,
                 radius_min=None, board=None, width=None,
                 check_self_intersection=True, radii_uniform=None):
    """Exact structural audit of one chain of D56 primitives.

    Returns a list of human-readable errors (empty == legal).  The checks are
    the ones an independent validator must make for a variable-radius body:

    * non-empty chain, every primitive is a known kind with finite numbers,
    * position continuity ``p1[i] == p0[i+1]`` and tangent continuity,
    * radius >= ``radius_min`` on every arc,
    * (optional) ``radii_uniform``: every arc has exactly that radius
      (the frozen fixed-radius contract),
    * board containment of the whole centreline,
    * no self-intersection / self-overlap,
    * exact start/end pose.
    """
    errors = []
    prims = list(prims or ())
    if not prims:
        return ['empty_chain']
    for index, prim in enumerate(prims):
        if prim.get('kind') not in ('line', 'arc'):
            errors.append(f'prim{index}:unknown_kind')
            continue
        values = [prim['p0'][0], prim['p0'][1], prim['p1'][0], prim['p1'][1]]
        if prim['kind'] == 'arc':
            values += [prim['center'][0], prim['center'][1],
                       prim['radius'], prim['start_angle'], prim['sweep']]
        if not all(math.isfinite(float(v)) for v in values):
            errors.append(f'prim{index}:non_finite')
    if errors:
        return errors
    for index in range(len(prims) - 1):
        first, second = prims[index], prims[index + 1]
        if math.dist(first['p1'], second['p0']) > POS_TOL:
            errors.append(f'prim{index}:position_discontinuity')
        t0 = prim_end_tangent(first)
        t1 = prim_start_tangent(second)
        if t0 is None or t1 is None:
            errors.append(f'prim{index}:degenerate_tangent')
        elif tangent_gap(t0, t1) > ANG_TOL:
            errors.append(f'prim{index}:tangent_discontinuity')
    for index, prim in enumerate(prims):
        if prim['kind'] == 'line':
            if prim_length(prim) <= 1e-12:
                errors.append(f'prim{index}:zero_length_line')
            if abs(prim['p0'][0] - prim['p1'][0]) > POS_TOL and \
                    abs(prim['p0'][1] - prim['p1'][1]) > POS_TOL:
                errors.append(f'prim{index}:line_not_axis_aligned')
            continue
        radius = float(prim['radius'])
        if radius <= 0:
            errors.append(f'prim{index}:non_positive_radius')
        if radius_min is not None and radius < radius_min - 1e-9:
            errors.append(f'prim{index}:radius_below_min')
        if radii_uniform is not None and abs(radius - float(radii_uniform)) > 1e-9:
            errors.append(f'prim{index}:radius_not_uniform')
        if abs(float(prim['sweep'])) <= 1e-12:
            errors.append(f'prim{index}:zero_sweep_arc')
        centre = prim['center']
        if abs(math.dist(centre, prim['p0']) - radius) > 1e-7:
            errors.append(f'prim{index}:radius_p0_mismatch')
        if abs(math.dist(centre, prim['p1']) - radius) > 1e-7:
            errors.append(f'prim{index}:radius_p1_mismatch')
    if start is not None and start_dir is not None:
        if math.dist(prims[0]['p0'], start) > POS_TOL:
            errors.append('start_position_mismatch')
        t0 = prim_start_tangent(prims[0])
        if t0 is None or tangent_gap(t0, start_dir) > ANG_TOL:
            errors.append('start_direction_mismatch')
    if end is not None and end_dir is not None:
        if math.dist(prims[-1]['p1'], end) > POS_TOL:
            errors.append('end_position_mismatch')
        t1 = prim_end_tangent(prims[-1])
        if t1 is None or tangent_gap(t1, end_dir) > ANG_TOL:
            errors.append('end_direction_mismatch')
    if board is not None:
        low = 0.0
        high = float(board)
        for prim in prims:
            if prim['kind'] == 'line':
                points = [prim['p0'], prim['p1']]
            else:
                points = [prim['p0'], prim['p1']]
                mid = arc_point(prim, 0.5)
                points.append(mid)
                # extremal points of the arc bbox
                for angle in _arc_extreme_angles(prim):
                    points.append(arc_point_at_angle(prim, angle))
            for point in points:
                if point[0] < low - 1e-7 or point[0] > high + 1e-7 or \
                        point[1] < low - 1e-7 or point[1] > high + 1e-7:
                    errors.append('outside_board')
                    break
            if errors and errors[-1] == 'outside_board':
                break
    if check_self_intersection and len(prims) > 1:
        for i in range(len(prims)):
            for j in range(i + 1, len(prims)):
                if j == i + 1:
                    continue
                hits = intersect_primitives(prims[i], prims[j])
                if hits:
                    errors.append(f'self_intersection:{i}:{j}')
                    break
            if errors and errors[-1].startswith('self_intersection'):
                break
    return errors


def _arc_extreme_angles(prim):
    """Angles at which an arc reaches an axis-extremal point."""
    centre = prim['center']
    radius = float(prim['radius'])
    start = float(prim['start_angle'])
    sweep = float(prim['sweep'])
    out = []
    for base in (0.0, math.pi / 2.0, math.pi, 3.0 * math.pi / 2.0):
        for k in (-1, 0, 1):
            angle = base + 2.0 * math.pi * k
            delta = (angle - start) % (2.0 * math.pi)
            if sweep >= 0:
                if delta <= sweep + 1e-12:
                    out.append(start + delta)
            else:
                if (start - angle) % (2.0 * math.pi) <= abs(sweep) + 1e-12:
                    out.append(angle)
    return out


def arc_point_at_angle(prim, angle):
    radius = float(prim['radius'])
    centre = prim['center']
    return (centre[0] + radius * math.cos(angle),
            centre[1] + radius * math.sin(angle))


def arc_point(prim, fraction):
    angle = float(prim['start_angle']) + float(prim['sweep']) * float(fraction)
    return arc_point_at_angle(prim, angle)


def point_at(prims, s):
    """Point at arc-length ``s`` along the chain (clamped)."""
    remaining = float(s)
    for prim in prims:
        length = prim_length(prim)
        if remaining <= length + 1e-12:
            fraction = 0.0 if length <= 1e-15 else min(1.0, remaining / length)
            return prim_point(prim, fraction)
        remaining -= length
    return tuple(prims[-1]['p1'])


def prim_point(prim, fraction):
    fraction = max(0.0, min(1.0, float(fraction)))
    if prim['kind'] == 'line':
        return (prim['p0'][0] + fraction * (prim['p1'][0] - prim['p0'][0]),
                prim['p0'][1] + fraction * (prim['p1'][1] - prim['p0'][1]))
    return arc_point(prim, fraction)


def prim_tangent_at(prim, fraction):
    if prim['kind'] == 'line':
        return prim_start_tangent(prim)
    angle = float(prim['start_angle']) + float(prim['sweep']) * fraction
    sign = 1.0 if float(prim['sweep']) >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def sample_chain(prims, step=0.5, arc_step_deg=2.0):
    """Dense polyline sampling of a chain (figures / rasterisation only)."""
    points = []
    for prim in prims:
        if prim['kind'] == 'line':
            length = prim_length(prim)
            count = max(1, int(math.ceil(length / step)))
            for k in range(count):
                points.append(prim_point(prim, k / count))
        else:
            sweep = abs(float(prim['sweep']))
            count = max(2, int(math.ceil(math.degrees(sweep) / arc_step_deg)))
            for k in range(count):
                points.append(prim_point(prim, k / count))
    if prims:
        points.append(tuple(prims[-1]['p1']))
    return points


# ---------------------------------------------------------------------------
# exact analytic intersections (independent of the project's conflict code)
# ---------------------------------------------------------------------------
def _line_line(a, b):
    """Return a list of intersection points of two axis-aligned lines."""
    a_h = abs(a['p0'][1] - a['p1'][1]) <= 1e-12
    b_h = abs(b['p0'][1] - b['p1'][1]) <= 1e-12
    if a_h and b_h:
        return []
    if not a_h and not b_h:
        return []
    if a_h:
        hy = a['p0'][1]
        x0, x1 = sorted((a['p0'][0], a['p1'][0]))
        vx = b['p0'][0]
        y0, y1 = sorted((b['p0'][1], b['p1'][1]))
        if x0 - EPS <= vx <= x1 + EPS and y0 - EPS <= hy <= y1 + EPS:
            return [(vx, hy)]
        return []
    return _line_line(b, a)


def _line_arc(l, a):
    hy = None
    vx = None
    if abs(l['p0'][1] - l['p1'][1]) <= 1e-12:
        hy = l['p0'][1]
        x0, x1 = sorted((l['p0'][0], l['p1'][0]))
    else:
        vx = l['p0'][0]
        y0, y1 = sorted((l['p0'][1], l['p1'][1]))
    cx, cy = a['center']
    radius = float(a['radius'])
    out = []
    if hy is not None:
        if abs(hy - cy) > radius + EPS:
            return []
        dx = math.sqrt(max(0.0, radius * radius - (hy - cy) ** 2))
        for x in (cx - dx, cx + dx):
            if x0 - EPS <= x <= x1 + EPS:
                if _angle_on_arc(a, math.atan2(hy - cy, x - cx)):
                    out.append((x, hy))
    else:
        if abs(vx - cx) > radius + EPS:
            return []
        dy = math.sqrt(max(0.0, radius * radius - (vx - cx) ** 2))
        for y in (cy - dy, cy + dy):
            if y0 - EPS <= y <= y1 + EPS:
                if _angle_on_arc(a, math.atan2(y - cy, vx - cx)):
                    out.append((vx, y))
    return _dedupe(out)


def _arc_arc(a, b):
    ca = a['center']
    cb = b['center']
    ra = float(a['radius'])
    rb = float(b['radius'])
    d = math.dist(ca, cb)
    if d <= 1e-12:
        return []
    if d > ra + rb + EPS or d < abs(ra - rb) - EPS:
        return []
    x = (d * d + ra * ra - rb * rb) / (2.0 * d)
    h2 = ra * ra - x * x
    if h2 < -EPS:
        return []
    h = math.sqrt(max(0.0, h2))
    ux = (cb[0] - ca[0]) / d
    uy = (cb[1] - ca[1]) / d
    base = (ca[0] + x * ux, ca[1] + x * uy)
    if h <= EPS:
        candidates = [base]
    else:
        candidates = [(base[0] - h * uy, base[1] + h * ux),
                      (base[0] + h * uy, base[1] - h * ux)]
    out = []
    for point in candidates:
        if _angle_on_arc(a, math.atan2(point[1] - ca[1], point[0] - ca[0])) and \
                _angle_on_arc(b, math.atan2(point[1] - cb[1], point[0] - cb[0])):
            out.append(point)
    return _dedupe(out)


def _dedupe(points, tol=1e-7):
    out = []
    for point in points:
        if not any(math.dist(point, other) <= tol for other in out):
            out.append(point)
    return out


def _angle_on_arc(prim, angle):
    start = float(prim['start_angle'])
    sweep = float(prim['sweep'])
    if sweep >= 0:
        delta = (angle - start) % (2.0 * math.pi)
        return delta <= sweep + 1e-9
    delta = (start - angle) % (2.0 * math.pi)
    return delta <= abs(sweep) + 1e-9


def _prim_tangent(prim, point):
    if prim['kind'] == 'line':
        return prim_start_tangent(prim)
    centre = prim['center']
    angle = math.atan2(point[1] - centre[1], point[0] - centre[0])
    sign = 1.0 if float(prim['sweep']) >= 0.0 else -1.0
    return (-sign * math.sin(angle), sign * math.cos(angle))


def intersect_primitives(a, b):
    if a['kind'] == 'line' and b['kind'] == 'line':
        return _line_line(a, b)
    if a['kind'] == 'line':
        return _line_arc(a, b)
    if b['kind'] == 'line':
        return _line_arc(b, a)
    return _arc_arc(a, b)


def crossings_between(prims_a, prims_b):
    """All transversal crossings between two chains.

    Returns a list of ``dict(x, y, angle_deg, sine)``; tangent touches
    (|sin| < 1e-6) are reported separately with ``tangent=True``.
    """
    out = []
    for ia, a in enumerate(prims_a):
        for ib, b in enumerate(prims_b):
            if _bbox_apart(a, b, 1e-6):
                continue
            for point in intersect_primitives(a, b):
                ta = _prim_tangent(a, point)
                tb = _prim_tangent(b, point)
                if ta is None or tb is None:
                    continue
                sine = abs(cross(ta, tb))
                out.append(dict(x=point[0], y=point[1],
                                sine=min(1.0, sine),
                                angle_deg=math.degrees(math.asin(min(1.0, sine))),
                                tangent=(sine < 1e-6),
                                prim_a=ia, prim_b=ib))
    return out


def prim_bbox(prim):
    if prim['kind'] == 'line':
        return (min(prim['p0'][0], prim['p1'][0]),
                min(prim['p0'][1], prim['p1'][1]),
                max(prim['p0'][0], prim['p1'][0]),
                max(prim['p0'][1], prim['p1'][1]))
    angles = [float(prim['start_angle']),
              float(prim['start_angle']) + float(prim['sweep'])]
    angles.extend(_arc_extreme_angles(prim))
    points = [arc_point_at_angle(prim, angle) for angle in angles]
    return (min(p[0] for p in points), min(p[1] for p in points),
            max(p[0] for p in points), max(p[1] for p in points))


def chain_bbox(prims):
    boxes = [prim_bbox(p) for p in prims]
    return (min(b[0] for b in boxes), min(b[1] for b in boxes),
            max(b[2] for b in boxes), max(b[3] for b in boxes))


def _bbox_apart(a, b, pad=0.0):
    ba = prim_bbox(a)
    bb = prim_bbox(b)
    return (ba[2] + pad < bb[0] or bb[2] + pad < ba[0] or
            ba[3] + pad < bb[1] or bb[3] + pad < ba[1])


def bbox_gap(a, b):
    dx = max(0.0, max(a[0] - b[2], b[0] - a[2]))
    dy = max(0.0, max(a[1] - b[3], b[1] - a[3]))
    return math.hypot(dx, dy)


# ---------------------------------------------------------------------------
# point-path distance (for space-occupancy metrics)
# ---------------------------------------------------------------------------
def point_path_distance(point, prims, samples=24):
    best = float('inf')
    for prim in prims:
        if prim['kind'] == 'line':
            best = min(best, _point_segment_distance(point, prim['p0'],
                                                     prim['p1']))
        else:
            for k in range(samples + 1):
                candidate = arc_point(prim, k / samples)
                best = min(best, math.dist(point, candidate))
    return best


def _point_segment_distance(point, a, b):
    ax, ay = a
    bx, by = b
    px, py = point
    dx, dy = bx - ax, by - ay
    length2 = dx * dx + dy * dy
    if length2 <= 1e-18:
        return math.dist(point, a)
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / length2))
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


# ---------------------------------------------------------------------------
# move language:  L (line), Q (quarter arc), S (two-arc short-S)
# ---------------------------------------------------------------------------
def short_s(start, travel, shift, radius):
    """Two tangent circular arcs: the frozen D56 short-S.

    ``theta = acos(1 - |shift| / (2 R))``, lateral shift ``shift`` along
    ``rot90(travel)``, longitudinal advance ``2 R sin(theta)``.  The two arcs
    have radii exactly ``radius`` and opposite sweep signs.
    """
    radius = float(radius)
    if abs(shift) <= 1e-12:
        return [], tuple(start), tuple(travel)
    if abs(shift) >= 2.0 * radius - 1e-9:
        return None, None, None
    theta = math.acos(1.0 - abs(shift) / (2.0 * radius))
    sign = 1.0 if shift > 0 else -1.0
    u = unit(travel)
    ccw = sign
    centre1 = add(start, scale(rot90(u), radius * ccw))
    phi0 = math.atan2(start[1] - centre1[1], start[0] - centre1[0])
    sweep1 = ccw * theta
    end1 = arc_point_at_angle(dict(radius=radius, center=centre1),
                              phi0 + sweep1)
    tangent1 = (-math.sin(phi0 + sweep1) * ccw,
                math.cos(phi0 + sweep1) * ccw)
    centre2 = add(end1, scale(rot90(tangent1), -radius * ccw))
    phi2 = math.atan2(end1[1] - centre2[1], end1[0] - centre2[0])
    sweep2 = -ccw * theta
    end2 = arc_point_at_angle(dict(radius=radius, center=centre2),
                              phi2 + sweep2)
    prims = [arc(start, end1, centre1, radius, phi0, sweep1),
             arc(end1, end2, centre2, radius, phi2, sweep2)]
    return prims, end2, u

# ---------------------------------------------------------------------------
# frozen layer-transition (3-D S-curve) sampling
# ---------------------------------------------------------------------------
def sample_transition_3d(transition, step_mm=0.02):
    """Sample the frozen two-arc vertical S-transition.

    The frozen fanout transition is the classic two-arc S in the vertical plane
    containing the local travel direction: one circular arc of radius R turning
    by ``theta = acos(1-|dz|/(2R))`` followed by its mirror arc.  Returns a list
    of ``(x, y, z)`` samples.
    """
    import math as _math
    start = [float(v) for v in transition['start']]
    direction = [float(v) for v in transition['direction']]
    z0 = float(transition['z0'])
    z1 = float(transition['z1'])
    radius = float(transition['radius_mm'])
    dz = z1 - z0
    if abs(dz) <= 1e-12:
        return [(start[0], start[1], z0)]
    theta = _math.acos(max(-1.0, min(1.0, 1.0 - abs(dz) / (2.0 * radius))))
    sign = 1.0 if dz > 0 else -1.0
    along = 2.0 * radius * _math.sin(theta)
    count = max(8, int(_math.ceil(along / step_mm)))
    out = []
    for k in range(count + 1):
        angle = theta * (k / count)
        s = radius * _math.sin(angle)
        z = z0 + sign * radius * (1.0 - _math.cos(angle))
        out.append((start[0] + s * direction[0],
                    start[1] + s * direction[1], z))
    for k in range(count, -1, -1):
        angle = theta * (k / count)
        s = along - radius * _math.sin(angle)
        z = z1 - sign * radius * (1.0 - _math.cos(angle))
        out.append((start[0] + s * direction[0],
                    start[1] + s * direction[1], z))
    out.append((start[0] + along * direction[0],
                start[1] + along * direction[1], z1))
    return out


class TransitionObstacleGrid:
    """3-D obstacle samples of the FROZEN layer transitions around one plane.

    The frozen model requires the true 3-D centre-line distance between a
    planar body and another route's transition to be at least
    ``MIN_3D_CLEARANCE_MM`` (0.05 mm; the frozen router uses a 0.062 mm
    acceptance threshold for safety).  Only samples whose vertical distance to
    the plane is below the accept threshold can ever violate the rule, so the
    per-plane obstacle set is small.
    """

    def __init__(self, samples, z_mm, accept=0.062, cell=0.25):
        self.z_mm = float(z_mm)
        self.accept = float(accept)
        self.cell = float(cell)
        self.grid = {}
        self.kept = 0
        for sample in samples or ():
            dz = abs(float(sample['z']) - self.z_mm)
            if dz >= self.accept:
                continue
            key = (int(math.floor(float(sample['x']) / self.cell)),
                   int(math.floor(float(sample['y']) / self.cell)))
            self.grid.setdefault(key, []).append(
                (float(sample['x']), float(sample['y']), dz,
                 sample.get('route_id')))
            self.kept += 1
        self.cells_x = {}
        for key in self.grid:
            self.cells_x.setdefault(key[0], set()).add(key[1])

    def check(self, primitives, route_id=None):
        """Return ``(ok, blockers)`` for one body chain.

        ``blockers`` are the route ids that come closer than the accept
        threshold in true 3-D.
        """
        if not self.grid:
            return True, []
        accept = self.accept
        cell = self.cell
        blockers = set()
        for prim in primitives:
            box = prim_bbox(prim)
            cx0 = int(math.floor((box[0] - accept) / cell))
            cx1 = int(math.floor((box[2] + accept) / cell))
            cy0 = int(math.floor((box[1] - accept) / cell))
            cy1 = int(math.floor((box[3] + accept) / cell))
            for cx in range(cx0, cx1 + 1):
                column = self.cells_x.get(cx)
                if not column:
                    continue
                for cy in range(cy0, cy1 + 1):
                    bucket = self.grid.get((cx, cy))
                    if not bucket:
                        continue
                    for x, y, dz, other in bucket:
                        if route_id is not None and other == route_id:
                            continue
                        distance2 = point_prim_distance_sq((x, y), prim)
                        if distance2 + dz * dz < accept * accept - 1e-12:
                            blockers.add(other)
            if blockers:
                return False, sorted(blockers, key=str)
        return True, []


def point_prim_distance_sq(point, prim):
    """Squared 2-D distance from a point to one line/arc primitive."""
    if prim['kind'] == 'line':
        value = _point_segment_distance(point, prim['p0'], prim['p1'])
        return value * value
    centre = prim['center']
    radius = float(prim['radius'])
    distance = math.dist(point, centre)
    angle = math.atan2(point[1] - centre[1], point[0] - centre[0])
    if _angle_on_arc(prim, angle):
        return (distance - radius) ** 2
    best = float('inf')
    for endpoint in (prim['p0'], prim['p1']):
        best = min(best, math.dist(point, endpoint) ** 2)
    return best

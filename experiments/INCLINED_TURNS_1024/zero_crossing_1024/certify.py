"""Continuous inter-route clearance check for a zero-crossing board.

    python -B certify.py OUT/routes_l3d.json --out OUT/clearance.json
    python -B certify.py --self-test

Requires NumPy and Shapely 2. No router code, sampled polylines or event tables
are read. This check complements the port, tangent, self and board checks.
All same-plane contacts, even transverse intersections, fail the zero target.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import shapely

RULES = Path(__file__).resolve().parents[2] / (
    '1217-report-materials/experiments/variable_bend_radius_1024/'
    '00_baseline_frozen/process_rules.json')
GUARD = 1e-9  # mm, debited from every floating-point lower bound
FLAT = 0.08
THREE_D = 0.05
MAX_NODES = 4096


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def height(z):
    # Exact nominal Z separation in units of 0.5 um. Half-arc midpoints
    # of transitions between integral-um levels are also exact on this grid.
    um = round(1000*z)
    require(z == um/1000 and abs(z) <= 1, f'non-grid height {z}')
    return 2*um


def sub(p, q):
    return p[0]-q[0], p[1]-q[1], p[2]-q[2]


def dot(p, q):
    return p[0]*q[0] + p[1]*q[1] + p[2]*q[2]


def cross(p, q):
    return (p[1]*q[2]-p[2]*q[1], p[2]*q[0]-p[0]*q[2], p[0]*q[1]-p[1]*q[0])


def add(p, t, d):
    return p[0]+t*d[0], p[1]+t*d[1], p[2]+t*d[2]


@dataclass(slots=True)
class Span:
    p: tuple
    q: tuple
    center: tuple | None = None
    radius: float = 0.
    angle: float = 0.

    def sag(self):
        # Hausdorff error to the closed chord for an arc shorter than pi.
        return 2*self.radius*math.sin(self.angle/4)**2

    def split(self):
        m = add(self.p, .5, sub(self.q, self.p))
        m = add(self.center, 1/math.cos(self.angle/2), sub(m, self.center))
        return (Span(self.p, m, self.center, self.radius, self.angle/2),
                Span(m, self.q, self.center, self.radius, self.angle/2))

    def on_curve(self, p):
        if self.center is None:
            return p
        return add(self.center, self.radius/math.dist(p, self.center), sub(p, self.center))


@dataclass(slots=True)
class Piece:
    tag: tuple  # route, part, primitive (or transition half), kind
    arc: Span
    lo: int
    hi: int


def pieces(routes):
    for route in routes:
        rid = route['route_id']
        require(route['parts'], f'empty route {rid}')
        for i, p in enumerate(route['parts']):
            if p['kind'] == 'flat':
                z = p['z_mm']
                h = height(z)
                require(p['primitives'], f'empty flat {rid} {i}')
                for j, prim in enumerate(p['primitives']):
                    tag = (rid, i, j, prim['kind'])
                    a, b = (*prim['p0'], z), (*prim['p1'], z)
                    if prim['kind'] == 'line':
                        yield Piece(tag, Span(a, b), h, h)
                        continue
                    require(prim['kind'] == 'arc', tag)
                    c = (*prim['center'], z)
                    r, start, sweep = prim['radius'], prim['start_angle'], prim['sweep']
                    require(0 < r <= 1000 and abs(start) < 100 and 0 < abs(sweep) <= 2*math.pi, tag)
                    n = math.ceil(abs(sweep)/(math.pi/16))
                    vertices = [(c[0]+r*math.cos(t), c[1]+r*math.sin(t), z)
                                for t in (start+sweep*k/n for k in range(n+1))]
                    require(math.dist(a, vertices[0]) <= 1e-7 and
                            math.dist(b, vertices[-1]) <= 1e-7, f'arc endpoints {tag}')
                    for u, v in zip(vertices, vertices[1:]):
                        yield Piece(tag, Span(u, v, c, r, abs(sweep)/n), h, h)
            else:
                require(p['kind'] == 'transition', (rid, i))
                z0, z1, r = p['z0'], p['z1'], p['radius_mm']
                h0, h1 = height(z0), height(z1)
                hm = (h0+h1)//2
                d = (*p['direction'], 0.)
                require(h0 != h1 and r == 15 and abs(math.hypot(*d)-1) < 1e-13,
                        f'invalid transition {rid} {i}')
                sign = 1 if h1 > h0 else -1
                theta = math.acos(1-abs(z1-z0)/(2*r))
                length = r*math.sin(theta)
                a = (*p['start'], z0)
                m = (*add(a, length, d)[:2], hm/2000)
                b = (*add(a, 2*length, d)[:2], z1)
                require(math.dist(b[:2], p['end']) <= 1e-7, f'transition end {rid} {i}')
                for half, (u, v, c, za, zb) in enumerate((
                        (a, m, (*a[:2], z0+sign*r), h0, hm),
                        (m, b, (*b[:2], z1-sign*r), hm, h1))):
                    yield Piece((rid, i, half, 'transition'),
                                Span(u, v, c, r, theta), min(za, zb), max(za, zb))


def closest_chords(a, b):
    """Candidate closest points, only used to choose an axis and witnesses.

    A near-parallel approximation can cost subdivisions but cannot let a pair
    pass. The lower bound is recomputed by projecting ALL four endpoints.
    """
    u, v, w = sub(a.q, a.p), sub(b.q, b.p), sub(b.p, a.p)
    uu, vv = dot(u, u), dot(v, v)

    def project(p, o, d, n):
        return add(o, max(0., min(1., dot(sub(p, o), d)/n)), d) if n else o

    pairs = [(p, project(p, b.p, v, vv)) for p in (a.p, a.q)]
    pairs.extend((project(q, a.p, u, uu), q) for q in (b.p, b.q))
    normal = cross(u, v)
    nn = dot(normal, normal)
    if nn:
        t = dot(cross(w, v), normal)/nn
        s = dot(cross(w, u), normal)/nn
        if 0 <= t <= 1 and 0 <= s <= 1:
            pairs.append((add(a.p, t, u), add(b.p, s, v)))
    return min(pairs, key=lambda pq: math.dist(*pq))


def exact_box_pass(a, b, limit):
    # Near equality for straight segments. An exact rational AABB bound
    # suffices, including endpoints of axis-aligned 0.08 mm parallel tracks.
    sq = 0
    for coords in zip(a.p, a.q, b.p, b.q):
        p, q, u, v = (Fraction(str(x)) for x in coords)
        sq += max(0, min(p, q)-max(u, v), min(u, v)-max(p, q))**2
    return sq >= Fraction(str(limit))**2


def compare(a, b, limit, counts):
    stack = [(a, b)]
    nodes = 0
    while stack:
        a, b = stack.pop()
        nodes += 1
        counts['chord_tests'] += 1
        sa, sb = a.sag(), b.sag()
        p, q = closest_chords(a, b)
        d = math.dist(p, q)
        lower = 0.
        if d:
            n = sub(q, p)
            gap = (min(dot(sub(b.p, a.p), n), dot(sub(b.q, a.p), n))
                   - max(0., dot(sub(a.q, a.p), n)))/d
            lower = max(0., gap - sa - sb - GUARD)
            if lower >= limit:
                continue
        if sa == sb == 0. and d >= limit-GUARD and exact_box_pass(a, b, limit):
            counts['rational_box_passes'] += 1
            continue
        if d+sa+sb+GUARD >= limit and max(sa, sb) > 1e-11 and nodes < MAX_NODES:
            if sa >= sb:
                stack.extend((x, b) for x in a.split())
            else:
                stack.extend((a, x) for x in b.split())
            counts['subdivisions'] += 1
            continue
        x, y = a.on_curve(p), b.on_curve(q)
        upper = math.dist(x, y)+GUARD
        return dict(status='violation' if upper < limit else 'unresolved',
                    required_mm=limit, local_lower_mm=lower, witness_upper_mm=upper,
                    xyz_a_mm=x, xyz_b_mm=y, sagitta_a_mm=sa, sagitta_b_mm=sb,
                    node_limit_reached=nodes >= MAX_NODES)
    return None


def certify(routes):
    """Check all distinct route pairs. A report with unresolved pairs fails."""
    ids = [r['route_id'] for r in routes]
    require(len(set(ids)) == len(ids) > 0 and all(type(i) is int for i in ids), 'route IDs')
    parts = list(pieces(routes))
    rid = np.array([p.tag[0] for p in parts])
    zlo = np.array([p.lo for p in parts])
    zhi = np.array([p.hi for p in parts])
    start = np.array([p.arc.p for p in parts])
    end = np.array([p.arc.q for p in parts])
    require(np.max(np.abs([start, end])) < 2000, 'invalid coordinate')
    sag = np.array([p.arc.sag() for p in parts])[:, None]
    lo = np.minimum(start, end)[:, :2] - sag - GUARD
    hi = np.maximum(start, end)[:, :2] + sag + GUARD
    tree = shapely.STRtree(shapely.box(*lo.T, *hi.T))
    counts = Counter()
    problems = {}
    for offset in range(0, len(parts), 512):
        sl = slice(offset, offset+512)
        a, b = tree.query(shapely.box(*(lo[sl]-FLAT).T, *(hi[sl]+FLAT).T))
        a += offset
        unique = (a < b) & (rid[a] != rid[b])
        a, b = a[unique], b[unique]
        counts['xy_box_pairs'] += len(a)
        close = np.maximum(zlo[a]-zhi[b], zlo[b]-zhi[a]) < round(2000*THREE_D)
        counts['z_interval_exclusions'] += int((~close).sum())
        for i, j in zip(a[close].tolist(), b[close].tolist()):
            x, y = parts[i], parts[j]
            flat = x.lo == x.hi == y.lo == y.hi
            counts['same_plane_tests' if flat else 'spatial_tests'] += 1
            problem = compare(x.arc, y.arc, FLAT if flat else THREE_D, counts)
            if problem:
                pair = (x.tag[0], y.tag[0])
                old = problems.get(pair)

                def rank(p):
                    return p['status'] != 'violation', p['witness_upper_mm']-p['required_mm']

                if old is None or rank(problem) < rank(old):
                    problems[pair] = dict(a=x.tag, b=y.tag, **problem)
    bad = [problems[k] for k in sorted(problems)]
    n = sum(p['status'] == 'violation' for p in bad)
    return dict(clearance_pass=not bad, routes=len(ids), pieces=len(parts),
                same_plane_required_mm=FLAT, other_required_mm=THREE_D, guard_mm=GUARD,
                method='Swept XY boxes, exact half-micrometre monotone Z intervals, '
                       'adaptive chord separating axes minus both circular sagittas and guard.',
                scope='Distinct routes only. No same-plane crossing exemption. '
                      'A clearance pass does not check netlist, continuity or self-intersection.',
                evidence='One failing witness per route pair. Tags are [route ID, zero-based '
                         'part, zero-based primitive or transition half, kind]. Lower bounds '
                         'refer only to the final subarcs. Unresolved pairs prevent a pass.',
                counts=dict(counts), violation_pairs=n, unresolved_pairs=len(bad)-n, problems=bad)


def self_test():
    def line(z, p, q):
        return dict(kind='flat', z_mm=z, primitives=[dict(kind='line', p0=p, p1=q)])

    def test(a, b, safe):
        report = certify([dict(route_id=i, parts=[p]) for i, p in enumerate((a, b), 1)])
        require(report['clearance_pass'] == safe and not report['unresolved_pairs'], report)
        return report

    horizontal = line(.025, (0, 0), (20, 0))
    test(horizontal, line(.025, (1, .08), (10, .08)), True)
    test(horizontal, line(.025, (1, .07999), (10, .07999)), False)
    test(horizontal, line(.025, (2, -1), (2, 1)), False)
    test(horizontal, line(.075, (2, -1), (2, 1)), True)
    test(horizontal, line(.074, (2, -1), (2, 1)), False)
    arc = dict(kind='flat', z_mm=.025, primitives=[dict(kind='arc', p0=(15, 0), p1=(0, 15),
               center=(0, 0), radius=15, start_angle=0., sweep=math.pi/2)])
    for delta in (.07999, .08001):
        x = (15+delta)/math.sqrt(2)
        test(arc, line(.025, (x-1, x+1), (x+1, x-1)), delta >= FLAT)
        c = (30+delta)/math.sqrt(2)
        other = dict(kind='flat', z_mm=.025, primitives=[dict(
            kind='arc', p0=(c, c-15), p1=(c-15, c), center=(c, c), radius=15,
            start_angle=3*math.pi/2, sweep=-math.pi/2)])
        test(arc, other, delta >= FLAT)
    # 0.375 - 0.325 is exactly 50 um despite rounding down in binary64.
    test(line(.325, (0, 0), (2, 0)), line(.375, (1, -1), (1, 1)), True)
    length = math.sqrt(4*15*.2 - .2**2)
    lift = dict(kind='transition', z0=.025, z1=.225, radius_mm=15,
                start=(0, 0), end=(length, 0), direction=(1, 0))
    test(lift, line(.125, (length/2, -1), (length/2, 1)), False)
    test(lift, line(.275, (length, -1), (length, 1)), True)
    test(lift, dict(lift, z0=.225, z1=.025), False)
    test(lift, dict(lift, start=(0, .05001), end=(length, .05001)), True)
    test(lift, dict(lift, start=(0, .04999), end=(length, .04999)), False)
    print('PASS: continuous clearance self-tests')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('routes', nargs='?', type=Path)
    parser.add_argument('--out', type=Path, help='JSON report (default stdout)')
    parser.add_argument('--rules', type=Path, help='default sibling process_rules.json or frozen rules')
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    if not args.routes:
        parser.error('supply a routes_l3d.json path')
    sibling = args.routes.with_name('process_rules.json')
    rules = args.rules or (sibling if sibling.is_file() else RULES)
    raw, raw_rules = args.routes.read_bytes(), rules.read_bytes()
    spec = json.loads(raw_rules)
    require(spec['min_3d_clearance_mm'] == THREE_D and
            spec['same_layer_2d_clearance_mm'] == FLAT, 'unexpected rules')
    routes = json.loads(raw)['routes']
    require(sorted(r['route_id'] for r in routes) == list(range(1, 1025)), 'expected routes 1..1024')
    report = certify(routes)
    report.update(geometry_sha256=hashlib.sha256(raw).hexdigest(),
                  rules_sha256=hashlib.sha256(raw_rules).hexdigest())
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.out:
        require(args.out.resolve() not in {args.routes.resolve(), rules.resolve()}, 'input overwrite')
        args.out.write_text(text+'\n', encoding='utf-8')
        print(json.dumps({k: v for k, v in report.items() if k != 'problems'}))
    else:
        print(text)
    return int(not report['clearance_pass'])


if __name__ == '__main__':
    sys.exit(main())

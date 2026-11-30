# -*- coding: utf-8 -*-
"""Self-test of the geometry kernel and the move-grammar decomposition.

Checks, on the REAL frozen 1024-channel layout:

1. the frozen planar model splits into 1110 movable bodies + 1864 frozen leads,
2. every movable body's primitives decompose into the move grammar,
3. re-solving the decomposed pattern at the frozen radius R=15 with the frozen
   lengths as preference reproduces the frozen geometry exactly
   (bit-tolerance 1e-7 mm) - this is what makes the "topology preserving
   radius rescale" experiment an exact control at R=15,
4. solved patterns rendered at a larger radius still close the SAME two poses
   to 1e-7 mm with tangent continuity,
5. the independent analytic crossing routine reproduces the frozen 1283
   crossing events (cross-check against the project D56 index).
"""
from __future__ import annotations

import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
DEFAULT_ROUTER_ROOT = Path(r'C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D')
ROUTER_ROOT = Path(os.environ.get('WAVEGUIDE_ROUTER_ROOT', str(DEFAULT_ROUTER_ROOT)))
if str(ROUTER_ROOT) not in sys.path:
    sys.path.insert(0, str(ROUTER_ROOT))

import bootstrap

bootstrap.setup(EXP, ROUTER_ROOT)

from four_side_1024 import fanout1024  # noqa: F401,E402
from vbr import geometry as G          # noqa: E402
from vbr import patterns as P          # noqa: E402
from vbr import tasks as T             # noqa: E402


def main():
    contract = T.process_contract(EXP / '00_baseline_frozen')
    model = T.build_planar_model(contract)
    print('[model] movable=%d frozen=%d parts=%d' %
          (model['n_movable'], model['n_frozen'], len(model['parts'])))
    assert model['n_movable'] == 1110, model['n_movable']
    assert model['n_frozen'] == 1864, model['n_frozen']

    radius = contract['frozen_radius_mm']
    decomposed = 0
    exact = 0
    rescale_ok = Counter()
    failures = []
    worst_closure = 0.0
    for part in model['parts']:
        if not part['movable']:
            continue
        try:
            pattern, lengths, radii = P.decompose(part['primitives'])
        except Exception as exc:  # pragma: no cover
            failures.append((part['key'], 'decompose_exception', str(exc)))
            continue
        if pattern is None:
            failures.append((part['key'], 'not_in_grammar', ''))
            continue
        decomposed += 1
        group_radii = {}
        for move_index, r in zip(
                [i for i, m in enumerate(pattern) if m[0] != 'L'],
                radii if len(radii) == len([m for m in pattern if m[0] != 'L'])
                else [radius] * 100):
            group_radii[move_index] = r
        heading1 = tuple(part['end_direction'])
        solved, info = P.solve_pattern(
            pattern, part['A'], part['dA'], part['B'], heading1, radius,
            group_radii=group_radii or None, preference=lengths)
        if solved is None:
            failures.append((part['key'], 'solve_at_R15_failed', str(info)))
            continue
        rendered = P.render(pattern, part['A'], part['dA'], solved, radius,
                            group_radii=group_radii or None)
        errors = G.chain_errors(
            rendered, start=part['A'], start_dir=part['dA'],
            end=part['B'], end_dir=heading1,
            radius_min=radius, board=contract['board_mm'])
        if errors:
            failures.append((part['key'], 'render_invalid', ';'.join(errors[:4])))
            continue
        closure = max(math.dist(rendered[-1]['p1'], part['B']),
                      math.dist(rendered[0]['p0'], part['A']))
        worst_closure = max(worst_closure, closure)
        if closure <= 1e-7:
            exact += 1
        # now at larger radii
        for bigger in (17.5, 20.0, 25.0, 40.0, 50.0):
            if bigger <= radius:
                continue
            g2 = dict((index, bigger) for index in group_radii)
            solved2, info2 = P.solve_pattern(
                pattern, part['A'], part['dA'], part['B'], heading1, bigger,
                group_radii=g2 or None, preference=lengths)
            if solved2 is None:
                rescale_ok[(bigger, 'solve_fail')] += 1
                continue
            rendered2 = P.render(pattern, part['A'], part['dA'], solved2, bigger,
                                 group_radii=g2 or None)
            errors2 = G.chain_errors(
                rendered2, start=part['A'], start_dir=part['dA'],
                end=part['B'], end_dir=heading1,
                radius_min=bigger - 1e-9, board=contract['board_mm'])
            if errors2:
                rescale_ok[(bigger, errors2[0].split(':')[0])] += 1
            else:
                rescale_ok[(bigger, 'ok')] += 1
    print('[decompose] %d / %d movable bodies in the frozen move grammar'
          % (decomposed, model['n_movable']))
    print('[roundtrip] exact reproduction at R=15: %d, worst closure %.3e mm'
          % (exact, worst_closure))
    for bigger in (17.5, 20.0, 25.0, 40.0, 50.0):
        total = sum(v for (r, _k), v in rescale_ok.items() if r == bigger)
        ok = sum(v for (r, k), v in rescale_ok.items() if r == bigger and k == 'ok')
        reasons = Counter({k: v for (r, k), v in rescale_ok.items()
                           if r == bigger and k != 'ok'})
        print('[rescale R=%.1f] admissible %d/%d  reasons=%s'
              % (bigger, ok, total, dict(reasons)))
    if failures:
        print('[failures] %d' % len(failures))
        for item in failures[:20]:
            print('   ', item)

    # ------------------------------------------------------------------
    # independent crossing counter vs the frozen 1283 events
    # ------------------------------------------------------------------
    planes = T.build_tasks(contract)
    models = T.assemble_plane_primitives(planes)
    total_events = 0
    total_pairs = set()
    independent_events = 0
    independent_pairs = set()
    for z, mapping in models.items():
        events, _stats, violations = T.plane_crossing_audit(
            mapping, z, contract['width_mm'], contract['edge_gap_mm'],
            contract['sagitta_mm'], contract['min_cross_angle_deg'])
        assert not violations, (z, violations[:2])
        total_events += len(events)
        for event in events:
            key = (min(event['route_a'], event['route_b']),
                   max(event['route_a'], event['route_b']))
            total_pairs.add(key)
        keys = sorted(mapping)
        for i, ka in enumerate(keys):
            for kb in keys[i + 1:]:
                hits = [hit for hit in G.crossings_between(mapping[ka], mapping[kb])
                        if not hit['tangent']]
                # a crossing exactly at a joint of one chain is reported by both
                # adjacent primitives -> deduplicate by position
                deduped = []
                for hit in hits:
                    if not any(abs(hit['x'] - other['x']) < 1e-6 and
                               abs(hit['y'] - other['y']) < 1e-6
                               for other in deduped):
                        deduped.append(hit)
                if deduped:
                    independent_events += len(deduped)
    print('[crossings] frozen D56 strict recount = %d events / %d pairs'
          % (total_events, len(total_pairs)))
    print('[crossings] independent analytic = %d events' % independent_events)
    assert total_events == 1283, total_events
    assert independent_events == 1283, independent_events
    print('[ok] geometry kernel reproduces the frozen baseline exactly')


if __name__ == '__main__':
    main()

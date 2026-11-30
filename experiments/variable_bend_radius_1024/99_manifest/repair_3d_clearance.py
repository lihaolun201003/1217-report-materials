# -*- coding: utf-8 -*-
"""Repair the hard 3-D transition-vs-body clearance of a produced layout.

The equal-budget local search of E2/E4/E5 optimises the SAME-PLANE D56 rules
(including the crossing metric) but does not model the frozen engineering rule
that a planar body must keep >= 0.062 mm true-3-D distance to another route's
frozen layer transition.  The independent validator therefore rejected those
layouts with a handful of `clearance` violations.

This script repairs a candidate payload WITHOUT relaxing anything:

  1. rebuild the plane routers from the payload geometry,
  2. find every body that violates the frozen transition-clearance rule,
  3. rip those bodies up and re-route them with the SAME radius policy and the
     obstacle constraint active (so the repaired body is legal under BOTH the
     same-plane D56 rules and the true-3-D transition clearance),
  4. re-audit the resulting layout and write it back.

Usage:
  python 99_manifest/repair_3d_clearance.py --payload <routes_l3d.json> \
      --out <routes_l3d.json> [--policy v2 --radii 15,17.5,20,22.5,25,30,40,50]
"""
from __future__ import annotations

import argparse
import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402
from vbr import geometry as G  # noqa: E402
from vbr import router as R  # noqa: E402
from vbr import tasks as T  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]


def payload_bodies(contract, payload):
    """Extract ``{(z, key): primitives}`` of every movable planar body."""
    model = T.build_planar_model(contract)
    mobility = {(round(part['z_mm'], 9), part['key']): part['movable']
                for part in model['parts']}
    routed = OrderedDict()
    for route in payload['routes']:
        flat_index = 0
        for part in route['parts']:
            if part['kind'] != 'flat':
                continue
            key = int(route['route_id']) * 1000 + flat_index
            flat_index += 1
            if mobility.get((round(float(part['z_mm']), 9), key)):
                routed[(round(float(part['z_mm']), 9), key)] = \
                    [dict(prim) for prim in part['primitives']]
    return routed


def repair(payload_path, out_path, config, rounds=3, log=print):
    contract, planes = E.load_frozen(EXP)
    payload = bootstrap.read_json(payload_path)
    routed = payload_bodies(contract, payload)
    policy = E.make_policy(config)
    min_angle = config.get('min_cross_angle_deg')
    total_violations_before = 0
    total_repaired = 0
    total_failed = 0
    audit = None
    for round_index in range(rounds):
        routers = OrderedDict()
        violating = set()
        for z in sorted(planes):
            plane = dict(planes[z], tasks=[task for task in planes[z]['tasks']
                                           if task['key'] in
                                           set(key for (zz, key) in routed
                                               if abs(zz - z) < 1e-9)])
            router = R.PlaneRouter(plane, contract, policy,
                                   min_cross_angle_deg=min_angle,
                                   budget=int(config.get('budget', 80)),
                                   max_groups=3)
            for task in plane['tasks']:
                key = task['key']
                prims = routed.get((round(float(z), 9), key))
                if prims is None:
                    continue
                ok3d, _ = router.obstacles.check(prims, task['route_id'])
                if not ok3d:
                    violating.add((round(float(z), 9), key))
                    continue
                evaluation = router.check(prims, exclude=(key,))
                if not evaluation.valid:
                    violating.add((round(float(z), 9), key))
                    continue
                router._add(key, prims)
            routers[round(float(z), 9)] = router
        if round_index == 0:
            total_violations_before = len(violating)
        log('[repair] round %d: %d bodies violate the frozen 3D clearance / '
            'same-plane rules' % (round_index, len(violating)))
        if not violating:
            break
        repaired = 0
        failed = 0
        for z in sorted(routers):
            router = routers[z]
            keys = [key for (zz, key) in violating if abs(zz - z) < 1e-9]
            if not keys:
                continue
            for key in keys:
                routed.pop((z, key), None)
            for key in router.order(round_index):
                if key not in [task['key'] for task in router.tasks.values()]:
                    continue
                if key in router.placed:
                    continue
                record = router.try_place(router.tasks[key], choose='best',
                                          pool=int(config.get('pool', 14)))
                if record is None:
                    failed += 1
                    routed.pop((z, key), None)
                else:
                    routed[(z, key)] = record['primitives']
                    repaired += 1
        total_repaired += repaired
        total_failed += failed
        log('[repair] round %d: repaired %d, failed %d' % (
            round_index, repaired, failed))
        if repaired == 0:
            break
    final, changed = E.assemble_routes(contract, routed, label='repaired_3d')
    audit = E.audit_layout(contract, E._final_planar_primitives(
        T.build_planar_model(contract), routed), routed=routed)
    bootstrap.write_json(out_path, final)
    summary = dict(
        payload_in=str(payload_path), payload_out=str(out_path),
        violations_before=total_violations_before,
        repaired_bodies=total_repaired, failed_bodies=total_failed,
        remaining_body_parts=len(routed),
        crossings=audit['crossings'],
        crossing_pairs=audit['crossing_pairs'],
        min_crossing_angle_deg=audit['min_angle_deg'],
        audit_valid=audit['valid'],
        total_body_length_mm=audit['geometry']['total_body_length_mm'],
        policy=policy.describe())
    bootstrap.write_json(Path(out_path).with_suffix('.repair.json'), summary)
    log('[repair] %s -> crossings %d, remaining unrouted %d' % (
        Path(payload_path).parent.name, audit['crossings'], total_failed))
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--payload', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--policy', default='v2')
    parser.add_argument('--radii', default=','.join(str(r) for r in RADII))
    parser.add_argument('--radius-mm', type=float, default=15.0)
    parser.add_argument('--theta-min', type=float, default=None)
    parser.add_argument('--budget', type=int, default=80)
    parser.add_argument('--pool', type=int, default=14)
    args = parser.parse_args(argv)
    config = dict(policy=args.policy, radius_mm=args.radius_mm,
                  radii_mm=[float(v) for v in args.radii.split(',')],
                  min_cross_angle_deg=args.theta_min,
                  budget=args.budget, pool=args.pool)
    repair(Path(args.payload), Path(args.out), config)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

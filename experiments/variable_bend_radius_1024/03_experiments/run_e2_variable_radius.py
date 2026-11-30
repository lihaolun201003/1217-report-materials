# -*- coding: utf-8 -*-
"""E2 - variable bend-radius strategies under an equal evaluation budget.

All arms start from the FROZEN G4 baseline layout and run the same
equal-budget local search (same plane order rule, same candidate pool size, same
crossing-aware acceptance, same recorded evaluation counter); only the radius
policy changes:

  V0  fixed R15                     (control: no radius freedom)
  F20 / F25 / F30  fixed R20/R25/R30 (does a larger uniform radius pay off?)
  V1  big-radius-first fallback     (R = 50 -> ... -> 15)
  V2  multi-radius joint scoring    (all radii evaluated with the composite score)
  V3  per-route adaptive radius     (density / span driven)
  V4  per-segment adaptive radius   (different arcs of one body, tangent-safe)
  V5  continuous radius search      (coarse scan + local refinement)

Random seeds are PAIRED: every arm sees the same seed set and the same
deterministic ordering rule.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]
OUT = EXP / '03_experiments' / 'E2_variable_radius'


def build_jobs(args):
    seeds5 = list(range(args.seeds_key))
    seeds3 = list(range(args.seeds_other))
    base = dict(mode='best_effort', budget=args.budget, pool=args.pool,
                polish_rounds=args.rounds)
    jobs = [dict(id='E0_frozen_baseline', name='frozen G4 baseline',
                 config=dict(mode='frozen'), seed=0)]
    plan = [
        ('V0_fixed_R15', dict(policy='fixed', radius_mm=15.0,
                              radii_mm=[15.0]), seeds5),
        ('F20_fixed_R20', dict(policy='fixed', radius_mm=20.0,
                               radii_mm=[20.0]), seeds3),
        ('V1_big_first', dict(policy='v1', radii_mm=RADII), seeds3),
        ('V2_multi_radius', dict(policy='v2', radii_mm=RADII), seeds5),
        ('V3_per_route', dict(policy='v3', radii_mm=RADII), seeds3),
        ('V4_per_segment', dict(policy='v4', radii_mm=RADII), seeds5),
        ('V5_continuous', dict(policy='v5', radii_mm=RADII,
                               policy_options=dict(refine_steps=1,
                                                   step=2.5)), seeds3),
    ]
    for name, policy_config, seeds in plan:
        for seed in seeds:
            jobs.append(dict(id=f'{name}_s{seed}', name=f'{name} seed{seed}',
                             config=dict(base, **policy_config), seed=seed))
    return jobs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--budget', type=int, default=140)
    parser.add_argument('--pool', type=int, default=24)
    parser.add_argument('--rounds', type=int, default=2)
    parser.add_argument('--seeds-key', type=int, default=3,
                        help='paired seeds for the key control arms (min 3, '
                             'the pre-registered target is 5)')
    parser.add_argument('--seeds-other', type=int, default=2)
    parser.add_argument('--out', default=str(OUT))
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = build_jobs(args)
    print('[E2] %d jobs' % len(jobs), flush=True)
    results, wall = E.run_batch(EXP, jobs, workers=args.workers)
    rows = []
    for job in jobs:
        result = results[job['id']]
        row = E.summarize(result)
        row['arm'] = job['id'].rsplit('_s', 1)[0]
        rows.append(row)
        directory = out / job['id']
        directory.mkdir(parents=True, exist_ok=True)
        bootstrap.write_json(directory / 'layout_summary.json', dict(
            schema='vbr_e2_variable_radius_v1',
            job=job['id'], arm=row['arm'], seed=job['seed'],
            summary=row,
            plane_results=result['plane_results'],
            failures=result['failures'],
            audit_geometry=result['audit']['geometry'],
            audit_per_plane=result['audit']['per_plane'],
            audit_angle_thresholds=result['audit']['angle_thresholds'],
            policy=result['policy']))
        bootstrap.write_csv(directory / 'per_plane.csv',
                            result['audit']['per_plane'])
        per_route = result['audit'].get('per_route') or {}
        bootstrap.write_csv(directory / 'per_route.csv', [
            dict(route_id=int(rid), crossings=int(count))
            for rid, count in sorted(per_route.items(), key=lambda kv: int(kv[0]))])
        if result['routed_bodies'] == result['expected_bodies']:
            payload, changed = E.assemble_routes(
                E.load_frozen(EXP)[0], result['routed'],
                label=f'E2_{job["id"]}')
            bootstrap.write_json(directory / 'routes_l3d.json', payload)
            bootstrap.write_json(directory / 'assembly.json',
                                 dict(changed_routes=len(changed)))
        print('[%s] routed=%d failed=%d crossings=%d len=%.1f radii=%s' % (
            job['id'], row['routed_bodies'], row['failed_bodies'],
            row['crossings'], row['total_body_length_mm'],
            row['radii_mm']), flush=True)
    bootstrap.write_csv(out / 'E2_variable_radius_comparison.csv', rows)
    bootstrap.write_json(out / 'E2_variable_radius_comparison.json',
                         dict(rows=rows, wall_seconds=round(wall, 1),
                              budget=args.budget, pool=args.pool,
                              rounds=args.rounds, radii=RADII))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

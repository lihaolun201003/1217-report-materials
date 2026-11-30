# -*- coding: utf-8 -*-
"""E5 - minimum same-plane crossing angle constraint x radius strategy.

The frozen G4 baseline is only legal under the historical 5 deg construction
gate (its minimum crossing angle is 5.1538 deg, 304 crossings are below 45 deg).
A run with theta_min > 5 deg therefore starts by ripping up every route involved
in a sub-threshold crossing and re-routing it with the constrained D56 index;
routes that cannot be re-placed are reported as failures - a violating layout is
never relabelled as legal.

Arms:
  A. fixed R15
  B. variable radius (multi-radius joint scoring, V2)
Constraints: 5 deg (historical floor, "no extra constraint"), 15, 30, 45, 60 deg.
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
THETAS = [5.0, 15.0, 30.0, 45.0, 60.0]
OUT = EXP / '03_experiments' / 'E5_angle_constraint'


def build_jobs(args):
    seeds = list(range(args.seeds))
    base = dict(mode='angle_repair', budget=args.budget, pool=args.pool,
                polish_rounds=args.rounds)
    arms = {
        'A_fixed_R15': dict(policy='fixed', radius_mm=15.0, radii_mm=[15.0]),
        'B_variable': dict(policy='v2', radii_mm=RADII),
    }
    jobs = []
    for theta in THETAS:
        for arm, arm_config in arms.items():
            for seed in seeds:
                tag = 'theta%02d' % int(theta)
                jobs.append(dict(
                    id=f'{arm}_{tag}_s{seed}',
                    name=f'{arm} theta>={theta:g} deg seed{seed}',
                    config=dict(base, **arm_config,
                                min_cross_angle_deg=theta),
                    seed=seed))
    return jobs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--budget', type=int, default=160)
    parser.add_argument('--pool', type=int, default=32)
    parser.add_argument('--rounds', type=int, default=2)
    parser.add_argument('--seeds', type=int, default=2)
    parser.add_argument('--out', default=str(OUT))
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = build_jobs(args)
    print('[E5] %d jobs' % len(jobs), flush=True)
    results, wall = E.run_batch(EXP, jobs, workers=args.workers)
    rows = []
    for job in jobs:
        result = results[job['id']]
        row = E.summarize(result)
        row['theta_min_deg'] = job['config']['min_cross_angle_deg']
        row['arm'] = 'A_fixed_R15' if job['id'].startswith('A') else 'B_variable'
        row['constraint_satisfied'] = bool(
            result['failed'] == 0 and result['audit']['valid']
            and (result['audit']['min_angle_deg'] is None or
                 result['audit']['min_angle_deg'] >=
                 job['config']['min_cross_angle_deg'] - 1e-9))
        rows.append(row)
        directory = out / job['id']
        directory.mkdir(parents=True, exist_ok=True)
        bootstrap.write_json(directory / 'layout_summary.json', dict(
            schema='vbr_e5_angle_v1', job=job['id'], arm=row['arm'],
            theta_min_deg=row['theta_min_deg'], seed=job['seed'],
            summary=row, constraint_satisfied=row['constraint_satisfied'],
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
                E.load_frozen(EXP)[0], result['routed'], label=f'E5_{job["id"]}')
            bootstrap.write_json(directory / 'routes_l3d.json', payload)
        print('[%s] routed=%d failed=%d crossings=%d minangle=%s legal=%s' % (
            job['id'], row['routed_bodies'], row['failed_bodies'],
            row['crossings'], row['min_crossing_angle_deg'],
            row['constraint_satisfied']), flush=True)
    bootstrap.write_csv(out / 'E5_angle_comparison.csv', rows)
    bootstrap.write_json(out / 'E5_angle_comparison.json',
                         dict(rows=rows, wall_seconds=round(wall, 1),
                              thetas=THETAS, radii=RADII,
                              budget=args.budget, pool=args.pool))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

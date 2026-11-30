# -*- coding: utf-8 -*-
"""E4 - joint optimisation of the physical layer assignment and the bend radius.

Hard constraints (never relaxed): 20 physical heights, 50 um pitch, 1024
connections, port positions/directions, board, process rules, the 368 manual-U
routes, the 36 native multi-excursion routes and the 92 interface-direct routes.

Unfrozen: the body plane of the 528 single-body-plane routes (chord-crossing
conflict graph + simulated annealing, 5 paired seeds), and the bend-radius
policy of every movable planar body.

Arms
----
J0  original layer assignment, frozen R15 geometry (= the G4 baseline)
J1  original layer assignment, adaptive radius (V2)
J2  re-optimised layer assignment, fixed R15
J3  re-optimised layer assignment, adaptive radius (V2)
J4  re-optimised layer assignment, adaptive radius + per-segment mixed radii (V4)

Every arm that changes geometry runs the SAME equal-budget local search
protocol; J2/J3/J4 are initialised by re-solving the frozen body topology at
R=15 on the new landing poses, so they start from a comparable layout instead
of an empty board.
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
from vbr import layer_assign as L  # noqa: E402
from vbr import tasks as T  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]
OUT = EXP / '03_experiments' / 'E4_joint_layer_radius'


def write_assignment(contract, optimized, path):
    payload = {int(r['route_id']): r for r in contract['payload']['routes']}
    rows = []
    for route_id in sorted(payload):
        route = payload[route_id]
        frozen_layer = int(route['target_layer'])
        layer = int(optimized.get(route_id, frozen_layer))
        rows.append(dict(route_id=route_id, plane=route['plane'],
                         frozen_layer=frozen_layer, optimized_layer=layer,
                         changed=int(layer != frozen_layer),
                         manual_group=route.get('manual_group') or '',
                         n_transitions=int(route.get('n_transitions') or 0),
                         direct=int(bool(route.get('direct')))))
    bootstrap.write_csv(path, rows)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--seeds', type=int, default=5)
    parser.add_argument('--sa-iterations', type=int, default=60000)
    parser.add_argument('--budget', type=int, default=140)
    parser.add_argument('--pool', type=int, default=24)
    parser.add_argument('--rounds', type=int, default=2)
    parser.add_argument('--skip-sa', action='store_true')
    parser.add_argument('--out', default=str(OUT))
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    contract, planes0 = E.load_frozen(EXP)

    # ---------------------------------------------------------- layer SA
    sa_path = out / 'layer_assignment_sa.json'
    if args.skip_sa and sa_path.exists():
        sa = bootstrap.read_json(sa_path)
    else:
        print('[E4] building chord conflict graph ...', flush=True)
        instance = L.build_instance(contract)
        print('[E4] reassignable routes: %d, planes: %s' % (
            len(instance['indices']), instance['planes']), flush=True)
        sa = L.multi_seed(instance, seeds=tuple(range(args.seeds)),
                          iterations=args.sa_iterations,
                          log=lambda message: print(message, flush=True))
        sa['planes'] = instance['planes']
        sa['initial_chord_crossings'] = sa['best']['initial_chord_crossings']
        bootstrap.write_json(sa_path, sa)
    optimized = {int(k): int(v) for k, v in sa['best']['assignment'].items()}
    rows = write_assignment(contract, optimized, out / 'layer_assignment.csv')
    changed = sum(row['changed'] for row in rows)
    print('[E4] layer assignment: %d routes moved, chord crossings %d -> %d' % (
        changed, sa['initial_chord_crossings'],
        sa['best']['chord_crossings']), flush=True)

    # -------------------------------------------------- planes for J2/J3/J4
    planes_opt, moved = T.build_tasks_for_assignment(contract, optimized)
    planes_path = out / 'planes_optimized.json'
    T.save_planes(planes_opt, planes_path)
    bootstrap.write_json(out / 'planes_optimized_summary.json', dict(
        moved_bodies=moved,
        planes={str(z): dict(tasks=len(planes_opt[z]['tasks']),
                             frozen=len(planes_opt[z]['frozen']))
                for z in planes_opt}))

    seeds = list(range(args.seeds))
    base = dict(budget=args.budget, pool=args.pool, polish_rounds=args.rounds)
    # ------------------------------------------------------------ batch 1
    jobs1 = [dict(id='J0_original_fixedR15', name='J0 original assignment + frozen R15',
                  config=dict(mode='frozen'), seed=0)]
    for seed in seeds:
        jobs1.append(dict(
            id=f'J1_original_adaptive_s{seed}',
            name=f'J1 original assignment + adaptive radius seed{seed}',
            config=dict(base, mode='best_effort', policy='v2', radii_mm=RADII),
            seed=seed))
    print('[E4] batch 1: %d jobs' % len(jobs1), flush=True)
    results1, wall1 = E.run_batch(EXP, jobs1, workers=args.workers)

    # ------------------------------------------------------------ batch 2
    jobs2 = []
    for seed in seeds:
        jobs2.append(dict(
            id=f'J2_joint_fixedR15_s{seed}',
            name=f'J2 optimised assignment + fixed R15 seed{seed}',
            config=dict(base, mode='init_router', policy='fixed',
                        radius_mm=15.0, radii_mm=[15.0]), seed=seed))
        jobs2.append(dict(
            id=f'J3_joint_adaptive_s{seed}',
            name=f'J3 optimised assignment + adaptive radius seed{seed}',
            config=dict(base, mode='init_router', policy='v2',
                        radii_mm=RADII), seed=seed))
        jobs2.append(dict(
            id=f'J4_joint_adaptive_segment_s{seed}',
            name=f'J4 optimised assignment + adaptive + per-segment seed{seed}',
            config=dict(base, mode='init_router', policy='v4',
                        radii_mm=RADII), seed=seed))
    print('[E4] batch 2: %d jobs' % len(jobs2), flush=True)
    results2, wall2 = E.run_batch(EXP, jobs2, workers=args.workers,
                                  planes_path=str(planes_path))
    results = dict(results1)
    results.update(results2)

    # ------------------------------------------------------------- report
    arm_of = {'J0': 'J0_original_fixedR15', 'J1': 'J1_original_adaptive',
              'J2': 'J2_joint_fixedR15', 'J3': 'J3_joint_adaptive',
              'J4': 'J4_joint_adaptive_segment'}
    rows_out = []
    for job in jobs1 + jobs2:
        result = results[job['id']]
        row = E.summarize(result)
        row['arm'] = job['id'].split('_')[0]
        rows_out.append(row)
        directory = out / job['id']
        directory.mkdir(parents=True, exist_ok=True)
        bootstrap.write_json(directory / 'layout_summary.json', dict(
            schema='vbr_e4_joint_v1', job=job['id'], arm=row['arm'],
            seed=job['seed'], summary=row,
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
            payload, n_changed = E.assemble_routes_for_assignment(
                contract, result['routed'], optimized,
                label=f'E4_{job["id"]}')
            bootstrap.write_json(directory / 'routes_l3d.json', payload)
            bootstrap.write_json(directory / 'assembly.json',
                                 dict(changed_routes=len(n_changed)))
        print('[%s] routed=%d failed=%d crossings=%d len=%.1f' % (
            job['id'], row['routed_bodies'], row['failed_bodies'],
            row['crossings'], row['total_body_length_mm']), flush=True)
    bootstrap.write_csv(out / 'E4_joint_comparison.csv', rows_out)
    bootstrap.write_json(out / 'E4_joint_comparison.json', dict(
        rows=rows_out, arms=arm_of,
        wall_seconds=dict(batch1=round(wall1, 1), batch2=round(wall2, 1)),
        layer_assignment=dict(
            reassignable_routes=len(sa['best']['assignment']),
            moved_routes=changed,
            chord_crossings_initial=sa['initial_chord_crossings'],
            chord_crossings_optimized=sa['best']['chord_crossings'],
            sa_seeds=[run['seed'] for run in sa['runs']],
            sa_costs=[run['chord_crossings'] for run in sa['runs']]),
        seeds=seeds, radii=RADII, budget=args.budget, pool=args.pool))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

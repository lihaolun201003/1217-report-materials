# -*- coding: utf-8 -*-
"""E1 - fixed bend-radius sweep on the frozen 1024-channel topology.

Protocol (pre-registered, see SPEC.md)
-------------------------------------
* frozen: all 1024 connections, port positions + directions, 150x150x1 mm board,
  20 physical heights / 50 um layer pitch, layer assignment, fanout + layer
  transitions (Z structure untouched), interface leads, process rules;
* changed: the arc radius of every movable planar body only;
* R in {15, 17.5, 20, 22.5, 25, 30, 40, 50} mm;
* every body first keeps its frozen topology re-solved at R ("pure radius
  scaling"); bodies whose rescaled geometry becomes geometrically infeasible or
  illegal are re-routed AT THE SAME R.  If that also fails the body is reported
  as FAILED - there is no automatic fallback to 15 mm.

Because a failed body has no geometry at all, the crossing count of a partial
layout is NOT directly comparable to the 1283 baseline count.  For every R the
driver therefore also reports the **matched-subset** comparison: the crossings
of the SAME routed subset measured on the frozen R=15 baseline.  That is the
controlled radius-only contrast.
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
OUT = EXP / '03_experiments' / 'E1_fixed_radius'


def matched_subset(result, reference_events, routed_routes):
    """Crossings of one layout restricted to a route subset, vs the baseline."""
    subset = set(routed_routes)
    own = [event for event in result['audit']['events']
           if event['route_a'] in subset and event['route_b'] in subset]
    base = [event for event in reference_events
            if event['route_a'] in subset and event['route_b'] in subset]
    angles_own = [event['angle_deg'] for event in own]
    return dict(
        routes_in_subset=len(subset),
        crossings_this_layout=len(own),
        crossings_same_subset_baseline=len(base),
        delta_vs_baseline=len(own) - len(base),
        min_angle_deg=(min(angles_own) if angles_own else None),
        n_lt_45=sum(1 for a in angles_own if a < 45.0),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--radii', default=','.join(str(r) for r in RADII))
    parser.add_argument('--budget', type=int, default=160)
    parser.add_argument('--pool', type=int, default=48)
    parser.add_argument('--out', default=str(OUT))
    args = parser.parse_args(argv)
    radii = [float(v) for v in args.radii.split(',') if v.strip()]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    jobs = [dict(id='E0_frozen', name='frozen baseline',
                 config=dict(mode='frozen'), seed=0)]
    for radius in radii:
        tag = ('R%05.1f' % radius).replace('.', 'p')
        jobs.append(dict(
            id=tag, name=f'R{radius:g}',
            config=dict(mode='rescale', radius_mm=radius, repair=True,
                        budget=args.budget, pool=args.pool,
                        score_weights=None)))
    results, wall = E.run_batch(EXP, jobs, workers=args.workers)
    reference_events = results['E0_frozen']['audit']['events']
    rows = []
    for job in jobs[1:]:
        radius = job['config']['radius_mm']
        result = results[job['id']]
        row = E.summarize(result)
        routed_routes = set(int(key) // 1000 for (_z, key) in result['routed'])
        matched = matched_subset(result, reference_events, routed_routes)
        row.update(dict(
            matched_routes=matched['routes_in_subset'],
            matched_crossings=matched['crossings_this_layout'],
            matched_crossings_baseline=matched['crossings_same_subset_baseline'],
            matched_delta=matched['delta_vs_baseline'],
            matched_n_lt_45=matched['n_lt_45']))
        rows.append(row)
        directory = out / job['id']
        directory.mkdir(parents=True, exist_ok=True)
        rescale = [dict(z_mm=plane['z_mm'], **(plane.get('rescale') or {}))
                   for plane in result['plane_results']]
        bootstrap.write_json(directory / 'layout_summary.json', dict(
            schema='vbr_e1_fixed_radius_v1',
            radius_mm=radius,
            summary=row,
            matched_subset=matched,
            plane_results=result['plane_results'],
            rescale=rescale,
            failures=result['failures'],
            audit_geometry=result['audit']['geometry'],
            audit_per_plane=result['audit']['per_plane'],
            audit_angle_thresholds=result['audit']['angle_thresholds'],
            policy=result['policy']))
        bootstrap.write_csv(directory / 'failed_bodies.csv',
                            result['failures'] or [dict(note='none')])
        bootstrap.write_csv(directory / 'per_plane.csv',
                            result['audit']['per_plane'])
        per_route = result['audit'].get('per_route') or {}
        bootstrap.write_csv(directory / 'per_route.csv', [
            dict(route_id=int(rid), crossings=int(count))
            for rid, count in sorted(per_route.items(), key=lambda kv: int(kv[0]))])
        if result['routed_bodies'] == result['expected_bodies']:
            payload, changed = E.assemble_routes(
                E.load_frozen(EXP)[0], result['routed'],
                label=f'E1_fixed_radius_R{radius:g}')
            bootstrap.write_json(directory / 'routes_l3d.json', payload)
            bootstrap.write_json(directory / 'assembly.json',
                                 dict(changed_routes=len(changed)))
        print('[%s] routed=%d failed=%d crossings=%d matched=%d/%d (base %d) '
              'len=%.1f' % (
                  job['name'], row['routed_bodies'], row['failed_bodies'],
                  row['crossings'], row['matched_crossings'],
                  row['matched_routes'], row['matched_crossings_baseline'],
                  row['total_body_length_mm']), flush=True)
    bootstrap.write_csv(out / 'E1_fixed_radius_comparison.csv', rows)
    bootstrap.write_json(out / 'E1_fixed_radius_comparison.json',
                         dict(rows=rows, wall_seconds=round(wall, 1),
                              radii=radii, budget=args.budget, pool=args.pool,
                              baseline=dict(
                                  crossings=1283, crossing_pairs=1221,
                                  routes=1024, movable_bodies=1110)))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

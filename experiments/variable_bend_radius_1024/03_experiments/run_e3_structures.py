# -*- coding: utf-8 -*-
"""E3 - geometry structure families G0-G5: feasibility, routing and replacement.

Part A (analytic, exact geometry only)
--------------------------------------
For every movable planar body and every radius in the sweep, ask which structure
class admits an EXACT pose-closing chain:

  G0  double 90 deg arcs        (classic R15 S-bend: two separate quarter arcs)
  G1  combination arcs          (the frozen short-S two-arc pair, "combo arc")
  G2  single-arc structure      (exactly one arc + straights)
  G3  double-arc structure
  G4  multi-arc structure       (>= 3 arcs)
  G5  mixed / adaptive          (union, no restriction)

This is a pure geometric statement (the chain must close both end poses with
tangent continuity inside the board, min radius respected, no self
intersection); it needs no routing.  It answers "can a single circular arc
connect two arbitrary oriented endpoints?" with the exact linear-algebra
criterion of ``vbr.patterns.solve_pattern``:

  m straight lengths  vs  2 position equations (+ heading fixed by the arcs)
  -> m=0 or m=1 is generically infeasible (over-determined), m>=2 is solvable.

Part B (routing)
----------------
Equal-budget greedy+local-search routing restricted to each structure class at
R = 15 / 20 / 25 mm, so the crossing/length/failure cost of forcing a structure
is measured.  Part C reports how many of the original combination-arc bodies can
be replaced by a simpler single-arc or double-90 structure at a larger radius.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter, OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402
from vbr import geometry as G  # noqa: E402
from vbr import patterns as P  # noqa: E402
from vbr import router as R  # noqa: E402
from vbr import tasks as T  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]
STRUCTURES = OrderedDict([
    ('G0', ('double_90', 'two fixed/any-radius quarter arcs (classic S-bend)')),
    ('G1', ('combo_arc', 'frozen combination arc: two-arc short-S pair')),
    ('G2', ('single_arc', 'exactly one circular arc between two straights')),
    ('G3', ('double_arc', 'exactly two arcs')),
    ('G4', ('multi_arc', 'three or more arcs')),
    ('G5', ('all', 'mixed / adaptive (union of all structures)')),
])
OUT = EXP / '03_experiments' / 'E3_structures'


# ---------------------------------------------------------------------------
# Part A: exact geometric feasibility per structure class
# ---------------------------------------------------------------------------
def feasibility_stream(contract, plane, task, structure_filter, radius,
                       budget=48):
    """True iff some exactly-closing chain of the given class exists."""
    policy = R.FixedRadiusPolicy(radius)
    plane_router = R.PlaneRouter(
        dict(z_mm=plane['z_mm'], tasks=[task], frozen=[]), contract, policy,
        budget=budget, max_groups=3, structure_filter=structure_filter,
        min_radius_mm=radius)
    for candidate in plane_router.candidates(task):
        if not candidate['meta'].get('render_errors'):
            return True, candidate['meta'].get('structure')
    return False, None


def part_a(contract, planes, radii, out, log=None):
    rows = []
    classes = [(tag, spec[0]) for tag, spec in STRUCTURES.items()]
    started = time.time()
    for radius in radii:
        with_arcs_replaced = Counter()
        for z in sorted(planes):
            plane = planes[z]
            for task in plane['tasks']:
                record = dict(key=task['key'], route_id=task['route_id'],
                              z_mm=z, radius_mm=radius,
                              frozen_structure=('combo_arc'
                                                if any(move[0] in ('S', 'X')
                                                       for move in
                                                       (task.get('frozen_pattern')
                                                        or []))
                                                else 'other'))
                for tag, structure_filter in classes:
                    feasible, found = feasibility_stream(
                        contract, plane, task, structure_filter, radius)
                    record[tag] = bool(feasible)
                    record[tag + '_structure'] = found
                rows.append(record)
                if record['frozen_structure'] == 'combo_arc':
                    replaced = record['G2'] or record['G0']
                    if replaced:
                        with_arcs_replaced[int(radius)] += 1
        log_message = (f'[E3-A] R={radius:g}: '
                       f'{len(rows)} body-radii evaluated, combo-arc bodies '
                       f'replaceable by simpler geometry: '
                       f'{with_arcs_replaced.get(int(radius), 0)} '
                       f'({time.time() - started:.0f}s)')
        if log:
            log(log_message)
        else:
            print(log_message, flush=True)
        bootstrap.write_csv(out / 'structure_feasibility.csv', rows)
    summary = OrderedDict()
    for radius in radii:
        subset = [row for row in rows if abs(row['radius_mm'] - radius) < 1e-9]
        counts = OrderedDict()
        for tag, _spec in STRUCTURES.items():
            counts[tag] = sum(1 for row in subset if row[tag])
        counts['total_bodies'] = len(subset)
        combo_rows = [row for row in subset
                      if row['frozen_structure'] == 'combo_arc']
        counts['combo_arc_bodies'] = len(combo_rows)
        counts['combo_replaceable_by_single_arc'] = sum(
            1 for row in combo_rows if row['G2'])
        counts['combo_replaceable_by_double_90'] = sum(
            1 for row in combo_rows if row['G0'])
        counts['combo_replaceable_by_simpler'] = sum(
            1 for row in combo_rows if row['G2'] or row['G0'])
        summary[str(radius)] = dict(counts)
    bootstrap.write_json(out / 'structure_feasibility_summary.json', dict(
        schema='vbr_e3_part_a_v1', radii=radii,
        structures={tag: spec[1] for tag, spec in STRUCTURES.items()},
        summary=summary, seconds=round(time.time() - started, 1)))
    return summary


# ---------------------------------------------------------------------------
# Part B: routing with a forced structure class
# ---------------------------------------------------------------------------
def part_b(contract, planes, radii, out, workers, budget, pool, rounds,
           log=None):
    jobs = [dict(id='E0_frozen', name='frozen baseline',
                 config=dict(mode='frozen'), seed=0)]
    for tag, (structure_filter, _desc) in STRUCTURES.items():
        for radius in radii:
            jobs.append(dict(
                id=f'{tag}_R{radius:g}',
                name=f'{tag} R{radius:g}',
                config=dict(mode='router', policy='fixed', radius_mm=radius,
                            radii_mm=[radius], budget=budget, pool=pool,
                            polish_rounds=rounds,
                            structure_filter=structure_filter),
                seed=0))
    results, wall = E.run_batch(EXP, jobs, workers=workers)
    rows = []
    for job in jobs[1:]:
        result = results[job['id']]
        row = E.summarize(result)
        tag = job['id'].split('_R')[0]
        row['structure'] = tag
        row['structure_description'] = STRUCTURES[tag][1]
        rows.append(row)
        directory = out / job['id']
        directory.mkdir(parents=True, exist_ok=True)
        bootstrap.write_json(directory / 'layout_summary.json', dict(
            schema='vbr_e3_part_b_v1', job=job['id'], summary=row,
            plane_results=result['plane_results'],
            failures=result['failures'],
            audit_geometry=result['audit']['geometry'],
            audit_per_plane=result['audit']['per_plane'],
            policy=result['policy']))
        bootstrap.write_csv(directory / 'per_plane.csv',
                            result['audit']['per_plane'])
        if log:
            log(f'[{job["id"]}] routed={row["routed_bodies"]}/'
                f'{row["expected_bodies"]} crossings={row["crossings"]} '
                f'len={row["total_body_length_mm"]:.1f}')
        else:
            print(f'[{job["id"]}] routed={row["routed_bodies"]}/'
                  f'{row["expected_bodies"]} crossings={row["crossings"]}',
                  flush=True)
    bootstrap.write_csv(out / 'E3_structure_routing_comparison.csv', rows)
    bootstrap.write_json(out / 'E3_structure_routing_comparison.json',
                         dict(rows=rows, wall_seconds=round(wall, 1)))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--budget', type=int, default=120)
    parser.add_argument('--pool', type=int, default=24)
    parser.add_argument('--rounds', type=int, default=2)
    parser.add_argument('--part-a-radii', default='15,20,25,30,40,50')
    parser.add_argument('--part-b-radii', default='15,20,25')
    parser.add_argument('--skip-a', action='store_true')
    parser.add_argument('--skip-b', action='store_true')
    parser.add_argument('--out', default=str(OUT))
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    contract, planes = E.load_frozen(EXP)
    if not args.skip_a:
        part_a(contract, planes,
               [float(v) for v in args.part_a_radii.split(',')], out)
    if not args.skip_b:
        part_b(contract, planes,
               [float(v) for v in args.part_b_radii.split(',')], out,
               args.workers, args.budget, args.pool, args.rounds)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

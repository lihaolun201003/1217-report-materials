# -*- coding: utf-8 -*-
"""Matched-subset analysis for every partial layout (E4 joint arms, E5 angle arms).

A layout with failed bodies has no geometry for them, so its raw crossing count
is NOT comparable to the 1283 baseline.  This script computes, for every arm,
the crossings of the SAME routed route subset measured on the frozen R15
baseline, which is the only controlled comparison.

The layout's own crossing count IS already the count over the routed subset
(failed bodies contribute no geometry), and the baseline count is obtained by
filtering the frozen crossing events to the same route set.

Outputs
-------
  03_experiments/E4_joint_layer_radius/matched_subset.json
  03_experiments/E5_angle_constraint/matched_subset.json
"""
from __future__ import annotations

import sys
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

TARGETS = {
    'E4_joint_layer_radius': EXP / '03_experiments' / 'E4_joint_layer_radius',
    'E5_angle_constraint': EXP / '03_experiments' / 'E5_angle_constraint',
}


def analyze(name, directory, baseline_events):
    all_routes = set(range(1, 1025))
    rows = []
    for summary_path in sorted(directory.glob('*/layout_summary.json')):
        summary = bootstrap.read_json(summary_path)
        failed_ids = set()
        for record in summary.get('failures') or []:
            route_id = record.get('route_id')
            if route_id is not None:
                failed_ids.add(int(route_id))
        routed_routes = all_routes - failed_ids
        repaired = bootstrap.read_json(summary_path.parent /
                                      'repaired_summary.json') \
            if (summary_path.parent / 'repaired_summary.json').exists() else None
        own = int((repaired or {}).get('crossings',
                                       summary['summary']['crossings']))
        own = int(summary['summary']['crossings']) if repaired is None else own
        baseline_matched = sum(
            1 for event in baseline_events
            if int(event['route_a']) in routed_routes
            and int(event['route_b']) in routed_routes)
        rows.append(dict(
            job=summary.get('job') or summary_path.parent.name,
            arm=(summary.get('arm') or
                 (summary.get('job') or '').split('_')[0]),
            theta_min_deg=summary.get('theta_min_deg'),
            seed=summary.get('seed'),
            routed_bodies=summary['summary']['routed_bodies'],
            failed_routes=len(failed_ids),
            routed_routes=len(routed_routes),
            crossings=own,
            matched_baseline_crossings=baseline_matched,
            matched_delta=own - baseline_matched,
            matched_ratio=(round(own / baseline_matched, 6)
                           if baseline_matched else None),
            min_angle_deg=summary['summary'].get('min_crossing_angle_deg'),
            total_body_length_mm=summary['summary']['total_body_length_mm'],
            complete_layout=(len(failed_ids) == 0),
            length_matched_baseline_mm=None,
        ))
    payload = dict(schema='vbr_matched_subset_v1', experiment=name,
                   rows=rows,
                   note='crossings are measured on the routed route subset; '
                        'matched_baseline_crossings is the frozen R15 baseline '
                        'restricted to the same route subset')
    bootstrap.write_json(directory / 'matched_subset.json', payload)
    print('[matched] %s: %d arms' % (name, len(rows)))
    for row in rows:
        print('  %-30s theta=%-4s routes=%4d failed=%3d own=%5d base=%5d '
              'delta=%+6d minang=%s' % (
                  row['job'], row['theta_min_deg'], row['routed_routes'],
                  row['failed_routes'], row['crossings'],
                  row['matched_baseline_crossings'], row['matched_delta'],
                  row['min_angle_deg'] and round(row['min_angle_deg'], 3)))
    return rows


def main():
    inventory = bootstrap.read_json(EXP / '01_audit' / 'inventory.json')
    baseline_events = inventory['crossings']['events']
    for name, directory in TARGETS.items():
        if not directory.exists():
            continue
        analyze(name, directory, baseline_events)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

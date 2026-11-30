# -*- coding: utf-8 -*-
"""Restore the E5 comparison table (theta-aware repair mapping).

The first annotation pass matched repaired records by ``(experiment, arm, seed)``
which is ambiguous for E5 because every theta arm shares the same two arm names
and seeds; the theta=5 repaired values were therefore copied onto the theta>=15
rows.  This script rebuilds the E5 table with a THETA-AWARE key:

    original search values  <- matched_subset.json (job-keyed)
    repaired values         <- repaired_summary.json of the matching job dir

Rows whose layout was never repaired (the incomplete theta>=15 arms) keep their
original search values.
"""
from __future__ import annotations

import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

E5 = EXP / '03_experiments' / 'E5_angle_constraint'
CSV = E5 / 'E5_angle_comparison.csv'


def main():
    rows = bootstrap.read_csv(CSV)
    matched = {(item.get('arm'), round(float(item.get('theta_min_deg') or 0), 6),
                int(item.get('seed') or 0)): item
               for item in (bootstrap.read_json(E5 / 'matched_subset.json')
                            .get('rows') or [])}
    jobs = {}
    for summary_path in sorted(E5.glob('*/layout_summary.json')):
        summary = bootstrap.read_json(summary_path)
        key = (summary.get('arm'),
               round(float(summary.get('theta_min_deg') or 0), 6),
               int(summary.get('seed') or 0))
        repaired = summary_path.parent / 'repaired_summary.json'
        jobs[key] = (summary_path.parent, repaired if repaired.exists() else None)
    updated = []
    fixed = 0
    for row in rows:
        record = OrderedDict(row)
        arm = record.get('arm')
        theta = round(float(record.get('theta_min_deg') or 0), 6)
        seed = int(float(record.get('seed') or 0))
        key = (arm, theta, seed)
        base = matched.get(key) or {}
        if base:
            record['crossings'] = base.get('crossings')
            record['min_crossing_angle_deg'] = base.get('min_angle_deg')
            record['total_body_length_mm'] = base.get('total_body_length_mm')
            record['crossings_search_pre_repair'] = base.get('crossings')
        directory, repaired_path = jobs.get(key, (None, None))
        if repaired_path is not None:
            repaired = bootstrap.read_json(repaired_path)
            record['crossings_search_pre_repair'] = base.get('crossings')
            record['crossings'] = repaired.get('crossings')
            record['min_crossing_angle_deg'] = repaired.get(
                'min_crossing_angle_deg')
            record['total_body_length_mm'] = repaired.get(
                'total_body_length_mm')
            record['bodies_repaired'] = repaired.get('repaired_bodies')
            record['crossings_3d_repaired'] = repaired.get('crossings')
            record['min_angle_3d_repaired'] = repaired.get(
                'min_crossing_angle_deg')
            record['length_3d_repaired'] = repaired.get(
                'total_body_length_mm')
            fixed += 1
        else:
            record['bodies_repaired'] = 0
        updated.append(record)
    fieldnames = []
    for record in updated:
        for key in record:
            if key not in fieldnames:
                fieldnames.append(key)
    bootstrap.write_csv(CSV, updated, fieldnames)
    print('[fix-e5] %d rows, %d rows carry repaired 3-D-legal values' % (
        len(updated), fixed), flush=True)
    for record in updated:
        print('  %-14s theta=%-4s seed=%s crossings=%s (search %s) minang=%s' % (
            record['arm'], record['theta_min_deg'], record['seed'],
            record['crossings'],
            record.get('crossings_search_pre_repair'),
            record.get('min_crossing_angle_deg')))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

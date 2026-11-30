# -*- coding: utf-8 -*-
"""Annotate the experiment comparison tables with the 3-D-legal repaired results.

Every produced layout was re-established under the frozen true-3-D
transition-vs-body clearance by ``99_manifest/batch_repair.py``.  This script

  * builds ``repair_3d.json`` (per-arm before/after record),
  * adds the columns ``crossings_3d_repaired``, ``min_angle_3d_repaired``,
    ``length_3d_repaired`` and ``bodies_repaired`` to the per-experiment
    comparison CSVs, so the authoritative legal number sits next to the raw
    search number.
"""
from __future__ import annotations

import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

EXPERIMENTS = OrderedDict([
    ('E2', (EXP / '03_experiments' / 'E2_variable_radius',
            EXP / '03_experiments' / 'E2_variable_radius' /
            'E2_variable_radius_comparison.csv')),
    ('E4', (EXP / '03_experiments' / 'E4_joint_layer_radius',
            EXP / '03_experiments' / 'E4_joint_layer_radius' /
            'E4_joint_comparison.csv')),
    ('E5', (EXP / '03_experiments' / 'E5_angle_constraint',
            EXP / '03_experiments' / 'E5_angle_constraint' /
            'E5_angle_comparison.csv')),
])


def main():
    records = []
    mapping = {}
    for name, (directory, _csv) in EXPERIMENTS.items():
        for summary_path in sorted(directory.glob('*/layout_summary.json')):
            summary = bootstrap.read_json(summary_path)
            repaired_path = summary_path.parent / 'repaired_summary.json'
            if not repaired_path.exists():
                continue
            repaired = bootstrap.read_json(repaired_path)
            job = summary.get('job') or summary_path.parent.name
            key = (name, summary.get('arm'), summary.get('seed'))
            mapping[key] = repaired
            records.append(dict(
                experiment=name, job=job,
                arm=summary.get('arm'), seed=summary.get('seed'),
                theta_min_deg=summary.get('theta_min_deg'),
                crossings_search=summary['summary'].get('crossings'),
                crossings_3d_repaired=repaired.get('crossings'),
                violations_before=repaired.get('violations_before'),
                bodies_repaired=repaired.get('repaired_bodies'),
                bodies_still_unrouted=repaired.get('failed_bodies'),
                min_angle_3d_repaired=repaired.get('min_crossing_angle_deg'),
                length_3d_repaired=repaired.get('total_body_length_mm'),
                policy=repaired.get('policy')))
    bootstrap.write_json(EXP / 'repair_3d.json',
                         dict(schema='vbr_repair_3d_v1',
                              note='Layouts are repaired ONLY to restore the '
                                   'frozen true-3-D transition-vs-body '
                                   'clearance; no same-plane rule and no '
                                   'crossing-angle rule is relaxed.',
                              records=records))
    for name, (directory, comparison_csv) in EXPERIMENTS.items():
        rows = bootstrap.read_csv(comparison_csv) if comparison_csv.exists() \
            else []
        if not rows:
            continue
        updated = []
        for row in rows:
            arm = row.get('arm')
            seed = row.get('seed')
            if seed in (None, ''):
                seed = 0
            try:
                seed = int(float(seed))
            except (TypeError, ValueError):
                seed = 0
            repaired = mapping.get((name, arm, seed))
            record = OrderedDict(row)
            record["crossings_search_pre_repair"] = row.get("crossings")
            if repaired is None:
                # mode='frozen' / J0 rows have no repair record because they are
                # already the frozen baseline
                record['crossings_3d_repaired'] = row.get('crossings')
                record['min_angle_3d_repaired'] = row.get(
                    'min_crossing_angle_deg')
                record['length_3d_repaired'] = row.get('total_body_length_mm')
                record['bodies_repaired'] = 0
            else:
                record['crossings_3d_repaired'] = repaired.get('crossings')
                record['min_angle_3d_repaired'] = repaired.get(
                    'min_crossing_angle_deg')
                record['length_3d_repaired'] = repaired.get(
                    'total_body_length_mm')
                record['bodies_repaired'] = repaired.get('repaired_bodies')
            updated.append(record)
        fieldnames = []
        for record in updated:
            for key in record:
                if key not in fieldnames:
                    fieldnames.append(key)
        bootstrap.write_csv(comparison_csv, updated, fieldnames)
        print('[annotate] %s: %d rows' % (name, len(updated)), flush=True)
    print('[annotate] repair_3d.json: %d records' % len(records), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

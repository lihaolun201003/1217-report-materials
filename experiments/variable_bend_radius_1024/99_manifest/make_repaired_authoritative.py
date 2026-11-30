# -*- coding: utf-8 -*-
"""Make the repaired 3-D-legal values the AUTHORITATIVE ones in every table.

``annotate_repaired.py`` first recorded the repaired numbers in extra columns.
This script moves them into the primary columns (and keeps the raw search values
in ``*_search_pre_repair``) so every figure and the report read the legal values
by default.  A layout is only reported as "legal" if it passed the frozen 3-D
transition clearance; the 26 repaired layouts are the only ones presented.
"""
from __future__ import annotations

import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

FILES = [
    EXP / '03_experiments' / 'E2_variable_radius' /
    'E2_variable_radius_comparison.csv',
    EXP / '03_experiments' / 'E4_joint_layer_radius' /
    'E4_joint_comparison.csv',
    EXP / '03_experiments' / 'E5_angle_constraint' / 'E5_angle_comparison.csv',
]


def main():
    for path in FILES:
        if not path.exists():
            continue
        rows = bootstrap.read_csv(path)
        updated = []
        for row in rows:
            record = OrderedDict(row)
            repaired = record.get('crossings_3d_repaired')
            if repaired not in (None, ''):
                record['crossings_search_pre_repair'] = record.get('crossings')
                record['crossings'] = repaired
                if record.get('min_angle_3d_repaired') not in (None, ''):
                    record['min_crossing_angle_deg'] = \
                        record['min_angle_3d_repaired']
                if record.get('length_3d_repaired') not in (None, ''):
                    record['total_body_length_mm'] = \
                        record['length_3d_repaired']
            updated.append(record)
        fieldnames = []
        for record in updated:
            for key in record:
                if key not in fieldnames:
                    fieldnames.append(key)
        bootstrap.write_csv(path, updated, fieldnames)
        print('[authoritative] %s: %d rows' % (path.parent.name, len(updated)),
              flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

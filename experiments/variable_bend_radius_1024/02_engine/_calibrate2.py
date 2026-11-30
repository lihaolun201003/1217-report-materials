# -*- coding: utf-8 -*-
"""Calibration of the parallel batch driver and the equal-budget local search."""
from __future__ import annotations

import sys
import time
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap
bootstrap.setup()

from vbr import experiment as E  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]


def main():
    jobs = [
        dict(id='frozen', name='frozen baseline', config=dict(mode='frozen')),
        dict(id='rescale15', name='rescale R15',
             config=dict(mode='rescale', radius_mm=15.0)),
        dict(id='v0_r15', name='V0 fixed R15 local search',
             config=dict(mode='best_effort', policy='fixed',
                         radius_mm=15.0, radii_mm=[15.0], polish_rounds=2,
                         pool=24, budget=140)),
        dict(id='v2', name='V2 multi-radius local search',
             config=dict(mode='best_effort', policy='v2', radii_mm=RADII,
                         polish_rounds=2, pool=24, budget=140)),
    ]
    started = time.time()
    results, elapsed = E.run_batch(EXP, jobs, workers=8)
    print('batch wall %.1fs' % elapsed)
    for job in jobs:
        row = E.summarize(results[job['id']])
        print('%-28s routed=%4d/%4d fail=%3d crossings=%5d len=%10.1f '
              'arcs=%5d d56=%7d wall=%6.1fs' % (
                  row['experiment'], row['routed_bodies'], row['expected_bodies'],
                  row['failed_bodies'], row['crossings'],
                  row['total_body_length_mm'], row['arc_segments'],
                  row['d56_evaluations'], row['seconds']))
    print('total %.1fs' % (time.time() - started))


if __name__ == '__main__':
    main()

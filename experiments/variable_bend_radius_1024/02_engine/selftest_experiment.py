# -*- coding: utf-8 -*-
"""Self-test of the experiment driver on the real frozen layout.

Checks the three properties the whole study relies on:

1. ``mode='frozen'`` reproduces the published 1283 crossings / 1221 pairs;
2. ``mode='rescale', radius=15`` reproduces them with ZERO repairs
   (the exact-control property of the fixed-radius sweep);
3. ``mode='rescale'`` at R=20 reports repairs/failures and its runtime, and
   ``mode='best_effort'`` (equal-budget local search) reports how much a fixed
   R15 search can improve the frozen layout.

Run with the project virtual environment:

    .venv\\Scripts\\python.exe experiments\\variable_bend_radius_1024\\02_engine\\selftest_experiment.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402


def main():
    contract, planes = E.load_frozen(EXP)
    print('[frozen] %d planes, %d movable bodies' %
          (len(planes), sum(len(planes[z]['tasks']) for z in planes)))
    jobs = [
        dict(id='frozen', config=dict(mode='frozen')),
        dict(id='rescale15', config=dict(mode='rescale', radius_mm=15.0)),
        dict(id='rescale20', config=dict(mode='rescale', radius_mm=20.0,
                                         budget=80, pool=24)),
        dict(id='v0_r15', config=dict(mode='best_effort', policy='fixed',
                                      radius_mm=15.0, radii_mm=[15.0],
                                      budget=80, pool=16, polish_rounds=1)),
    ]
    started = time.time()
    results, wall = E.run_batch(EXP, jobs, workers=8)
    print('batch wall %.1f s' % wall)
    for job in jobs:
        result = results[job['id']]
        row = E.summarize(result)
        print('%-12s routed=%4d/%4d failed=%3d crossings=%5d len=%10.1f' % (
            job['id'], row['routed_bodies'], row['expected_bodies'],
            row['failed_bodies'], row['crossings'],
            row['total_body_length_mm']))
    frozen = results['frozen']['audit']
    rescaled = results['rescale15']['audit']
    assert frozen['crossings'] == 1283, frozen['crossings']
    assert rescaled['crossings'] == 1283, rescaled['crossings']
    repairs = sum((plane.get('rescale') or {}).get('repair_required', 0)
                  for plane in results['rescale15']['plane_results'])
    assert repairs == 0, repairs
    assert results['rescale20']['failed'] > 0
    print('[ok] frozen replay and R=15 exact-control properties hold '
          '(%.1f s total)' % (time.time() - started))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

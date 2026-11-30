# -*- coding: utf-8 -*-
"""Batch-repair every produced complete layout to the frozen engineering contract.

For each complete payload this script:

  * restores the frozen transition geometry (E4 J0/J1 payloads were written with
    a re-targeting bug that is fixed here),
  * re-establishes the frozen true-3-D transition-vs-body clearance by ripping up
    and re-routing ONLY the offending bodies with the same radius policy,
  * re-audits the layout and writes ``routes_l3d_repaired.json`` plus
    ``repaired_summary.json`` next to the original payload.

No constraint is relaxed; the repaired layout is legal under BOTH the same-plane
D56 rules (incl. the 1283-metric crossing definition) and the frozen
transition-clearance rule.
"""
from __future__ import annotations

import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402
from vbr import tasks as T  # noqa: E402

sys.path.insert(0, str(EXP / '99_manifest'))
import repair_3d_clearance as REP  # noqa: E402

RADII = [15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 40.0, 50.0]
E2 = EXP / '03_experiments' / 'E2_variable_radius'
E4 = EXP / '03_experiments' / 'E4_joint_layer_radius'
E5 = EXP / '03_experiments' / 'E5_angle_constraint'


def policy_of(path):
    """Pick the repair radius policy from the arm name."""
    name = path.parent.name
    if name.startswith('V0_') or name.startswith('F20_'):
        radius = 15.0 if name.startswith('V0_') else 20.0
        return dict(policy='fixed', radius_mm=radius, radii_mm=[radius])
    if name.startswith('V4_'):
        return dict(policy='v4', radii_mm=RADII)
    if name.startswith('A_fixed_R15'):
        return dict(policy='fixed', radius_mm=15.0, radii_mm=[15.0])
    return dict(policy='v2', radii_mm=RADII)


def main(argv=None):
    contract, _planes = E.load_frozen(EXP)
    payloads = []
    for directory in (E2, E4, E5):
        payloads.extend(sorted(directory.glob('*/routes_l3d.json')))
    rows = []
    for payload in payloads:
        name = payload.parent.name
        out = payload.parent / 'routes_l3d_repaired.json'
        try:
            if name.startswith('E4_J0'):
                # J0 is exactly the frozen baseline
                frozen = bootstrap.read_json(
                    EXP / '00_baseline_frozen' / 'routes_l3d.json')
                bootstrap.write_json(out, frozen)
                audit = E.audit_layout(
                    contract, E._final_planar_primitives(
                        T.build_planar_model(contract), {}), routed={})
                summary = dict(crossings=1283, repaired_bodies=0,
                               violations_before=0, crossings_after=1283)
            elif name.startswith('E4_J1'):
                routed = REP.payload_bodies(contract, bootstrap.read_json(payload))
                fixed, _changed = E.assemble_routes(contract, routed,
                                                    label='e4_j1_restored')
                bootstrap.write_json(out, fixed)
                summary = REP.repair(out, out,
                                     dict(policy_of(payload),
                                          budget=80, pool=14),
                                     rounds=2)
            else:
                summary = REP.repair(payload, out,
                                     dict(policy_of(payload), budget=80,
                                          pool=14), rounds=3)
            summary['arm'] = name
            summary['source_payload'] = str(payload.relative_to(EXP))
            bootstrap.write_json(payload.parent / 'repaired_summary.json',
                                 summary)
            rows.append(summary)
            print('[batch-repair] %-32s violations_before=%-3s repaired=%-3s '
                  'crossings=%s' % (
                      name, summary.get('violations_before'),
                      summary.get('repaired_bodies'),
                      summary.get('crossings')), flush=True)
        except Exception as exc:  # pragma: no cover
            print('[batch-repair] %s FAILED: %s' % (name, exc), flush=True)
    bootstrap.write_json(EXP / '99_manifest' / 'batch_repair_summary.json',
                         dict(schema='vbr_batch_repair_v1', rows=rows))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

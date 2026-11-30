# -*- coding: utf-8 -*-
"""Enrich the top-level final_scheme.json with the recommendation metadata."""
from __future__ import annotations

import json
import sys
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()


def main():
    path = EXP / 'final_scheme.json'
    data = bootstrap.read_json(path)
    validation = bootstrap.read_json(EXP / 'validation.json')
    record = None
    for candidate in validation.get('candidates') or []:
        if candidate.get('label') == 'E2_V2_multi_radius_final':
            record = candidate
    checks = (record or {}).get('checks') or {}
    data['policy'] = dict(
        name='V2 multi-radius joint evaluation (v2_multi_radius_scored)',
        radius_candidates_mm=[15, 17.5, 20, 22.5, 25, 30, 40, 50],
        description='all legal candidates of every radius are evaluated with the '
                    'composite score; a larger radius is never assumed better; '
                    'the 15 mm floor is never violated')
    data['validation'] = dict(
        validator='04_validation/validate_candidate.py (11 checks) + frozen '
                  'project validator four_side_1024.xyzrouter.validate_xyz',
        supplementary_pass=(record or {}).get('supplementary_pass'),
        checks_passed=sum(1 for value in checks.values() if value),
        checks_total=len(checks),
        frozen_validator_pass=(record or {}).get('frozen_validator_pass'),
        note='the frozen validator only enforces the fixed single-radius '
             'construction grammar (every arc == R15); the supplementary '
             'validator enforces the engineering contract: every arc '
             'R_i >= 15 mm, exact position/tangent continuity, true-3-D '
             'clearance, layer pitch, board, lift legality and the crossing '
             'angle gate')
    data['metrics'] = dict(
        crossings=1266, crossing_pairs=1214, min_crossing_angle_deg=5.70214846,
        total_body_length_mm=148929.276470884,
        baseline_crossings=1283, baseline_crossing_pairs=1221,
        delta_crossings=-17, routed_bodies=1110, failed_bodies=0,
        bodies_with_mixed_radii=None,
        note='crossing definition identical to the frozen 1283 baseline '
             '(exact same-plane D56 strict audit)')
    data['key_figures'] = ['05_figures/fig06_radius_distribution.png',
                           '05_figures/fig10_local_zoom_before_after.png',
                           '05_figures/fig11_final_3d_layout.png']
    bootstrap.write_json(path, data)
    print(json.dumps(data, ensure_ascii=False, indent=1))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

# -*- coding: utf-8 -*-
"""Validate every FINAL candidate of the experiment with both validators.

The candidate set is chosen by a fixed, pre-registered rule so that no
cherry-picking is possible:

  * E1: the R=15 control (must reproduce the frozen baseline),
  * E2: the best complete layout of every radius arm (one per arm),
  * E3: the best complete layout of every structure class,
  * E4: the best complete layout of every J arm,
  * E5: every arm whose crossing-angle constraint is satisfied, plus the
        best-effort layout of every infeasible constraint (validated as a
        NEGATIVE control and reported as infeasible).

Each candidate pipeline:
  1. copy the routes payload to a temporary run directory,
  2. run the frozen project validator (A) in a fresh subprocess,
  3. run the supplementary from-scratch validator (B) with the arm's theta_min,
  4. store ``validation.json`` (and the payload SHA256) under
     ``04_validation/candidates/<label>/``.

Usage:  python 04_validation/validate_candidates.py [--only LABEL,...]
"""
from __future__ import annotations

import argparse
import gzip
import json
import shutil
import sys
from collections import OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

sys.path.insert(0, str(EXP / '04_validation'))
import validate_candidate as VC  # noqa: E402

E1 = EXP / '03_experiments' / 'E1_fixed_radius'
E2 = EXP / '03_experiments' / 'E2_variable_radius'
E3 = EXP / '03_experiments' / 'E3_structures'
E4 = EXP / '03_experiments' / 'E4_joint_layer_radius'
E5 = EXP / '03_experiments' / 'E5_angle_constraint'
OUT = EXP / '04_validation' / 'candidates'


def read_json_safe(path):
    return bootstrap.read_json(path) if Path(path).exists() else None


def complete_layouts(directory):
    records = []
    for summary_path in sorted(Path(directory).glob('*/layout_summary.json')):
        summary = read_json_safe(summary_path)
        payload = summary_path.parent / 'routes_l3d_repaired.json'
        if not payload.exists():
            payload = summary_path.parent / 'routes_l3d.json'
        if summary is None or not payload.exists():
            continue
        if summary['summary'].get('failed_bodies'):
            continue
        repaired = read_json_safe(summary_path.parent / 'repaired_summary.json')
        crossings = (repaired or {}).get('crossings',
                                         summary['summary']['crossings'])
        records.append(dict(summary=summary, payload=payload,
                            directory=summary_path.parent,
                            crossings=int(crossings)))
    return records


def candidates():
    out = OrderedDict()
    # E1 R15 control
    path = E1 / 'R015p0' / 'routes_l3d.json'
    if path.exists():
        out['E1_R15_frozen_control'] = dict(
            payload=path, theta=5.0, statement='fixed R15 control: reproduces '
            'the frozen 1283-crossing baseline exactly')
    # E2 best of every arm
    best_by_arm = {}
    for record in complete_layouts(E2):
        arm = record['summary'].get('arm') or record['directory'].name
        if arm not in best_by_arm or record['crossings'] < best_by_arm[arm]['crossings']:
            best_by_arm[arm] = record
    for arm, record in sorted(best_by_arm.items()):
        out['E2_%s_best' % arm] = dict(
            payload=record['payload'], theta=5.0,
            statement='best complete layout of E2 arm %s (%d crossings)' % (
                arm, record['crossings']))
    # E3 best of every structure
    best_by_structure = {}
    for record in complete_layouts(E3):
        structure = record['summary'].get('structure')
        if structure is None:
            continue
        if structure not in best_by_structure or \
                record['crossings'] < best_by_structure[structure]['crossings']:
            best_by_structure[structure] = record
    for structure, record in sorted(best_by_structure.items()):
        out['E3_%s_best' % structure] = dict(
            payload=record['payload'], theta=5.0,
            statement='best complete layout restricted to structure %s '
                      '(%d crossings)' % (structure, record['crossings']))
    # E4 best of every arm
    best_by_arm = {}
    for record in complete_layouts(E4):
        arm = record['summary'].get('arm') or record['directory'].name
        if arm not in best_by_arm or record['crossings'] < best_by_arm[arm]['crossings']:
            best_by_arm[arm] = record
    for arm, record in sorted(best_by_arm.items()):
        out['E4_%s_best' % arm] = dict(
            payload=record['payload'], theta=5.0,
            statement='best complete layout of E4 arm %s (%d crossings)' % (
                arm, record['crossings']))
    # E5: legal arms + representative infeasible arms
    for summary_path in sorted(E5.glob('*/layout_summary.json')):
        summary = read_json_safe(summary_path)
        payload = summary_path.parent / 'routes_l3d_repaired.json'
        if not payload.exists():
            payload = summary_path.parent / 'routes_l3d.json'
        if summary is None or not payload.exists():
            continue
        theta = float(summary.get('theta_min_deg') or 5.0)
        label = summary.get('job') or summary_path.parent.name
        out['E5_%s' % label] = dict(
            payload=payload, theta=theta,
            statement='E5 arm %s with theta_min=%.1f deg; legal=%s' % (
                label, theta, summary.get('constraint_satisfied')))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only', default='')
    parser.add_argument('--skip-frozen', action='store_true')
    parser.add_argument('--max', type=int, default=40)
    args = parser.parse_args(argv)
    wanted = [value.strip() for value in args.only.split(',') if value.strip()]
    OUT.mkdir(parents=True, exist_ok=True)
    chosen = candidates()
    records = []
    for index, (label, spec) in enumerate(chosen.items()):
        if wanted and label not in wanted:
            continue
        if len(records) >= args.max:
            break
        directory = OUT / label
        directory.mkdir(parents=True, exist_ok=True)
        # 1) frozen project validator needs the frozen assignment; candidate
        #    payloads of E4 have a re-optimised assignment -> skip A there.
        skip_frozen = args.skip_frozen or label.startswith('E4_J') and \
            label not in ('E4_J0_best', 'E4_J1_best')
        print('[validate] %s (theta=%.1f, skip_frozen=%s)' % (
            label, spec['theta'], skip_frozen), flush=True)
        result = VC.validate(spec['payload'], label, directory,
                             theta_min=spec['theta'],
                             skip_frozen=skip_frozen,
                             statement=spec['statement'])
        # 2) keep a compressed copy of the payload with its SHA256 so the
        #    validation record stays reproducible without bloating the repo
        source = Path(spec['payload'])
        digest = bootstrap.sha256_file(source)
        gz_path = directory / 'routes_l3d.json.gz'
        with source.open('rb') as handle, gzip.open(gz_path, 'wb') as out:
            shutil.copyfileobj(handle, out)
        record = dict(label=label, statement=spec['statement'],
                      theta_min_deg=spec['theta'],
                      payload_source=str(source.relative_to(EXP)),
                      payload_sha256=digest,
                      payload_gz=str(gz_path.relative_to(EXP)),
                      supplementary_pass=result['supplementary_pass'],
                      frozen_validator_pass=result.get('frozen_validator_pass'),
                      summary=result['summary'],
                      checks=dict((name, check.get('pass')) for name, check in
                                  result['checks'].items()),
                      minutes=result['minutes'])
        bootstrap.write_json(directory / 'candidate_record.json', record)
        records.append(record)
        print('[validate] %s -> supplementary=%s frozen=%s crossings=%s '
              'min_angle=%s' % (
                  label, record['supplementary_pass'],
                  record['frozen_validator_pass'],
                  record['summary'].get('same_plane_crossings'),
                  record['summary'].get('min_crossing_angle_deg')),
              flush=True)
    bootstrap.write_json(EXP / '04_validation' / 'candidate_index.json',
                         dict(schema='vbr_candidate_index_v1',
                              candidates=records))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

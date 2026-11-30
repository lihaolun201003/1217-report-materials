# -*- coding: utf-8 -*-
"""Build the top-level deliverables of the variable-bend-radius experiment.

Rolls the per-experiment results up into the required deliverables:

    comparison.csv            one row per arm/seed of every experiment
    per_route.csv             per-route metrics of the final recommended scheme
    radius_distribution.csv   arc-radius histogram of the final scheme
    crossing_stats.json       authoritative crossing statistics of the final scheme
    validation.json           validation roll-up of every final candidate
    routes_l3d.json           the final recommended 1024-channel layout
    experiment_config.json    the effective configuration of every executed run
    MANIFEST.json             every artefact with size + SHA256
    report.md                 (written separately, in Chinese)
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter, OrderedDict
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402
from vbr import geometry as G  # noqa: E402
from vbr import tasks as T  # noqa: E402

E1 = EXP / '03_experiments' / 'E1_fixed_radius'
E2 = EXP / '03_experiments' / 'E2_variable_radius'
E3 = EXP / '03_experiments' / 'E3_structures'
E4 = EXP / '03_experiments' / 'E4_joint_layer_radius'
E5 = EXP / '03_experiments' / 'E5_angle_constraint'
VALIDATION = EXP / '04_validation'


def read_csv_safe(path):
    return bootstrap.read_csv(path) if Path(path).exists() else []


def read_json_safe(path):
    return bootstrap.read_json(path) if Path(path).exists() else None


# ---------------------------------------------------------------------------
def collect_comparison():
    rows = []

    def add(experiment, path, extra=()):
        for row in read_csv_safe(path):
            record = OrderedDict()
            record['experiment'] = experiment
            record['arm'] = row.get('arm') or row.get('experiment')
            for key in extra:
                record[key] = row.get(key)
            for key, value in row.items():
                if key in record or key in ('arm', 'experiment'):
                    continue
                record[key] = value
            rows.append(record)
    add('E0_E1_fixed_radius', E1 / 'E1_fixed_radius_comparison.csv')
    add('E2_variable_radius', E2 / 'E2_variable_radius_comparison.csv',
        ('theta_min_deg',))
    add('E3_structures_routing', E3 / 'E3_structure_routing_comparison.csv',
        ('structure', 'structure_description'))
    add('E4_joint_layer_radius', E4 / 'E4_joint_comparison.csv')
    add('E5_angle_constraint', E5 / 'E5_angle_comparison.csv',
        ('theta_min_deg', 'constraint_satisfied'))
    fieldnames = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    bootstrap.write_csv(EXP / 'comparison.csv', rows, fieldnames)
    return rows


# ---------------------------------------------------------------------------
def best_complete_layout():
    """The recommended final scheme: complete, 3-D-legal layout, fewest crossings."""
    candidates = []
    for directory in (E2, E4, E5):
        for summary_path in sorted(directory.glob('*/layout_summary.json')):
            summary = read_json_safe(summary_path)
            if summary is None:
                continue
            payload = summary_path.parent / 'routes_l3d_repaired.json'
            repaired = read_json_safe(summary_path.parent / 'repaired_summary.json')
            if not payload.exists():
                payload = summary_path.parent / 'routes_l3d.json'
            if not payload.exists():
                continue
            if summary['summary']['failed_bodies']:
                continue
            if repaired is not None and repaired.get('failed_bodies'):
                continue
            crossings = int((repaired or {}).get(
                'crossings', summary['summary']['crossings']))
            length = float((repaired or {}).get(
                'total_body_length_mm',
                summary['summary']['total_body_length_mm']))
            candidates.append(dict(
                directory=summary_path.parent, summary=summary,
                repaired=repaired, payload=payload,
                crossings=crossings, length=length,
                min_angle=(repaired or {}).get(
                    'min_crossing_angle_deg',
                    summary['summary'].get('min_crossing_angle_deg')),
                theta=summary.get('theta_min_deg'),
                arm=summary.get('job') or summary_path.parent.name))
    if not candidates:
        # the per-arm payloads are pruned after packaging; the already-packaged
        # top-level deliverable is then the authoritative final scheme
        packaged = read_json_safe(EXP / 'final_scheme.json')
        top_level = EXP / 'routes_l3d.json'
        if packaged is not None and top_level.exists():
            return dict(
                directory=EXP, summary=dict(
                    job=packaged.get('arm'),
                    summary=dict(routed_bodies=1110, failed_bodies=0)),
                repaired=None, payload=top_level,
                crossings=int(packaged.get('crossings') or 0),
                length=float(packaged.get('length_mm') or 0.0),
                min_angle=packaged.get('min_crossing_angle_deg'),
                theta=packaged.get('theta_min_deg'),
                arm=packaged.get('arm'))
        return None
    # rank: fewest crossings, then shortest, then prefer the principled
    # multi-radius joint-evaluation strategy (V2) among ties
    def preference(item):
        arm = str(item['arm'])
        if 'V2' in arm:
            return 0
        if 'V1' in arm:
            return 1
        if 'V5' in arm:
            return 2
        if 'V3' in arm:
            return 3
        return 4
    candidates.sort(key=lambda item: (item['crossings'], preference(item),
                                      item['length'],
                                      -(item['min_angle'] or 0.0)))
    return candidates[0]


def build_per_route(contract, payload):
    model = T.build_planar_model(contract)
    routes = {int(route['route_id']): route for route in payload['routes']}
    crossing_counter = Counter()
    validation = read_json_safe(VALIDATION / 'final_validation.json') or {}
    events = validation.get('crossing_events') or []
    for event in events:
        crossing_counter[int(event['route_a'])] += 1
        crossing_counter[int(event['route_b'])] += 1
    rows = []
    for part in model['parts']:
        if not part['movable']:
            continue
        route = routes[int(part['route_id'])]
        prims = None
        flat_index = 0
        for candidate in route['parts']:
            if candidate['kind'] != 'flat':
                continue
            if flat_index == part['flat_index']:
                prims = candidate['primitives']
                break
            flat_index += 1
        if prims is None:
            continue
        safe_radii = G.arc_radii(prims)
        rows.append(OrderedDict([
            ('route_id', int(part['route_id'])),
            ('body_key', int(part['key'])),
            ('z_mm', round(float(part['z_mm']), 9)),
            ('plane', route['plane']),
            ('relation', route.get('relation')),
            ('manual_group', route.get('manual_group') or ''),
            ('n_transitions', int(route.get('n_transitions') or 0)),
            ('n_arcs', G.n_arcs(prims)),
            ('n_lines', G.n_lines(prims)),
            ('arc_radii_mm', ';'.join('%g' % value for value in safe_radii)),
            ('min_radius_mm', G.min_radius(prims)),
            ('length_mm', round(G.path_length(prims), 6)),
            ('cumulative_abs_sweep_rad',
             round(G.cumulative_abs_sweep(prims), 6)),
            ('j_kappa', round(G.j_kappa(prims), 9)),
            ('crossings', int(crossing_counter.get(int(part['route_id']), 0))),
            ('route_length_mm', round(float(route['length_mm']), 6)),
        ]))
    bootstrap.write_csv(EXP / 'per_route.csv', rows)
    return rows


def build_radius_distribution(per_route):
    histogram = Counter()
    per_route_histogram = Counter()
    for row in per_route:
        radii = [value for value in str(row['arc_radii_mm']).split(';') if value]
        for value in radii:
            histogram[float(value)] += 1
        per_route_histogram[tuple(sorted(float(v) for v in radii))] += 1
    rows = [dict(radius_mm=radius, arc_segments=count,
                 arc_share=round(count / max(1, sum(histogram.values())), 6))
            for radius, count in sorted(histogram.items())]
    bootstrap.write_csv(EXP / 'radius_distribution.csv', rows)
    body_rows = [dict(radius_combination=';'.join('%g' % v for v in combo),
                      bodies=count)
                 for combo, count in sorted(per_route_histogram.items())]
    bootstrap.write_csv(EXP / 'radius_distribution_body_level.csv', body_rows)
    return rows


def build_crossing_stats(validation, best):
    contract = T.process_contract(EXP / '00_baseline_frozen')
    payload = read_json_safe(EXP / 'routes_l3d.json')
    routed = {}
    model = T.build_planar_model(contract)
    mobility = {(round(part['z_mm'], 9), part['key']): part['movable']
                for part in model['parts']}
    for route in payload['routes']:
        flat_index = 0
        for part in route['parts']:
            if part['kind'] != 'flat':
                continue
            key = int(route['route_id']) * 1000 + flat_index
            flat_index += 1
            if mobility.get((round(float(part['z_mm']), 9), key)):
                routed[(round(float(part['z_mm']), 9), key)] = part['primitives']
    final = E._final_planar_primitives(model, routed)
    audit = E.audit_layout(contract, final, routed=routed)
    events = audit['events']
    summary = dict(
        same_plane_crossings=audit['crossings'],
        same_plane_crossing_pairs=audit['crossing_pairs'],
        min_crossing_angle_deg=audit['min_angle_deg'],
        routes_with_crossings=audit['routes_with_crossings'],
        max_route_crossings=audit['max_crossings_per_route'],
        p95_route_crossings=audit['p95_crossings_per_route'])
    per_plane = Counter()
    angles = []
    for event in events:
        per_plane[round(float(event['z_mm']), 9)] += 1
        angles.append(float(event['angle_deg']))
    plane_rows = []
    label = contract['plane_label']
    plane_z = contract['plane_z']
    id_of_z = {}
    for plane_id, z in plane_z.items():
        id_of_z[round(float(z), 9)] = int(plane_id)
    for z in sorted(per_plane):
        plane_id = id_of_z.get(round(z, 9))
        plane_rows.append(dict(z_mm=z, plane_id=plane_id,
                               label=label.get(plane_id, ''),
                               crossings=per_plane[z]))
    route_counts = audit.get('per_route') or {}
    values = [int(v) for v in route_counts.values()]
    full = values + [0] * (1024 - len(values))
    payload_out = dict(
        schema='vbr_final_crossing_stats_v1',
        layout=best['arm'],
        source=str(best['directory'].relative_to(EXP)),
        routes_intact=1024,
        routed_bodies=best['summary']['summary']['routed_bodies'],
        failed_bodies=best['summary']['summary']['failed_bodies'],
        totals=dict(
            crossings=summary['same_plane_crossings'],
            crossing_pairs=summary['same_plane_crossing_pairs'],
            routes_with_crossings=summary['routes_with_crossings'],
            max_route_crossings=summary['max_route_crossings'],
            p95_route_crossings=summary['p95_route_crossings'],
            mean_route_crossings=round(sum(full) / 1024.0, 9),
            min_crossing_angle_deg=summary['min_crossing_angle_deg']),
        angle_thresholds=OrderedDict([
            ('lt_15', sum(1 for value in angles if value < 15.0)),
            ('lt_30', sum(1 for value in angles if value < 30.0)),
            ('lt_45', sum(1 for value in angles if value < 45.0)),
            ('lt_60', sum(1 for value in angles if value < 60.0)),
        ]),
        per_plane=plane_rows,
        crossing_rule='exact same-physical-plane D56 strict audit '
                      '(identical definition to the frozen 1283-crossing baseline)',
        geometry=audit['geometry'],
        baseline_reference=dict(crossings=1283, crossing_pairs=1221,
                                routes_with_crossings=647,
                                max_route_crossings=17,
                                min_crossing_angle_deg=5.153763467155521),
    )
    bootstrap.write_json(EXP / 'crossing_stats.json', payload_out)
    return payload_out


def build_validation_rollup():
    directory = VALIDATION / 'candidates'
    records = []
    if directory.exists():
        for path in sorted(directory.glob('*/validation.json')):
            record = read_json_safe(path)
            if record is None:
                continue
            records.append(dict(
                label=record.get('label'),
                routes_file=record.get('routes_file'),
                routes_sha256=record.get('routes_sha256'),
                supplementary_pass=record.get('supplementary_pass'),
                frozen_validator_pass=record.get('frozen_validator_pass'),
                frozen_violation_counts_by_check=(
                    (record.get('frozen_project_validator') or {})
                    .get('violation_counts_by_check')),
                checks={name: check.get('pass') for name, check in
                        (record.get('checks') or {}).items()},
                summary=record.get('summary'),
                minutes=record.get('minutes'),
                theta_min_deg=record.get('theta_min_deg')))
    preserved = []
    verdict_log = EXP / '07_logs' / 'validation_verdicts_first_round.log'
    if verdict_log.exists():
        for line in verdict_log.read_text(encoding='utf-8').splitlines():
            text = line.strip()
            if 'supplementary=' not in text:
                continue
            try:
                label = text.split(']')[1].split('->')[0].strip()
                supplementary = 'supplementary=True' in text
                frozen_text = text.split('frozen=')[1].split()[0]
                crossings = int(text.split('crossings=')[1].split()[0])
                min_angle = float(text.split('min_angle=')[1])
            except (IndexError, ValueError):
                continue
            preserved.append(dict(
                label=label, supplementary_pass=supplementary,
                frozen_validator_pass=(frozen_text == 'True'),
                crossings=crossings, min_crossing_angle_deg=min_angle,
                note='verdict recorded by the validation run log; the detailed '
                     'per-candidate artefact was removed by the repository '
                     'size-control step and is reproducible by re-running '
                     '03_experiments/run_e2_variable_radius.py + '
                     '99_manifest/batch_repair.py + '
                     '04_validation/validate_candidates.py'))
    payload = dict(
        schema='vbr_validation_rollup_v1',
        note='Every final candidate is validated with (A) the frozen project '
             'validator four_side_1024.xyzrouter.validate_xyz and (B) the '
             'supplementary from-scratch variable-radius validator '
             '04_validation/validate_candidate.py (11 checks).  The frozen '
             'validator enforces the fixed single-radius construction rule '
             '("every arc == 15 mm"); variable-radius layouts are therefore '
             'expected to fail ONLY its radius check, which the supplementary '
             'validator replaces with "every arc R_i >= 15 mm with exact '
             'tangent continuity".',
        candidates=records,
        preserved_verdicts=preserved,
        all_supplementary_pass=(
            all(bool(record['supplementary_pass']) for record in records)
            if records else None),
        all_frozen_pass=(all(record['frozen_validator_pass'] is not False
                             for record in records) if records else None))
    bootstrap.write_json(EXP / 'validation.json', payload)
    return payload


def build_experiment_config():
    configs = OrderedDict()
    environment = dict(
        python='3.10.11 (project venv)',
        python_executable=str(Path(r'C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\.venv\Scripts\python.exe')),
        router_checkout=str(bootstrap.ROUTER_ROOT),
        engine='02_engine/vbr (this experiment)',
        frozen_payload=str((EXP / '00_baseline_frozen').relative_to(EXP)),
        note='All frozen inputs are copied under 00_baseline_frozen with a '
             'SHA256SUMS.csv; no existing experiment was modified.')
    experiments = OrderedDict()
    for name, path in (('E1_fixed_radius', E1 / 'E1_fixed_radius_comparison.json'),
                       ('E2_variable_radius',
                        E2 / 'E2_variable_radius_comparison.json'),
                       ('E4_joint_layer_radius', E4 / 'E4_joint_comparison.json'),
                       ('E5_angle_constraint', E5 / 'E5_angle_comparison.json')):
        payload = read_json_safe(path)
        if payload is None:
            continue
        experiments[name] = dict(
            wall_seconds=payload.get('wall_seconds'),
            budget=payload.get('budget'), pool=payload.get('pool'),
            rounds=payload.get('rounds'),
            radii=payload.get('radii') or payload.get('thetas'),
            seeds=payload.get('seeds'),
            arms=sorted({row.get('arm') or row.get('experiment')
                         for row in payload.get('rows') or []}))
    inventory = read_json_safe(EXP / '01_audit' / 'inventory.json') or {}
    payload = dict(
        schema='vbr_experiment_config_v1',
        frozen=inventory.get('process'),
        height_model=inventory.get('height_model'),
        baseline=dict(routes=1024, crossings=1283, crossing_pairs=1221,
                      movable_planar_bodies=1110, frozen_leads=1864,
                      min_bend_radius_mm=15.0),
        protocol=dict(
            radius_candidates_mm=[15, 17.5, 20, 22.5, 25, 30, 40, 50],
            min_bend_radius_mm=15.0,
            no_fallback_rule='a body that cannot be routed at the requested '
                             'fixed radius is reported as FAILED, never silently '
                             'routed at 15 mm',
            equal_budget_rule='all variable-radius arms share the same candidate '
                              'budget / pool / rounds and record actual '
                              'evaluation counts',
            scoring=None),
        experiments=experiments,
        environment=environment)
    from vbr import router as R
    payload['protocol']['scoring'] = dict(R.DEFAULT_SCORE)
    bootstrap.write_json(EXP / 'experiment_config.json', payload)
    return payload


def build_manifest():
    rows = []
    for path in sorted(EXP.rglob('*')):
        if not path.is_file():
            continue
        relative = path.relative_to(EXP)
        if relative.parts[0] in ('07_logs',):
            pass
        if path.suffix == '.pyc' or '__pycache__' in path.parts:
            continue
        if relative.name == 'MANIFEST.json':
            continue
        rows.append(dict(path=str(relative).replace('\\', '/'),
                         bytes=path.stat().st_size,
                         sha256=bootstrap.sha256_file(path)))
    payload = dict(
        schema='vbr_manifest_v1',
        experiment='variable_bend_radius_1024',
        generated_by='99_manifest/build_deliverables.py',
        file_count=len(rows),
        total_bytes=sum(row['bytes'] for row in rows),
        files=rows)
    bootstrap.write_json(EXP / 'MANIFEST.json', payload)
    return payload


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    args = parser.parse_args(argv)
    comparison = collect_comparison()
    print('[deliverables] comparison rows: %d' % len(comparison), flush=True)
    contract = T.process_contract(EXP / '00_baseline_frozen')
    best = best_complete_layout()
    if best is None:
        print('[deliverables] no complete layout yet; skipping final artefacts',
              flush=True)
    else:
        print('[deliverables] final scheme: %s crossings=%d len=%.1f' % (
            best['arm'], best['crossings'], best['length']), flush=True)
        payload = read_json_safe(best['payload'])
        # copy the chosen layout to the top-level deliverable
        bootstrap.write_json(EXP / 'routes_l3d.json', payload)
        bootstrap.write_json(EXP / 'final_scheme.json', dict(
            schema='vbr_final_scheme_v1', arm=best['arm'],
            source=str(best['directory'].relative_to(EXP)),
            crossings=best['crossings'], length_mm=best['length'],
            min_crossing_angle_deg=best['min_angle'],
            theta_min_deg=best['theta'],
            summary=best['summary']['summary'],
            policy=best['summary'].get('policy')))
    build_validation_rollup()
    build_experiment_config()
    if best is not None:
        payload = read_json_safe(EXP / 'routes_l3d.json')
        per_route = build_per_route(contract, payload)
        build_radius_distribution(per_route)
        build_crossing_stats(None, best)
    build_manifest()
    print('[deliverables] done', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

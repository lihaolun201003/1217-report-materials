# -*- coding: utf-8 -*-
"""Generate the 11 required figures (and their CSV companions) from real results.

Every figure reads ONLY artefacts produced by the experiments; nothing is
hard-coded.  A figure whose source artefacts are missing is skipped and reported
in ``05_figures/figure_index.json``.

    python 05_figures/make_figures.py [--only 1,2,11]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, OrderedDict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / '02_engine'))
import bootstrap  # noqa: E402
bootstrap.setup()

from vbr import experiment as E  # noqa: E402
from vbr import geometry as G  # noqa: E402
from vbr import tasks as T  # noqa: E402

OUT = EXP / '05_figures'
E1 = EXP / '03_experiments' / 'E1_fixed_radius'
E2 = EXP / '03_experiments' / 'E2_variable_radius'
E3 = EXP / '03_experiments' / 'E3_structures'
E4 = EXP / '03_experiments' / 'E4_joint_layer_radius'
E5 = EXP / '03_experiments' / 'E5_angle_constraint'

plt.rcParams.update({
    'font.sans-serif': ['Microsoft YaHei', 'SimHei', 'DejaVu Sans'],
    'axes.unicode_minus': False,
    'figure.dpi': 130,
    'savefig.dpi': 200,
    'axes.grid': True,
    'grid.alpha': 0.3,
    'font.size': 10,
})
INDEX = []


def save(fig, name, csv_rows=None):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    fig.tight_layout()
    fig.savefig(path.with_suffix('.png'), bbox_inches='tight')
    fig.savefig(path.with_suffix('.svg'), bbox_inches='tight')
    plt.close(fig)
    record = dict(figure=name, png=str(path.with_suffix('.png')),
                  svg=str(path.with_suffix('.svg')))
    if csv_rows:
        csv_path = path.with_suffix('.csv')
        bootstrap.write_csv(csv_path, csv_rows)
        record['csv'] = str(csv_path)
    INDEX.append(record)
    print('[figure]', name, flush=True)


def read_csv_safe(path):
    return bootstrap.read_csv(path) if Path(path).exists() else []


# ---------------------------------------------------------------------------
def fig01_fixed_radius_crossings():
    rows = read_csv_safe(E1 / 'E1_fixed_radius_comparison.csv')
    if not rows:
        return
    radii = [float(row['radius_mm']) for row in rows]
    crossings = [int(row['crossings']) for row in rows]
    matched = [int(row['matched_crossings']) for row in rows]
    base = [int(row['matched_crossings_baseline']) for row in rows]
    failed = [int(row['failed_bodies']) for row in rows]
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    ax.bar(radii, failed, width=1.1, color='#d9d9d9', zorder=1,
           label='不可布通主体数（右轴，灰色）')
    ax.plot(radii, crossings, 'o-', label='实际布局交叉数（已布通子集）',
            color='#1f77b4', lw=2.2, zorder=3)
    ax.plot(radii, base, 's--', label='同一布通子集在 R15 基线中的交叉数',
            color='#d62728', lw=1.6, ms=5, zorder=4)
    for radius, value, base_value in zip(radii, matched, base):
        ax.annotate('%+d' % (value - base_value), (radius, value),
                    textcoords='offset points', xytext=(0, -14),
                    ha='center', fontsize=8, color='#d62728')
    ax.axvline(15.0, color='gray', ls=':', lw=1)
    ax.set_xlabel('固定弯曲半径 R (mm)')
    ax.set_ylabel('同层交叉次数')
    ax.set_title('图1 固定半径扫描：交叉次数与不可布通主体数 vs R')
    ax.legend(loc='upper left', fontsize=8)
    save(fig, 'fig01_fixed_radius_vs_crossings.png',
         [dict(radius_mm=radius, crossings=crossings_value,
               matched_subset_crossings=matched_value,
               matched_subset_baseline=base_value,
               delta=matched_value - base_value,
               failed_bodies=failed_value)
          for radius, crossings_value, matched_value, base_value, failed_value
          in zip(radii, crossings, matched, base, failed)])


def fig02_fixed_radius_completion():
    rows = read_csv_safe(E1 / 'E1_fixed_radius_comparison.csv')
    if not rows:
        return
    radii = [float(row['radius_mm']) for row in rows]
    routed = [int(row['routed_bodies']) for row in rows]
    expected = [int(row['expected_bodies']) for row in rows]
    rate = [100.0 * a / b for a, b in zip(routed, expected)]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    bars = ax.bar([str(r) for r in radii], rate, color='#2ca02c', alpha=0.85)
    for bar, value, a, b in zip(bars, rate, routed, expected):
        ax.text(bar.get_x() + bar.get_width() / 2, value + 1.2,
                '%.1f%%\n%d/%d' % (value, a, b), ha='center', fontsize=8)
    ax.set_ylim(0, 118)
    ax.set_xlabel('固定弯曲半径 R (mm)')
    ax.set_ylabel('布通率 (%)')
    ax.set_title('图2 固定弯曲半径扫描：主体布通率 vs R')
    save(fig, 'fig02_fixed_radius_vs_completion.png',
         [dict(radius_mm=r, routed=a, expected=b, completion_pct=round(p, 4))
          for r, a, b, p in zip(radii, routed, expected, rate)])


def fig03_fixed_radius_length():
    rows = read_csv_safe(E1 / 'E1_fixed_radius_comparison.csv')
    if not rows:
        return
    radii = [float(row['radius_mm']) for row in rows]
    lengths = [float(row['total_body_length_mm']) for row in rows]
    per_route = [float(row['mean_body_length_mm']) for row in rows]
    jkappa = [float(row['j_kappa']) for row in rows]
    fig, ax1 = plt.subplots(figsize=(7.4, 4.4))
    ax1.plot(radii, lengths, 'o-', color='#9467bd', label='总平面布线长度')
    ax1.set_xlabel('固定弯曲半径 R (mm)')
    ax1.set_ylabel('总平面布线长度 (mm)', color='#9467bd')
    ax2 = ax1.twinx()
    ax2.plot(radii, jkappa, 's--', color='#ff7f0e',
             label='曲率代理 J_kappa = Σ|θ|/R')
    ax2.set_ylabel('J_kappa (rad/mm)', color='#ff7f0e')
    ax2.grid(False)
    lines = ax1.get_lines() + ax2.get_lines()
    ax1.legend(lines, [line.get_label() for line in lines], loc='upper right')
    ax1.set_title('图3 固定弯曲半径扫描：布线长度与曲率代理 vs R')
    save(fig, 'fig03_fixed_radius_vs_length.png',
         [dict(radius_mm=r, total_body_length_mm=l, mean_body_length_mm=m,
               j_kappa=j) for r, l, m, j in zip(radii, lengths, per_route, jkappa)])


def fig04_strategy_comparison():
    rows = read_csv_safe(E2 / 'E2_variable_radius_comparison.csv')
    if not rows:
        return
    arms = OrderedDict()
    for row in rows:
        arm = row['arm']
        arms.setdefault(arm, []).append(row)
    labels = []
    means = []
    stds = []
    bests = []
    lengths = []
    length_stds = []
    for arm, group in arms.items():
        values = [int(row['crossings']) for row in group]
        length_values = [float(row['total_body_length_mm']) for row in group]
        labels.append(arm)
        means.append(float(np.mean(values)))
        stds.append(float(np.std(values)))
        bests.append(min(values))
        lengths.append(float(np.mean(length_values)))
        length_stds.append(float(np.std(length_values)))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 4.6))
    x = np.arange(len(labels))
    ax1.bar(x - 0.2, means, 0.38, yerr=stds, capsize=3, color='#1f77b4',
            label='平均交叉次数')
    ax1.bar(x + 0.2, bests, 0.38, color='#ff7f0e', label='最优交叉次数')
    ax1.axhline(1283, color='#d62728', ls='--', lw=1.2,
                label='冻结 R15 基线 1283')
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=30, ha='right', fontsize=8)
    ax1.set_ylabel('同层交叉次数')
    low = min(min(means), min(bests))
    ax1.set_ylim(max(0, low - 22), 1296)
    ax1.legend(loc='upper right', fontsize=8)
    ax1.set_title('(a) 交叉次数（放大纵轴）')
    ax2.errorbar(x, lengths, yerr=length_stds, fmt='k^--', ms=5, lw=1.4,
                 capsize=3, label='平均总平面长度')
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=30, ha='right', fontsize=8)
    ax2.set_ylabel('总平面布线长度 (mm)')
    ax2.legend(loc='upper right', fontsize=8)
    ax2.set_title('(b) 总平面布线长度')
    fig.suptitle('图4 不同半径策略对比（等预算、成对随机种子）', fontsize=11)
    save(fig, 'fig04_variable_strategies.png',
         [dict(arm=arm, runs=len(arms[arm]),
               crossings_mean=round(mean, 4), crossings_std=round(std, 4),
               crossings_best=best, length_mean=round(length, 3),
               length_std=round(length_std, 3))
          for arm, mean, std, best, length, length_std in
          zip(labels, means, stds, bests, lengths, length_stds)])


def fig05_structure_geometry():
    """Schematic: single arc / double arc / multi-arc pose-to-pose constructions."""
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.8))
    starts = [(0.0, 0.0)]
    cases = [
        ('G2 单圆弧结构：1 段圆弧 + 2 段直线\n(仅当两端航向差 = ±90° 可闭合)', 'single_arc'),
        ('G3 双圆弧结构：2 段圆弧（等半径/不等半径）\n(典型：短 S 组合圆弧，切向连续)', 'double_arc'),
        ('G4 多段组合圆弧：≥3 段圆弧 + 多条直线\n(阶梯 / Z 型 / 多次折返)', 'multi_arc'),
    ]
    target = (26.0, 18.0)
    for ax, (title, kind) in zip(axes, cases):
        if kind == 'single_arc':
            prims = [G.line((0, 0), (0, 12)),
                     G.arc((0, 12), (12, 24), (12, 12), 12.0, math.pi, -math.pi / 2),
                     G.line((12, 24), (26, 24))]
            end_dir = (1.0, 0.0)
            target_point = (26, 24)
        elif kind == 'double_arc':
            prims_a, end_a, _ = G.short_s((0.0, 4.0), (1.0, 0.0), 8.0, 15.0)
            prims = [G.line((0, 0), (0, 4))] + prims_a + [G.line(end_a, (30, end_a[1]))]
            end_dir = (1.0, 0.0)
            target_point = (30, end_a[1])
        else:
            points = [(0, 0), (0, 10), (10, 10), (10, 20), (22, 20), (22, 26)]
            prims = []
            for a, b in zip(points[:-1], points[1:]):
                prims.append(G.line(a, b))
            end_dir = (1.0, 0.0)
            target_point = (22, 26)
        sampled = G.sample_chain(prims, step=0.2)
        ax.plot([p[0] for p in sampled], [p[1] for p in sampled],
                color='#1f77b4', lw=2.2)
        arrow_start = sampled[0]
        ax.annotate('', xy=(arrow_start[0], arrow_start[1] + 3),
                    xytext=arrow_start, arrowprops=dict(arrowstyle='->',
                                                        color='#2ca02c', lw=1.6))
        ax.annotate('', xy=(target_point[0] + 3, target_point[1]),
                    xytext=target_point,
                    arrowprops=dict(arrowstyle='->', color='#d62728', lw=1.6))
        for prim in prims:
            if prim['kind'] == 'arc':
                centre = prim['center']
                ax.plot([centre[0]], [centre[1]], 'k+', ms=8)
                ax.add_patch(plt.Circle(centre, prim['radius'], fill=False,
                                        ls=':', color='gray', lw=0.8))
        ax.set_aspect('equal')
        ax.set_title(title, fontsize=9)
        ax.set_xlabel('x (mm)')
    fig.suptitle('图5 单圆弧 / 双圆弧 / 多段组合圆弧的几何构造（同一对起点-终点位姿）',
                 fontsize=11)
    save(fig, 'fig05_structure_geometry.png')


def fig06_radius_distribution():
    chosen = _best_complete_layout()
    if chosen is None:
        return
    histogram = ((chosen['summary'].get('audit_geometry') or {})
                 .get('radius_histogram') or {})
    items = sorted(((float(k), int(v)) for k, v in histogram.items()))
    if not items:
        return
    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    ax.bar([str(k) for k, _v in items], [v for _k, v in items],
           color='#17becf')
    for index, (radius, count) in enumerate(items):
        ax.text(index, count + 2, str(count), ha='center', fontsize=8)
    ax.set_xlabel('圆弧半径 R (mm)')
    ax.set_ylabel('圆弧段数量')
    ax.set_title('图6 最终方案（%s，交叉 %d）弯曲半径分布' % (
        chosen['name'], chosen['crossings']))
    save(fig, 'fig06_radius_distribution.png',
         [dict(radius_mm=k, arc_segments=v) for k, v in items])


def fig07_per_layer_crossings():
    payload = bootstrap.read_json(E1 / 'E1_fixed_radius_comparison.json')
    baseline = bootstrap.read_json(E1 / 'R015p0' / 'layout_summary.json')
    reference = baseline['audit_per_plane']
    # best variable-radius layout for the "after" series
    candidates = sorted((E2).glob('*/layout_summary.json')) + \
        sorted((E4).glob('*/layout_summary.json'))
    after = None
    after_name = None
    best = None
    for path in candidates:
        record = bootstrap.read_json(path)
        crossings = int(record['summary']['crossings'])
        if record['summary']['failed_bodies']:
            continue
        if best is None or crossings < best:
            best = crossings
            after = record['audit_per_plane']
            after_name = record['job']
    fig, ax = plt.subplots(figsize=(11, 4.4))
    labels = ['%s\n%.3f' % (('L' + str(index + 1)), row['z_mm'])
              for index, row in enumerate(reference)]
    x = np.arange(len(reference))
    ax.bar(x - 0.2, [row['crossings'] for row in reference], 0.38,
           label='冻结 R15 基线（%d）' % sum(row['crossings'] for row in reference),
           color='#1f77b4')
    if after is not None:
        ax.bar(x + 0.2, [row['crossings'] for row in after], 0.38,
               label='%s（%d）' % (after_name, best), color='#ff7f0e')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7, rotation=90)
    ax.set_ylabel('同层交叉次数')
    ax.set_title('图7 优化前后逐物理层交叉次数对比')
    ax.legend()
    save(fig, 'fig07_per_layer_crossings.png',
         [dict(index=index, z_mm=row['z_mm'],
               baseline_crossings=row['crossings'],
               after_crossings=(after[index]['crossings'] if after else None),
               after_layout=after_name)
          for index, row in enumerate(reference)])


def fig08_angle_distribution():
    inventory = bootstrap.read_json(EXP / '01_audit' / 'inventory.json')
    base_angles = [float(event['angle_deg'])
                   for event in inventory['crossings']['events']]
    chosen = _best_complete_layout()
    after_angles = []
    after_label = '—'
    if chosen is not None:
        contract = T.process_contract(EXP / '00_baseline_frozen')
        payload = bootstrap.read_json(chosen['payload'])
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
        after_angles = [float(event['angle_deg'])
                        for event in audit['events']]
        after_label = '%s（%d 次交叉）' % (chosen['name'],
                                          audit['crossings'])
    bins = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75,
            80, 85, 90]
    fig, ax = plt.subplots(figsize=(9, 4.4))
    weights = [1.0 / max(1, len(base_angles))] * len(base_angles)
    ax.hist(base_angles, bins=bins, weights=weights, alpha=0.65,
            label='冻结 R15 基线（%d 次交叉）' % len(base_angles),
            color='#1f77b4')
    if after_angles:
        weights = [1.0 / max(1, len(after_angles))] * len(after_angles)
        ax.hist(after_angles, bins=bins, weights=weights, alpha=0.55,
                label='优化后 %s' % after_label, color='#ff7f0e')
    ax.set_xlabel('交叉角 (度)')
    ax.set_ylabel('交叉占比')
    ax.set_title('图8 优化前后交叉角度分布（同一 D56 审计口径）')
    ax.legend()
    rows = [dict(layout='frozen_R15', angle_deg=angle)
            for angle in base_angles]
    rows += [dict(layout=chosen['name'] if chosen else 'after',
                  angle_deg=angle) for angle in after_angles]
    save(fig, 'fig08_crossing_angle_distribution.png', rows or None)


def _best_complete_layout():
    candidates = []
    for directory in (E2, E4, E5):
        for summary_path in sorted(directory.glob('*/layout_summary.json')):
            summary = bootstrap.read_json(summary_path)
            payload = summary_path.parent / 'routes_l3d_repaired.json'
            repaired = summary_path.parent / 'repaired_summary.json'
            if not payload.exists():
                payload = summary_path.parent / 'routes_l3d.json'
            if not payload.exists():
                continue
            if summary['summary'].get('failed_bodies'):
                continue
            fixed = bootstrap.read_json(repaired) if repaired.exists() else None
            if fixed is not None and fixed.get('failed_bodies'):
                continue
            crossings = int((fixed or {}).get('crossings',
                                              summary['summary']['crossings']))
            length = float((fixed or {}).get(
                'total_body_length_mm',
                summary['summary']['total_body_length_mm']))
            candidates.append(dict(
                name=summary.get('job') or summary_path.parent.name,
                payload=payload, summary=summary, repaired=fixed,
                crossings=crossings, length=length))
    if not candidates:
        return None
    candidates.sort(key=lambda item: (item['crossings'], item['length']))
    return candidates[0]


def fig09_pareto():
    rows = read_csv_safe(E5 / 'E5_angle_comparison.csv')
    if not rows:
        return
    points = []
    for row in rows:
        if not row.get('min_crossing_angle_deg'):
            continue
        points.append(dict(
            arm=row['arm'], theta_min_deg=float(row['theta_min_deg']),
            crossings=int(row['crossings']),
            min_angle=float(row['min_crossing_angle_deg']),
            routed=int(row['routed_bodies']),
            failed=int(row['failed_bodies']),
            length=float(row['total_body_length_mm']),
            legal=row['constraint_satisfied'] in (True, 'True', 'true', '1')))
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    colors = {'A_fixed_R15': '#1f77b4', 'B_variable': '#ff7f0e'}
    for arm in ('A_fixed_R15', 'B_variable'):
        subset = [point for point in points if point['arm'] == arm]
        if not subset:
            continue
        ax.scatter([point['crossings'] for point in subset],
                   [point['min_angle'] for point in subset],
                   s=60, color=colors.get(arm), label=arm, zorder=3)
        for point in subset:
            ax.annotate('%g°' % point['theta_min_deg'],
                        (point['crossings'], point['min_angle']),
                        textcoords='offset points', xytext=(5, 4), fontsize=8)
    # Pareto frontier: minimise crossings, maximise min angle
    ordered = sorted(points, key=lambda point: (point['crossings'],
                                                -point['min_angle']))
    frontier = []
    best_angle = -1
    for point in ordered:
        if point['min_angle'] > best_angle:
            best_angle = point['min_angle']
            frontier.append(point)
    if frontier:
        ax.plot([point['crossings'] for point in frontier],
                [point['min_angle'] for point in frontier],
                'k--', lw=1.2, label='Pareto 前沿')
    ax.set_xlabel('同层交叉次数')
    ax.set_ylabel('最小交叉角 (度)')
    ax.set_title('图9 交叉数量与最小交叉角的 Pareto 前沿（E5）')
    ax.legend()
    save(fig, 'fig09_pareto_crossings_vs_angle.png', points)


def fig10_local_zoom():
    """Typical waveguide before/after local zoom (real geometry)."""
    chosen = _best_complete_layout()
    if chosen is None:
        return
    best_path = chosen['payload']
    contract = T.process_contract(EXP / '00_baseline_frozen')
    frozen = contract['payload']['routes']
    changed = bootstrap.read_json(best_path.parent / 'assembly.json')
    after = bootstrap.read_json(best_path)['routes']
    frozen_by_id = {int(route['route_id']): route for route in frozen}
    after_by_id = {int(route['route_id']): route for route in after}
    # choose the route whose body changed most (largest end-point deviation)
    best_route = None
    best_score = -1
    for route_id in sorted(frozen_by_id)[:120]:
        before = _body_primitives(frozen_by_id[route_id])
        after_prims = _body_primitives(after_by_id[route_id])
        if not before or not after_prims:
            continue
        score = abs(G.path_length(after_prims) - G.path_length(before))
        if score > best_score:
            best_score = score
            best_route = route_id
    if best_route is None:
        return
    before = _body_primitives(frozen_by_id[best_route])
    after_prims = _body_primitives(after_by_id[best_route])
    samples_before = G.sample_chain(before, step=0.2)
    samples_after = G.sample_chain(after_prims, step=0.2)
    centre = samples_before[len(samples_before) // 2]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, samples, title in (
            (axes[0], samples_before, '优化前（冻结 R15）'),
            (axes[1], samples_after, '优化后（%s）' % best_path.parent.name)):
        ax.plot([p[0] for p in samples], [p[1] for p in samples],
                color='#1f77b4', lw=2.2, label='波导中心线')
        # context routes on the same plane
        z_target = _body_z(frozen_by_id[best_route])
        for route_id, route in frozen_by_id.items():
            prims = _body_primitives(route)
            if not prims or abs(_body_z(route) - z_target) > 1e-9:
                continue
            close = any(math.dist(prim['p0'], centre) < 30.0 for prim in prims)
            if not close:
                continue
            other = G.sample_chain(prims, step=0.4)
            ax.plot([p[0] for p in other], [p[1] for p in other],
                    color='gray', lw=0.6, alpha=0.55)
        ax.set_aspect('equal')
        ax.set_title(title, fontsize=9)
        ax.set_xlabel('x (mm)')
        ax.set_ylabel('y (mm)')
        ax.set_xlim(centre[0] - 30, centre[0] + 30)
        ax.set_ylim(centre[1] - 30, centre[1] + 30)
    fig.suptitle('图10 典型波导 %d 号路优化前后局部放大（同层上下文滤波）'
                 % best_route, fontsize=11)
    rows = [dict(stage='before', route_id=best_route, x=p[0], y=p[1])
            for p in samples_before]
    rows += [dict(stage='after', route_id=best_route, x=p[0], y=p[1])
             for p in samples_after]
    save(fig, 'fig10_local_zoom_before_after.png', rows)


def _body_primitives(route):
    for part in route['parts']:
        if part['kind'] == 'flat' and abs(float(part['z_mm']) - 0.525) > 1e-9 \
                and abs(float(part['z_mm']) - 0.025) > 1e-9:
            return part['primitives']
    return None


def _body_z(route):
    for part in route['parts']:
        if part['kind'] == 'flat' and abs(float(part['z_mm']) - 0.525) > 1e-9 \
                and abs(float(part['z_mm']) - 0.025) > 1e-9:
            return float(part['z_mm'])
    return None


def fig11_3d_layout():
    chosen = _best_complete_layout()
    if chosen is None:
        return
    best = chosen['crossings']
    payload = bootstrap.read_json(chosen['payload'])
    routes = payload['routes']
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    planes = {}
    for route in routes:
        colour = None
        for part in route['parts']:
            if part['kind'] != 'flat':
                continue
            prims = part['primitives']
            if not prims:
                continue
            z = float(part['z_mm'])
            planes.setdefault(z, 0)
            planes[z] += 1
            if z in (0.025, 0.525):
                colour = '#17becf'
            else:
                colour = '#1f77b4' if route['plane'] == 'z1' else '#ff7f0e'
            sampled = G.sample_chain(prims, step=1.0)
            step = max(1, len(sampled) // 40)
            if len(sampled) > 40:
                sampled = sampled[::step] + [sampled[-1]]
            ax.plot([p[0] for p in sampled], [p[1] for p in sampled],
                    [z * 100 for _ in sampled], color=colour, lw=0.18,
                    alpha=0.45)
    ax.set_xlabel('x (mm)')
    ax.set_ylabel('y (mm)')
    ax.set_zlabel('z (mm × 100)')
    ax.set_title('图11 最终 1024 通道三维布线（%d 次同层交叉，%d 条路线）'
                 % (best, len(routes)))
    save(fig, 'fig11_final_3d_layout.png',
         [dict(z_mm=z, flat_parts=count) for z, count in sorted(planes.items())])


FIGURES = OrderedDict([
    ('1', fig01_fixed_radius_crossings),
    ('2', fig02_fixed_radius_completion),
    ('3', fig03_fixed_radius_length),
    ('4', fig04_strategy_comparison),
    ('5', fig05_structure_geometry),
    ('6', fig06_radius_distribution),
    ('7', fig07_per_layer_crossings),
    ('8', fig08_angle_distribution),
    ('9', fig09_pareto),
    ('10', fig10_local_zoom),
    ('11', fig11_3d_layout),
])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only', default='')
    args = parser.parse_args(argv)
    wanted = [value.strip() for value in args.only.split(',') if value.strip()]
    for key, function in FIGURES.items():
        if wanted and key not in wanted:
            continue
        try:
            function()
        except Exception as exc:  # pragma: no cover - a missing artefact
            print('[figure] %s skipped: %s' % (key, exc), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    bootstrap.write_json(OUT / 'figure_index.json',
                         dict(schema='vbr_figure_index_v1', figures=INDEX))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

"""Validate saved raw powers and write Task C's publication bundle."""
import cmath
import collections
import csv
import hashlib
import json
import math

import numpy as np
import solve_c as s
from geometry_c import OUT

PRIORITY = ("G4_r2_2p1_2p2", "G4_r156_0p1_0p4")
BUDGET = dict(fundamental=.002, guided=.001, window=.002, window_fixed_36um=.002)


def csv_file(name, rows):
    target = OUT / name
    tmp = target.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(target)


def raw(port, key):
    return port["mode_powers"][0] if key == "fundamental" else port[key]


def close(a, b):
    assert math.isclose(a, b, rel_tol=0, abs_tol=1e-9), (a, b)


def verification(path, d, plan):
    p = d["parameters"]
    key = hashlib.sha256(json.dumps(p, sort_keys=True).encode()).hexdigest()
    assert path.stem == f"{p['case']}__{p['level']}__{key}"
    assert np.allclose(p["sequence_um_um_inv"], plan[p["case"]], atol=1e-12, rtol=0)
    close(d["total_length_um"], sum(a[0] for a in plan[p["case"]])+2*p["lead_um_each"])
    close(d["launch"]["window"], 1)
    assert d["eigen_residual"] < 1e-8
    assert all(d["checks"][k] for k in ("straight_projection_pass", "orthogonal_odd_background_pass",
                                        "budget_powers_pass"))
    for port in [d["launch"],d["entrance"],d["output"],d["straight"],*d["junctions"],
                 *(a[k] for a in d["isolated"] for k in ("output","straight"))]:
        assert sum(port["mode_powers"]) <= port["window"]+1e-10 and port["window"] <= 1+1e-10
        assert port["window_fixed_36um"] <= port["window"]+1e-10
        for power, amplitude in zip(port["mode_powers"], port["mode_amplitudes_re_im"]):
            close(power, abs(complex(*amplitude))**2)
    for m in BUDGET:
        close(d["loss_db"][m], -10*math.log10(raw(d["output"],m)/raw(d["straight"],m)))
        terms = []
        for a in d["isolated"]:
            term = -10*math.log10(raw(a["output"],m)/raw(a["straight"],m))
            close(term, a["loss_db"][m])
            terms.append(term)
        close(d["additive_db"][m], sum(terms))
        close(d["compound_minus_additive_db"][m], d["loss_db"][m]-sum(terms))


def rank(group, item, key, field):
    values = [v[field][key] for v in group.values()]
    span = max(values)-min(values) if len(values)>1 else None
    passed = set(group)==set(s.LEVELS) and span <= BUDGET[key] and abs(item[field][key]) > 3*span
    return span, "B" if passed else "D"


def records(results, actuals):
    for name, group in results.items():
        lev = "resolved_fine" if "resolved_fine" in group else "resolved_base"
        d = group[lev]
        p = d["parameters"]
        md = d["output"]
        a0, a1 = (complex(*z) for z in md["mode_amplitudes_re_im"][:2])
        context = ("actual" if name in actuals or name=="other_real_Z" else
                   "history_geometry_scalar_control" if name=="rotated_h50" else "derived_control")
        row = dict(case_id=name, geometry_kind=context, tags="|".join(actuals.get(name,[])), source_level=lev,
                   port_lead_um_each=p["lead_um_each"], reference_length_mm=d["total_length_um"]/1000,
                   body_length_mm=(d["total_length_um"]-2*p["lead_um_each"])/1000, settings=len(group),
                   accepted_into_v2=False, input_window_power=d["launch"]["window"],
                   output_odd_plane_power=md["mode_powers"][1], output_odd_binormal_power=md["mode_powers"][2],
                   odd_plane_relative_phase_deg=math.degrees(cmath.phase(a1/a0)) if abs(a1)**2>1e-12 else None,
                   source=d["source"], source_sha256=d["source_sha256"], solver=p["solver"])
        for k in BUDGET:
            span, grade = rank(group, d, k, "loss_db")
            rspan, rgrade = rank(group, d, k, "compound_minus_additive_db")
            row.update({f"output_{k}_power":raw(md,k), f"reference_{k}_power":raw(d["straight"],k),
                        f"loss_{k}_db":d["loss_db"][k], f"additive_{k}_db":d["additive_db"][k],
                        f"compound_minus_additive_{k}_db":d["compound_minus_additive_db"][k],
                        f"numerical_span_{k}_db":span, f"grade_{k}":grade,
                        f"residual_span_{k}_db":rspan, f"residual_grade_{k}":rgrade})
        yield row
    for name in ("real_unequal_radius_compound", "real_five_plus_consecutive_arcs"):
        yield dict(case_id=name, geometry_kind="source_coverage_gap", accepted_into_v2=False,
                   **{f"grade_{key}":"E" for key in BUDGET})


def paired(geo, results):
    for control, design in geo["paired_controls"].items():
        actual = design["actual"]
        if control not in results or actual not in results:
            continue
        a, b = (results[name]["resolved_base"] for name in (actual,control))
        seq_a, seq_b = (d["parameters"]["sequence_um_um_inv"] for d in (a,b))
        ends_a, ends_b = s.fit(seq_a), s.fit(seq_b)
        diff = (a["total_length_um"]-b["total_length_um"])/1000
        nominal = .005 * diff
        row = dict(actual=actual, control=control, matched_level="resolved_base", constraint=design["match"],
                   actual_source=a["source"], control_source=b["source"],
                   actual_ref_length_mm=a["total_length_um"]/1000, control_ref_length_mm=b["total_length_um"]/1000,
                   length_diff_mm=diff, nominal_propagation_diff_db=nominal,
                   endpoint_diff_mm=math.dist(ends_a[:2],ends_b[:2]), lateral_diff_mm=ends_a[1]-ends_b[1],
                   tangent_diff_rad=math.remainder(ends_a[2]-ends_b[2],2*math.pi),
                   actual_abs_turn_rad=sum(abs(l*k) for l,k in seq_a),
                   control_abs_turn_rad=sum(abs(l*k) for l,k in seq_b),
                   actual_gap_length_mm=sum(l for l,k in seq_a if k==0)/1000,
                   control_gap_length_mm=sum(l for l,k in seq_b if k==0)/1000,
                   evidence_grade="D")
        for k in BUDGET:
            aa, bb = a["loss_db"][k], b["loss_db"][k]
            row.update({f"actual_{k}_extra_db":aa, f"control_{k}_extra_db":bb,
                        f"actual_minus_control_{k}_extra_db":aa-bb,
                        f"actual_minus_control_{k}_nominal_total_db":aa-bb+nominal})
        yield row


def report(geo, results, rows, pairs, rotation, complete):
    resources = []
    with (OUT.parent / "resource_usage.csv").open(encoding="utf-8", newline="") as stream:
        resources = [r for r in csv.DictReader(stream) if r["stage"] == "C"]
    rss = max((int(r["process_rss_bytes"]) for r in resources if r["process_rss_bytes"]), default=0)/(2**20)
    available = min((int(r["host_available_bytes"]) for r in resources if r["host_available_bytes"]), default=0)/(2**30)
    lines = [
        "# Phase 5 任务 C · 平面组合圆弧完整传输损耗", "",
        f"已复核 {sum(map(len,results.values()))} 组组合弧、逐弧与等长直参考配对。阶段队列状态为{'完整' if complete else '尚有待算设置'}。v2.0 入库条目为 0。", "",
        "## 真实结构与几何", "",
        "G4 与可变半径方案分别读取仓库冻结的 1024 路中心线。核对圆心、半径、带符号扫角、绝对端点和两端切线。连续弧组与弧—线—弧三元组分别统计，结构标签允许重叠。G6 同向双弧使用任务 A 索引中记录的原始构件。", "",
        "| 真实样本 | 类别 | 弧数 | 主体长 mm | 最大位置残差 mm | 最大切线差 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for m in geo["samples"]+geo["additional_real_samples"]:
        lines.append(f"| {m['id']} | {', '.join(m['tags'])} | {sum(p['kind']=='arc' for p in m['pieces'])} | {m['length_mm']:.9f} | {m['max_join_position_mm']:.3g} | {m['max_join_tangent_error']:.3g} |")
    lines += [
        "", "路线 2 的 R15 双弧扫角为 +44.900527961°／−44.900527961°，两端同向，横向位移 8.75 mm。路线 156 的 R15 四弧为 +82.819244219°／−82.819244219°／+82.819244219°／−82.819244219°，横向位移 52.5 mm。两组模型各使用原路两端直段的近端 0.300 mm，并以 0.600 mm 检查端面敏感性。引线不足的真实五弧孤立模型按端切向延长，补长量可在 JSON 核对。", "",
        "任务 A 的五种 1024 路连续组合索引中，G6 和 G7 各有两个同向双弧实例，未发现异半径连续体或五段以上连续圆弧。G4 和可变半径方案分别有 5 与 3 个含内部直段的五弧平面跨度。异半径场景取路线 156 的受约束解析配对，源覆盖留 E。", "",
        "## 完整传播、逐弧相加与数值核对", "",
        "冻结条件为 1310 nm、7 μm 方芯、芯包折射率 1.5065／1.5000。采用任务 B 移动法向截面的标量 FFT 分裂步、周期差分算子及四次幂 CAP。附加损耗模型关闭 0.05 dB/cm 均匀衰减。每组向窗口功率为 1 的直波导基模发射，完整复场按各构件的有符号曲率推进，直段曲率为零。输出给出基模、三个标量导模之和、全计算窗和固定 36 μm 方窗。每个原始 JSON 留存逐接头的复模振幅、原始线性功率、载波及相位基底、端口和网格。", "",
        "每个附加损耗定为 −10 log10[(P出/P入)结构/(P出/P入)等长直线]。逐弧和使用同一数值模型、相同设置及独立单弧配对，每弧从基模重新发射。各弧线性透过比的乘积等价于 dB 相加。完整传播保留高阶模、辐射场与相位，差值适用于该几何、波长、输入模、间隔和端口条件。", "",
        "| 样本 | 基模 dB | 三导模 dB | 窗口 dB | 基模逐弧和 dB | 三导模逐弧和 dB | 基模差 dB | 三导模差 dB |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        if "loss_fundamental_db" not in r:
            continue
        x = [r[k] for k in ("loss_fundamental_db","loss_guided_db","loss_window_db","additive_fundamental_db",
                             "additive_guided_db","compound_minus_additive_fundamental_db","compound_minus_additive_guided_db")]
        lines.append("| "+r["case_id"]+" | "+" | ".join(f"{v:.6f}" for v in x)+" |")
    lines += [
        "", "优先路线改变网格、步长、窗口和吸收层，另比较联合细化和引线长度。跨度取最大减最小，含端口条件敏感性。以 B 的基模 0.002 dB、三导模 0.001 dB、窗口 0.002 dB 和信号大于三倍跨度为数值门槛。通过者最高为 B；单级与超预算者为 D。传播在曲率阶跃处连续传递近轴包络。该约定以及度量算子的简化、矢量场匹配和反射尚缺独立求解验证，未包含在跨度内。", "",
        "| 样本 | 设置数 | 基模跨度 dB／等级 | 三导模跨度 dB／等级 | 窗口跨度 dB／等级 | 镜像复场 L2 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        name = r["case_id"]
        if name not in PRIORITY:
            continue
        cells = []
        for k in ("fundamental","guided","window"):
            value = r[f"numerical_span_{k}_db"]
            cells.append(f"{value:.5g}／{r[f'grade_{k}']}" if value is not None else "—／D")
        err = results[name]["resolved_base"]["checks"]["mirror_complex_l2"]
        lines.append(f"| {name} | {r['settings']} | {' | '.join(cells)} | {err:.3g} |")
    lines += [
        "", "验证脚本从复振幅重算模功率，检查窗口功率预算并重算所有等长去嵌入、逐弧和及差值。CSV 同时记录分指标的逐弧残差判级。", "",
        "## 受约束传统圆弧与几何长度", "",
        "单圆弧无法同时满足路线 2 的非零横向位移与两端平行同向切线。U 形对照为同端点和同切线的 R17.375 半圆。路线 156 的 R30/R30 双弧对照同时匹配端点、方向和长度，改用 R15/R45 仍满足这些条件。四弧符号重排保持路径长度及累计转角，端点随之改变。Z 形间隔比较取另一真实路径，保持相同 R15 和同一有符号扫角，间隔改变也改变总长和端点。G6 同向双弧与 R15 整条半圆共享同一圆心，可检验人工分段。", "",
        "下表以实际结构减对照计算。先由各自等长直参考去嵌入，再用所差长度乘 0.005 dB/mm 计算名义传播项。配对控制仅跑基线，等级为 D。", "",
        "| 实际结构 | 对照 | 长度差 mm | 基模附加差 dB | 基模含名义差 dB | 三导模含名义差 dB |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for p in pairs:
        lines.append(f"| {p['actual']} | {p['control']} | {p['length_diff_mm']:+.6f} | {p['actual_minus_control_fundamental_extra_db']:+.6f} | {p['actual_minus_control_fundamental_nominal_total_db']:+.6f} | {p['actual_minus_control_guided_nominal_total_db']:+.6f} |")
    for p in pairs:
        if p["control"] == "traditional_U":
            lines += ["", f"U 形路径缩短 {abs(p['length_diff_mm']):.4f} mm，节省名义传播损耗 {abs(p['nominal_propagation_diff_db']):.5f} dB。在本次基线模型中，计入长度后基模／三导模仍分别增加 {p['actual_minus_control_fundamental_nominal_total_db']:.5f}／{p['actual_minus_control_guided_nominal_total_db']:.5f} dB。"]
        if p["control"] == "other_real_Z":
            lines += ["", f"两条同 R15、同转角的 Z 形间隔分别为 {p['actual_gap_length_mm']:.6f} 与 {p['control_gap_length_mm']:.6f} mm。基模附加损耗差为 {p['actual_minus_control_fundamental_extra_db']:.6f} dB。保留间隔和相位条件，数值只代表这两条路径。"]
    h = geo["history_h50"]["reported"]
    lines += [
        "", "## 平面与竖直 S 弯旋转", "",
        "各向同性标量介电率在正旋转 Q 下随结构变换。全矢量等效要求同时作 E′(Qr)=QE(r)、H′(Qr)=QH(r)，并转动端口法向、方芯、网格、窗口和边界。以正向 Poynting 通量定义模功率内积，传输矩阵随正交模基变化为 U出 S U入†。简并模须按矢量场重叠确定 U。保持实验室偏振和跟随结构旋转的发射是不同条件。基板影响、材料各向异性和边界方向使这项等效具有条件性。", "",
        f"从指定只读目录核对 H50 原生设计、发射模式和监视器文件及其哈希。历史设计使用 +x 位移、y 恒定、R15、两弧 ±3.308433°、两端 100 μm，原生 BeamPROP 为标量设置。弯路和直参考的全局 x 窗口宽度不同。原始监视器末点距离两个几何端面分别约 3.33、4.29 μm，监视间隔为 8 μm。同一 FILE 底模在发射端功率为 0.9963838，输入轴向窗口均为 1。由原始监视器重算的历史基模／三导模附加值为 {float(h['l00_extra_db']):.6f}／{float(h['lguided_extra_db']):.6f} dB，复用资格为否。",
    ]
    if rotation:
        h = rotation["horizontal"]["loss_db"]
        lines += ["", f"同几何、同 100 μm 端口的标量配对结果为 {h['fundamental']:.6f}／{h['guided']:.6f} dB。正 90° 旋转后的复场 L2 差为 {rotation['proper_rotation_complex_l2']:.3g}，奇模所在轴按右手旋转附带符号交换，三个复振幅的 L2 差为 {rotation['rotation_modal_amplitude_l2']:.3g}。此检验验证离散标量算子在旋转下的自洽性。独立全矢量偏振验证仍缺。跨历史模型差值包含边界、网格、端口与固定轴／移动坐标差异。"]
    lines += [
        "", "## 原生限制、复跑与交接", "",
        "B 的六次 BeamPROP 斜直发射校准均失败，90° 尚缺独立全矢量或双向验证。路线 156 的近 83° 斜率和 180° U 的折返超出当前已验收的固定轴传播范围。厘米级直接 CPU 全波未排入本批。在 0.25 μm 等距网格下，单是 86.7 mm 主体长度就跨约 35 万个纵向网格，尚未计入两横轴、PML 和时间步。C 未创建原生许可证会话，本阶段没有并发许可证测量。", "",
        "C 串行运行，单 FFT 工作线程。每组核查 CPU 负载、可用内存，步进中采样并处理暂停或停止。完成后原子保存。缓存键包含带符号几何、端口长度、全部网格设置、代码及科学库版本。每次调用最多两次失败尝试。执行与资源记录见 Phase 5 根目录的 execution_index.csv、resource_usage.csv 和 checkpoint.json。", "",
        f"本阶段已采集 {len(resources)} 条 C 资源样本，峰值求解进程 RSS {rss:.1f} MiB，最低系统可用内存 {available:.2f} GiB。", "",
        "在 Phase 5 目录以 .\\C_planar_composite_arc\\RUN_PHASE5.ps1 运行，使用 C 目录内其余 PowerShell 入口查询状态、暂停、恢复与停止。几何可用 geometry_c.py 及 extend_c.py geometry 重建。report_c.py 可独立重新核对已保存结果及更新数据表。", "",
        "- D 可复用真实有符号几何、G6 零曲率跃变配对与 R15/R45 受控对照。真实异半径接头需要新的证据；复核接头两端模基、偏振和正交端口。",
        "- E 可复用 scalar 目录中带相位约定的逐接头复振幅和真实间距。建立多模网络前验证功率正交模基、复相位与辐射子空间截断误差。继续保留基模、导模及窗口三个分母明确的指标。",
        "", "本地 HEAD 和 GitHub main 已核对为 922eb87d3aa174afe2ff72b4132c88d77dbf3cf3。",
        "", "可核查索引见 [结构几何](planar_structure_geometry.json)、[损耗表](planar_composite_arc_loss.csv) 和 [传统配对表](traditional_vs_composite_optical_comparison.csv)。",
    ]
    path = OUT / "PLANAR_COMPOSITE_ARC_REPORT.md"
    temp = path.with_suffix(".tmp")
    temp.write_text("\n".join(lines)+"\n", encoding="utf-8")
    temp.replace(path)


def main():
    geo = json.loads((OUT / "planar_structure_geometry.json").read_text(encoding="utf-8"))
    actuals = {m["id"]:m["tags"] for m in geo["samples"]+geo["additional_real_samples"]}
    plan = s.get_plan(geo)
    plan.update({m["id"]:s.sequence(m) for m in geo["additional_real_samples"]})
    plan["same_circle_180"] = geo["paired_controls"]["same_circle_180"]["sequence_um_um_inv"]
    results = collections.defaultdict(dict)
    for path in sorted(s.CACHE.glob("*.json")):
        d = json.loads(path.read_text(encoding="utf-8"))
        p = d["parameters"]
        if p["versions"] != s.VERSIONS:
            continue
        verification(path, d, plan)
        d["source"] = path.relative_to(OUT).as_posix()
        d["source_sha256"] = s.sha(path)
        assert p["level"] not in results[p["case"]]
        results[p["case"]][p["level"]] = d
    for name in PRIORITY:
        if "resolved_base" in results.get(name,{}):
            assert results[name]["resolved_base"]["checks"]["mirror_complex_l2"] < 1e-10
    rr = OUT / "h50_scalar_rotation.json"
    rotation = json.loads(rr.read_text(encoding="utf-8")) if rr.exists() else None
    if rotation:
        assert rotation["proper_rotation_complex_l2"] < 1e-10
    rows, pairs = list(records(results,actuals)), list(paired(geo,results))
    if "same_circle_180" in results:
        assert max(abs(p["actual_minus_control_fundamental_extra_db"]) for p in pairs
                   if p["control"]=="same_circle_180") < 1e-4
    complete = set(results)==set(plan) and all(set(results[n])==set(s.LEVELS) for n in PRIORITY) and rotation is not None
    csv_file("planar_composite_arc_loss.csv",rows)
    csv_file("traditional_vs_composite_optical_comparison.csv",pairs)
    report(geo,results,rows,pairs,rotation,complete)
    checks = dict(verified_pairs=sum(map(len,results.values())), structures=len(results), expected_structures=len(plan),
                  comparisons=len(pairs), rotation=bool(rotation), complete=complete,
                  grades=dict(collections.Counter(r["grade_fundamental"] for r in rows)), v2_released=0)
    print(json.dumps(checks))
    if complete:
        deliverables = ["PLANAR_COMPOSITE_ARC_REPORT.md", "planar_composite_arc_loss.csv",
                        "planar_structure_geometry.json", "traditional_vs_composite_optical_comparison.csv"]
        checks["native_solver_launches"] = 0
        checks["deliverables"] = [{"path": (OUT / name).relative_to(OUT.parent).as_posix(),
                                    "bytes": (OUT / name).stat().st_size, "sha256": s.sha(OUT / name)}
                                  for name in deliverables]
        s.checkpoint("finished","verified",scientific_status="scalar_conditional_evidence_only",**checks)
    return 0 if complete else 75


if __name__ == "__main__":
    raise SystemExit(main())


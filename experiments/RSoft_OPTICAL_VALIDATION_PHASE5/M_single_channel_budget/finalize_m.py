"""Publish the verified M report, N input contract, and M checkpoint."""
from collections import Counter
import csv
import json
import os
from pathlib import Path

from build_budget import OUT, PHASE, atomic_json, log, now, processes, queue_lock
from budget_model import sha

RELEASE = "SINGLE_CHANNEL_LOSS_MODEL_REPORT.md"
MODE_FIELDS = ("M0_to_M0", "M0_to_same_pol_guided3", "M1_to_same_pol_guided3",
               "M2_to_same_pol_guided3", "vector_fund_to_guided6")


def render_report(v, res, state):
    with (OUT / "loss_component_coverage.csv").open(encoding="utf-8", newline="") as stream:
        coverage = {(r["scheme"], r["component"], r["denominator_kind"]): r for r in csv.DictReader(stream)
                    if r["scenario"] == MODE_FIELDS[0]}
    layouts = tuple(v["same_layer_unique_pair_events"])
    tables = []
    for name in layouts:
        def count(component, unit, field):
            return coverage[name, component, unit][field] or "—"

        def cov(component, field, unit="route_incidence"):
            return f"{count(component, unit, field)}/{count(component, unit, 'denominator')}"

        f = v["A_scoped_db_by_layout_and_scalar_mode"][name + "/" + MODE_FIELDS[0]]
        g = v["A_scoped_db_by_layout_and_scalar_mode"][name + "/" + MODE_FIELDS[1]]
        tables.append(f"| {name} | {count('nominal_propagation_geometry', 'physical_routes', 'denominator')} "
                      f"| {cov('single_arc', 'conditional_B')} | {cov('compound_arc', 'conditional_B')} "
                      f"| {cov('lift', 'qualified_A')} | {cov('same_layer_crossing', 'conditional_B')} "
                      f"| {cov('proximity_transfer', 'conditional_B', 'unique_pair_intervals')} "
                      f"| {f['min']:.3f} / {f['median']:.3f} / {f['max']:.3f} "
                      f"| {g['min']:.3f} / {g['median']:.3f} / {g['max']:.3f} |")
    table = "\n".join(tables)
    delta = v["legacy_G4"]["old_engineering_minus_M_scoped_dB"]
    reason = v["local_eligibility_reasons"]
    c = v["component_counts"]
    distinct_cross = sum(v["same_layer_unique_pair_events"].values())
    cold_seconds = res["wall_s"]
    return f"""# M · 单通道光学损耗预算

## 结果

九个有三维几何的方案共 **{v['route_count']:,} 条实路线**，每路输出五个模式场景，共 {v['physical_mode_rows']:,} 条实路线场景。已确认 {c['lift/A']:,} 个完整升降的孤立标量 A 级适用行、{c['single_arc/B']:,} 个单弧和 {c['compound_arc/B']} 个组合弧的 B 级工程匹配。{distinct_cross:,} 个同层唯一交叉有 {2 * distinct_cross:,} 条逐路记录，其中 {c['same_layer_crossing/B']:,} 条保留同求解器 H 节点插值的 B 级候选。符合 H 精确 A 节点和实际端口条件的逐路交叉为 0 条。整路预算验收为 0/{v['route_count']:,}，整路损耗与不确定度字段均保留空值。M 的正式 v2.0 新增入库为 0 条。

| 方案 | 实路线 | 单弧 B/全部 | 组合弧 B/全部 | 升降 A/全部 | 同层交叉 B/逐路记录 | 近邻 B/唯一对区间 | 基模小计最小/中位/最大 (dB) | 三模小计最小/中位/最大 (dB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{table}

表内小计为名义传播与有适用条件的 A 级局部项之和。分母为 0 表示结构已知不适用，覆盖率留空。512_E0 缺物理 Z 和可逐路验收的三维路线清单，登记 0/512 的几何覆盖及五条方案占位。512_best 与 512_E4 是同源别名。512_E1–E3 的三维路线与同层交叉分母可用，L 的 105 μm 近邻枚举分母仍缺。模态和工程情景的完整分母、缺失原因与出处均在覆盖 CSV。 [逐路预算](board_per_route_loss_v2.csv) · [覆盖表](loss_component_coverage.csv)

## 区间与去嵌

每条路线按递增站位 $s$ 定义端口与结构区间。三维直段用欧氏距离，平面圆弧用 $R|\\theta|$，等半径反曲率双弧升降用 $2R\\theta$。升降的独立复算从总竖向位移和水平投影反解 $\\theta$。名义传播损耗用 $0.005\\,\\mathrm{{dB/mm}}\\times L_{{3D}}$ 计算一次。材料虚部、波长和截面沿用对照来源定义。名义系数未做制备测量或模式相关重估。

局部附加损耗采用 $-10\\log_{{10}}[(P_{{out}}/P_{{in}})_{{structure}}/(P_{{out}}/P_{{in}})_{{straight}}]$。对照与结构使用匹配的三维长度、输入模态和端口口径；导模集合先求线性功率和。M 的组件表给出去嵌站位、原始区间和证据行。独立应收费区间为互斥的半开区间。相邻平面弧组成一个最大连续区间，组内弧与接头由完整组合拥有。完整升降拥有两段弧、反曲率中点及配对计算所包含的端面转换。直段分隔的多级结构留独立几何区间，跨间隙模式演化保留未覆盖。结构体的沿程区间与算例端口外引线分别记录。圆弧候选的实路线映射证明体几何等价，端口环境仍沿用各自局部试验限定。

同层交叉仅在直线—直线、同层、5°–30° 标量适用域内做 H 匹配。按 H 的 $26/\\tan\\theta$ μm 半窗口在两条路线分别检查有限直线端口支持，邻近交叉以最宽 H 半窗口保守筛查。精确节点允许 $10^{{-6}}$° 的存储差，两个 A 节点间的线性 dB 内插维持 B 级。曲线或混合结构、超角度、端口跨界和交互窗冲突分别保留原由。其中 {reason['same_layer_crossing/real_curvature_or_mixed_geometry_requires_J_controls']:,} 条为曲线或混合几何，{reason['same_layer_crossing/H_angle_outside_A_scalar_domain']:,} 条为高角度或超域。H 的曲线外推未进入算式。

交叉与近邻的同一事件只允许一种功率记账。在装配显式功率算子的场景，保留端口功率已包含分流，独立插损扣减必须让位于该算子。M 未装配绝对方向算子。近邻区间、K 叠加检查和未匹配交叉没有计费权。未计费的近邻区间可与几何组件重叠，其覆盖率与压力测试仍有分母。 [逐路组件与证据](route_component_intervals.csv) · [冻结几何索引](../00_audit/REAL_GEOMETRY_REQUIREMENTS.csv)

## 端口、模式与 B–L 证据

- **B/C**。R15 单弧只读取 2°、5°、90° 的收敛标量候选。组合只匹配两处冻结 G4 完整结构。路线 2 的两弧基模附加量为 0.0956933 dB，路线 156 的四弧基模附加量为 0.2231682 dB。两者均为 B 级局部候选，计一次并保留其直线对照。 [单弧](../B_planar_single_arc/B_STAGE_SUMMARY.md) · [组合弧](../C_planar_composite_arc/PLANAR_COMPOSITE_ARC_REPORT.md)
- **D/E**。静态曲率重叠与间隔再耦合是机制证据。D 的重叠未独立解决反射和辐射，完整结构的内部接头沿用结构拥有关系。E 的基模退耦和再生说明不同端口间距会改变整链输出。基模输入和多阶入射应各自使用适用的逐模列。 [曲率接头](../D_curvature_transition/CURVATURE_TRANSITION_REPORT.md) · [模式演化](../E_mode_evolution/MODE_EVOLUTION_AND_RECOUPLING_REPORT.md)
- **F**。继承 R15、相切反曲率双弧的 50、100、150、200、250、300、350、400、450、700 μm 离散 A 节点。上/下镜像仅用于理想方芯、均匀包层、对应标量端口和基模激励时的局部功率。F 原有网格、步长、窗口、边界与配对功率保留在证据行。 [升降原始功率](../F_s_bend_extension/frozen_A_raw_power.csv) · [F 适用条件](../F_s_bend_extension/S_BEND_DATABASE_EXTENSION_REPORT.md)
- **G/H/I**。H 的同偏振三个空间模投影与 FullWAVE 六个矢量模的绝对功率各有独立口径。G 的绝对功率验收未通过，I 的 P3/P4 绝对方向串扰覆盖仍缺。H 的 5.7021485° 独立点与邻点插值的基模差约 0.02037 dB，三模约 0.00170 dB，说明数值格点误差和内插模型差应各自报告。 [G 校准](../G_fullwave_power_normalization/FULLWAVE_POWER_NORMALIZATION_REPORT.md) · [H 收敛](../H_crossing_loss_convergence/CROSSING_LOSS_CONVERGENCE_REPORT.md) · [I 方向端口](../I_directional_crossing_crosstalk/DIRECTIONAL_CROSSING_CROSSTALK_REPORT.md)
- **J**。G4 事件 581 的两种入射端口设置分别给出 0.07432 dB 和 0.49954 dB 的基模表观损耗。配对孤立曲线控制、输入模组成、切向和输出位置共同影响去嵌。J 的曲线配对差及候选保留为局部诊断，正式曲线交叉项仍缺。 [J 端口灵敏度](../J_real_geometry_crossing/REAL_GEOMETRY_CROSSING_REPORT.md)
- **K**。G4/417 上 341→342 的路由站位相距 402.710 μm。基线 m0 联合相对于分离计算的残差为 +0.03559 dB，试过的设置为 +0.02936 至 +0.04248 dB。联合块和组成交叉属于备选的同一物理区间。K 的同位置 m1 与 m2 注入三模保留的联合局部超额分别为 1.52103 和 0.35011 dB。数字沿用各自 R0 参考，适用范围限对应几何、窗口、方向和模态。通用间距规则与跨布局整链仍缺。 [K 联合对照](../K_multiple_crossing/MULTIPLE_CROSSING_INTERACTION_REPORT.md) · [局部候选](engineering_diagnostics.csv)
- **L**。六布局有 328,404 个唯一近邻区间和 656,808 条逐路记录。417 个 B 级条目是假设孤立、同向、相位匹配且仅一路基模激励的局部反事实估计，覆盖 0.127%。其中 404 个与其他近邻区间同时存在，13 个在 L 的筛查范围内未见第三路。绝对方向覆盖为 0/328,404。局部压力功率、外推 D 和多路链替代结果保留源表，逐路绝对转移与串扰留缺。 [L 交接](../L_interlayer_proximity/M_HANDOFF.json) · [L 区间](../L_interlayer_proximity/board_proximity_events.csv)

五个逐路场景是 M0→M0、M0→M0+M1+M2、M1→M0+M1+M2、M2→M0+M1+M2、六矢量模口径。三空间模仅指对应固定偏振下的保留集合。局部 M0 参考因子的 dB 和仅表示预算已覆盖的孤立结构。M1/M2 保留名义传播与局部证据缺项，FullWAVE 的名义路径列仅供几何参考，矢量光学小计和完整功率均留缺。

## 不确定度与工程压力

各局部 A 行保留试算观察量。传播与 A 级局部小计的观察区间采用已知局部数值观测量绝对和的对称包络。观察值的 RSS 同步保留为算术参考。B 维持独立小计和样本内数值量。相关性、几何/边界模型差、H 插值误差的整路分配、近邻校准和名义材料离散度均无充分证据，因此未合成整路标准差、区间或严格上界。

两档压力情景各覆盖六布局 {v['engineering_pressure_defined_routes']:,}/{v['route_count']:,} 条实路线，并对五种模式口径分别保留覆盖分母和缺失原因。每路先取无 A/B 局部结果的几何筛查窗与全部 L 近邻区间的沿程并集。以并集的连通组数 $n$ 和总长 $\\ell$（mm）定义两档**附加量**。低档为 $0.01n+0.0001\\ell$ dB，高档为 $0.05n+0.001\\ell$ dB。两个系数是敏感度试算假设。重复、重叠和同时近邻在同一连通组只产生一个固定压力项。物理 Z 或近邻事件分母缺失时保留压力数值缺项。完整预算、A 小计与工程压力互相独立。 [不确定度表](loss_uncertainty_budget.csv)

## 独立验收与复算

- 按走线声明与原始几何记录分别合计 {v['route_count']:,} 条 3D 路线，最大差 {v['geometry_max_independent_length_difference_mm']:.3g} mm。逐路检查平面弧完全由唯一完整结构拥有，所有带数值的局部区间互斥。
- 独立复算证据表线性比和输出账本，局部 dB 差最大 {v['max_linear_ratio_excess_reconstruction_difference_db']:.3g} dB。逐路验收 35,840 个实路线场景、5 个 E0 占位、全部覆盖率和压力并集，另通过 6 个用例，含显式分流去重、导模线性求和、两级再耦合与空值。
- G4 的 1,024 条历史路线中，名义传播与 FINAL 的最大差 {v['legacy_G4']['propagation_max_difference_db']:.3g} dB，A 级升降复算最大差 {v['legacy_G4']['lift_max_difference_db']:.3g} dB。历史工程总量减本次名义加 A 局部小计的最小/中位/最大差分别为 {delta['min']:.6f} / {delta['median']:.6f} / {delta['max']:.6f} dB。差值主要用于追踪历史代理项与当前小计的定义变化。
- 复算入口为本目录的 `RUN_PHASE5.ps1`。独立验收可单独运行 `python -B verify_budget.py`。源 SHA-256、测试、输出摘要、阶段本地导出与日志均随案存放。阶段输入仅取指定原件根的历史证据或已归档派生结果。GitHub main、本地 HEAD 和本地 origin/main 核对到 `922eb87d3aa174afe2ff72b4132c88d77dbf3cf3`。 [源清单](source_manifest.json) · [复算证据](M_verification.json)

本次 M 主构建为前台后处理，单布局工作进程，实测约 {cold_seconds:.2f} s。CPU {res['sample_count']} 个 0.5 s 采样，均值 {res['cpu_mean_pct']:.2f}%，峰值 {res['cpu_peak_pct']:.1f}%，达到 80% 为 {res['samples_at_or_over_80_pct']} 次。可用 RAM 最低 {res['minimum_available_ram_bytes']/2**30:.2f} GiB，进程 RSS 峰值 {res['peak_process_rss_bytes']/2**20:.1f} MiB，磁盘可用量最低 {res['minimum_disk_free_bytes']/2**30:.2f} GiB。后处理批次本身较短，因此采用单工作进程，桌面响应未做定量测时。RSoft 启动 0 个，许可证请求 0 个，队列锁在验收和归档后释放。布局输入与输出按哈希缓存，检查点逐布局原子落盘，同一输入键的布局失败最多再试一次。N 的数据契约已写入本目录，N 未启动。 [资源日志](resource_usage.csv) · [执行索引](execution_index.csv) · [N 输入契约](N_HANDOFF.json)
"""

def handoff(v, state):
    return {
        "schema": "phase5_M_to_N/1.0",
        "from_stage": "M", "target_stage": "N", "target_stage_started": False,
        "source_commit": "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3",
        "source_manifest": "source_manifest.json", "input_key": state["input_key"],
        "v2_admitted_new_rows": 0,
        "nominal": {
            "wavelength_nm": 1310, "core_um": [7, 7], "n_core": 1.5065, "n_clad": 1.5,
            "radius_min_mm": 15, "layer_pitch_um": 50, "occupancy_width_um": 50,
            "alpha_nominal_db_per_mm": 0.005, "board_mm": [150, 150, 1],
            "rsoft_version": "2020.03", "material_basis": "nominal simulation conditions",
        },
        "inputs": {
            "per_route": "board_per_route_loss_v2.csv",
            "local_owner_intervals": "route_component_intervals.csv",
            "coverage": "loss_component_coverage.csv",
            "uncertainty": "loss_uncertainty_budget.csv",
            "local_engineering_advisories": "engineering_diagnostics.csv",
            "one_to_two_route_near_intervals": "../L_interlayer_proximity/board_proximity_events.csv",
            "near_single_input_local_B_counterfactual": "../L_interlayer_proximity/mapping/board_parallel_mapping.csv",
            "J_oriented_port_geometry": "../J_real_geometry_crossing/geometry_inventory.csv",
            "K_joint_controls": "../K_multiple_crossing/joint_comparison.csv",
            "geometry_records": "../00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
            "independent_acceptance": "M_verification.json",
        },
        "keys_and_units": {
            "route_row_key": ["scheme", "route_id", "scenario"],
            "local_owner_key": ["scheme", "route_id", "component_id"],
            "crossing_pair_key": ["scheme", "pair_event_id"],
            "L_pair_key": ["scheme", "event_id"],
            "crosswalk": "A crossing IDs and L event IDs are separate namespaces. Join interaction representations with verified route-side and oriented station/primitive pairs before assigning a shared owner.",
            "route_coordinates": "s in mm along the increasing actual 3-D centerline, [0,path_length_3d_mm]. Use reverse traversal only with oriented port data and explicit ordering.",
            "geometry_scope": "Body station window, plus source-specific model leads where documented. Distinguish geometric proximity windows from calibrated input/output port planes.",
            "layout_aliases": {"512_best": "512_E4"},
            "unavailable_geometry": ["512_E0"],
            "L_denominator_unavailable": ["512_E0", "512_E1", "512_E2", "512_E3"],
            "power": "linear, referenced to total power at the input modal port in an explicitly declared basis",
            "insertion_loss": "dB via -10*log10 of positive matched-reference through power ratio",
        },
        "mode_contract": {
            "candidate_scenarios": MODE_FIELDS,
            "scalar_basis": ["M0", "M1", "M2"],
            "scalar_basis_detail": "Fixed polarization with a fundamental and two orthogonal odd spatial modes in declared local port frames. Track the bend-plane and orthogonal axes through rotations and mirrors.",
            "vector_basis": "six_EH_flux_normalized_modes_PENDING_CALIBRATION",
            "column_metadata": ["layout", "event_id", "traversal", "input_route", "input_port",
                                "input_mode", "output_route", "output_port", "output_mode",
                                "port_axes_and_polarization", "reference_plane",
                                "raw_linear_power", "reference_linear_power",
                                "normalization", "accounting_owner", "source_path_and_sha256",
                                "evidence_grade", "numerical_and_model_uncertainty", "qualification_state"],
            "column_acceptance": "Use only calibrated, comparable ports and a declared common basis. Verify signal floor, reciprocity only where supported, passivity and column closure. A sum of three reported powers is not an input column with missing elements filled.",
            "HOM_status": "No route-applicable full columns. E/K diagnostic power is local; an absent column propagates unknown.",
            "crossing_and_near_absolute_status": "Directional receiving-port and six-vector absolute calibration missing.",
        },
        "accounting": {
            "propagation": "Per edge attenuation 10^(-alpha_nominal_db_per_mm * edge_3D_mm/10). All edge lengths add to complete 3D centerline length. Apply coefficient once.",
            "structure": "Full arc group or full lift owns its internal segments/joints. Preserve structure IDs and ensure all numerically priced support intervals are mutually exclusive.",
            "scalar_through": "M local de-embedded forward contrasts are selected reported observables. A and B have separate fields. They are not multi-mode matrices or absolute board powers.",
            "explicit_transfer": "When a compatible explicit operator owns the event, its retained power already represents the removal to other outputs. Do not add an independent debit for the same event. An accepted complete joint operator replaces the component operators on its support.",
            "unknown_overlap": "Retain the conflict and unavailable event ownership. When branch/re-entry physics is missing, preserve unknown increments or execute a separately labeled proxy.",
            "reference": "Use matched straight reference for M isolated excess. J/K curved isolated-routing R0 comparisons retain their own counterfactual and may not be treated as straight-reference absolute route terms.",
            "closure": "Separate fundamental receiver, same-polarization guided3, other ports/directions, known radiation/reflection and unresolved residual. Do not normalize an incomplete row to unit power or assign its residual to a named channel.",
        },
        "missing_policy": {
            "csv_blank": "unknown, unavailable or inapplicable as stated in scope_reason/unsupported_reason, never numeric zero",
            "json_null": "same policy as CSV blank",
            "zero": "legal only when supported value is actually zero, or as an explicit qualified count",
            "zero_denominator": "ratio null because structurally not applicable",
            "unknown_denominator": "denominator and ratio null because geometry or mapped scope is unavailable",
            "valid_subtotals": "Keep nominal-only and covered local A scopes identifiable. Never report a full route or board result while required functions or propagating columns are missing.",
            "engineering": "Maintain B diagnostics, D measurement floors and user-selected sensitivity scenarios independently. Do not promote samples or the pressure dB increment into strict bounds, nominal complete losses, or official v2.",
        },
        "verified_counts": {"routes": v["route_count"], "physical_mode_rows": v["physical_mode_rows"],
                            "near_pair_intervals": sum(v["near_unique_pair_intervals"].values()),
                            "near_local_B_pairs": sum(v["near_local_B_pairs"].values()),
                            "near_absolute_qualified_pairs": v["near_calibrated_absolute_pairs"],
                            "engineering_pressure_defined_routes": v["engineering_pressure_defined_routes"],
                            "full_route_budget_rows": 0},
    }


def status():
    try:
        with queue_lock():
            available = True
    except OSError:
        available = False
    path = OUT / "checkpoint.json"
    record = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    return {"stage": "M", "state": record.get("status", "not_started"),
            "shared_queue_lock_available": available, "solver_processes": processes(),
            "completed_layouts": sum(x.get("status") == "completed" for x in record.get("layouts", {}).values()),
            "N_started": record.get("N_started", False)}


def finalize():
    with queue_lock():
        assert not processes()
        local_path = OUT / "checkpoint.json"
        global_path = PHASE / "checkpoint.json"
        v = json.loads((OUT / "M_verification.json").read_text(encoding="utf-8"))
        res = json.loads((OUT / "resource_summary.json").read_text(encoding="utf-8"))
        state = json.loads(local_path.read_text(encoding="utf-8"))
        phase = json.loads(global_path.read_text(encoding="utf-8-sig"))
        assert v["status"] == "passed_independent_csv_and_rule_verification"
        assert all(state["artifacts"].get(name) == digest == sha(OUT / name)
                   for name, digest in v["hashes_checked"].items())
        assert res["native_launches"] == 0
        dst = OUT / RELEASE
        tmp = dst.with_suffix(".md.tmp")
        tmp.write_text(render_report(v, res, state), encoding="utf-8")
        os.replace(tmp, dst)
        atomic_json(OUT / "N_HANDOFF.json", handoff(v, state))
        outputs = ("board_per_route_loss_v2.csv", "loss_component_coverage.csv",
                   "loss_uncertainty_budget.csv", RELEASE, "M_verification.json", "N_HANDOFF.json")
        relative = OUT.name + "/"
        mark = dict(stage="M", status="verified_scoped_partial_budget", updated_utc=now(),
                    queue_status="foreground_batch_closed", native_launches=0, remaining=[],
                    solver_pids=[], N_started=False, v2_admitted_new_rows=0,
                    complete_budget_rows=0, routes=v["route_count"], scenarios=5,
                    report=relative + RELEASE, verification=relative + "M_verification.json",
                    handoff=relative + "N_HANDOFF.json", output_sha256={name: sha(OUT / name) for name in outputs})
        state.update(mark)
        atomic_json(local_path, state)
        phase["task_M"] = mark
        atomic_json(global_path, phase)
        log("M", "verified", state["input_key"], 0, "six rule tests; 35,840 physical mode rows; queue idle")
    closure = status()
    assert closure["shared_queue_lock_available"] and not closure["solver_processes"]
    print(json.dumps(closure, indent=2))


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("--status", action="store_true")
    args = cli.parse_args()
    if args.status:
        print(json.dumps(status(), indent=2))
    else:
        finalize()

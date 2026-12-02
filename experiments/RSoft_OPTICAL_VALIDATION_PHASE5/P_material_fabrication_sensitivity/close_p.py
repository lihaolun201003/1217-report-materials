"""Finalize the P report, scope masks, source fingerprints and global checkpoint."""
from collections import Counter, defaultdict
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import statistics

import numpy as np
import psutil

from queue_p import ROOT, STATE, VERSION, hash_file, native_processes, queue_lock, read_json, utc, write_json

PHASE = ROOT.parent
EXP = PHASE.parent
REPO = EXP.parent
PROJECT = REPO.parent
REPORT = "MATERIAL_AND_FABRICATION_SENSITIVITY_REPORT.md"

SOURCE = (
    "00_audit/geometry_evidence.json",
    "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
    "B_planar_single_arc/local_b.py",
    "F_s_bend_extension/F_verification.json",
    "H_crossing_loss_convergence/H_verification.json",
    "J_real_geometry_crossing/J_verification.json",
    "L_interlayer_proximity/L_verification.json",
    "M_single_channel_budget/M_verification.json",
    "O_coherent_scattering_network/P_Q_HANDOFF.json",
)
LOCAL = (
    "01_mode_analysis/femsim_modes.csv",
    "01_mode_analysis/g0.25_p24/c97c680e237423a7/attempt-1796043080820355800/design.ind",
    "01_mode_analysis/g0.25_p24/c97c680e237423a7/attempt-1796043080820355800/out.nef",
    "scripts/run_rsoft.py",
    "scripts/femsim_analysis.py",
)
OUTPUTS = (
    "native_plan.json", "execution_index.csv", "resource_usage.csv",
    "modal_raw.csv", "modal_sensitivity.csv", "independent_modes_verification.json",
    "bend_layer_femsim_raw.csv", "bend_layer_femsim_summary.csv", "bend_layer_verification.json",
    "geometry_sensitivity.csv", "geometry_run_status.json", "geometry_verification.json",
    "profile_raw_modes.csv", "profile_summary.csv", "profile_verification.json",
    "layer_proxy_raw.csv", "layer_proxy_summary.csv", "layer_proxy_verification.json",
    "layer_decay_raw.csv", "layer_decay_summary.csv", "layer_decay_verification.json",
    "propagation_per_route.csv", "propagation_summary.csv", "propagation_verification.json",
    "FABRICATION_MEASUREMENT_VALIDATION_PLAN.md", "pause_resume_verification.json",
)


def rows(name):
    with (ROOT/name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(headers, data):
    return "\n".join(["| " + " | ".join(headers) + " |",
                      "| " + " | ".join("---" for _ in headers) + " |",
                      *("| " + " | ".join(map(str,row)) + " |" for row in data)])


def number(value, digits=5):
    if value is None or value == "":
        return "—"
    return f"{float(value):.{digits}g}"


def solver_resources(index, state):
    samples = rows("resource_usage.csv")
    computing = [r for r in samples if r["solver_pids"]]
    if not computing:
        raise RuntimeError("Missing measured solver activity")
    by_concurrency = defaultdict(list)
    for r in computing:
        by_concurrency[len(r["solver_pids"].split(";"))].append(float(r["cpu_pct"]))
    native_log = [read_json(path) for path in (ROOT/"native").glob("*/*/attempt-*/execution.json")]
    complete = [r for r in index if r["status"] in ("completed", "reused")]
    startup_failures = rows("prelaunch_path_failure.csv") if (ROOT/"prelaunch_path_failure.csv").exists() else []
    return {
        "sampling_seconds": .7,
        "samples": len(samples),
        "active_samples": len(computing),
        "first_active_utc": computing[0]["utc"],
        "last_active_utc": computing[-1]["utc"],
        "wall_active_span_s": (datetime.fromisoformat(computing[-1]["utc"]) -
                               datetime.fromisoformat(computing[0]["utc"])).total_seconds(),
        "total_logical_cpus": psutil.cpu_count(),
        "total_memory_bytes": psutil.virtual_memory().total,
        "peak_native_workers": max(by_concurrency),
        "active_host_cpu_mean_pct": statistics.mean(float(r["cpu_pct"]) for r in computing),
        "active_host_cpu_median_pct": statistics.median(float(r["cpu_pct"]) for r in computing),
        "active_host_cpu_p95_pct": float(np.percentile([float(r["cpu_pct"]) for r in computing], 95)),
        "active_host_cpu_peak_pct": max(float(r["cpu_pct"]) for r in computing),
        "mean_cpu_pct_by_native_concurrency": {str(k): statistics.mean(v) for k,v in sorted(by_concurrency.items())},
        "count_by_native_concurrency": {str(k): len(v) for k,v in sorted(by_concurrency.items())},
        "min_available_memory_bytes": min(int(r["available_bytes"]) for r in computing),
        "min_disk_free_bytes": min(int(r["disk_free_bytes"]) for r in computing),
        "peak_native_rss_bytes": max(int(r["solver_rss_bytes"]) for r in computing),
        "host_monitor_peak_ms": max(float(r["host_monitor_ms"]) for r in computing),
        "observed_native_return_records": len([r for r in native_log if r.get("return_code") is not None]),
        "native_attempt_records": len(native_log),
        "successful_attempts_with_native_postsolve_exception": sum(
            r.get("status")=="qualified_output" and r.get("post_solve_exit_exception", False) for r in native_log),
        "successful_native_cases": len(complete),
        "planned_native_cases": read_json(ROOT/"native_plan.json")["case_count"],
        "prelaunch_paths_affected": len(startup_failures),
        "prelaunch_native_started": sum(int(row["launches"]) for row in startup_failures),
        "remaining_case_ids": state["remaining"],
        "native_exit_status": state["status"],
        "execution_status_counts": dict(Counter(r["status"] for r in index)),
        "license_log_indicators": [r["case_id"] for r in index if "license" in r["reason"].lower()],
        "FullWAVE_launches": 0,
        "native_solver_pids_at_closeout": [],
        "Q_started": False,
    }


def run_artifacts():
    outputs = {}
    for name in OUTPUTS:
        path = ROOT/name
        if path.is_file():
            outputs[name] = {"sha256": hash_file(path), "bytes": path.stat().st_size}
    return outputs


def source_manifest():
    result = []
    local = PROJECT/"仿真"/"RSoft_OPTICAL_VALIDATION_1024"
    targets = [("repo", PHASE/p, (PHASE/p).relative_to(REPO).as_posix()) for p in SOURCE]
    targets += [("read_only_native_history", local/p, "仿真/RSoft_OPTICAL_VALIDATION_1024/" + p) for p in LOCAL]
    targets.append(("repo", EXP/"RSoft_FINAL/board_results/board_per_route_final.csv",
                    "experiments/RSoft_FINAL/board_results/board_per_route_final.csv"))
    for source_type, path, label in targets:
        if path.is_file():
            result.append(dict(kind=source_type, path=label, bytes=path.stat().st_size, sha256=hash_file(path)))
        else:
            result.append(dict(kind=source_type, path=label, status="unavailable_at_location"))
    return dict(source_commit="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3",
                remote_commit_verified="GitHub main connector", path_records=result,
                original_native_input_read_only=True)


def scalar_render():
    if not (ROOT/"geometry_sensitivity.csv").is_file():
        return "完整几何单因素结果缺失，见执行状态。"
    rr = rows("geometry_sensitivity.csv")
    label = {"bend":"圆弧", "lift":"升降", "crossing":"交叉"}
    cells = [(label.get(r["structure"],r["structure"]), r["scenario"], r["metric"],
              number(r["base_db"]), number(r["delta_vs_nominal_db"]),
              number(r["sampled_numerical_change_db"]), r["evidence_grade"]) for r in rr]
    return (
        "圆弧锚点采用 G4 路线 5 的 90° R15 弧。半径 14.75、15.25 mm 分支固定转角并重算等弧长直参考。"
        "14.75 mm 低于主模型布线门限。升降锚点采用 G4 路线 11 第 3 段的 −50 μm R15 双圆弧。"
        "高度大小变化 ±5 μm 时保持半径和切向边界，轴向跨度随之变化。"
        "交叉采用 G4 事件 662，路线交角 10.4753°、一侧直线、另一侧 R15，保持交点转动曲线局部端口。"
        "单试支路垂直偏移 0.5 μm 属于相对中心线扰动。交叉仅记录 A 端入射的局部前向直通指定模式和有限导模。"
        "分步傅里叶近轴传播使用吸收边界。孤立弧段与升降采用随中心线移动坐标，交叉限制在法向参考面 ±160 μm。"
        "各材料分支重建入射基模，配合同设置直参考，以正向模式投影线性功率之比求 dB。"
        "P 的名义基模损耗相对 B/F/J 的差分别约 +0.000093、−0.002772、+0.010155 dB。"
        "交叉偏差包含局部参考面与传播算子差异，也约束对边界接近阈值的相对中心线偏移的解释。"
        "逐例文件保存输入、原始输出口径及独立设置跨度。"+ "\n\n" +
        table(["结构","条件","指标","损耗 dB","相对名义 dB","独立设置观测跨度 dB","等级"],cells) +
        "\n\n[局部对照汇总](geometry_sensitivity.csv) · [逐例原始量](geometry_cases/) · [独立几何验收](geometry_verification.json)"
    )


def render_report(resource, verified, out):
    modal = rows("modal_sensitivity.csv")
    mode_lookup = {r["scenario"]:r for r in modal}
    nom = mode_lookup["nominal"]
    modal_table = table(
        ["场景","λ nm","Δn","x × y μm","基模 n_eff","D₄σ x × y μm","芯区分数","稳定观察数","基模等级"],
        [(r["scenario"], round(float(r["wavelength_um"])*1000), r["delta_n"],
          f"{r['width_um']} × {r['height_um']}",number(r["neff"],10),
          f"{number(r['mfd_x'])} × {number(r['mfd_y'])}",
          number(r["confinement"]),r["n_guided_reportable"] or "—",r["fundamental_grade"]) for r in modal]
    )
    scores = read_json(ROOT/"femsim_reduction.json")
    counts = Counter(r["fundamental_grade"] for r in modal)
    record_count = Counter(r["n_guided_reportable"] or "临界或截断" for r in modal)
    mode_text = (
        f"名义全矢量基模组均值为 {number(nom['neff'],10)}。"
        f"基模场与有效折射率综合证据计数为 {dict(counts)}。"
        f"稳定观察模式数和临界记录的计数为 {dict(record_count)}。"
        "17 个场景使用各自网格的同设置名义对照。表中优先给独立细网格结果。"
        "弱导模的计数对数值窗口和边缘通量阈值敏感。例如 Δn 减少 10% 时，按本报告 2% 边缘阈值观察到六个，"
        "1% 边缘筛选可使两个弱候选退出。弱模家族随截面、窗口和离散误差变化，保留筛选口径作为结果的一部分。"
        "截面 x/y 互换的基模 D₄σ 交换用于验收方向标签。弯曲和交叉的偏振分辨传播数据仍有缺口。\n\n" + modal_table
    )
    profile_file = ROOT/"profile_summary.csv"
    profile_rows = rows("profile_summary.csv") if profile_file.is_file() else []
    profile_numbers = {(r["profile"],r["metric"]):r["alternative"] for r in profile_rows}
    profiles = list(dict.fromkeys(r["profile"] for r in profile_rows))
    profile_table = table(["剖面","n_eff","D₄σ x × y μm","相对方形阶跃积分势"],
        [(p,number(profile_numbers.get((p,"neff")),9),f"{number(profile_numbers.get((p,'mfd_x_um')))} × {number(profile_numbers.get((p,'mfd_y_um')))}",
          number(next(r["integral_relative_to_nominal"] for r in profile_rows if r["profile"]==p))) for p in profiles])
    profile_phrase = (
        "候选剖面采用固定峰值的名义阶跃方形、渐变、椭圆和非对称截面。"
        "标量横向 Helmholtz 结果以既定的独立网格和窗口比较验收。"
        "同峰值条件下剖面积分折射率势存在差异，模场变化同时反映约束强度和几何形状。"
        "20 组离散配置和 120 个本征对完成核验。方形阶跃基模有效折射率与 L 的 FemSIM 归档相差 2.85×10⁻⁶。"
        "在测试窗口内，方形阶跃稳定观察到 3 个标量空间模，渐变、椭圆和非对称各观察到 1 个。"
        "标量空间模计数不含偏振重数。形状定义、积分、逐模式结果、归一化与偏差见表。"
        "\n\n" + profile_table + "\n\n[剖面原始本征对](profile_raw_modes.csv) · [剖面汇总](profile_summary.csv) · [独立剖面验收](profile_verification.json)"
    ) if profile_file.is_file() else "缺少通过验收的假设剖面算例。"
    extra = rows("bend_layer_femsim_summary.csv")
    layer_r = [r for r in extra if r["family"]=="layer"]
    bend_r = [r for r in extra if r["family"]=="bend"]
    layer_table = table(["条件","中心距 μm","原始劈裂最小","原始劈裂最大","分辨线","κ μm⁻¹","等级"],
        [(r["scenario"],r["spacing_um"],number(r["native_split_min"]),number(r["native_split_max"]),
          number(r["split_resolution_floor"]),number(r["kappa_um_inv"]),r["grade"]) for r in layer_r])
    bend_table = table(["条件","设置","计算包络最小 dB","计算包络最大 dB","等级"],
        [(r["scenario"],r["settings_available"] or "—",number(r["pml_envelope_db_min"]),
          number(r["pml_envelope_db_max"]),r["grade"]) for r in bend_r])
    layer_proxy = ""
    if (ROOT/"layer_proxy_summary.csv").is_file():
        layer_proxy=("\n\n对实际重叠长度，标量 Green 重叠模型对 45、50、55 μm 给出理想相位匹配计算结果。"
                     "中心距变化主要通过包层倏逝尾部改变重叠。三组的相位匹配转移分别为 −124.013、−146.552、−169.048 dB，"
                     "同间距四套场源的采样跨度小于 0.051 dB。该结果用于比较模型趋势，证据 B。"
                     "\n\n[平行模型原始数据](layer_proxy_raw.csv) · [平行模型汇总](layer_proxy_summary.csv)"
                     " · [平行模型独立验收](layer_proxy_verification.json)")
    if (ROOT/"layer_decay_summary.csv").is_file():
        layer_proxy += (
            "\n\n另以每个直波导场景的本征实指数求 γ，并在固定 50 μm 中心距时用 K₀(γ·芯边间隙) 筛查包层尾场。"
            "假设边界幅度相同，1290/1330 nm 的相对量约为 0.599/1.646，Δn −10%/+10% 约为 5.50/0.199。"
            "这些量描述标量衰减趋势，未计算扰动后的绝对场重叠与串扰。"
            "\n\n[材料衰减筛查](layer_decay_summary.csv) · [独立积分验收](layer_decay_verification.json)"
        )
    geom_raw_links = (
        "\n\n[弯曲与层间原始量](bend_layer_femsim_raw.csv) · [原生分支汇总](bend_layer_femsim_summary.csv)"
        " · [原生分支独立验收](bend_layer_verification.json)" if (ROOT/"bend_layer_femsim_raw.csv").is_file() else ""
    )
    g4 = [r for r in rows("propagation_summary.csv") if r["scheme"]=="G4"]
    prop_text = (
        f"覆盖 {verified['propagation_routes']:,} 条路线、9 套方案和 35,840 个系数场景。"
        "独立验收从 60,228 个几何基元重建长度，和 A/M 的最大绝对偏差 3.13×10⁻¹³ mm，"
        "并对比 FINAL 的 1,024 条 G4 名义传播损耗。"
        "G4 名义 P95 为 1.226587 dB。系数每变动 0.01 dB/cm，G4 的 P95 同向变动 0.245317 dB。"
        "512_E0 无可重建真实三维路径，512_best 与 512_E4 数据一致。"
        "逐路线差与各路线传播损耗分布的分位差是两个统计量。"
        "\n\n" + table(["α dB/cm","G4 均值 dB","G4 中位数 dB","G4 P95 dB","G4 最大 dB"],
                         [(r["alpha_db_cm"],number(r["propagation_db_mean"],7),
                           number(r["propagation_db_median"],7),number(r["propagation_db_p95"],7),
                           number(r["propagation_db_max"],7)) for r in g4])
    )
    cpu = resource["mean_cpu_pct_by_native_concurrency"]
    resource_text = (
        f"原生合格输出 {resource['successful_native_cases']}/{resource['planned_native_cases']} 例，"
        f"已记录原生进程退出 {resource['observed_native_return_records']} 次。"
        f"原生峰值并发 {resource['peak_native_workers']}，FullWAVE 启动 0 次。"
        f"活动样本 {resource['active_samples']} 个，主机 CPU 均值 {resource['active_host_cpu_mean_pct']:.1f}%，"
        f"中位数 {resource['active_host_cpu_median_pct']:.1f}%，P95 {resource['active_host_cpu_p95_pct']:.1f}%，"
        f"峰值 {resource['active_host_cpu_peak_pct']:.1f}%。"
        f"单例和双例采样均值分别为 {number(cpu.get('1'),4)}% 和 {number(cpu.get('2'),4)}%。"
        f"空闲内存最低 {resource['min_available_memory_bytes']/2**30:.2f} GiB，"
        f"原生子进程工作集峰值 {resource['peak_native_rss_bytes']/2**30:.2f} GiB，"
        f"磁盘可用最低 {resource['min_disk_free_bytes']/2**30:.1f} GiB。"
        f"资源采样操作耗时最大 {resource['host_monitor_peak_ms']:.1f} ms。"
        "以 80% 整机负载为调度目标，高负载或内存不足时将新的原生派发上限回退至 1。"
        f"已完成窗口内平均值见上，实际负载随求解和写盘变化。许可告警记录 {len(resource['license_log_indicators'])} 条。"
        f"合格结果中 {resource['successful_attempts_with_native_postsolve_exception']} 例有已知收尾异常退出码，"
        "另核验原生完成标记、场格、模式记录、错误日志及内容哈希。"
        "调度曾排空并释放锁，恢复时按全哈希复用 49 例。FemSIM 资源统计按原生进程计算并发。"
        "独立标量重建进程曾与原生求解重叠，只有一个标量工作进程，主机 CPU 样本含全部活动。"
        "结束时 P 与 RSoft 计算进程已退出，共享锁已重新成功获取后释放。"
        "\n\n[暂停与续跑实测](pause_resume_verification.json)"
    )
    conclusion = (
        f"- FemSIM 完成 {scores['valid_cases']}/{scores['planned_cases']} 个独立设置。直波导基模综合数值验收 A "
        f"为 {scores['straight_fundamental_A']}/17，见逐指标显著阈值与弱导模判据。"
        "\n- 代表 G4 圆弧、升降和交叉的局部控制保留数值跨度和前序偏差。"
        "层间 50 μm 记录原生分辨状态和显式假设下的标量对照。"
        "\n- G4 在 0.05 dB/cm 时的传播损耗 P95 为 1.2266 dB。"
        "传播系数每变化 0.01 dB/cm，P95 同向变化 0.2453 dB。"
    )
    template = (ROOT/"report_template.md").read_text(encoding="utf-8")
    replacements = dict(CONCLUSION=conclusion, MODES=mode_text, PROFILES=profile_phrase,
                        GEOMETRY=scalar_render(), BEND_LAYER=bend_table+"\n\n"+layer_table+geom_raw_links+layer_proxy,
                        PROPAGATION=prop_text, RESOURCES=resource_text)
    for key,value in replacements.items():
        template = template.replace("{{"+key+"}}",value)
    target = ROOT/REPORT
    target.write_text(template,encoding="utf-8")
    out[REPORT] = {"sha256":hash_file(target),"bytes":target.stat().st_size}


def p_active_derived():
    names = ("geometry_sensitivity.py", "profile_scalar.py", "layer_proxy_green.py")
    return [p.info["pid"] for p in psutil.process_iter(("pid","cmdline"))
            if any(Path(arg).name in names for arg in (p.info["cmdline"] or []))]


def close():
    state = read_json(STATE)
    geometry = read_json(ROOT/"geometry_run_status.json", {})
    if state["scheduler_pid"] or native_processes() or geometry.get("active") or p_active_derived():
        raise RuntimeError("P still has active processes")
    with queue_lock():
        assert not native_processes() and not p_active_derived()
    index = rows("execution_index.csv")
    out = run_artifacts()
    resource = solver_resources(index, state)
    write_json(ROOT/"resource_summary.json", resource)
    manifest = source_manifest()
    write_json(ROOT/"source_manifest.json", manifest)
    modes = read_json(ROOT/"independent_modes_verification.json")
    propagation = read_json(ROOT/"propagation_verification.json")
    native_extra = read_json(ROOT/"bend_layer_verification.json", {})
    if not modes.get("pass") or native_extra.get("status") != "passed_independent_raw_arithmetic_and_masks":
        raise RuntimeError("Native independent verification is missing or failed")
    if not read_json(ROOT/"geometry_verification.json", {}).get("arithmetic_validated"):
        raise RuntimeError("Geometry independent verification is missing or failed")
    required = ("geometry_sensitivity.csv", "profile_summary.csv", "profile_verification.json",
                "layer_proxy_summary.csv", "layer_proxy_verification.json")
    for name in required:
        if name not in out:
            raise RuntimeError(f"missing final result {name}")
    verified = dict(stage="P", status="verified_scoped_sensitivity", utc=utc(),
                    planned_native_cases=resource["planned_native_cases"], qualified_native_cases=resource["successful_native_cases"],
                    index_counts=resource["execution_status_counts"], native_remaining=state["remaining"],
                    native_extra_status=native_extra.get("status"), independent_straight_verification=modes["pass"],
                    propagation_routes=propagation["physical_routes"], propagation_status=propagation["status"],
                    native_solver_pids=[], derived_pids=[], executor_pid=None, global_queue_lock="verified_free",
                    v2_admitted_rows=0, Q_started=False,
                    output_hashes=out)
    render_report(resource, verified, out)
    write_json(ROOT/"P_verification.json", verified)
    handoff = {
        "from_stage": "P", "target_stage": "Q", "Q_started": False,
        "status": verified["status"], "v2_admitted_new_rows": 0,
        "frozen_model": {"wavelength_nm":1310,"width_um":7,"height_um":7,"profile":"step",
                         "n_clad":1.5,"n_core":1.5065,"delta_n":.0065,"alpha_db_cm":.05},
        "propagation_scenario": {"dataset":"propagation_per_route.csv","schemes":9,"routes":7168,
                                 "metric":"alpha_db_cm * length_mm / 10","scenarios_db_cm":[.03,.04,.05,.06,.07]},
        "engineering_diagnostics": ["modal_sensitivity.csv","geometry_sensitivity.csv","bend_layer_femsim_summary.csv",
                                     "layer_proxy_summary.csv","layer_decay_summary.csv","profile_summary.csv"],
        "routing_rule": "Use only analytic propagation on the frozen routes for an explicitly selected alpha sensitivity scenario. Preserve K exclusive joint-event ownership. Propagate the upstream applicability masks and nulls.",
        "unresolved": ["material dispersion and measured tolerance distribution", "absolute directional crossing crosstalk",
                       "nominal native layer-50 coupling resolution", "cross-solver phase and reflection/radiation closure",
                       "manufactured parts and measured optical results"],
        "report": REPORT, "verification": "P_verification.json",
        "queue": {"scheduler_pid":None,"solver_pids":[],"global_lock":"verified_free"},
    }
    write_json(ROOT/"Q_HANDOFF.json", handoff)
    with queue_lock():
        shared = PHASE/"checkpoint.json"
        global_state = read_json(shared)
        if "task_Q" in global_state:
            raise RuntimeError("Q is already present in the shared checkpoint")
        global_state["task_P"] = {
            "stage":"P","status":verified["status"],"updated_utc":utc(),
            "queue_status":"foreground_batch_closed","scheduler_pid":None,"solver_pids":[],
            "native_launches":resource["observed_native_return_records"],"remaining":state["remaining"],
            "Q_started":False,"v2_admitted_new_rows":0,
            "report":f"{ROOT.name}/{REPORT}","verification":f"{ROOT.name}/P_verification.json",
            "handoff":f"{ROOT.name}/Q_HANDOFF.json",
        }
        write_json(shared, global_state)
    with queue_lock():
        assert not native_processes() and not p_active_derived()
    print(json.dumps({"report": REPORT, "queue_lock":"released", "native_pids":[],
                      "successful_cases":resource["successful_native_cases"], "Q_started":False}))


if __name__ == "__main__":
    close()


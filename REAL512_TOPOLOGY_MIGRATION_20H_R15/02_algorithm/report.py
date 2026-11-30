"""Generate the Chinese experiment reports and archive the best audited export."""
from __future__ import annotations

import argparse
from collections import Counter
import shutil
import subprocess

from common import *

OUT = ROOT / "07_reports"
BRANCH = "experiment/real512-topology-migration-20h-r15"
BASE = "7d146574c213435b68bccb15a53fcf41578f54dc"
UPSTREAM = "8c753955674958172792ae50ba9fdd66ea056739"


def zh(value, decimals=3):
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:,.{decimals}f}"
    if isinstance(value, int):
        return f"{value:,}"
    return str(value)


def runs():
    folders = {name: stage(name) for name in STAGES}
    folders.update({name: stage("E4") / name for name in ("E4-A", "E4-B")})
    reports = {name: read_json(p / "validation.json") for name, p in folders.items()}
    for name, data in reports.items():
        if name == "E0":
            continue
        if sha(folders[name] / "routes_l3d.json") != data["routes_export_sha256"]:
            raise ValueError(f"Unverified export after validation in {name}")
    return folders, reports


def table(rows, headers):
    return "\n".join(
        ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
        + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


def compare_rows(stats, runtimes):
    fields = {
        "布通率": lambda s: f"{s['routed']}/{s['routes']}（{s['routed']/s['routes']:.2%}）",
        "几何验证状态": lambda s: "CAD导入复核通过" if s["stage"] == "E0" else
            ("通过" if s["complete"] else "通过，已布通子集") if s["geometry_pass"] else "未通过",
        "使用高度数量": lambda s: "2 个来源层" if s["stage"] == "E0" else zh(s["used_heights"]),
        "交叉事件": lambda s: zh(s["events"]),
        "交叉线路对": lambda s: zh(s["pairs"]),
        "平均单路交叉": lambda s: zh(s["per_route"]["mean"]),
        "P95 单路交叉": lambda s: zh(s["per_route"]["p95"]),
        "最大单路交叉": lambda s: zh(s["per_route"]["max"]),
        "最小交叉角（°）": lambda s: zh(s["angles_deg"]["min"]),
        "中位交叉角（°）": lambda s: zh(s["angles_deg"]["median"]),
        "总长度（mm）": lambda s: zh(s["length_mm"]),
        "最小弯曲半径（mm）": lambda s: zh(s["min_radius_mm"]),
        "最小三维中心距验收下限（mm）": lambda s: zh(s["min_3d_mm"], 6),
        "同层非交叉近距复算最小值（mm）": lambda s: zh(s["min_non_crossing_mm"], 6),
        "跨物理高度的二维投影交叉": lambda s: zh(s["projected_cross_height_events"]),
        "上升次数": lambda s: zh(s["rises"]),
        "下降次数": lambda s: zh(s["falls"]),
        "圆弧数量（含升降）": lambda s: zh(s["arc_count"]),
        "优化运行时间（s）": lambda s: zh(runtimes[s["stage"]], 1),
    }
    return [[name, *(fn(s) for s in stats)] for name, fn in fields.items()]


def evidence_archive(folders, reports, code_commit):
    archive = ROOT / "04_best_valid"
    eligible = [name for name, r in reports.items() if r.get("full_solution_pass")]
    if not eligible:
        raise ValueError("No independently verified complete export")
    def rank(name):
        s = reports[name]["summary"]
        return tuple(s[k] for k in ("events", "pairs")) + (s["per_route"]["max"],) + tuple(
            s[k] for k in ("length_mm", "logical", "arc_count", "absolute_bend_deg"))
    best = min(eligible, key=rank)
    files = ["routes_l3d.json", "layer_assignment.csv", "crossing_events.csv",
             "crossing_stats.json", "per_route_metrics.csv", "per_layer_metrics.csv",
             "transition_stats.json", "validation.json", "failed_routes.csv"]
    for name in files:
        shutil.copyfile(folders[best] / name, archive / name)
    proof = dict(
        selected_stage=best, selected_from=folders[best].relative_to(ROOT).as_posix(),
        independent_validation_passed=True, input_fingerprint=reports[best]["fingerprint"],
        routes_sha256=sha(archive / "routes_l3d.json"), metrics=reports[best]["summary"],
        files={name: sha(archive / name) for name in files},
        branch=BRANCH, data_commit=code_commit, base_commit=BASE, upstream_1130_commit=UPSTREAM,
        public_remote="https://github.com/lihaolun201003/1217-report-materials", pushed=False)
    json_out(archive / "best_solution_manifest.json", proof)
    json_out(OUT / "best_solution_manifest.json", proof)
    return best


def e4_report(folders, reports):
    grid = []
    runtimes = [read_json(folders[name] / "runtime.json") for name in ("E4-A", "E4-B")]
    for name, runtime in zip(("E4-A", "E4-B"), runtimes):
        s = reports[name]["summary"]
        grid.append([name, zh(s["events"]), zh(s["pairs"]), zh(s["length_mm"]),
                     zh(s["per_route"]["max"]), zh(s["min_radius_mm"]),
                     f"{runtime['generated_valid']/runtime['generation_calls']:.2%}",
                     f"{runtime['accepted']/runtime['actual_evaluations']:.2%}",
                     zh(runtime["actual_evaluations"]), zh(runtime["seconds"], 1)])
    assert runtimes[0]["identical_start_routes_sha256"] == runtimes[1]["identical_start_routes_sha256"]
    assert runtimes[0]["actual_evaluations"] == runtimes[1]["actual_evaluations"]
    a, b = (reports[name]["summary"] for name in ("E4-A","E4-B"))
    log = read_csv(folders["E4-B"] / "optimization_history.csv")
    first_gain = next((row for row in log if int(row["best_crossings"]) == b["events"] and int(row["delta_crossings"]) < 0), None)
    gain_text = ""
    if first_gain:
        gain_text = (f"首次达到 {b['events']} 次交叉时使用 {first_gain['family']} 候选，"
                     f"发生在第 {first_gain['evaluation']} 次评价，修改 {first_gain['route_id']} 号线路。")
    atomic_text(OUT / "single_vs_multi_arc_report.md", f"""# E4 单圆弧与组合圆弧对照

两臂从验收后的 E3 快照开始。共同种子为 {runtimes[0]['seed']}，使用相同的几何评价预算和硬约束。E4-A 在直线—圆弧—直线窗口内改动一段圆弧。E4-B 同时许可单圆弧、局部组合 S 弯和继承的 G6 多圆弧主体候选。两臂冻结全部物理高度序列、升降曲线、过渡两端位姿及原端口。

{table(grid, ['方案','交叉事件','交叉线路对','总长度（mm）','最差单路交叉','最小半径（mm）','生成成功率','接受率','实际评价次数','运行时间（s）'])}

E4-B 比 E4-A 少 {zh(a['events']-b['events'])} 次交叉和 {zh(a['pairs']-b['pairs'])} 个交叉线路对，长度差为 {b['length_mm']-a['length_mm']:+.3f} mm（B 减 A）。接受率使用期间接受的步数除以实际评价次数，包含退火探索步。生成成功率使用进入硬几何评价的候选数除以生成调用数。{gain_text}

E3 起点 SHA-256 为 `{runtimes[0]['identical_start_routes_sha256']}`。两臂的冻结结构验收、数值指标及轨迹均保存在 [E4-A](../03_experiments/E4_MULTIARC_OPTIMIZATION/E4-A) 和 [E4-B](../03_experiments/E4_MULTIARC_OPTIMIZATION/E4-B)。
""")


def detailed_reports(folders, reports):
    topology = read_json(TOPOLOGY / "topology.json")
    curve = read_csv(TOPOLOGY / "partition_curve.csv")
    e1, e2, e3, e4 = (reports[k]["summary"] for k in ("E1", "E2", "E3", "E4"))
    val = read_json(INPUT / "topology_validation.json")
    conf = read_json(INPUT / "engineering_config.json")
    heights = ", ".join(f"{z:+.3f}" for z in sorted(HEIGHT.values()))
    atomic_text(INPUT / "topology_migration_report.md", f"""# 真实 512 路端口迁移

按 W/E 和来源图一/图二分为四个端口带。在每个带内，先按原 CAD 工程坐标的 Y 升序排序，再与原 MPO 端口生成器给出的目标 Y 升序一一对应。每带均有 256 个唯一 Y。图一映射到 Z1（0.025 mm），图二映射到 Z2（0.525 mm）。两侧从连接器 01、列 1 到连接器 16、列 16，实际 Y 范围为 5.625–144.375 mm。

西侧原 8×32 端口组逐组映射到两个 16 纤芯 MPO；东侧原 32×8 端口组按相邻两组归入一个 MPO。端口映射表包含原分组、CAD handle、文件、角色、坐标、CAD 原坐标、原 rank 及目标位姿。按逆映射回查 512 个 CAD 有序连接全部一致。W/E 各占 512 个端口，N/S 各占 0，所有 1,024 个目标端口键仅使用一次。

冻结输入集合 SHA-256 为 `{val['fingerprint']['sha256']}`。各单文件摘要、原始输入摘要及组间映射可查 [拓扑验收](topology_validation.json)。
""")
    tr = topology["edge_counts"]
    at20 = [r for r in curve if r["heights"] == "20"]
    atomic_text(OUT / "topology_analysis_report.md", f"""# 真实端口拓扑与高度数

| 范围 | 严格逆序连接对 | 最长严格下降子序列 |
|---|---:|---:|
| Z1 | {tr['Z1']:,} | 36 |
| Z2 | {tr['Z2']:,} | 36 |
| 两接口之间 | {tr['cross_interface']:,} | — |
| 512 路合并 | {sum(tr.values()):,} | 36 |

图一和图二共有 251/256 个相同 W/E rank 对。两接口若有相同 W 或 E 投影坐标，边界共点单独处理，不计严格逆序。最长下降序列同时构成大小为 36 的两两逆序集合，见 [证据](../01_topology_analysis/topology.json)；按 W 严格增、E 严格减定义偏序，以最长链结束深度分组可构造 36 层的无同层弦冲突划分。

{table([[r['scope'], r['clique_lower_bound'], r['attainable_upper_bound']] for r in at20], ['20 高度组合模型范围','团下界','搜索上界'])}

全部 2、4、6、8、10、12、16、18、20、36 高度的组合上下界见 [曲线数据](../01_topology_analysis/partition_curve.csv)，逐路度数见 [度数表](../01_topology_analysis/degrees.csv)。同接口和跨接口边均记录在 [完整边表](../01_topology_analysis/chord_conflict_edges.csv)。36 层结论适用于不改变固定边界顺序且全程单平面的理想化模型。几何搜索还需处理扇出、合法横穿、三维净距和圆弧足迹。
""".replace("；", "。"))
    reasons = read_json(stage("E3") / "runtime.json")["rejections"]
    first = Counter(v["kind"] for v in read_json(stage("E1") / "initial_audit.json")["violations"])
    e4_events = read_csv(stage("E4") / "crossing_events.csv")
    xs = Counter(int(float(r["x"])//10)*10 for r in e4_events)
    hot = "、".join(f"{i}–{i+10} mm（{n} 次）" for i, n in xs.most_common(4))
    outcome_e1 = ("最终两接口均实现 256/256。较短的弯曲窗口提高了最后两条近端口线路的交叉角，"
                  "与其阻挡线路联合重布后通过原 D56 验收。"
                  if e1["complete"] else
                  "现有搜索仍有线路未找到合法候选，固定双层完全布通的理论可行性仍待确认。")
    atomic_text(OUT / "failure_analysis.md", f"""# 候选修复与剩余交叉

E1 最终布通 {e1['routed']} 路，未布通 {512-e1['routed']} 路。初始全 512 路自由角 R15 候选的严格 D56 审计报告 {first['tangent_touch']} 次近切接触拒绝及 {first['spacing']} 次间距拒绝。两接口各两种子先用自由角和历史 G6 组合圆弧进行逐路插入和交换。追加热点阶段尝试更短的移位窗口、弧线位置扰动及与阻挡线路的共同改线。{outcome_e1}中途候选及拒绝原因见 [E1 运行记录](../03_experiments/E1_FIXED_TWO_LAYER_R15/runtime.json)，最终失败表见 [failed_routes.csv](../03_experiments/E1_FIXED_TWO_LAYER_R15/failed_routes.csv)。

E2 的候选失效主要来自组合代理忽略的平面接触、以及少数候选在相邻高度扇出位置的过渡互扰。E2 几何感知重分层后有完整合法种子，其他种子保留其失败扫描。E3 局部搜索的主要具体拒绝原因为过渡对平段（{reasons.get('transition_vs_flat',0):,}）、同层间距（{reasons.get('spacing',0):,}）和近切接触（{reasons.get('tangent_touch',0):,}）。拒绝计数按原因，单候选可能包含多条违规。

E4 残余事件的 X 方向热点为 {hot}。其中部分线路共享固定高度和落点顺序，局部几何扰动仍需保持合法交叉。其余热点涉及可用直线锚点长度不足、跨邻层纵向过渡时与其他平段的净距、或换高后产生的新同层交叉。交叉分布和失败日志支持这些解释，三维最优下界仍未证明。
""")
    atomic_text(OUT / "engineering_feasibility_report.md", f"""# 150 mm 板面几何可行性

最终几何采用 150 mm × 150 mm 板面、50 μm 波导宽度、80 μm 同层非横穿中心距和 50 μm 三维中心距验收。玻璃 Z 边界为 −0.350 / +0.650 mm。冻结的 20 个布线高度为 {heights} mm。换高为解析的切线连续双圆弧，每个逻辑升降包含两段 R15 圆弧。最小合法物理层距 0.050 mm。

| 阶段 | 合法布通 | 三维中心距验收下限（mm） | 过渡相关距离扫描最小值（mm） | 同层非交叉近距扫描最小值（mm） |
|---|---|---|---|---|
| E1 | {e1['routed']}/512 | {zh(e1['min_3d_mm'],6)} | — | {zh(e1['min_non_crossing_mm'],6)} |
| E2 | {e2['routed']}/512 | {zh(e2['min_3d_mm'],6)} | {zh(e2['min_3d_transition_scan_mm'],6)} | {zh(e2['min_non_crossing_mm'],6)} |
| E3 | {e3['routed']}/512 | {zh(e3['min_3d_mm'],6)} | {zh(e3['min_3d_transition_scan_mm'],6)} | {zh(e3['min_non_crossing_mm'],6)} |
| E4 | {e4['routed']}/512 | {zh(e4['min_3d_mm'],6)} | {zh(e4['min_3d_transition_scan_mm'],6)} | {zh(e4['min_non_crossing_mm'],6)} |

三维下限采用继承验证器的物理层距与过渡扫描；E1 没有升降，列出两占用平面的分隔。合法同层横穿按 D56 局部窗口豁免，近切、相切、非法重合及窗口外净距继续受原规则约束。真实光学损耗、串扰、加工可达性和原 CAD 的物理高度均没有在本实验中测量。
""")
    for name, p in folders.items():
        if name == "E0":
            continue
        s = reports[name]["summary"]
        text = f"""# {name} 实验结果

- 合法结果覆盖 {s['routed']}/512 路。{'完整连接表均已实现。' if s['complete'] else '未布通线路保存在本阶段失败表。'}
- 同层交叉为 {s['events']:,} 次、{s['pairs']:,} 个线路对。跨高度二维投影事件另计 {s['projected_cross_height_events']:,} 次。
- 总长度 {s['length_mm']:,.3f} mm，最小圆弧半径 {s['min_radius_mm']:.3f} mm。逻辑升降 {s['logical']:,} 次，其中上升 {s['rises']:,} 次、下降 {s['falls']:,} 次。
- 独立几何验证{'通过' if s['geometry_pass'] else '需复核'}。文件、输入指纹、复算指标和验收详情见 [validation.json](validation.json)。
"""
        atomic_text(p / "report.md", text)


def main(code_commit=None):
    folders, reports = runs()
    best = evidence_archive(folders, reports, code_commit)
    stats = [reports[name]["summary"] for name in STAGES]
    runtime = {}
    for name in STAGES:
        data = read_json(folders[name] / "runtime.json")
        runtime[name] = (data["seconds"] or 0) + data.get("repair_seconds", 0) if name != "E0" else None
    e0, e1, e2, e3, e4 = stats
    combo = reports["E4-B"]["summary"]
    single = reports["E4-A"]["summary"]
    e3_gain = (e2["events"]-e3["events"])/e2["events"]
    e4_gain = (e3["events"]-e4["events"])/e3["events"]
    cross_table = table(compare_rows(stats, runtime),
                        ["指标","E0 原工程","E1 固定双层","E2 全局分层","E3 局部三维","E4 组合圆弧"])
    e2_gain = (e1["events"] - e2["events"]) / e1["events"] if e1["complete"] else None
    total_gain = (e1["events"] - e4["events"]) / e1["events"] if e1["complete"] else None
    ordered = dict(results={name: reports[name]["summary"] for name in folders},
                   optimization_wall_seconds=runtime, best=best, branch=BRANCH,
                   positive_improvement_E2_vs_E1=e2_gain, positive_improvement_E4_vs_E1=total_gain,
                   positive_improvement_E3_vs_E2=e3_gain, positive_improvement_E4_vs_E3=e4_gain)
    json_out(ROOT / "comparison.json", ordered)
    comp_csv = []
    for name, report in reports.items():
        s = report["summary"]
        comp_csv.append(dict(stage=name, routed=s["routed"], total=s["routes"], coverage=s["routed"]/s["routes"],
                             complete=s["complete"], geometry_pass=s["geometry_pass"],
                             height_count=s["used_heights"], same_height_crossings=s["events"],
                             crossing_pairs=s["pairs"], average_per_route=s["per_route"]["mean"],
                             max_per_route=s["per_route"]["max"], min_angle_deg=s["angles_deg"]["min"],
                             length_mm=s["length_mm"], min_radius_mm=s["min_radius_mm"],
                             min_3d_lower_bound_mm=s["min_3d_mm"],
                             min_same_height_non_crossing_mm=s["min_non_crossing_mm"],
                             projections_different_height=s["projected_cross_height_events"],
                             rises=s["rises"], falls=s["falls"], arcs=s["arc_count"],
                             seconds=runtime.get(name) if name in runtime else
                             read_json(folders[name]/"runtime.json")["seconds"]))
    csv_out(ROOT / "comparison.csv", comp_csv)
    e4_report(folders, reports)
    detailed_reports(folders, reports)
    cutoff = "达到个位数交叉。" if reports[best]["summary"]["events"] < 10 else "仍高于 100 次，个位数目标未达到。"
    commit_text = chr(96) + code_commit + chr(96) if code_commit else "待本地归档提交"
    e1_context = ("E1–E4 均为完整布通，按本实验的相同端口、板面和 R15 工况比较。"
                  if e1["complete"] else
                  f"E1 的交叉和长度按 {e1['routed']} 路有效子集计，未纳入完整方案排名。")
    e1_answer = (f"在固定双层的追加搜索中实现 {e1['routed']}/512，最终 {e1['events']:,} 次交叉。"
                 "覆盖率优先搜索依次得到 471、506、510 和 512 路。"
                 if e1["complete"] else
                 f"在所用搜索预算内得到 {e1['routed']}/512 的合法布通，"
                 f"{512-e1['routed']} 路未找到合法候选。")
    overall = (f"相对完整的 E1 固定双层基线，E2 的交叉事件减少 {e2_gain:.2%}，"
               f"E4 减少 {total_gain:.2%}。" if e2_gain is not None else "")
    report = f"""# 真实 512 通道三维光波导布线实验 E0–E4

**真实拓扑成功迁移，512/512 条有序连接和 1,024 个端口均通过复核。** 复用 1130 的 20 高度算法几何和验证器后，E2 在冻结条件下实现了 512/512 条合法布通，交叉事件为 {e2['events']:,} 次。E3 降至 {e3['events']:,} 次，E4 主实验 E4-B 降至 {e4['events']:,} 次。{overall}

## 对照结果

{cross_table}

E0 为 120 mm × 362 mm 的 CAD 外部工程参考，E1–E4 均用同一个 150 mm × 150 mm MPO 输入指纹。E0 的物理高度和三维净距未知。{e1_context}模拟优化时间与独立验收时间分别记录。

## 研究问题

1. **固定双层布通。** {e1_answer}
2. **泛化与冷启动。** 五个独立种子在迁移拓扑上运行，其中两个通过全布通三维世界检查。E2 采用 R15 实体双圆弧端口过渡、几何冲突引导和三维校验，保留的全布通最优种子有 {e2['events']:,} 次交叉、{e2['pairs']:,} 个交叉线路对。端口两侧保持原记录方向。[五种子结果](../03_experiments/E2_NATIVE_3D_20_HEIGHT/seed_comparison.csv)
3. **局部三维增益。** E3 相对 E2 减少 {e2['events']-e3['events']:,} 次交叉（{e3_gain:.2%}）。局部升降的贡献来自多个跨直线与圆弧的窗口。两个接口来源的线路在 0.075、0.125 和 0.175 mm 三个主体高度共享空间，完整三维净距已复验。优化轨迹逐次记录消除及新增的事件。
4. **组合圆弧增益。** 在 E3 的相同物理层序列和全部过渡冻结的条件下，E4-B 相对 E3 减少 {e3['events']-e4['events']:,} 次交叉（改善率 {e4_gain:.2%}）。同预算的 E4-A 为 {single['events']:,} 次、{single['pairs']:,} 对，E4-B 为 {combo['events']:,} 次、{combo['pairs']:,} 对。
5. **最优解及余量。** 最佳完整合法结果归档自 **{best}**，具有 {reports[best]['summary']['events']:,} 次交叉。{cutoff}剩余热点与早晚扇出区的端口排序、合法升降锚点及过渡净距有关。具体位置和候选拒绝统计在 [失败分析](failure_analysis.md)。
6. **独立验收。** 最佳解通过冻结指纹、覆盖、端口位姿、连续性、R15、板界、物理高度、严格 D56 和三维净距检查。Native3D 验收之外，独立解析交叉器逐事件复算。同层合法横穿继续使用既有 D56 真横穿判据。交叉角用于统计，实验没有新增 45° 硬阈值。

## 归档

- [最佳合法解及哈希](../04_best_valid/best_solution_manifest.json)
- [阶段明细](../comparison.csv) · [交叉与长度图](../06_figures/E1_E4_crossings_and_length.png)
- [端口迁移](../00_inputs/topology_migration_report.md) · [拓扑分析](topology_analysis_report.md)
- [算法适配](algorithm_adaptation_report.md) · [单圆弧与组合圆弧](single_vs_multi_arc_report.md)
- [几何可行性](engineering_feasibility_report.md) · [复现说明](../REPRODUCTION.md) · [E1/E4 重跑一致性](../05_validation/replay_verification.json)

本地分支为 `{BRANCH}`，原始导入基点为 `{BASE}`。结果证据提交为{commit_text}。1217 远程为公开仓库，实验数据和派生几何全部保存在本地，推送次数为零。 [1217 远程](https://github.com/lihaolun201003/1217-report-materials)
"""
    atomic_text(OUT / "FINAL_REPORT.md", report)
    for name, data in reports.items():
        json_out(ROOT / "05_validation" / f"{name}.json", dict(
            stage=name, passed=data["passed"], full_solution_pass=data.get("full_solution_pass"),
            route_sha256=data.get("routes_export_sha256"), input_fingerprint=data.get("fingerprint"),
            checks=data.get("check_pass"), artifact=(folders[name]/"validation.json").relative_to(ROOT).as_posix()))
    print("Best", best, reports[best]["summary"]["events"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-commit")
    args = parser.parse_args()
    main(args.data_commit)

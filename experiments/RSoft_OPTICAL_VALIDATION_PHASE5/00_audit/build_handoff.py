"""Build the Task A handoff from audited database and geometry evidence."""
import csv
import hashlib
import json
from pathlib import Path
from collections import Counter

OUT = Path(__file__).resolve().parent

GAPS = [
    ("A-DATA", "A", "P0", "raw_archive_availability", "历史文件 SHA-256 已登记，当前检查的本地可用性见复算证据",
     "重新评估证据时恢复缺少的原始设计、场、监视器和对照记录，并逐文件校验",
     "逐路径保留可用、哈希冲突、当前未见三种状态", "archive/phase_file_sha256.csv;archive/restore_chain.json"),
    ("A-BOARD", "A", "P1", "substrate_thickness_metadata", "v1.0 材料文件的板尺寸仅登记两个平面尺寸",
     "确认全局 Z 原点、表面、波导中心和端面定义，将 1 mm 冻结名义厚度写入新版元数据",
     "从已核验的板厚和层中心标定有效域", "optical_database/material_parameters.json"),
    ("A-PORT", "A", "P0", "port_geometry_mapping", "P3/P4 是相对驱动和输出参考面的物理端口，路由切向符号只提供几何对应",
     "为实际几何逐一记录互易映射、端口法向、端口距离和交叉落在接头时的单边曲率",
     "验证旋转、反向驱动、交换波导和 90° 的端口映射", "REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("A-OVERLAP", "A", "P1", "coincident_flat_primitives", "解析求交发现正长度的同层或跨层投影重合候选",
     "按层高、端口区段及占用宽度区分几何重复和物理重合，单列同层正长度重合",
     "对照原路由约束及中心线，再决定光学模型", "geometry_evidence.json;REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("A-LEGACY512", "A", "P2", "unresolved_original_layer_mapping", "512 工程 E0 路径索引声明实体 Z 未知",
     "获得 E0 层映射与可核验的三维实体路径", "在同一坐标系恢复每条路径及层间约束",
     "../REAL512_TOPOLOGY_MIGRATION_20H_R15/03_experiments/E0_ORIGINAL_ENGINEERING_BASELINE"),
    ("B-SINGLE", "B", "P0", "complete_single_arc", "FemSIM 平面弧为 D 类泄漏包络，局部失配为孤立接头诊断",
     "真实 R15 单弧及必要代表角，保留两端过渡，匹配等长直波导，对比基模及全导模",
     "网格、轴向步长、窗口、边界、功率和模式投影收敛", "REAL_GEOMETRY_REQUIREMENTS.csv;optical_database/planar_bending_loss.csv"),
    ("C-COMPOUND", "C", "P0", "complete_compound_arc", "平面连续反向弧缺少端到端接收功率",
     "G4 双弧与四弧完整结构，比较逐段模型和接头后模式再耦合",
     "继承单弧对照协议，独立验证组合的基模及全导模", "REAL_GEOMETRY_REQUIREMENTS.csv;geometry_evidence.json"),
    ("VAR-K", "", "P1", "variable_radius_and_junctions", "可变半径解析几何齐备，完整不同曲率接头的光学矩阵缺失",
     "由真实连续组合、正负号及半径变化选取代表，分解入口和出口",
     "检查输入输出传播模态及曲率变化的边界条件", "REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("MULTIMODE", "", "P1", "mode_conversion", "局部重叠和少数基模发射的导模合计",
     "逐模逐偏振发射及投影，提取转移矩阵、辐射与再耦合",
     "基底对准、功率闭合和窗口扰动", "optical_database/mode_properties.csv;optical_database/local_mode_mismatch.csv"),
    ("LIFT", "", "P2", "elevation_domain", "R15 十指定高度在已测控制条件内",
     "不同半径、高度及邻近升降组合的实际样本扩域",
     "按真实升降间距验证功率及端口基底", "REAL_GEOMETRY_REQUIREMENTS.csv;optical_database/s_bend_loss_final.csv"),
    ("FW-ABS", "", "P0", "fullwave_absolute_power", "全导模绝对标定未通过，配对比值可作工程情景",
     "入射和端口绝对通量闭合、孔径、网格、PML、时间尾部、逐模及偏振复场",
     "在标准直波导与四端口共同通过通量和模态校准", "01_power_normalization/assessment.json"),
    ("CROSS-IL", "", "P1", "crossing_il_convergence", "21 目标角共 42 行插损 A12 B30",
     "按角度、端口距离与几何核验相对损耗收敛及求解器重叠区",
     "可重复的误差估计，验证后再插值", "crossing_database_final.csv;REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("CROSS-P4", "", "P0", "reverse_port_xt", "P4 基模 12 D 9 E，全导模 21 E",
     "优先真实反向浅角、近 45° 和正交基准，逐方向加空白和时间尾差",
     "先完成 FullWAVE 绝对功率控制，再按信号与背景验收", "optical_database/crossing_crosstalk_final.csv"),
    ("CROSS-P3", "", "P1", "forward_port_and_guided_xt", "P3 基模 16 A/B，P3 全导模 11 A/B",
     "补充分辨不足角度及全导模，验证角度间变化",
     "分开比较入射归一化、正负端口、窗口和噪声门槛", "optical_database/crossing_crosstalk_final.csv"),
    ("REAL-CROSS", "", "P0", "curved_actual_crossing", "G4 个别事件有局部对照，581 已见明显浅角几何差异",
     "581 先复用已有相同配置，再试弧–弧、线–弧、不同半径和两次反向发射",
     "实形与同角直线对照使用相同端口及曲率接头", "optical_database/real_curvature_crossing.csv;REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("MULTI-CROSS", "", "P1", "joint_crossing_effect", "板级采用局部元件与线性功率累计",
     "以同路相邻交叉最小距、典型距及远距对照检验独立事件近似",
     "保留传播距离、几何排列、相位/非相干上下文", "REAL_GEOMETRY_REQUIREMENTS.csv"),
    ("NEAR", "", "P1", "parallel_and_3d_proximity", "同层短距离超模有分辨，50 µm 直接数值未分辨",
     "同层弧、跨层投影交叉、共线长近邻及含升降的三维近邻",
     "按真实中心距、有效共行段与正反向验证，保留严格上界和分辨线区别", "REAL_GEOMETRY_REQUIREMENTS.csv;optical_database/interlayer_coupling.csv"),
    ("BUDGET", "", "P1", "absolute_route_budget", "v1.0 给出工程路线和压力情景",
     "加入完整局部损耗、端口发射接收、相邻元件及端面条件",
     "用代表整路或截短级联验证及控制传播损耗重复计量", "board_results/board_per_route_final.csv"),
    ("POWER-NET", "", "P1", "incoherent_multimode_network", "现有基/全导模标量累计范围有限",
     "逐模功率路径、缺失掩码和状态传播，显式输入模态分布",
     "无源功率闭合及独立多级模型交叉验证", "api/optical_model.py;board_results/board_crosstalk_validity_mask.npz"),
    ("COHERENT", "", "P2", "complex_scattering_and_network", "缺少全相干复散射矩阵及一致的参考面",
     "定义相位、偏振、相干长度和复传输系数，建立多级网络",
     "检验无源性、互易性、参考面重定位和相位灵敏度", "api/optical_model.py"),
    ("FAB", "", "P2", "fabrication_and_measurement", "当前材料和尺寸为名义输入",
     "材料、尺寸、层高、曲率偏差以及实测对照方案",
     "固定基线后开展敏感度及独立测量比对", "optical_database/material_parameters.json"),
    ("COMPARE", "", "P1", "comparison_and_optimizer_interface", "五方案为工程情景，存在覆盖和结构差异",
     "共同参考、共同覆盖与缺失惩罚，增加回归集与证据感知优化接口",
     "逐方案匹配真实几何；可比较性达标再出排序", "board_results/scheme_comparison.csv;api/optical_model.py"),
]


def load(name):
    return json.loads((OUT / name).read_bytes())


def output_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def geometry_selection():
    chosen = {}
    path = OUT / "REAL_GEOMETRY_REQUIREMENTS.csv"
    selectors = {("G4", 2, "compound_arc"): "C_G4_two_arcs",
                 ("G4", 5, "single_arc"): "B_G4_R15_right_angle",
                 ("G4", 156, "compound_arc"): "C_G4_four_arcs"}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for r in csv.DictReader(stream):
            if r["scheme"] == "G4" and r["route_a"] in {"2", "5", "156"}:
                key = selectors.get((r["scheme"], int(r["route_a"]), r["record_type"]))
                if key and (key not in chosen or float(r["length_mm"]) > float(chosen[key]["length_mm"])):
                    chosen[key] = {column: value for column, value in r.items() if value}
    assert set(chosen) == set(selectors.values())
    return chosen


def main():
    geom, db = load("geometry_evidence.json"), load("database_evidence.json")
    g, samples, n = geom["schemes"], geom["samples"], db["numerical"]
    frozen = [g[key] for key in ("G4", "variable_radius", "G5", "G6", "G7")]
    assert all(row["frozen_hash_match"] and row["records"]["route"] == 1024 and
               row["records"]["crossing"] == row["released_crossing_count"] == row["matched_released_crossing_ids"]
               for row in frozen)
    assert max(row["max_route_length_delta_mm"] for row in frozen) < 1e-7
    assert all(not row["exit_code"] for row in db["validation"])
    assert set(db["hashes"]["database"].values()) == {"verified"}

    with (OUT / "MISSING_EXPERIMENTS.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(("gap_id", "task_if_known", "priority", "topic", "existing_evidence", "missing_work",
                      "acceptance_focus", "source_or_next_input"))
        out.writerows(GAPS)

    selected = geometry_selection()
    priority = dict(
        stage="A", status="delivered", native_solver_launches=0,
        assignment_assumption="按原任务顺序，B 指单圆弧，C 指组合圆弧",
        recommended_serial_order=[
            dict(task="B", priority="P0", scope="先验证一套真实 R15 单弧及匹配等长直波导，建立对照、投影和验收协议",
                 dependencies=["A 的原始几何", "RSoft 2020.03 历史可复用数据", "CPU 调度在首次原生扫描时配置"],
                 sample_ids=["B_G4_R15_right_angle"]),
            dict(task="C", priority="P0", scope="先跑真实双弧再四弧，比较组件对照和全段模式再耦合",
                 dependencies=["B 的可复用基模发射、端口、等长对照和数值门槛"],
                 sample_ids=["C_G4_two_arcs", "C_G4_four_arcs"]),
        ],
        selected_planar_samples=selected,
        independent_P0_after_serial_handoff=["FW-ABS", "CROSS-P4", "REAL-CROSS"],
        dependency_edges=[["FW-ABS", "CROSS-P4"], ["FW-ABS", "CROSS-P3"], ["FW-ABS", "CROSS-IL"],
                          ["B-SINGLE", "C-COMPOUND"], ["C-COMPOUND", "VAR-K"], ["FW-ABS", "REAL-CROSS"],
                          ["CROSS-IL", "MULTI-CROSS"], ["MULTIMODE", "POWER-NET"], ["POWER-NET", "COHERENT"],
                          ["BUDGET", "COMPARE"]],
        other_actual_cases={key: {k: cases[k] for k in ("minimum_angle_arc_arc", "minimum_angle_line_arc",
                                 "closest_successive_crossings", "interlayer_near", "transition_near_3d")
                                 if k in cases} for key, cases in samples.items()},
        paths=dict(geometry="REAL_GEOMETRY_REQUIREMENTS.csv", provenance="geometry_evidence.json",
                   recomputation="database_evidence.json", gaps="MISSING_EXPERIMENTS.csv",
                   final_db="../../RSoft_FINAL/optical_database", phase4="../../RSoft_OPTICAL_VALIDATION_PHASE4",
                   original_phase1="../../../../仿真/RSoft_OPTICAL_VALIDATION_1024"),
    )
    output_json(OUT / "EXPERIMENT_PRIORITY.json", priority)

    summary = dict(route_rows=sum(r.get("records", {}).get("route", 0) for r in g.values()),
                   frozen_crossings=sum(r["records"]["crossing"] for r in frozen),
                   frozen_max_route_delta_mm=max(r["max_route_length_delta_mm"] for r in frozen))
    geom_table = "\n".join(
        f"| {name} | {v['records']['route']} | {v['records'].get('arc',0)} | {v['records'].get('compound_arc',0)} | "
        f"{v['records'].get('transition',0)} | {v['records'].get('crossing',0)} | {v['records'].get('projected_crossing',0)} | "
        f"{v['records'].get('same_layer_near',0)} / {v['records'].get('interlayer_near',0)} / {v['records'].get('transition_near_3d',0)} |"
        for name, v in g.items() if v["status"] == "parsed")
    hashes = "\n".join(f"| {k} | {row['counts'].get('verified',0)} | {row['counts'].get('unavailable',0)} | "
                        f"{row['counts'].get('mismatch',0)} | {row['unlisted_file_count']} |"
                        for k, row in db["hashes"]["historical_ledger"].items())
    hash_sources = ", ".join(f"{k} {v}" for k, v in sorted(
        Counter(db["hashes"]["database_sources"].values()).items()))
    anchors = "\n".join(f"| {x['angle_deg']:g}° | {x['scope']} | {x['reference_db']:.8f} | "
                        f"{format(x['recomputed_db'], '.8f') if x['recomputed_db'] is not None else '未复算'} | {x['state']} |"
                        for x in n["crossing_il"]["anchors"])
    xt = n["crossing_xt"]
    il = n["crossing_il"]
    fund, guided = n["G4_fund"], n["G4_guided"]
    report = f"""# RSoft Phase 5 任务 A 审计

审计检出为 `main` 的 `922eb87d3aa174afe2ff72b4132c88d77dbf3cf3`，与 GitHub 的 `main` 一致。写入前普通 Git 状态为空。任务 A 只做只读归档复核、数值复算和几何提取。未启动 RSoft 求解、B–Q、数据库升级或发布。

## A1 冻结数据库与验证

- FINAL v1.0 的 135 个归档文件通过发行清单校验。数据库独立校验 13 个文件，17 个来源条目结果为 {hash_sources}。FINAL 单元测试 8/8 通过，`archive_board.py --check` 和 `verify_final.py` 退出码均为 0。
- 当前安装目录包含 RSoft 2020.03 的 FemSIM、BeamPROP（`bsimw32.exe`）、FullWAVE 及其 MPI 启动器。文件 SHA-256 见复算证据。Phase 1 名义模型参数和 RSoft 版本记录来自用户指定的 `仿真/RSoft_OPTICAL_VALIDATION_1024`。历史版本、原始文件和逐次运行证据以 FINAL 的 `archive/` 及 `evidence/` 为索引。
- 冻结条件为 1310 nm、7 × 7 µm 阶跃芯区、1.5065/1.5000、Δn 0.0065、设计半径 ≥15 mm、层距与占用宽度各 50 µm、0.05 dB/cm、1024 路、CPU。v1.0 材料文件写有 150 × 150 mm 平面尺寸。1 mm 厚度是 Phase 5 名义输入，需补登记及核对层高参考。所有参数是名义仿真条件。
- 对当前可见的历史原始数据重算 SHA-256。下面的未见列对应当前选用路径的不存在项，可按冻结恢复链继续找回。未登记文件仅作为待核项目，发现文件本身不代表新证据。历史 3WG 项目另有本地文件哈希记录，依据当前证据维持独立，不并入冻结数据库。

| Phase | 校验一致 | 当前路径未见 | 哈希冲突 | 未入历史清单 |
|---|---:|---:|---:|---:|
{hashes}

### 数值复算

| 原始线性量 / 对照 | 复算结果 | 适用限制 |
|---|---|---|
| BeamPROP 直波导等长 alpha 开关，4 个长度 | {n['propagation']['slope_db_per_cm']:.12f} dB/cm | 数值输入验证 |
| FemSIM 平面弯曲，{n['planar_envelope']['rows']} 行 | R15／90° {n['planar_envelope']['R15_90_db']:.8g} dB | D 类配置包络，受边界及窗口影响。R < 15 mm 历史行排除在冻结设计域外 |
| 十个 R15 双圆弧升降与等长直波导比值 | 基模 {n['s_bend_fund']['minimum_db']:.5f}–{n['s_bend_fund']['maximum_db']:.5f} dB，全导模 {n['s_bend_guided']['minimum_db']:.5f}–{n['s_bend_guided']['maximum_db']:.5f} dB | 对指定高度、控制条件和发射基底适用。基模与全导模的已观察容差分别为 0.005、0.002 dB |
| FemSIM 三个局部接头的归一重叠 | {', '.join(f'{v:.5f}' for v in n['local_mode_overlap']['loss_db'])} dB | 孤立转换诊断。完整弯曲与接头可能再耦合 |
| A/B 交叉串扰的线性功率 | {xt['recalculation']['rows']} 行，最大绝对偏差 {xt['recalculation']['max_abs_db']:.3g} dB | FullWAVE 参考及端口条件见下 |
| 真实弧形配对对照 | {n['curvature_crossing_delta']['rows']} 行 IL 差值复算 | G4 局部配对及已测试发射 |
| G4 路径预算 | 基模均值/P95/最大 {fund['mean']:.4f}/{fund['p95']:.4f}/{fund['maximum']:.4f} dB，全导模 {guided['mean']:.4f}/{guided['p95']:.4f}/{guided['maximum']:.4f} dB | 1024 路，工程估计。板级脚本另行校验方向矩阵和缺失掩码 |

21 角 × 2 范围共 42 个插损条目（A12、B30）。由 Phase 3 线性功率与同结构直波导按 `−10 log10(T/Tref)` 重算，直接以线性量复算 {il['agreement'].get('direct_power',0)} 条，以相邻端点插值复算 {il['agreement'].get('interpolated_from_power',0)} 条。逐行异常及偏差见复算文件。正式数据库仍沿用原有状态与适用域。

| 角度 | 模式 | 冻结插损 dB | 复算 dB | 状态 |
|---|---|---:|---:|---|
{anchors}

- 模态功率的 `fund` 取指定发射下基模输出。BeamPROP 的 `guided` 汇合基模及两支标量奇对称空间模。FemSIM 直波导记录含 6 个全矢量本征态，基模双态的折射率约 1.503744364，近简并基底会旋转。FullWAVE 端口功率需区分正反行玻印廷通量、逐模投影和有限窗口通量。
- FullWAVE 的直波导原始导模参考约 1.014，绝对全导模校准仍欠孔径、正反通量和尾差闭合。匹配直波导的相对插损可保留为工程情景。A/B 串扰按条件归一化功率取 `10 log10(P)`，分辨线依据空白及尾差门槛。P3/P4 为交叉支路相对正/反向端口，几何表的方向以两条路由正向切向点积记录。双方发射和逆向参考面需由后续求解逐项对齐。
- 84 条串扰中 A10、B17、D17、E40、C0。E 为 47.62%，D/E 合计 67.86%。P4 基模 12 D/9 E，P4 全导模 21 E。45° P3 基模 −66.96029 dB 属 B 类。90° 两支路约 −88.420 dB 为 D 类条件分辨线。缺值保留空白，板级未覆盖项保留 NaN 与掩码。
- 同层平行耦合用 `κ = πΔn_eff/λ` 和 `sin²(κL)` 复算，代表 50 µm 层间标量模型 κ = {n['scalar_interlayer_50um']['scalar_kappa_um_inv']:.3g} µm⁻¹。对应模型局限于匹配平行直波导，直接超模/原生结果在 50 µm 未分辨。标量结果分别保留工程模型值与保守场景，不能充当严格物理上界。
- G4 数值覆盖以 2,566 个有向交叉为分母。插损两种范围均含 1 个真实事件方向、272 个直线角度映射、2,293 个角度代理（89.36%）。基模串扰 659 个工程代理（25.68%）、762 个分辨线（29.70%）、1,144 缺失（44.58%）、1 个实际方向。全导模为 259 个代理（10.09%）、2,306 缺失（89.87%）、1 个实际方向。严格上界数为零。方案均值和最大值适用于原板级工程情景，覆盖差异仍会影响对比。

## A2 真实路由需求

五套 1024 路冻结输入的 SHA-256 全部匹配，每条路线按直线欧氏长、R×|θ| 和 2R×|θ|（升降双弧）重建，最大长度差 {summary['frozen_max_route_delta_mm']:.3g} mm。重建的 {summary['frozen_crossings']:,} 个同层交叉全部匹配 FINAL ID。G5 为该阶段归档的完整 1024 路候选，保留其部分验收状态。四套类型化 512 路工程对照也纳入，共提取 {summary['route_rows']:,} 条路径。512 最终方案与 E4 源字节一致。E0 的原始实体 Z 未知，作为缺口登记。

| 方案 | 路径 | 平面弧 | 组合弧组 | 升降 | 同层交叉 | 跨层投影交叉 | 同层 / 跨层 / 含升降近邻 |
|---|---:|---:|---:|---:|---:|---:|---:|
{geom_table}

- `REAL_GEOMETRY_REQUIREMENTS.csv` 以 `scheme`、`record_type` 与线路、局部段索引定位。段索引从 0 起算，为 `part:primitive`。弧的 `signed_angle_deg` 和 `kappa_*_mm_inv` 按路由正向定义，纯直线曲率为零。组合弧表示无直线或升降隔开的连续同平面弧。升降 `height_um` 含符号，`spacing_mm` 为前一升降终点到下一升降起点，`spacing_start_mm` 为两升降起点差。
- 同层交叉采用平面解析交点，沿程距离沿完整三维中心线累计。`spacing_mm`、`previous_b_mm` 分别为 A、B 路与上一同层交叉的沿程差。正长度共线或同圆重合候选不计入离散交叉。几何证据记录其数量并含跨层投影重合。端点正好落在曲率接头的事件需保留单边曲率。
- 跨层投影交叉仅枚举相距 ≤80 µm 的平面段。近邻筛查选用 80 µm 中心距，弧近似弦高 ≤0.25 µm，近邻记录按基元给出候选区间。三维升降采用 ≤40 µm 沿程采样，按采样误差扩展候选阈值，并需命中连续两个采样点。过短或掠过阈值的区间可能漏检。区间可在相邻基元重复，禁止直接相加为完整相互作用距离。它们只用于样本筛选。
- 优先样本包括 G4 路线 5 的 R15/90° 单弧，G4 路线 2 的 R15 ±44.90053° 双弧，G4 路线 156 的 R15 ±82.81924° 四弧，G4 事件 581（路线 723/743，弧–弧，5.153763°），可变半径事件 406（路线 742/976，线–弧，5.702148°），以及约 21.83 µm 的 G7 邻接交叉。变量半径、相邻升降和近邻候选可由 CSV 过滤。

## 最小交接

建议按 B 单圆弧 → C 组合圆弧的顺序，先用 G4 路线 5 和等长直波导确认发射、端口、去嵌入及网格收敛。C 先测试 G4 路线 2，再用路线 156 检查多接头和再耦合。下一次安排原生扫描时再配置 CPU 调度。每个样本在优先级 JSON 中附带真实段索引和沿程位置。

- [真实几何表](REAL_GEOMETRY_REQUIREMENTS.csv)及[来源哈希、统计和样本](geometry_evidence.json)
- [补充实验清单](MISSING_EXPERIMENTS.csv)及[优先级与依赖](EXPERIMENT_PRIORITY.json)
- [复算及验证证据](database_evidence.json)
- 输入与约束来自 [FINAL 数据库](../../RSoft_FINAL/optical_database/)、[FINAL 验证入口](../../RSoft_FINAL/REPRODUCTION.md)、[Phase 4 校准记录](../../RSoft_OPTICAL_VALIDATION_PHASE4/01_power_normalization/)和工作区 `仿真/RSoft_OPTICAL_VALIDATION_1024`。

在仓库根目录使用 Python 3.10、NumPy、Shapely 2、SciPy 和 Pillow 重跑。数据库哈希读取量较大，按顺序运行以限制资源。写入范围为当前 A 目录及其上一级的阶段状态文件。

```powershell
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/00_audit/audit_database.py
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/00_audit/audit_geometry.py
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/00_audit/build_handoff.py
```
"""
    report = report.replace("\\`", "`")
    (OUT / "OPTICAL_AUDIT_REPORT.md").write_text(report, encoding="utf-8")
    names = ("OPTICAL_AUDIT_REPORT.md", "REAL_GEOMETRY_REQUIREMENTS.csv",
             "MISSING_EXPERIMENTS.csv", "EXPERIMENT_PRIORITY.json")
    import audit_database
    status = dict(phase=5, task="A", status="delivered", native_runs_launched=0, tasks_B_to_Q_started=False,
                  deliverables=[dict(path=f"00_audit/{name}", bytes=(OUT / name).stat().st_size,
                                     sha256=audit_database.sha(OUT / name)) for name in names],
                  validation=summary)
    output_json(OUT.parent / "checkpoint.json", status)
    print(json.dumps(status, indent=2))


if __name__ == "__main__":
    main()


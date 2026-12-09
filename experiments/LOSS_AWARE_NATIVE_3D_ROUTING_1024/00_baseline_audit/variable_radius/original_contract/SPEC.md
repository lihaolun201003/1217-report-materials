# SPEC — 1024 通道三维光波导可变弯曲半径与组合圆弧优化实验规范
| 字段 | 值 |
|---|---|
| 实验 ID | `variable_bend_radius_1024` |
| 规范版本 | `v1.0`（pre-registered protocol） |
| 冻结时刻 | 2026-11-30（本文件写入时） |
| 冻结基线 | G4 chain-link-4（源阶段 `08_g4\08_progressive_chain\03_link_G4d`），1283 个同平面交叉事件 / 1221 个交叉对 |
| 冻结载荷 | `00_baseline_frozen\`，其中 `routes_l3d.json` SHA256 = `35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753` |
| 代码基线 / 实验引擎 | `C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\`（包 `four_side_1024`），只读；引擎 `02_engine\vbr\`：`geometry.py`、`patterns.py`、`tasks.py`、`router.py`、`experiment.py`、`layer_assign.py` |
| 驱动脚本 | `03_experiments\run_e1_fixed_radius.py` … `run_e5_angle_constraint.py` |
| 独立验证 | `04_validation\validate_candidate.py`（补充校验 11 项）+ 冻结项目验证器 `four_side_1024.fanout1024.xyzrouter.validate_xyz` |
| 运行环境 | Python 3.10.11，venv `C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\.venv`，环境变量 `WAVEGUIDE_ROUTER_ROOT` |

**冻结声明（本规范的约束力来源）**

1. 本文件在阅读任何 E1–E5 汇总结果之前定稿。结果只用于证伪 §1 的假设，不得反过来修改臂、指标、成功判据或预算；唯一允许的变化是 §9.8 定义的“变更记录 + 受影响臂全部重跑”。
2. 本规范不写入任何实验结果数字。文中数字只属于三类：**冻结基线事实**（来自 `00_baseline_frozen/` 与 `01_audit/`）、**实现参数**（来自 `02_engine/`、`03_experiments/` 源码及其 argparse 默认值）、**验收阈值**（本规范定义）。
3. SPEC 冻结前已存在的中间产物（`03_experiments\E1_fixed_radius\` 首轮输出、`07_logs\e1_fixed_radius.log`、`07_logs\e2_variable_radius.log`）只能算工程试跑（calibration），不得作为论文证据；论文证据必须来自 SPEC 冻结后按 §10 命令完整重跑的输出。
4. `00_baseline_frozen/`、`01_audit/`、`02_engine/` 以及 baseline 源仓库均为只读输入；本实验只向 `03_experiments/`、`04_validation/`、`05_figures/`、`06_reports/`、`07_logs/` 写入。
5. 本实验不修改、不重跑、不覆盖任何既有实验目录；baseline 源仓库的 `outputs/` 与 `experiments/` 一律只读。

---
## 1. 实验目标与九个研究问题的形式化
### 1.1 总目标
在**完全冻结**的 1024 通道 / 20 物理高度拓扑（连接、端口坐标与方向、层分配、fanout 与全部 Z 结构、368 条 manual-U、36 条 native multi-excursion、92 条 interface-direct、工艺规则）下，只解放 **1110 个可动平面本体**的几何（含每个圆弧的半径，下限 15 mm），用同一引擎、同一搜索预算、同一验证器回答：**可变弯曲半径与组合圆弧结构能否在保持完全合法的前提下降低同平面交叉、改善几何质量，代价是什么**。本实验不宣称任何光学损耗改进（见 §6.5）。
### 1.2 形式化
给定冻结布局 `L0 = (routes, ports, z-heights, layer assignment, transitions, leads, process rules)` 与候选几何族 `B(P) = { body chain | body ∈ 1110 bodies, radius policy P }`，每个 arm 求一个完全布局
```
L(P, seed) = L0[ non-body parts unchanged ] ∪ { g_body(P, seed) | body ∈ 1110 bodies, legal }
```
多目标评价向量（全部定义见 §6）：
```
J(L) = ( N_x, N_f, ΔN_x^matched, L_body, J_kappa, θ_min, min_3d_gap, N_arc, N_combo_arc )
```
主导关系采用帕累托比较；**V2 内部使用的复合分数只是搜索启发式，不得当作跨臂评价指标**（§4.2）。
### 1.3 九个研究问题（7 个核心 + 2 个补充）
| 编号 | 研究问题 | 回答实验 | 可证伪假设（与数据不符即判负结果） |
|---|---|---|---|
| RQ1 (核心) | 在拓扑/层分配/Z 结构冻结、只做“纯半径缩放 + 同半径修复”时，同平面交叉事件数随 R 如何变化？是否存在优于 R=15 的固定半径？ | E1 | H1：存在 R\*∈{15,17.5,20,22.5,25,30,40,50}，使 R\* 的 matched-subset 交叉事件数 < 同子集 R15 基线；若所有 R≠15 的 matched ΔN_x ≥ 0（且 routed 子集满足匹配条件），H1 被证伪 |
| RQ2 (核心) | 等预算下，逐路由/逐弧段自适应半径（V3/V4）是否优于固定 R15 控制（V0）与固定大半径（F20/F25/F30）？ | E2 | H2：在配对种子上，V4 或 V3 的中位交叉数不高于 V0，且 `total_body_length_mm ≤ 1.10×V0` 与 `j_kappa ≤ 1.10×V0` 同时成立；否则 H2 被证伪 |
| RQ3 (核心) | 六类结构 G0–G5 在冻结端口姿态下的**精确几何可行域**是什么？组合圆弧本体能否被更简单结构替代？路由代价多大？ | E3 | H3：至少一类受限结构在 R=20/25 下能让 ≥50% 的“组合圆弧本体”（frozen pattern 含 S/X 组）实现精确闭合；单弧结构 G2 对多数本体不可行（闭合方程过定）；若两者皆不成立，H3 被证伪 |
| RQ4 (核心) | 层分配与半径的联合优化是否超过单独优化（J3 vs J1 vs J2）？ | E4 | H4：J3 的配对中位交叉数同时低于 J1 与 J2，且无任何本体失败；否则“联合有增益”被证伪 |
| RQ5 (核心) | 把同平面交叉最小角门限提高到 15/30/45/60° 时，是否存在完全合法解？代价多大？ | E5 | H5：θ=15° 存在完全合法（1024/1024 routed、0 violation、全部交叉角 ≥θ）布局；若在预算内所有 arm 均无法达到，则该 θ 判为 **infeasible 并原样报告**；θ 越大可行性越差的趋势不成立时判负结果 |
| RQ6 (核心) | 更大半径改善的是“质量”还是只是把交叉换成间距/失败？几何指标（长度、曲率、弧数、交叉角、最小间距）如何随半径策略变化？ | 全部实验的 §6 指标 | H6：若某 arm 降低 N_x 但 `min_3d_gap` 下降或失败本体增加或 `j_kappa` 上升，则不得把该 arm 计为“改进”（§9.6）；半径增大时 `min_3d_gap` 与 θ_min 不下降这一单调性若被数据推翻，H6 被证伪 |
| RQ7 (核心) | 冻结基线与评测是否可复现、可控：1283/1221 能否被两套独立方法复算？验证器是否一致？各 arm 是否同预算、配对种子？ | E0 + §7 | H7：冻结布局的两套独立交叉复算都给出 1283 事件 / 1221 对，冻结验证器 0 violation，且任意最终候选都必须通过双层验证；任一项不成立则整个实验停止（硬 gate） |
| RQ8 (补充) | E4 的层分配目标（端口弦交叉，chord crossing）与真实同平面交叉之间的偏差有多大？代理是否可用？ | E4 | H8：chord 交叉下降与真实交叉下降方向一致；若方向相反，则弦代理无效，必须在结论中明确声明，且不得用 chord 数字代替真实交叉 |
| RQ9 (补充) | 3–5 个配对种子的离散度是否小于臂间差异（结论是否稳健）？ | E2 / E4 / E5 | H9：宣称“某臂更优”须 ≥4/5 配对种子同向（3 种子组须 3/3），且中位差大于种子内极差；否则只能报告“未分辨” |

---
## 2. 冻结变量清单
本节所有条目在全部 arm 中不变；任何一项被改动，该次运行不计入实验。路径均相对实验根目录 `experiments\variable_bend_radius_1024\`。
### 2.1 连接、端口与端点
| 冻结项 | 冻结值 | 证据路径 |
|---|---|---|
| 连接表 | 1024 条连接，`route_id` 1…1024，`(source_endpoint, target_endpoint)` 对不变 | `00_baseline_frozen/routes_l3d.json`；`01_audit/inventory.json` `connectivity` |
| 端口位置 | 2048 个端口坐标；2×16 MPO 双排接口，行距 0.5 mm、列距 0.25 mm、连接器间距 9 mm | `01_audit/inventory.json` `connectivity.ports = 2048`；`four_side_1024/fslw/config.py:40-45` |
| 端口方向 | 起点切向 = 该侧 inward（N=(0,-1), S=(0,1), E=(-1,0), W=(1,0)）；终点到达切向 = −inward | `four_side_1024/fanout1024/common.py:102-103`；`04_validation/validate_candidate.py` 的 c2/c3 |
| 已知结构例外 | 15 条 interface-direct 路由的首个平面段以圆弧开头（147/153/161/201/209/225/233/411/417/425/441/465/737/843/847）；端口坐标与切向仍然精确冻结，仅是“首个 primitive 必须是直线”的审计假设不成立 | `01_audit/inventory.json` `connectivity.port_position_errors`；`01_audit/extract_baseline.py:178-215` |
### 2.2 板、玻璃与工艺规则
| 冻结项 | 冻结值 | 证据路径 |
|---|---|---|
| 板 | 150 × 150 mm | `four_side_1024/fslw/config.py:11` `BOARD_MM`；`01_audit/inventory.json` `process.board_mm` |
| 玻璃 | 厚 1.0 mm，z ∈ [−0.35, +0.65] mm | `00_baseline_frozen/process_rules.json:2-8`；`layer_planes.json` `glass` |
| 波导宽度 | 0.05 mm | `process_rules.json` `waveguide_width_mm` |
| 同层 2D 规则 | 中心线间距 ≥ 0.08 mm（宽 0.05 + 边距 0.03），D56 strict 索引：禁止 overlap / 相切贴近 / 非交叉贴近 / 交叉窗重叠 / 端点触碰；**合法横向交叉**豁免 | `process_rules.json` `same_layer_2d_clearance_mm`；`four_side_1024/d56/index.py:1-34,234-419` |
| 真 3D 间距 | 中心线真 3D 距离 ≥ 0.05 mm（不同物理平面仅 XY 重叠不违规） | `process_rules.json` `min_3d_clearance_mm` |
| 最小弯曲半径 | 15.0 mm（冻结历史值） | `process_rules.json` `min_bend_radius_mm`；`common.py:55-56` `MIN_BEND_RADIUS_MM`/`R15_MM` |
| 弧离散 sagitta | 0.0005 mm | `02_engine/vbr/tasks.py:115`；`four_side_1024/fslw/config.py:22` |
| D56 交叉角门限 | 历史 5°（构造门槛）；低于门限的交叉按 `tangent_touch` 判非法 | `four_side_1024/d56/index.py:45,126`；`01_audit/extract_baseline.py` `--min-cross-angle` 默认 5 |
| 层间 transition 几何 | 竖直平面内两段精确 R=15 mm 圆弧组成的 G1 S 曲线，footprint = 2R·sin(acos(1−\|dz\|/(2R))) | `process_rules.json` `transition_geometry`；`extract_baseline.py:306-315` |
| 显式不恢复 | 未确认的全局 80 µm 3D clearance **永不恢复**；0.08 mm 只作为原 D56 同层 2D 规则存在 | `process_rules.json` `explicitly_not_restored` |
### 2.3 高度模型：20 个物理高度（18 body + 2 interface，50 µm 栅距）
来源：`00_baseline_frozen/layer_planes.json`（`plane_order`、`body_planes`、`interfaces`、`assigned`），`process_rules.json` `plane_heights_mm`。L19（旧 z=0.65）已删除，其余高度整体 +0.025 mm；`measured_min_pitch_mm = 0.04999999999999993`，要求 ≥0.05。

| plane_id | label | z (mm) | 路由 | plane_id | label | z (mm) | 路由 |
|---:|---|---:|---:|---:|---|---:|---:|
| 2 | L2 | −0.325 | 36 | 3 | L3 | −0.275 | 66 |
| 4 | L4 | −0.225 | 68 | 5 | L5 | −0.175 | 91 |
| 6 | L6 | −0.125 | 53 | 7 | L7 | −0.075 | 51 |
| 20 | L20 | −0.025 | 40 | 1001 | Z1_INTERFACE | +0.025 | 43 |
| 8 | L8 | +0.075 | 47 | 9 | L9 | +0.125 | 49 |
| 10 | L10 | +0.175 | 40 | 11 | L11 | +0.225 | 40 |
| 12 | L12 | +0.275 | 51 | 13 | L13 | +0.325 | 50 |
| 14 | L14 | +0.375 | 47 | 15 | L15 | +0.425 | 54 |
| 16 | L16 | +0.475 | 46 | 1002 | Z2_INTERFACE | +0.525 | 49 |
| 17 | L17 | +0.575 | 56 | 18 | L18 | +0.625 | 47 |

20 个高度全部可路由（18 body + 2 interface）；L2–L5 与 L10–L13 分别是 8 个 manual-U 组（Z1-U1…Z2-U4，条数 64/64/64/64/16/16/40/40）的所属平面；1001/1002 是 interface-direct 的直连平面。合计 `assigned_total = 1024`。**层分配在 E1/E2/E3/E5 中冻结**；只在 E4 对 528 条单本体平面路由解冻（§5.5、§3.6）。
### 2.4 Fanout / transition / lead（全部 Z 结构冻结）
| 冻结项 | 冻结值 | 证据路径 |
|---|---|---|
| transition 总数 | 1950 | `01_audit/inventory.json` `routes.transitions.total`；`00_baseline_frozen/validation.json` `counts.transitions` |
| 每路由 transition 数 | 2 段：896 条；4 段：29 条；6 段：7 条；0 段（direct）：92 条 | `inventory.json` `routes.transitions.per_route` |
| transition 半径/高度差/footprint | 半径全部 15.0 mm；dz 为 18 个取值 ±0.05/±0.10/…/±0.45 mm；总 footprint 6110.183756755 mm（冻结值） | `inventory.json` `routes.transitions.radius_mm/dz_values/total_footprint_mm` |
| native multi-excursion | 36 条路由，86 个 mid transition，43 个 excursion，全部冻结 | `validation.json` `counts.native_routes/mid_transitions/excursions` |
| 冻结 lead | 1864 个 lead 平面段（z1 面 938 个、z2 面 926 个），逐字冻结、作为不可动 blocker | `02_engine/vbr/tasks.py` `build_planar_model`；`02_engine/selftest_geometry.py:45-48` |
### 2.5 路由类别与本体计数
| 类别 | 数量 | 说明 |
|---|---:|---|
| 连接 / flat 平面段总数 | 1024 / 2974 | 连接全部 routed、0 failed（冻结）；flat 由 `00_baseline_frozen` 各 route 的 `parts` 统计 |
| 可动平面本体（movable bodies） | **1110** | = 1003 个 body-plane 本体 + 92 个 interface-direct 本体 + 15 个落在 interface 高度的 multi-excursion 中间本体 |
| 冻结 lead（不可动） | 1864 | 见 §2.4 |
| manual-U 路由 | 368 | 8 组：Z1-U1/U2/U3/U4 各 64；Z2-U1/U2 各 16；Z2-U3/U4 各 40 |
| native multi-excursion 路由 | 36 | 29 条 4-transition + 7 条 6-transition |
| interface-direct 路由 | 92 | 43 条在 Z1 接口、49 条在 Z2 接口（其中 15 条首段以弧开始，见 §2.1） |
| 单本体平面路由（2 transition、非 manual） | 528 | E4 唯一可重分配层集合 |
### 2.6 冻结载荷哈希（`00_baseline_frozen/SHA256SUMS.csv` 逐行核对）
| 文件 | 字节数 | SHA256 |
|---|---:|---|
| `routes_l3d.json` | 3790572 | `35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753` |
| `assignment_1024.csv` | 130150 | `5abb13315f3f31c1a5552cae95583cebd66009609c53443c3ea319392790335e` |
| `layer_planes.json` | 7319 | `40e3940260aad26afacd4858f09d39068e14b2117a6217cea4dd66a5e85a099f` |
| `process_rules.json` | 3063 | `da223ccd107286d1122db08abc1a46ec569a2be1955ce779f943f17b2c3de592` |
| `physical_layer_stack.json` | 10360 | `432cf953939b9d5c1dab804c1d0f792d9384c7373850ea16696b2b8681f4335a` |
| `crossing_stats.json` | 191949 | `02ee0533bb338d8c020b1abaad7334be3809994cd2e95eb880a408086c05203d` |
| `validation.json` | 56993 | `b6526b6dc537d2f8c64e96f054eb130cd13194cea12570912d431cbe99162367` |
| `BEST_VALID.json` | 1751 | `becea7753110c54bda4bb464d715a7587552f60c327dd03ff7e87c5edafd716b` |
| `SHA256.json` | 1339 | `3bb91398cb0c97e29691bd5bcc4e9164a1c7fbcaee9e9560b88ff31528652789` |
| `validator_report.md` | 3487 | `7992cf3fc4b2d06c9aefc458fa27a80674dacf884e7b4377636ead790175622c` |
| `SHA256SUMS.csv` | （自身行见 §2.8 例外） | — |

`routes_l3d.json` 的 SHA256 同时等于 `BEST_VALID.json` 的 `routes_sha256`；冻结验证器报告 `validation_pass = true`、`geometry_pass = true`、`contract_pass = true`、`violation_count = 0`。
### 2.7 冻结基线的公开参考量（比较基准，不是本实验结果）
| 指标 | 冻结值 | 证据路径 |
|---|---:|---|
| 同平面交叉事件 / 交叉对 | 1283 / 1221 | `BEST_VALID.json`；`validator_report.md` |
| 有交叉的路由数 / 单路由最大交叉数 | 647 / 17 | `crossing_stats.json` `totals` |
| 最小交叉角 | 5.153763467° | `01_audit/inventory.json` `crossings.recount.min_angle_deg` |
| 交叉角分桶 lt15/lt30/lt45/lt60/lt90 | 78 / 161 / 304 / 575 / 1147 | 同上 `crossings.recount.angle_thresholds` |
| 总长度 | 156597.221522 mm | `validator_report.md` |
| transition / flat arc / body flat | 1950 / 1848 / 1110 | `validation.json` `counts` |
| 最小非交叉中心线 / 最小真 3D 间距 | 0.086853441 mm / 0.062212557 mm（后者要求 ≥0.05） | `validator_report.md`；`validation.json` `counts.min_3d_clearance_mm` |
| 最小平面弧半径 / 最小采样 transition 半径 | 15.0 / 14.99999998 mm | `validator_report.md` |
| manual-U 路由 / 几何不一致 | 368 / 0 | `validation.json` `policy_report` |
| 验证器一致性测试 | 7/7 通过（含 49 µm 间距、R14、1e-3 位置断点、平面重叠等负控制） | `00_baseline_frozen/validation/validator_consistency_tests.json` |
### 2.8 审计例外与已知偏差（必须在本实验中被显式处理）
1. **`SHA256SUMS.csv` 自引用行不可匹配**：清单记录该文件 990 B / `34fed9…`，而冻结副本实际 1081 B / `08dbea…`（副本比原清单多一行自身）。因此哈希核对必须逐行、并显式排除 `SHA256SUMS.csv` 自身行；其余 10 个文件全部匹配（`01_audit/audit_hash_check.csv`）。
2. **`01_audit/inventory.json` 的 `audit_failures` 含 4 条“预期错误”，不是数据损坏**：15 条 port error 只违反“首 primitive 必须为直线”的审计假设（位置与切向本身精确，见 §2.1）；36 条路由偏离“每路由恰好一个 body 本体”（它们是 multi-excursion）；“expected 1024 body tasks, got 1003”是因为该脚本只数 body-plane 本体，正确值是 1110（§2.5）。**本规范禁止把 `audit_failures` 当作载荷有效性判据**，有效性由 §7 的双层验证给出。
3. `inventory.json` 的 `frozen_validation.min_3d_clearance_mm = null` 是读取了错误的顶层键；真实值在 `validation.json` 的 `counts.min_3d_clearance_mm = 0.062212557`。
4. `inventory.json` 的 `structures.published_multi_arc_routes = 658` 与复算值 `planar_multi_arc_routes = 181` 定义不同（前者为历史统计口径），不得直接比较或引用为同一量。

---
## 3. 唯一自由变量与自由度计数
### 3.1 自由变量分解
**唯一被解冻的对象是“可动平面本体的二维几何”**；其余一切冻结。每个可动本体在冻结载荷中带一个冻结姿态：

| 对象 | 数量 | 说明 |
|---|---:|---|
| 路由 `routes` / flat 平面段 | 1024 / 2974 | 拓扑、端点、层分配（E1/E2/E3/E5）冻结；flat 见 §2.5 |
| 可动平面本体 | **1110** | 每个本体 = 一段 `flat` part 的 primitive 链 |
| 冻结 lead（不可动） | 1864 | z1 面 938 + z2 面 926；作为同层 D56 索引中的不可动 blocker |
| 每本体冻结姿态 | `(A, dA, B, −dB, z)` | `A`=起点、`dA`=起点切向、`B`=终点、`dB`=到达方向的反向、`z`=物理高度；`A`/`B` 必须精确复现（位置容差 1e-7 mm，切向容差 1e-7 rad）；E1/E2/E3/E5 中 `z` 不变 |

本体模型实现：`02_engine/vbr/tasks.py` `build_planar_model`（`movable = direct or not (first or last flat)`）、`task_of`、`build_tasks`。本体与 lead 的划分保证 `n_movable = 1110`、`n_frozen = 1864`（`02_engine/selftest_geometry.py:45-48` 的断言）。
### 3.2 移动语法（L/Q/S/H）
冻结几何的每一个可动本体都被识别为由以下 move 组成的链（`02_engine/vbr/patterns.py`）：

| move | 含义 | 几何 | 参数 |
|---|---|---|---|
| `L` | 直线段 | 沿当前航向的直线 | 长度 `l`，求解得到，必须 ≥0 |
| `Q` | 四分之一圆弧 | 半径 R（或该弧自己的 R_i），转角 ±90° | 符号决定左右转 |
| `S` | short-S 双弧 | 两段相切、同半径、反向等转角的弧；横向位移 `shift`，纵向推进 `2R·sinθ`，`θ = acos(1−\|shift\|/(2R))` | `\|shift\| < 2R` |
| `H` | 半转 | 两段相邻的四分之一圆弧（同号） | 净转角 ±180° |
| `X` | 双四分之一弧（净转角 0） | 两段相邻四分之一弧（异号）；只用于冻结几何的分解识别 | 净转角 0 |

`L/Q/S/H` 的渲染保证**构造级位置与切向连续**；`X` 仅为 `decompose` 的识别产物，不进入候选流生成（候选流由 `patterns_for_turn` + `build_pattern` 生成，`S` 的 shift 取自 `shift_ladder=(0.25,0.5,0.8,1.2,1.6)` × max(半径)，见 `router.py:296-299`）。
### 3.3 精确闭合线性系统与可行性分类
对固定半径（或固定每弧半径列表）与固定 move 序列，弧组产生的位移 `D_curves` 与净航向是常量，本体姿态闭合等价于
```
B − A − D_curves = Σ_{j=1..m} l_j · u_j ,     l_j ≥ 0
```
其中 `u_j` 是第 j 条直线段的单位方向，`m` 为直线段数，未知数 `l_1..l_m`，方程 2 个（x/y）。`A = [u_1 … u_m] ∈ R^{2×m}`，`rank(A) = r ≤ 2`：

| 情形 | 判定 | 结论 |
|---|---|---|
| `m = 0` | 点方程 `B−A = D_curves` | 一般不可行（只有精确巧合可行） |
| `m = 1`, `r = 1` | 1 个未知数、1 个独立方程 | 仅当 `B−A−D_curves` 平行于该直线方向时可行，且解唯一 |
| `m = 1`, `r = 2`（不可能） | — | — |
| `m ≥ 2`, `r = 2` | 2 个独立方程 | **总是可解**，解空间维数 `m − 2`（同曲率下的形状自由度） |
| `m ≥ 2`, `r = 1`（所有直线段同向，如纯 S/H 组合净转角 0） | 1 个独立方程 | 需位移在直线方向上的分解可行；解空间维数 `m − 1`；直线长度为负时不可行 |
| 任何 `m` | 某一 `l_j < 0` | 不可行（负直线长度），除非换 move 序列或半径 |

求解实现：`patterns.solve_pattern`（`np.linalg.lstsq` 求最小范数特解 + SVD nullspace；给定 `preference` 时投影到离冻结长度最近的解；`info.rank`、`info.family_dim` 被记录，用于 E3 Part A 的可行性表）。渲染后必须通过 `G.chain_errors` 的精确检查（位置/切向连续、半径下限、板内、自交）。

**冻结几何在 R=15 下的结构普查（由 `decompose` 复算，属结构统计而非实验结果）**：1110 个本体全部可分解；`m` 的分布为 `{1:252, 2:437, 3:407, 4:14}`；秩 2 的本体 791 个、秩 1 的本体 319 个；解空间维数分布为 `{0:623, 1:472, 2:15}`，合计 **502 个连续形状自由度**（固定半径时）。这正是 §5 E3 Part A 要按结构类逐项验证的“几何可行性边界”的来源。
### 3.4 半径自由度
- 每个本体内的每个弧段半径 `R_i ≥ 15 mm` 是连续变量；V0–V3 与 F20/F25/F30 使用**每本体统一半径**，V4 允许**同一本体内不同弧组不同半径**（§4.1），V5 在半径网格上做粗扫 + 局部细化。
- 半径选择不改变 `A/dA/B/dB/z`，也不改变 move 拓扑（默认候选流先尝试冻结拓扑按新半径重解）；因此半径自由度与形状自由度（nullspace）正交：固定半径后仍有 `m−2`（或 `m−1`）维形状族，由 `preference`/nullspace 系数在候选流中隐式选择。
- 半径下限 15 mm 是**硬约束**：任何弧半径 <15 mm 的候选在渲染后立即被拒绝（`chain_errors` 的 `radius_below_min`）。
- **无回退**：任何“修不好就退回 15 mm”的行为都被禁止；冻结几何本身只是 R=15 的显式候选（见 §4.4）。
### 3.5 固定半径（E1）下的失败分类
纯半径缩放（`PlaneRouter.run_rescale` / `rescale_candidate`）的失败原因必须逐本体记录，分类为：

`no_frozen_pattern`（本体不在 move 语法内）、`closure_overdetermined`（闭合方程无解）、`negative_straight_length`、`short_s_infeasible`（\|shift\| ≥ 2R）、`outside_board`、`self_intersection`、`radius_below_min`、`render_empty`；同半径修复阶段失败原因来自 D56 索引与候选池：`spacing`、`overlap`、`tangent_touch`、`crossing_window_overlap`、`endpoint_touch`、`double_cross`、`crossing_window_excessive`、`no_candidate_generated`、`acceptance`。失败本体**必须保留在失败表中并计入 routed/failed**，不得删除或替换为冻结几何。
### 3.6 E4 的唯一例外：层分配解冻
E4 中，528 条单本体平面路由的 `target_layer` 允许在预注册域内改变（§5.5）。此时该本体的 `A/dA/B/dB/z` **不再直接冻结**，而由冻结端口 + 冻结 lead 长度 + transition footprint 解析重算：
```
A = P_s + (lead_s + footprint(dz)) · d_s ,   B = P_t + (lead_t + footprint(dz)) · d_t
dz = z_target − z_interface(route.plane) ,   footprint(dz) = 2R15·sin(acos(1−|dz|/(2R15)))
```
实现：`02_engine/vbr/tasks.py` `build_tasks_for_assignment`；该恒等式已由 `02_engine/_check_landing_formula.py` 在冻结载荷上验证。E4 其余一切（20 高度表、50 µm 栅距、500 µm 真 3D、0.08 同层规则、全部 transition 半径 15、lead 冻结、368 manual-U 与 36 native 与 92 direct 不动）保持不变。E4 的 Z 结构与 lead 不参与优化。

---
## 4. 半径与结构策略的形式化定义
### 4.1 半径策略（V0–V5 + 固定大半径对照）
实现：`02_engine/vbr/router.py` 中的 policy 类，由 `vbr/experiment.py` `make_policy` 按 `policy` 字符串分派；E2 的 arm 定义见 §5.3。

| 编号 | policy 名 | 候选半径集合 | 选择规则（形式化） | 实现路径 |
|---|---|---|---|---|
| V0 | `fixed` / `fixed_radius` | `{15}` | 所有弧固定 R=15：半径自由度为零的对照 | `router.FixedRadiusPolicy` |
| F20/F25/F30 | `fixed` | `{20}`/`{25}`/`{30}` | 所有弧固定一个大半径；用于检验“统一大半径”是否划算 | 同上 |
| V1 | `v1` / `big_first` | `{50,40,30,25,22.5,20,17.5,15}` 降序 | 候选流按大→小半径顺序生成（冻结拓扑重解 + 语法候选）；每次放置取候选池内复合分数最低者，因此大半径优先、只有在大半径未产生合法候选（或流/池上限前未产生）时才用到较小半径 | `router.BigFirstFallbackPolicy`；`PlaneRouter._candidates_uncached` |
| V2 | `v2` / `multi_radius` | 8 个半径升序 | 冻结拓扑在每个半径上全部重解，同池内与语法候选一起按复合分数联合评估；**不假设大半径更好**，由分数决定 | `router.MultiRadiusPolicy` |
| V3 | `v3` / `per_route` | 8 个半径 | 每路由半径由局部密度 `density` 与连接跨度 `span` 决定：`density≥6 或 span<20 → 15`；`density≥3 → 第二小半径(17.5)`；否则 `22.5`；候选阶梯只向下（≤ 选定半径） | `router.PerRouteAdaptivePolicy`；`radius_choices` |
| V4 | `v4` / `per_segment` | 8 个半径 | 同一本体内允许不同弧组半径：候选半径赋值族 = {统一大, 统一中(25), 统一小(15)} + {大/小交替, 小/大交替} + {仅一个弧组放大、其余 15}；每个赋值都保持相邻弧/直线相切（构造保证）；`S` 组两弧共享一个半径 | `router.PerSegmentAdaptivePolicy`；`patterns.render` |
| V5 | `v5` / `continuous` | 8 个粗半径 + 细化 | 先粗扫 8 个半径；对每个本体以“当前最佳半径”为中心、步长 1.25 mm、±`refine_steps`（E2 取 1）生成细化采样，再扫描；候选几何不缓存，**实际评估次数必须记录** | `router.ContinuousPolicy`；`PlaneRouter.radius_context` |

**V3 形式化补充（预注册）**：若实现 `_density` 字段，则其定义为“同一物理平面上、冻结 bbox 与本任务冻结 bbox 扩展 2×clearance 后相交的可动本体数”；密度必须在 `build_tasks` 阶段写入并记录。当前 `tasks.task_of` 未写 `_density`，因此**现行实现退化为仅依赖 `span`**（span<20 → 15 mm；否则 ≤22.5 mm 阶梯）。在正式出结果前必须二选一：注入上述密度定义，或把该 arm 正式改名为“span-adaptive”并在报告中声明。二者之一未完成时，V3 不得用于支持 RQ2 的“密度自适应”结论。
### 4.2 复合候选分数（仅作搜索启发式）
实现：`router.DEFAULT_SCORE`（`router.py:40-49`）与 `score_of`（`router.py:87-98`）。权重如下，全部在 SPEC 中冻结：

| 项 | 权重 | 计算 |
|---|---:|---|
| `crossing` | 10.0 | 每 1 个同平面交叉事件 |
| `small_angle` | 0.05 | 每个交叉低于 `theta_ref=45°` 的角度缺口之和（度） |
| `length` | 0.02 | 本体链长度（mm） |
| `sweep` | 0.2 | 累计绝对转角（rad） |
| `radius` | 0.1 | `15 / R_min`（R=15 时 0.1） |
| `occupancy` / `blocking` | 0.0002 / 0.05 | 本体 bbox 面积（mm²）/ bbox 与已放置本体相交的个数 |

**声明**：该分数是候选排序/局部搜索的启发式，不是实验评价指标；跨 arm 的结论必须使用 §6 的独立指标，且不得用分数差宣称“更优”。
### 4.3 结构类 G0–G5
结构过滤器实现：`router.structure_allowed(structure_filter, pattern, prims)`；E3 的 `STRUCTURES` 表见 `run_e3_structures.py:52-60`。

| 编号 | filter | 形式化定义 | 说明 |
|---|---|---|---|
| G0 | `double_90` | 恰好 2 段四分之一圆弧、位于两个独立 turn 组（不出现 S/X 组合弧） | 经典 R15 S-bend；单看弧数=2 且每弧 \|sweep\|=90° |
| G1 | `combo_arc` | move 序列含 `S` 或 `X` 组（冻结 short-S 组合弧族） | 冻结几何的组合圆弧结构 |
| G2 | `single_arc` | 链中弧数 = 1（其余为直线） | 用于检验“单弧能否连接任意姿态” |
| G3 | `double_arc` | 链中弧数 = 2 | 包含 G0 的弧数情形，但允许任意半径 |
| G4 | `multi_arc` | 链中弧数 ≥ 3 | 多弧结构 |
| G5 | `all` | 无结构限制（全部结构并集） | 自适应/混合对照 |
### 4.4 无回退规则（no-fallback）
1. 每个本体只在**该 arm 声明的半径集合**内取几何；冻结几何只在 R=15 被包含在策略半径中时作为显式候选参与（它也是 R=15 的精确对照）。
2. 修复失败 → 本体记为 `failed` 并写明原因；不得用冻结几何、不得降低半径、不得改变 `z`（E1/E2/E3/E5）来“凑合法”。
3. E1 的修复阶段只允许同半径重路由；任何跨半径回退都会污染 RQ1 的因果解释，因此被禁止。
4. 只有显式的控制 arm（V0、F20/F25/F30、E0 frozen）可以携带 R=15 或固定半径几何；其他 arm 的回退必须被记录为“发生回退”，并把该 arm 结果标为不合格。

---
## 5. 实验设计 E0–E5
### 5.0 公共约定（所有实验共享）
- **执行单元**：`experiment.run_batch(exp_dir, jobs, workers)`。每个 job 的配置被展开到 20 个独立平面问题 (job_id, config, seed, z)，进程池 spawn，每 worker 加载一次冻结模型；父进程对每个组装布局做一次**权威审计** `audit_layout`（D56 逐平面 + 交叉统计 + 几何普查）。
- **等预算定义（操作性）**：同一实验内所有 arm 使用相同的 `budget`（每任务候选流上限）、`pool`（每次放置最多评分的合法候选数）、`polish_rounds`（局部搜索轮数）、平面顺序规则（`PlaneRouter.order`：干涉数降序 → 冻结模式长度降序 → seed jitter → key）与同一组配对种子。`budget` 是上限而非固定工作量，因此**每个 job 必须记录 `d56_evaluations`、`candidates_generated`、`legal_candidates`、`accepted_moves` 的实测值**（`summary` 与 `plane_results[].counters`）。若两 arm 实测 `d56_evaluations` 相差 >20%，除原始结果外还必须报告按评估数归一化的对照；不得用未记录工作量的“更优”结论。
- **计数口径**：`counters` 只统计候选评分阶段的 D56 评估；最终审计（`audit_layout`）、seed 阶段的合法性检查、验证器的独立复算不计入 `counters`。论文中引用预算时必须说明这一口径。
- **配对种子**：同一种子在不同 arm 中产生相同的确定性顺序抖动（`router._stable_jitter` = sha1(`seed:key`)）与相同候选几何（cacheable policy 的候选缓存键不含 seed；V5 不缓存但生成确定）。比较必须在**逐种子配对**后进行。
- **统计口径**：3–5 个配对种子不足以做显著性检验；只报告中位数、种子极差、逐种子配对差，并遵守 §1.3 H9 的“可分辨”判据。禁止只报最好种子。
- **记录完整性**：每个 job 的 `layout_summary.json` 必须包含 `summary`（`experiment.summarize` 的完整行）、`plane_results`（含 counters 与失败记录）、`failures`、`audit_geometry`、`audit_per_plane`、`policy`；完全成功（`routed_bodies == expected_bodies == 1110`）时额外写 `routes_l3d.json` 与 `assembly.json`。
### 5.1 E0 — 基线回放与独立复算
**目的**：证明评测链本身可信：冻结载荷完整、冻结基线的 1283/1221 能被两套独立方法复算、冻结验证器通过、审计脚本的所有表可重建。

| 检查 | 方法 | 成功判据 |
|---|---|---|
| 载荷哈希 | `01_audit/extract_baseline.py` 逐文件 SHA256 核对（排除 `SHA256SUMS.csv` 自身行） | 10/10 匹配，例外见 §2.8 |
| 端口契约 | 1024 路由的 2048 端口坐标 + 起止切向（含 15 条 arc-first 例外） | 位置误差 ≤1e-9 mm、切向误差 ≤1e-9 rad |
| D56 重算（同一索引、独立代码路径） | `extract_baseline.py` 逐平面重建 D56 strict 索引并重算 | 1283 事件 / 1221 对 / 647 条路由 / max 17，逐平面对应 |
| 独立解析重算（不同几何内核） | `02_engine/selftest_geometry.py` 用 `vbr.geometry.crossings_between` 解析求交复算 | 1283 事件；断言失败即中止 |
| 冻结验证器 | `00_baseline_frozen/validation.json`（独立进程、冻结验证器） | `validation_pass=true`、`violation_count=0`、正负一致性测试 7/7 |
| 驱动回放 | E1 的 `E0_frozen` job（`mode='frozen'`） | `crossings=1283`、`crossing_pairs=1221` |

失败处理：任一项不成立 → **停止全部实验**，先修评测链，不得进入 E1。E0 不产生“结果”，只产生可信性证据；其输出保存在 `01_audit/` 与 E1 的 `E0_frozen` 结果中。
### 5.2 E1 — 固定半径扫描
**目的**：回答 RQ1。冻结拓扑与层分配不变，只把本体弧半径统一放大，并只修复“在**同一半径**下不可行/非法”的本体。

**臂表**（`mode='rescale'`，`repair=True`，`budget=160`，`pool=48`，`workers=12`，`seed=0`，每个 R 1 次确定性运行；E1 的候选流顺序确定，若重复运行必须逐位一致）：

| arm | R (mm) | 角色 | 冻结 vs 变化 |
|---|---:|---|---|
| E0_frozen | 15 | 回放对照 | 全部冻结 |
| R01 | 15.0 | 纯缩放精确对照（应 0 修复） | 半径不变 |
| R02 | 17.5 | 扫描 | 只变半径 |
| R03 | 20.0 | 扫描 | 只变半径 |
| R04 | 22.5 | 扫描 | 只变半径 |
| R05 | 25.0 | 扫描 | 只变半径 |
| R06 | 30.0 | 扫描 | 只变半径 |
| R07 | 40.0 | 扫描 | 只变半径 |
| R08 | 50.0 | 扫描（边界压力） | 只变半径 |

**协议**：(1) 每个本体先用冻结拓扑在新半径下精确重解（`rescale_candidate`，以冻结直线长度为 preference，保证 R=15 时逐位复现冻结几何）；(2) 重解后做精确几何检查与同层 D56 合法性检查；(3) 不合法/不可行的本体在**同一半径**下由策略候选流重路由（`pool=48`）；(4) 仍失败者记 `failed` 并列出原因。**禁止回退 15 mm**。跨平面顺序按干涉降序；先放置者成为后者 blocker，最终由父进程权威审计。

**记录**：`03_experiments/E1_fixed_radius/<arm>/layout_summary.json`（含 `summary`、`rescale`、`failures`、`audit_per_plane`、`audit_angle_thresholds`、`policy`）、`failed_bodies.csv`、`per_plane.csv`、`per_route.csv`、完全成功时的 `routes_l3d.json`/`assembly.json`；汇总 `E1_fixed_radius_comparison.csv/json`。

**成功/失败判据**：R=15 臂必须 `crossings=1283`、`crossing_pairs=1221`、0 修复、0 失败（hard gate）；其他 R 臂报告 `routed_bodies/1110`、`failed_bodies`、逐平面 violations、交叉指标。**部分布局的交叉数不能与 1283 直接比较**：每个 R 还必须报告 **matched-subset 对比**——把该 R 的布局限制在“该 R 实际成功路由的路由子集”上，与同子集的 R=15 基线交叉数比较（`run_e1_fixed_radius.matched_subset`）。

**负结果报告**：若所有 R 的 matched ΔN_x ≥ 0，H1 被证伪，必须如实写“固定半径扫描未降低交叉”；修复失败率随 R 上升的曲线同样必须报告，不允许只挑成功本体多的 R。
### 5.3 E2 — 可变半径策略（等预算局部搜索）
**目的**：回答 RQ2/RQ6。所有 arm 从**冻结 G4 布局**出发，在同一等预算局部搜索下只改变半径策略。

**公共配置**：`mode='best_effort'`（`seed_frozen` 后跑 `run_local_search`）、`budget=140`、`pool=24`、`polish_rounds=2`、`top_k=None`（对所有已放置本体按交叉负担排序）、`workers=16`。

| arm | policy | radii_mm | 种子 | 运行数 | 角色 |
|---|---|---|---:|---:|---|
| E0_frozen | frozen | — | — | 1 | 冻结基线回放 |
| V0_fixed_R15 | `fixed` | `[15]` | 0–4 | 5 | 控制：无半径自由度，但有同预算搜索 |
| F20_fixed_R20 | `fixed` | `[20]` | 0–2 | 3 | 统一大半径对照 |
| F25_fixed_R25 | `fixed` | `[25]` | 0–2 | 3 | 统一大半径对照 |
| F30_fixed_R30 | `fixed` | `[30]` | 0–2 | 3 | 统一大半径对照 |
| V1_big_first | `v1` | 8 半径降序 | 0–2 | 3 | 大半径优先 + 回退 |
| V2_multi_radius | `v2` | 8 半径升序 | 0–4 | 5 | 多半径联合评分（主候选） |
| V3_per_route | `v3` | 8 半径 | 0–2 | 3 | 逐路由自适应 |
| V4_per_segment | `v4` | 8 半径 | 0–4 | 5 | 逐弧段混合半径（主候选） |
| V5_continuous | `v5` | 8 粗半径 + 1.25 mm 细化（`refine_steps=1`） | 0–2 | 3 | 连续细化搜索 |

共 34 个 job（含 E0）。**成功判据**：`routed_bodies=1110`、0 失败、0 同层 violation、双层验证通过（§7）；`total_body_length_mm`、`j_kappa` 等按 §6 记录。**负结果**：若 V1–V5 均未在可分辨意义（§1.3 H9）上优于 V0，则写“在本协议的可变半径搜索空间内未观察到相对固定 R15 的收益”，不得改口径重挑种子。
### 5.4 E3 — 结构族 G0–G5
**目的**：回答 RQ3。分三部分，A 是纯几何（无路由），B 是强制结构路由，C 是组合圆弧本体的替代统计（由 A 的数据导出，不单独跑路由）。

**Part A（精确几何可行性，无 D56 合法性要求）**：对每个可动本体、每个结构类、每个半径问“是否存在精确闭合姿态的链”。实现 `run_e3_structures.feasibility_stream`：单任务 `PlaneRouter`，`budget=48`、`max_groups=3`、`structure_filter=filter`、`min_radius_mm=radius`，只要候选流中出现任何 `render_errors == []` 的候选即判可行（记录 `*_structure` 命中类别）。

| 维度 | 取值 |
|---|---|
| 本体 | 1110 个可动本体（全量） |
| 结构类 | G0, G1, G2, G3, G4, G5（`--part-a-radii` 默认 `15,20,25,30,40,50`） |
| 半径 | 15, 20, 25, 30, 40, 50 mm（每个结构类 × 每个半径） |
| 评价量 | 该 (structure, radius) 下可行本体数、按本体记录 6 个布尔列、组合圆弧本体可被 G2/G0 替代的计数 |

规模：1110 × 6 结构 × 6 半径 = 39 960 次可行性判定；输出 `structure_feasibility.csv` + `structure_feasibility_summary.json`。

**Part B（强制结构路由）**：`mode='router'`（从空板 greedy + polish），`policy='fixed'`，`structure_filter` 为对应结构类，`budget=120`、`pool=24`、`rounds=2`、`seed=0`。

| 结构 \ 半径 | 15 mm | 20 mm | 25 mm |
|---|---|---|---|
| G0 double_90 | G0_R15 | G0_R20 | G0_R25 |
| G1 combo_arc | G1_R15 | G1_R20 | G1_R25 |
| G2 single_arc | G2_R15 | G2_R20 | G2_R25 |
| G3 double_arc | G3_R15 | G3_R20 | G3_R25 |
| G4 multi_arc | G4_R15 | G4_R20 | G4_R25 |
| G5 all | G5_R15 | G5_R20 | G5_R25 |

外加 `E0_frozen`，共 19 个 job；各自输出 `layout_summary.json`、`per_plane.csv`（完全成功时 `routes_l3d.json`），汇总 `E3_structure_routing_comparison.csv/json`。

**Part C（原组合圆弧本体的替代统计）**：对 Part A 中 `frozen_structure = combo_arc`（冻结 pattern 含 S/X）的本体，按半径统计可被 G2（单弧）替代、可被 G0（双 90°）替代、可被任一更简单结构替代的本体数；数据已在 Part A 的 CSV 与 summary 中，不额外路由。

**成功/失败判据与负结果**：Part A 是精确几何命题，不存在“部分成功”口径；Part B 的全部失败本体必须逐条报告原因；若某结构类在 Part B 中大量失败，不得把失败样本从分母中剔除。G2 的不可行率若接近 100%，按 H3 的预测原样报告（这正是“单弧不能连接任意姿态”的可行性证据）。
### 5.5 E4 — 层分配 × 半径联合优化
**目的**：回答 RQ4/RQ8。硬约束一律不动：1024 连接、端口、板、20 高度/50 µm、工艺、全部 transition、368 manual-U、36 native、92 interface-direct、lead。

**(a) 层分配 SA**：对 528 条单本体平面（2-transition、非 manual、非 direct）路由，在**精确端口弦交叉图**上做模拟退火。实现：`vbr/layer_assign.py`（`chord_conflict_matrix`、`build_instance`、`anneal`、`multi_seed`）。

| 参数 | 值 | 来源 |
|---|---|---|
| 可重分配路由 | 528 = 896 条 2-transition 路由 − 368 manual-U | `tasks.reassignable_routes` |
| 目标函数 | 弦交叉对总数（可重分配内部 + 对冻结路由的固定交叉） | `layer_assign.total_cost` |
| 退火参数 | `iterations=60000`、`t_start=2.0`、`t_end=0.02` | `layer_assign.anneal` 默认；E4 driver `--sa-iterations 60000` |
| 种子 | 0–4（5 个配对种子），取 `chord_crossings` 最小者 | `--seeds 5`；`multi_seed` |
| 域 | z1 侧路由：`{2,3,4,5,6,7,20}`；z2 侧路由：`8…18` | `tasks.reassignable_routes:294-295` |

**已知实现冲突（必须在正式 E4 前解决或显式声明）**：528 条中有 45 条（全部是 `plane='z1'` 且冻结层为 8/10/11/13 的路由）的冻结层不落入上述域；而 SA 的初始解取冻结层，因此初始状态是“域外解”。两个可接受的处理：①把域改成“必须包含冻结层”的域并重跑；②正式把 E4 解释为“半侧约束下的层重分配”，在报告中列出这 45 条的影响，并禁止把 J2/J3 与 J0/J1 的全部差异归因于层自由度。未做其中之一时，J2–J4 不得用于 RQ4。

**(b) 臂表**（每臂 5 个种子 0–4；`budget=140`、`pool=24`、`polish_rounds=2`、`workers=16`；J2–J4 通过 `planes_optimized.json` 初始化）：

| arm | 层分配 | 半径策略 | mode | 角色 |
|---|---|---|---|---|
| J0 | 原始冻结 | 冻结 R15 几何 | `frozen` | 基线 |
| J1 | 原始冻结 | V2 自适应（8 半径） | `best_effort` | 只优化半径 |
| J2 | SA 优化 | 固定 R15 | `init_router` | 只优化层分配 |
| J3 | SA 优化 | V2 自适应 | `init_router` | 联合（主候选） |
| J4 | SA 优化 | V4 逐弧段 | `init_router` | 联合 + 混合半径 |

共 21 个 job（J0 1 个 + 4 臂 × 5 种子）。J2–J4 的初始化：先按新层分配用冻结拓扑在 R=15 重解落点姿态（`seed_by_rescale`），不可行者由策略补路由，然后跑同一等预算局部搜索。

**(c) 代理警告（强制写入报告与图）**：弦交叉只是**层分配阶段的代理**；真实同平面交叉必须由最终几何用 D56 严格索引重新测量，二者必须并排报告。若某 arm 的 chord 交叉下降而真实交叉未下降（或上升），结论必须以真实交叉为准，并说明代理失效。

**(d) 记录**：`layer_assignment_sa.json`（5 个种子的历史与最佳解）、`layer_assignment.csv`（1024 行的 frozen/optimized/changed）、`planes_optimized.json` + `planes_optimized_summary.json`、`E4_joint_comparison.csv/json`、各 job 的 `layout_summary.json`/`per_plane.csv`/`per_route.csv`。

**(e) 成功/失败与负结果**：J2–J4 必须 `routed_bodies=1110`、0 失败、0 violation；若联合臂不如单独臂，按 RQ4 的证伪条件报告“联合无增益”。E4 候选的**验证层**必须按 §7.5 的特殊规定执行（层分配改变后，冻结验证器的“契约”组需重新生成 assignment/层元数据）。
### 5.6 E5 — 最小交叉角约束 × 半径策略
**目的**：回答 RQ5。θ ∈ {5, 15, 30, 45, 60}°；历史 5° = 无额外约束（基线最小值 5.1538° > 5°）。臂 × θ 全组合。

| 臂 | 半径策略 | θ=5 | θ=15 | θ=30 | θ=45 | θ=60 |
|---|---|---|---|---|---|---|
| A_fixed_R15 | `fixed`，R=15 | A-θ05 | A-θ15 | A-θ30 | A-θ45 | A-θ60 |
| B_variable | V2 多半径 | B-θ05 | B-θ15 | B-θ30 | B-θ45 | B-θ60 |

配置：`mode='angle_repair'`、`budget=160`、`pool=32`、`polish_rounds=2`、`workers=12`；协议种子 **0–4（5 个配对种子；驱动默认 `--seeds 2` 不满足本规范，必须显式 `--seeds 5`）**；共 2 × 5 × 5 = 50 个 job。

**协议（预注册，必须逐步执行并记录）**：(1) 以 θ 为门限构造 D56 索引（`min_cross_angle_deg=θ`，低于 θ 的交叉视为非法 `tangent_touch`）；(2) **检测阶段**：枚举当前布局中所有实际交叉角 < θ 的路由（用历史 5° 索引或直接解析求交枚举，绝不能因为“约束索引判非法且不返回交叉列表”而得到空的违规集合）；(3) **拆线阶段**：把每一步检测到的所有违规路由 rip-up，记录 `angle_violating_routes_ripped`；(4) **重路由阶段**：在 θ 约束索引下按难度顺序重新放置这些路由；(5) 同预算局部搜索（`run_local_search`）；(6) 父进程权威审计必须使用 θ 索引重测。**任何无法重路由的路由记为失败；一旦存在未满足的 θ，该 arm 判为 `constraint_satisfied=false`，绝不把违规布局重标记为合法。**

**成功/失败判据**：成功 = `routed_bodies=1110`、0 失败、0 violation、实测最小交叉角 ≥ θ−1e-9；否则为失败并在表中标 `infeasible`（含 θ 与臂）。**负结果**：θ 越大可行臂越少是预期行为；若 θ=15° 也无任何合法解，按 H5 直接报告“更严格角度门限在本拓扑/预算下不可行”，并保留全部失败原因与失败路由清单。

**已知实现问题（必须在正式 E5 前修复，否则该实验无效）**：现行 `PlaneRouter.run_angle_repair`（`router.py:900-934`）用 `check(...).crossings` 找违规，但受到 θ 约束的 strict 索引在遇到 <θ 的交叉时会提前返回 `tangent_touch` 且**不返回 crossings**，因此违规集合会为空、不发生任何拆线，后续局部搜索还会把“非法旧布局的分数”当作改进基线。修复要求：检测阶段必须使用 5° 索引（或独立解析枚举）得到 <θ 交叉集合；重路由阶段才切换到 θ 索引。§9.9 的启动前检查为此设硬断言：θ>5 时 `angle_violating_routes_ripped` 必须 >0，且 θ 索引审计必须复现“存在违规”的初始事实。

---
## 6. 统一评价指标
所有指标由 `experiment.audit_layout` + `summarize` + 验证器输出计算，**同一 arm 的同一指标只允许一个定义**；任何新指标必须先写入本节再使用。
### 6.1 完备性
| 指标 | 定义 | 来源 |
|---|---|---|
| `routed_bodies` / `expected_bodies` | 已放置可动本体数 / 1110 | `_assemble_result` |
| `routed_all` | `routed_bodies == expected_bodies` | `summarize` |
| `failed_bodies` | 失败本体数；每条失败记录含 `route_id`、`key`、`z_mm`、`reason`、`evaluation_count`、`rejection_counts` | `failed_records` |
| 失败原因分类 | 几何类与 D56 类见 §3.5；计数写 `rejection_counts` | `router.try_place` |
### 6.2 交叉指标
| 指标 | 定义 |
|---|---|
| `crossings` / `crossing_pairs` | 同平面交叉事件数 / 去重后的路由对（D56 strict，逐物理 z） |
| `routes_with_crossings` | 至少参与一次交叉的路由数 |
| `mean/p95/max_crossings_per_route` | 单路由交叉负担的均值 / P95 / 最大（P95 定义：对 1024 条全路由排序后取 `round(0.95·(n−1))` 位置，见 `tasks.crossing_angle_summary`） |
| `crossings_by_plane` | 每个物理 z 的事件数与路由对数（20 行表） |
| `min/mean/max_angle_deg` | 交叉角极值与均值（按事件） |
| 角度分桶 | `lt_15 / lt_30 / lt_45 / lt_60 / lt_90` 事件数（严格小于） |
| 角度约束满足 | `min_angle_deg ≥ θ_min − 1e-9` 且 0 violation（E5 专用） |
### 6.3 几何指标
| 指标 | 定义 |
|---|---|
| `total/mean/p95/max_body_length_mm` | 可动本体链长（mm）；P95 同上口径 |
| `min_radius_mm` / `mean_radius_mm` / `radius_histogram` | 全部弧段半径的最小值/均值/分布（按弧计数） |
| `cumulative_abs_sweep_rad` | `Σ_arcs abs(θ_i)`（rad） |
| `arc_length_weighted_mean_curvature`（1/mm） | `Σ_arcs abs(θ_i) / Σ_arcs L_i`（等价于按弧长加权平均曲率；L_i=R_i·abs(θ_i)）；`arc_count`/`n_arcs` 分布另记 |
| `combo_arc_count` | 冻结 pattern 含 S/X 组的本体数（E3 Part A 的 `frozen_structure`） |
| `n_transitions` / lift count | 全部 transition 数（E1/E2/E3/E5 恒为 1950；E4 允许因层分配变化而改变，必须记录） |
| `per_layer_route_count` | 每个物理高度上的路由/本体数（20 行表） |
| `min_3d_clearance_mm` | 冻结验证器的独立最小真 3D 间距；补充验证器 c6 的采样值（0.02 mm 步长）必须并排报告 |
| `min_same_plane_non_crossing_centerline_mm` | 非交叉同层最小中心线间距（D56 `min_spacing_mm`） |
| `min_crossing_angle_deg` | 见 §6.2 |
### 6.4 算法指标
| 指标 | 定义 |
|---|---|
| 运行时间 | `seconds`（单 job 所有平面的候选评分时间之和）与批次 wall time（`run_batch` 返回） |
| `d56_evaluations` | 候选评分阶段的 D56 评估次数（不含最终审计） |
| `candidates_generated` / `legal_candidates` / `accepted_moves` | 生成并被评估的候选数 / 合法候选数 / 局部搜索接受的改进移动数 |
| 预算参数 | `budget`、`pool`、`polish_rounds`、`max_groups`、`max_patterns=90`、`shift_ladder`（记录在 `policy`/config 中） |
| 失败分类计数 | 见 §3.5；E5 额外记录 `angle_violating_routes_ripped` |
### 6.5 几何曲率代理 J_kappa 与“不是光学损耗”的声明
```
J_kappa = Σ_i |θ_i| / R_i        [1/mm]
```
对每段圆弧 `κ_i = 1/R_i`、弧长 `ds = R_i|θ_i|`，故 `J_kappa = Σ_i ∫_arc κ² ds`，即整条布局的曲率平方积分（几何量）。实现：`vbr/geometry.py:91-105` `j_kappa`。

**强制声明（必须原样出现在论文方法/结果处）**：`J_kappa` 是**几何曲率代理**，不是弯曲损耗；本实验不把任何半径、交叉数或 `J_kappa` 换算为 dB。冻结工艺参数明确写明弯曲损耗与交叉损耗均为 `unknown_uncalibrated`（`four_side_1024/fslw/config.py:26-37` `BEND_LOSS`/`CROSSING_LOSS`），R=15 mm 只是几何约束。
### 6.6 未来 RSoft 弯曲损耗—半径曲线的预留接口
预注册一个**只读、可选、不影响几何结论**的后处理接口，文件 `06_reports/bend_loss_vs_radius.json`：

| 字段 | 类型 | 含义 |
|---|---|---|
| `schema` | str | `bend_loss_vs_radius_v1` |
| `source` | str | 曲线来源（RSoft 仿真/文献/实测）与版本 |
| `radius_points_mm` | list[float] | 采样半径，必须覆盖实验用到的半径集合 |
| `loss_db_per_90deg_turn` | list[float] | 每个 90° 弧的损耗 |
| `uncertainty` | list[float] 或 null | 不确定度；未知时写 null |
| `confirmed` | bool | 是否已确认可用于定量结论（未确认时必须为 false） |

规则：在该文件 `confirmed=true` 且来源可追溯之前，任何“损耗更低/更高”的表述均禁止；`J_kappa`、交叉数与半径分布可以报告为几何指标，报告必须显式说明尚未换算为光学损耗。接口只允许读取 `03_experiments` 的几何结果，不得反向修改几何或触发重跑。
### 6.7 指标一致性规则
1. 所有交叉指标必须来自 `audit_layout` 的同一次测量；禁止一个图用一个口径、另一个图用另一种口径。
2. 冻结验证器的 `counts.same_plane_crossings` 与实验审计的 `crossings` 必须一致；若不一致，以验证器为准并说明差异原因（例如验证器把同层 flat 视为独立“route”的方式不同）。
3. 补充验证器的解析交叉（c8/c11）与 D56 索引统计必须并排报告；两者不一致时不得只引用其中一个。
4. 部分布局（有失败本体）的交叉数必须标注 `routed_routes` 与 matched-subset 口径；禁止把部分布局数字与 1283 直接比较。

---
## 7. 独立验证规范
### 7.1 双层验证
每个最终候选（每个 arm × 每个种子、每个 R/θ 组合）必须通过**两层独立验证**，在报告中被认定为“合法”之前不得跳过：

| 层 | 实现 | 独立性 | 作用 |
|---|---|---|---|
| A. 冻结项目验证器 | `four_side_1024.fanout1024.xyzrouter.validate_xyz`（包装 `native3d.validate_native3d`），在**新子进程**、**20 高度 profile** 下运行 | 与 baseline 验证完全相同的一行代码，未修改任何阈值 | true-3D clearance、lift/transition 合法性、完整路由契约、manual 契约、D56 交叉 |
| B. 补充可变半径验证器 | `04_validation/validate_candidate.py` | 从零实现 11 项检查，复用冻结工艺数字，不复用 router | 可变半径新增的合法性（逐弧半径、混合半径相切、广义组合弧、解析交叉复核） |
### 7.2 11 项必需检查（补充验证器 B 的 c1–c11）
| 编号 | 检查 | 内容 | 由谁实现 |
|---|---|---|---|
| c1 | `c1_connections` | 1024 条路由身份、`(source_endpoint, target_endpoint)` 对不变；无缺失/重复 | `validate_candidate.check_connections` |
| c2 | `c2_port_positions` | 2048 个端口坐标不变（容差 1e-7 mm） | `check_ports` |
| c3 | `c3_port_directions` | 起点切向 = inward、终点到达切向 = −inward（容差 1e-6 rad） | `check_ports` |
| c4 | `c4_min_bend_radius` | 每个 flat 弧与每个 transition 半径 ≥15 mm；输出半径直方图 | `check_radius` |
| c5 | `c5_continuity` | 所有 primitives 之间、flat 与 transition 之间位置连续（1e-7 mm）且切向连续（1e-6 rad） | `check_continuity` |
| c6 | `c6_min_3d_clearance` | 真 3D 中心线间距 ≥0.05 mm，采样步长 0.02 mm（含 transition 采样） | `check_3d_clearance` |
| c7 | `c7_layer_pitch` | 20 个物理高度、栅距 ≥0.05 mm、不出现模型外高度 | `check_layer_pitch` |
| c8 | `c8_collision` | 同层：无 overlap / 相切贴合 / 自交 / 非法贴近；合法横跨交叉不判违规（交叉窗规则由冻结验证器 D56 层负责）；输出交叉事件表 | `check_same_plane` + `vbr.geometry` 解析求交 |
| c9 | `c9_board` | 全部中心线在 150×150 mm 板内 | `check_board` |
| c10 | `c10_lift_structure` | flat/transition 交替、transition 必须两 flat 之间、R15、\|dz\|≤0.45、footprint 公式一致、transition 数与声明一致 | `check_lift_structure` |
| c11 | `c11_crossing_angle` | 所有实测交叉角 ≥ 请求的 θ_min（E5 用 θ；其他实验 θ=5） | `check_same_plane` |

补充验证器额外输出：`crossing_events`、`per_route_burden`、`min_radius`、`min_3d_clearance`、`same_plane_crossings/pairs`、`theta_min_deg`、`routes_sha256`、用时。
### 7.3 冻结项目验证器的复用方式
`04_validation/validate_candidate.py` 的 `run_frozen_validator` 在**子进程**中执行（cwd = router root）：
```python
from four_side_1024.fanout1024.coldstart20 import bootstrap as B
B.assert_20_height_profile('variable_bend_radius_validation')
from four_side_1024.fanout1024.xyzrouter import validate_xyz as V
sys.exit(V.main(['--run-dir', <run_dir>, '--out-dir', <out>/frozen,
                 '--baseline-dir', <实验的 00_baseline_frozen>,
                 '--manual-policy', 'fully_optimizable']))
```
- `run_dir` = `<out>/run_dir`：候选 `routes_l3d.json` + 冻结的 `assignment_1024.csv`、`layer_planes.json`、`physical_layer_stack.json`、`process_rules.json`（E1/E2/E3/E5 适用）；输出 `<out>/frozen/validation.json`、`<out>/logs/frozen_project_validator.log`。
- **必须安装 20 高度 profile**（`coldstart20.bootstrap`；`assert_20_height_profile` 会在未安装时直接报错）。禁止用 21 高度默认模型验证本实验。
- 冻结验证器的 11 个检查组（来自 `validation.json`）：`model`、`coverage`、`structure`、`native_metadata`、`radius`、`glass`、`clearance`、`ports`、`crossings`、`manual_frozen`、`synthetic`；其中 `GEOMETRY_CHECKS = (structure, native_metadata, radius, glass, clearance, crossings)`、`CONTRACT_CHECKS = (coverage, ports, manual_frozen, model, synthetic)`（`validate_native3d.py:2334-2337`）。7 项正负一致性测试（`validator_consistency_tests.json`）必须保持 7/7。
- **不要**用 `reheight21.validate21` 验证 native-3D 布局：它是 pre-Native-3D 五段结构契约，会报 *contract* 不匹配而不是几何违规（`00_baseline_frozen/validator_report.md` 末段）。
### 7.4 为可变半径新增的验证逻辑（补充验证器相对冻结验证器的增量）
1. **逐弧半径**：每个弧独立半径 `R_i ≥ 15`，不再假设全布局统一 R；混合半径（同一本体不同弧不同 R）合法，半径直方图与每本体最小半径必须记录。
2. **混合半径切向连续**：相邻弧/弧-线连接点必须精确位置连续 + 切向连续；因此“只改一个半径参数而引入折角”的几何一定被判违规。
3. **广义组合弧**：两段相邻、反向、等转角幅度的弧允许各自独立半径 `R1, R2 ≥ 15`（冻结规则只接受单一全局 R），但必须满足 c5 的连续性。
4. **独立交叉复核**：`c8/c11` 用与 D56 索引不同的解析求交内核（`vbr.geometry.crossings_between`）重新枚举交叉；与冻结验证器的 D56 计数并排报告。
5. **采样 3D 间距**：c6 自行对 transition（解析两弧 S 曲线）与 flat 链采样到 0.02 mm，独立复核 0.05 mm 真 3D 规则。
6. **端口约束**：c2/c3 同时验证 15 条 arc-first 路由的端口位置与切向（不要求首 primitive 为直线）。
7. **层分配一致性（E4）**：当 `target_layer` 改变时，c7 + 补充的“每侧 512 条路由”不变量 + 高度表合法性共同约束；见 §7.5。
### 7.5 E4 候选的验证特殊规定
E4 解冻层分配，冻结验证器的部分契约组按定义会失配。规则：

1. E4 候选必须由 `layer_assignment.csv` 的 `optimized_layer` 重新生成：`routes_l3d.json` 的每条路由 `target_layer/target_plane/target_z_mm/layer_sequence/layer_z_sequence/body_heights/layers_used/length_mm/xy_length_mm/n_mid_transitions/mid_transitions/body_heights` 等元数据必须按新几何重算并写回；`assignment_1024.csv` 必须与新的 `target_layer` 一致。**未做此重算的 E4 候选不得送冻结验证器**（否则报的是元数据契约不一致，不是几何违规）。
2. 冻结验证器在 E4 上运行时，`coverage`、`native_metadata`、`manual_frozen` 中与“层分配”相关的失配必须在验证报告中逐条标注为 `expected_changed_by_E4`，不得静默忽略；`structure`、`radius`、`glass`、`clearance`、`crossings`、`synthetic` 组仍必须全绿。
3. 补充验证器的 c1–c11 全部为 E4 的**绑定判据**；其中 c7 额外检查“z1 侧路由数 = 512、z2 侧路由数 = 512”的不变量（冻结验证器 `check_coverage` 的同一条约束，`validate_native3d.py:743-765`）。
4. E4 若无法满足上述元数据重算，则 E4 的最终结论只能用补充验证器 + 手工列出的“契约差异清单”支撑，并在论文中明确声明。
### 7.6 判定与硬性门槛
- **合法判据**：`supplementary_pass == True` **且** `frozen_validator_pass == True`（E4 按 §7.5 的例外表）**且** `routes_sha256` 已记录且与验证的 payload 一致。每个 arm 至少验证每个种子、每个 R/θ 的完全成功布局；部分布局也必须有验证记录，报告中标注 `partial`。
- 验证器自身必须先在冻结基线上复跑并通过（E0），否则不得用其判定新候选。
- 所有验证输出（`validation.json`、`frozen/validation.json`、日志）必须随 arm 归档到 `04_validation/candidates/<label>/`，并记录耗时与 exit code。

---
## 8. 图表与数据交付清单
### 8.1 必需图表（11 张，全部来自真实实验数据）
图由 `05_figures/make_figures.py` 统一生成（该脚本为交付要求，见 §10.5），每张图必须有同名 CSV 数据文件 `05_figures/data/Fxx_*.csv`。

| 编 号 | 图内容 | 数据来源（CSV/JSON） |
|---|---|---|
| F01 | 基线审计复现：逐平面 D56 重算 vs 冻结公开值；总事件/交叉对的 D56 与解析双复算 | `01_audit/audit_plane_crossings.csv`、`01_audit/audit_crossing_events.csv`、`inventory.json` `crossings.recount` |
| F02 | E1 固定半径扫描主曲线：crossings、matched ΔN_x、failed bodies vs R | `03_experiments/E1_fixed_radius/E1_fixed_radius_comparison.csv` |
| F03 | E1 逐平面交叉热图（R × 20 平面）与逐平面 violations | 各 R 的 `layout_summary.json` `audit_per_plane` |
| F04 | E2 策略对比：配对各 arm 的 crossings / length / J_kappa / arc_count（误差条 = 种子极差） | `E2_variable_radius_comparison.csv` |
| F05 | E2 半径使用分布：每 arm 的 `radius_histogram`、`bodies_with_mixed_radii` | 各 job 的 `layout_summary.json` `audit_geometry` |
| F06 | E2 交叉角分布：每 arm 的 lt15/lt30/lt45/lt60 与 min angle | `E2_variable_radius_comparison.csv` + `audit_angle_thresholds` |
| F07 | E3-A 结构可行性矩阵：6 结构 × 6 半径的可行本体数；组合圆弧可替代计数 | `E3_structures/structure_feasibility_summary.json`、`structure_feasibility.csv` |
| F08 | E3-B 强制结构路由：crossings / length / failed 随结构类（3 个半径） | `E3_structure_routing_comparison.csv` |
| F09 | E4 层分配：SA 每种子 chord 代价、逐 arm 真实交叉；moved routes 直方图 | `E4_joint_layer_radius/layer_assignment_sa.json`、`E4_joint_comparison.csv`、`layer_assignment.csv` |
| F10 | E5 角度约束前沿：θ 与可达 crossings / infeasible 比例（两 arm，种子范围） | `E5_angle_constraint/E5_angle_comparison.csv` |
| F11 | 全局几何画像：基线 vs 最佳合法候选的每高度本体数/长度/交叉、弧半径与弧数分布、J_kappa 分项 | `00_baseline_frozen/crossing_stats.json` + 选定候选 `layout_summary.json` |
### 8.2 必需数据交付
1. **审计层**：`01_audit/inventory.json`、`tasks_by_plane.json`、`audit_parts.csv`、`audit_routes.csv`、`audit_plane_crossings.csv`、`audit_crossing_events.csv`、`audit_hash_check.csv`。
2. **实验层**：E1–E5 的 comparison CSV/JSON；每个 job 的 `layout_summary.json`、`failed_bodies.csv`、`per_plane.csv`、`per_route.csv`、完全成功时的 `routes_l3d.json` + `assembly.json`；E4 的 `layer_assignment_sa.json`、`layer_assignment.csv`、`planes_optimized.json`、`planes_optimized_summary.json`；E3 的 `structure_feasibility.csv`、`structure_feasibility_summary.json`。
3. **验证层**：每个最终候选 `validation.json`（补充 11 项 + summary + crossing_events）、`frozen/validation.json`、`logs/frozen_project_validator.log`。
4. **图与表 / 日志**：F01–F11 的 `.csv` + `.png`（可选 `.pdf`），`06_reports/report_tables/*.csv`、`06_reports/claims_ledger.csv`（每条结论 ↔ 图号 ↔ CSV ↔ run id ↔ 关键数字）、`07_logs/*.log`、`06_reports/SPEC_AMENDMENTS.md`。
### 8.3 原始数据政策
- 每张图必须由脚本从 §8.2 的真实数据文件生成；禁止手绘、手填、估算或从图片反推数字。
- 每张图必须有 CSV 孪生文件；图与 CSV 必须能由同一条命令确定性重建（固定输入哈希记录在 CSV 头部或 `05_figures/data/manifest.json`）。
- 缺失的 arm 显示 “N/A (not run)”，不得用其他 arm 数据替代；未通过验证的候选不得出现在“最佳布局”图中。
- 所有百分比/中位数必须在报告中说明分母（全部 1110 本体、或成功路由子集、或全部种子的哪一统计量）。

---
## 9. 执行原则与负结果处理
### 9.1 分阶段执行（每阶段有 gate）
| 阶段 | 内容 | Gate（不通过则停止/回退） |
|---|---|---|
| P0 | E0 基线回放与审计（§5.1） | 哈希 10/10 + 两套复算 1283/1221 + 冻结验证器 0 violation |
| P1 | E1 固定半径扫描（§5.2） | R15 臂 1283/1221 且 0 修复；否则几何内核/审计有 bug，停止 |
| P2 | E3 Part A 几何可行性 | 6 结构在 R=15 的可行性结果与 §3.3 分类一致 |
| P3 | E2 变半径策略（主实验） | 全部 arm 双层验证；V0 控制 5 种子完整 |
| P4 | E3 Part B 强制结构路由 | 失败本体逐条可解释 |
| P5 | E5 角度约束（先修 §5.6 的实现问题） | `angle_violating_routes_ripped>0`（θ>5）；θ 索引审计与检测一致 |
| P6 | E4 联合实验（先解决 §5.5 的域冲突并实现层元数据重算） | SA 初始解可行；J2–J4 双层验证或 §7.5 例外表完整 |
| P7 | 统一验证扫描 + F01–F11 + 报告 | 每个论文数字都能在 claims_ledger 中追溯到 CSV |
### 9.2 种子与预算
- 关键对照（V0、V2、V4）≥5 个配对种子；次要 arm 3 个；E5 全部 θ 至少 5 个（驱动需覆盖默认的 2）；E1 为确定性协议，1 次运行 + 复跑一致性检查。
- 等预算按 §5.0 的操作性定义执行；实际评估数逐 job 记录；不同 arm 实测评估数相差 >20% 时必须报告归一化对照。
- 所有随机性来自 seed（顺序抖动 + SA），不得依赖墙钟、进程数或文件系统顺序。

**早期剪枝（不改变搜索空间，只减少无效评估）**：候选按 `router._candidates_uncached` 的顺序生成：先冻结拓扑按半径重解（同时算空 `render_errors`），再冻结几何（仅 R=15），再语法候选（简单优先）；**渲染错误（闭合失败、负长度、板外、自交、半径过低）在进入 D56 评分前被剪掉**；每个候选流有 `budget` 上限，每次放置最多 `pool` 个合法候选被评分；`attempt_cap = max(64, budget×24)` 防止病态模式爆炸。剪枝不得删除“合法但分数差”的候选，也不得改变候选顺序。
- **无静默回退**：失败本体必须显式进入 `failed` 表；不得删除、不得替换为冻结几何、不得降低半径下限、不得改 `z`（E1/E2/E3/E5）。
- E1 的“同半径修复”是唯一允许的修复；任何跨半径回退使该臂作废。
- E5 的违规布局绝不重标记为 legal；E4 的层分配改动必须完整写入 assignment 与路由元数据。
- 运行时异常/超时不得用“跳过该平面”处理；必须在日志与报告中暴露并重跑该 job。
### 9.5 负结果处理（预注册）
1. **全部 arm 保留并报告**：包括比基线更差的 arm、失败的 R、不可行的结构类、不可行的 θ、失败的种子；不得只报最优种子或最优 R。
2. **证伪即结论**：RQ1–RQ9 的假设不成立时，按“被证伪”写结论，不得改假设；负结果与正结果同等进入论文。
3. **失败也是数据**：修复率、失败原因分布、infeasible 比例是回答 RQ1/RQ3/RQ5 的一等公民指标。
4. **不做未测量的改进声明**：任何“更好/更差”必须由 §6 指标 + §7 验证支撑；`J_kappa` 不得被表述为损耗；“大半径更接近真实工艺”不得作为 E1 结论，除非有独立工艺证据。
5. **代理失效要披露**：E4 的 chord/真实交叉不一致时，明确写“代理失效”，并以真实交叉为准。
6. **统计谨慎**：3–5 个种子不做显著性声明；H9 的可分辨判据不满足时写“未观察到可分辨差异”。
### 9.6 结论口径
- 主结论只允许三种形式：(a) 在 X 条件下，Y 指标的中位数在配对种子上相对 V0 下降/上升 W（并给出种子范围与实际评估数）；(b) 存在/不存在满足约束的布局（给出约束与失败原因）；(c) 代理/假设被证伪（给出证据）。
- 每个结论必须绑定：run id、配置文件、validation 结果、CSV 路径。`06_reports/claims_ledger.csv` 是唯一允许的结论清单；没有 ledger 记录的结论不得进入正文。
### 9.7 只读纪律
- `00_baseline_frozen/` 永不写入；`01_audit/` 只由 `extract_baseline.py` 重算产出（重算时先备份旧文件）。
- `02_engine/` 只读；本实验不改引擎行为，只在 §5.5/§5.6/§4.1 指明的地方先修 bug 并把修复记录进 §9.8。
- baseline 源仓库 `OpticalWaveguideRouter2D/`：只 import，不写其 `outputs/`、`experiments/`；验证器子进程的 cwd 只用于 import。
- 任何既有实验目录（如 `REAL512_TOPOLOGY_MIGRATION_20H_R15`、`real_engineering_512_import`）不得修改。
### 9.8 预注册与变更记录
- 本 SPEC 冻结后，任何变更（臂、半径集合、种子、预算、阈值、验收判据、指标定义）都必须写入 `06_reports/SPEC_AMENDMENTS.md`：日期、变更点、原因、受影响的阶段/臂、是否重跑。受影响臂必须全部重跑，旧输出标记 `superseded`。
- 只允许“实现修正”（bug fix、路径修正、名称修正）与“可行性修正”（发现协议自相矛盾时）两类变更；**不允许**在看到结果后放宽判据。
- 已知的、必须在出数前处理的实现问题：§4.1 V3 密度字段缺失；§5.5 E4 域不含 45 条冻结层；§5.6 E5 违规检测失效；§4.1 V1 文档与“取最优分数”行为的描述差异；§10.5 的过期自检脚本。修复后必须在变更记录中登记，并把相关 arm 从 P1 之后重跑。
### 9.9 启动前硬性检查清单
| 检查 | 断言 | 失败后果 |
|---|---|---|
| 载荷哈希 + E0 复算 | 10/10 匹配（排除 `SHA256SUMS.csv` 自身行）；D56 1283/1221 且解析 1283 | 停止 |
| E1 R15 | 0 修复、1283/1221 | 停止 |
| E5 检测 | θ>5 时检测到的违规路由数 >0，且与 θ 索引审计的初始违规一致 | E5 全部作废，重跑 |
| E4 域 | 528 条路由的冻结层全部 ∈ 域，或已按 §5.5 声明“半侧约束” | E4 不得用于 RQ4 |
| V3 密度 | `_density` 已注入或 V3 已改名 | V3 不得用于 RQ2 |
| 验证器 | 20 高度 profile 已安装；冻结验证器在冻结基线上 0 violation | 停止 |
| 只读 | `00/01` 与 baseline 仓库无写入（用文件哈希核对） | 回滚并重跑 |

---
## 10. 目录与复现
### 10.1 目录布局
```
experiments/variable_bend_radius_1024/
├─ 00_baseline_frozen/        冻结载荷（只读；SHA256SUMS 见 §2.6）
├─ 01_audit/                  E0 审计：inventory.json、tasks_by_plane.json、audit_*.csv
│  └─ _research/              历史审计文档（只读参考）
├─ 02_engine/                 实验引擎
│  ├─ bootstrap.py            路径 bootstrap（router checkout + 实验包）
│  ├─ selftest_geometry.py    几何内核/分解/复算自检（E0 必需）
│  ├─ selftest_experiment.py  过期脚本（见 §10.5，不用于复现）
│  └─ vbr/                    geometry / patterns / tasks / router / experiment / layer_assign
├─ 03_experiments/            E1–E5 驱动与输出
│  ├─ run_e1_fixed_radius.py … run_e5_angle_constraint.py
│  ├─ E1_fixed_radius/  E2_variable_radius/  E3_structures/
│  ├─ E4_joint_layer_radius/  E5_angle_constraint/
├─ 04_validation/             独立验证
│  ├─ validate_candidate.py   补充 11 项 + 冻结验证器子进程
│  └─ candidates/<label>/{run_dir,frozen,logs,validation.json}
├─ 05_figures/                F01–F11 图与 data/*.csv（交付要求）
├─ 06_reports/                报告、report_tables/、claims_ledger.csv、SPEC_AMENDMENTS.md
└─ 07_logs/                   每次运行的 stdout 日志
```
### 10.2 环境
- Python：`C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\.venv\Scripts\python.exe`（Python 3.10.11；已确认 numpy 2.2.6、matplotlib 3.10.9、pandas 2.3.3 可用）。
- Router checkout：`C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D`；环境变量 `WAVEGUIDE_ROUTER_ROOT` 缺省即该路径（`02_engine/bootstrap.py:25-26`、`01_audit/extract_baseline.py:38`）。多进程 worker 由 `bootstrap.setup()` 重新注入路径。
- 20 高度 profile：由 `four_side_1024.fanout1024.coldstart20.bootstrap` 安装（验证器子进程内显式 import + `assert_20_height_profile`）。
- 所有驱动均可从任意 cwd 运行（脚本按 `__file__` 解析实验根）；以下命令统一在实验根目录执行。
### 10.3 复现命令（PowerShell；`$PY`/`$RR` 先设置一次）
```powershell
$PY = "C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\.venv\Scripts\python.exe"
$RR = "C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D"
$env:WAVEGUIDE_ROUTER_ROOT = $RR
Set-Location "C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\variable_bend_radius_1024"
```
**P0 — E0 基线回放与审计**
```powershell
& $PY "01_audit\extract_baseline.py" --radius 15 --min-cross-angle 5 2>&1 |
    Tee-Object -FilePath "07_logs\e0_audit.log"
& $PY "02_engine\selftest_geometry.py" 2>&1 |
    Tee-Object -FilePath "07_logs\e0_selftest_geometry.log" -Append
```
成功判据：`extract_baseline` 打印 `reproduces_published: true`、`routed 1024 / failed 0`、`crossings 1283 / pairs 1221`；`selftest_geometry` 打印 `[ok] geometry kernel reproduces the frozen baseline exactly`（断言 1110/1864、1283/1283）。冻结验证器证据直接读 `00_baseline_frozen/validation.json`。

**P1 — E1 固定半径扫描**（默认 8 半径，workers 12，budget 160，pool 48）
```powershell
& $PY "03_experiments\run_e1_fixed_radius.py" 2>&1 |
    Tee-Object -FilePath "07_logs\e1_fixed_radius.log"
# 仅 R15 快速核对：& $PY "03_experiments\run_e1_fixed_radius.py" --radii 15
```
**P2/P4 — E3 结构族**（Part A 6 半径 + Part B 3 半径；可分开跑）
```powershell
& $PY "03_experiments\run_e3_structures.py" 2>&1 |
    Tee-Object -FilePath "07_logs\e3_structures.log"
# 只跑 Part A：--skip-b；只跑 Part B：--skip-a
# 自定义：--part-a-radii "15,17.5,20,22.5,25,30,40,50" --part-b-radii "15,20,25"
```
**P3 — E2 可变半径策略**（默认 34 jobs，workers 16，budget 140，pool 24，rounds 2）
```powershell
& $PY "03_experiments\run_e2_variable_radius.py" 2>&1 |
    Tee-Object -FilePath "07_logs\e2_variable_radius.log"
```
**P5 — E5 角度约束**（必须先完成 §5.6 的实现修复；协议要求 `--seeds 5`）
```powershell
& $PY "03_experiments\run_e5_angle_constraint.py" --seeds 5 2>&1 |
    Tee-Object -FilePath "07_logs\e5_angle_constraint.log"
```
**P6 — E4 联合实验**（先完成 §5.5 的域修正与层元数据重算；默认 5 seeds，SA 60000 iterations）
```powershell
& $PY "03_experiments\run_e4_joint.py" --seeds 5 --sa-iterations 60000 2>&1 |
    Tee-Object -FilePath "07_logs\e4_joint.log"
# 已有 SA 结果时复用：--skip-sa（仅当 layer_assignment_sa.json 存在且协议未变）
```
**P7 — 独立验证（每个最终候选都必须跑；不带 `--skip-frozen`）**
```powershell
& $PY "04_validation\validate_candidate.py" `
    --routes "03_experiments\E2_variable_radius\V2_multi_radius_s0\routes_l3d.json" `
    --label "E2_V2_s0" `
    --out "04_validation\candidates\E2_V2_s0" `
    --theta-min 5 2>&1 |
    Tee-Object -FilePath "07_logs\validate_E2_V2_s0.log"
```
输出：`04_validation/candidates/<label>/validation.json`（补充 11 项）+ `frozen/validation.json`（冻结验证器）+ `logs/frozen_project_validator.log`。E5 的候选使用 `--theta-min <θ>`；E4 候选按 §7.5 处理。

**P7 — 图与报告（交付要求；见 §10.5）**
```powershell
& $PY "05_figures\make_figures.py" --experiments "03_experiments" `
    --validation "04_validation" --out "05_figures"
& $PY "06_reports\build_report.py" --figures "05_figures" `
    --experiments "03_experiments" --validation "04_validation" --out "06_reports"
```
### 10.4 产物校验（每次重跑后）
1. 对比 `03_experiments/*/…comparison.json` 内的 `wall_seconds`、`budget`、`pool`、`rounds` 与 SPEC 一致；任何差异写入变更记录。
2. 校验每个成功 job 的 `summary.routed_bodies == 1110`、`failed_bodies == 0`、`plane_violations == 0`（E1 部分布局除外，需 matched-subset 表）。
3. 校验每条最终候选的 `04_validation/candidates/<label>/validation.json`：`supplementary_pass` 与 `frozen_validator_pass` 均为 true（E4 按 §7.5）。
4. 校验图与 CSV 成对存在；`05_figures/data/manifest.json` 记录输入文件 SHA256；全流程结束后核对 `00_baseline_frozen/` 与 `01_audit/` 的文件哈希未变（只读纪律）。
### 10.5 已知过期/待实现组件（不得作为论文证据）
- `02_engine/selftest_experiment.py` 与 `02_engine/_calibrate.py` 调用了已被重构移除的 `experiment.run_layout(contract, planes, config, …)`（含 `plane_filter` 参数）；当前 `vbr/experiment.py` 只提供 `run_batch`。因此这两个脚本**不能**用于复现；E0 的回放改由 `run_e1_fixed_radius.py` 的 `E0_frozen` job 承担。`02_engine/_calibrate2.py` 使用现行 `run_batch` API，可作为批量驱动的快速冒烟测试。
- `05_figures/make_figures.py` 与 `06_reports/build_report.py` 是 §8 的**交付要求**：本规范冻结时尚未实现，必须在 P7 前按 §8.1/§8.2 的输入输出契约实现；其命令见 §10.3。未实现前不得声称“图已生成”。
- `04_validation/validate_candidate.py` 的 E4 元数据重算与 E5 检测修复见 §7.5/§5.6；修复前对应实验不得进入论文证据。

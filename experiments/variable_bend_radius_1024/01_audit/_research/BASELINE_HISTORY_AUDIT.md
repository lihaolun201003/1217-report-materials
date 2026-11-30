# 1024 通道 / 20 层 / 1283 交叉 基线历史审计

**用途：** 为新的「1024 通道 / 20 层 / 可变弯曲半径」研究确定唯一权威实验基线，并划清可引用证据、可复用代码与不可宣称结论的边界。
**性质：** 只读证据审计。本文件是本次审计**唯一**写入的文件；未修改、未运行、未重算任何既有实验产物（除对既有文件做 SHA256 复算这一只读操作）。
**审计对象：** `1130-report-materials` 报告仓库中的 20 层冷启动链（G4 基线）、两轮多圆弧 ON/OFF 消融、G5/G6/G7 45° 约束战役、CTP-2.0 串扰预测，以及 `OpticalWaveguideRouter2D` 中的对应代码。
**审计时间：** 2026-11-30（文件读取时状态）。

## 路径约定

| 记号 | 绝对路径 |
|---|---|
| `R` | `C:\Users\lihao\Desktop\Graduation Project\work\1130-report-materials` |
| `C` | `C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D` |
| `N` | `C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\variable_bend_radius_1024` |

下文所有 `R/...`、`C/...`、`N/...` 均按上表展开。**每张表的「来源」列给出唯一证据文件；同一数字若有两个记录值，表中并列并标注差异。**

**本次实际执行的哈希复核（只读）：** 对 `R/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/routes_l3d.json`、该目录 `crossing_stats.json`、`R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/03_best_partial/routes_l3d.json`、`R/experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/03_best_feasible/routes_l3d.json`、`R/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/routes_l3d.json`、`R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/runs/on/c1_on_20261104/best_valid/routes_l3d.json` 逐个重算 SHA256，结果与各自清单记录**逐位一致**（数值见 §5）。


# 1. 基线身份：权威的「1024 通道 / 20 物理高度 / 1283 同层交叉」解

## 1.1 结论

**权威基线目录（唯一）：** `R/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/`

它是「G4 渐进链第 4 环（link 4）」的冻结副本，来源舞台 `08_G4_chain_link4`，即「从最佳 G4c 检查点继续跑 G4d」。判定权威的三条文件内依据：① `.../10_best_valid/BEST_VALID.json` 的 `acceptance_rule` 写死「fully legal only：1024/1024 routed、0 failed、通过独立验证、0 violations；然后再比同层交叉事件数」；② 该目录被后续全部实验当作**冻结只读输入**引用（G5 的 `MANIFEST.json` `frozen_input.routes_sha256 = 35d7ebed…b90753`、G6 的 `00_baseline/frozen_g4_10_best_valid/`、CTP-2.0 在 `CTP2_REPORT.md` §1 逐字节校验）；③ 根 `R/README.md` 第 19 行把「G4 基线 1283 交叉 / 304 次 <45°」列为 20 层基线行。

**基线身份标签：** 1024 通道 · 20 物理高度（18 主体 + 2 接口）· 1283 同层交叉事件 · 1221 唯一交叉对 · 完全合法（原 ≥5° D56 规则下 0 违规）· **不是** 45° 合法解（304 次 <45°）。

## 1.2 基线核心指标

| 指标 | 值 | 来源（精确文件） |
|---|---:|---|
| 布线线路数 routed | **1024** | `.../10_best_valid/BEST_VALID.json` `routed`；`.../validation.json` `counts.routed` |
| 失败线路数 failed | **0** | 同上 `failed` |
| 同层交叉事件 crossings | **1283** | `.../10_best_valid/crossing_stats.json` `totals.crossings`；`BEST_VALID.json` `crossings`；`validation.json` `counts.same_plane_crossings` |
| 唯一交叉线路对 | **1221** | `crossing_stats.json` `totals.crossing_pairs` |
| 有交叉的线路数 | **647** | `crossing_stats.json` `totals.routes_with_crossings`（= `final_metrics.json` S10 `per_route.routes`） |
| 单线路最大交叉数 | **17**（route 559） | `crossing_stats.json` `per_route_crossings["559"] = 17`；`totals.max_route_crossings = 17` |
| P95（单线路） | **9.0** | `R/experiments/COLD_START_20_HEIGHT_1024/12_reports/final_metrics.json` S10 `per_route.p95`；`final_metrics.md` 第 17 行 |
| 均值（单线路） | **3.965997** | 同上（口径：2×1283/647 = 2566/647 = 3.965997，即只对 647 条有交叉线路取均值） |
| 中位数（单线路） | **3.0** | `final_metrics.json` S10 `per_route.median` |
| 总波导长度 | **156597.221522 mm** | `final_metrics.json` S10 `total_length_mm`；`.../12_reports/validator_report.md` |
| 最小真三维净距 | **0.062212557 mm**（要求 ≥0.05） | `.../10_best_valid/validation.json` `counts.min_3d_clearance_mm`；`validator_report.md` |
| 最小弯曲半径（平面弧） | **15.0 mm** | `validation.json` `counts.min_flat_arc_radius_mm` |
| 最小过渡段采样半径 | **14.99999998 mm** | `validation.json` `counts.min_transition_sampled_radius_mm` |
| 过渡段总数 | **1950** | `final_metrics.json` S10 `transitions`；`validator_report.md` |
| 原生三维（mid-body）线路 / 中段过渡 | **36 路 / 86 段** | `R/experiments/COLD_START_20_HEIGHT_1024/12_reports/validator_report.md` |
| 平面多圆弧线路（已发表口径） | **658** | `final_metrics.json` S10 `routes_with_two_or_more_planar_arcs`；`EXPERIMENT_REPORT.md` §4 |
| 平面圆弧基元总数 | **1848** | `final_metrics.json` S10 `planar_arc_primitives` |
| 最小同层非交叉中心线间距 | **0.086853441 mm** | `.../12_reports/validator_report.md` |
| 独立验证器 | **PASS，0 violations** | `.../10_best_valid/validation.json` `validation_pass=true`、`violation_count=0`、`violation_counts_by_check={}` |
| 验证器模块 | `four_side_1024.fanout1024.native3d.validate_native3d` | `validation.json` `validator`；`BEST_VALID.json` `validation.validator` |
| 验证器一致性测试 | **7/7 PASS**（含 49 µm 拒收、R14 拒收、1e-3 位置不连续拒收、平面重叠拒收） | `R/experiments/COLD_START_20_HEIGHT_1024/12_reports/validator_report.md` §「Validator consistency」 |
| routes_l3d.json SHA256 | **`35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753`** | `.../10_best_valid/SHA256.json` `routes_l3d.json.sha256`；`BEST_VALID.json` `routes_sha256`；本次复算一致 |
| 字节数 | **3790572** | 同上 `SHA256.json`；本次 `Get-Item.Length` 一致 |

**哈希口径差异（必须知道）：** 同目录 `validation.json` 的 `routes_file_sha256 = d407a88e9c84c9a533826ed9a7439afe3eb1e6856b029a6c30e67eb65ac97702`，而该值对应的是 `C/experiments/COLD_START_20_HEIGHT_1024/08_g4/08_progressive_chain/03_link_G4d/best_valid/routes_l3d.json`（源路径，见 `validation.json` `routes_file`）。`10_best_valid/routes_l3d.json` 本身是 **35d7ebed…**。两者是同一解的两次序列化（同 G5 报告 §「routes_sha256_note」说明的机制）。**对外引用一律使用 35d7ebed…**；`d407a88e…` 只在引用 `10_best_valid/validation.json` 时必须同时说明其指向源路径。

**平面多圆弧计数的第二口径（务必不要混用）：** 新实验 `N/01_audit/inventory.json` 已对同一份冻结 routes 做过一次独立结构分类，得到 `structures.planar_multi_arc_routes = 181`、`published_multi_arc_routes = 658`，并在 `audit_failures` 中记录「frozen model expects exactly one planar body part per lifted route…36 routes deviate」与「expected 1024 body tasks, got 1003」。结论：**658 是 1130 报告口径（`routes_with_two_or_more_planar_arcs`）**，181 是新实验更严格的「主体含多圆弧区域」分类口径；引用时必须写清口径与来源，不可把 658 解释为「1024 条中有 658 条主体是多圆弧」。

## 1.3 物理层表与 z 高度

来源：`R/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/physical_layer_stack.json`（`plane_order`、`plane_heights_mm`、`interfaces`、`min_layer_pitch_mm`）；每层线路数与交叉数来源：`.../10_best_valid/crossing_stats.json` `planes[]`。

| 序 | plane id | 标签 | z (mm) | 类型/角色 | 该层线路数 | 该层交叉 | 该层交叉对 |
|---:|---:|---|---:|---|---:|---:|---:|
| 1 | 2 | L2 | −0.325 | 主体（Z1-U1） | 36 | 2 | 2 |
| 2 | 3 | L3 | −0.275 | 主体（Z1-U2） | 66 | 25 | 25 |
| 3 | 4 | L4 | −0.225 | 主体（Z1-U3） | 68 | 0 | 0 |
| 4 | 5 | L5 | −0.175 | 主体（Z1-U4） | 91 | 4 | 2 |
| 5 | 6 | L6 | −0.125 | 主体 | 57 | 102 | 96 |
| 6 | 7 | L7 | −0.075 | 主体 | 58 | 79 | 71 |
| 7 | 20 | L20 | −0.025 | 主体（id 20，z 不在 L18 之上，物理序按 z） | 47 | 73 | 66 |
| 8 | **1001** | **Z1_INTERFACE** | **+0.025** | **可布线 2D 接口层** | 512 | 76 | 71 |
| 9 | 8 | L8 | +0.075 | 主体 | 47 | 70 | 60 |
| 10 | 9 | L9 | +0.125 | 主体 | 58 | 97 | 95 |
| 11 | 10 | L10 | +0.175 | 主体（Z2-U1） | 40 | 81 | 74 |
| 12 | 11 | L11 | +0.225 | 主体（Z2-U2） | 40 | 81 | 79 |
| 13 | 12 | L12 | +0.275 | 主体（Z2-U3） | 51 | 48 | 45 |
| 14 | 13 | L13 | +0.325 | 主体（Z2-U4） | 50 | 45 | 43 |
| 15 | 14 | L14 | +0.375 | 主体 | 47 | 72 | 72 |
| 16 | 15 | L15 | +0.425 | 主体 | 54 | 96 | 96 |
| 17 | 16 | L16 | +0.475 | 主体 | 46 | 69 | 69 |
| 18 | **1002** | **Z2_INTERFACE** | **+0.525** | **可布线 2D 接口层** | 512 | 89 | 83 |
| 19 | 17 | L17 | +0.575 | 主体 | 56 | 97 | 97 |
| 20 | 18 | L18 | +0.625 | 主体 | 47 | 77 | 75 |
| 合计 | | | | 18 主体 + 2 接口 = 20 | 1024 | **1283** | **1221** |

几何包络与层间关系（同源 `physical_layer_stack.json` / `process_rules.json`）：

- 玻璃 150 × 150 × 1 mm，z ∈ [−0.350, +0.650] mm；上下余量各 **25.0 µm**（`final_metrics.json` `height_table.headroom_mm`）。
- 相邻高度节距 **50.000 µm**；机器测得最小节距 `0.04999999999999993`，`min_pitch_check.passed = true`。
- 20 层 = **18 主体 + 2 接口**；原 21 层模型中的 **L19（id 19，旧 z=+0.650）被删除**，其余高度整体 **+0.025 mm**（`process_rules.json` `height_model_change`）。
- 接口层 L1（id 1001/1002）**是可布线 2D 主体层**：目标高度等于自身接口高度的线路是 DIRECT（0 过渡、无 lead、无 S 弯），其主体为接口高度上的 flat（`process_rules.json` `interface_body_routing_rule`）。

## 1.4 基线硬约束（全部已验证、无放宽）

| 约束 | 要求 | 基线实测 | 来源 |
|---|---|---|---|
| 布线线路 | 1024 条固定连接 / 端口对 | 1024/1024，端口合同 0 违规 | `10_best_valid/validation.json` `counts`；`EXPERIMENT_REPORT.md` §5 |
| 物理高度 | 20 层，50 µm 节距 | 20 层，最小节距 0.050000 mm | `physical_layer_stack.json` |
| 弯曲半径 | Rmin = 15 mm | flat 弧 15.0 mm；过渡采样最小 14.99999998 mm | `validation.json` `counts` |
| 同层 D56 | 0.08 mm 中心线（0.05 宽 + 0.03 边距），合法横穿 ≥5° | 严格 D56 索引，0 违规；合法交叉被计数而非抑制 | `EXPERIMENT_REPORT.md` §5；`process_rules.json` `same_layer_2d_rules` |
| 跨层真三维净距 | ≥ 0.05 mm | 0.062212557 mm | `validation.json` |
| 人工 U 结构 | 368 条，身份保持 | 368 / 0 mismatch | `validator_report.md` |
| 玻璃边距口径 | 中心线贴边（**不是**波导边缘贴边） | `min_edge_glass_margin_mm = −0.025`，`edge_margin_negative_route_count = 1024` | 口径记录见 `R/experiments/G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §9.2 |


# 2. 通往 1283 的阶段曲线（新实验要知道自己冻结在哪一段）

## 2.1 主链阶段表（全部独立验证过）

来源：`R/experiments/COLD_START_20_HEIGHT_1024/12_reports/final_metrics.json`（`stages[]`，机器采集）；交叉/长度/P95 亦见 `.../12_reports/final_metrics.md` 表 1 与 `EXPERIMENT_REPORT.md` §3.2。**`final_metrics.json` 是权威表**（原因见 §2.5）。

| 阶段 | 目录（相对于 `C/experiments/COLD_START_20_HEIGHT_1024/`） | routed | failed | crossings | 交叉对 | 最大/线 | P95 | 均值 | min 3D (mm) | min R (mm) | 过渡 | 多圆弧线路 | 总长 (mm) | 验证 | Δ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| S03 冷启动初始 | `03_fanout_and_xy/run_initial_20h` | 1024 | 0 | **12338** | 10133 | 83 | 68.0 | 38.55625 | 0.086498778 | 15.0 | 1848 | 646 | 157368.794636 | PASS | n/a |
| S04 退火 + E5 联合修复 | `04_initial_3d_and_e5_repair/nonc4_programme/E5_joint_repair_final` | 1024 | 0 | **3275** | 2774 | 49 | 28.0 | 11.196581 | 0.106265934 | 15.0 | 1866 | 592 | 157448.208936 | PASS | −9063 |
| S05 Native-3D Phase 1 (A/B/C) | `05_native3d_abc/run_native3d_phase1` | 1024 | 0 | **3103** | 2733 | 49 | 27.0 | 10.572402 | 0.068629474 | 15.0 | 1998 | 592 | 157448.425026 | PASS | −172 |
| S06 Native-3D Phase 2 (D/E/F) | `06_native3d_def/run_native3d_phase2/best_valid` | 1024 | 0 | **3061** | 2705 | 49 | 26.55 | 10.376271 | 0.068629474 | 15.0 | 2022 | 592 | 157448.464291 | PASS | −42 |
| S07 G1→G2a→G2b→G3 | `07_g123/run_xyz_joint_1024_20h/best_valid` | 1024 | 0 | **1395** | 1325 | 20 | 11.0 | 4.325581 | 0.062212557 | 15.0 | 1952 | 652 | 156735.565905 | PASS | −1666 |
| S08 G4 对照臂 C0 | `08_g4/01_arm_C0/best_valid` | 1024 | 0 | **1383** | 1318 | 20 | 11.0 | 4.295031 | 0.062212557 | 15.0 | 1950 | 652 | 156726.179911 | PASS | −12 |
| S08 G4a | `08_g4/02_arm_G4a/best_valid` | 1024 | 0 | **1393** | 1324 | 20 | 11.0 | 4.31938 | 0.062212557 | 15.0 | 1952 | 652 | 156717.669507 | PASS | +10 |
| S08 G4b | `08_g4/03_arm_G4b/best_valid` | 1024 | 0 | **1371** | 1306 | 20 | 11.0 | 4.29108 | 0.062212557 | 15.0 | 1954 | 652 | 156711.364239 | PASS | −22 |
| S08 G4c-frozen | `08_g4/04_arm_G4c_frozen/best_valid` | 1024 | 0 | **1338** | 1265 | 18 | 10.0 | 4.066869 | 0.062212557 | 15.0 | 1948 | 654 | 156634.067688 | PASS | −33 |
| S08 G4c-free（最佳独立臂） | `08_g4/05_arm_G4c_free/best_valid` | 1024 | 0 | **1322** | 1255 | 18 | 10.0 | 4.07396 | 0.062212557 | 15.0 | 1950 | 654 | 156620.335329 | PASS | −16 |
| S08 G4d | `08_g4/06_arm_G4d/best_valid` | 1024 | 0 | **1337** | 1264 | 18 | 10.0 | 4.06383 | 0.062212557 | 15.0 | 1948 | 654 | 156634.077653 | PASS | +15 |
| S08 链环 2（从 link1 重跑 G4c） | `08_g4/08_progressive_chain/02_link_G4c` | 1024 | 0 | **1309** | 1240 | 18 | 9.0 | 3.966667 | 0.062212557 | 15.0 | 1950 | 656 | 156606.999322 | PASS | −28 |
| **S08 链环 4（最终最好）** | `08_g4/08_progressive_chain/03_link_G4d` | 1024 | 0 | **1283** | 1221 | 17 | 9.0 | 3.965997 | 0.062212557 | 15.0 | 1950 | 658 | 156597.221522 | PASS | −26 |
| **S10 冻结交付（= 链环 4 副本）** | `10_best_valid` | 1024 | 0 | **1283** | 1221 | 17 | 9.0 | 3.965997 | 0.062212557 | 15.0 | 1950 | 658 | 156597.221522 | PASS | 0 |

每段 `routes_sha256`（同源 `final_metrics.json`）：S03 `2eb3a14c…5d0a7c`；S04 `9da7924c…8956c877`；S05 `ea7808d7…0a31253`；S06 `1498023d…304f265`；S07 `a6aa6997…415eabf`；C0 `9390d7bd…de29783`；G4a `7ce28f1b…801a936b`；G4b `ec749648…0d5cc3`；G4c-frozen `9f3cef2c…c98011c`；G4c-free `0011ab2d…ef78c7`；G4d `9d18aecf…650bf7ac`；链环 2 `d76599d1…be8b523`；链环 4 / S10 `35d7ebed…b90753`。

## 2.2 G4 各臂与渐进链（同一起点 1395，等计数预算）

来源：`EXPERIMENT_REPORT.md` §3.6；账本明细 `final_metrics.json` `g4_arms[].ledger`；各臂 `R/experiments/COLD_START_20_HEIGHT_1024/08_g4/*/budget_ledger.json`。
各臂最好合法交叉数：C0 1383（−12）→ G4a 1393（−2）→ G4b 1371（−24）→ G4c-frozen 1338（−57）→ **G4c-free 1322（−73）** → G4d 1337（−58）；对应计数账本（d56 候选评价 / 真实三维检查 / 墙钟 s）：C0 无 d56 记账（3D 检查 1092 / 604.62 s）、G4a 32390/4795/828.55、G4b 10326/1353/842.32、G4c-frozen 24006/3347/1211.59、G4c-free 24175/3327/1237.80、G4d 24266/3688/1159.73。
渐进链（B 类，链接各臂最好检查点，增益只记给该环）：link0 G3 起点 1395 → link1 best(G4a,G4b)=G4b 1371（−24）→ link2 从 link1 重跑 G4c 到 **1309**（−62，700 s 计数预算）→ link3 继承 1309 → **link4 从 link3 跑 G4d 到 1283（−26，1200 s 计数预算，d56 24837 / 3D 3698）**。

## 2.3 21 层历史参照曲线（冻结只读，不是 20 层目标）

来源：`R/experiments/COLD_START_20_HEIGHT_1024/12_reports/stage_curve_20h.json` `reference_21h`（同见 `EXPERIMENT_REPORT.md` §0）。21H 历史阶段交叉数：初始 fanout-first 基线 **11890** → E5 联合修复 **2606** → Native-3D Phase 1 **2440** → Phase 2 **2409** → G3 **1322** → G4 最好合法 **1185**。

## 2.4 新实验应冻结在哪一段（用于解释「冻结了哪一环」）

- 若新研究要**替换平面弯曲几何（可变半径 / 组合弧）**，最干净的冻结点是 **S10 = G4 链环 4 的 1283 解**，因为：(a) 它是唯一带 `BEST_VALID.json` 接受规则与完整独立验证的交付态；(b) 后续 G5/G6/G7/CTP-2.0 全部以它为输入；(c) 它的 `process_rules.json` / `physical_layer_stack.json` 与新实验中已存在的 `N/00_baseline_frozen/` 完全一致（验证见 §5.3）。
- 若要解释「多圆弧（组合弧）相对简单弧」的因果，应冻结在 **S03 冷启动共同分配**（`02_annealing` 的 cold assignment）或 **S07 G3 共同起点 1395**，因为只有这两个点存在「同一几何、仅切换 `enable_multi_arc`」的合法 ON/OFF 对（§3.1、§3.5）。
- 若要沿用「固定层 + 固定过渡、只改主体几何」的消融范式，参照 **G7 的契约**（527 可改 / 497 冻结，§4.4）。

## 2.5 阶段曲线的三处数据口径差异（引用时必须知道）

1. **`final_metrics.md` 与 `final_metrics.json` 一致且完整**；而 `R/experiments/COLD_START_20_HEIGHT_1024/12_reports/stage_curve_20h.json`（及 `.md`）在 S07/S08 阶段把 `per_route.max/p95/mean` 记为 0、把 `total_length_mm` 记为 `null`（该文件是较早的采集快照）。**结论：阶段表以 `final_metrics.json` 为准。**
2. **S06 的 routes 哈希有两个记录值**：`final_metrics.json` S06 `routes_sha256 = 1498023d…304f265`，并被 `10_best_valid/validation.json` 的 `baseline_routes_file_sha256` 引用（作为 G4 的 baseline_authoritative）；而 `stage_curve_20h.json` S06 `routes_sha256 = 5d1eb633…53cf0a`。两个值都被写进文件，本审计不判定哪一个是「真正被接受」的序列化版本，**只提示：引用 S06 哈希时必须注明出自哪个文件。**
3. **S10 的 routes 哈希同上**：`SHA256.json`/`BEST_VALID.json`/外部引用均为 `35d7ebed…`；`10_best_valid/validation.json` 内部的 `routes_file_sha256` 为 `d407a88e…`（指向源路径）。见 §1.2 末段。


# 3. 多圆弧 ON/OFF 消融（「组合弧 vs 简单弧」最接近的既有对照）

唯一受控变量是 `enable_multi_arc = True/False`（环境变量 `G4_ENABLE_MULTI_ARC=1/0`），注入点 `C/four_side_1024/fanout1024/layer2d.py` 的 `_LayerRouter._iter_candidates`，并通过 `C/four_side_1024/fanout1024/xyzrouter/local_reroute.py` 传播到联合布线器。关闭时先按 `('S', shift)` 过滤候选规格，再对每个已建候选做几何硬门（「切点连续 + 转向相反 + 圆心不同」一律丢弃）。来源：`R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/EXPERIMENT_REPORT.md` §2；`R/experiments/G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §2.2。

## 3.1 20 层正式消融（20H FINAL）：协议

来源：`R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/EXPERIMENT_REPORT.md` §1–§2；机器表 `.../tables/summary_c1.json`、`summary_a1.json`、`decision.json`；冻结参数 `R/experiments/G4_MULTI_ARC_ABLATION_FINAL_1024/config/FROZEN_CONFIG.json`（21H 同协议）。

| 项 | 值 | 来源 |
|---|---|---|
| 共同起点（严格相同） | 4548 交叉 / 3378 唯一对 / 平面多圆弧区域 **0** | `20H.../EXPERIMENT_REPORT.md` §1；`summary_c1.json` `start_crossings=4548` |
| 起点 routes SHA256 | `a84acdbdbb311a674226f0df5440f1a7bb62a342e97001f1f57cce4be83a63ee` | `summary_c1.json` `runs[].start_routes_sha256`；`EXPERIMENT_REPORT.md` §1 |
| 起点来源 | 20H G3 合法最优（1395）的 Stage-0 OFF 转换：213 条含多圆弧线路用同一 planner 重表达 | `EXPERIMENT_REPORT.md` §1 |
| 转换代价 effect A | **+3153**（1395 → 4548，单独计量） | `EXPERIMENT_REPORT.md` §1 |
| route 456 例外 | 冻结 `PLAN_CFG`（3 候选高度）在 20 层表内找不到 OFF 合法体；扩展合法候选搜索（≤20 高度、6 组 lead、d56_top=64、max_return=8）后在 plane 3（z=−0.275）找到，精确交叉增量 −11；`escalated_route_ids: [456]` | `EXPERIMENT_REPORT.md` §1 注 |
| 两条臂读入 | **同一个** `routes_l3d.json`，不执行任何 Stage-0 转换 | 同上 |
| 唯一变量 | `enable_multi_arc` | 同上 §2 |
| 主实验停止规则 | `counted_d56_budget = 24000`；次级守卫 `counted_checks_guard = 9000`；墙钟安全网 5400 s（设计为不触发） | `summary_c1.json` `budget`；`EXPERIMENT_REPORT.md` §2 |
| 预算份额 | sweep / 4 stage = 0.18 / 0.22 / 0.24 / 0.26 / 0.28（stage 规模 8/16/32/64） | `summary_c1.json` `budget` |
| 种子 | **20261104 / 20261116 / 20261130** | `summary_c1.json` `seeds` |
| 实测 d56 | ON 均值 24037，OFF 均值 24162（两组均真实触发上限，超调 ≤0.68%） | `summary_c1.json` `paired.d56_candidate_evals`；`EXPERIMENT_REPORT.md` §2 |
| 辅助实验 | `--seconds 900`，不设计数上限，其余相同，6 次运行 | `summary_a1.json`；`EXPERIMENT_REPORT.md` §3.4 |
| 验证 | 每臂每种子独立新进程 `validate_xyz`（20 planes），PASS ×12，0 violations；OFF 臂 `multi_arc_regions = 0` 由独立几何审计复算 | `20H.../EXPERIMENT_REPORT.md` §5；`summary_c1.json` `gates` |

## 3.2 20H FINAL 主实验：逐种子与统计（等候选评价预算 d56=24000）

来源：`R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/tables/summary_c1.json`（`runs[]`、`paired.*`）；汇总文本 `20H.../EXPERIMENT_REPORT.md` §3.1–§3.2。

| 种子 | ON 交叉 | OFF 交叉 | 配对差 (ON−OFF) | ON 对 / OFF 对 | ON 最大 / OFF 最大 | ON 长 / OFF 长 (mm) |
|---|---:|---:|---:|---:|---:|---:|
| 20261104 | 2115 | 4072 | −1957 | 1905 / 3142 | 29 / 47 | 156749.928601 / 164880.487828 |
| 20261116 | 2093 | 4068 | −1975 | 1883 / 3156 | 27 / 51 | 157128.213782 / 164930.864486 |
| 20261130 | 2171 | 4052 | −1881 | 1943 / 3126 | 28 / 45 | 157656.152297 / 164935.883249 |
| **均值** | **2126.3**（2126.333333） | **4064.0** | **−1937.7**（−1937.666667） | 1910.3 / 3141.3 | 28.0 / 47.7 | 157178.098227 / 164915.745188 |
| 样本标准差 (ddof=1) | **40.216083** | **10.583005** | **49.893219** | 30.353473 / 15.011107 | 1.0 / 3.05505 | 455.166662 / 30.636711 |
| 极差 | 78 | 20 | 94 | — | — | — |

其他全局指标（同源，ON 均值 / OFF 均值）：

| 指标 | 起点 | ON | OFF | 判读 | 来源 |
|---|---:|---:|---:|---|---|
| 唯一交叉对 | 3378 | 1910.3 | 3141.3 | ON 少 1231 | `summary_c1.json` `paired.crossing_pairs` |
| 有交叉线路数 | 932 | 788.3（796/783/786） | 926.0（925/925/928） | ON 少 137.7 | `paired.routes_with_crossings` |
| 最大单线交叉 | 58 | 28.0 | 47.7 | ON 尾部更短 | `paired.max_route_crossings` |
| 总长度 (mm) | 164949.0 | 157178.098227 | 164915.745188 | **ON 短 7737.647 mm（−4.6919%）** | `paired.total_length_mm` `relative_mean = −0.046919` |
| 平面多圆弧区域 | 0 | **179.667**（209/183/147） | **0**（0/0/0） | ON 从 0 新建，OFF 恒 0 | `paired.multi_arc_regions` |
| 含多圆弧线路 | 0 | 177.333（205/180/147） | 0 | — | `paired.multi_arc_routes` |
| min 3D 净空 (mm) | ≥0.0622 | 0.074933483 / 0.099863219 / 0.074281884 | 0.062212557 | 均 ≥0.05 | `summary_c1.json` 各 run |
| d56 候选评价 | — | 24037（24066/24030/24015） | 24162（24351/24076/24060） | 同预算 | `paired.d56_candidate_evals` |
| 真实三维评价 | — | 3829.0 | 2907.0 | ON 多 922（+31.7%） | `paired.route_3d_checks` |
| Validator | — | PASS ×3 | PASS ×3 | 0 violations | `gates` |

判定（`summary_c1.json` `decision`）：规则 A = 3/3 种子 ON<OFF 且配对均值差 ≥ max(200, 5%×起点=227) 且 ON 总长增幅 ≤5% 且全部硬门槛通过。实测：mean gap **−1937.666667**、ON 更好 **3/3**、长度变化 **−4.6919%**、`all_hard_gates_pass = true`、`verdict = "A"`。
相对变化（`EXPERIMENT_REPORT.md` §3.1）：ON 相对起点 **−53.25%**，OFF **−10.64%**，两组相对差 **−47.67%**；配对均值差相当于起点的 **42.6%**。

## 3.3 20H FINAL 辅助实验（等墙钟 900 s）

来源：同一目录 `tables/summary_a1.json`；文本 `20H.../EXPERIMENT_REPORT.md` §3.4。

| 种子 | ON | OFF | 配对差 |
|---|---:|---:|---:|
| 20261104 | 2807 | 4216 | −1409 |
| 20261116 | 2580 | 4092 | −1512 |
| 20261130 | 2543 | 4067 | −1524 |
| **均值** | **2643.333333** | **4125.0** | **−1481.666667** |
| 标准差 | 142.941713 | 79.793483 | 63.216559 |

`summary_a1.json`：3/3 同向，`relative_length_change = −0.037995`（ON 短 3.80%），`verdict = "A"`，`effect_floor_crossings = 227.0`。

## 3.4 三种成本归一化（回应「ON 是不是只是干了更多活」）

来源：`R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/tables/normalized_costs.json`；文本 `20H.../EXPERIMENT_REPORT.md` §3.3（数值：`normalized_costs.md`）。

| 归一化方式 | ON | OFF | 差（OFF−ON） |
|---|---:|---:|---:|
| 等候选评价 `d56 = 24000` | 2126.3 | 4064.0 | **1937.7** |
| 等真实三维评价 `r3d = 2907`（OFF 终点水平） | 2207.3 | 4064.7 | **1857.3** |
| 等墙钟 900 s（辅助） | 2643.3 | 4125.0 | **1481.7** |

三条独立归一化方向一致、量级相近；`EXPERIMENT_REPORT.md` §3.3 结论：ON 的优势不能由「做了更多搜索」解释。
## 3.5 严格共同起点在 20 层**不可行**（abort 记录，必须引用）

来源：`R/experiments/COLD_START_20_HEIGHT_1024/09_multi_arc_ablation/` 下 `ABORTED_OFF_INFEASIBLE.json`、`START.json`、`OFF_FEASIBILITY.json`、`ABLATION_REPORT.md`。

- 预注册的严格共同起点设计：取已接受的 20H G3 合法最优（**1395** 交叉，routes SHA `a6aa6997…415eabf`），把每条平面多圆弧主体确定性转换为 OFF 合法单体。
- 结果：**213** 条含多圆弧线路 → 转换 **212/213**，**残留 1 条（route id 456）**，转换后交叉 **4559（+3164，一次几何代价）**，policy leaks 0，转换后状态独立新进程 Validator **PASS / 0 violations**。
- 判定（`ABORTED_OFF_INFEASIBLE.json`）：`verdict = "OFF common start does not exist for this 20H start"`；按预注册 OFF 可行性规则**不稀释** OFF 臂，**不制造 ON/OFF 对**；`ABORTED_OFF_INFEASIBLE.json` 的 `rule` 明确写「residual > 0 or illegal route ⇒ do NOT run a diluted OFF arm」。
- route 456 的几何原因（记录于 `ABLATION_REPORT.md` Part A）：20 层比 21 层少一个 Z2 体平面，该线路需要的逃逸高度消失；`run_multiarc convert` 以最大路由 debug 设置重试仍落在同一残留。

## 3.6 实际执行的 20H 冷启动 ON/OFF（等合法性、等预算）

来源：`R/experiments/COLD_START_20_HEIGHT_1024/09_multi_arc_ablation/ABLATION_REPORT.md` Part B；机器数据 `.../09_multi_arc_ablation/cold_start_off/summary.json` 与 `.../12_reports/final_metrics.json` `multi_arc_ablation.cold_start_on/off`。

| 臂 | enable_multi_arc | routed | failed | crossings | 交叉对 | 最大/线 | P95 | 均值 | min 3D (mm) | 平面弧基元 | ≥2 平面弧线路 | 总长 (mm) | Validator |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| ON（默认） | 1 | 1024 | 0 | **12338** | 10133 | 83 | 68.0 | 38.56 | 0.086498778 | 1700 | 646 | 157368.794636 | PASS / 0 |
| OFF（`G4_ENABLE_MULTI_ARC=0`） | 0 | 1024 | 0 | **14233** | 10637 | 82 | 70.05 | 44.48 | 0.100011178 | 1960 | 636 | 165132.229346 | PASS / 0 |

差值 **−1895（−13.3%）**（交叉事件）、−504（−5.0%）（交叉对）。两个臂都合法、都 1024/1024、0 failed；OFF 不是「失败臂」。来源：`ABLATION_REPORT.md` Part B。

## 3.7 21 层历史正式消融（协议来源与参照数值）

来源：`R/experiments/G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §3、§4、§11；冻结参数 `.../config/FROZEN_CONFIG.json`；机器表 `.../tables/summary_c1.json`、`summary_a1.json`。
逐种子（ON / OFF / 配对差 / ON r3d / OFF r3d）：20261104 **2203 / 3583 / −1380 / 4388 / 2943**；20261116 **2197 / 3613 / −1416 / 4183 / 3056**；20261130 **2209 / 3607 / −1398 / 4133 / 2995**；均值 **2203.0 / 3601.0 / −1398.0 / 4234.7 / 2998.0**；样本标准差 6.0 / 15.9 / 18.0 / 135.1 / 56.6。
其他：共同起点 **3967 / 2942 对**（21H G3 最优 1322 转换，routes SHA `1707e189…64eb15f`；effect A = **+2645**），转换前多圆弧线路 **197**；唯一交叉对 ON 1983.3 / OFF 2763.3；有交叉线路 779.3 / 847.0；最大单线 33.0 / 40.7；总长 157209.0 / 165021.3 mm（**−4.73%**）；多圆弧区域 197.0 / 0；d56 24073 / 24064；r3d 4234.7 / 2998.0；判定 **A**。辅助等墙钟 900 s：ON 2174/2126/2076（均值 **2125.3**，std 49.0），OFF 3519/3551/3535（均值 **3535.0**，std 16.0），配对差 −1345/−1425/−1459，均值 **−1409.7**，判定 **A**；两组搜索循环墙钟 898.7 s vs 898.9 s（差 0.02%）。
历史早期归档（`R/G4_MULTI_ARC_ABLATION_1024/report.md`、`GIT_COMMIT.txt`）：G4 归档 **1185**；`G4-NoMultiArc` **3484 / 2707 对**（×2.94）；同代码 ON 重跑 **1202 / 1143 对**；转换一次性代价 +2645；并记录 off 组被欠搜索约 36%（3484 更像受限语法的上界，不是可达最优点）。

## 3.8 可复用的消融协议要点（新实验照抄即可）

1. 预先冻结 `FROZEN_CONFIG.json`（含源文件快照 452 个哈希），写死唯一变量、种子、预算、接受规则、非声明列表。
2. 共同起点必须**真实存在**且两臂读入同一个 `routes_l3d.json`；先做 OFF 可行性检查（转换后残留 >0 ⇒ abort，不稀释）。
3. 预算用**计数量**（`d56_candidate_evals`）而非墙钟，并同时报等计数 / 等 r3d / 等墙钟三种归一化。
4. 每臂每种子独立新进程跑冻结 Validator；OFF 臂额外用独立几何审计确认 `multi_arc_regions = 0`。
5. 统计口径：3 种子、样本标准差、极差、配对差、方向一致性；**不做显著性检验**，报告里明写「exploratory」。
6. 报告里把「转换一次性代价（effect A）」与「搜索能力差（effect B）」分开，不许相加成单一「多圆弧价值」。


# 4. 45° 最小交叉角约束战役（G5 / G6 / G7）

## 4.1 G4 基线的交叉角完整审计（304 次 <45°）

来源：`R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/07_reports/G5_REPORT.md` §1；机器数据 `.../00_baseline_audit/baseline_crossing_angles.csv`（1283 行）；验证器 `.../00_baseline_audit/independent_angle_validator/`。

| 指标 | 值 | 来源 |
|---|---:|---|
| 交叉事件 / 唯一对 / 涉及线路 | 1283 / 1221 / 647 | `G5_REPORT.md` §1；`baseline_crossing_angles.csv` 行数 = 1283 |
| **<45° 交叉数** | **304** | `G5_REPORT.md` §1；本次按 CSV 复算 = 304 |
| <30° 交叉数 | **161** | 本次按 CSV 复算；CTP-2.0 报告 §0「只有 17 次 <10°、92 次 10–20°」 |
| <15° 交叉数 | **78** | 本次按 `baseline_crossing_angles.csv` 的 `angle_deg` 复算 |
| <60° 交叉数 | **575** | 同上 |
| 最小交叉角 | **5.153763°** | `G5_REPORT.md` §1；CSV 最小值 5.153763 |
| 中位交叉角 | 63.256316° | CSV 复算；CTP-2.0 `board_summary_ctp2.json` `crossings.angle_median_deg = 63.256316049596855` |
| 角度不足总量 D_theta | **5520.131088°** | `G5_REPORT.md` §1 |
| 单次最大不足 D_max | **39.846237°** | `G5_REPORT.md` §1 |
| 原 D56 硬性违规 / 三维净空违规 | 0 / 0 | `G5_REPORT.md` §1 |
| 无关交叉最小净距 | 0.086853441 mm | `G5_REPORT.md` §1 |
| 违规冲突图 | 290 顶点 / 278 边 / 48 连通分量 / 最大分量 30 条 | `G5_REPORT.md` §1 |
| 涉及人工 U 的违规事件 | 73 | `G5_REPORT.md` §1 |

角度分箱（G4，来源 `G5_REPORT.md` §1.1；本次按 CSV 复核总数 1283）：[0,5) 0；[5,10) 17；[10,20) 92；[20,30) 52；[30,40) 92；[40,45) 51；[45,60) 271；[60,75) 514；[75,90] 194。
形态学结论（`G5_REPORT.md` §1.3）：违规只出现在含圆弧的交叉上（arc–arc 116、arc–line 95、line–arc 93，**line–line 0**，直线交叉全为 90°）。两类近切结构：两段 R15 圆弧近同心（θ≥45° 要求圆心距 d ≥ 11.48 mm，实测最小角 5.154° 对应 d=1.35 mm）；水平主干线从圆弧顶点下方 0–4.4 mm 处穿过（θ≥45° 要求 |Δy| ≤ 10.6 mm）。

## 4.2 G5：把 304 降到 51（未取得 45° 全局合法解）

来源：`R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/07_reports/G5_REPORT.md` §0、§6、§7；机器数据 `.../04_validation/g5_validation_verdict.json`、`.../04_validation/independent/g5_angle_validation.json`、`.../03_best_partial/g5_summary.json`；清单 `.../MANIFEST.json`。

| 指标 | G4 起点 | G5 交付 | 来源 |
|---|---:|---:|---|
| 布线通道 / 物理高度 | 1024 / 20 | 1024 / 20 | `g5_validation_verdict.json` `A_frozen_project_validator.counts` |
| 同层交叉事件 | 1283 | **4136** | 同上 `counts.same_plane_crossings`；`g5_angle_validation.json` `summary.total_crossings` |
| 唯一交叉线路对 | 1221 | **3430** | 同上 `same_plane_crossing_pairs`；`summary.unique_route_pairs` |
| **<45° 交叉** | **304** | **51** | `g5_angle_validation.json` `summary.n_lt_theta_min = 51` |
| 最小交叉角 | 5.153763° | **6.122694424°** | `summary.min_angle_deg` 与 `g5_summary.json` `min_angle_deg` |
| D_theta / D_max | 5520.131088° / 39.846237° | **964.877334° / 38.877306°** | `summary.D_theta_deg` / `D_max_deg` |
| <15° / <30° / <45° / <60° | 78 / 161 / 304 / 575 | **18 / 25 / 51 / 631** | 本次按 `.../03_best_partial/g5_crossing_angles.csv` 复算；分箱见 `summary.histogram.counts = [0,2,20,3,18,8,583,962,2540]`（注：G5 几何有 **24** 个恰好 60.000000° 的事件，直方图把它们中的 3 个归入 [45,60) 档，故直方图推算的 634 与严格 `<60` 的 631 差 3；G4/G6/G7 无此边界差异） |
| 最大单线路交叉 | 17 | **99**（route 613） | `summary.max_crossings_per_route = 99`、`max_crossings_route_ids = [613]` |
| 总长度 | 156597.221522 mm | **156549.189368 mm** | `g5_validation_verdict.json` `counts.total_length_mm`；`g5_summary.json` |
| 最小真三维净距 | 0.062212557 mm | 0.061835299 mm（flat–flat 0.05 / trans–flat 0.061835 / trans–trans 0.1） | `verdict` `counts.min_3d_clearance_mm`；`g5_summary.json` `three_d_minima` |
| 平面多圆弧/弧基元 | 1848 / 658 | 1844 flat 弧 / 1954 过渡 | `verdict` `counts.flat_arc_count`、`transitions` |
| 原 20 层几何 Validator A | PASS | **PASS（0 违规）** | `verdict` `A_frozen_project_validator.violation_count = 0` |
| 独立 45° Validator B | FAIL（304） | **FAIL（51）** | `verdict` `B_independent_angle_validator.pass_45 = false`、`violations = 51` |
| 综合标记 | — | **`G5_ANGLE45_VALID_PASS = false`**、`legal = false` | `verdict` 末尾；`g5_summary.json` `legal: false` |
| routes SHA256（交付件） | 35d7ebed…b90753 | **`8c06bb520b177b28be50dad04bd8582c59efa7c570bb6266a74b10bb0b271251`** | `.../03_best_partial/SHA256.json` `routes_l3d.json.sha256`（本次复算一致）；注意同文件另记 `routes_sha256 = 95f4d6bf…29a485`（搜索输出）并说明两者只差 JSON 重序列化 |

G5 的算法与负面结论（`G5_REPORT.md` §5b–§5c、§8）：候选族 A 走廊平移 / B 整线换层 / C 原生三维跨线；单线路修复上界约 65%（197/304）；共面冲突图 DSATUR 19 色在抽象上可行，但 CP-SAT 硬着色 `INFEASIBLE`，把抽象分配落地会产生 95–3012 个硬性违规（最多 2409 条 `3d_transition_flat`）——「19 色只是抽象上界」是本轮最重要的负面结论。改动线路 180 条（换层 130 条），总长变化 −48.032154 mm（`G5_REPORT.md` §7；CTP-2.0 段另有 −36.706222 mm 的逐路线对比口径）。

**G5 的两个不同几何，严禁混引：**
- 交付件 `03_best_partial/`（本文上表）：**4136 交叉 / 51 次 <45° / min 6.122694° / routes SHA 8c06bb52…**。
- G5 报告 §9 的 CTP-2.0 复算用的是**更早的** `03_best_partial`（routes SHA `df4f2bf1…`，报告 §9 明写）：**2321 交叉 / 134 次 <45° / min 7.518621°**。
因此「G5 是 51 还是 134」取决于引用哪一个 payload；**以 `04_validation/` 与 `MANIFEST.json` 记录的 51 为 G5 正式结论**，134 只能作为 CTP-2.0 那一次几何标签的历史值引用。

## 4.3 G6：首次 0 次 <45°（双验证器 PASS）

来源：`R/experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/06_reports/G6_REPORT.md`；机器数据 `.../03_best_feasible/g6_validation_verdict.json`、`g6_finalise_summary.json`、`.../03_best_feasible/validation/independent/g5_angle_validation.json`；`.../EXPERIMENT_INFO.json`。

| 指标 | G6 值 | 来源 |
|---|---:|---|
| 交叉事件 | **4578** | `g6_validation_verdict.json` `A.counts.same_plane_crossings` |
| 唯一交叉对 | **3677** | 同上 `same_plane_crossing_pairs`；独立验证器 `summary.unique_route_pairs = 3677` |
| **<45° 交叉** | **0** | `B_independent_angle_validator.violations = 0`；`summary.n_lt_45 = 0` |
| 最小交叉角 | **45.108500005°** | `B.min_angle_deg = 45.10850000520098` |
| <15° / <30° / <45° / <60° | **0 / 0 / 0 / 657** | 本次按 `.../validation/independent/g5_crossing_angles.csv`（4578 行）复算；分箱 `summary.histogram.counts = [0,0,0,0,0,0,657,1083,2838]` |
| D_theta / D_max | **0.0 / 0.0** | `summary.D_theta_deg`、`D_max_deg` |
| 最大单线路交叉 | 99（route 613） | `summary.max_crossings_per_route`、`max_crossings_route_ids` |
| 总长度 | **157162.472389 mm** | `A.counts.total_length_mm` |
| 过渡 / flat 弧 / mid 过渡 / Native 线路 | 1954 / 1860 / 90 / 37 | `A.counts` |
| 最小真三维净距 | 0.062212557 mm | `A.counts.min_3d_clearance_mm` |
| 最小同层非交叉中心线 | 0.093264413 mm | `A.counts.min_non_crossing_centerline_mm`；独立验证器 `clearance_min_non_crossing_mm` |
| 人工 U 偏差 / 高度数 | 0 / 20 | `A.counts.manual_geometry_mismatch_count`、`audited_heights` |
| Validator A | **PASS（0 违规）** | `A.validation_pass = true`、`violation_count = 0` |
| Validator B | **PASS（0 次 <45°）** | `B_independent_angle_validator.pass_45 = true` |
| 综合标记 | **`G6_ANGLE45_VALID_PASS = true`** | `g6_validation_verdict.json` / `g6_finalise_summary.json` |
| routes SHA256 | **`39a02c9ec9a598d95bb2a6ef6695ab18a849c037fa9ca24c2a76581c55bc57b2`** | `.../03_best_feasible/SHA256.json`；本次复算一致 |

过程数值（`G6_REPORT.md` §3–§5，均有目录内 JSON 记录）：早期构造角度感知把 <45° 从 1365 降到 1166（−14.6%，5153 次路由选择扫描 118577 个候选），同一退火内核在早期大状态最好到 **678**；Warm Start（G5 的 51 违规解）12 种子 × 8 cycle、profile B（N1 单线路 MultiArc 重生成）最好到 **4**（seed 1008，D_theta 55.745°，交叉 4454）；确定性穷举收尾把 4 → **0**（交叉 4454 → 4578，总长 157233.702 → 157162.472 mm，17.4 s，穷举 1770 个主体候选 / 快筛 4631 / 266 次原子 batch，`reaudit_matches = PASS`）。邻域消融（固定起点/种子/1500 移动预算）：B=9、C=8、D=0、E=0（最好 N_bad）；其中 D/E 的 SA-only 零解只过 Validator B、被冻结 Validator A 报出 2 个「切触/同平面净距」事件，**最终交付只承认 A+B 同时 PASS 的解**（`G6_REPORT.md` §7 第 6 条）。另有独立零解 seed 1001（`04_validation/alternate_zero_seed1001/`，routes SHA 与主交付不同，双验收同样 PASS）。

## 4.4 G7：固定层 + 固定过渡下继续降交叉（4578 → 4353，仍全 ≥45°）

来源：`R/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/06_reports/G7_REPORT.md`；机器数据 `.../03_best_valid/g7_validation_verdict.json`、`.../validation/fixed/fixed_structure_verification.json`、`.../validation/independent/g5_angle_validation.json`、`.../EXPERIMENT_INFO.json`、`.../06_reports/g7_per_layer.csv`。

| 指标 | G6 起点（冻结） | **G7 最好合法** | 来源 |
|---|---:|---:|---|
| 交叉事件 | 4578 | **4353** | `g7_validation_verdict.json` `baseline_crossings` / `crossings` |
| 唯一交叉对 | 3677 | **3566** | `unique_pairs` |
| **<45° 交叉** | 0 | **0** | `sub45 = 0`；`summary.n_lt_45 = 0` |
| 最小交叉角 | 45.108500° | **45.005916711°** | `min_angle_deg`；`summary.min_angle_deg = 45.00591671065905` |
| <15° / <30° / <45° / <60° | 0 / 0 / 0 / 657 | **0 / 0 / 0 / 624** | 本次按 `.../validation/independent/g5_crossing_angles.csv`（4353 行）复算；`summary.histogram.counts = [0,0,0,0,0,0,624,1059,2670]` |
| 最大单线路交叉 | 99 | 99（route 613） | `summary.max_crossings_per_route = 99` |
| 总长度 | 157162.472389 mm | **156946.863682 mm** | `G7_REPORT.md` §0 表（`EXPERIMENT_INFO.json` `final` 不记长度） |
| Validator A（原工程） | PASS | **PASS** | `g7_validation_verdict.json` `A_pass = true` |
| Validator B（独立 45°） | PASS | **PASS** | `B_pass = true` |
| 固定结构验证器 | — | **PASS**（0 违规） | `fixed_structure_pass = true`；`fixed_structure.violation_count = 0` |
| 可改 / 冻结线路 | — | **527 / 497**（direct 92 + manual 368 + native 37） | `fixed_structure.modifiable_routes / frozen_routes / frozen_classification` |
| 实测改动主体线路 | — | **168** | `fixed_structure.changed_body_routes` |
| 综合标记 | — | **`G7_FIXED_LAYER_VALID_PASS = true`** | `g7_validation_verdict.json` |
| routes SHA256 | — | **`2fac046c06a3e6decf3fe2ee965a21482fb724c13751673b8475969aa488e696`** | `candidate_sha256`；本次复算一致 |

G7 的关键过程与诚实说明：`G7_REPORT.md` §4（实验 A 最好 4427、B 4453、C 4425；`final_sa` N1 600 s × 6 种子到 4353；固定层贪心收尾 4383→4366）、§6.3（发现并修复「按最后出现的物理层登记线路高度」的搜索实现缺陷，`02_sa_runs/_pilot_wrong_plane/` 只作缺陷记录、**数值不作为结论**）、§6.2（残余探针：30 个最热对中 8 对仍可单线路改进、22 对在候选空间内未找到——这是**搜索能力**证据，不是数学下界）、§9 第 8 条（**未运行**换层对照实验，不对换层收益下结论）。

## 4.5 逐层交叉数与最小交叉角（G4 / G5 / G6 / G7）

来源：G4 = `R/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/crossing_stats.json` `planes[]`；G5/G6/G7 = 各自 `validation/independent/g5_angle_validation.json` 的 `per_height[]`（G5 用 `04_validation/independent/`）。「min」列为该层最小交叉角（°）。

| z (mm) | 标签 | G4 交叉 | G5 交叉 | G5 min | G6 交叉 | G6 min | G7 交叉 | G7 min |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| −0.325 | L2 | 2 | 541 | 10.475314 | 555 | 45.519658 | 537 | 45.302060 |
| −0.275 | L3 | 25 | 287 | 45.108500 | 287 | 45.108500 | 286 | 45.090876 |
| −0.225 | L4 | 0 | 198 | 46.319433 | 198 | 46.319433 | 198 | 46.756643 |
| −0.175 | L5 | 4 | 269 | 47.545850 | 269 | 47.545850 | 269 | 47.545850 |
| −0.125 | L6 | 102 | 104 | 10.161791 | 120 | 46.364150 | 101 | 46.584561 |
| −0.075 | L7 | 79 | 183 | 10.475314 | 182 | 46.979104 | 174 | 45.152782 |
| −0.025 | L20 | 73 | 300 | 14.835112 | 389 | 45.809024 | 337 | 46.418258 |
| +0.025 | Z1_INTERFACE | 76 | 74 | 8.582274 | 102 | 46.237815 | 102 | 46.237815 |
| +0.075 | L8 | 70 | 258 | 41.007235 | 258 | 46.768467 | 241 | 45.048368 |
| +0.125 | L9 | 97 | 314 | 47.228344 | 314 | 47.228344 | 314 | 46.653710 |
| +0.175 | L10 | 81 | 166 | 6.122694 | 204 | 45.572996 | 176 | 45.099542 |
| +0.225 | L11 | 81 | 99 | 32.698293 | 103 | 47.747590 | 99 | 51.174454 |
| +0.275 | L12 | 48 | 133 | 28.062719 | 133 | 45.119510 | 121 | 45.119510 |
| +0.325 | L13 | 45 | 156 | 45.508229 | 254 | 45.223113 | 254 | 45.508229 |
| +0.375 | L14 | 72 | 211 | 35.247507 | 208 | 48.721309 | 152 | 46.189693 |
| +0.425 | L15 | 96 | 262 | 34.227800 | 275 | 46.602644 | 275 | 46.602644 |
| +0.475 | L16 | 69 | 77 | 48.721309 | 77 | 48.721309 | 77 | 45.005917 |
| +0.525 | Z2_INTERFACE | 89 | 89 | 12.838568 | 235 | 48.721309 | 235 | 48.721309 |
| +0.575 | L17 | 97 | 160 | 48.721309 | 160 | 48.721309 | 160 | 48.308439 |
| +0.625 | L18 | 77 | 255 | 45.887686 | 255 | 45.887686 | 245 | 45.604363 |
| **合计** | | **1283** | **4136** | — | **4578** | — | **4353** | — |

补充：`R/experiments/engineering_feasibility_audit/ppt_summary.md` 第 2 页对同一事实的汇报口径为「交叉 1283→4353、小于 45° 304→0、最小角 5.154°→45.006°、净增 3070 次、L2 单层 +535」——L2 的 +535 = 537 − 2，与上表一致。

## 4.6 明确判定：哪些解「完全合法」

| 解 | 原 ≥5° D56 规则 | 45° 规则 | 是否可作为 45° 合法基线 |
|---|---|---|---|
| G4 / `10_best_valid`（1283） | 完全合法（0 违规） | **不合法**（304 次 <45°） | 否。只能作为「原规则合法基线」 |
| G5 / `03_best_partial`（4136） | 完全合法（Validator A PASS 0 违规） | **不合法**（51 次 <45°，`NOT_PASS`） | 否。只能作为「部分改进 + 结构性阻挡证据」 |
| G6 / `03_best_feasible`（4578） | **完全合法**（A PASS 0 违规） | **完全合法**（B PASS，0 次 <45°） | **是** |
| G7 / `03_best_valid`（4353） | **完全合法**（A PASS 0 违规 + 固定结构 PASS） | **完全合法**（B PASS，0 次 <45°） | **是（推荐，交叉更少）** |

结论：**现有 1130 仓库里，同时满足「20 层 / 1024 通道 / 45° 硬约束 / 独立双验收 / 固定结构验证」的只有 G6 与 G7；G7 是其中交叉最少者（4353）。** G4 的 1283 不是 45° 合法解；任何「1283 解满足 45°」的说法都与 `baseline_crossing_angles.csv` 的 304 条记录矛盾。

# 5. 冻结清单：不可覆盖 vs 可引用只读输入

## 5.1 A 类：绝对不可覆盖（任何新实验都不得写入）

| 路径 | 内容 | 依据 |
|---|---|---|
| `R/` 整个仓库 | 1130 汇报材料归档 | `G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` 首段、`G4_CODE_RECOVERY_AUDIT.md` 表头均把 1130 目录定为「只读」 |
| `R/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/` | G4 基线权威解 + `SHA256.json` + `BEST_VALID.json` | `BEST_VALID.json`；被 G5/G6/CTP-2.0 冻结引用 |
| `R/experiments/COLD_START_20_HEIGHT_1024/12_reports/` | 主报告、阶段表、验证器报告、复现说明 | 被根 README 与后续实验引用 |
| `R/experiments/COLD_START_20_HEIGHT_1024/11_figures/` | 20 张逐层图 + 3D 图 + 曲线 + manifest | `11_figures/final/figure_manifest.json` |
| `R/experiments/COLD_START_20_HEIGHT_1024/09_multi_arc_ablation/{START.json,ABORTED_OFF_INFEASIBLE.json,OFF_FEASIBILITY.json,PROTOCOL.md}` | abort 记录（本审计 §3.5 的证据） | `ABORTED_OFF_INFEASIBLE.json` 自身 |
| `R/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/` | 20H 多圆弧正式消融（3 种子 × ON/OFF + 辅助） | 该目录 `tables/summary_c1.json`、各 run 的 `RUN_VERDICT.json` |
| `R/experiments/G4_MULTI_ARC_ABLATION_FINAL_1024/` | 21H 多圆弧正式消融（`MANIFEST.json` 记 533 文件 / 71 790 463 B；`SHA256SUMS.csv`） | `.../MANIFEST.json` `file_count`、`total_bytes` |
| `R/G4_MULTI_ARC_ABLATION_1024/` | 早期历史消融归档（`MANIFEST.json` 记 337 文件 / 130 700 028 B；`GIT_COMMIT.txt` 记 commit `351709e3…`） | `.../GIT_COMMIT.txt` 明写「read-only reference, nothing modified」 |
| `R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/`、`.../G6_ANGLE45_MULTIARC_SA_20H_1024/`、`.../G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/` | 45° 战役三个交付态（G5 含 00_baseline_audit 的 304 条角度证据；G6 首个 0 违规；G7 固定层 4353） | 各自 `MANIFEST.json` / `03_best_feasible/SHA256.json` / `g7_validation_verdict.json` |
| `R/experiments/CROSSTALK_PREDICTION_CTP2_20H_1283_1024/` | CTP-2.0 串扰预测（`outputs/`、`audit/`、`reports/`） | 该目录 `README.md`、`reports/CTP2_REPORT.md` |
| `R/experiments/{R15_BENDING_MODE_MISMATCH_AUDIT,engineering_feasibility_audit,G4_CODE_RECOVERY_AUDIT}/` | 弯曲模失配、工程可行性、G4 代码恢复审计 | 各自 `MANIFEST.json` / `report.md` |
| `C/`（`OpticalWaveguideRouter2D`） | 生产代码与历史 `experiments/`、`outputs/` | `G4_CODE_RECOVERY_AUDIT.md` §1 记录「主工程此后全程只读」+ 36 783 文件 / 6.617 GB 备份 |
| `N/00_baseline_frozen/`（新实验自己的冻结副本） | 已建立的 G4 基线副本 | `N/01_audit/audit_hash_check.csv` |

## 5.2 B 类：可引用的只读输入（含清单记录的 SHA256）

| 输入 | SHA256（清单记录值） | 记录位置 |
|---|---|---|
| `R/.../10_best_valid/routes_l3d.json` | **`35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753`** | `.../10_best_valid/SHA256.json`；本次复算一致 |
| 同目录 `crossing_stats.json` | `02ee0533bb338d8c020b1abaad7334be3809994cd2e95eb880a408086c05203d` | 同上；本次复算一致 |
| 同目录 `validation.json` | `b6526b6dc537d2f8c64e96f054eb130cd13194cea12570912d431cbe99162367` | 同上；本次复算一致 |
| 同目录 `assignment_1024.csv` | `5abb13315f3f31c1a5552cae95583cebd66009609c53443c3ea319392790335e` | 同上 |
| 同目录 `layer_planes.json` / `physical_layer_stack.json` / `process_rules.json` | `40e39402…5e85a099f` / `432cf953…81f4335a` / `da223ccd…c3de592` | 同上 |
| G5 交付件 `.../03_best_partial/routes_l3d.json` | **`8c06bb520b177b28be50dad04bd8582c59efa7c570bb6266a74b10bb0b271251`** | `.../03_best_partial/SHA256.json`；本次复算一致（搜索输出另记 `95f4d6bf…29a485`，只差序列化） |
| G6 交付件 `.../03_best_feasible/routes_l3d.json` | **`39a02c9ec9a598d95bb2a6ef6695ab18a849c037fa9ca24c2a76581c55bc57b2`** | `.../03_best_feasible/SHA256.json`；本次复算一致；`EXPERIMENT_INFO.json` `primary_result.routes_sha256` |
| G7 交付件 `.../03_best_valid/routes_l3d.json` | **`2fac046c06a3e6decf3fe2ee965a21482fb724c13751673b8475969aa488e696`** | `.../03_best_valid/g7_validation_verdict.json` `candidate_sha256`；本次复算一致 |
| 20H 消融 ON 臂 seed 20261104 最好解 | `7fa20f79a0a4e9c1944ad2b6355734012f354bf970428f7b3b33628c6faa5046` | `.../20H.../tables/summary_c1.json` `runs[0].best_valid_routes_sha256`；本次复算一致 |
| 20H 消融共同起点 | `a84acdbdbb311a674226f0df5440f1a7bb62a342e97001f1f57cce4be83a63ee` | `summary_c1.json` `runs[].start_routes_sha256`；`EXPERIMENT_REPORT.md` §1 |
| 21H 消融共同起点 | `1707e189c271c94723af2a7ba304a2cd1deb52955216eff7e063851b964eb15f` | `G4_MULTI_ARC_ABLATION_FINAL_1024/config/FROZEN_CONFIG.json` `common_start.routes_l3d_json_sha256` |
| CTP-2.0 冻结输入 | `35d7ebed…b90753`（与 G4 同一文件） | `CTP2_REPORT.md` §1；`board_summary_ctp2.json` `frozen_geometry` |
| G4 21H 归档 1185 解（历史参照） | `b74ae511…`（`G4_CODE_RECOVERY_AUDIT.md` §2.4 建议的唯一权威标识） | `R/experiments/G4_CODE_RECOVERY_AUDIT/G4_CODE_RECOVERY_AUDIT.md` §2.4 |
| G4 原始代码快照（21H/1185 版本） | 24 个 `g4/*.py` + `SPEC_G4.md`，自校验 25/25 通过 | `R/experiments/G4_CODE_RECOVERY_AUDIT/trusted_08_code/g4_xyz_joint_1024/08_code/SHA256.json` |
| G5 基线角度证据 | 1283 行 `baseline_crossing_angles.csv` | `R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/00_baseline_audit/`；`MANIFEST.json` 内有该文件哈希 |

## 5.3 新实验 `00_baseline_frozen/` 的复核结果（已存在，需注意一处差异）

本次只读复核 `N/00_baseline_frozen/`（本次审计未修改它）：

| 文件 | 磁盘实际 SHA256 | 与 1130 源是否逐字节一致 |
|---|---|---|
| `routes_l3d.json` | `35d7ebed…b90753` | **是**（与 G4 基线同哈希） |
| `crossing_stats.json` | `02ee0533…c05203d` | **是** |
| `validation.json` | `b6526b6d…162367` | **是** |
| `BEST_VALID.json` | `becea7753110c54bda4bb464d715a7587552f60c327dd03ff7e87c5edafd716b`（1751 B） | **否**。1130 源为 1441 B / `1e2674df…31340`，新副本是新实验脚本重新生成的增强版（`N/01_audit/audit_hash_check.csv` 已记 `matches_frozen_manifest=True`，即与其自带的 `SHA256.json` 一致） |
| `SHA256SUMS.csv` | `34fed93b…1bcea1` vs 清单内自记 `08dbeaeb…28ad6a` | 自引用哈希不一致；`N/01_audit/audit_hash_check.csv` 已如实记 `matches_frozen_manifest=False` |

结论：**几何与验证数据是逐字节冻结的；`BEST_VALID.json` 与 `SHA256SUMS.csv` 是重生成的元数据，引用时必须区分**。`N/01_audit/inventory.json` 的 `audit_failures` 另记 4 条既有口径问题（见 §7 第 12 条）。

## 5.4 代码冻结

- 生产代码 `C/four_side_1024/` **不得原地修改**。既有审计已建立 36 783 文件 / 6.617 GB 的完整备份与「审计全程未写入主工程」的证明（`R/experiments/G4_CODE_RECOVERY_AUDIT/G4_CODE_RECOVERY_AUDIT.md` §1），该结论只对当时的备份时点有效。
- 若新实验必须改算法，应复制到 `N/02_engine/`（新实验已有该目录）并在报告里给出「改动文件 + 默认关闭开关」，照抄 `G4_MULTI_ARC_ABLATION_FINAL_1024/code_changes/`（`.orig` / `.after` / `.patch`）的做法。
- 多圆弧开关的历史实现位置（可用于对照）：`C/four_side_1024/fanout1024/layer2d.py`（`MULTI_ARC_POLICY` / `multi_arc_enabled` / `_LayerRouter._iter_candidates`）与 `C/four_side_1024/fanout1024/xyzrouter/local_reroute.py`；`layer2d.py` SHA256 `712ebc5472e31a7b551d2dfe98e47d53c3f9fbd28a054ac537d72094ae487960`、`local_reroute.py` SHA256 `808206248cccf794ca71f39a7244f7395a901879d851d82ac30d8e2da904a30d`（记录于 `R/experiments/COLD_START_20_HEIGHT_1024/09_multi_arc_ablation/START.json` `source_snapshot`）。


# 6. 可复用代码清单（`C/four_side_1024`，按报告/脚本证据逐行说明）

## 6.1 包级结构

`C/four_side_1024/` 顶层包含 `fanout1024/`（1024 通道主链路）、`fslw/`（冻结的 fslw 几何与验证，含 `validate_fslw.py`）、`d56/`（严格 D56 索引）、`l3d/`、`c4/`、`r15/`、`e1/`、`bundle3d/`、`v3/` 等历史子包；`fanout1024/` 内为 `assign.py`、`fanout.py`、`layer2d.py`、`assemble.py`、`common.py`、`validate_final.py` 及 `coldstart20/`、`reheight21/`、`nonc4/`、`native3d/`、`xyzrouter/` 五个被 1130 实验使用的子包。

## 6.2 `fanout1024/coldstart20/`（20 层冷启动壳层，18 个模块）

| 模块 | 作用（依据） |
|---|---|
| `bootstrap.py` | 在任何流水线模块 import 前把 `model20` 注册为 `reheight21.model`，并重指 `common.INTERFACE_Z`、`fslw.config.PLANE_Z_MM`、`l3d` 接口行（`EXPERIMENT_REPORT.md` §2；`09_multi_arc_ablation/START.json` 记录其哈希） |
| `model20.py` | 权威 20 层模型（18 主体 + 2 接口、z 表、50 µm 节距）（`EXPERIMENT_REPORT.md` 抬头「Model: …model20.py（profile `20_height_raised`）」） |
| `paths20.py` / `profile_env.py` | 路径接缝：把所有可写运行目录重指到 `experiments/COLD_START_20_HEIGHT_1024/`，历史 21H 树保持只读（`00_audit/pipeline_map.md` §0） |
| `run_initial.py` | 阶段 03 驱动：`reheight21.assign21.main()` → `reheight21.run21.run_stages('ABCDEF')`（`pipeline_map.md` §1） |
| `run_nonc4.py` | 阶段 04 驱动：非 C4 退火 + E0/screen/E1/E3/E5 程序（`EXPERIMENT_REPORT.md` §3.1） |
| `run_native3d_phase1.py` / `run_native3d_phase2.py` | 阶段 05/06 驱动：A/B/C 与 D/E/F 原生三维中段换层（`EXPERIMENT_REPORT.md` §3.3–§3.4） |
| `run_g123.py` | 阶段 07 驱动：G1→G2a→G2b→G3 的 XYZ 联合优化（`EXPERIMENT_REPORT.md` §3.5） |
| `run_g4.py` | 阶段 08 驱动：C0 / G4a / G4b / G4c-frozen / G4c-free / G4d 各臂与渐进链（`EXPERIMENT_REPORT.md` §3.6） |
| `run_multiarc.py` | 阶段 09 驱动：严格共同起点 start/convert（OFF 不可行时 exit 4）+ 冷启动 ON/OFF 臂（`09_multi_arc_ablation/ABLATION_REPORT.md` 复现段） |
| `convert_multiarc20.py` | 把多圆弧主体确定性转换为 OFF 合法单体（`START.json` `source_snapshot` 记录其哈希） |
| `run_validate.py` | 对任意 run_dir 调冻结验证器并落盘 `validation.json`（`ABLATION_REPORT.md` 复现段） |
| `select_final.py` | 按「完全合法 → 交叉最少」规则选最终解（`BEST_VALID.json` `acceptance_rule`） |
| `collect_final.py` / `build_final_report.py` | 采集 `final_metrics.json` / 生成 `final_metrics.md` 与报告（`final_metrics.json` `schema = coldstart20_final_metrics_v1`） |
| `plot_final.py` / `plot_layers20.py` | 生成 `11_figures/final/` 与逐层图（`11_figures/final/figure_manifest.json`） |

## 6.3 `fanout1024/native3d/`（原生三维中段换层 + 冻结验证器，节选关键模块）

| 模块 | 作用（依据） |
|---|---|
| `validate_native3d.py` | **冻结独立验证器**（20 层几何/合同/真三维净空/R15/人工 U）；被 G4 之后所有阶段与 G5/G6/G7 的 Validator A 调用（`10_best_valid/validation.json` `validator`） |
| `run_a.py` / `run_b.py` / `run_d.py` / `run_e.py` / `run_f.py` / `run_f_plus.py` / `run_f_nearmiss.py` | Phase 1 的 A（单元测试+单线路扫描）/B（批量回避）与 Phase 2 的 D/E/F 各算子（`EXPERIMENT_REPORT.md` §3.3–§3.4） |
| `phase2.py` / `finalize_phase2.py` / `final_deliverables.py` | Phase 2 编排与交付件落盘（`final_metrics.json` S06 目录结构） |
| `excursion2.py` / `transition.py` / `route_model.py` | R15 双弧 S 弯构造、mid-body excursion 几何与线路模型（`EXPERIMENT_REPORT.md` §3.3 A0 单元测试 11/11 描述） |
| `joint_reroute.py` / `batch_avoid.py` / `global_optimizer.py` | 联合让路、批量回避、全局优化（C 阶段 3275→3103）（`EXPERIMENT_REPORT.md` §3.3） |
| `crossing_cache.py` / `crossing_intervals.py` / `arc_crossing_analysis.py` / `blocker_analysis.py` | 交叉缓存（仅用于 `neighborhood.build_conflict_graph` 排序种子）、交叉区间、弧交叉与阻挡分析（`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §9.3 指出 cache 与冻结审计口径差 2203 vs 2010，仅排序用、不参与判定） |
| `guard.py` / `common.py` | 规则守卫与共享常量 |
| `visualize.py` | 原生三维可视化 |

## 6.4 `fanout1024/xyzrouter/`（XYZ 联合优化 + 各代引擎）

| 模块 | 作用（依据） |
|---|---|
| `validate_xyz.py` | XYZ 联合布线验证器（封装 `native3d.validate_native3d`，支持 `fully_optimizable` 策略）；G4 各臂与 20H 消融每臂都用它（`final_metrics.json` `validator` 字段、`20H.../EXPERIMENT_REPORT.md` §5） |
| `optimizer.py` | 旧 G3 引擎（G4 的 C0 对照臂与 G1–G3 使用）（`final_metrics.json` `g4_arms[0].ledger.extras.engine = "xyzrouter.optimizer.Optimizer (legacy G3 engine)"`） |
| `route_builder.py` / `route_state.py` / `world_adapter.py` | 线路构建、状态容器、真三维 `RouteWorld` 世界适配（`RouteWorld.evaluate_candidate` 是 `route_3d_checks` 的计数对象，`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §2.3） |
| `local_reroute.py` | 联合局部重路由；多圆弧开关由此传播到联合布线器（`09_multi_arc_ablation/START.json`） |
| `motion_primitives.py` / `corridor_search.py` / `xyz_search.py` | 移动原语、走廊搜索、XYZ 搜索（G5 走廊平移族的基础）（`G5_REPORT.md` §3 表） |
| `manual_reheight.py` | 人工 U 结构整体换高（G2a/G2b 高度策略）（`EXPERIMENT_REPORT.md` §3.5） |
| `run_g1.py` / `run_g2.py` / `run_g3.py` / `run_warmstart_chain.py` | G1/G2/G3 驱动与 warm-start 链（`EXPERIMENT_REPORT.md` §3.5） |
| `preflight_audit.py` / `run_router_validation.py` / `router_selfcheck.py` / `tests_validate_xyz.py` | 预检审计、验证器批量运行、自检与验证器测试 |
| `report.py` / `run_reports.py` / `visualize.py` / `l7_geometry_audit.py` / `l7_audit_plots.py` / `paths.py` / `experiment.py` | 报告、可视化、L7 几何审计与路径/实验工具 |

### 6.4.1 `xyzrouter/g4/`（G4 全局联合优化，23 个模块）

| 模块 | 作用（依据） |
|---|---|
| `run_g4a.py` / `run_g4b.py` / `run_g4c.py` / `run_g4d.py` / `run_g4_engine.py` | 各臂驱动（组重建 / 动态重分组 / ALNS 让路 / 1024 路大邻域）（`EXPERIMENT_REPORT.md` §3.6） |
| `alns.py` | ALNS 主循环（`09_multi_arc_ablation/START.json` 记录 `alns.py` 哈希 `c43dd040…`） |
| `arm_base.py` / `fair_runner.py` / `ledger.py` | 臂基类、等预算运行器、计数账本（`g4_budget_ledger_v1` 的写入者）（`final_metrics.json` `g4_arms[].ledger`） |
| `joint_world.py` / `make_way.py` / `group_replan.py` / `neighborhood.py` | 联合世界、让路求解、组重规划、邻域生成（`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §2.3 计数器位置 `joint_world.py:356/445`、`make_way.py:101`、`group_replan.py:405`） |
| `c0_continue.py` | C0 对照臂：旧引擎延续（`final_metrics.json` `g4_arms[0]`） |
| `artifacts.py` / `independent_metrics.py` / `metrics_collect.py` / `contract_audit.py` / `failure_analysis.py` | 产物落盘、独立指标、指标采集、合同审计、失败分析 |
| `archive_g4.py` / `report_g4.py` / `plots_g4.py` / `paths.py` | 归档、报告、绘图、路径 |

### 6.4.2 `xyzrouter/g5/`、`xyzrouter/g6/`、`xyzrouter/g7/`（45° 三战役）

| 包 / 模块 | 作用（依据） |
|---|---|
| `g5/validate_g5_angle.py` | **独立 45° 验证器**：从零实现（不 import 任何工程几何代码，仅标准库），独立求交/切线/角度，输出 `g5_angle_validation.json`、`g5_crossing_angles.csv`、`g5_angle_violations.json`（`G5_REPORT.md` §2、§6；G6/G7 的 Validator B 也是它） |
| `g5/model.py` / `candidates.py` / `search.py` / `engine.py` | 角度下限参数化 `pair_audit()`；三候选族（走廊平移 / 整线换层 / 原生三维跨线）与违规驱动搜索（`G5_REPORT.md` §2–§3） |
| `g5/batch.py` / `layer_solver.py` | 原子批量评价 `evaluate_batch`/`commit_batch`（10/10 测试通过）；CP-SAT 联合层分配 `solve_cpsat`（DSATUR/no-good 反馈）（`G5_REPORT.md` §5c） |
| `g6/run_g6.py` / `sa.py` / `neighborhoods.py` | G6 主驱动、SA 内核（`E = M·N_bad + λ·D_theta`，T0=700→T_end=45，停滞再升温）、N1–N6 邻域（`G6_REPORT.md` §4） |
| `g6/geometry.py` / `polish.py` / `run_polish.py` | 角度感知几何构造（`G6_ANGLE_AWARE`）、确定性穷举收尾（4→0）（`G6_REPORT.md` §1、§3、§4.3） |
| `g6/finalise.py` / `track_residual.py` / `selftest.py` / `run_early.py` / `plots.py` | 交付落盘、51 个残余事件追踪、7 项自检、早期构造实验、绘图 |
| `g7/run_g7.py` / `sa.py` / `engine.py` | G7 主驱动、SA 内核（`E = N_cross`，T0=1.0→T_end=0.05）、固定层引擎（`G7_REPORT.md` §3） |
| `g7/frozen.py` | 从 G6 `routes_l3d.json` 提取真实高度序列与冻结清单（`00_frozen_g6/frozen_manifest.json`）（`G7_REPORT.md` §1） |
| `g7/verify_fixed.py` | 固定结构验证器：逐项比对 part 种类序列、非主体 part 几何、主体高度、`layer_sequence`；最终 PASS / 0 违规（`g7_validation_verdict.json` `fixed_structure`） |
| `g7/analysis.py` / `finalise_g7.py` / `run_polish_g7.py` / `plots_g7.py` | 残余探针分析、交付落盘、贪心收尾、绘图 |

## 6.5 两个「独立验收」的准确模块路径

| 验收 | 模块 | 调用/证据 |
|---|---|---|
| **冻结项目验证器（Validator A）** | `C/four_side_1024/fanout1024/native3d/validate_native3d.py`（后被 `C/four_side_1024/fanout1024/xyzrouter/validate_xyz.py` 封装） | 命令形式 `python -m four_side_1024.fanout1024.native3d.validate_native3d`；平面装配阶段用 `C/four_side_1024/fanout1024/reheight21/validate21.py`（`validator_report.md` 末段说明两者分工） |
| **冻结 fslw 严格 D56 成对审计** | `C/four_side_1024/fslw/validate_fslw.py`（`evaluate_pair(..., policy='strict')`） | G7 的交叉计数与角度直接取自该审计（`G7_REPORT.md` §2）；同族还有 `C/four_side_1024/d56/index.py`、`C/four_side_1024/d56/validate_d56.py` |
| **独立 45° 验证器（Validator B）** | `C/four_side_1024/fanout1024/xyzrouter/g5/validate_g5_angle.py` | G5/G6/G7 的 `validation/independent/g5_angle_validation.json` 均由它生成（`G6_REPORT.md` §6、`G7_REPORT.md` §7） |
| **G7 固定结构验证器** | `C/four_side_1024/fanout1024/xyzrouter/g7/verify_fixed.py` | `03_best_valid/validation/fixed/fixed_structure_verification.json` |

## 6.6 新实验最可能直接复用的东西（按用途）

1. **几何/验证基线**：`10_best_valid/` 整套（已复制到 `N/00_baseline_frozen/`）。
2. **可变半径改造点**：`C/four_side_1024/fanout1024/layer2d.py`（平面候选生成 + `R15` 四分之一弧 + 多圆弧 S）+ `C/four_side_1024/fanout1024/native3d/transition.py`（竖直 R15 双弧 S 弯）+ `C/four_side_1024/r15/`。
3. **等预算对照框架**：`C/four_side_1024/fanout1024/xyzrouter/g4/{fair_runner,ledger,joint_world,alns}.py` 与 `g4/MANIFEST` 式冻结配置。
4. **角度验收**：`.../g5/validate_g5_angle.py` 可直接给出 `<15/30/45/60°` 计数、逐层最小角与唯一对，无需重写。
5. **交叉计数**：`C/four_side_1024/fslw/validate_fslw.py` 的严格成对审计是唯一被 G7 认可的权威口径（不要用 `native3d.crossing_cache`，它只用于排序，见 `G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §9.3）。

# 7. 仍属未知 / 绝不可宣称（负数清单）

1. **没有经过标定的 dB 级弯曲损耗，也没有交叉的光学实测/全波验证。** CTP-2.0 用 `R15 extra bend loss 0 dB`、弯曲弧长只计入传播损耗（`R/experiments/CROSSTALK_PREDICTION_CTP2_20H_1283_1024/outputs/board/board_summary_ctp2.json` `bend_extra_loss_db = 0.0`；`CTP2_REPORT.md` §4）；CTP-2.0 是数值模型（2-D SSFM-BPM + 独立 4 阶 2-D FDTD 标定），自身声明 θ≤30° 为 resolved、30–45° 为 disputed、θ≥45.5° 只给 −85 dB FDFD 地板**上界**，只能表述为「残余小角度交叉从 304 降到 134 换来 8.25 dB 的可解析串扰改善」（`R/experiments/G5_ANGLE45_NATIVE3D_20H_1024/07_reports/G5_REPORT.md` §9.1、§6）。R15 弯曲模失配审计只给「基模纯辐射低于 1e-5 dB/cm 检测限、单次 100 µm 升降基模附加 0.516 dB」这类**筛选性**结果，并明写「矢量全波与工艺实测待完成」（`R/experiments/R15_BENDING_MODE_MISMATCH_AUDIT/ppt_summary.md`）。因此**不得**写出「本方案弯曲损耗 X dB」，也**不得**把交叉数减少说成「已证明的光学插入损耗下降」（`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §10 第 6 条同样禁止）。
2. **模型参数本身是假设，不是工艺数据。** 9 µm × 9 µm 芯、Δn=0.0065、n₀=1.50、α=0.05 dB/cm 是**计算假设**（`CTP2_REPORT.md` §1 注、§4）；几何里的 `waveguide_width_mm = 0.05` 是布线占用/间距参数，不是光学芯区尺寸。
3. **没有制造/工艺验证。** `process_rules.json` 的 `unconfirmed` 明写：`optical_crosstalk: not verified`、`fabrication_tolerance: not verified`、`surface_process_margin: not verified; the boundary waveguides only satisfy the current exploratory centre-line model`；`physical_layer_stack.json` 的 `provenance = "unconfirmed_simulation"`、`formal_acceptance_allowed = false`、`provenance_label = "exploratory_simulation"`。「两弧相切」多圆弧结构的可制造性被历史消融明确列为「工艺可行性议题，本实验不测」（`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §3.5 与 §10 第 6 条）。
4. **玻璃边距口径是既有约定，不是物理结论。** Validator 报 `min_edge_glass_margin_mm = −0.025`、`edge_margin_negative_route_count = 1024`；约束只作用于中心线，波导边缘自然超出 0.025 mm（`G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §9.2）。若要「波导边缘也在玻璃内」，那是**新的更严约束**，必须同时作用于所有对照臂。
5. **1283 与 G5 都不是 45° 合法解。** G4 基线 304 次 <45°、最小 5.153763°（不得写成「已满足 45°」或「光学安全」）；G5 残余 51 次 <45°、`G5_ANGLE45_VALID_PASS = false`、`legal = false`（`g5_validation_verdict.json`），只能作为「局部改进 + 结构性阻挡证据」引用。
6. **G6/G7 的总交叉数增加是允许的代价，不是改进。** G6 4578、G7 4353 都远高于 G4 的 1283（G6 相对 G4 +257%；G7 相对 G6 −225 = −4.9%，但仍比 G4 高 3070）。`engineering_feasibility_audit/ppt_summary.md` 第 2 页明确「净增 3070 次」。
7. **G6/G7 的 assignment CSV 与真实高度不一致。** G6 `assignment_primary_mismatch_count = 134`、G7 `stale_assignment_rows_ignored = 134`；G7 明写「真实高度从 `routes_l3d.json` 取，永不从 assignment CSV 取」（`EXPERIMENT_INFO.json` `contract`）。**不得**用 assignment CSV 重算 G6/G7 的层分配。
8. **G5 报告内部的 CTP-2.0 段落用的是更早、134 违规的 G5 几何**（routes SHA `df4f2bf1…`，2321 交叉、min 7.518621°），不是交付的 51 违规件（`8c06bb52…`，4136 交叉、min 6.122694°）。引用 G5 的串扰数字与引用 G5 的几何数字必须分别注明 payload。
9. **新实验 `N/01_audit/inventory.json` 已记录的 4 条既有口径问题（必须继承，不得当作新发现，也不得忽略）：** `frozen payload hash mismatch: SHA256SUMS.csv`（§5.3 已复核）、`15 port position/direction errors`、`frozen model expects exactly one planar body part per lifted route and none for interface-direct routes; 36 routes deviate`、`expected 1024 body tasks, got 1003`。这 4 条都指向「既有冻结模型/发布件与其自身结构假设之间存在不一致」，任何新实验在复用这些文件前必须先解释它。
10. **历史 1185 / 1202 / 3484 三套数字不可当成本次目标。** `G4_MULTI_ARC_ABLATION_FINAL_1024/report.md` §7.3 明写：2076/2197 与 1185 相差 ~900–1000，且起点（3967 vs 1322）与预算口径不同；`G4_CODE_RECOVERY_AUDIT.md` 还记录 1185 的准确出处是 `G3(1322) → G4c_free(1840 s) → 1189 → G4d 链段(1230 s) → 1185`。**不得**把 1185 当作「多圆弧消融的对照终点」。
11. **统计强度有限、且结论不可外推。** 多圆弧正式消融只有 3 个种子、**不做显著性检验**（`report.md` §2.4、§11；`20H.../EXPERIMENT_REPORT.md` §8），G5/G6/G7 也是单机、单日、探索性，**不得**声称「显著」「统计证明」；「多圆弧优于所有光滑曲线」也不可外推——结论限定在冻结 D56 候选语法（轴对齐直线 + R15 四分之一弧 + 两切点短 S）与这套 20H 高度表内（`20H.../EXPERIMENT_REPORT.md` §8 第 4 条；`report.md` §10 第 4 条），新的可变半径研究若扩大候选语法，旧结论**不自动适用**。
12. **G5 的「DSATUR 19 色」不是可行方案，G7 未做换层对照。** 19 色只是抽象上界，CP-SAT 硬着色 INFEASIBLE、落地批评价产生 95–3012 个硬性违规（`G5_REPORT.md` §5c.2），**不得**引用为「存在无小角度交叉的高度分配」；`G7_REPORT.md` §9 第 8 条明写「本轮未运行有限换层对照实验」，**不得**从 G7 推断换层收益。
13. **G4 的 658 / 181 多圆弧线路数依赖定义，长度也不是最优。** 见 §1.2 末段，**不得**在未声明口径时把任一数字当作「多圆弧线路数」；1283 解总长 156597.221522 mm，G5 略短（156549.189368）、G6 更长（157162.472389）、G7 156946.863682，长度只作记录与次要目标（G7 的 `E = N_cross` 只在交叉数完全相同时才比长度），**不得**声称任一解「长度最优」。
14. **没有与真实设备/端口接收条件的联合验证。** 1130 材料里所有端口合同都是几何合同（`ports.json` 式中心线位姿），R15 升降的模式转换只做过筛查（`R15_BENDING_MODE_MISMATCH_AUDIT/ppt_summary.md` 第 2 页），**不得**声称「与实际单模接收匹配」。

## 附：本次审计中做过的可复核操作（只读）

1. 重算并比对 6 个关键 `routes_l3d.json` 的 SHA256（§1.2、§5.2 所列），结果与清单逐位一致。
2. 用 `baseline_crossing_angles.csv`（1283 行）复算 G4 的 `<15/<30/<45/<60°`：**78 / 161 / 304 / 575**，最小值 5.153763；用 G5/G6/G7 的 `g5_crossing_angles.csv`（4136 / 4578 / 4353 行）复算同四档：G5 **18 / 25 / 51 / 631**、G6 **0 / 0 / 0 / 657**、G7 **0 / 0 / 0 / 624**。
3. 用 `crossing_stats.json` 的 `per_route_crossings` 复算「单线路最大 = 17（route 559）」「Σ = 2566 = 2×1283」「均值 = 2566/647 = 3.965997」。
4. 复核 `N/00_baseline_frozen/`（§5.3）：`routes_l3d.json`、`crossing_stats.json`、`validation.json` 与 1130 源逐字节一致；`BEST_VALID.json` 与 `SHA256SUMS.csv` 为重新生成的元数据（后者自引用哈希不一致，已被 `N/01_audit/audit_hash_check.csv` 记录）。

**唯一写入的文件：** `N/01_audit/_research/BASELINE_HISTORY_AUDIT.md`（本文件）。

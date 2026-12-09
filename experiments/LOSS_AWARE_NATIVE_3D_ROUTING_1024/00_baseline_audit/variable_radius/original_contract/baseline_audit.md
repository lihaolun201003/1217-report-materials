# 基线审计（baseline_audit）

- **审计对象**：`experiments/variable_bend_radius_1024/`（1024 通道 / 20 物理高度 / 可变弯曲半径实验）所冻结的 G4 基线——「G4 chain link 4」解，1283 次同层交叉。
- **审计性质**：只读证据审计。本审计**唯一写出的文件**是本文件；未修改、未重算任何既有实验产物（下文的复算均为只读计算）。
- **审计时间**：2026-11-30（文件读取时状态）。
- **引证约定**：`文件:行号` 为物理行号；JSON 用 `键路径`；来自两份先期审计的数字标注其章节与行区间，不冒充本审计重算。凡未核实处一律写「未知/未验证」。

**证据别名**

| 别名 | 绝对路径 |
|---|---|
| `[E]` | `C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\variable_bend_radius_1024` |
| `[F]` | `[E]\00_baseline_frozen`（冻结副本） |
| `[R]` | `C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D`（引擎代码根） |
| `[U]` | `[E]\01_audit\_research\R15_USAGE_AUDIT.md`（R=15 mm 代码审计） |
| `[H]` | `[E]\01_audit\_research\BASELINE_HISTORY_AUDIT.md`（基线历史/冻结边界审计） |
| `[S]` | `C:\Users\lihao\Desktop\Graduation Project\work\1130-report-materials`（1130 汇报仓库，只读） |

---

## 0. 结论摘要

1. **唯一权威基线是 `[F]/`，即 `[S]/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/` 的冻结副本**：`routes_l3d.json` 3790572 B、SHA-256 `35d7ebed…b90753`，1024 routed / 0 failed（`[F]/BEST_VALID.json` `routes_sha256`、`[F]/validation.json` `counts.routed/failed`；本审计独立复算哈希一致，§7.3）。
2. **1283 次同层交叉 / 1221 个唯一交叉对 / 647 条线路有交叉 / 单线路最大 17 次**，与 `[F]/crossing_stats.json` `totals` 及 `[F]/validation.json` `counts.same_plane_crossings/same_plane_crossing_pairs` 逐项一致；独立 D56 重算见 `[E]/01_audit/inventory.json` `crossings.recount`（`recomputed_crossings=1283`，`reproduces_published=true`）。
3. **1283 不是 45° 合法解**：其中 **304 次 < 45°**、最小交叉角 **5.153763467°**（`[E]/01_audit/inventory.json` `crossings.recount.angle_thresholds.lt_45=304`、`min_angle_deg=5.153763467155499`；同一结论 `[H]` §4.1/§4.6）。
4. **R=15 mm 在 1024 主线代码里是硬字面量，按「精确相等」执行，不是下限**：`[R]/four_side_1024/fanout1024/common.py:55`、`layer2d.py:81`、`fanout.py:69`、`native3d/common.py:50`、`xyzrouter/route_builder.py:28`；精确相等审计见 `run_all.py:239`（`radius_not_15`）、`layer2d.py:1157`、`validate21.py:1235/1248`。
5. **「≥ R」语义只在少数非 1024 主链锚点上存在**：`geometry.validate(min_radius=)`（`[R]/four_side_1024/geometry.py:382-383`）、`fanout.py:1803-1805` 的 `radius_audit` 下限、以及 3D 采样曲率下限（`validate21.py:1262`）；它们都绑定字面量 15/当前 `RADIUS_MM`，**不能直接支撑 R>15 的平面弧通过**（`[U]` §1.6 L225）。
6. **冻结基线可拆成 1110 个可变平面 body + 1864 条冻结 lead（合计 2974 个 flat part）**；其中 body 平面上的可变 body 1003 个、接口平面上的可变 body 107 个（`[F]/validation.json` `counts.body_flats=1110`；`[E]/02_engine/vbr/tasks.py:124-189` 的 movable 规则；本审计独立点数复核，§7.2）。
7. **1110 条冻结 body 链 100% 能分解进 L/Q/S/X（H 未出现）move grammar**，且在 R=15 下重新求解-渲染回代冻结位姿：**1110/1110 精确闭合（<1e-7 mm），最大闭合差 8.526513e-14 mm**（本审计按 `02_engine/selftest_geometry.py:56-126` 同一算法独立复跑；另见 `03_experiments/E1_fixed_radius/R015p0/assembly.json` `changed_routes=0`）。
8. **纯几何「保持冻结拓扑、只放大半径」的可行性（/1110）**：R17.5 **1068**、R20 **973**、R25 **851**、R40 **621**、R50 **577**；失败全部发生在 pattern 线性求解阶段（负直线段长度 / 闭合超定），无越板、无自交失败（§4.4；本审计独立复跑并与 E1 落盘 `rescale.reasons` 对上）。
9. **冻结 transition 共 1950 条、半径全为 15.0 mm，总水平 footprint 6110.183756755 mm**（`[E]/01_audit/inventory.json` `routes.transitions.total/total_footprint_mm`）；若 transition 半径也放大，总量为 R20 7058.632 mm、R40 9989.194 mm、R60 12236.982 mm（`[U]` §3.2 L426-434 推导）。**本实验冻结 Z 结构，故该增长在本实验 E1/E2 中不触发**（§5.1）。
10. **D56 交叉索引本身 radius-agnostic**（`[R]/d56/index.py:78-79,114-146`；`conflicts.py:99-132` 只读 primitive 自带 `radius`），因此 1283 的计数口径可在任意半径下原样复用；真正拒收 R>15 的是「族验收器」而非碰撞索引（`[U]` §3.6 L582-585）。
11. **冻结载荷哈希可复核：清单 11 行中 10 行哈希匹配**；仅 `SHA256SUMS.csv` 自引用行不匹配（清单记 990 B/`08dbeaeb…`，实际 1081 B/`34fed93b…`，见 `[E]/01_audit/audit_hash_check.csv` 与 §7.3）。另 `BEST_VALID.json` 是重生成的 1751 B 元数据（`SHA256.json` 记的是原始 1441 B/`1e2674df…`），引用时必须区分（§1.5、[H] §5.3）。
12. **不得从 1283 或 R=15 推出任何 R>15 的光学/工艺结论**：仓库明示无标定 dB 弯曲损耗（`[R]/fslw/config.py:26-34`）、无交叉光学验证、无工艺验证（`[F]/process_rules.json` `unconfirmed`；`[H]` §7）；本审计的所有数字都只是**几何**指标（§8.3）。

---

## 1. 权威基线的确认

### 1.1 权威目录与判定依据

三个候选目录必须分清：

| 候选 | 角色 | 关键证据 |
|---|---|---|
| `[S]/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/` | **权威源目录**（G4 链环 4 的 S10 冻结交付） | `BEST_VALID.json` `source_stage="08_G4_chain_link4"`、`acceptance_rule`（fully legal only → 再比同层交叉数）、`routes_sha256=35d7ebed…`；[H] §1.1 L25-29 |
| `[S]/…/08_g4/08_progressive_chain/03_link_G4d/best_valid/` | 上游源运行目录（同一解） | `[F]/validation.json` `routes_file` 指向该目录；`BEST_VALID.json` `source_layout_dir` |
| `[F]/`（本实验冻结副本） | **本实验唯一基线输入** | 与 1130 源文件逐字节一致（[H] §5.3 L459-471）；`audit_hash_check.csv` 10/11 文件匹配（§7.3） |

判权威的三条文件内依据（同 [H] §1.1）：① `BEST_VALID.json` 写死接受规则「完全合法才接受，然后比同层交叉事件数」；② 后续 G5/G6/G7/CTP-2.0 全部以该解为冻结输入（[H] §5.1/§5.2）；③ 根 `README.md` 把「G4 基线 1283 交叉 / 304 次 <45°」列为 20 层基线（[H] §1.1 L27）。

**身份标签**：1024 通道 · 20 物理高度（18 主体 + 2 接口）· 1283 次同层交叉事件 · 1221 唯一对 · 原 ≥5° D56 规则下完全合法（0 违规）· **不是 45° 合法解**（304 次 <45°）· 通过独立冻结验证器 PASS / 0 violations。

### 1.2 基线核心指标（每项带来源）

| 指标 | 值 | 来源（精确键/行） |
|---|---:|---|
| routed / failed | **1024 / 0** | `[F]/validation.json` `counts.routed/failed`；`[F]/BEST_VALID.json` `routed/failed` |
| 同层交叉事件 | **1283** | `[F]/validation.json` `counts.same_plane_crossings`；`[F]/crossing_stats.json` `totals.crossings` |
| 唯一交叉线路对 | **1221** | `[F]/validation.json` `counts.same_plane_crossing_pairs` |
| 有交叉线路数 | **647** | `[F]/crossing_stats.json` `totals.routes_with_crossings`；`[F]/validation.json` `counts.per_route_crossing_distribution.routes` |
| 单线路最大交叉 | **17**（route 559） | `[F]/crossing_stats.json` `totals.max_route_crossings`、`per_route_crossings["559"]` |
| P95（单线路） | **9.0**（口径：647 条有交叉线路） | `[F]/validation.json` `counts.per_route_crossing_distribution.p95`；[H] §1.2 L40-42 |
| 均值（单线路） | **3.965997**（= 2×1283/647） | `[F]/validation.json` `counts.per_route_crossing_distribution.mean` |
| 中位数（单线路） | **3.0** | 同上 `median` |
| 另一口径：全部 1024 条 | P95 = **8**，均值 = **2.505859375** | `[E]/01_audit/inventory.json` `crossings.per_route.p95/mean_over_all`（`mean_over_with_crossings=3.965996909`） |
| 总波导长度 | **156597.221522 mm** | `[F]/validation.json` `counts.total_length_mm`；`[F]/validator_report.md:23` |
| 最小真三维净距 | **0.062212557 mm**（要求 ≥0.05） | `[F]/validation.json` `counts.min_3d_clearance_mm` |
| 最小平面弧半径 | **15.0 mm** | `[F]/validation.json` `counts.min_flat_arc_radius_mm` |
| 最小过渡采样半径 | **14.99999998 mm** | `[F]/validation.json` `counts.min_transition_sampled_radius_mm` |
| transition 总数 | **1950** | `[F]/validation.json` `counts.transitions`；`inventory.json` `routes.transitions.total` |
| 平面弧基元总数 | **1848** | `[F]/validation.json` `counts.flat_arc_count` |
| direct / non-direct / native | **92 / 932 / 36**（native: mid transitions 86、excursions 43） | `[F]/validation.json` `counts.direct_routes/non_direct_routes/native_routes/mid_transitions/excursions` |
| 可变平面 body 数 | **1110** | `[F]/validation.json` `counts.body_flats`；`[E]/02_engine/vbr/tasks.py:34-35` `EXPECTED.movable_parts` |
| 人工 U 结构 | 368 条 / 0 mismatch | `[F]/validation.json` `counts.manual_route_count/manual_geometry_mismatch_count` |
| 最小同层非交叉中心线 | **0.086853441 mm** | `[F]/validation.json` `counts.min_non_crossing_centerline_mm` |
| 独立验证结论 | **PASS，0 violations**；一致性测试 **7/7** | `[F]/validation.json` `validation_pass=true/violation_count=0`；`[F]/validation/validator_consistency_tests.json` `all_passed=true`（含 49 µm 拒收、R14 拒收、1e-3 位置不连续拒收、平面重叠拒收） |
| 验证器模块 | `four_side_1024.fanout1024.native3d.validate_native3d` | `[F]/validation.json` `validator`；`[F]/BEST_VALID.json` `validation.validator` |
| `routes_l3d.json` SHA-256 / 字节数 | **`35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753` / 3790572** | `[F]/SHA256SUMS.csv` 行 `routes_l3d.json`；本审计独立复算一致（§7.3） |

### 1.3 通往 1283 的阶段曲线

来源：`[H]` §2.1（L117-132，机器表为 `[S]/…/12_reports/final_metrics.json` `stages[]`；该表被 [H] §2.5 认定为权威口径）。每一阶段都独立验证 PASS。

| 阶段 | routed/failed | crossings | 备注 |
|---|---:|---:|---|
| S03 冷启动初始（multi-arc ON） | 1024 / 0 | **12338** | 起点 |
| S04 退火 + E5 联合修复 | 1024 / 0 | **3275** | −9063 |
| S05 Native-3D Phase 1 | 1024 / 0 | **3103** | |
| S06 Native-3D Phase 2 | 1024 / 0 | **3061** | |
| S07 G1→G2a→G2b→G3 | 1024 / 0 | **1395** | G4 共同起点 |
| S08 G4c-free（最佳独立臂） | 1024 / 0 | **1322** | |
| S08 链环 2（从 link1 重跑 G4c） | 1024 / 0 | **1309** | |
| **S08 链环 4（最终最好）** | 1024 / 0 | **1283** | 本基线 |
| **S10 冻结交付（= 链环 4 副本）** | 1024 / 0 | **1283** | `[F]/` 的来源 |

结论：**本实验冻结在「1283」这一环**，即 G4 渐进链的第 4 环；该环的前身是 12338 的冷启动解，经 5 个阶段降为 1283。任何「多圆弧/可变半径 vs 简单弧」的因果对照不能直接与 12338 比，只能与本基线比（[H] §2.4、§3.8）。

### 1.4 1283 的合法性边界（关键）

- **原 ≥5° D56 规则下完全合法**：`[F]/validation.json` `violation_count=0`、`checks` 全部通过、`violations=[]`；同层交叉被显式计数而非抑制（`[F]/process_rules.json:14`）。
- **不是 45° 合法解**：304 次交叉 <45°，最小角 5.153763467°（距离 5.0° 门槛只有 **0.153763°**）。本审计从 `[F]/crossing_stats.json` 的 1283 条 `crossing_events[*].angle_deg` 复算：`<5°=0、<10°=17、<15°=78、<30°=161、<45°=304、<60°=575、<90°=1147、=90°=136`，中位数 **63.256316°**，均值 **55.898254°**（与 `[E]/01_audit/inventory.json` `crossings.recount.angle_thresholds` 及 [H] §4.1 L282-299 一致）。
- **逐层交叉分布**（`[E]/01_audit/inventory.json` `crossings.per_plane`，20 层全部与 published 匹配，`matches=true`）：L2 2、L3 25、L4 0、L5 4、L6 102、L7 79、L20 73、Z1 76、L8 70、L9 97、L10 81、L11 81、L12 48、L13 45、L14 72、L15 96、L16 69、Z2 89、L17 97、L18 77，合计 1283。
- **G5/G6/G7 对照**：G5 交付 4136 交叉、残余 51 次 <45°、`G5_ANGLE45_VALID_PASS=false`；G6 4578 交叉、0 次 <45°（首个 45° 合法解）；G7 4353 交叉、0 次 <45°（固定层，推荐）。**G4/1283 只能作为「原规则合法基线」，不能作为 45° 合法基线**（[H] §4.2-§4.6）。

### 1.5 冻结副本的元数据差异（必须随引用披露）

| 文件 | 磁盘实际 | 清单记录 | 结论 |
|---|---|---|---|
| `BEST_VALID.json` | **1751 B / `becea775…716b`** | `[F]/SHA256SUMS.csv` 记 1751 B/同哈希（匹配）；`[F]/SHA256.json` 记 **1441 B / `1e2674df…31340`**（不匹配） | 新实验重生成的增强版元数据；几何/验证数据仍逐字节冻结（[H] §5.3 L468） |
| `SHA256SUMS.csv` | **1081 B / `34fed93b…cea1`** | 其自身行记 **990 B / `08dbeaeb…ad6a`** | **自引用哈希不一致**；`[E]/01_audit/audit_hash_check.csv` 已如实记 `matches_frozen_manifest=False` |
| `validation.json` | 56993 B / `b6526b6d…367` | `SHA256SUMS.csv` 匹配 | `validation.json` 内 `routes_file_sha256=d407a88e…` 指向**源运行目录**的另一次序列化，不是本副本 `35d7ebed…`（[H] §1.2 L59） |

**对外引用一律使用 `35d7ebed…b90753`**；`d407a88e…` 只能与「`10_best_valid/validation.json` 指向源路径」这句话一起出现。

---

## 2. 物理与工程约束的冻结清单

| 约束 | 冻结值 | 证据 |
|---|---|---|
| 连接 / 端口 | **1024 条连接 / 2048 个端口**（每条两个 endpoint，位置+内向切向固定） | `[F]/validation.json` `counts.records=1024`；`[E]/01_audit/inventory.json` `connectivity.routes/ports`；`[E]/01_audit/extract_baseline.py:171-215` |
| 玻璃板 | **150 × 150 × 1 mm**，z ∈ [−0.35, +0.65] | `[R]/four_side_1024/fslw/config.py:11`；`[R]/…/reheight21/validate21.py:118-120`；`[F]/process_rules.json:4-8` |
| 物理高度 | **20 个**（18 主体 + 2 接口），z = −0.325 … +0.625，**节距 50 µm** | `[F]/process_rules.json:11,38-58`；`[F]/layer_planes.json` `body_planes/interfaces/plane_order`；`[F]/validation.json` `counts.min_route_layer_pitch_mm=0.04999999999999993` |
| 接口高度 | **z1 = +0.025 / z2 = +0.525**（20 层模型下，L19 被删、整体 +0.025 mm） | `[F]/process_rules.json:9-10,31-34,73-86`；`[F]/layer_planes.json` `interfaces` |
| 波导宽度 | **0.05 mm** | `[F]/process_rules.json:36`；`[R]/…/fanout1024/common.py:52`；`[R]/…/fslw/config.py:12` |
| 同层边缘间距 | **0.03 mm** | `[R]/…/fanout1024/common.py:53`；`[R]/…/fslw/config.py:13` |
| 同层净空（中心线） | **0.08 mm**（= 0.05 + 0.03，D56 原规则） | `[F]/process_rules.json:13-14`；`[R]/…/fslw/config.py:14`；`[R]/…/fanout1024/layer2d.py:85` |
| 真三维净空 | **0.05 mm**（实测最小 0.062212557） | `[F]/process_rules.json:12,18`；`[R]/…/fanout1024/common.py:51`；`[F]/validation.json` `counts.min_3d_clearance_mm` |
| 最小弯曲半径 | **15.0 mm**（`min_bend_radius_mm: 15.0`） | `[F]/process_rules.json:15-16`；`[R]/…/fanout1024/common.py:55` |
| 弧弦高 sagitta | **0.0005 mm** | `[R]/…/fslw/config.py:22`；`[R]/d56/index.py:114`（默认参数）；`[R]/conflicts.py:326` |
| 最小交叉角 | **5.0°**（严格小于 5° 非法，恰好 5° 合法） | `[R]/…/fslw/config.py:23`；`[R]/d56/index.py:45,126,357-358`；`[R]/…/fslw/validate_fslw.py:71` |
| 接口层路由规则 | 目标高度 = 自身接口高度 ⇒ DIRECT（0 transition、无 lead、接口高度上的 flat body） | `[F]/process_rules.json:72`；`[F]/layer_planes.json` `interface_planes` |
| 数据性质 | `unconfirmed_simulation`；`formal_acceptance_allowed=false` | `[F]/physical_layer_stack.json` `provenance/formal_acceptance_allowed` |

**冻结边界（本实验只改 2D body 几何）**：整条 Z 结构——fanout（S 曲线换层）、1950 条 transition、1864 条 first/last flat lead、1024 连接、2048 端口位姿、20 个物理高度与层分配、板/工艺规则——全部保持不变（`[E]/02_engine/vbr/tasks.py:1-24` 模块 docstring；`[E]/02_engine/vbr/experiment.py:375-412` `assemble_routes` 只替换 movable flat part 的 primitives）。冻结 transition 的半径全部恰为 15.0 mm（`inventory.json` `routes.transitions.radius_mm=[15.0]`）。

---

## 3. R=15 mm 在代码中的确切作用

### 3.1 (a) 15 mm 作为**硬固定半径**：具体代码位点与执行语义

| 位置 | 内容 | 执行什么语义 |
|---|---|---|
| `[R]/…/fanout1024/common.py:55` | `MIN_BEND_RADIUS_MM = 15.0` | 名字带 MIN，实际是上游字面量；写入 `process_rules`（`common.py:306-308`） |
| `[R]/…/fanout1024/layer2d.py:81` | `R15 = float(C.MIN_BEND_RADIUS_MM)`（**import 期冻结的模块全局**） | 2D body 全部候选族只用这个 `R15`；函数无 `radius` 参数 |
| `[R]/…/layer2d.py:609-618` | 24 个候选族的分配表 | `U_QUARTER_PAIR`、`U_SHORT_SHIFT`、`U_R15_LIBRARY`、`OPP_*`(10)、`ADJ_*`(11) 等 |
| `[R]/…/layer2d.py:687,805,814,826,847,906` | `2*R15` / `4*R15` 放置算术 | 下界/上界/预算：如 `U_QUARTER_PAIR` 要 `u≥2R`（687）、`OPP_Z` 要 `u≥2R`（805）、`OPP_S2_SPLIT` 只在 `u<4R`（826）、`OPP_Z2_SAME` 要 `u≥4R`（906） |
| `[R]/…/layer2d.py:961,1005,1037,1054,1070` | `3*R15` | `ADJ_DOWN_LOOP/ADJ_Z_TURN/ADJ_Z_TURN_LEFT/ADJ_UP_LOOP/ADJ_SIDE_LOOP` 的位移下界 |
| `[R]/…/layer2d.py:1019`、`873`、`1090` | `5*R15`、`4*R15`、`4*R15` | `ADJ_Z2_TURN` 需 `|bx|≥5R`；`OPP_DETOUR` 需 `by≥4R`；`ADJ_SHIFT2_TURN` 需 `|R−bx|<4R` |
| `[R]/…/layer2d.py:1196-1197` | `_move_path_ext(..., radius=R15)` | 图元构造器其实已 R 参数化，只是调用点写死 |
| `[R]/…/layer2d.py:2154,2164` | `footprint_mm(dz_mm, radius=R15)`、`synthesize_landings(..., radius=R15)` | 接受 radius 参数，但**默认值在 import 时冻结** |
| `[R]/…/layer2d.py:1157` | `abs(prim['radius'] - R15) > 1e-9 → 'arc_radius_mismatch'` | 平面弧**精确相等**自审计 |
| `[R]/…/layer2d.py:1408,1842,1931` | `_LayerRouter.__init__` / `route_layer` / `route_all_layers` | 入口**没有 radius 参数**（改 R 必须改常量并重新 import） |
| `[R]/…/fanout1024/fanout.py:69` | `RADIUS_MM = 15.0`（**独立字面量**，不来自 common） | 3D fanout/transition 半径 |
| `[R]/…/fanout.py:285-291,398,406-407` | `make_transition(..., radius=RADIUS_MM)` | S 曲线显式传 15 |
| `[R]/…/fanout.py:949-950` | `if RADIUS_MM < 15.0: raise` | **只阻止减小，不阻止增大**（增大/改常量仍走同一代码） |
| `[R]/…/fanout.py:1407-1410` | `radius_15 = |radius−RADIUS_MM|≤1e-12`；`min_radius_ok = 采样曲率 ≥ RADIUS_MM−1e-6` | transition 声明半径**精确相等**；混半径 transition 直接失败 |
| `[R]/…/native3d/common.py:50,54` | `R15 = 15.0`；`SHADOW_MM = sqrt(2·R15·0.05)=1.2247` | native-3D 共享常量；推导量随 import 冻结 |
| `[R]/…/native3d/transition.py:11,15,27,35,101,163` | `R15 = float(N.R15)` 及各函数默认参数 | native-3D 双弧 S 的默认半径 |
| `[R]/…/xyzrouter/route_builder.py:28` | `R15 = float(C.MIN_BEND_RADIUS_MM)` | G2 引线吸收的半径 |
| `[R]/…/fanout1024/run_all.py:239,505,508,519,1389` | `abs(radius − 15) > 1e-6 → 'radius_not_15'`；显式传 `C.MIN_BEND_RADIUS_MM` | **精确相等**验收 |
| `[R]/…/reheight21/validate21.py:116-117,1235-1239,1248-1252` | `R15_MM=15.0`；平面弧 `abs(radius−15)>1e-6` 报 `flat_arc_radius_not_r15`；transition 声明半径同精确检查 | 独立验收器精确相等 |
| `[R]/…/native3d/validate_native3d.py:130,136` | `R15_MM = 15.0`；`TOL_RADIUS_MM=1e-6` | 冻结验证器复用同一 R15 |
| `[R]/…/validate_final.py:69-70,936-938,947-949,959` | `R15_MM=15.0`；平面弧/transition 声明半径精确相等；采样曲率 `≥15−1e-6` | 独立终验 |

**结论**：「MIN_BEND_RADIUS_MM」的语义是**固定半径族**而不是下限族。本仓库中平面弧不存在「R≥15 即可」的通过路径（[U] §1.6 L218-225）；这也是为什么「可变半径」不能靠改一个常量完成，必须替换几何生成与族验收逻辑（本实验的做法见 §6）。

### 3.2 (b) 15 mm 作为**最小允许半径**：只有 ≥ 检查的位置，以及为什么这不够

| 位置 | 语义 | 为什么不够 |
|---|---|---|
| `[R]/…/geometry.py:347-383` `validate(..., min_radius=5.)` → `radius_below_minimum`（382-383） | 通用几何核：`r < min_radius−1e-8` 报错 | 这是**库函数**，调用方才决定 `min_radius`；1024 主线的层 router 不经过它，且默认 5.0 |
| `[R]/…/fslw/geom.py:70-77` `canonical_validate(..., radius)` → `min_radius=radius` | fslw 族构造器内部下限检查 | fslw 是历史 **R≥40 2D** 分支（§3.4），不驱动 1024 主线 |
| `[R]/…/r15/u_geometry.py:332-345` `_validate(..., min_radius=radius)` | R15 U 型库的下限检查 | 只覆盖 U 族，非主线全里程 |
| `[R]/…/fanout.py:1803-1805,1832-1844` `radius_audit.min_radius_ge_15`、`min_radius_required_mm=RADIUS_MM−R15_TOL_MM` | **唯一在 1024 主线上的「≥」语义**：3D transition 采样曲率 ≥ `RADIUS_MM−1e-6` | 但同一审计的 `radius_15`（1407-1409）要求声明半径**精确等于** `RADIUS_MM`；且 `RADIUS_MM` 是字面量 15。R>15 的 transition 仍会被拒 |
| `[R]/…/d56/index.py:114-146` | D56 索引 | **完全不检查半径下限**（radius-agnostic，§4.2） |
| 3D 采样曲率下限：`validate21.py:1262`、`validate_final.py:959`（`<15−1e-6` 报 `transition_true_3d_radius_below_r15`） | 只对 transition 的**采样曲率**做下限 | 仍是字面量 15 的下限，无法表达「本轮目标半径 R0」 |

**口径澄清**：本仓库 `fslw/validate_fslw.py` 中**不存在**名为 `radius_audit` 的函数（本审计检索确认）；带 `radius_audit` 字段的是 1024 主线的 `fanout.validate_selected`（`fanout.py:1832-1844`），其 `min_radius_required_mm` 直接写成 `RADIUS_MM − R15_TOL_MM`（`RADIUS_MM=15.0`，`R15_TOL_MM=1e-6`，`fanout.py:69,89`）。因此「`min_radius_mm >= R`」这类下限语义在本仓库**只覆盖 3D transition 采样曲率，且 R 恒等于字面量 15**。

**不够的根因**：1024 主线的族/验收层仍按「精确等于 15」判（§3.1 表下半），真正只有下限语义的地方要么在历史 fslw/U 库里，要么绑死字面量 15。因此「把 R15 当 minimum 用」在本仓库**今天不能产生一个 R>15 的合法平面布局**；必须新增「按各自半径分别校验」的族验收逻辑（§5.4）。

### 3.3 (c) 去重后的死常量与重复字面量

`[U]` §1.7（L227-250）给出全仓库与半径有关的字面量清单。本审计复核了三处**死常量**（定义后无引用）：

| 位置 | 常量 | 状态 |
|---|---|---|
| `[R]/…/fanout1024/common.py:56` | `R15_MM = 15.0` | 本审计检索：全文件仅 1 处出现（定义行）→ 死常量 |
| `[R]/…/xyzrouter/route_state.py:18` | `R15 = 15.0` | 仅 1 处出现 → 死常量 |
| `[R]/…/xyzrouter/g7/engine.py:37` | `R15 = 15.0` | 仅 2 处（docstring + 定义）→ 死常量 |

仍在使用的重复字面量（改一处不会同步其它）：`layer2d.py:81`、`fanout.py:69`、`native3d/common.py:50`、`route_builder.py:28`、`validate21.py:116`、`validate_native3d.py:130`、`validate_final.py:69`、`motion_primitives.py:20`、`coldstart20/model20.py:133`、`reheight21/model.py:102`、`fslw/config.py:20`（默认 40）等（[U] §1.7）。**这正是「静默失效」风险来源**：改半径必须同时改/注入这些点位并重新 import，否则出现「R 已改、某模块仍按 15 判」。

### 3.4 (d) 独立的 fslw R=40 legacy 机制与 `FSLW_PROCESS_RADIUS_MM`

- `[R]/four_side_1024/fslw/config.py:1-6`：模块 docstring 明说这是 **FSLW R≥40 mm 历史实验**的工艺约定，不是已确认制造参数。
- `config.py:15-21`：`_ENV_RADIUS_MM = os.environ.get('FSLW_PROCESS_RADIUS_MM')`；`RADIUS_MM = float(env) if env else 40.0`；`FIXED_RADIUS_40MM = |RADIUS_MM−40| ≤ 1e-12`。**环境变量只在 import 期读**，用途是让 `multiprocessing` spawn 的子进程重新 import 时绑定同一半径（[U] §1.5 L139-171）。
- `FIXED_RADIUS_40MM` 的真实语义是「本轮是否等于历史 R40 固定弧轮」的**轮次标签**，不是几何谓词；`process_record()` 把它与 `radius_note='all arcs are exactly R=… (fixed-radius family)'` 一起写进产物（`config.py:81-116`）。
- `fslw/geom.py:1-12` 明写「R≥40 mm D56 path geometry」「the radius is never reduced below config.RADIUS_MM」「A 40 mm radius consumes a 40×40 mm square per turn on a 150×150 mm board」。
- `fslw/validate_fslw.py:64-72` 独立重写验收器默认 `RADIUS=40.0`、`MAX_HALF_WINDOW=4.0`、`MIN_CROSS_ANGLE_DEG=5.0`，带 `--radius` CLI 覆盖（[U] §1.5 L180-184）。

**为什么它不碰 1024 主线**：1024 主线的半径由 `fanout1024` 的独立字面量决定——`fanout.py:285-291/398/406-407` 显式传 `radius=RADIUS_MM=15.0`；`layer2d.py:81` 取 `common.MIN_BEND_RADIUS_MM=15.0`；`native3d/common.py:50` 自带 15.0。`FSLW_PROCESS_RADIUS_MM=15` 只影响旧 fslw/2.5D 分支的默认参数（`v2opt/candext.py:34` 的 `R = C.RADIUS_MM` 在 import 时求值，但主线 `layer2d.py:1197` 显式传 `radius=R15` 覆盖它）。**仅设环境变量不会改变 1024 几何**（[U] §1.1 L39-42、§6.2 L762-765）。

### 3.5 (e) 两套 transition/fanout 半径机制与不同 footprint

| 机制 | 载体 | 半径如何进入几何 | footprint 结构 |
|---|---|---|---|
| **2D 平面 body 的转弯** | `layer2d.py` 四分之一弧 + 两弧 short-S；构造器 `v2opt/candext.move_path`（`radius=`） | 90° 弧半径 = R；short-S 由 `theta=acos(1−|shift|/(2R))`、纵向推进 `2R·sinθ` 决定（`layer2d.py:204-207`；`fslw/geom.py:81-115`） | 一个 90° 转弯在板面上占 **2R×2R**：R15 = 30×30 mm = 900 mm²，R20 = 1600 mm²，R40 = 6400 mm²（推导 `(2R)²`；「R 的方形占用」机制见 `[R]/…/fslw/geom.py:9-12` 的「40 mm radius consumes a 40×40 mm square per turn」） |
| **3D 两弧 S 换层（fanout/native-3D）** | `fanout.make_transition` → `fsd25d.path3d.make_transition`（`radius=`）；`native3d.transition.make_s_curve` | 水平 footprint `F(dz)=2R·sin(acos(1−|dz|/(2R))) = sqrt(4R|dz| − dz²)`（`native3d/transition.py:15-24`；`layer2d.py:2154-2161`；`fsd25d/path3d.py:164-189` 见 [U] §2.1） | 随 **√R** 增长：`|dz|=0.05 mm` 时 F = 1.7313（R15）→ 1.9994（R20）→ 2.8280（R40）→ 3.4637 mm（R60）（推导，本审计数值复算）；transition 的“shadow” `SHADOW_MM=sqrt(2R·0.05)=1.2247`（R15，`native3d/common.py:54`） |

两者成本结构不同：**2D body 的板面占用 ∝ R**（平方增长），**3D S 的横向 footprint ∝ √R**（亚线性）。本实验只改前者（Z 结构冻结），后者仅在「如果允许 transition 也变半径」的情景分析中出现（§5.1）。

---

## 4. 哪些几何结构本身已经支持可变半径

### 4.1 已带 `radius=` 参数的 API（可直接复用）

| 文件:行 | 函数 | `radius=` 语义 |
|---|---|---|
| `[R]/…/fslw/geom.py:70` | `canonical_validate(..., radius=None)` | `None→C.RADIUS_MM`；转 `geometry.validate(min_radius=radius)` |
| `[R]/…/fslw/geom.py:81` | `short_s(start, travel, shift, radius=None)` | 两弧半径，`|shift|<2R` |
| `[R]/…/fslw/geom.py:119,134,147,161,167,174,210,248,255` | `staircase` / `opposite_path` / `opposite_tracks` / `adjacent_l` / `adjacent_z3` / `adjacent_turn_shift` / `adjacent_shift_turn` / `adjacent_z5` / `adjacent_left_y` | 均 `radius=None` |
| `[R]/…/geometry.py:39,107,347` | `fillet_polyline(radius)` / `dubins(radius)` / `validate(min_radius=)` | 半径参数化 |
| `[R]/…/v2opt/candext.py:71-113` | `move_path(p, heading, moves, radius=None)` | `'Q'` 用 radius 建弧、`'S'` 调 `geom.short_s(..., radius)`；`None→R=C.RADIUS_MM`（调用时读，:79） |
| `[R]/…/native3d/transition.py:15,27,35,101,163` | `transition_footprint/transition_theta/make_s_curve/build_excursion/excursion_from_prims` | 均 `radius=R15`；默认值在 import 冻结 |
| `[R]/…/fsd25d/path3d.py:164,174,223,283` | `transition_theta/make_transition/place_transitions/build_route3d` | 默认 `CFG.RADIUS_MM`（import 冻结） |
| `[R]/…/fanout1024/layer2d.py:2154,2164` | `footprint_mm(dz_mm, radius=R15)` / `synthesize_landings(..., radius=R15)` | 接受 radius，调用方传 |
| `[R]/…/r15/u_geometry.py:100,352,392,468,529` | `resolve_radius/min_feasible_separation/u_reachability/u_candidates/u_candidate_families` | `radius=None`（[U] §2.2） |

**注意**：上表多数默认值是**import 期求值**的；在 profile 之外改 R 必须在 import 前改环境/常量或每次显式传参（[U] §2 开头 L267-271）。

### 4.2 D56 primitive set 与索引是 radius-agnostic 的

- `[R]/d56/index.py:78-79`：`prepare(primitives)` → `conflicts._make_primitive`，只读 primitive 自带的 `center/radius/start_angle/sweep`。
- `[R]/conflicts.py:99-132`：`_make_primitive` 从字典读 `radius`，校验端点自洽；**没有**任何固定 R 常量。
- `[R]/d56/index.py:114-146`：`D56Index` 的构造参数只有 width/gap/sagitta/cell/min_cross_angle/crossing_policy/max_half_window——**没有半径**。
- 弦近似步长由 `sagitta/radius` 动态计算（`conflicts.py:367-369`），因此任意半径都不需要改索引。
- 结论：**D56 碰撞/交叉层对任意半径成立**；R>15 的拒收发生在单路线族验收层（§5.4），不是这里（[U] §3.6 L582-585）。

### 4.3 冻结 1110 条 body 链 100% 分解进 move grammar

- grammar：`('L', None)` 自由直线、`('Q', ±)` 四分之一弧、`('S', shift)` 两弧 short-S、`('H', ±)` 两个同向四分之一弧；`decompose()` 还识别相邻反向四分之一弧 `('X', ±)`（`[E]/02_engine/vbr/patterns.py:355-430`）。
- 本审计按 `02_engine/selftest_geometry.py:56-126` 的同一算法**独立复跑**（只读，Python 3.10.11 + numpy 2.2.6，未 import 工程包）：
  - **分解：1110/1110 成功，0 失败**；
  - 语法定量使用：含 Q 的 body **829** 条、含 S **199** 条、含 X **14** 条、含 H **0** 条；纯直线 body **118** 条；
  - 最常见的 pattern（按出现次数）：`L|q+|L` 182、`L|q-|L|q-|L` 178、`L|q+|L|q+|L` 162、`L|q-|L` 152、`L` 113、`S|L` 58、`L|S|L` 35、`L|q-|L|q+|L` 27、`L|S|S|L` 22、`q+|L|q+` 22、`L|S|S` 20。
- **R=15 精确回代**：同一复跑对 1110 条链重新求解+渲染后与冻结位姿比较，**1110/1110 闭合 <1e-7 mm，最大闭合差 8.526513e-14 mm**；E1 的 R15 控制件与冻结 payload 比对，最大端点差同为 **8.526513e-14 mm**，2974 个 flat part 的端点全部一致（其中 16 条弧的 `start_angle` 相差 −2π、端点完全一致，属等价表示），弧半径偏差 0（§7.2）。
- 含义：**半径可变性可以在不改变 grammar 的前提下实现**——同一 move 序列，弧半径作为渲染参数；`('S', shift)` 组内的两弧保持同一半径，不同 move 组可不同半径（§6.3）。

### 4.4 纯 rescale 可行性的量化（本审计独立复跑 + E1 落盘复核）

「纯 rescale」= 冻结拓扑（同一 move pattern）+ 同一 A/dA/B/dB 位姿，只把该 body 的所有弧半径改成 R，重解直线长度并渲染；再做 `chain_errors`（位置/切向连续、半径下限、板内、自交）检查。

| R (mm) | 纯几何可放大（/1110） | D56 合法 rescaled（E1） | 修复成功 | 最终 routed | failed | 失败主因（E1 归因） |
|---:|---:|---:|---:|---:|---:|---|
| 15.0 | **1110（100%）** | 1110 | 0 | 1110 | 0 | — |
| 17.5 | **1068（96.22%）** | 1036 | 45 | 1081 | 29 | solve 不可解 42（负直线长 32 + 闭合超定 10）；D56 冲突 32 |
| 20.0 | **973（87.66%）** | 945 | 75 | 1020 | 90 | solve 不可解 137；D56 冲突 28 |
| 25.0 | **851（76.67%）** | 821 | 109 | 930 | 180 | solve 不可解 259；D56 冲突 30 |
| 40.0 | **621（55.95%）** | 611 | 46 | 657 | 453 | solve 不可解 489；D56 冲突 10 |
| 50.0 | **577（51.98%）** | 561 | 41 | 602 | 508 | solve 不可解 533；D56 冲突 16 |

- 来源：纯几何列 = 本审计按 `selftest_geometry.py:96-126` 算法独立复跑（结果 1068/973/851/621/577，与任务口径一致）；其余列 = E1 各半径 `03_experiments/E1_fixed_radius/R0xx/layout_summary.json` 的 `summary` 与 `rescale[]`（`rescaled_bodies/repaired_bodies/failed_bodies` 逐平面求和；`rescale.reasons` 聚合）。**E1 的「D56 合法 rescaled」依赖其确定性放置顺序**（同一 R 的 `rescale.reasons` 逐平面可用，但更换顺序可能略变）。校验恒等式：D56 合法 + 修复成功 + failed = 1110（如 R17.5：1036+45+29=1110）。
- **所有纯 rescale 失败都是 pattern 线性求解失败（`negative_straight_length` / `closure_overdetermined`），没有一条是越板或自交失败**；即几何瓶颈是「冻结拓扑在更大半径下无法用非负直线段闭合位姿」，不是板边界。
- D56/几何侧原因分布（E1 `rescale.reasons` 聚合，键名→数值）：R17.5 `negative_straight_length=32, spacing=12, tangent_touch=12, closure_overdetermined=10, double_cross=8`；R20 `negative=127, double_cross=13, closure=10, tangent_touch=10, spacing=5`；R25 `negative=249, double_cross=15, closure=10, spacing=8, tangent_touch=7`；R40 `negative=479, closure=10, tangent_touch=5, spacing=3, double_cross=2`；R50 `negative=523, double_cross=9, spacing=6, tangent_touch=1`。
- 含义：**R17.5–R20 仍可保持绝大多数体链的冻结拓扑（96.2% / 87.7%）**，R25 降到 76.7%，R40 以后不足 56%；这为「可变半径」提供了清晰的可行性窗口，也说明大半径必须允许重构 body（本实验 E2 起使用半径策略，见 `03_experiments/run_e2_variable_radius.py:8-18`）。

---

## 5. 增大半径会影响哪些几何生成与冲突检测机制

### 5.1 fanout footprint 与 landing 位姿

- 公式：`F(dz)=sqrt(4R|dz| − dz²)`（等价于 `2R·sin(acos(1−|dz|/(2R)))`；`[R]/…/native3d/transition.py:15-24`、`[R]/…/layer2d.py:2154-2161`，推导见 [U] §3.2 L421-424）。
- 冻结 transition 实测：1950 条、半径全 15.0、`dz` 共 18 个非零档（±0.05…±0.45）；**总 footprint = 6110.183756755 mm**（`[E]/01_audit/inventory.json` `routes.transitions.total_footprint_mm`，与 [U] §3.2 一致）。
- 若 transition 半径也放大（**本实验冻结 Z，故不触发**，仅作敏感性）：R20 **7058.632**、R25 7893.935、R30 8648.939、R40 **9989.194**、R50 11169.775、R60 **12236.982** mm（[U] §3.2 L426-434；平均 3.1334→6.2754 mm，单条最大 5.1766→10.3826 mm）。
- 影响链：landing `A = P + (lead + footprint)·d`、`B = P + (lead + footprint)·d`（`layer2d.py:2164-2174`；`[E]/02_engine/vbr/tasks.py:365-379` 的 E4 重算路径），所以 transition 半径增大会让 2D body 端点整体内移、压缩可用板深；而 lead 候选最大仅 `16.0 mm`（`fanout.py:72`），不能无限补偿。

### 5.2 板面死亡阈值：|bx| ≥ 2R / 3R / 4R / 5R

板为 150×150 mm（`fslw/config.py:11`；`common.py:352-354`），所以「需要 ≥ nR 的位移」在某 R 以上**永远不可行**：

| 阈值 | layer2d 使用位置 | 死亡条件（位移 <150 mm） | 对 R 的后果 |
|---|---|---|---|
| `2R` | 687,805,814,826,847,906（下界族/上界族并存） | R=75 时 2R=150 | 下界族在 R≥75 后不可用；上界族（`u<2R`）反而覆盖更大位移 |
| `3R` | 961,1005,1037,1054,1070（`ADJ_DOWN_LOOP/ADJ_Z_TURN/ADJ_Z_TURN_LEFT/ADJ_UP_LOOP/ADJ_SIDE_LOOP`） | **R=50 时 3R=150** | R≥50 后这批 3R 下界族在板上永不可行 |
| `4R` | 826,847,873,906,1090（`OPP_S2_SPLIT`、`OPP_S_Z`、`OPP_DETOUR`、`OPP_Z2_SAME`、`ADJ_SHIFT2_TURN`） | **R=37.5 时 4R=150** | R≥37.5 后 `OPP_DETOUR/OPP_DETOUR_BACK/OPP_Z2_SAME` 永不可行；`u<4R` 上界族覆盖更大位移 |
| `5R` | 1019（`ADJ_Z2_TURN`） | **R=30 时 5R=150** | R≥30 后 `ADJ_Z2_TURN` 永不可行 |

- 同侧 U 型可达性另有直接公式：`min_feasible_separation = 2R`（R15=30 mm、R40=80 mm；`[R]/…/r15/u_geometry.py:352-360`，[U] §3.1 L401-406）。
- **方向相反**：上界族（`U_SHORT_SHIFT`、`OPP_SHORT_S`、`OPP_S2_SPLIT`、`OPP_S_Z`、`ADJ_SHIFT_TURN`）在 R 变大后覆盖更大的位移范围，因此**不能假定「R 越大越差」**，必须逐半径重算族可行性（[U] §3.1 L396-399、§6.8 L787-790）。
- 已有审计的实测代价：同侧端口对可行率 R15（d≥30 mm）**61.6%** → R40（d≥80 mm）**20.5%**（`[U]` §3.2 L442-445 转引 `r15/RADIUS_AUDIT.md` §5；本审计未独立重算，标注为转引）。

### 5.3 D56 角度门与 strict 交叉窗口

- 角度门：`D56Index` 构造时 `min_sine = sin(min_cross_angle_deg)`（`[R]/d56/index.py:126`）；判定 `sine < min_sine → 'tangent_touch'`（非 strict 路径 357-358；strict 路径 677-678）。**交叉角 <5.0° 一律非法，恰好 5.0° 合法**。
- strict 策略（1024 主线用 `crossing_policy='strict'`；调用点见 `[U]` §3.4 L482-499：`layer2d.py:1435-1437`、`fanout.py:642-645`）：
  - `_evaluate_strict`（`index.py:565-794`）先做精确相交/距离，再求每个交叉点沿两条路线各自的「窗口边缘」（`_window_edge`，422-516）；
  - 窗口上限 `cap = min(max_half_window, room)`，`STRICT_MAX_HALF_WINDOW = 4.0 mm`（`index.py:47,116,436`）；在 cap 内始终未离开 0.08 mm 净空带 ⇒ `crossing_window_excessive` 整体拒绝（732-736）；
  - 直线-直线交叉窗口半宽取 `clearance + margin`（715-719）；窗口叠加 ⇒ `crossing_window_overlap`（758-770）；其它拒绝：`overlap`、`double_cross`（664）、`endpoint_touch`（628/683）。
- **增大半径的影响（常量推导，[U] §3.4 L501-515）**：
  1. 4 mm cap 在 **R≳100 mm** 时开始成为硬上限（曲率离开净空带变慢）；
  2. 更早生效的是角度门：对「弧向对方弯曲」的浅角交叉，窗口可闭合要求 `R ≥ 0.16/sin²θ`；对 5° 即 **R≥21.0 mm**。R=15 时该几何的等效最小角升到 `asin(sqrt(0.16/15))≈5.93°`；R≥21.06 mm 后回到 5.0° 硬门（[U] §3.4 L508-512、§6.14 L813-818）。本实验半径含 17.5/20 mm，仍处在这一「等效角升高」区间，必须重算 `tangent_touch`/`crossing_window_*` 计数。
- `SAGITTA_MM=0.0005` 在 D56 索引里的作用**只是 1 µm 数值余量**（`_window_margin = 2*sagitta`，`index.py:136`，加到窗口边缘 718/737）；它**不需要随 R 缩放**。另一处 `sagitta`（`conflicts.py:367-369`、`geometry.py:190-212`）是弦高采样预算：R 增大只让每 90° 弧的弦数按 √R 增长（R15→40→60 约 97→158→193，[U] §3.3 L469-478），属体积/性能成本，不是正确性问题。
- **基线余量极小**：最小交叉角 5.153763467°，离 5.0° 门只有 **0.1538°**；17 个交叉 <10°（§1.4）。任何几何变化（含 R 变化）都可能新增 `tangent_touch` 拒绝，即使门槛本身不改。

### 5.4 混半径今天被拒的路径 + 本实验的补充校验

**今天被拒的位置（族验收器，不是碰撞索引）**：

1. `[R]/…/fslw/validate_fslw.py:665-671`：`check_route_primitives(..., radius)` 要求**每条弧半径精确等于单一全局 R**（tol 1e-9），否则 `arc_radius`。
2. `[R]/…/fslw/validate_fslw.py:582-614` `_check_arc_family`：任何非 90° 弧必须与紧邻的另一弧构成合法 short-S 对；`_pair_reason`（543-579）只用**一个** `radius` 校验 `lateral=2R(1−cosθ)`、`longitudinal=2R sinθ`、`theta=acos(1−lateral/(2R))`——两弧半径不同必然至少一项失配。
3. `[R]/…/fanout.py:1407-1410`：transition 的 `radius_15` 要求正/反向 transition 的 `radius_mm` 精确等于 `RADIUS_MM`。
4. `[R]/…/validate21.py:1235,1248`、`validate_final.py:936,947`：平面弧与 transition 声明半径精确 R15。
5. `[R]/d56/index.py` **不做弧族检查**（只做真实几何碰撞/交叉），所以混半径在碰撞层是「可通过」的；被拒发生在单路线族验收层（[U] §3.6 L582-585）。

**本实验补充的校验逻辑**（不改冻结工程代码，在新引擎内实现）：

- `[E]/02_engine/vbr/geometry.py:182-290` `chain_errors(...)`：显式位置连续（217-218）、切向连续（219-224）、**每弧 `radius >= radius_min`（236-237）**、可选的 `radii_uniform`（238-239，本实验默认关闭以允许逐段不同半径）、板内（259-278）、自交（279-289）、精确起终点位姿（247-258）。
- `[E]/02_engine/vbr/patterns.py:52-112` `render(..., group_radii=...)`：按 move 组传半径；弧从当前 cursor/tangent 起算，**相邻弧/组切向连续由构造保证**；`('S')` 组内两弧同半径（§6.3）。
- `[E]/02_engine/vbr/router.py:538-544` `_finish_candidate`：每个候选都跑 `chain_errors(start=A, dA, end=B, end_dir, radius_min=min_radius_mm, board=150)`。
- `[E]/02_engine/vbr/experiment.py:266-326` `audit_layout`：整板逐平面 D56 strict 审计 + 独立解析交叉（`vbr/geometry.py:493-515` `crossings_between`）。
- `[E]/02_engine/selftest_geometry.py:132-170`：同一份冻结布局同时用 D56 strict 索引与独立解析法重数交叉，两边都必须等于 1283。

**为什么这样能绕开「精确相等」**：本实验**不复用** `validate_fslw` 的族验收（它面向历史 2D plane router 的单一全局 R）；新 body 的合法性由「精确位姿闭合 + 每弧 ≥15 mm + D56 strict + 自交/板内」联合判定，等价于把族检查替换为**逐链精确几何检查 + 逐弧半径下限**。这不代表旧族验收器的语义可以忽略，而是本实验显式声明了不同的验收口径（§8.3 引用边界）。

### 5.5 E1 已落盘的纯 rescale 观测（机制证据，不是最终结论）

E1 协议：冻结全部 Z 结构与层分配，只改 movable body 的弧半径；先纯 rescale，不可行/非法者**在同一 R 下**重路由，仍失败则记 FAILED，**不回落 15 mm**（`03_experiments/run_e1_fixed_radius.py:5-20`）。

| R | routed / failed | crossings | 同子集基线 | 匹配增量 | 最小角 (°) | n_lt_45 |
|---:|---:|---:|---:|---:|---:|---:|
| 15.0 | 1110 / 0 | **1283** | 1283 | **0** | 5.153763467 | 304 |
| 17.5 | 1081 / 29 | 1691 | 1260 | **+431** | 5.082821634 | 686 |
| 20.0 | 1020 / 90 | 1981 | 1252 | **+729** | 5.274732379 | 817 |
| 25.0 | 930 / 180 | 2554 | 1156 | **+1398** | 5.003708960 | 1096 |
| 40.0 | 657 / 453 | 1797 | 729（582 路子集） | +1068 | 5.681915394 | 997 |
| 50.0 | 602 / 508 | 1787 | 669（527 路子集） | +1118 | 5.731967965 | 1053 |

来源：`03_experiments/E1_fixed_radius/E1_fixed_radius_comparison.json` `rows[]`（`crossings/matched_*`）与 CSV 同名表。**部分布局的 crossings 不能直接与 1283 比**，`matched_delta` 才是同路由子集的受控对照（`run_e1_fixed_radius.py:15-20,39-54`）。观测含义：纯半径放大在冻结拓扑下会让交叉数上升（浅角/近切结构增多），因此本实验必须把「半径自由度」与「重路由自由度」分开报告，而不能把「半径变大」当成免费改善。

---

## 6. 本实验如何实现可变半径（方法说明）

### 6.1 冻结 Z 结构 + 1110 可变 body / 1864 冻结 lead

- 冻结不变：1024 连接、2048 端口位姿、20 个物理高度、层分配、fanout、1950 条 transition、interface lead、板/工艺规则（`[E]/02_engine/vbr/tasks.py:1-24`）。
- 拆分为：`build_planar_model`（`tasks.py:124-189`）把每条 route 的 flat part 分成 **frozen lead**（non-direct route 的首/末 flat）与 **movable planar body**（其余 flat + 全部 direct route 的 flat）；`movable = direct or not (is_first or is_last)`（`tasks.py:143`）。
- 计数：1024 条 route 共 2974 个 flat part = **1110 movable + 1864 frozen lead**；movable 中 **1003 个落在 body 平面、107 个落在接口平面**（92 条 direct + 15 个 native 中段 body 位于 z=+0.025）。`[F]/validation.json` `counts.body_flats=1110` 与之一致；`tasks.py:34-35` 把 `movable_parts=1110` 写成硬期望。
- 冻结 lead 作为**不可变障碍**进入同一平面 D56 索引：`build_tasks`（`tasks.py:244-251`）把 `entry['frozen']` 一起下发，`PlaneRouter.__init__`（`router.py:327-332`）用 `d56_prepare` 加入索引。因此重路由后的 body 仍须对原 lead 满足同层规则。
- Z 不变的直接证据：E1 R15 输出 `R015p0/assembly.json` `changed_routes=0`；其 `routes_l3d.json` 与冻结 payload 的 route 总长 `156597.221521699` mm、body 总长 `150472.270395148` mm、transition 1950、flat 2974 **完全相同**，逐 route 最大长度差 **0.0**（§7.2）。

### 6.2 精确位姿闭合：线性求解（m 个直线长度 vs 2 个位置方程）

- 一个 pattern 的朝向变化由弧 move 的符号/角度固定，因此**位置**是「各直线段长度」的线性函数：`B − A − D_curves = Σ_j l_j·u_j`（`[E]/02_engine/vbr/patterns.py:11-31`、`curve_displacement` 149-196）。
- `solve_pattern`（`patterns.py:202-259`）：先算 `curves` 位移并校验朝向一致（214-215）；再解 2×m 最小二乘（227-230），要求残差 ≤1e-7（229-230），否则 `closure_overdetermined`；m=0 只能点闭合；m=1 一般超定；**m≥2 且 rank=2 时恒可解**，并给出 `m−2` 维解族（nullspace，231-250）；非负直线长度（252-254）；`info` 记录 `rank/family_dim/pattern_lines/lengths`（255-258）。
- 因此「两段可独立定向的端点」总能被至少两条直线 + 圆弧组精确连接；冻结体链的 `m` 由 pattern 决定。本审计复跑：1110/1110 在 R=15 闭合（最大 8.526513e-14 mm）；放大到 R17.5–R50 时分别有 42/137/259/489/533 条因**非负/超定**不可解（§4.4），这正是 `solve_pattern` 的失败分支。

### 6.3 逐段半径与切向连续

- `patterns.render(pattern, start, heading, lengths, radius, group_radii=...)`（`patterns.py:52-112`）：每段的起点/切向来自上一段的出口；`r = group_radii.get(index, radius)`（74），所以不同 move 组可不同半径；相邻两段在连接点共享同一 cursor 与 heading ⇒ **切向连续 by construction**。
- `('S', shift)` 用 `geometry.short_s(start, travel, shift, radius)`（`geometry.py:582-612`）：两弧同半径、反向扫掠、相切连接；组内不允许两弧不同半径（本实验的 `V4` 策略只在不同 move 组间分配半径，`router.py:197-238`）。
- 渲染后仍要过 `chain_errors` 的切向检查（`geometry.py:215-224`，`ANG_TOL=1e-7`）与 D56 索引的真实几何检查，因此「切向连续」既由构造保证又被独立验证。

### 6.4 15 mm 下限与 no-fallback 规则

- 下限：`PlaneRouter.min_radius_mm` 默认取 `contract['min_bend_radius_mm']=15.0`（`router.py:310-311`；来源 `tasks.process_contract` 84-118，读自 `[F]/process_rules.json:15`）；候选筛选 `[r for r in radii if r >= min_radius_mm−1e-9]`（`router.py:401-403`）；渲染后 `chain_errors(radius_min=self.min_radius_mm)`（`router.py:538-544`；检查位点 `geometry.py:236-237`）。
- no-fallback：E1 协议明写「bodies whose rescaled geometry becomes infeasible or illegal are re-routed AT THE SAME R … no automatic fallback to 15 mm」（`run_e1_fixed_radius.py:11-14`）；`run_rescale` 只把失败的 body 记入 `failed`，不会静默放回 15 mm 几何（`router.py:837-898`；`experiment.py` 的 `failed` 统计 238-247）。
- 同理，`ContinuousPolicy` 的采样也过滤 `r >= 15.0`（`router.py:254-263`）。

### 6.5 复用同一 D56 索引 ⇒ 交叉度量与 1283 完全同口径

- 新引擎的整板审计：`tasks.plane_crossing_audit`（`tasks.py:391-423`）用 `D56Index(width=contract.width_mm, gap=contract.edge_gap_mm, sagitta=contract.sagitta_mm, min_cross_angle_deg=contract.min_cross_angle_deg, crossing_policy='strict')` 逐平面建索引——**与冻结基线 `crossing_stats.json` 的 `crossing_rule="fslw strict D56 audit per physical z"` 同一实现、同一参数**。
- 交叉事件去重/配对规则与冻结口径一致（`key < other` 只记一次，433-441）；`crossing_angle_summary`（`tasks.py:426-461`）给出 crossings/pairs/routes_with/max/P95/min angle/角度分档。
- 独立解析复核：`vbr/geometry.py:493-515` 用闭式线-线/线-弧/弧-弧求交与切向叉积重算交叉角，`selftest_geometry.py:132-170` 断言 D56 计数与解析计数都等于 1283。
- 因此本实验报告的任何交叉数变化都是**同一度量下**的变化；E1 R15 控制行（1110 routed、1283 交叉、1221 对、647 有交叉、max 17、min 角 5.153763467）与冻结基线逐项相同，是这一点的直接证据（§7.2）。

---

## 7. 基线可复现性证据

### 7.1 脚本与精确命令

脚本 docstring 给出的复现命令（照录）：

```text
# 基线清点 + 独立交叉重算 + 冻结位姿提取（只写 01_audit/）
.venv\Scripts\python.exe experiments\variable_bend_radius_1024\01_audit\extract_baseline.py

# 几何核 / grammar 分解 / R=15 回代 / 1283 双重复核 自检
.venv\Scripts\python.exe experiments\variable_bend_radius_1024\02_engine\selftest_geometry.py

# E1 固定半径 sweep（默认 workers=12，radii=15…50，budget=160，pool=48）
.venv\Scripts\python.exe experiments\variable_bend_radius_1024\03_experiments\run_e1_fixed_radius.py --workers 12
```

- `extract_baseline.py` 的检查清单见其 docstring（L1-24）与正文：哈希校验（123-135）、载荷/分配 1024（146-151）、20 高度与 50 µm（153-169）、端口合同（171-215）、flat 结构/半径/transition footprint（217-315）、D56 strict 独立重数 1283/1221（317-411）、逐平面比对（395-411）、per-route 分布（413-436）、结构分类（438-447）、`tasks_by_plane.json` 与 1024 body task 期望（449-469）。
- `selftest_geometry.py` 的检查：模型 1110/1864（45-48）、100% grammar 分解（56-67）、R=15 精确回代（68-94）、更大半径可行性（95-126）、D56 与独立解析双重复核 1283（132-170）。
- E1 的协议与参数：`run_e1_fixed_radius.py:5-20`（协议）、35（radii）、57-64（参数默认值）。
- **环境未完全锁定（未知/未验证）**：上述命令假定项目根存在 `.venv\Scripts\python.exe`，但本审计在 `C:\Users\lihao\Desktop\Graduation Project` 根目录与 `work/1217-real-engineering-512/` 目录下均未找到 `.venv`；仓库也未记录 Python 版本/依赖锁。**本审计的只读复算使用系统 Python 3.10.11 + numpy 2.2.6**（`extract_baseline.py` 依赖 `four_side_1024` 工程包，本审计未重跑它，只核验其落盘产物与可独立验证的部分）。
- **两个旧脚本已失效（不得作为证据）**：`02_engine/selftest_experiment.py:35,44,57,72` 与 `02_engine/_calibrate.py:35` 调用 `E.run_layout(...)`，但当前 `vbr/experiment.py` 只定义 `run_batch`（`experiment.py:173`），**`run_layout` 不存在**——这两个自检/标定脚本按当前代码不能运行。
- **预注册文件的时间线（必须披露）**：`run_e1_fixed_radius.py:5` 声称协议见 `SPEC.md`。本审计**开始时的目录清单中没有 `SPEC.md`**；审计过程中该文件与 `README.md` 由并行工作流写入本目录（本审计结束时 `SPEC.md` 78184 B、`README.md` 7593 B）。**本审计未读取/未验证这两个文件的内容**，也不以它们作为证据；所有结论只依据 §7.3 的冻结载荷与本文件列出的代码行。

### 7.2 本次审计实际执行过的只读复核

以下均为只读计算（读取 JSON/CSV + 纯 Python/numpy，不 import 工程包、不写文件），结果用于交叉验证已落盘的审计产物：

| 复核项 | 方法 | 结果 |
|---|---|---|
| 冻结哈希 | 对 `SHA256SUMS.csv` 11 行逐文件 `sha256` 重算 | 10/11 匹配；仅 `SHA256SUMS.csv` 自身行不匹配（§7.4） |
| 基线 routes 哈希 | 对 `[F]/routes_l3d.json` 重算 SHA-256 | = `35d7ebed…b90753`，字节 3790572，与 `PUBLISHED.routes_sha256`（`extract_baseline.py:47-50`）一致 |
| flat 结构 | 从 `[F]/routes_l3d.json` 逐 route 统计 flat parts / movable / lead | 2974 = **1110 movable + 1864 lead**；1110 = 1003 body-plane + 107 interface-plane；direct 92、lifted 932、native 36 |
| R=15 回代（独立复跑） | 按 `selftest_geometry.py:56-126` 算法：decompose → solve → render → `chain_errors` | **1110/1110** 分解成功；闭合 <1e-7 全部通过；worst closure = **8.526513e-14 mm** |
| R=15 输出 vs 冻结（E1 控制） | 比对 `R015p0/routes_l3d.json` 与 `[F]/routes_l3d.json` 的 2974 个 flat part | 最大端点差 **8.526513e-14 mm**；16 条弧 `start_angle` 差 −2π（端点一致，等价表示）；弧半径偏差 0；逐 route 最大长度差 **0.0**；route/body 总长、transition/flat 计数全同 |
| 纯 rescale 可行性 | 同一回代算法放大到 17.5/20/25/40/50 | **1068 / 973 / 851 / 621 / 577**（/1110）；失败全部为 solve 不可解（与 E1 的 `negative_straight_length`+`closure_overdetermined` 之和逐半径一致：42/137/259/489/533） |
| E1 rescale 计数恒等式 | 逐半径求 `rescaled_bodies + repaired_bodies + failed_bodies` | 每个半径都 = **1110**（§4.4） |
| 交叉角分布 | 从 `[F]/crossing_stats.json` 的 1283 条 `crossing_events[*].angle_deg` 重算 | min **5.153763°**；<10° 17；<15° 78；<30° 161；<45° 304；<60° 575；<90° 1147；=90° 136；median 63.256316°；mean 55.898254° |
| 嵌套 validation 哈希 | 对 `[F]/validation/validation.json`、`validator_consistency_tests.json` 重算 | 56718 B/`237a2e15…`、3671 B/`1f40eef9…`，与 `[F]/SHA256.json` 一致 |

### 7.3 冻结哈希表（清单值，本审计已逐项复算）

| 文件 | bytes | SHA-256 | 匹配清单 |
|---|---:|---|---|
| `routes_l3d.json` | 3790572 | `35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753` | ✅ |
| `crossing_stats.json` | 191949 | `02ee0533bb338d8c020b1abaad7334be3809994cd2e95eb880a408086c05203d` | ✅ |
| `validation.json` | 56993 | `b6526b6dc537d2f8c64e96f054eb130cd13194cea12570912d431cbe99162367` | ✅ |
| `assignment_1024.csv` | 130150 | `5abb13315f3f31c1a5552cae95583cebd66009609c53443c3ea319392790335e` | ✅ |
| `layer_planes.json` | 7319 | `40e3940260aad26afacd4858f09d39068e14b2117a6217cea4dd66a5e85a099f` | ✅ |
| `physical_layer_stack.json` | 10360 | `432cf953939b9d5c1dab804c1d0f792d9384c7373850ea16696b2b8681f4335a` | ✅ |
| `process_rules.json` | 3063 | `da223ccd107286d1122db08abc1a46ec569a2be1955ce779f943f17b2c3de592` | ✅ |
| `validator_report.md` | 3487 | `7992cf3fc4b2d06c9aefc458fa27a80674dacf884e7b4377636ead790175622c` | ✅ |
| `BEST_VALID.json` | 1751 | `becea7753110c54bda4bb464d715a7587552f60c327dd03ff7e87c5edafd716b` | ✅（但 `SHA256.json` 记录的是旧 1441 B/`1e2674df…`，§1.5） |
| `SHA256.json` | 1339 | `3bb91398cb0c97e29691bd5bcc4e9164a1c7fbcaee9e9560b88ff31528652789` | ✅ |
| `SHA256SUMS.csv` | 1081 | `34fed93baf613cf8cb02b50bde485847ccf5feff5faa57a11000a413b21bcea1` | ❌（自引用行记 990 B/`08dbeaeb…`） |
| `validation/validation.json`（仅 SHA256.json 记录） | 56718 | `237a2e15e0d7c278714a29d74feab27d5b9979bf2271517718816ea4562c0db2` | ✅ |
| `validation/validator_consistency_tests.json`（仅 SHA256.json 记录） | 3671 | `1f40eef921365a704179fba2c06cc363eb73dbe3e6dcaa1622e82e4ebfd44e50` | ✅ |

结论：**几何与验证数据（routes / crossing_stats / validation / assignment / layer_planes / physical_layer_stack / process_rules / validator_report）逐字节冻结且可复核**；差异只出现在重生成的元数据（`BEST_VALID.json`、`SHA256SUMS.csv`）与其引用口径。

### 7.4 已知差异与必须记录的 4 条 `audit_failures`

`[E]/01_audit/inventory.json` `audit_failures` 原文 4 条，逐条解释（不得当作几何违规）：

1. `"frozen payload hash mismatch: SHA256SUMS.csv"` —— 即 §1.5 的自引用哈希不一致；几何/验证数据不受影响。
2. `"15 port position/direction errors"` —— 全部是 15 条 **DIRECT** 线路的 `first_primitive_not_line`（route 147/153/161/201/209/225/233/411/417/425/441/465/737/843/847）；这些线路的 body 直接起始于接口平面（z=+0.025/+0.525）且首基元是弧，端口**位置与方向检查并未报错**（`extract_baseline.py:188-214` 只在 position/direction 不符时才追加错误）。这是 `extract_baseline.py:203-205` 的检查假设（认为首基元必为 line）过严，不是端口合同变更。**端口合同仍为 1024 连接 / 2048 端口不变**。
3. `"frozen model expects exactly one planar body part per lifted route and none for interface-direct routes; 36 routes deviate"` —— 36 = 29 条 `n_transitions=4`（3 个 body）+ 7 条 `n_transitions=6`（5 个 body）的 native 多段换层线路（`inventory.json` `routes.transitions.per_route={0:92,2:896,4:29,6:7}`）。这是**冻结结构本身**，不是错误；`[F]/validation.json` `counts.native_routes=36` 与 `body_flats=1110` 已按真实结构记录。
4. `"expected 1024 body tasks, got 1003"` —— 同一原因：`tasks_by_plane.json` 只收 body 平面上的 movable（1003 = 1018 − 15），另外 107 个 movable 位于接口平面（92 direct + 15 个 native 中段 body，如 route 151/154/163/167/216/227/416/422/423/437/444/458/492/494 等在 z=+0.025 的中段 flat）。**确定 body 总数必须用 `tasks.build_planar_model` / `validation.json counts.body_flats=1110`，不能用 1024 的旧假设。**
5. 其它口径差异（引用时必须标注）：P95 9.0（647 条有交叉线路口径，`[F]/validation.json`）vs 8（1024 条全口径，`inventory.json`）；均值 3.965997 vs 2.505859375；总长 156597.221522（published）vs 156597.221521699（本实验按 route 长度求和，差 3e-7 为序列化舍入）；「多圆弧线路」658（1130 报告口径）vs 181（新实验严格主体分类口径，`inventory.json` `structures.planar_multi_arc_routes`；见 [H] §1.2 L61）。

### 7.5 未复现 / 未验证项

- `extract_baseline.py` **未在本审计中重跑**（需要 `four_side_1024` 工程包依赖；本审计只核验其产物与可独立验证的部分）。
- `selftest_geometry.py` **未原样执行**（本审计用其同一算法独立复跑，数值一致）；其控制台输出**未落盘为文件**，不可作为归档证据。
- E1 的 `07_logs/e1_fixed_radius.log` 为非文本/二进制内容，本次未引用（E1 证据一律取 `E1_fixed_radius_comparison.json` 与各 `layout_summary.json`）。
- **E2–E5 在当时（本审计读取时刻）没有可引用的已验证结果**：`07_logs/e2_variable_radius.log` 仅一行 `[E2] 34 jobs`，`03_experiments/E2_variable_radius/` 为空目录；E4/E5 无结果目录。**审计过程中并行工作流开始产出 E3 数据**（`03_experiments/E3_structures/structure_feasibility.csv`、`07_logs/e3_part_a.log`，日志含 `[E3-A] R=15: 1110 body-radii evaluated…` 等行），但**本审计没有使用、也没有验证**这些 E3 数据；引用 E2–E5 的任何数字前必须另行验证其落盘与口径。本文件的全部结论只依赖 `[F]/`、`[E]/01_audit/`、`[E]/02_engine/`、`03_experiments/E1_fixed_radius/` 与 `[R]` 代码行。
- 1130 报告仓库的阶段表（§1.3）与 G5/G6/G7 对照数字来自 [H] 的转引，本审计未逐文件重读 1130 仓库。
- 8.526513e-14 mm 是**几何闭合差**（数值精度证据），不是任何光学/工艺指标。

---

## 8. 禁止覆盖的产物与引用边界

### 8.1 A 类：绝对不可覆盖（任何新实验都不得写入）

依据 [H] §5.1（L421-437）与 §5.4（L475-477）：

| 路径 | 内容 |
|---|---|
| `[S]`（`1130-report-materials` 整个仓库） | 1130 汇报材料归档，只读 |
| `[S]/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/` | G4 权威基线 + `SHA256.json` + `BEST_VALID.json` |
| `[S]/…/12_reports/`、`…/11_figures/` | 主报告/阶段表/验证器报告/图 |
| `[S]/…/09_multi_arc_ablation/{START.json,ABORTED_OFF_INFEASIBLE.json,OFF_FEASIBILITY.json,PROTOCOL.md}` | abort 记录（「20 层严格 OFF 共同起点不存在」的证据） |
| `[S]/experiments/20H_G4_MULTI_ARC_ABLATION_FINAL_1024/`、`G4_MULTI_ARC_ABLATION_FINAL_1024/`、`[S]/G4_MULTI_ARC_ABLATION_1024/` | 多圆弧 ON/OFF 消融正式归档 |
| `[S]/experiments/G5_…/`、`G6_…/`、`G7_…/` | 45° 战役三个交付态（含 304 条角度证据、51/0/0 残余） |
| `[S]/experiments/CROSSTALK_PREDICTION_CTP2_20H_1283_1024/`、`R15_BENDING_MODE_MISMATCH_AUDIT/`、`engineering_feasibility_audit/`、`G4_CODE_RECOVERY_AUDIT/` | 串扰预测、弯曲失配、工程可行性、代码恢复审计 |
| `[R]`（`OpticalWaveguideRouter2D`） | 生产代码与历史 `experiments/`、`outputs/`；[H] §5.4 记录「主工程此后全程只读」 |
| `[E]/00_baseline_frozen/` | 本实验自己的冻结副本（只能读；任何再生成都是新目录） |
| `[E]/01_audit/` | 审计产物（只由 `extract_baseline.py` 生成；本审计只写 `baseline_audit.md`） |

若新实验必须改算法：只应复制到 `[E]/02_engine/` 并在报告中给出「改动文件 + 默认关闭开关」（[H] §5.4 L476）。

### 8.2 B 类：可引用的只读输入（含清单记录的 SHA-256）

| 输入 | SHA-256（清单记录值） | 记录位置 |
|---|---|---|
| G4 基线 routes | **`35d7ebed…b90753`** | `[F]/SHA256SUMS.csv`；[H] §5.2 L443 |
| G4 `crossing_stats.json` / `validation.json` | `02ee0533…c05203d` / `b6526b6d…162367` | 同上 |
| G5 交付 `03_best_partial/routes_l3d.json` | `8c06bb52…b271251`（另记搜索输出 `95f4d6bf…29a485`，只差序列化） | [H] §5.2 L448、§4.2 L321 |
| G6 交付 `03_best_feasible/routes_l3d.json` | `39a02c9e…bc57b2` | [H] §4.3 L351 |
| G7 交付 `03_best_valid/routes_l3d.json` | `2fac046c…88e696` | [H] §4.4 L374 |
| 20H 消融共同起点 / ON 臂 seed 20261104 最好解 | `a84acdbd…a63ee` / `7fa20f79…a5046` | [H] §5.2 L451-452 |
| 21H 消融共同起点 | `1707e189…eb15f` | [H] §5.2 L453 |
| G5 基线角度证据（304 条） | `1283` 行 `baseline_crossing_angles.csv` | [H] §4.1 L280、§5.2 L457 |

**引用规则**：同一数字有两个口径时必须并列（如 G5 的 51 vs 134、G4 的 658 vs 181、P95 9 vs 8、S06 的两种哈希、validation.json 的 `d407a88e` vs routes 的 `35d7ebed`），并注明「来自哪个 payload/哪份文件」。

### 8.3 不得宣称清单（Negative claims）

1. **不得给出「本方案弯曲损耗 X dB」**：无按半径标定的 dB 弯曲损耗函数（`[R]/fslw/config.py:26-34` `BEND_LOSS=unknown_uncalibrated`）；唯一可用的传播损耗是约定值 0.05 dB/cm（`config.py:24`）。
2. **不得声称交叉数减少=已证明的光学插入损耗下降**：交叉光学可行性未确认，`CROSSING_LOSS=unknown_uncalibrated`（`config.py:32-34`，注释明写 "crossing count is a geometric metric only"；[H] §7 第 1 条）。
3. **不得声称为 R>15 的光学收益**：BPM/辐射报告只有 R=15 一个半径（[U] §4.1 L601-609、§5.1 L725-731），单次 S 弯基模附加随 h 非单调（0.0032↔0.5158 dB），不能外推为 R 的函数。
4. **不得声称 1283 或 G5 是 45° 合法解**：1283 有 304 次 <45°、最小 5.153763°；G5 残余 51 次 <45°、`G5_ANGLE45_VALID_PASS=false`（[H] §4.2/§4.6）。
5. **不得把 G6/G7 的交叉数增加说成改进**：G6 4578、G7 4353 都远高于 G4 1283（G6 相对 +257%）；它们换来的是 0 次 <45°（[H] §7 第 6 条）。
6. **不得用 assignment CSV 重算 G6/G7 的层分配**：G6 `assignment_primary_mismatch_count=134`、G7 `stale_assignment_rows_ignored=134`；真实高度只从 `routes_l3d.json` 取（[H] §7 第 7 条）。
7. **不得混引 G5 的两套几何**：交付件 4136 交叉/51 次 <45°/min 6.122694°，CTP-2.0 段落用的是更早的 2321 交叉/134 次 <45°/min 7.518621°（routes SHA `df4f2bf1…`）（[H] §4.2 L325-328、§7 第 8 条）。
8. **不得把历史 1185/1202/3484 当作本实验目标或对消融终点**：起点与预算口径不同（[H] §7 第 10 条）。
9. **不得声称统计显著/可外推**：多圆弧消融只有 3 个种子、不做显著性检验；G5/G6/G7 为单机探索性（[H] §7 第 11 条）。本实验同样必须写「exploratory」。
10. **不得引用「DSATUR 19 色」为可行方案**：19 色只是抽象上界，CP-SAT 硬着色 INFEASIBLE、落地会产生 95–3012 个硬性违规（[H] §7 第 12 条）。
11. **不得声称 1283 解长度最优**：长度只作记录/次要目标（[H] §7 第 13 条）。
12. **不得把「多圆弧线路数」的 658 或 181 在不声明口径时混用**（[H] §1.2 L61、§7 第 13 条）。
13. **不得声称与真实设备/端口接收条件联合验证**：所有端口合同都是几何合同，R15 升降只做过模式转换筛查（[H] §7 第 14 条）。
14. **不得把 8.526513e-14 mm 当作光学/工艺精度**：它是 R=15 的几何闭合差（§7.2）。
15. **不得把 E2–E5 的未验证数字当作本审计结论**：本审计读取时 E2 无结果、E4/E5 无结果目录；E3 的数据在审计过程中才由并行工作流开始落盘且本审计未验证（§7.5）。任何引用都必须先做与 §7 相同的落盘/哈希/口径核验。
16. **不得把「纯 rescale 可放大 1068/973/851/621/577」解释为「布局在 R>15 下合法」**：这只是冻结拓扑的几何可行性计数；D56 合法数与最终 routed 更少（§4.4），且 crossings 会上升（§5.5）。

---

## 附录 A：本次审计没有写出的东西

- 未修改 `[F]/`、`[E]/01_audit/`、`[E]/02_engine/`、`[E]/03_experiments/`、`[R]/`、`[S]/` 中任何文件；
- 未运行 `extract_baseline.py` 与 `selftest_geometry.py` 原脚本（原因见 §7.5）；所有复算均为只读 Python 脚本（系统 Python 3.10.11 + numpy 2.2.6，未 import 工程包）；
- 本文件中的每个数字都能回到：`[F]` 的键/行、`[E]/01_audit/` 的键/CSV、`[R]` 的 `文件:行号`、或 `[U]/[H]` 的章节行区间。凡不能回到这些来源的，均未写入。

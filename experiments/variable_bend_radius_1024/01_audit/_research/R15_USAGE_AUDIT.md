# R = 15 mm 使用审计：1024 通道 3D 光波导路由器中的半径载体与可变半径影响面

- 审计对象：`four_side_1024` 1024 通道 fanout-first 3D 光波导路由器，以及冻结基线
  `COLD_START_20_HEIGHT_1024 / 08_G4 chain link 4`。
- 审计方式：**只读**。本文件是本次审计唯一写出的文件；未修改任何既有源码、数据或报告。
- 基线身份：`routes_l3d.json` SHA-256 = `35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753`
  （`[E]/00_baseline_frozen/SHA256.json`；同一哈希见 `[A]/validation.json` 的 A 方案）。
- 快照同一性：任务给出的 pinned snapshot 与当前代码根在 14 个关键文件上逐文件 SHA-256 相同
  （`fanout1024/{common,fanout,layer2d}.py`、`native3d/{common,transition}.py`、
  `xyzrouter/{route_builder,route_state}.py`、`fslw/{config,geom,validate_fslw}.py`、
  `d56/index.py`、`fsd25d/path3d.py`、`v2opt/candext.py`、`conflicts.py`），因此只审一次。

## 证据路径约定

| 别名 | 绝对路径 |
|---|---|
| `[R]` | `C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D`（代码根） |
| `[E]` | `C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\variable_bend_radius_1024`（本实验目录） |
| `[A]` | `C:\Users\lihao\Desktop\Graduation Project\work\1130-report-materials\experiments\R15_BENDING_MODE_MISMATCH_AUDIT`（BPM/辐射报告） |
| `[S]` | `C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\real_engineering_512_import\router_snapshot\four_side_1024`（pinned snapshot） |

文中所有 `文件:行号` 均为该文件的物理行号；`a-b` 表示行区间。凡由代码常量直接算出的数值，
均标注"推导"并给出公式与常量出处；凡来自数据文件的数值，均给出数据文件路径。

---

# 1. R = 15 mm 的每一处出现：固定半径 vs 最小半径

## 1.1 结论先行：两套互不相通的半径机制

R15 在本仓库中**不是**一个统一参数，而是两套机制 + 一批独立字面量副本：

| 机制 | 载体 | 默认 | 覆盖方式 | 实际控制哪条管线 | 证据 |
|---|---|---|---|---|---|
| **A. fanout1024 硬字面量** | `fanout1024/common.py:55` `MIN_BEND_RADIUS_MM = 15.0` 派生出的模块常量 | 15.0 | 只能改源码常量并重新 import；**无环境变量、无 CLI、无 profile patch** | fanout-first 1024 主线：3D fanout、20 个物理高度的 2D body、native-3D、xyzrouter、独立验收器 | `[R]/four_side_1024/fanout1024/common.py:55`；`layer2d.py:81`；`fanout.py:69`；`native3d/common.py:50`；`xyzrouter/route_builder.py:28`；`reheight21/validate21.py:116`；`native3d/validate_native3d.py:130` |
| **B. fslw 进程半径** | `fslw/config.py:19-20` `RADIUS_MM = float(FSLW_PROCESS_RADIUS_MM) if env else 40.0` | **40.0** | 环境变量 `FSLW_PROCESS_RADIUS_MM`；`r15/profile_r15.py` 的 `apply()/patch_radius()`（import 期绑定 + 5 个已导入模块常量回填） | 旧 v2 2D D56 平面路由器 / 2.5D / `fsd25d` 的**函数默认参数** | `[R]/four_side_1024/fslw/config.py:15-21`；`r15/profile_r15.py:33,45-51,77-108` |
| **C. 独立字面量副本** | 各模块自写 `R15 = 15.0` / `R15_MM = 15.0` / `RADIUS_MM = 15.0` | 15.0 | 各自独立，改一处不影响其他 | 验收器、绘图、l3d、G4–G7 扩展 | 见 §1.6 表 |

**关键事实**：机制 B **不能**改变机制 A。`fanout.py` 在构造 S 曲线时显式传半径
（`[R]/four_side_1024/fanout1024/fanout.py:285-291,398,406-407`），`run_all.py:505-508`
同样显式传 `radius=C.MIN_BEND_RADIUS_MM`，因此 `FSLW_PROCESS_RADIUS_MM=15` 只影响旧
fslw/2.5D 分支；1024 主线的半径完全由 `fanout1024` 的字面量决定。

## 1.2 2D 平面体路由器（`fanout1024/layer2d.py`）

`layer2d.py:81` 在 **import 时**把半径冻结为模块常量：

```python
R15 = float(C.MIN_BEND_RADIUS_MM)            # 15.0 mm, never lowered
```

其后的**所有候选族放置算术都直接引用这个模块全局 `R15`**，函数没有 `radius` 参数。
共 24 个候选族（族表 `layer2d.py:609-618`）。按"放置算术是否被 R 参数化"分类：

| 族（`family`） | 生成函数 | R 如何进入放置算术（行号） | 参数化状态 |
|---|---|---|---|
| `U_QUARTER_PAIR` | `_same_side_specs` | `if u >= 2*R15`（687）；`middle = u - 2*R15`（689）；`amax = ymax - R15`（691）；`depth = arm - by + R15`（702） | **硬编码全局 R15** |
| `U_SHORT_SHIFT` | `_same_side_specs` | `wmin = max(0, u - 2*R15)`（707）；`shift = lateral*(2*R15 + w - u)`（710）；`abs(shift) < 2*R15`（711）；`_short_s_advance`（713, 199-207） | **硬编码全局 R15** |
| `U_R15_LIBRARY` | `_library_u_specs` | 调 `r15.u_geometry.u_candidates(..., radius=R15)`（755-756） | **外部函数已 R 参数化**，调用点写死 R15 |
| `OPP_STRAIGHT` | `_opposite_specs` | 无 R 依赖（803） | 与 R 无关 |
| `OPP_SHORT_S` | `_opposite_specs` | `u < 2*R15`（814）；`advance = _short_s_advance(shift)`（816） | **硬编码全局 R15** |
| `OPP_Z` | `_opposite_specs` | `u >= 2*R15`（805）；`w = u - 2*R15`（806）；`budget = by - 2*R15`（807） | **硬编码全局 R15** |
| `OPP_S2_SPLIT` | `_opposite_specs` | `u < 4*R15`（826）；`abs(shift1/2) < 2*R15`（830-831） | **硬编码全局 R15** |
| `OPP_S_Z` / `OPP_Z_S` | `_opposite_specs` | `u < 4*R15`（847）；`w2_lo = u - 2*R15`（850）；`shift1 = ±(2*R15 + w2 - u)`（853）；`advance += 2*R15`（856） | **硬编码全局 R15** |
| `OPP_DETOUR` / `OPP_DETOUR_BACK` | `_opposite_specs` | `budget = by - 4*R15`（873）；`excursion = _ladder(0, min(3*R15, 4*R15+u))`（876） | **硬编码全局 R15** |
| `OPP_Z2_SAME` | `_opposite_specs` | `u >= 4*R15`（906）；`remaining = u - 4*R15`（907） | **硬编码全局 R15** |
| `ADJ_L` | `_adjacent_specs` | `bx >= R15 and by >= R15`（932）；`('L', by-R15)`、`('L', bx-R15)`（933） | **硬编码全局 R15** |
| `ADJ_SHIFT_TURN` | `_adjacent_specs` | `shift = R15 - bx`（936）；`abs(shift) < 2*R15`（937）；`budget = by - R15 - advance`（939） | **硬编码全局 R15** |
| `ADJ_TURN_SHIFT` | `_adjacent_specs` | `shift_y = by - R15 - first`（950）；`abs(shift_y) < 2*R15`（951）；`last = bx - R15 - advance`（954） | **硬编码全局 R15** |
| `ADJ_DOWN_LOOP` | `_adjacent_specs` | `bx >= 3*R15`（961）；`wmax = bx - 3*R15`（962）；`amin = max(0, by+R15)`（963）；`amax = ymax - R15`（964）；`down = arm - by - R15`（966） | **硬编码全局 R15** |
| `ADJ_SHIFT_LOOP` | `_adjacent_specs` | `by + R15 >= 0`（981）；`_ladder(-2*R15+0.5, 2*R15-0.5)`（989）；`last = bx - 3*R15 + shift`（992）；`c = down + R15 - base`（996） | **硬编码全局 R15** |
| `ADJ_Z_TURN` | `_adjacent_specs` | `bx >= 3*R15`（1005）；`w = bx - 3*R15`；`budget = by - 3*R15`（1006-1007） | **硬编码全局 R15** |
| `ADJ_Z2_TURN` | `_adjacent_specs` | `bx >= 5*R15`（1019）；`remaining = bx - 5*R15`（1020） | **硬编码全局 R15** |
| `ADJ_Z_TURN_LEFT` | `_adjacent_specs` | `bx <= -3*R15`（1037）；`w = -bx - 3*R15`（1039） | **硬编码全局 R15** |
| `ADJ_UP_LOOP` | `_adjacent_specs` | `bx >= 3*R15 and by >= 3*R15`（1054）；`xfree = bx - 3*R15`（1055） | **硬编码全局 R15** |
| `ADJ_SIDE_LOOP` | `_adjacent_specs` | `bx >= R15 and by >= 3*R15`（1070）；`wmax = max(0, -xmin - 2*R15)`（1073）；`last = bx - R15 + w`（1080） | **硬编码全局 R15** |
| `ADJ_SHIFT2_TURN` | `_adjacent_specs` | `total_shift = R15 - bx`（1089）；`abs(total_shift) < 4*R15`（1090）；两条 S 的 `2*R15` 界（1094-1096） | **硬编码全局 R15** |
| `ADJ_LEFT_LOOP` | `_adjacent_specs` | `amin = max(0, R15+by)`（1112）；`wmin = max(0, -bx-R15)`（1115）；`last = bx + R15 + w`（1123） | **硬编码全局 R15** |

**但原始图元的构造器已经是 R 参数化的**，只是调用点写死 R15：

- `_build_candidate` → `_move_path_ext((0,0),(0,1), moves, radius=R15)`
  （`layer2d.py:1196-1197`；`_move_path_ext` = `v2opt.candext.move_path`，
  `candext.py:71-113`，其中 `'Q'` 用 `radius` 建弧、`'S'` 调 `geom.short_s(..., radius)`）。
- `layer2d.py:2154` `def footprint_mm(dz_mm, radius=R15)`；
  `layer2d.py:2164` `def synthesize_landings(rows, lead=2.0, radius=R15, endpoints=None, plane_z=None)`。
  这两个函数**接受 radius 参数**，只差调用方传入。
- `layer2d.py:755` 的 `u_geometry.u_candidates(..., radius=R15)`（该模块见 §2）。

**入口没有半径参数**：`_LayerRouter.__init__`（`layer2d.py:1408`）、
`route_layer`（`1842`）、`route_all_layers`（`1931`）签名里都没有 `radius`。
因此"增大 R"对 2D body 而言必须：改 `common.MIN_BEND_RADIUS_MM` → 重新 import `layer2d`
（使模块常量 `R15` 变化），或把 24 个族生成函数改成接收 `radius` 参数。二者都不是环境变量可完成的。

## 1.3 3D fanout / S 曲线层过渡（`fanout1024/fanout.py`）

- `fanout.py:69`：`RADIUS_MM = 15.0`，模块常量（**不来自 common.py**，是独立字面量）。
- `fanout.py:228-229`：`candidate_transitions(route, role, target_layer, leads=LEAD_CANDIDATES,
  target_z=None)` —— **没有 radius 参数**。
- `fanout.py:285-291`：`make_transition(start_xy, direction, z0, z1, radius=RADIUS_MM)` 与其反向
  transition；`fanout.py:398,406-407`（`_ensure_record` 重建时）同样传 `radius=RADIUS_MM`。
- `fanout.py:949-950`：`if RADIUS_MM < 15.0 - 1e-12: raise ValueError('R15 must never be reduced')`
  —— 这是**单一方向的下限守卫**：它阻止减小，但**不阻止增大**；增大后仍能走进同一套代码。
- 输出/审计字段全部按 `RADIUS_MM` 记录：`radius_mm=RADIUS_MM`（`fanout.py:311,362,432,973,1822,2001,2019`），
  `min_radius_required_mm = RADIUS_MM - R15_TOL_MM`（`1834`；`R15_TOL_MM=1e-6`，`89`）。
- 每个 transition 的独立几何审计从记录自带的 radius 重算 footprint
  （`fanout.py:1326` + `1346-1348`），并要求
  `radius_15 = |radius - RADIUS_MM| <= 1e-12` 且正/反向 radius 都等于 `RADIUS_MM`
  （`1407-1409`）、`min_radius_ok = 采样最小三维曲率半径 >= RADIUS_MM - 1e-6`（`1410`）。
  这使"混半径 transition"在 fanout 验收阶段直接失败。
- interface lead 与 R 无关：`MIN_LEAD_MM = 0.25`（`71`）、
  `LEAD_CANDIDATES = (0.25, 1.0, 2.0, 4.0, 8.0, 16.0)`（`72`）。
- S 曲线几何由 `fsd25d.path3d.make_transition` 生成，该函数**本身接受 `radius`**
  （`path3d.py:174`），默认值 `radius=CFG.RADIUS_MM` 在 import 时求值
  （`path3d.py:23` + `fsd25d/config25d.py:53` = `C.RADIUS_MM`，默认 40）。
  由于 fanout **总是显式传 15**，这个默认值不参与 1024 主线；但它会咬到任何"直接调
  `build_route3d`/`place_transitions` 而不传 radius"的旧调用（见 `r15/RADIUS_AUDIT.md` §4 R1）。

## 1.4 native-3D 中段换层（`fanout1024/native3d/`）

- `native3d/common.py:50`：`R15 = 15.0`（独立字面量）。
- `native3d/common.py:54`：`SHADOW_MM = sqrt(2.0*R15*MIN_3D_CLEARANCE)` = **1.2247 mm**
  （50 µm 三维净空下"S 曲线仍贴近离开平面的水平距离"）。
- `native3d/transition.py:11`：`R15 = float(N.R15)`；`15` `transition_footprint(dz_mm, radius=R15)`；
  `27` `transition_theta(dz_mm, radius=R15)`；`35` `make_s_curve(start, direction, z0, z1, radius=R15, tag='mid')`；
  `101` `build_excursion(..., radius=R15, min_middle=float(N.MIN_MIDDLE_MM), max_middle=None)`；
  `163` `excursion_from_prims(..., radius=R15, ...)`。
- 换层双弧的中间段约束：`middle = (s1-s0) - 2.0*footprint`（`transition.py:124`），
  `middle >= MIN_MIDDLE_MM`（`125-128`，`MIN_MIDDLE_MM=1.0`，`native3d/common.py:56`）。
- 消费者同样用 `N.R15`：`native3d/single_route.py:117,119,122,124`
  （`footprint`、`shadow`、`needed = 2*footprint + min_middle`）；
  `native3d/crossing_intervals.py:72,76`（`DEFAULT_SHADOW_MM = max(1.25, float(N.SHADOW_MM))`）；
  `native3d/arc_crossing_analysis.py:62,65,74`；
  `native3d/route_model.py:57,113`（`radius=float(N.R15)`）；
  `native3d/excursion2.py:28,61,117,167,217`。
- 这些模块**互相共享同一个 `N.R15`**，因此改 `native3d/common.py:50` 一处即可整体切换；
  但 `transition_footprint` 等的默认参数在 import 时冻结，必须保证先改常量再 import。

## 1.5 fslw/config.py：RADIUS_MM、FSLW_PROCESS_RADIUS_MM、FIXED_RADIUS_40MM

`[R]/four_side_1024/fslw/config.py`：

- `1-6`：docstring 明说这是"femtosecond-laser-written (FSLW) **R>=40 mm** experiment"，
  数值是"experiment convention"，不是已确认的制造参数。
- `15-21`：
  ```python
  #: Default process radius of the historical round (R = 40 mm).  The R15 round
  #: sets the environment variable ``FSLW_PROCESS_RADIUS_MM=15`` before spawning
  #: subprocesses so that multiprocessing workers ... bind the same radius ...
  _ENV_RADIUS_MM = os.environ.get('FSLW_PROCESS_RADIUS_MM')
  RADIUS_MM = float(_ENV_RADIUS_MM) if _ENV_RADIUS_MM else 40.0
  FIXED_RADIUS_40MM = abs(RADIUS_MM - 40.0) <= 1e-12   # every arc is exactly R
  ```
  → `FSLW_PROCESS_RADIUS_MM` 是**import 期**读取的环境变量，唯一用途是让
  `multiprocessing` 的 spawn 子进程（重新 import 本模块）与父进程绑定同一半径。
- `22`：`SAGITTA_MM = 0.0005`（弧弦高容差，见 §3.3）。
- `23`：`MIN_CROSS_ANGLE_DEG = 5.0`。
- `26-37`：`BEND_LOSS` / `CROSSING_LOSS` 状态均为 `unknown_uncalibrated`；
  `LEGACY_POLYMER_ESTIMATE` 只作对比、不得当作玻璃真值（见 §5）。
- `60-64`：`LEGACY_VIRTUAL_MODEL(..., radius_mm=5.0, ...)` 历史模型。
- `67-72`：`SENSITIVITY_CONFIGS` 只有 R5 / R40 四组（Phase-11 灵敏度），**没有 R15 组**。
- `81-116`：`process_record()` 把 `min_bend_radius_mm=RADIUS_MM`、`fixed_radius_40mm=FIXED_RADIUS_40MM`、
  `radius_note='all arcs are exactly R=... mm (fixed-radius family); this is not a search over all
  larger-R geometries'` 写入每个产物。

**FIXED_RADIUS_40MM 的真实语义**：注释写"every arc is exactly R"，但实现是
`|RADIUS_MM-40|<=1e-12`，即"**本轮是否等于历史 R40 固定弧轮**"的轮次标签，不是几何谓词。
R15 profile 下它被置 `False`（`r15/profile_r15.py:65,85`），尽管所有弧仍精确等于 15 mm
（`[E]/00_baseline_frozen/routes_l3d.json` 实测 1848 条平面弧 + 1950 条 transition，
半径全部 `15.0`，见 §4）。独立验收器里有同样语义的标签：
`fslw/validate_fslw.py:2478,2515` `"fixed_radius_40mm": abs(radius-40.0)<=RADIUS_TOL`。

**fslw 原本是按 R=40 mm 写的**（可引证据）：
`fslw/geom.py:1` "R>=40 mm D56 path geometry"；`7-12`："the radius is never reduced below
`config.RADIUS_MM`"、"**A 40 mm radius consumes a 40x40 mm square per turn on a 150x150 mm board**,
so the classic D56 templates are re-derived instead of copied: several families that were trivially
available at R=5 mm become geometrically infeasible at R=40 mm, and the short-S pair becomes a
*large* lateral shifter (up to 80 mm of travel)"。
`fslw/validate_fslw.py:1-7,64-72` 独立重写验收器，`RADIUS = 40.0`、`MAX_HALF_WINDOW = 4.0`、
`MIN_CROSS_ANGLE_DEG = 5.0`，并带 `--radius` CLI 覆盖（`3013-3014`）；
`process_params()` 的优先级为"显式 `radius=` > 最近 `config.json` 的 `radius_mm` > 模块默认 40"
（`2262-2289`），`resolve_parameters()` 再加 routes.json 内嵌 process 记录
（`2708-2746`）。R15 轮就是靠这条链路以 `radius=15` 运行
（`r15/validate_r15.py:29-41`）。

**R15 profile 的 patch 机制**（`[R]/four_side_1024/r15/profile_r15.py`）：

- `33` `RADIUS_MM = 15.0`；`34` `PROFILE_NAME = 'R15_min_radius_15mm'`。
- `45-51` `_REBIND_CONSTANTS`：只回填 5 个模块常量
  （`v2opt.candext.R`、`v2opt.ortho90.R`、`fslw.feasibility.R`、
  `v2opt.ortho90_validate.RADIUS`、`fsd25d.config25d.RADIUS_MM`）。
- `77-94` `patch_radius()`：设 `os.environ['FSLW_PROCESS_RADIUS_MM']`（`82`）→
  改 `C.RADIUS_MM`/`C.FIXED_RADIUS_40MM`（`84-85`）→ 替换 `process_record`（`86`）→ 回填已导入常量（`87-93`）。
- `97-108` `apply()` 幂等；`111-116` `assert_applied()`。
- **它显式不回填函数默认参数**，这是 `r15/RADIUS_AUDIT.md` §4 R1 记录的最高风险项：
  `fsd25d/config25d.py:88` `transition_footprint(dz_mm, radius=RADIUS_MM)` 与
  `fsd25d/path3d.py:164,174,223,283` 的 `radius=CFG.RADIUS_MM` 默认参数在 import 时冻结；
  `fsd25d/validate25d.py:105-107` `RADIUS_MM = float(FSLW.RADIUS_MM)` /
  `MIN_CURVATURE_MM = RADIUS_MM*(1-1e-3)`（默认 40 / 39.96，R15 下应为 15 / 14.985）
  也不在回填表内。

## 1.6 `fanout1024/common.py` 的 `MIN_BEND_RADIUS_MM = 15.0` 影响什么

`[R]/four_side_1024/fanout1024/common.py:55`：

```python
MIN_BEND_RADIUS_MM = 15.0
R15_MM = 15.0          # 行 56：同名别名，全仓库未被引用（死常量）
```

- 写入 process 规则载荷：`common.py:306` `min_bend_radius_mm=MIN_BEND_RADIUS_MM`、
  `307-308` `transition_geometry='two exact R=15 mm circular arcs ...'`。
  冻结基线 `[E]/00_baseline_frozen/process_rules.json` 的
  `min_bend_radius_mm: 15.0` 与 `transition_geometry` 文本即来自此处。
- 下游读者（全部在 import 时冻结）：`layer2d.py:81`、`xyzrouter/route_builder.py:28`、
  `xyzrouter/g4/joint_world.py:47`、`run_all.py:239,505,508,519,1389`、
  `reheight21/run21.py:225,864`、`nonc4/run_nc.py:361`、`nonc4/assign_nc.py:425`。
- **名字叫 MIN，实际按"精确相等"执行**：`run_all.py:239`
  `if abs(radius - C.MIN_BEND_RADIUS_MM) > 1e-6: violations.append(kind='radius_not_15')`；
  `layer2d.py:1157` `abs(prim['radius'] - R15) > 1e-9 → 'arc_radius_mismatch'`；
  `reheight21/validate21.py:1235` 平面弧 `abs(radius-R15_MM) > 1e-6 → 'flat_arc_radius_not_r15'`；
  `validate_final.py:936` 同型。
  真正"≥"语义的只有 3D 采样曲率：`validate21.py:1262` `minimum < MIN_R15_SAMPLED_MM`
  → `'transition_true_3d_radius_below_r15'`（`MIN_R15_SAMPLED_MM = 15 - 1e-6`，`117`）。
  **本仓库不存在"平面弧 R>=15 即可"的通过路径**：R15 是固定半径族，不是下限族。

## 1.7 全仓库 `15.0` 字面量副本清单（与半径有关的常量）

| 文件:行 | 常量 | 语义 | 是否在 1024 主线 |
|---|---|---|---|
| `fanout1024/common.py:55` | `MIN_BEND_RADIUS_MM = 15.0` | 精确（名字带 MIN） | 是（上游常量） |
| `fanout1024/common.py:56` | `R15_MM = 15.0` | **死常量**（无引用） | 否 |
| `fanout1024/fanout.py:69` | `RADIUS_MM = 15.0` | 精确 | 是（3D fanout） |
| `fanout1024/layer2d.py:81` | `R15 = float(C.MIN_BEND_RADIUS_MM)` | 精确 | 是（2D body） |
| `fanout1024/native3d/common.py:50` | `R15 = 15.0` | 精确 + 派生 `SHADOW_MM` | 是（native-3D） |
| `fanout1024/native3d/validate_native3d.py:130` | `R15_MM = 15.0`，`136 TOL_RADIUS_MM=1e-6` | 精确（复用 validate21） | 是（验收） |
| `fanout1024/reheight21/validate21.py:116` | `R15_MM = 15.0`，`117 MIN_R15_SAMPLED_MM` | 平面弧精确 + 3D 采样下限 | 是（验收） |
| `fanout1024/reheight21/model.py:102` | `MIN_BEND_RADIUS_MM = 15.0` | 元数据/process 记录 | 是（21-height 模型） |
| `fanout1024/validate_final.py:69` | `R15_MM = 15.0`，`70 MIN_R15_SAMPLED_MM` | 平面弧精确 + 3D 采样下限 | 是（独立终验） |
| `fanout1024/coldstart20/model20.py:133` | `MIN_BEND_RADIUS_MM = 15.0` | 元数据（冻结基线 profile = `coldstart20.model20`） | 是（20-height 模型） |
| `fanout1024/xyzrouter/route_builder.py:28` | `R15 = float(C.MIN_BEND_RADIUS_MM)` | 精确（G2 引线吸收） | 是（G2/G3） |
| `fanout1024/xyzrouter/motion_primitives.py:20` | `R15 = 15.0` | 精确；`chain()/s_transition()/validate_chain()` 默认参数 | 是（XYZ 走廊候选） |
| `fanout1024/xyzrouter/route_state.py:18`、`g7/engine.py:37` | `R15 = 15.0` | **死常量**（两文件内均无引用） | 否 |
| `fanout1024/xyzrouter/g5/model.py:80`、`g5/candidates.py:34`、`g4/independent_metrics.py:70`、`l7_geometry_audit.py:54` | `R15(_MM) = 15.0` | 精确结构/运动原语/审计（`g5/model.py:962,969`、`l7:55 KAPPA_MAX=1/R15`） | G4–G7 阶段/审计 |
| `fanout1024/coldstart20/run_multiarc.py:130` | `GATE_R15_MM = 15.0` | 验收门 | 否（multi-arc 消融） |
| `l3d/paths.py:54` | `DEFAULT_RADIUS_MM = 15.0` | **函数默认参数**（`112,254,384`），与 fslw config 无关 | 旧 2.5D/l3d 分支 |
| `l3d/validate_l3d.py:112`、`validate_l3d_multi.py:112` | `RADIUS_MM = 15.0`，`113 MIN_CURVATURE_MM=0.999*R` | 精确 + 3D 采样下限（14.985） | 旧 2.5D 验收 |
| `l3d/stats_l3d.py:72`、`r15/stats_r15.py:66` | `EXPECTED_RADIUS_MM = 15.0` | 统计期望 | 统计 |
| `r15/profile_r15.py:33`、`r15/validate_r15.py:81` | `RADIUS_MM/R15_RADIUS_MM = 15.0` | profile 目标值 / 精确（`82 R15_TOL=1e-9`） | R15 分支 |
| `fsd25d/config25d.py:53` | `RADIUS_MM = C.RADIUS_MM` | 默认 40（R15 靠 patch/import 顺序） | 旧 2.5D |

**真正"最小半径"语义（`arcs >= R` 可通过）只出现在**：

1. `[R]/four_side_1024/geometry.py:347-383`：
   `validate(primitives, start_xy, end_xy, start_dir, end_dir, board=150., width=.05, min_radius=5.)`
   → `if r < min_radius-1e-8: errors.append(f"radius_below_minimum:{i}")`（`382-383`）。
   调用方 `fslw/geom.py:70-77`（`canonical_validate` 传 `min_radius=radius`）、
   `r15/u_geometry.py:332-345`（`min_radius=radius`）。
2. 3D 采样曲率下限：`reheight21/validate21.py:1261-1266`、
   `native3d/validate_native3d.py:1568`、`validate_final.py:959`、
   `l3d/validate_l3d.py:1299-1303`（`MIN_CURVATURE_MM = 0.999*R`）。
3. 同侧 U 型可达性的 `d >= 2R`（`r15/u_geometry.py:352-360,392-432`）——
   不是对弧半径的检查，而是 2R 对端口间距的下限。

---

# 2. 已经 R 参数化的函数（半径 sweep 可直接复用）

以下签名的 `radius` 都可在调用时覆盖；**注意标注"import 冻结"的默认值**——若要在
profile 之外改变 R，必须在 import 之前改环境/常量，或每次都显式传参。

## 2.1 S 曲线 / 三维过渡

```python
# [R]/four_side_1024/fsd25d/path3d.py
transition_theta(dz_mm, radius=CFG.RADIUS_MM)                                    # :164
make_transition(start, direction, z0, z1, radius=CFG.RADIUS_MM)                  # :174
transition_samples(transition, step=CFG.TRANSITION_STEP_MM)                      # :192（radius 从 part 读）
place_transitions(prims, base_z, travel_z, radius=CFG.RADIUS_MM,
                  port_margin=CFG.PORT_MARGIN_MM, segment_margin=CFG.SEGMENT_MARGIN_MM,
                  min_travel=CFG.MIN_TRAVEL_MM, variant=0)                       # :223
build_route3d(route_id, plane, prims, base_layer, base_z, travel_layer=None,
              travel_z=None, radius=CFG.RADIUS_MM, variant=0)                    # :282

# [R]/four_side_1024/fanout1024/native3d/transition.py
transition_footprint(dz_mm, radius=R15)                                          # :15
transition_theta(dz_mm, radius=R15)                                              # :27
make_s_curve(start, direction, z0, z1, radius=R15, tag='mid')                    # :35
build_excursion(prims, s0, s1, z_from, z_to, radius=R15,
                min_middle=float(N.MIN_MIDDLE_MM), max_middle=None)               # :101
excursion_from_prims(prims, centre_s, half_span, z_from, z_to, radius=R15,
                     min_middle=float(N.MIN_MIDDLE_MM))                          # :163

# [R]/four_side_1024/fanout1024/xyzrouter/motion_primitives.py
arc(start, target_heading, sign=1, radius=R15)   # :42（函数体 raise NotImplementedError，:48）
s_transition(start, direction, z0, z1, radius=R15)                               # :51
chain(start, heading, moves, radius=R15)                                         # :58
validate_chain(prims, start, heading, end, end_heading, radius=R15, tol=1e-6)     # :93
```

## 2.2 D56 平面图元 / 候选族

```python
# [R]/four_side_1024/v2opt/candext.py
move_path(p, heading, moves, radius=None)          # :71；None -> R = C.RADIUS_MM (:34, :79)
moves_polyline(p, heading, moves)                  # :116（仅排序，无半径）

# [R]/four_side_1024/fslw/geom.py（radius=None -> C.RADIUS_MM，调用时读）
canonical_validate(primitives, p, q, start_dir, end_dir, radius=None, width=None)  # :70
short_s(start, travel, shift, radius=None)                                        # :81
staircase(vertices, start_dir, end_dir, radius=None, width=None)                  # :119
opposite_path(p, q, track, radius=None, width=None)                               # :134
opposite_tracks(dx, radius=None)                                                  # :147
adjacent_l(p, q, radius=None, width=None)                                         # :161
adjacent_z3(p, q, y1, x1, radius=None, width=None)                                # :167
adjacent_turn_shift(p, q, y0, radius=None, width=None)                            # :174
adjacent_shift_turn(p, q, dx_shift, radius=None, width=None)                      # :210
adjacent_z5(p, q, y1, x1, y2, x2, radius=None, width=None)                        # :248
adjacent_left_y(p, q, y1, x_left, radius=None, width=None)                        # :255

# [R]/four_side_1024/legacy_geometry.py
opposite(p, q, track, radius=5., width=.05)                                       # :52
_orthogonal_quarters(points, radius)                                              # :90
adjacent(p, q, track, radius=5., width=.05)                                       # :139
transform_primitives(primitives, transform, inverse=False)                         # :187

# [R]/four_side_1024/geometry.py
fillet_polyline(points: Iterable, radius: float) -> list[dict]                     # :39
dubins(start, end, radius: float) -> list[list[dict]]                             # :107
validate(primitives, start_xy, end_xy, start_dir, end_dir,
         board=150., width=.05, min_radius=5.) -> list[str]                       # :347

# [R]/four_side_1024/r15/u_geometry.py
resolve_radius(radius=None)                                                       # :100（None -> profile apply 后 C.RADIUS_MM）
min_feasible_separation(radius=None)                                              # :352（= 2R）
u_reachability(separation, radius=None, board=None, width=None)                   # :392
u_candidates(p, q, start_dir, end_dir, radius=None, board=None, width=None)       # :468
u_candidate_families(p, q, start_dir, end_dir, radius=None, board=None, width=None) # :529
u_frame(p, q, start_dir, end_dir, board=None)                                     # :222

# [R]/four_side_1024/fanout1024/layer2d.py
footprint_mm(dz_mm, radius=R15)                                                   # :2154
synthesize_landings(rows, lead=2.0, radius=R15, endpoints=None, plane_z=None)     # :2164
```

## 2.3 半径无关（因此任意 R 都无需改动）

- `[R]/four_side_1024/d56/index.py:111-146` `D56Index(width, gap, sagitta, cell,
  min_cross_angle_deg, check_outside, crossing_policy, max_half_window)`：
  不使用任何半径常量，全部判定基于真实 primitive 的 `center/radius/tangent`
  （`index.py:78-79` 的 `prepare()` 调 `conflicts._make_primitive`，
  `[R]/four_side_1024/conflicts.py:99-132`，只做精确几何化与端点自洽校验）。
- `[R]/four_side_1024/conflicts.py:315-338` `ConflictIndex(width=.05, gap=.125,
  sagitta=.0005, cache_size=4096)`：同样 radius-agnostic，chord 步长由
  `sagitta/primitive.radius` 动态计算（`367-369`）。
- `[R]/four_side_1024/fslw/validate_fslw.py` 的**双弧对/半径检查**是通过
  `check_route_primitives(..., radius=RADIUS)` 参数传入的（`617-619,665-671`），
  单次调用可传任意 R；但模块默认 `RADIUS=40.0`（`65`）。

## 2.4 明确"未参数化"的入口（sweep 必须改代码）

| 入口 | 证据 |
|---|---|
| `fanout1024/fanout.py::candidate_transitions` / `plan_fanout` 无 radius 参数 | `fanout.py:228-229,908-911` |
| `fanout1024/layer2d.py::_LayerRouter.__init__` / `route_layer` / `route_all_layers` 无 radius 参数 | `layer2d.py:1408,1842,1931` |
| `fanout1024/native3d/*` 全部消费 `N.R15`（模块常量） | `native3d/common.py:50`；`transition.py:11` |
| `fanout1024/reheight21/validate21.py::check_radius(record, violations)` 固定 `R15_MM` | `validate21.py:1212,1235,1248,1262` |
| `fanout1024/native3d/validate_native3d.py::check_radius` 委托 validate21 | `validate_native3d.py:1540-1571` |
| `fanout1024/validate_final.py` 的 R15 审计固定 `R15_MM` | `validate_final.py:69-70,936,947,959` |

---

# 3. R 增大时会破坏 / 必须修改的机制

## 3.1 候选放置边界：`2R`、`R` 区间、阶梯步长

**2D body（layer2d）**的族可行性阈值全部是 R 的整数倍（§1.2 表），且**同时存在下界族与上界族**，
方向相反，不能只说"变大就更难"：

| 量 | R=15 | R=20 | R=25 | R=30 | R=40 | 作用方向与出处 |
|---|---:|---:|---:|---:|---:|---|
| `2R` | 30 | 40 | 50 | 60 | 80 | **下界**：`U_QUARTER_PAIR`/`OPP_Z` 需 `u≥2R`（`layer2d.py:687,805`）；**上界**：`U_SHORT_SHIFT`/`OPP_SHORT_S` 只在 `u<2R` 分支（`703,814`）；short-S 要求 `|shift|<2R`（`geom.py:93,194,220`）；同侧最小间距 `2R`（`u_geometry.py:352-360`） |
| `3R` | 45 | 60 | 75 | 90 | 120 | **下界**：`ADJ_DOWN_LOOP`/`ADJ_Z_TURN`/`ADJ_UP_LOOP`/`ADJ_SIDE_LOOP`（`layer2d.py:961,1005,1037,1054,1070`）；预算 `by-3R`（`1007,1040`） |
| `4R` | 60 | 80 | 100 | 120 | 160 | **下界**：`OPP_Z2_SAME u≥4R`（`906`）；**上界**：`OPP_S2_SPLIT`/`OPP_S_Z` 只在 `u<4R`（`826,847`）；**预算**：`OPP_DETOUR` 需 `by≥4R`（`873`）；`ADJ_SHIFT2_TURN` 需 `|R-bx|<4R`（`1090`） |
| `5R` | 75 | 100 | 125 | 150 | 200 | **下界**：`ADJ_Z2_TURN` 需 `|bx|≥5R`（`layer2d.py:1019`） |
| `ymax-R` / `by+R` / `bx+R` | — | — | — | — | — | 板内臂长区间随 R 收缩（`layer2d.py:691,715,964,1112`；`geom.py:184,218`） |

在 150×150 板上这些界限给出若干**硬死亡阈值**（推导：阈值 vs `BOARD_MM=150.0`，
`fslw/config.py:11`；`common.board_mm()` `common.py:352-354`）：

- `ADJ_Z2_TURN` 需 `|bx| ≥ 5R`（`layer2d.py:1019`）；板上位移 <150 mm ⇒ **R≥30 mm 后永不出现**。
- `OPP_DETOUR` / `OPP_DETOUR_BACK` 需 `by ≥ 4R`（`873-874`）⇒ **R≥37.5 mm 后永不出现**。
- `OPP_Z2_SAME` 需 `u ≥ 4R`（`906`），同样 **R≥37.5 mm 后永不出现**。
- `ADJ_Z_TURN`/`ADJ_DOWN_LOOP`/`ADJ_UP_LOOP` 需 ≥3R=120 mm 的双向位移（R=40），
  只在板角附近区域存在；`ADJ_L`/`ADJ_TURN_SHIFT` 的 `R` 项（`933,950,954`）把可用臂长整体压缩。
- **反向效应**：上界族（`OPP_S2_SPLIT`、`OPP_S_Z`、`U_SHORT_SHIFT`、`OPP_SHORT_S`、
  `ADJ_SHIFT_TURN`）在 R 变大后覆盖更大的位移范围，但其内部 `|shift|<2R` 与
  `_short_s_advance ∝ sqrt(R)`（`199-207`）会同步变长。净效果必须逐族重算可行性表，
  **不能假定单调变差或单调变好**。

同侧 U 型可达性有直接公式（`u_geometry.py:352-360`）：`min_feasible_separation = 2R`，
注释明写 "30.0 mm at R15 and 80.0 mm at the historical R40 convention"；
`u_reachability`（`392-432`）另有 `max_bulge = board - radius - width/2`（`404`），
`board_fits = max_bulge >= 0`（`405`）否则 `'board_too_small_for_radius'`（`422`）——
即 R 必须 < 149.975 mm 才有任何 U 型可行，且 bulge 阶梯按 `0.5R / 1R / 2R` 缩放
（`368-389`）。

**fslw 候选族的 R 阶梯**同样存在：`fslw/candidates.py:115-120`
（`qy - radius`、`radius`、`BOARD_MM - radius`、`(qy+radius)/2` 等 y 基准）、
`123-133`（`sx + radius`、`sx + 2*radius`、`sx + 3*radius`、`BOARD_MM - radius` 等 x 基准）；
`fslw/geom.py:147-157` `opposite_tracks`：`dx >= 2R` 时返回 `(R, BOARD-R)`，
`dx < 2R` 时返回 `(R sinθ, BOARD - R sinθ)`，`θ = acos(1 - dx/(2R))`。

## 3.2 版面（board-fit）需求

- 板/玻璃 XY = **150 × 150 mm**：`fslw/config.py:11` `BOARD_MM=150.0`；
  `layer2d.py:82` `BOARD=float(C.board_mm())`；`validate21.py:118` `GLASS_XY_MM=150.0`。
- 玻璃 Z = **1 mm**，可写范围 `[-0.35, +0.65]`：`common.py:45-47`、`validate21.py:119-120`。
  两弧 S 曲线是单调升降，z 不会越界，因此 **R 增大反而让 z 约束更宽松**（footprint 更大、
  斜率更小），不构成破坏点。
- **fanout 的 footprint 随 R 增大而增大**（推导，公式 `F = sqrt(4R·|dz| - dz²)`，
  `path3d.py:164-189`；`layer2d.py:2154-2161`）。冻结基线实测（本次审计用只读脚本从
  `[E]/00_baseline_frozen/routes_l3d.json` 重新统计：1024 条 route、1950 条 transition、
  全部 `radius_mm = 15.0`；|dz| 只有 0.05–0.45 共 9 档）：

  | R (mm) | Σ footprint (mm) | 相对 R15 | 平均 (mm) | 单条最大 (mm) |
  |---:|---:|---:|---:|---:|
  | 15 | **6110.184** | — | 3.1334 | 5.1766 |
  | 20 | 7058.632 | +15.5% | 3.6198 | 5.9831 |
  | 25 | 7893.935 | +29.2% | 4.0482 | 6.6931 |
  | 30 | 8648.939 | +41.5% | 4.4354 | 7.3347 |
  | 40 | 9989.194 | +63.5% | 5.1227 | 8.4733 |
  | 50 | 11169.775 | +82.8% | 5.7281 | 9.4762 |
  | 60 | 12236.982 | +100.3% | 6.2754 | 10.3826 |

  该 Σ 与 `[E]/01_audit/inventory.json` 的 `routes.transitions.total_footprint_mm =
  6110.183756755` 完全一致（交叉核对通过）。**影响**：fanout 之后 landing pose
  `A = P + (lead + footprint)·d`、`B = P + (lead + footprint)·d`
  （`layer2d.py:2164-2214`；`assemble.py:11,216`），
  所以 R 增大 → 每侧 landing 深入板内 `footprint` 差值（最大 +3.30 mm @R40），
  body 可用板深减少，且引线上限 `LEAD_CANDIDATES` 最大仅 16 mm（`fanout.py:72`），无法补偿更多。
- 同侧端口对的可行性（已有审计的实测，非本次重算）：
  `r15/RADIUS_AUDIT.md` §5 第 5 条：32640 对同侧端口对中，R15（d≥30 mm）可行
  20098 对 = **61.6%**；R40（d≥80 mm）仅 6706 对 = **20.5%**。
  这是 R 增大最直接的通量代价。

## 3.3 D56 同平面冲突索引：`SAGITTA_MM` 是什么、大弧为什么相关

`D56Index.__init__(width=0.05, gap=0.125, sagitta=0.0005, cell=1.5,
min_cross_angle_deg=5.0, crossing_policy='exact', max_half_window=4.0)`
（`d56/index.py:114-116`）。`SAGITTA_MM` 在这里的唯一作用：

- 交叉窗口的**数值安全余量**：`self._window_margin = 2.0 * self.sagitta`（`136`），
  加到窗口边缘上（strict：`718` 的直线窗口、`737-738` 的弧窗口；
  legacy：`390` `half = clearance/sine + 2*sagitta`）。
  `sagitta=0.0005` → 余量恒为 **1 µm**。
- 基线调用点都传 `sagitta=0.0005`：`layer2d.py:1435-1436`、
  `fanout.py:642-645`（`FS.SAGITTA_MM`）、`world_adapter.py:40-41`、
  `native3d/crossing_cache.py:43-45`、`native3d/blocker_analysis.py:283-285`、
  `xyzrouter/g5/model.py:81,249`。

同一个常数在**别的模块**里才是"弧弦高（chord sagitta）预算"：
`geometry.py:190-212` `sample(primitives, sagitta=.0005)`（
`step = 2*acos(1 - sagitta/radius)`，`204`）；
`conflicts.py:367-369` 同样公式生成 broad-phase 弦折线；
GDS 导出 `abcd/export.py:53-54` `GDS_SAGITTA_MM=0.0005`、`fslw/combine.py:47`。
`d56/index.py` 本身**不做弦近似**（用精确 primitive 解析式），所以它对这个常数的使用只是 1 µm 余量。

**R 增大时的影响（推导）**：
1. 弦数随 `sqrt(R)` 增长——同一 `sagitta=0.0005` 下 90° 弧的弦数：
   R=15 → **97**，R=20 → 112，R=25 → 125，R=30 → 137，R=40 → **158**，R=60 → **193**，
   R=100 → 249（`step = 2*acos(1-0.0005/R)`，`conflicts.py:367-369`、`geometry.py:204`）。
   故 GDS/SVG/几何采样的顶点数约按 `sqrt(R)` 增长（文件体积与下游离散化成本），
   但**绝对表示误差不随 R 变大**（sagitta 是绝对上界）。
2. 1 µm 窗口余量不随 R 缩放：5° 交叉的名义半窗 `0.08/sin5° = 0.9189 mm`（推导；
   `clearance=0.08` 见 `config.py:14`），1 µm 只占 0.11%，所以**不需要**随 R 放大。
3. 因此 SAGITTA 层面：更大 R **不破坏正确性**，只增加顶点数；真正的破坏发生在
   窗口/角度判据（§3.4、§3.5）。

## 3.4 `d56/index.py` 的交叉窗口逻辑

策略：`crossing_policy ∈ {'legacy','exact','strict'}`（`119-120`）；
1024 主线用 `'strict'`（`layer2d.py:1435-1437`、`fanout.py:645`）。

strict 的实现路径：
- `_evaluate_strict`（`565-794`）：先做精确相交/距离（`647-688`），
  角度 `sine = |t_a × t_b|`（`673-674`）；`sine < min_sine` → `'tangent_touch'`（`677-681`）。
- 每个交叉点沿两条路线各求窗口边缘 `_window_edge`（`422-516`）：
  目标距离 `target = limit = clearance - 1e-7`（`135`），
  用 3 点粗探 + Illinois 式二分（`491-516`）找"距离首次 ≥ 0.0799999 mm"的弧长 `h`；
  **上限 `cap = min(self.max_half_window, room)`，`max_half_window = 4.0 mm`**（`47,436`）。
  在 cap 内始终未离开净空带 → 返回 `None`（`484-487`）→
  `result.reason = 'crossing_window_excessive'`（`732-736`，整体拒绝）。
- 直线-直线交叉：窗口半宽取 `clearance + margin`（`715-719`），无误差（正交 sines=1）。
- 窗口叠加 → `'crossing_window_overlap'`（`758-770`）；
  窗口外仍必须精确满足 `clearance - 1e-7`（`771-790`）。
- 其他拒绝：`overlap`（`648-652`）、`double_cross`（`663-667`）、
  `endpoint_touch`（`682-686`）。
- legacy 策略另有 `check_outside`（`130-134`）与 `_legacy_outside`（`797-816`），仅用于审计对比。

**R 增大时的破坏机制（由常量推导）**：
1. 窗口按真实弧几何求解，所以 R 越大弧越平直，0.08 mm 净空带离开得越慢（曲率项
   ≈ `s²/(2R)`）。半径 15 时窗口半宽对 5° 交叉约 0.919 mm（名义值），远小于 4 mm cap；
   但当交叉接近相切、曲率朝向对方时，离开净空带几乎只靠曲率：
   `s ≈ sqrt(2·R·0.08)` → R=15 需 **1.55 mm**，R=40 需 **2.53 mm**，R=100 需 **4.00 mm**。
   即 **R ≳ 100 mm 时 4 mm cap 开始成为硬上限**，`crossing_window_excessive` 会吞掉更多浅角交叉。
2. 更早生效的是角度门（§3.5）：若弧向对方弯曲，交叉后的间距
   `≈ s·sinθ − s²/(2R)`，在 `s = R·sinθ` 处取极大 `R·sin²θ/2`；
   要求该极大 ≥ 0.08 mm 才有可闭合窗口 → `R ≥ 0.16/sin²θ`。
   对最小允许角 5°：`R ≥ 21.0 mm`。**在 R=15 时，5° 的"弧向对方弯"交叉根本无法在
   4 mm 内闭合窗口**，等效最小角升到 `asin(sqrt(0.16/15)) ≈ 5.93°`；
   R=40 时该曲率条件已满足，角度门回到 5.0°。这两条都是常量算术结论，不是实际拒绝统计。
3. 因此 sweep 时必须重新统计 `crossing_window_excessive` 与 `crossing_window_overlap`
   的数量，并检查 4.0 mm cap（`d56/index.py:47`；同样的 4.0 被
   `xyzrouter/g5/model.py:82,249`、`xyzrouter/g4/independent_metrics.py:72` 复制）。

## 3.5 最小交叉角处理：`min_cross_angle_deg → min_sine → 哪些角非法`

- `d56/index.py:45` `MIN_ANGLE_DEG_DEFAULT = 5.0`；
  `126` `self.min_sine = math.sin(math.radians(float(min_cross_angle_deg)))`。
- 判定：`sine = |t_a × t_b| = sin(交叉角)`；`if sine < min_sine: reason='tangent_touch'`
  （非 strict 路径 `357-363`；strict 路径 `677-681`）。
  → **交叉角 < 5.0° 一律非法；恰好 5.0° 合法**（严格小于）。
- 构造端全部传 5.0：`layer2d.py:1435-1437`、`fanout.py:642-645`
  （`FS.MIN_CROSS_ANGLE_DEG`，`fslw/config.py:23`）、`world_adapter.py:40-41`、
  `native3d/crossing_intervals.py:87`、`native3d/arc_crossing_analysis.py:74`、
  `xyzrouter/g4/independent_metrics.py:71`。
- 验收端同样 5.0：`fslw/validate_fslw.py:71` `MIN_CROSS_ANGLE_DEG=5.0`、
  `118` `STRICT_SINE_MIN=sin(5°)`，用于 `1406` 的 `sine < STRICT_SINE_MIN` 拒绝；
  `MAX_HALF_WINDOW=4.0`（`72,116`）。
  `CROSSING_SMALL_ANGLE_DEG=10.0`（`70`）**只是报表分档阈值**（`1902-1903,1950,2562`），不参与拒绝。
- **基线余量极小**：冻结基线 1283 个交叉事件的**最小交叉角 = 5.153763°**
  （`[E]/00_baseline_frozen/crossing_stats.json` 的 `crossing_events[*].angle_deg`；
  同值见 `[E]/01_audit/inventory.json` `crossings.recount.min_angle_deg = 5.153763467155499`，
  且 `recomputed_crossings = published_crossings = 1283` 校验通过）。
  离 5.0° 门槛只有 **0.1538°**。本次只读统计的角度分布：
  `<5°: 0`、`<10°: 17`、`<15°: 78`、`<20°: 109`、`<30°: 161`、中位数 **63.26°**、
  `90°: 1147`（`[E]/01_audit/inventory.json` `crossings.recount.angle_thresholds`
  给出 `lt_15:78, lt_30:161, lt_45:304, lt_60:575, lt_90:1147`）。
  → 角度门在已接受布局上几乎"顶格"，任何几何变化（含 R 变化）都可能新增
  `tangent_touch` 拒绝，而门槛本身不用改。

## 3.6 弧族检查：`fslw/validate_fslw.py` 的 `_check_arc_family` / `_pair_reason`

**它强制什么几何**（`[R]/four_side_1024/fslw/validate_fslw.py`）：

1. `check_route_primitives(..., radius=RADIUS, ...)`（`617-619`）检查 2：
   `665-671`
   ```python
   # 2) radius exactly R for every arc (tol 1e-9)
   if prim.kind == "arc" and abs(prim.radius - radius) > RADIUS_TOL:
       radius_ok = False
       errors.append(f"arc_radius:{index}:{prim.radius:.12g}")
   ```
   → **同一条路线内所有弧半径必须等于同一个全局 R（1e-9）**。
2. 检查 3：`_check_arc_family(prims, errors, radius)`（`582-614`）：
   除 90° 四分之一弧（`595`，`QUARTER_TOL=1e-9`）外，**任何非四分之一弧必须与紧邻的
   另一段弧构成合法 short-S 对，且两弧之间不得有直线**（`600-605` 的 `gap <= POSE_TOL`）。
   否则报 `short_s_unpaired_arc`（`611`）；成对但不合法报
   `short_s_pair_invalid:{i}:{j}:{reason}`（`609`）。
3. `_pair_reason(a, b, radius)`（`543-579`）强制：
   - `SWEEP_TOL < |θ| < π/2 - SWEEP_TOL`（`555`，`θ=|a.sweep|`）；
   - 两弧 `|a.sweep| == |b.sweep|`（`557`）、**反向扫掠**（`559`）；
   - 真实位移满足 `lateral = 2R(1−cosθ)`（`566,570`）、
     `longitudinal = 2R sinθ`（`567,572`）；
   - `0 < lateral < 2R`（`568`）；
   - `θ = acos(1 − lateral/(2R))` 自洽（`576-578`，即原始 AutoRouter short-S 公式）；
   - 注释明说 R=40 时 θ 可接近 90°、横向位移可达 80 mm，因此"用真实位移而不是小角近似"（`550-552`）。

**为什么今天混半径一定被拒**：

- 检查 2 直接要求 `prim.radius == radius`（全局值）→ 任何异半径弧报 `arc_radius`。
- 即使绕过检查 2，`_pair_reason` 只用**一个** `radius` 计算 `2R(1−cosθ)`、`2R sinθ`
  与 `acos(1−d/(2R))`；两弧若半径不同，`lateral/longitudinal/theta` 至少一项失配
  （`lateral_displacement_mismatch` / `longitudinal_displacement_mismatch` /
  `theta_displacement_inconsistent`）。
- `fslw/geom.py:93-95` 的 short-S 构造器本身要求 `|shift| < 2R`，
  且生成的弧半径就是传入的 `radius`；`fslw/geom.py:147-157` 的 `opposite_tracks`
  也用同一个 R 同时决定 `dx<2R` 分支与 track 范围 → 一个 route 内不可能出现两套 R。
- 3D 侧同样：`fanout.py:1407-1409` `radius_15` 要求正/反向 transition 的
  `radius_mm == RADIUS_MM`（1e-12）；`validate21.py:1235,1248` 要求声明半径精确 R15。
- **注意分工**：`d56/index.py` **不做弧族检查**（它只用真实几何做碰撞/交叉/间距），
  所以混半径在 D56 碰撞层是"可通过"的，被拒绝发生在单路线族验收层
  （`fslw/validate_fslw.py` / `validate21.py` / `fanout._transition_audit`）。
  这意味着"允许 R≥15 的混合半径族"需要改造的是**族验收器**，不是碰撞索引。

---

# 4. R15_BENDING_MODE_MISMATCH_AUDIT 的定量结果（R=15 单点）

来源：`[A]/report.md`（BPM/辐射报告，2026-11-29）+ 其 CSV/JSON 数据文件。
**引用约定**：本节及 §5 中省略前缀的 `report.md:`、`ppt_summary.md:`、`validation.json`、
`modes/*`、`mismatch/*`、`radiation/*`、`single_transition/*`、`paired_transition/*`、
`full_board_loss/*` 均指 `[A]/` 下的同名文件。
其 A 方案即本审计冻结基线（`routes SHA-256 35d7ebed...`，`[A]/validation.json`），
本次审计对 A/B 两套 routes 重新计数：A `1950` 条 transition / `1848` 条平面弧，
B `1954` / `1966`，半径全部 `15.0` → 报告 `report.md:13` 的
"R15 水平圆弧共 3814 段，垂直升降共 3904 次" = A+B 合计（1848+1966、1950+1954），
**计数自洽**。

## 4.1 模拟了哪些半径：只有 R = 15 mm

- `[A]/scripts/common.py:21-22`：`R_MM = 15.0`、`R_UM = 1000 * R_MM`；全文无其它半径。
- 扫描变量是**高度 h** 与**弧角**，不是半径：
  `[A]/scripts/common.py:24` `HEIGHTS = (50,100,150,200,250,300,350,400,450,700)` µm；
  `:25` `ANGLES = (1,2,3,5,10,15,30,45,60,90)` 度。
- 单弧几何：`θ = acos(1 − h/(2R))`、`L = 2Rθ`、`dXY = sqrt(4Rh − h²)`（`[A]/report.md:17`）。
- **因此现有数据对"半径作为自变量"没有任何点**：R15 是唯一模拟半径，
  R20/R25/R30/R40… 的 BPM/辐射结果**不存在**。

## 4.2 模式与恒曲率辐射（R=15）

| 量 | 数值 | 数据文件 |
|---|---|---|
| 直波导基模 Re(neff) | 1.50455876 | `[A]/modes/eigenmodes.csv`；`report.md:41` |
| 正/负曲率基模 Re(neff) | 1.50457878 | 同上；`report.md:42-43` |
| 弯曲平面内 / 正交高阶模 | 1.50189871 / 1.50191119 | 同上 |
| 基模 x 质心（正/负弯） | +0.399 / −0.399 µm（反转差 **0.799 µm**） | 同上；`report.md:42-43,67` |
| 基模 4σ 横向尺寸 | 9.253 → 9.233 µm | `report.md:45` |
| 导模数（> nclad=1.5） | **3**，下一支 ≈1.499866 | `[A]/modes/straight_spectrum_count.csv`；`report.md:45` |
| 基模纯弯曲辐射率 | **< 1×10⁻⁵ dB/cm**（数值检测限；最大表观 7.57×10⁻⁷） | `[A]/radiation/summary.json`；`report.md:51,55` |
| 90° 弧（23.562 mm）基模辐射 | **< 2.36×10⁻⁵ dB** | 同上 |
| 弯曲平面内高阶模辐射率 | **0.144 dB/cm**（扫描 0.135–0.171），90° 弧 **0.340 dB** | 同上；`report.md:52` |
| 正交高阶模辐射率 | 0.0084 dB/cm，90° 弧 0.0198 dB | 同上；`report.md:53` |
| 单次真实 S 弯（最大 700 µm、弧长 6.493 mm）基模检测限贡献 | **6.5×10⁻⁶ dB** | `report.md:55` |

原始数据：`[A]/radiation/arc_angle_scan.csv`（每角度/模态的 `nominal_attenuation_db_cm`、
`nominal_radiation_db`、`power_fraction`、`ground_detection_db`、`status`）、
`[A]/radiation/eigen_convergence.csv`（网格/CAP 收敛）、
`[A]/radiation/summary.json`（`bent_attenuation_db_cm` 三项）。

## 4.3 曲率接头（junction）失配

| 接头 | 输出基模 | 输出高阶导模 | 全部保留导模 | 保留导模之外 | 基模失配 |
|---|---:|---:|---:|---:|---:|
| A：直→正弧 | 99.2561% | 0.7365% | 99.9926% | 0.0074% | 0.0324 dB |
| B：正弧→负弧 | 97.0553% | 2.8877% | 99.9430% | 0.0570% | 0.1298 dB |
| C：负弧→直 | 99.2561% | 0.7415% | 99.9976% | 0.0024% | 0.0324 dB |

（`[A]/mismatch/junction_efficiencies.csv`；`report.md:63-65`）
- 曲率反转处两侧基模质心差 0.799 µm，这是 B 接头 2.8877% 高阶模份额的来源（`report.md:67`）。
- 三个接头基模重叠损失相加 **≈0.195 dB**；完整 S 弯须按**复振幅**级联
  `U_S = J(−→0)·D−·J(+→−)·D+·J(0→+)`（`report.md:67-72`）。
- 一阶近似下三接头对高阶模贡献 **1 : −2 : 1**，功率 ∝ `sin⁴(Δβ·Rθ/2)`
  → 模间相位决定增强/相消（`report.md:74`）。100/200 µm 半弧相位接近 5π/7π（转换大），
  150/250/400 µm 接近 6π/8π/10π（近相消）。复幅度矩阵见
  `[A]/mismatch/overlap_matrices.csv`。

## 4.4 单次升降与两段 S 弯（真实 20 高度，R=15）

`[A]/single_transition/height_scan.csv`、`bpm_base.csv`（BPM 主结果）、
`bpm_energy_balance.csv`（能量盘点）、`four_group_controls.csv`（四组等长直参考对照）、
`arc_independent_comparison.csv`（短弧独立频域对照）。报告表（`report.md:91-102`）：

| h (µm) | S 弧长 (mm) | 均匀传播 (dB) | 基模附加 (dB) | 全导模附加 (dB) | 高阶导模功率 (%) |
|---:|---:|---:|---:|---:|---:|
| 50 | 1.732 | 0.0087 | 0.0888 | 0.0055 | 1.898 |
| 100 | 2.450 | 0.0123 | **0.5158** | 0.0117 | 10.926 |
| 150 | 3.001 | 0.0150 | 0.0032 | 0.0014 | 0.040 |
| 200 | 3.466 | 0.0173 | 0.4855 | 0.0139 | 10.254 |
| 250 | 3.876 | 0.0194 | 0.0010 | 0.0010 | 0.001 |
| 300 | 4.246 | 0.0212 | 0.3313 | 0.0110 | 7.088 |
| 350 | 4.587 | 0.0229 | 0.2084 | 0.0085 | 4.487 |
| 400 | 4.904 | 0.0245 | 0.0011 | 0.0011 | 0.001 |
| 450 | 5.203 | 0.0260 | 0.2913 | 0.0106 | 6.239 |
| 700 | 6.493 | 0.0325 | 0.3005 | 0.0111 | 6.426 |

**注意：这条"基模附加 vs h"曲线明显非单调**（0.0032 ↔ 0.5158 dB 交替），
由模间相位 `sin⁴(ΔβRθ/2)` 决定；`report.md:106-112` 进一步给出两段 S 弯的
恢复/相消：直波导基模与高阶模拍长 **0.490 mm**；100 µm 往返全相位扫描
基模附加 **0.026–2.175 dB**、全导模 **0.025–0.093 dB**，而"两个单次结果直接相加 = 1.032 dB"。
真实局部的两段结构：A151（50 µm，间隔 1.205 mm）与 B158（350 µm，间隔 8.600 mm）
复现 **≈0.012 / 0.019 dB** 基模附加（`report.md:89`）。
数据：`[A]/paired_transition/{gap_scan.csv,bpm_pairs.csv,relative_phase_scan.csv,frozen_intervals.csv,frozen_two_event_examples.csv,summary.json}`。

## 4.5 整板模型

`[A]/full_board_loss/{channel_models.csv,model_summary.csv,allowance_scan.csv}`；
报告表 `report.md:123-136`：

| 模型（A 方案） | 均值 (dB) | P95 (dB) | 最大 (dB) | 相对 M0 附加 P95 |
|---|---:|---:|---:|---:|
| M0（α·L，含曲线） | 0.765 | 1.227 | 1.412 | 0 |
| M1（基模纯辐射检测限情景） | 0.765 | 1.227 | 1.412 | **0.000074** |
| M2 基模逐事件筛查 | 1.282 | 2.120 | 2.930 | 1.112 |
| M2 全导模逐事件筛查 | 0.784 | 1.241 | 1.426 | 0.034 |
| M2 基模相位抹除 | 1.268 | 2.066 | 2.601 | 1.066 |
| M2 全导模相位抹除 | 0.828 | 1.277 | 1.462 | 0.130 |

B 方案同量级略高（`report.md:126-136`）。**M1 的结论**：纯基模圆弧辐射在全部线路上
最多额外 **0.000103 dB**（`report.md:146`），远小于最严 0.01 dB 预算；
即"R15 恒曲率基模辐射可忽略"。**M2 的结论**：若只收基模，单次转换/往返相位足以让
0.1/0.5 dB 预算成败翻转（A/B 都有，`report.md:146`；0.5 dB 阈值下 476/481 条超标，
`report.md:141`）；若收全部导模，0.5 dB 预算下不超（`report.md:142,146`）。

## 4.6 报告明确说"尚未验证"的部分

- `[A]/validation.json` `scope`："Scalar numerical-model checks. **Measured full-device bend
  loss and vector junction scattering remain unverified.**"
- `report.md:24`：本次是**圆柱坐标标量 Helmholtz + 标量分步 Fourier BPM**；
  仓库原有 FDTD/FDFD 验证对象是直波导、斜导、交叉、耦合，"**接头的矢量反射和全波散射仍无
  独立数值证据**"。
- `report.md:67`："局部散射、短程近场和后向功率需**全波分解**"。
- `report.md:152`：边界吸收含数值吸收；接头反射、真实折射率剖面、应力双折射、写入深度、
  弯曲过渡平滑度、实际接收模场"需进一步测量"。
- `report.md:119`："整板真实相干传播和严格损耗上界仍未获得"。
- `ppt_summary.md:15`："矢量全波与工艺实测待完成"。

---

# 5. 不可用的系数/结论，以及未来 RSoft 接口

## 5.1 明确不可用（代码与报告都这么说）

1. **没有按半径标定的 dB 弯曲损耗**。`fslw/config.py:26-31`：
   ```python
   BEND_LOSS = dict(status='unknown_uncalibrated',
                    note='no femtosecond-laser-written glass bend-loss function is known; '
                         'R=... mm is a geometry constraint only, not a measured loss value')
   ```
2. **没有交叉损耗标定**：`fslw/config.py:32-34` `CROSSING_LOSS = unknown_uncalibrated`，
   "crossing count is a geometric metric only"。
3. **唯一可用的传播损耗是约定值**：`fslw/config.py:24` `PROPAGATION_LOSS_DB_PER_CM = 0.05`
   （实验约定，非实测标定；`r15/README_R15.md` §5 亦声明"本轮不引入新损耗系数"）。
4. **没有 R>15 的任何光学结果**：BPM/辐射报告只有 R=15（§4.1），
   且其单次 S 弯基模附加量随 h 非单调（§4.4），**不能当作 R 的函数外推**。
5. **没有"半径-损耗系数"可插值**：`[A]/report.md` 全文只出现一个半径值 15；
   仓库中也不存在 R 扫描数据/目录（本次检索 `work/` 下无 RADIUS/R_SWEEP 实验目录）。
6. 已有的 R15 光学数字只覆盖：**局部接头失配 0.032/0.130/0.032 dB**、
   **恒曲率基模辐射 < 1e-5 dB/cm**、**单次 S 弯（按 h）0.001–0.516 dB 基模附加 /
   0.001–0.014 dB 全导模附加**、**两段 S 弯复振幅干涉**。它们都不是 R 的函数。

## 5.2 报告对未来 RSoft 接口到底说了什么

**报告中没有出现 "RSoft" 或任何具体全波软件接口约定**（对 `[A]` 目录
`*.md/*.json/*.py` 检索 "RSoft|Lumerical|FDTD" 只命中"矢量全波待完成"类表述）。
报告给出的是**缺口清单 + 实验建议**：

- 缺口：矢量反射、全波散射、后向功率、短程近场、真实折射率剖面、应力双折射、
  写入深度、弯曲过渡平滑度、实际接收模场（`report.md:24,67,152`；`ppt_summary.md:15`）。
- 建议的实验（不是软件接口）：`report.md:154`
  "用同批试片做**等长直线、孤立单 S、两个实际间隔的等高一上一下及长 R15 弧**，
  分别测**总导模透射**和**基模耦合**，配合**近场模态投影**"。
- 报告对"什么算交叉核验"给了量化容差：短弧（<4 mm）频域降阶 vs BPM 基模差
  ≤0.0036 dB、全导模差 ≤0.00034 dB；完整 S 弯基模差可达 0.039 dB
  （`report.md:153`）——这可以作为未来 RSoft 结果的**一致性门槛参考**。

**结论（审计判断，非报告原文）**：若引入 RSoft，它必须补的正是报告标为缺失的
**矢量/全波层**：弯曲接头的反射与散射、后向功率、真实折射率剖面与工艺扰动；
并且应先用上述标量 BPM/频域数字（§4.2–4.4）做交叉核验，再用于任何 R>15 的损耗论证。
现有资料**不支持**用 RSoft 之外的方法给出"半径增大 → 损耗下降 X dB"的定量结论。

---

# 6. 对可变半径实验的直接含义

1. **冻结基线是 100% R15 字面量产物**：1024 条 route 共 **1950 条 transition + 1848 条平面弧，
   半径全部恰好 15.0 mm**（本次只读重算 `[E]/00_baseline_frozen/routes_l3d.json`；
   与 `[E]/00_baseline_frozen/validator_report.md` 的
   `min flat-arc radius 15.0`、`min sampled transition radius 14.99999998` 一致）。
   因此半径实验必须**重新生成几何**，不能在冻结文件上"重验"。
2. **只有机制 A 影响 1024 主线**：`FSLW_PROCESS_RADIUS_MM` 只驱动旧 fslw/2.5D 分支
   （`fslw/config.py:19-20` + `r15/profile_r15.py:82`）；1024 主线由
   `fanout1024` 的字面量决定（`common.py:55`、`fanout.py:69`、`native3d/common.py:50`）。
   仅设环境变量**不会**改变 1024 几何。
3. **改 R 的最小侵入点**：`fanout1024/common.py:55` 与 `fanout.py:69`、
   `native3d/common.py:50` 三个常量 + 重新 import；不要依赖
   `profile_r15.patch_radius`（它明确不回填函数默认参数，`r15/RADIUS_AUDIT.md` §4 R1）。
4. **可直接复用的参数化 API**：`layer2d.footprint_mm(dz, radius=)`、
   `layer2d.synthesize_landings(..., radius=)`、`v2opt.candext.move_path(..., radius=None)`、
   `r15.u_geometry.u_candidates(..., radius=None)`、
   `native3d.transition.{transition_footprint,make_s_curve,build_excursion}(..., radius=)`、
   `fsd25d.path3d.make_transition(..., radius=)`。
   **不可直接复用**：`layer2d.route_layer/route_all_layers`、`fanout.candidate_transitions/plan_fanout`
   都没有 radius 参数，需要新增 cfg 字段或模块级注入。
5. **fanout footprint 的定量增长**（§3.2 表）：Σ 6110.18 mm（R15）→ 7058.63（R20，+15.5%）
   → 9989.19（R40，+63.5%）→ 12236.98（R60，+100.3%）；单条最大 5.18 → 8.47 → 10.38 mm。
   landing `A/B = P + (lead+footprint)·d`，body 端点随之内移，R 增大直接压缩 2D body 可用板深。
6. **transition shadow 按 sqrt(R) 增长**：`SHADOW_MM = sqrt(2R·0.05)`
   = 1.2247（R15）→ 1.4142（R20）→ 2.0000（R40）→ 2.4495（R60）mm
   （`native3d/common.py:54`）。注意当前代码对 shadow 有下限钳制
   `max(1.25, SHADOW_MM)`（`native3d/crossing_intervals.py:76`、
   `native3d/arc_crossing_analysis.py:65`），R15 实际用的是 1.25 mm；R≥16 后公式才接管。
7. **同侧可行性是最大的通量风险**：`min_feasible_separation = 2R`（`u_geometry.py:352-360`）
   = 30/40/50/60/80 mm（R15/20/25/30/40）；已有审计实测同侧端口对可行率
   **61.6% → 20.5%**（R15→R40，`r15/RADIUS_AUDIT.md` §5）。
8. **layer2d 的 2R/3R/4R/5R 阈值必须逐半径重算可行性表**（§3.1）：下界族与上界族方向相反。
   R=40 时 `ADJ_Z2_TURN`（需 `|bx|≥5R=200 mm`）、`OPP_DETOUR/OPP_DETOUR_BACK`
   （需 `by≥4R=160 mm`）、`OPP_Z2_SAME`（需 `u≥4R=160 mm`）在 150 mm 板上**永不可行**；
   而 `OPP_S2_SPLIT/OPP_S_Z`（`u<4R`）反而覆盖更大位移。净效果必须逐族重算，不能假定单调。
9. **D56 交叉判据的两处 R 敏感机制**：4 mm `STRICT_MAX_HALF_WINDOW`
   （`d56/index.py:47`）在 **R ≳ 100 mm** 时因弧曲率不足而开始否决浅角交叉；
   5° 角度门（`d56/index.py:45,126,357,677`）在基线已"顶格"
   （最小实测 5.1538°，余量 0.1538°，17/1283 个交叉 <10°）。
   半径变化即使不碰门槛也可能改变交叉角分布 → 必须重算
   `tangent_touch` / `crossing_window_excessive` / `crossing_window_overlap` 计数。
10. **`SAGITTA_MM` 不需要随 R 缩放**：它是绝对 0.5 µm 弦高 + 窗口 1 µm 余量
    （`d56/index.py:136,390,718,737-738`），R 增大只让每 90° 弧的 GDS/采样弦数按
    sqrt(R) 增长（97→158→193 @R15/40/60），属体积/性能成本，不是正确性问题。
11. **混半径今天一定被拒**：`fslw/validate_fslw.py:665-671` 要求每条弧精确等于单一全局 R，
    `_check_arc_family:582-614` + `_pair_reason:543-579` 用同一个 R 校验 short-S 对；
    `fanout.py:1407-1409`、`validate21.py:1235,1248` 同样精确 R15。
    若要"弧 R≥15 的混合族"，需要把这三处从"精确相等"改成"≥R_min 且按各自半径校验"，
    这是**验收器改造**，不是 D56 碰撞索引改造（`d56/index.py` 本身 radius-agnostic）。
12. **几何之外的一切可保持不变**：1024 端口契约、20 个物理高度、50 µm 层距、
    0.05 mm 真三维净空、D56 0.08 mm 同层净空、150×150×1 mm 玻璃都是 R 无关常量
    （`[E]/00_baseline_frozen/process_rules.json`；`validate21.py:118-125`；
    `[E]/01_audit/inventory.json` `process`），半径实验可以只改半径。
13. **不能从现有数据给出 R>15 的光学收益**：BPM/辐射报告只有 R=15，且
    单次 S 弯基模附加量随 h 非单调（0.0032 ↔ 0.5158 dB），基模纯辐射 <1e-5 dB/cm 检测限，
    接头失配 0.032/0.130/0.032 dB。可变半径实验**只能**报告几何/可行性/交叉数增量，
    光学部分最多把 R15 BPM 当"同半径锚点"；R>15 的损耗结论必须新做仿真（或 RSoft）。
14. **建议第一个 sweep 点取 R=25 mm（R=20 作最小改动对照）**：R=20 时 footprint +15.5%，
    但按 §3.4 推导，5° 浅角交叉的"等效最小角"仍为 `asin(sqrt(0.16/20))≈5.13°`；
    `R≥21.06 mm` 后才回到 5.0° 硬门，R=25 时等效角 4.59°<5°、5.0° 门完全接管——
    可干净隔离"角度门 vs 曲率窗"两种失效。R=40 是第二个自然点（历史 fslw 几何与
    `validate_fslw.py:65` 默认就是 40，但那是**另一套** 2D plane router，
    不能假设 fanout-first 主线在 R40 可用）。
15. **每次 sweep 必须重跑的验收链**（顺序固定）：fanout（`plan_fanout` + `validate_selected`）
    → 20 层 2D body（`layer2d.route_all_layers`）→ native-3D 换层 → G4/XYZ
    → 独立 `native3d.validate_native3d`（含 `validate21.check_radius` 与 strict D56）。
    半径常量、D56 索引参数、`SHADOW_MM`、层高表与冻结端口表必须在同一次运行内一致，
    否则会出现"R 已改但某模块仍按 15 判定"的静默失效——这正是
    `r15/RADIUS_AUDIT.md` §4 记录的 import 期绑定风险。

---

## 附：可复现性

本次所有统计均为只读重算：快照同一性（14 个关键文件 SHA-256 逐一比对，全部相同）；
`routes_l3d.json` 计数（1024 route / 1950 transition / 1848 flat arc / 半径全 15.0 /
Σ footprint(R) 表，与 `[E]/01_audit/inventory.json` 的
`routes.transitions.total = 1950`、`radius_mm = [15.0]`、`total_footprint_mm = 6110.183756755` 一致）；
交叉角分布（读 `[E]/00_baseline_frozen/crossing_stats.json` 的 1283 个 `angle_deg`，
与 `[E]/01_audit/inventory.json` `crossings.recount.min_angle_deg = 5.153763467155499`、
`recomputed = published = 1283` 一致）；报告 A/B 计数（A 1950/1848、B 1954/1966，
合计与 `[A]/report.md:13` 的 3904/3814 一致）。
报告半径变量检索：`[A]/scripts/common.py:21` 为唯一 `R_MM = 15.0`；`[A]` 目录无 RSoft 字样。

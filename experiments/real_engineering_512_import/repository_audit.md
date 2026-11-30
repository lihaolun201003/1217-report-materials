# 仓库审查

## 版本与入口

| 证据 | 查核结果 |
| --- | --- |
| 11.9 仓库 `833a009b411c75e327088ee02056f670851d1664` | 核对提交、实验目录、G4 归档、源码与原始连接表。该仓库保存 21 高度链及 G4 源码。G4 的 1185 次交叉结果属于该高度模型。 |
| 11.30 仓库 `8c753955674958172792ae50ba9fdd66ea056739` | 核对提交、实验入口、源码快照、分别归档的 20 高度 G4、G5 至 G7 最终解。G7 代码及数据提交为 `4cf5b3e`，之后的 `dbc4523`、`dbac228`、`8c75395` 分别补充工程可行性、传播与弯曲分析。 |
| 12.17 材料仓库 `e89d40e11ea80505c13c67e293321f0654782eee` | 主分支文件清单仅两份专利查新 Word 材料。该仓库提供文献背景，算法版本以带源码和验证结果的 11.30 材料为准。 |
| 本地相邻项目 | 核对 `OpticalWaveguideRouter2D` 的历史工作簿及原始入口，以及 `OpticalWaveguideRouter3D` 和 `OpticalWaveguideRouterNative3D` 的入口与本地版本。后两个项目用于追溯固定路线与通用 Native3D 原型，当前已验收链以 G7 冻结快照为底座。 |

公开索引。[11.9 主提交](https://github.com/lihaolun201003/11.9-second-report-all-work/tree/833a009b411c75e327088ee02056f670851d1664) · [11.30 主提交](https://github.com/lihaolun201003/1130-report-materials/tree/8c753955674958172792ae50ba9fdd66ea056739) · [12.17 材料目录](https://github.com/lihaolun201003/1217-report-materials/tree/e89d40e11ea80505c13c67e293321f0654782eee)

**当前最新的已验证优化入口是 G7。** 运行入口位于 G7 快照的 `fanout1024/xyzrouter/g7/run_g7.py:42,75,200`，其 `--start` 接收 G6 生成的三维 `routes_l3d.json`。G7 固定真实高度与升降过渡，搜索平面组合圆弧主体。最终 1024/1024，4353 次同层交叉、3566 对、最小交叉角 45.005917°，工程验证器、独立角度验证器及固定结构验证器均通过。最终路径 SHA-256 为 `2fac046c06a3e6decf3fe2ee965a21482fb724c13751673b8475969aa488e696`，与验收记录一致。[G7 报告](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/06_reports/G7_REPORT.md) · [G7 复现](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/REPRODUCTION.md) · [验收](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/g7_validation_verdict.json)

**从连接表开始的入口在 20 高度冷启动链。** `fanout1024/coldstart20/run_initial.py:49` 按 A–F 初始化端口、层分配、扇出、平面主体、三维装配和验证，接续 non-C4、Native3D、G123 和 G4。该链输出 1024/1024、1283 次交叉的独立比较基线。G5 引入交角约束和三维重分层，G6 的 `xyzrouter/g6/run_g6.py:74,193` 对高度和组合圆弧联合退火生成 4578 次交叉的 45° 解，G7 接着冻结其层序列。11.30 消融目录的 1202／3484 次记录来自另一组 G4 运行。上述记录按自身高度模型、输入指纹和验收规则解读。[冷启动复现](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/COLD_START_20_HEIGHT_1024/12_reports/REPRODUCTION.md) · [G6 报告](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/06_reports/G6_REPORT.md) · [11.30 复核](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/engineering_feasibility_audit/report.md)

## 已核对的连接数据

- 本地 `OpticalWaveguideRouter2D/data/fiberBoard256.xlsx` 和 `fiberBoard512.xlsx` 各有 256／512 行，表头同为 `Port1,Port2`，唯一有序编号对为 127／254，分别使用 32／64 个连接器位置编号。同一编号对可占用多个光纤槽。`main.py:79,138` 调用 `problem_graph.py:38` 的 `create_sim_space`，用两侧编号排列和槽位依次推导 XY。 `fiberBoard0data.xlsx` 是派生表，含 `index1,index2,sy,ly,dz,sx,lx,dx`。同名工作簿副本位于本地 3D 项目的 `docs/2d_routing/source_data/`。
- 对 11.9 主提交 `experiments/NEW_MANUAL_CSV_1024_FULL_CAMPAIGN/inputs/connectivity_1024.csv` 逐行以 `route_id` 对照 G7 最佳几何，1024 个有序端点对全部一致。归档 `BUNDLE_AWARE_NATIVE_3D` 中 CSV 同 SHA-256 `b77a5e46292029eda14c5b3e68354b39dc48c8e1674cf66dba6406144db4855c`。G7 的连接类别为 256 opposite、400 adjacent、368 same。后续 `NEW_MANUAL_CSV_1024_FULL_CAMPAIGN_Z2REV` 的同编号有序端点仅 513 条吻合。旧 V4 C4 CSV 的类别为 512、456、56。版本间的关系数或同名文件均需配合端点指纹复核。[原始 1024 连接表](https://github.com/lihaolun201003/11.9-second-report-all-work/blob/833a009b411c75e327088ee02056f670851d1664/experiments/NEW_MANUAL_CSV_1024_FULL_CAMPAIGN/inputs/connectivity_1024.csv) · [G7 最佳几何](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/routes_l3d.json)
- 实际 CSV 首列 `route_id` 为线路整数标识。每个端点用 `side`、`connector`、`row`、`column`、`channel` 表示。旧 2×16 MPO 以 `connector:row:column` 查端口，`channel` 是连接器内一基序号 `(row−1)×16+column`。 `relation` 按同边、邻边、对边分类。源端路径切向沿 `inward`，目标端路径切向沿目标 `inward` 的反向。当前新表沿用同一表头、键结构及角色，逻辑端口编号与真实连接器信息由 [解析报告](dxf_parsing_report.md) 解释。

可复核输入版本的命令如下。按上述规则拼出端点键后逐 ID 比较 G7 最佳几何的 `source_endpoint`、`target_endpoint`。

```powershell
git show 833a009:experiments/NEW_MANUAL_CSV_1024_FULL_CAMPAIGN/inputs/connectivity_1024.csv
git show 833a009:experiments/NEW_MANUAL_CSV_1024_FULL_CAMPAIGN_Z2REV/inputs/connectivity_1024.csv
Get-FileHash experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/routes_l3d.json
```

前两条在 11.9 仓库运行，最后一条在 11.30 仓库根目录运行。

## 代码位置与复用边界

下表相对 `experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/01_algorithm/code_snapshot/four_side_1024/`。历史参数列仅记录旧实验事实。

| 模块 | 位置与数据结构 | 512 工程接入 |
| --- | --- | --- |
| CSV 和端口 | `fanout1024/xyzrouter/paths.py:81` 的 `read_csv_rows`。`fslw/ports.py:81,93` 定义端点键与规则网格。`fanout1024/common.py:169,190,224` 的 `endpoints`、`_build_route_records`、`routes`。记录含 `source_xy`、`target_xy` 和两端 `inward`。旧入口限制 1024 并从冻结资产派生坐标。 | 本实验用原读表函数和显式端口字典。生产调用还需注入此字典，去除对 1024 固定规模、MPO 模板和 C4 轨道的硬依赖。 |
| XY 板面和方向 | `inputs.py:16,34,40` 的 `config`、`board_xy`、`load` 采用 150×150 mm 的旧正方形、左下原点，N/S/E/W 对应朝内的基向量。 `geometry.py:347` 的 `validate` 支持矩形或四元边界。`fanout1024/layer2d.py:529,1171` 的 `canonical_frame`、`_inside_board` 仍带原模型约束。 | 注入实测轮廓和两侧落点，区分板外约 50 mm 的引线与板内主体。路由搜索入口按确认的加工边界接收端口位姿。 |
| 接口及主体高度 | `fanout1024/common.py:45–69` 中老模型 Z1/Z2 为 0 和 0.5 mm。20 高度快照 `coldstart20/model20.py:129–154` 中为 0.025 和 0.525 mm，18 个主体层加两层可布线接口层。路径记录 `parts[*].z_mm`、`layer_z_sequence` 给出实际占用高度。G6 遗留的 assignment CSV 有 134 行与真实高度不同。 | 通过工程配置显式区分端口 Z、层 Z 和三维净距。当前两个 DXF 来源标签保留原编号并且物理高度留空。 |
| 冲突图和层分配 | `fanout1024/nonc4/assign_opt.py:82,100,224` 构造平面图、计同层边并优化分配。`xyzrouter/g4/joint_world.py:95,106,177` 为真实几何事件图与事务。G5 实验的 `01_algorithm/build_conflict_graph.py:54,126` 从实测同层交角建立共面冲突图，快照 `xyzrouter/g5/layer_solver.py:129,148,192` 负责实现层变更。 | 可从原始事件表建立线路对图，保留同对多次交叉的权重，制造约束确认后再给不同事件赋处罚。 |
| 模拟退火 | `xyzrouter/g6/sa.py:65` 的 `G6SA` 联合几何和高度，`xyzrouter/g7/sa.py:72,215` 的 `CandidatePool`、`G7SA` 负责固定层候选池和退火，`xyzrouter/g7/engine.py:53` 提供 `PlaneWorld`。接受后原子审查受影响层。 | 固定层优化可优先复用事务结构和种子控制。联合优化需替换历史分层和路径类别约束，并按本项目定义交叉可接受条件。 |
| 圆弧与组合圆弧 | `geometry.py:39,107,184,190,266` 的 `fillet_polyline`、`dubins`、`length`、`sample`、`intersections` 处理有符号弧。 `layer2d.py:199,444,785,927,1189` 有平面短 S 弯、候选组合及结构判定。 `l3d/paths.py:112,254` 计算竖直双圆弧和过渡落点。 | 已复用有限线弧求交和绘图采样。未来参数化弯曲半径、位姿、外引线和板界，并明确折线原样保留与候选圆弧生成的边界。 |
| 独立几何验收 | `fslw/validate_fslw.py:479,850,1598` 的解析净距、`prepare_route` 和严格 D56 成对策略。`native3d/validate_native3d.py:1678,2459` 的三维入口。`xyzrouter/g5/validate_g5_angle.py:1947` 独立角度验收。`xyzrouter/g7/frozen.py:65,115` 与 `g7/verify_fixed.py:34` 核对冻结结构。 | 已复用几何准备和无工艺阈值的有限几何核。`validate_import.py` 直接从 DXF 虚拟实体和 GEOS 独立复查。生产验收还需注入工程约束和真实 Z。 |
| 导出 | `outputs.py:108`、`d56/outputs_d56.py:842,878`、`fslw/combine.py:151` 为 GDS、几何 JSON、多层 GDS。本地 2D 历史 `wiring_bend_826.py:308` 导出 GDS，`wiring_rect_826.py:553` 导出 AutoCAD 脚本，3D `src/export.py:8,13,18` 含 CSV、JSON 及 GDS 入口。审查的 G7 快照中无直接的 DXF 导出。 | 本实验用 ezdxf 按原顶点及 bulge 重绘两份 DXF。未来加工导出再应用已确认的波导宽度、层号及 GDS 图层映射。 |

截至这次审查，实际运行的是 CSV 与有限 LINE/ARC 输入检查及独立 CAD 验证。G4–G7 优化和历史输出以提交内的验证凭证核对。

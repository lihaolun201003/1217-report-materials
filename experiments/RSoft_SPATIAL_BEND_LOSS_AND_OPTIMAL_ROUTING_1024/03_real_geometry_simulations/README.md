# 原生试件和真实路线对照

## 如何找到一件试样

从[几何清单](../geometry_inventory.csv)或[使用记录](../01_geometry_extraction/occurrences.csv)按板名和 1 起始的路线号查找部件标识。不同方案里的同一个路线号不保证具有相同路径。用标识读取[实际中心线](../01_geometry_extraction/centerlines.json)以及[原生配对读数](beam_pairs.csv)。[计算定义](../02_native_rsoft_models/README.md)、[数值判据](../05_numerical_convergence/README.md)及[原始记录](../evidence/README.md)分别说明为何这样表示弯道、怎样判定可靠性和怎样复核单个算例。

| 试样 | 输入和参照 | 用途 |
|---|---|---|
| A 等长直导 | 同材料、截面、入口、网格、监视位置和边界 | 去嵌相同长度数值损耗。另用独立等长任务校验长直导前缀 |
| B 平面圆弧 | 历史及新板全部纯平面弧组。[标量整块](planar_blocks.csv)与[BeamPROP 检查](../05_numerical_convergence/planar_checks.csv) | 保留多弧块的相对转向，比较带出口段与前缀读数 |
| C 垂直双圆弧 | [10 种高度](vertical_laboratory.csv)的真实笛卡尔弯道及直导 | 两段反曲率相连，包含中点干涉。测试上下方向、光场和截面 |
| D 升降后平转再升降 | 从 Z2188 原路径截出完整几何，标识为 D 加 20 位十六进制哈希 | 与 Z2177 的同一对端点比较。直段、两组升降、平面弯道和接头的全部传播只算一次 |
| E 倾斜双圆弧 | 真实 `skew_turn`，保留两段空间曲率向量 | 总体转向和升降由两段实际斜弧实现 |
| F 穿弯长坡 | 真实 `through_ramp`，保留斜直段、弧和纵坡连接 | 转向时由实际倾斜弧参与升降。按原数据类型保留零水平转角特例。独立类型 `long_ramp` 另列 |

表格列 `tier` 中的 C、F 等字母表示离散精度，和几何组别无关。`fund` 与 `guided` 分别是基模投影和三支导模的功率和。监视器 `window` 是数值计算窗内的功率。`conversion_db` 为基模损耗减三导模损耗。每个损耗先按自己的等长参考在功率域取比值，再转 dB。名义材料传播另加真实弧长乘 0.005 dB/mm，不能再把入口、出口延长段算入实际线路长度。

## 三类比较的样本单位不同

**已用组合件。** [逐件数据](../14_tables/real_devices.csv)包括 Z1778 的 17 件、Z2177 的 21 件和 11 件 D 对照，按两种接收口径分别记录。可直接按路线号查 Z1778 第 741 路及 Z2177 第 637 路。[组表](../14_tables/real_groups.csv)中 `combined` 为有高度变化的所有空间组合件，`simultaneous` 要求至少一段倾斜圆弧，`other` 是其余组合件。`through_ramp` 是文件类型名，该类 115 件中有 31 件的水平转角为零。Z1778 使用该类型 16 件，其中 10 件参与弯中升降，6 件只在直行中改变高度。Z1778 另有 1 件 `skew_turn`，无 `long_ramp` 类型。`mean_db` 对试件平均，`sum_excess_over_1024_db` 才是该组对每路平均损耗的附加贡献。只看已采用的样本，不能推断把另一类形状装到同一地点的收益。

**同端点配对。** [11 个对应位置](../01_geometry_extraction/matched_endpoints.csv)中 3 个由 D 换成 E，8 个换成 F。起点、终点、切向及净高度按三维坐标核对。对这些对照，同时给出[逐档观测](../14_tables/local_pairs.csv)、[配对均值](../14_tables/local_pair_summary.csv)与[局部区间](paired_replacements.csv)。差值均为新方案减原方案。`observed` 行取该对双方都求过的最细一级，`propagation_delta_db` 单列真实弧长差引起的传播增量。局部压力区间跨零时，不将差值符号写成已经确定的改善。

**完整路线。** 把局部旧走法作为一个整体传播，与分别测量 C、B、C 后相加会得到不同结果。两者的[直接比较](../06_physical_mechanism/D_vs_block_sum.csv)与[连续路线](../06_physical_mechanism/continuous_routes.csv)用于识别这一项。更换形状若改变与其他通道的间距，即使局部损耗更小也未必能安装。另见[同位置可行性](../04_parameter_sweep/installed_sites/site_feasibility.csv)、[设计域扫描](../04_parameter_sweep/README.md)和[整板预算](../09_board_evaluation/README.md)。

## 证据使用界限

- 几何中的各段在传播时连续传递完整复场。各终点单独配对去嵌，不把场复制到其他部件当作通用激励。
- [独立标量复算](scalar_pairs.csv)用于发现相位和离散误差，不能取代原生结果。[原激励试验](legacy_launch_pairs.csv)只用于核对早期文件选择错误造成的差异。
- 原有交叉板按[穿越事件](planar_crossing/README.md)单独计价。邻近但不交叉的导波问题另作[串扰研究](../10_crosstalk_validation/README.md)，无可分辨的端口功率仍记录为未知。

## 冻结后的补充对照

[对账表](supplement/reconciliation.csv)按原生工程和匹配参考核对新增的可用记录。它们没有进入 v3.0 或候选路径权重。[整路观察](../06_physical_mechanism/continuous_routes.csv)含 15 个试件与直导的配对，按两种功率接收定义各列一行。同端点的 11 对**局部器件**均已完成。对应的整路 BeamPROP 成对比较没有一对同时具备两臂。Z2177 的 637、897 和 Z2188 的 697 有各自单臂记录，不能互配，也不以[事前预报](../06_physical_mechanism/whole/matched/predictions.csv)代替。

[更换 D 口径](../09_board_evaluation/D_reference_sensitivity.csv)后，Z2188 基模均值从 0.838688 降至 0.838647 dB，仍高于 Z2177 的 0.837949 dB。[逐件差表](../06_physical_mechanism/D_vs_block_sum.csv)中连续 D 减 C、B、C 的基模预算在 −0.012289 至 −0.000977 dB 之间，三导模合计差为 +0.008361 至 +0.057131 dB。两种口径都没有改变这 11 个位置的逐件优劣方向。

[后收网格表](supplement/late_grids.csv)中有 4 个与 v3.0 同类表示的空间件和 1 个不同表示的 50 μm 对照。Z1778 第 235 路的穿弯长坡（`7a6d4befd1a35f7ebd51`）在 X 档与 Z 档的基模读数分别为 0.274681 和 0.280058 dB。变化 +0.005377 dB，超过 0.005 dB 判据，仍在原压力范围内。三导模合计变化 +0.002301 dB。每种接收口径单独判定。

只在[诊断性复算](supplement/board_sensitivity.csv)里把这 4 个同类部件换成后收数据，O0 仅 1 路受影响，均值增加 0.00000525 dB。O1 和 O2 均无变化。该表覆盖原先的 73 份选择，追加的 R4 未在表内。V50 的后收标架读数不替换 v3.0 所用的笛卡尔读数。

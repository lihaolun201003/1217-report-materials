# 损耗感知的完整路径选择

[目标与上下界](../FINAL_RESULTS_TABLE.md) · [总证书](../optimality_certificate.json) · [主设计逐路结果](per_route_loss.csv) · [情景峰值](ceilings/results.csv) · [三目标前沿](three_objectives/pareto.csv) · [R4](robust32/R4/solution.json)

## 输入和单位

从[已认证原板](../../ZERO_CROSSING_1024/result/routes_ramp.json)及[历史证明](../../ZERO_CROSSING_1024/result/proof.json)读取 24 个整板文件。按线路及完整路径的规范 JSON 摘要去重。原板的 SHA-256 为 `2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624`。2026-12-13 03:09:53 UTC 完成 [v3.0 与原板核对](../09_board_evaluation/optical_gate.json)。03:11:18 UTC 才建立[优化数据](basis.json)。之后回收的在途试件只进补充表。

- [候选成本](candidate_costs.csv)每行对应一条完整备选路径。`index` 是全库从 0 起的索引，`route_id` 从 1 起，`variant` 是该路从 0 起的局部编号。解文件的 `selected_indices` 按通道顺序存放 1024 个局部编号。核对几何时同时比对 `route_hash`。
- [双口径逐路径预算](library_budgets.csv.gz)有 9427 × 2 行。`fund` 和 `guided` 使用相同的入射基模，接收端分别读取基模和三个导模的功率和。优化目标采用基模，三导模用于评估。每个损耗都先按等长直导去嵌，材料传播按实际弧长加入一次。计算细则见[整板规则](../09_board_evaluation/README.md)。
- 平面连续弧组有 257 项缺细档。276 条路径至少含一项此类弧组。其成本使用已有 M 档、同族已观察网格差及独立近似构造的压力上端。`guarded_blocks` 标记这些项。空间组合件按已登记整件计价，保留未收敛及仅有 M 档的标识。具体规则见[适用域](../08_optical_database_v3/README.md)。不能把 100% 可计价解释为 100% 原生收敛。
- [选择表](selection_map.csv.gz)和[统计表](all_statistics.csv)覆盖 73 份主解、对照及前沿解。追加 R4 的[选择与分量](robust32/R4/per_route_loss.csv)、[统计](robust32/comparison.csv)另存，合计 74 份、75,776 次路径选择。紧凑归档省略了部分前沿点的几何副本，所有 74 份均可从 24 个原始文件和摘要重建。[标准库导出工具](../scripts/export_design.py)会比对归档时的三维几何字节哈希。

## 模型与证明

令 $J_i$ 是第 $i$ 路的完整备选集，$x_j\in\{0,1\}$ 表示是否采用路径 $j$，$h_j$ 为逻辑升降次数，$c_j$ 为其基模损耗整数。采用 $N=1024$、$D=10^9$，每条路径单独四舍五入到 $10^{-9}$ dB。总和、上下界和重放均用整数。均值的单解取整差不超过 $5\times10^{-10}$ dB，按此目标选择时相对未取整均值的最优性代价至多 $10^{-9}$ dB。这个误差只描述整数化。

$$
\sum_{j\in J_i} x_j=1,\qquad
\sum_{j\in C} x_j\le 1,\qquad
\sum_j h_j x_j\le H,\qquad
\mu=\frac{\sum_j c_j x_j}{ND},\quad
p=\max_{j:x_j=1} c_j/D.
$$

$C$ 取互斥候选团，必要时再加双路径互斥。$H$ 仅在指定次数的实验中生效。已有 77 个带正对偶价格的互斥组给出升降下界 1778，因而 $H=1778$ 等价于固定次数。最大损耗给定上限时删除超限路径。若只最小化 $p$，下界是每路最小可用损耗中的最大值。第 610 路给出 1.394420792 dB，O2 和 O4 都以可行解达到该值，再在峰值约束内最小化均值。

### 74 份解各自证明什么

| 编号 | 约束与目标 | 归档证据 |
|---|---|---|
| O0 | 历史几何，最小化升降次数 | [原板](O0/routes_ramp.json) · [升降下界复算](../evidence/audit/acceptance.json) |
| O1、O2 | 固定 1778 次，分别最小化均值、峰值后均值 | [O1](O1/verified_bound.json) · [O2](O2/verified_bound.json) |
| O3、O4 | 无次数上限，分别最小化均值、峰值后均值 | [O3](O3/verified_bound.json) · [O4](O4/verified_bound.json) |
| O5 | 最小化 $\mu+0.1p$，两项各自下界都达到 | [联合目标](O5/verified_bound.json) |
| O6 | 限制峰值及每对条件性功率，最小化加权工程分 | [权重](O6/weights.csv) · [六次迭代](O6/iterations.csv) · [独立配对核验](O6/pair_replay.json) |
| O7 | 最小化逐路上端压力损耗的均值 | [压力目标](O7/solution.json) |
| E1、E2、E3、E4、E7 | 完全排除 276 条含平面缺 F 的候选，仅保留 9151 条。编号对应同号 O 组 | [排除对照](exclusion_results.csv) |
| P1779 至 P1814 | 每个升降上限下最小化均值 | [含两端点的 38 点前沿](../pareto_front.csv) |
| H1778 至 H1783，Q1779 至 Q1783、Q1794 至 Q1802 | 分别约束中间峰值、最低峰值，补做 20 份均值证明 | [114 格约束表](three_objectives/cap_grid.csv) |
| R0、R1、R2、R3 | 固定 1778 次，按指定情景筛选可用路径，再最小化名义均值 | [情景与筛选](ceilings/spec.json) · [独立证书](ceilings/certificate.json) |
| R4 | 同 R3 的 8318 条可用路径，最大化 32 个情景中最小的平均损耗收益 | [情景表](robust32/scenarios.csv) · [两次证明](robust32/R4/) |

O3、O4、O5 的三元组相同，均为 1815 次、平均 0.793116、峰值 1.394421 dB。它们相对 O0 分别改变了 540、541、543 路。目标值相同不意味着每条曲线相同。

### 下界为什么可以脱离求解器复核

1. [独立距离核验](../evidence/audit/distance_validation.json)直接从 24 个历史文件恢复直线与三维圆弧，用支撑函数极值、区间细分复查点对距离。62,871 条禁止组合均有[几何见证](../evidence/audit/geometric_edges.csv.gz)，其中 40,272 条适用 80 μm 阈值，22,599 条适用 50 μm 阈值。双精度复核的距离容差为 $2\times10^{-9}$ mm。
2. 用[15,438 个团](cliques.json.gz)压缩已知互斥。若某些未知冲突未进入母问题，可行域只会放宽，下界仍有效。每个候选上界单独复原整板，通过原验证器并另行核对原始曲线。74 份解合计出现 1,847,648 种共选组合，独立复核无违规、无未决项。端口、层高与半径也须通过。因此可行上界与放宽问题下界相等即可证明目标。
3. [整数核验器](../scripts/opt_replay.py)核实互斥组、条件推导、Chvátal–Gomory 切平面及按选或不选分开的两支。对 $Ax\le b$ 取非负整数价格 $w$ 和正整数比例 $s$，每个叶节点的和目标下界为

$$
\left\lceil\frac{\sum_i \min_{j\in J_i^{\rm live}}(s c_j+(A^\top w)_j)-b^\top w}{s}\right\rceil.
$$

   子域为空或用零成本得到正分离时，该节点不可行。两支取较小下界。重建根下界后，与已验证的整数可行目标比较。O5 合并两项各自已达到的下界。R4 使用下述额外证明。核验过程不需要重开优化器。

4. [总证书](../optimality_certificate.json)的 `groups.<编号>.result` 同时给出 `integer_lower`、`integer_upper`、`integer_denominator` 和 `gap`。例如 O1 为 $814552422005/(1024\times 10^9)$ dB。O2 的峰值为 $1394420792/10^9$ dB，次级均值为 $814614351730/(1024\times 10^9)$ dB。均值统计 CSV 用未取整成本。求解器日志中的浮点相对 gap 有时针对已移除常数的目标，最终证书使用重放的整数界。

## 比较前沿与模型改变

**两目标。** 1778 次取 O1，1779 至 1814 的逐整数上限用 P 组，1815 取 O3。38 个值严格下降，每个目标都达到对应上限。更大的升降次数无法使均值低于 O3。这里衡量的是最优均值随可用次数上限的变化，任意改一条路线多升一次没有同样的保证。

**三目标。** 峰值一定等于某条入选路径的成本。第 610 路给出可达下限，超过同次数上限下均值最优解峰值的方案会被支配。只须检查 1.394420792、1.414457147、1.422802555 dB 三档。若某个较宽松限制下的均值解已满足更严格的峰值上限，可直接沿用其均值下界和可行解。共 59 份证明覆盖 38 × 3 个条件，去重后有 53 个非支配三元组。[约束格与证明来源](three_objectives/cap_grid.csv) · [说明与摘要](three_objectives/summary.json) · [变动路线](three_objectives/changes.csv)

**条件性成对约束 O6。** 各路计分为 $c_j/D+0.001 L_j+0.05h_j+0.01r_j$，取 1024 路均值。$L_j$ 为 mm，$r_j\in\{0,1,2\}$ 是 XY 缩小 0.1% 与层距增大 2% 两种扰动后最小半径跌破 15 mm 的情景数。权重为本研究选定的工程取舍，目标分数没有实测损耗的含义。名义峰值限于 1.394420792 dB。给定[基模近邻压力假设](../10_crosstalk_validation/README.md)，每一个有向对的条件性功率比须不高于 O0 最大单对值的四分之一，即约 $4.8514\times10^{-15}$。若 $j,k$ 同时入选时任一方向超限，则加 $x_j+x_k\le1$。共检查 46 对通道、3818 种候选配对，加入 565 条约束。最后独立查遍 1,047,552 个有向对，最大值约 $4.7703\times10^{-15}$。未加入的成对条件只会放宽下界问题。整板的可行解还须通过这一全量检查。没有完整的物理串扰矩阵，故无法做真实端口串扰优化。

**R0 至 R3。** 先从[既有代价矩阵](ceilings/profile_costs.csv.gz)计算 O0 每个情景的峰值。R0 要求 22 个情景的峰值不增。R1 加入 O2 的名义峰值上限，按每路最佳选项核出情景峰值最小必要放宽量 0.022490048 dB，并以解达到。R2 用指定的 11 个情景限制峰值，另在全 22 项上观察。R3 同时要求全部 22 项与[十种局部工艺扰动](ceilings/process_costs.csv.gz)的峰值不增，排除含保护计价、缺项及超限者。R3 的剩余路径为 8318 条。没有把不齐全的工艺数据当成名义条件。[排除明细](ceilings/process_filter.json) · [逐设计结果](ceilings/evaluation.csv)

**R4。** 令 $M_s(x)$ 为情景 $s$ 下的平均预测损耗。与 R3 同一子库、同一升降数及同一峰值约束，最小化 $\max_s [M_s(x)-M_s(\mathrm{O0})]$。将 32 条均值差同时约束在一个变量之下。R3 的最小平均收益约 0.000074 dB，R4 提高到 **0.002554277 dB**。最弱项为 `contrast_minus`。可行上界为 $-2615580019/(1024\times10^9)$ dB。要严格改进，需要每个情景的整数和差值至多为 −2615580020。两棵分支树分别使用 133,191 与 110,977 个状态证明该条件不可行。重放逐节点核对正价格、整数乘法范围、变量删除条件和两个分支的完备性。[主核验](robust32/R4/verified_minimax.json) · [第二次核验](robust32/R4/verified_alternate.json)

此项保证只适用于所列 32 个情景。R4 有 200 条路线在名义条件下损耗增加，板级最大值没有增加。若允许每类部件在各自工程区间中变化，共享相同部件的价格后，R4 减 O0 的均值差区间为 −0.007796 到 +0.002349 dB，方向仍可能反转。[R4 的共享误差](robust32/shared.csv) · [其他方案](shared_pressure.csv)

## 日志、失败记录和重放

[求解与核验日志](logs/)保留了提前退出及失败记录。诊断时应结合最后的证书读取，不能将最后一个成功解替代中断记录。

- P1797 的[早期下界搜索](logs/proof_P1797_short.log)在 LP 阶段返回 Unknown。[采用互斥推导的搜索](logs/proof_P1797_probe.log)完成 9 个状态和 174 条切平面的证明，由整数核验器复查。
- [早期几何汇总](logs/tri_geometry.log)在 Q1798 的选择尚未生成时读取失败。待全部文件就绪后[重新验证](logs/tri_verified_geometry.log)。独立的原始曲线验证另见[距离报告](../evidence/audit/distance_validation.json)。
- R4 的[第二棵树首轮](logs/R4_strict.log)在界收紧后仍尝试对已固定的单选分组分支，触发断言。[过滤已固定组后](logs/R4_filtered.log)构造完整证明，再单独重放。两棵树的下界一致。
- 日志中的本机绝对路径已替换，未经替换文件的 SHA-256 见[原始日志对照表](../evidence/relative_opt_logs.csv)。

在本实验根目录运行下列命令。只读取已有成本、几何和证书，无需再次优化。

~~~powershell
python -B -I -S scripts/export_design.py --check
python -B scripts/acceptance.py --only proof
python -B scripts/acceptance.py --only geometry
~~~

完整重放还包括数值、停派和光学版本核验，详见[复现说明](../REPRODUCE.md)。

# 从一件器件到一块板的统计口径

[主要结果表](../FINAL_RESULTS_TABLE.md)可直接阅读。此目录保留逐件计算和汇总时各自的分母。功率口径 `fund` 指接收基模，`guided` 指接收三个导模的功率和。传输方向均从布线输入端到输出端。

| 表 | 行数 | 统计单位 |
|---|---:|---|
| [真实器件](real_devices.csv) | 98 | Z1778 的 17 件、Z2177 的 21 件及传统 D 的 11 件，各有两种功率口径 |
| [器件分组](real_groups.csv) | 56 | 板、子集、接收口径、网格或最细可用档次 |
| [局部同位姿对照](local_pairs.csv) | 116 | 11 处位置，按实际共同档次成对，并另列每对最细档次 |
| [成对统计](local_pair_summary.csv) | 24 | 全部、E、F 三类，两种接收口径及 M、F、U、observed 四种读法 |
| [普通双圆弧步高](vertical_frequencies.csv) | 240 | 12 块历史板 × 两种口径 × 10 个步高 |
| [次数与步高组成](vertical_count_mix.csv) | 24 | 每块历史板、每种口径相对 Z1778 的分解 |

## 怎样复核正文中的均值

1. 在 `real_devices.csv` 中选 `board=Z1778`、`scope=fund` 和 `simultaneous=True`。对 11 行 `observed_db` 求均值得 0.159531 dB。把相同 11 行求和除以 1024 才是其对全板平均附加损耗的贡献，约 0.001714 dB。17 件全计得到约 0.002293 dB。`observed` 指冻结时的配对数值观测，包含未收敛项，工程状态见 `status`。
2. 在 `local_pairs.csv` 选 `grid=observed`、`scope=fund`。`compared_tier` 才是这对实际共同使用的精度。`delta_db` 是新减旧的附加损耗，另加 `propagation_delta_db` 得到局部总差。先对 11 处求和再除以 1024，得到 −0.0006974 dB。不同档次和 `observed` 不能当成额外样本叠加。
3. `simultaneous` 要求至少一段倾斜圆弧。`other` 也属于空间组合件。`combined` 为这两组之和。避免把穿弯长坡格式中的直行特例算成弯中升降。D 用 `Z2188_D` 标记，整板统计的板名为 `Z2188`。

## 升降次数与步高效应怎样拆开

普通垂直双圆弧按件计，不拆开内部圆弧。Z1778 采用 1761 件普通双弧与 17 件组合结构。只对普通双弧，记被比较板有 $n$ 件、每件平均附加损耗 $c$，基准为 $n_0,c_0$。采用对称分解

$$
\frac{nc-n_0c_0}{1024}=
\frac{(n-n_0)(c+c_0)}{2048}+
\frac{(c-c_0)(n+n_0)}{2048}.
$$

右侧第一项为次数贡献，第二项为步高组成贡献。Z8204 相对 Z1778 的两项分别为 +0.425189 和 −0.052573 dB，合计 +0.372615 dB。余下的整板损耗变化还需计入传播、平面弯与空间组合件。

[器件表程序](../scripts/real_tables.py) · [普通升降分解与绘图](../scripts/fig_vertical.py) · [历史逐路预算](../per_route_loss.csv) · [优化逐路选择](../11_loss_aware_milp/README.md) · [原生试件说明](../03_real_geometry_simulations/README.md)

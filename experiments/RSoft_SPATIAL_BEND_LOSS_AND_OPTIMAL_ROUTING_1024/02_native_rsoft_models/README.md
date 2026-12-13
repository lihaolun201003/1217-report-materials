# 原生传播模型、坐标与功率计量

## 仿真回答的问题

研究在 1.31 μm 波长下，从方芯直波导基模入射，经过**完整**空间结构后，有多少功率仍可由目标基模或三个标量束缚空间模接收。芯区 7 × 7 μm，芯、包折射率 1.5065 和 1.5000，均匀材料损耗先关闭。传播预算另加 0.05 dB/cm。这里的“三导模”包含基模、X 奇模、Y 奇模，不代表任意偏振的所有矢量导模。

主要计算用 BeamPROP 2020.03 的三维网格，横向保留两个坐标。普通垂直双圆弧用历史原生笛卡尔工程独立复算。大角度空间中心线用随弧长平行移动的截面与等效折射率，在同一份三维工程中保持复场连续。每个结构带入、出口参考直段。模拟的单向性、标量近似、随动方芯方向和接收模态均是物理假设。

## 几何如何进入 BeamPROP

设板面坐标中的中心线为 $\mathbf r(s)$，法平面中任一点为 $\mathbf r(s)+x\mathbf e_x(s)+y\mathbf e_y(s)$。[标架约定](../01_geometry_extraction/README.md)给出有符号内向曲率 $(\kappa_x,\kappa_y)$。弧长方向的尺度因子为

$$
h=1-\kappa_x x-\kappa_y y.
$$

此处的减号来自内法向。弯道外侧的等效折射率较高。采用 $n_\mathrm{eff}(x,y,s)\simeq n(x,y)-1.503(\kappa_x x+\kappa_y y)$，由原生 `PROF_STEPINDEX` 芯区和 `PROF_USER` 线性梯度叠加实现。1.503 是梯度乘子的近似值。每段只改变曲率向量和长度，传播器的全局 z 轴度量弧长。光场在每次曲率和弯曲平面变化时原样继续，出口才做接收分析。横向梯度在整个求解窗口内生效。若将工程作为普通直波导或将图形窗口中的轴当成板上投影方向解读，会得到错误的几何印象。

这一近似保留弯曲方向、模式转换和段间相位。完整弯曲坐标变换通常还涉及介电、磁导张量与矢量项，详见 [Shyroki，Exact equivalent straight waveguide model for bent and twisted waveguides](https://backend.orbit.dtu.dk/ws/files/3801367/Shyroki.pdf)。这里没有求解任意三维扭曲波导的全矢量双向散射问题。空间圆弧内最大转角也不能当作单步传播偏角。在局部坐标中步进沿切向进行，仍需用独立的笛卡尔几何检验近似。

[生成器](../scripts/beam.py)与[原生实验队列](../scripts/study_jobs.py)生成可直接检查的 `.ind`。本机安装的 RSoft CAD 2020.03 手册 `4.F` 说明截面方向，模拟弯曲部分说明等效折射率的径向变化。BeamPROP 手册 `3.D.2` 说明文件激励定位，`7.B.2` 说明宽角选项。高阶 Padé 是针对单向近轴传播误差的额外检查，相关原理见 [Hadley 1992，Wide-angle beam propagation using Padé approximant operators](https://opg.optica.org/ol/abstract.cfm?uri=ol-17-20-1426)。所有本机手册只作参考，不随仓库分发。

## 独立检查

| 检查 | 实测结果 | 适用范围 |
|---|---|---|
| 反推原始几何 | [184 组姿态重建](../evidence/audit/pose_replay.csv)通过 | 校验实际传入的弧长和曲率序列 |
| 芯区和梯度 | [367 个原生剖面](../05_numerical_convergence/native_planes.csv)通过，反演宽高 7.00000～7.00039 μm | 49 组优先结构及对照的各基元与参考平面 |
| 旧版双圆弧法向宽度 | [26 个原始剖面](../05_numerical_convergence/vertical_sections/index.csv)误差小于 0.00011 μm。另有 26 个重复补偿的反例，法向宽度最多增加约 0.157 μm | 仅原始 `TAPER_ARC` 参与垂直升降计价。目录内带 `normal` 的实验是重复补偿对照 |
| 端点处梯度 | [63 个接缝平面](../05_numerical_convergence/joint_index.csv)最接近左段或右段，未见两个梯度相加。[同曲率人工拆段](../05_numerical_convergence/joint_field.csv)未改变原生监视功率 | 该测试检验工程叠加逻辑，不声称所有物理焊接无损 |
| 梯度近似 | 用 $n(x,y)h$ 替换常数梯度法，[6 个结构](../05_numerical_convergence/gradient_law/loss_check.csv)的最大基模差 0.000231 dB 以内，三导模差 0.000051 dB 以内 | 额外乘子负载试验只覆盖列出的结构 |
| 原生模拟弯曲 | 与 [BeamPROP 内置 bend 选项](../05_numerical_convergence/builtin_bend/comparison.csv)比较，沿程三类功率换算的最大差低于 0.000065 dB | 固定符号、半径和窗口下的局部对照 |
| 真实非共面工程 | [双斜弯笛卡尔对照](../05_numerical_convergence/xyz/comparison.csv)超细网格的基模差 0.00145 dB。给定几何投影后，折射率切片复测位置误差小于 0.00061 μm | 两次相反的 5° 倾斜转弯，使用连续曲线、投影宽高补偿，未建模截面剪切，未推广到 90° |
| 出口方向 | [184 组 M 网格复场重投影](../12_robustness/roll/projection_M.csv)，转至相对板面固定的接收横轴，基模变化最多约 0.000054 dB | 保持场不变，独立的[沿程方向试验](../12_robustness/roll/transport.csv)检查截面如何移动 |

## 激励和监视器

本机单源 CLI 用全局 `launch_type = LAUNCH_FILE`、`launch_file = basis0.dat`、`launch_pathway = 1`。用奇模替换入射文件后，对应监视功率必须从偶模通道移到奇模通道。[11 个激励对照](../05_numerical_convergence/excitation_tests.csv)表明，仅在 `launch_field 1` 块中换文件会产生与改为高斯激励相同的初场，基模重叠约 0.996384。这批旧结果只作方法比较。非原点倾斜输入另需检验平移和斜相位，见[输入对齐对照](../03_real_geometry_simulations/planar_crossing/curved/alignment_gate.csv)。多模拍长校准、串扰背景试验、专门的端面偏移和矢量 FDTD 各有独立激励约定，均不混入单基模附加损耗。

常规监视文件头后 8 列依次为弧长坐标、基模重叠功率、全窗口功率、X 奇模、Y 奇模、三个模态相位（度）。相位只对具有足够功率的模态解释。独立解析器读取出口幅相文件，在相同网格上插值历史测量基并按 Gram 矩阵正交归一，再复算重叠积分。检查的是场形和功率分解，因此同时保留原始文件幅值差及消去整场缩放后的差。

以 $P_0,P_3,P_W$ 表示基模、三个标量模功率之和、窗口内总功率，匹配直导参考下标为 A，器件为 D。每一种监视口径分别得到

$$
L_j=-10\log_{10}\left[\frac{P_{j,D}^{out}/P_{j,D}^{in}}{P_{j,A}^{out}/P_{j,A}^{in}}\right],\qquad j\in\{0,3,W\}.
$$

随动标架的器件和参考同一设置、同一初场，入口功率相同，代码直接相除出口量。长直参考只抽取和器件完全相同的原生监视坐标，不沿长度插值。普通垂直双圆弧的实验室轴长短于弧长，直参考按真实弧长设置，并按各自入口归一。步长使实际出口和连续几何目标有亚步长差，原始位置和末端变化范围均留在表内。

$L_0-L_3$ 反映基模与其余可收集模之间的再分配，$L_3-L_W$ 反映窗内未计入三个基函数的部分，$L_W$ 包含逃逸出窗、边界及数值影响。末两者不能仅凭监视器唯一拆成真实辐射和数值耗散。监视向量沿线的局部回升允许来自相干交换和干涉，原始有符号量一律保留。

## 产物与复算

- [双圆弧工程](lab)、[完整路线工程](whole)以及代表性 F 档和 Padé 工程提供原生输入。运行时把三个历史模式文件置于工程同目录，精确设置见[复现说明](../REPRODUCE.md)。
- [原生作业账本](../native_simulation_ledger.csv)按每次实际进程列出状态，原生索引图、参考、装置、失败与早期口径分开。[文件索引](../evidence/native_files.csv.gz)可由 `SP3D` 指定的本地原始数据根目录核对。
- [常规配对读数](../03_real_geometry_simulations/beam_pairs.csv)记录每个装置实际采用的直参考和监视文件摘要。[完整通道子样](../06_physical_mechanism/whole/native_whole.csv)与逐接缝表不用于拟合局部计价模型。
- 遗留名称 `direct22` 和非共面组 `direct` 实际为 **ADI Padé (2,2)**。[求解器选择证据](../05_numerical_convergence/solver_selection/solver_gate.json)和[真实 Direct 对照](../05_numerical_convergence/solver_selection/direct_check.csv)分别保存。切换到真 Direct 的变量是 `wa_solve`。


# 论文图件与原始观测

正文图均在图旁标明口径。PDF 为矢量文字和曲线，PNG 为 600 dpi，SVG 可编辑。sources 保存作图输入切片，metadata 给出脚本、源数据及输出哈希。角度和反射结果随控制组完成更新。下载或引用时应同时保存相应版本的 CSV 和图注。

## F01 gpu scaling　单卡并发与有效直导诊断率

FullWAVE 单精度、相同物理面与物理模型。左图为各组每小时有效直导数的中位数，短线示各次测量。右图由组运行时间中位数计算，单进程点对应单件加速比。CPU 参考为单实例四线程，后台其他独立队列继续运行。每个条件只有 1–2 组有效测量，不能外推至整板。

[PDF](F01_gpu_scaling.pdf) · [PNG](F01_gpu_scaling.png) · [SVG](F01_gpu_scaling.svg) · [作图数据](sources/F01_gpu_scaling) · [绘图脚本](diagnostics.py) · [哈希](metadata/F01_gpu_scaling.json)

数据位置为 01_GPU_BENCHMARK/waves.csv 和 speedup.csv。

## F02 yee monitor　无损直波导的端面位置偏差与 Yee 插值

左侧标记来自原生监视器，连线经过相同坐标的离散预测点。端面相隔半个网格时近似重复，−6 与 +6 μm 两组符号重合。右侧每档 27 个面，残差为逐面相减的最大绝对值。结果限定于直导相对功率校准。

[PDF](F02_yee_monitor.pdf) · [PNG](F02_yee_monitor.png) · [SVG](F02_yee_monitor.svg) · [作图数据](sources/F02_yee_monitor) · [绘图脚本](diagnostics.py) · [哈希](metadata/F02_yee_monitor.json)

数据位置为 02_POWER_NORMALIZATION/offset_planes.csv 和 offset_summary.csv。

## F03 reflection control　平面波反射阳性对照与空白

左图为空间周期边界下的法向入射。圆点为原生电磁场去错位后的反射率。右图同介质没有界面，残余读数刻画此项方法与此种窗口下的底噪，不可套用到有限截面四端口。

[PDF](F03_reflection_control.pdf) · [PNG](F03_reflection_control.png) · [SVG](F03_reflection_control.svg) · [作图数据](sources/F03_reflection_control) · [绘图脚本](diagnostics.py) · [哈希](metadata/F03_reflection_control.json)

数据位置为 02_POWER_NORMALIZATION/fresnel_summary.csv。

## F04 angle observations　四端口角度筛查与接收端原始读数

P1 归一化、对称线偏振。左图同面配对直导的附加损耗，右图为交叉臂全部接收导模与实际输入导模的功率比。符号为中间面，竖线为三个面范围。实心仅表示入口、面间差、空白（适用时）和独立投影筛查通过，空心点不可报为可靠绝对串扰。此组按相交净距布面，5°、10°、其余分别取 0.24、0.20、0.18 μm，缺角留白。

[PDF](F04_angle_observations.pdf) · [PNG](F04_angle_observations.png) · [SVG](F04_angle_observations.svg) · [作图数据](sources/F04_angle_observations) · [绘图脚本](response.py) · [哈希](metadata/F04_angle_observations.json)

数据位置为 03_DIRECTIONAL_CROSSTALK/directional_gates.csv，lin 原始配对。

## F05 fixed mesh　固定物理面上的四端口网格响应

三面距交叉中心分别为 21.6、23.4 和 25.2 μm。符号为中间面读数，竖线为面间范围，连线只连接同一角度的测量点。实心表示该档三面通过入口、位置、背景及双方法投影检查。需另按相邻网格和独立物理扰动检查，不能据此直接填写绝对串扰。

[PDF](F05_fixed_mesh.pdf) · [PNG](F05_fixed_mesh.png) · [SVG](F05_fixed_mesh.svg) · [作图数据](sources/F05_fixed_mesh) · [绘图脚本](response.py) · [哈希](metadata/F05_fixed_mesh.json)

数据位置为 03_DIRECTIONAL_CROSSTALK/directional_gates.csv，far 原始配对。

## F06 spacing length　理想直段的模态选择、间距和共行长度

标量弱导谱元尾场耦合模估算，两条等截面直导零失谐，中心连线沿 X。三个激励各归一到单位导模功率。曲线是模型条件下的转移，极低基模值未获原生分辨。小于 50 μm 区段仅用于机理验证。

[PDF](F06_spacing_length.pdf) · [PNG](F06_spacing_length.png) · [SVG](F06_spacing_length.svg) · [作图数据](sources/F06_spacing_length) · [绘图脚本](response.py) · [哈希](metadata/F06_spacing_length.json)

数据位置为 04_INTERLAYER_COUPLING/sem_scan/initial_sweep.csv。

## F07 spacing targets　四种串扰目标下的条件间距

直线等截面、零失谐、采样方向最不利奇模、最大长度范围内的正弦平方包络。虚线为原板 50 μm，浅色区低于 25 μm 弱耦合筛查范围。小于 50 μm 的估算均不授权降低版图规则。这些目标用于研究情景，未作为器件验收规范。

[PDF](F07_spacing_targets.pdf) · [PNG](F07_spacing_targets.png) · [SVG](F07_spacing_targets.svg) · [作图数据](sources/F07_spacing_targets) · [绘图脚本](response.py) · [哈希](metadata/F07_spacing_targets.json)

数据位置为 04_INTERLAYER_COUPLING/sem_scan/thresholds.csv。

## F08 separation　共行末端与分离后的背景裕量

独立标量开边界，用同样前程复场和相同数值参数比较接收芯存在和移除两种几何。背景按观测面 ±50 μm 内的空白峰值和活动信号极差取较大者。浅灰区低于 10 dB。图中各面的判据独立，后程信号通过背景筛查不能替代跨模型、网格和绝对端口校准。

[PDF](F08_separation.pdf) · [PNG](F08_separation.png) · [SVG](F08_separation.svg) · [作图数据](sources/F08_separation) · [绘图脚本](response.py) · [哈希](metadata/F08_separation.json)

数据位置为 05_REAL_3D_PROXIMITY/open_ports.csv 和 open_pair_results.csv。

## F09 45deg field　45° 全域四端口原生复场

网格 0.18 μm，P1 入射，虚线为名义芯区边界。左侧为 y=0 平面上三个原生电场分量的平方模之和，右侧先将有臂与空白的复矢量逐点相减再取平方模。共用空白平面峰值归一化，色标范围不同。差场包括幅度、相位、辐射和导模变化，不能作为接收导模功率。六个独立端面复数读数用于检查 z 轴方向，色阶外数据保留在 NPZ。

[PDF](F09_45deg_field.pdf) · [PNG](F09_45deg_field.png) · [SVG](F09_45deg_field.svg) · [作图数据](sources/F09_45deg_field) · [绘图脚本](scene.py) · [哈希](metadata/F09_45deg_field.json)

数据位置为 03_DIRECTIONAL_CROSSTALK/jobs/farFull_45_180_P1_on 和 off 的六分量原生监视器数据。

## F09 90deg field　90° 全域四端口原生复场

网格 0.18 μm，P1 入射，虚线为名义芯区边界。左侧为 y=0 平面上三个原生电场分量的平方模之和，右侧先将有臂与空白的复矢量逐点相减再取平方模。共用空白平面峰值归一化，色标范围不同。差场包括幅度、相位、辐射和导模变化，不能作为接收导模功率。六个独立端面复数读数用于检查 z 轴方向，色阶外数据保留在 NPZ。

[PDF](F09_90deg_field.pdf) · [PNG](F09_90deg_field.png) · [SVG](F09_90deg_field.svg) · [作图数据](sources/F09_90deg_field) · [绘图脚本](scene.py) · [哈希](metadata/F09_90deg_field.json)

数据位置为 03_DIRECTIONAL_CROSSTALK/jobs/farFull_90_180_P1_on 和 off 的六分量原生监视器数据。

## F10 source sheet　离散发射面引入的前向偏差和后向漏波

均匀介质 n = 1.5，横向周期、法向单色入射。空心圆是原六档测量，离散预测只在实测网格及时步求值。补充三角点按登记表读回，用于留出验证。后侧功率按监视面相位对齐。这里的源后波不能用作器件反射。

[PDF](F10_source_sheet.pdf) · [PNG](F10_source_sheet.png) · [SVG](F10_source_sheet.svg) · [作图数据](sources/F10_source_sheet) · [绘图脚本](controls.py) · [哈希](metadata/F10_source_sheet.json)

数据位置为 02_POWER_NORMALIZATION/sheet_tests.csv, sheet_waveguide.csv。

## F11 neighbours　有效折射率失配与多邻同时输入

理想平行直芯，每相邻中心距 50 μm。左图给出 1% 较强奇模、固定长度、垂直偏移的双芯估计。右图各外芯含 1% Y 奇模，100 mm，中心芯不发光，接收功率相对于一个外芯的输入功率。圆环是等距机理试件，未套用整板高度约束。两图均使用同模族的标量模型。

[PDF](F11_neighbours.pdf) · [PNG](F11_neighbours.png) · [SVG](F11_neighbours.svg) · [作图数据](sources/F11_neighbours) · [绘图脚本](controls.py) · [哈希](metadata/F11_neighbours.json)

数据位置为 04_INTERLAYER_COUPLING/array_model/detuning.csv, simultaneous.csv。

## F12 skew　有限倾角与局部积分截断敏感性

左图为最短中心距 50 μm、1% 奇模功率的标量直段试件，省去未通过数值筛查的读数。右图为 O2 实际入口和后程条件下的六个局部定向子域。标记分别采用受芯和源芯体积分，间距表示对有限端面选择的敏感性。右图所有读数均未获绝对串扰认证。

[PDF](F12_skew.pdf) · [PNG](F12_skew.png) · [SVG](F12_skew.svg) · [作图数据](sources/F12_skew) · [绘图脚本](controls.py) · [哈希](metadata/F12_skew.json)

数据位置为 04_INTERLAYER_COUPLING/skew/survey/summary.csv, skew/bare_O2/summary.csv。

## 专题附图

以下专题另行保存脚本和数据，文件名与板号沿用各自目录。

- [Fig P5 vector beat](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_vector_beat.pdf)
- [Fig P5 kbar](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_kbar.pdf)
- [Fig P5 phase correction](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_phase_correction.pdf)
- [Fig P5 process sensitivity](../06_SPATIAL_BEND_CONVERGENCE/figure_runs/pressure7/Fig_P5_process_sensitivity.pdf)
- [Fig P5 process sensitivity](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_process_sensitivity.pdf)
- [Fig P5 boundary response](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_boundary_response.pdf)
- [Fig P5 grid convergence](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_grid_convergence.pdf)
- [Fig P5 kbar](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_kbar.pdf)
- [Fig P5 phase correction](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_phase_correction.pdf)
- [Fig P5 phase memory](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_phase_memory.pdf)
- [Fig P5 process sensitivity](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_process_sensitivity.pdf)
- [Fig P5 vector beat](../06_SPATIAL_BEND_CONVERGENCE/figures/Fig_P5_vector_beat.pdf)
- [Fig P6 aperture](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_aperture.pdf)
- [Fig P6 610 continuous](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_continuous.pdf)
- [Fig P6 incident phase](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_incident_phase.pdf)
- [Fig P6 frozen predictors](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_frozen_predictors.pdf)
- [Fig P6 modal pose](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_modal_pose.pdf)
- [Fig P6 610 models](../07_COMPLETE_ROUTE_PROPAGATION/figure_runs/model610_38/Fig_P6_610_models.pdf)
- [Fig P6 610 models](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_models.pdf)
- [Fig P6 EF population](../07_COMPLETE_ROUTE_PROPAGATION/figure_runs/Mpose10/Fig_P6_EF_population.pdf)
- [Fig P6 EF population](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_EF_population.pdf)
- [Fig P6 EF population](../07_COMPLETE_ROUTE_PROPAGATION/figure_runs/Mpose4/Fig_P6_EF_population.pdf)
- [Fig P6 EF early](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_EF_early.pdf)
- [Fig P6 610 receiver](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_receiver.pdf)
- [Fig P6 terminal fields](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_terminal_fields.pdf)
- [Fig P6 reference step](../07_COMPLETE_ROUTE_PROPAGATION/figure_runs/wrap34/Fig_P6_reference_step.pdf)
- [Fig P6 reference step](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_reference_step.pdf)
- [Fig P6 118 history](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_118_history.pdf)
- [Fig P6 610 continuous](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_continuous.pdf)
- [Fig P6 610 models](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_models.pdf)
- [Fig P6 610 receiver](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_610_receiver.pdf)
- [Fig P6 aperture](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_aperture.pdf)
- [Fig P6 EF early](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_EF_early.pdf)
- [Fig P6 EF population](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_EF_population.pdf)
- [Fig P6 frozen predictors](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_frozen_predictors.pdf)
- [Fig P6 incident phase](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_incident_phase.pdf)
- [Fig P6 modal pose](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_modal_pose.pdf)
- [Fig P6 power balance](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_power_balance.pdf)
- [Fig P6 reference step](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_reference_step.pdf)
- [Fig P6 terminal fields](../07_COMPLETE_ROUTE_PROPAGATION/figures/Fig_P6_terminal_fields.pdf)
- [P8 01 spacing and phase](../09_MULTIPLE_CROSSINGS/figures/P8_01_spacing_and_phase.pdf)
- [P8 02 continuous 699 F28](../09_MULTIPLE_CROSSINGS/figures/P8_02_continuous_699_F28.pdf)
- [P8 02 continuous 699 M](../09_MULTIPLE_CROSSINGS/figures/P8_02_continuous_699_M.pdf)
- [P8 03 exit fields 699 F28](../09_MULTIPLE_CROSSINGS/figures/P8_03_exit_fields_699_F28.pdf)
- [P8 03 exit fields 699 M](../09_MULTIPLE_CROSSINGS/figures/P8_03_exit_fields_699_M.pdf)
- [P8 04 triangle 690](../09_MULTIPLE_CROSSINGS/figures/P8_04_triangle_690.pdf)
- [P8 05 triangle widths](../09_MULTIPLE_CROSSINGS/figures/P8_05_triangle_widths.pdf)
- [P8 06 triangle power F](../09_MULTIPLE_CROSSINGS/figures/P8_06_triangle_power_F.pdf)
- [B1 O2 directed](../11_BOARD_EVALUATION/jobs/board_fig_v2/B1_O2_directed.pdf)　O2 的有向压力情景与严格同向平行直段的条件估算。填色为输入归一化线性功率转 dB。右图放大显示有数据的点，灰底不代表零。全部原生端到端绝对值均未分辨。 [源数据](../11_BOARD_EVALUATION/jobs/board_fig_v2/sources.csv)
- [B2 layout comparison](../11_BOARD_EVALUATION/jobs/board_fig_v2/B2_layout_comparison.pdf)　11 份版图同一计价口径的基模损耗、1% 固定高阶压力和已覆盖同向直段的局部贡献。G4 和变量半径版的真实交叉对在压力统计中缺失，三栏均不代表整板原生测量。 [源数据](../11_BOARD_EVALUATION/jobs/board_fig_v2/sources.csv)
- [B3 tradeoff](../11_BOARD_EVALUATION/jobs/board_fig_v2/B3_tradeoff.pdf)　六份低损耗版图的名义损耗与 1% 固定高阶压力。实心菱形只按左图两项指标在全部九份无交叉设计上筛选。右图为 1024 个输入等功率、接收端按线性功率累计后的条件分布上尾。 [源数据](../11_BOARD_EVALUATION/jobs/board_fig_v2/sources.csv)
- [B4 O2 receivers](../11_BOARD_EVALUATION/jobs/board_fig_v2/B4_O2_receivers.pdf)　O2 最坏压力接收端及主贡献源。蓝色空心点和红点分别表示该对和累计接收压力。右图同编号代表相同固定端口，比较独立重算后的整路损耗与压力变化。 [源数据](../11_BOARD_EVALUATION/jobs/board_fig_v2/sources.csv)
- [B5 741 spatial](../11_BOARD_EVALUATION/jobs/spatial_fig_v2/B5_741_spatial.pdf)　741→713 两版有向近邻。上方以源切线和最短连线定义局部正交坐标，画出真实 7 µm 方芯截面。下方由 h28w 隔离源路复场重建，分别显示总场与 X/Y 奇模的相干和，两者均归一到源端单位功率。未将被动导路的绝对响应着色。 [源数据](../11_BOARD_EVALUATION/jobs/spatial_fig_v2/sources.csv)
- [B6 O2 vector section](../11_BOARD_EVALUATION/jobs/spatial_fig_v2/B6_O2_vector_section.pdf)　O2 387→396 的真实偏置双芯。FemSIM 2026 网格 0.25 µm，横向留边 28 µm。由原生八个高阶超模按功率流度量合成横截面场，取实际 h28w 奇模复比再归一至奇模子空间单位输入，前两幅采用 x 偏振。图中共向泄漏沿 396 的名义反向传播至输入端。名义输出端串扰仍未分辨。 [源数据](../11_BOARD_EVALUATION/jobs/spatial_fig_v2/sources.csv)
- [B7 phase sensitivity](../11_BOARD_EVALUATION/jobs/pressure_figure_02/B7_phase_sensitivity.pdf)　每板先按非相干压力挑选单个受扰端，再对该端做独立随机源相位抽样。左图为无交叉的九份版图。右图显示四个固定受扰端的超越概率。不是对每次随机相位下全板最大值的分布估计。 [源数据](../11_BOARD_EVALUATION/jobs/pressure_figure_02/sources.csv)
- [B8 pressure atlas](../11_BOARD_EVALUATION/jobs/pressure_figure_02/B8_pressure_atlas.pdf)　11 份版图的 1024 × 1024 有向单对压力情景图。行表示源，列表示受扰端。每张图的 Rx 编号按线性功率列和选出。灰色为对角线及缺失的交叉对。红圈标出单对峰值。色阶在两端饱和，原始矩阵保留精确数值。 [源数据](../11_BOARD_EVALUATION/jobs/pressure_figure_02/sources.csv)
- [B9 near histories](../11_BOARD_EVALUATION/jobs/witness_fig_02/B9_near_histories.pdf)　近邻处源路的奇模功率占比与受扰端压力的相对变化。左图每个有向近邻只取一个代表站。右图在同一批近邻中切换权重，数值均减去该列 Z1778 的峰值，箭头从累计峰值端的主贡献源指向该接收端。红色为压力增加。只表征孤立模态历史与读出假设的敏感性。 [源数据](../11_BOARD_EVALUATION/jobs/witness_fig_02/sources.csv)
- [B10 two contacts](../11_BOARD_EVALUATION/jobs/witness_fig_02/B10_two_contacts.pdf)　O2 两组各含两处投影相交的真实近邻。横轴为源波导作用区内的弧长，顶部曲线为中心距，中下图分别为带相位的局部累积与含后程的读出累积。各点表示截至该处的复振幅相干和，不能理解为在该处观测的原生沿程场。端点差为两种积分模型的差异。 [源数据](../11_BOARD_EVALUATION/jobs/witness_fig_02/sources.csv)
- [B11 native mixed field](../11_BOARD_EVALUATION/jobs/mixed_fig_02/B11_native_mixed_field.pdf)　Z1778 的 530→666。上排为 BeamPROP 原生复场强度，均以入射面峰值归一化。颜色显示至 −100 dB，方形表示源芯及接收芯或对应空白投影区。下排为真实前程原场在双芯和空白分支的三导模读数及 ±25 µm 局部裕量。两网格均未通过背景判据。图中强度与导模接收功率使用不同物理定义。 [源数据](../11_BOARD_EVALUATION/jobs/mixed_fig_02/sources.csv)
- [B12 finite window](../11_BOARD_EVALUATION/jobs/flux_fig_01/B12_finite_window.pdf)　相同首尾观察面下，比较 312→324 两侧芯区体积项与加入相应端面后的标量互易重叠。后者对两种积分侧给出相同数值。右侧按原生有限接收窗口分别预测双芯和配对空白。530 的真实前程在两种网格下均出现约 49 dB 的空白差异，不能用双芯读数接近证明可分辨性。 [源数据](../11_BOARD_EVALUATION/jobs/flux_fig_01/sources.csv)
- [B13 finite slabs](../11_BOARD_EVALUATION/jobs/diagnostic_fig_02/B13_finite_slabs.pdf)　O2 共法向处 221→162 相对高差 −50 µm。左图只在源坐标中展开水平投影，两个点为相邻的直段起止。右图保留同一几何交域的两侧体积分。加入相应的有限端面通量后，两个值重合。162→221 的原始两侧相差 106 dB，闭合值仍包含孤立尾场，不能用作端口串扰。 [源数据](../11_BOARD_EVALUATION/jobs/diagnostic_fig_02/sources.csv)
- [B14 launch residual](../11_BOARD_EVALUATION/jobs/diagnostic_fig_02/B14_launch_residual.pdf)　Z1778 530→666 的真实 M 前程。入口复场在标量谱元三导模上的正交余量，以原始入射峰值强度为分母。右图将余量置于均匀包层传播，并显示入口边缘 8 µm 加窗的对照。原生空白保留源芯。余量含模态截断、窗及数值差异，不能直接解释为弯曲辐射。 [源数据](../11_BOARD_EVALUATION/jobs/diagnostic_fig_02/sources.csv)
- [B15 curved surface](../11_BOARD_EVALUATION/jobs/curved_fig_02/B15_curved_surface.pdf)　O2 真实有限弯段。空心菱形标记直弧接缝。残差按最大单项矩阵谱范数归一。右下图按 h28w 前后程读取两侧芯体积分及纳入面项、曲率与导数跳项后的平衡量，未计路径损耗。平衡量包含孤立端面重叠，仅作模板自检。 [源数据](../11_BOARD_EVALUATION/jobs/curved_fig_02/sources.csv)
- [B16 projection checks](../11_BOARD_EVALUATION/jobs/role_fig_01/B16_projection_checks.pdf)　四块版图的 32 个有向近邻。左图列举 11 个方向的全部九项截面复积分，经 h28w 真实前后程读出。右图每个点对应一个方向，数值试验取两种投影中的较大改变量，分别检查相邻积分档位、截断窗、模态基底和投影侧。22 个方向的芯体积分相差超过 1 dB。没有把数值稳定性当作原生背景。 [源数据](../11_BOARD_EVALUATION/jobs/role_fig_01/sources.csv)
- [B17 guided control](../11_BOARD_EVALUATION/jobs/guided_fig_03/B17_guided_control.pdf)　Z1778 530→666 C 级原生 6 mm 同窗成对干预。三种注入均沿用源前程的原始基模发射功率作分母。Guided 表示只保留三导模投影，Flipped 同时反转两个奇模相对基模的相位。末端局部裕量和全程空白裕量分开判断，原场均未作空白相减。 [源数据](../11_BOARD_EVALUATION/jobs/guided_fig_03/sources.csv)
- [索引 board_figure_data](../11_BOARD_EVALUATION/board_figure_data.csv)
- [索引 board_figures](../11_BOARD_EVALUATION/board_figures.csv)

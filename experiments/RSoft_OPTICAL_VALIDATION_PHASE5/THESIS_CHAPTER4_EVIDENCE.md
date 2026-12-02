# 第四章《光波导光学性能分析与建模》证据索引

本文件按论文小节登记研究、数值结果、复核材料与图件数据。冻结模型取名义设计值。A 至 E 依次表示通过所述数值验收、有效候选或工程估计、有独立依据的严格上界、未分辨/数值包络/条件分辨线、缺少有效数据。A 行继承自身的边界、发射与接收定义。原生文件用 Phase 5 相对定位，历史原件用独立仿真资料根的相对路径定位。大型场文件见[归档索引](archive/)及各阶段源哈希。文献用于研究背景及方法，其材料、截面和端口条件与本项目独立。

## 4.1 光学仿真模型

- **研究、模型与参数**　建立冻结材料、截面本征模、局部无耗传播与端口归一化证据链。相对介电常数 $\epsilon_r(x,y)=n(x,y)^2$，真空波数 $k_0=2\pi/\lambda$，传播常数 $\beta=k_0n_{\rm eff}$。$x,y$ 为局部法向截面坐标。
- **结果与验证**　Phase 5 A 独立核验 FINAL 发行清单 135 个文件、数据库 13 个文件和 17 项来源。历史当前可见文件的哈希冲突为零。
- **可引用与边界**　可引用冻结名义模型及复核范围。绝对六模功率、工艺实测量与全板光场仍待证。
- **数据与原件**　[A 审计](00_audit/OPTICAL_AUDIT_REPORT.md)、[复算证据](00_audit/database_evidence.json)、[FINAL 恢复链](../RSoft_FINAL/archive/restore_chain.json)、[历史文件哈希](../RSoft_FINAL/archive/phase_file_sha256.csv)。历史原件为独立仿真资料下的 Phase 1–4 同名目录。
- **文献与图件**　R1/R2/R10。以冻结参数表、P 模态数据和 A 审计记录绘制模型、求解器与观测量对应图。

### 4.1.1 光波导结构与材料参数

- **研究、模型与参数**　7 × 7 μm 方芯，阶跃型 $n(x,y)=1.5065$（芯内）或 1.5000（包层），$\Delta n=0.0065$，$\lambda=1310$ nm。名义最小半径 15 mm、物理层距和占用宽度各 50 μm、玻璃基板 150 × 150 × 1 mm。
- **结果与验证**　A 复核冻结输入，P 逐项改变波长、折射率差和横截面，并使用同配置名义参照。P 名义基模矢量细网格 $n_{\rm eff}=1.503744721$，D₄σ 为 8.1999 × 8.1999 μm，芯区通量分数 0.85124。
- **可引用与边界**　可引用名义参数和单变量响应。实际色散、折射率剖面、应力和批次均匀性缺测。
- **数据与原件**　[冻结参数](../RSoft_FINAL/optical_database/material_parameters.json)、[模态敏感度](P_material_fabrication_sensitivity/modal_sensitivity.csv)、[P 原生输入清单](P_material_fabrication_sensitivity/native_plan.json)、[P 原件](P_material_fabrication_sensitivity/native/)。
- **文献与图件**　R1/R8/R11。用截面参数、名义场与剖面对照画阶跃截面和坐标。

### 4.1.2 光学仿真方法及数值验证

- **研究、模型与参数**　FemSIM 求矢量横截面本征态，BeamPROP 推进标量包络并投影，FullWAVE 检查时域通量与方向端口。定向功率 $P=\frac12\operatorname{Re}\int_A(\mathbf E\times\mathbf H^*)\cdot\hat{\mathbf n}\,\mathrm dA$，$A$ 为监视孔径，$\hat{\mathbf n}$ 为端口法向。
- **结果与验证**　G 的 18 个原生算例覆盖官方样例、无损直通和 90° 交叉通量盒。一项无损直通有 +0.02302 dB 原生读数，超过 ±0.005 dB 门槛。H 的合格标量插损使用三个横网格并分别改变传播步长、边界留量和 Padé 阶次。
- **可引用与边界**　可引用方向符号、端口变换、限定的匹配相对结果与验收门槛。FullWAVE 原始 Yee 位置/时刻、正反功率及六面闭合仍不足以确立绝对六模校准。
- **数据与原件**　[通量校准](G_fullwave_power_normalization/absolute_power_calibration.csv)、[六面通量](G_fullwave_power_normalization/closed_surface_power_balance.csv)、[Yee 诊断](G_fullwave_power_normalization/yee_sampling_diagnostics.json)、[G 验证](G_fullwave_power_normalization/G_verification.json)、[G 原件](G_fullwave_power_normalization/native/)、[H 收敛](H_crossing_loss_convergence/convergence_checks.csv)。
- **文献与图件**　R2/R3/R10。用 CAD、六面对照、时间窗和 H 网格序列绘制监视示意及收敛图，区分净通量和模态功率。

### 4.1.3 光波导本征模式分析

- **研究、模型与参数**　令 $S_n$ 为法向通量密度，质心 $\bar x=\int xS_n/\int S_n$，$D_{4\sigma,x}=4(\int (x-\bar x)^2S_n/\int S_n)^{1/2}$，$y$ 同理。拍长 $L_b=2\pi/|\beta_i-\beta_j|$。
- **结果与验证**　D 的直端口基模双态平均 $n_{\rm eff}=1.503744364$，四支高阶约 1.500379–1.500388。E 的理论直段拍长为 389.228–390.320 μm，原生混模拟合为 390.868/390.494 μm。P 用网格、窗宽、截面交换及边缘通量核验模态。
- **可引用与边界**　可引用指定基底下的场型、有效折射率和拍长。近简并矢量模式需配准子空间，弱模计数随窗口和筛选阈值改变。三个标量横模与六个矢量态保留各自口径。
- **数据与原件**　[D 模式表](D_curvature_transition/curvature_mode_properties.csv)、[D 独立验收](D_curvature_transition/D_independent_verification.json)、[拍长表](E_mode_evolution/vector_straight_beat.csv)、[原生拟合](E_mode_evolution/native_straight_mixed_beat.csv)、[D 原件](D_curvature_transition/native/)、[E 原件](E_mode_evolution/native/)。
- **文献与图件**　R9/R10。用 D/P 模态场、通量权重和 E 相位采样绘制场型或相对相位斜率，标注基底与窗口。

## 4.2 光波导传输损耗分析

- **研究、模型与参数**　分别计算路径均匀衰减、连续弯曲、曲率界面和完整结构端到端损耗。附加损耗 $\mathrm{IL}=-10\log_{10}(T/T_{\rm ref})$，其中 $T=P_{\rm out}/P_{\rm in}$。
- **结果与验证**　名义传播可逐路从三维长度复算，完整升降具十个已验收离散高度，B–E 记录单弧、组合弧及接头再耦合候选和数值对照。
- **可引用与边界**　可引用给定端口下的分项结果。完整结构插损的内部接头按互斥所有权记账。反射和开放边界辐射仍需通量闭合。
- **数据与原件**　[分项预算](M_single_channel_budget/SINGLE_CHANNEL_LOSS_MODEL_REPORT.md)、[区间所有权](M_single_channel_budget/route_component_intervals.csv)、[FINAL 原生归档](../RSoft_FINAL/evidence/NATIVE_RUN_AUDIT.md)。本节各分项定位至以下原始配对。
- **文献与图件**　R4/R5/R8。用逐路预算和结构窗口画功率记账图，标注参考与未分辨项。

### 4.2.1 光波导传播损耗

- **研究、模型与参数**　对实际三维中心线长度 $L$，$\mathrm{IL}_{\rm prop}=\alpha L_{\rm cm}$，$T_{\rm prop}=10^{-\alpha L_{\rm cm}/10}$，名义 $\alpha=0.05$ dB/cm。圆弧和升降长度计入 $L$。
- **结果与验证**　历史 BeamPROP 的四个长度衰减开关配对得到 0.05005927075 dB/cm。P 从 60,228 个图元重建 7,168 路，最大长度差 3.13 × 10⁻¹³ mm。0.03–0.07 dB/cm 为解析敏感度情景，G4 名义传播 P95 为 1.226587 dB。
- **可引用与边界**　可引用名义系数的数值输入复核、逐路长度及情景分布。加工件损耗、衰减色散与统计分布暂无测量。
- **数据与原件**　[冻结传播记录](../RSoft_FINAL/optical_database/propagation_loss.json)、[逐路线敏感度](P_material_fabrication_sensitivity/propagation_per_route.csv)、[独立复核](P_material_fabrication_sensitivity/propagation_verification.json)、[历史源哈希](../RSoft_FINAL/archive/phase_file_sha256.csv)。原始 CAD/监视器的相对目录是 RSoft_OPTICAL_VALIDATION_1024/02_propagation_loss。
- **文献与图件**　R8。用四个开关配对的线性读数和逐路线长度画输入拟合及系数响应曲线。

### 4.2.2 圆弧弯曲辐射损耗

- **研究、模型与参数**　平面圆弧长 $s=R|\theta|$，$\theta$ 用弧度。对 $e^{i k_0 n_{\rm eff}s}$ 约定下稳定衰减的本征态，辐射损耗为 $20k_0\operatorname{Im}(n_{\rm eff})s/\ln 10$ dB。完整单弧采用等长直波导去嵌。
- **结果与验证**　R15/90° 均匀弧约 $7.28\times10^{-6}$ dB 为 D 级配置包络。B 的同半径同角度孤立结构，基模/三标量导模为 0.0319471/0.0164937 dB（B），六配置观察跨度约 0.0001053/0.0000050 dB。R15/5° 原生倾斜端再投影和监视器相差约 0.0166 dB（端口诊断）。
- **可引用与边界**　可引用均匀弧辐射分辨限制和完整弧局部候选。原生大角全矢量传播与真实开放边界辐射尚无验收值。
- **数据与原件**　[冻结弧本征量](../RSoft_FINAL/optical_database/planar_bending_loss.csv)、[B 配对表及原始 JSON 定位](B_planar_single_arc/planar_single_arc_loss.csv)、[配对收敛](B_planar_single_arc/paired_convergence.csv)、[B 原件](B_planar_single_arc/native/)、[D 弧本征原件](D_curvature_transition/native/)。
- **文献与图件**　R4/R10。用半径–角度、P₀、三模功率和各孔径功率分别绘制辐射敏感度和完整弧插损。

### 4.2.3 曲率变化引起的模式失配

- **研究、模型与参数**　曲率 $\kappa_b=\pm1/R$，直段 $\kappa_b=0$。局部投影 $T=G_{\rm out}^{-1}G_{\rm out,in}$，$G$ 为端口法向互通量 Gram 矩阵。输出保留通量为 $c^\dagger Gc$。
- **结果与验证**　直→+R15、+R15→−R15 和 +R15→+R20 的基模投影失配分别为 0.0159719、0.0632231、0.0010035 dB（B），D 独立求积最大表差 0.000120 dB。E 的移除/翻相对照支持经高阶模再耦合。C 的 G4 路线 2 完整双弧基模损耗为 0.095693 dB，独立逐弧和为 0.063897 dB，相差 +0.031797 dB（B）。
- **可引用与边界**　可引用特定接头的保留子空间失配及案例非加性；弯端高阶、物理反射和独立辐射项缺测。
- **数据与原件**　[接头表](D_curvature_transition/curvature_transition_overlap.csv)、[方向矩阵](D_curvature_transition/modal_transition_matrices/)、[组合弧表](C_planar_composite_arc/planar_composite_arc_loss.csv)、[E 间隔控制](E_mode_evolution/scalar_gap_controls.csv)、[D 原件](D_curvature_transition/native/)、[C 标量原始输出](C_planar_composite_arc/scalar/)。
- **文献与图件**　R4/R5/R6。用曲率、端口复振幅和沿程投影画接头方向矩阵与多弧再耦合。

### 4.2.4 三维升降结构传输损耗

- **研究、模型与参数**　等半径反曲率双弧满足 $|h|=2R(1-\cos\theta)$、水平投影 $2R\sin\theta$、总弧长 $2R\theta$。按基模发射、等长直参考，比较孤立结构的 P₀ 与三标量导模和。
- **结果与验证**　冻结 R15 的离散高度 50、100、150、200、250、300、350、400、450、700 μm，基模/三模损耗范围为 0.04167–0.13857/0.03921–0.09118 dB。九套布局的 14,218 个实际升降均命中几何键。插值八个留一点在两口径下均失败，最大误差 0.074845/0.035641 dB。H190 原生细配置为 0.10051/0.07441 dB（B），保留镜像和端点再投影对照。
- **可引用与边界**　可引用孤立精确节点、H190 条件候选和插值失败。异半径、任意高度、相邻升降的相干累积及实物上下不对称需要各自证据。
- **数据与原件**　[冻结 A 原始功率](F_s_bend_extension/frozen_A_raw_power.csv)、[覆盖矩阵](F_s_bend_extension/coverage_matrix.csv)、[留一验证](F_s_bend_extension/interpolation_leave_one_out.csv)、[F 验收](F_s_bend_extension/F_verification.json)、[F 原件](F_s_bend_extension/native/)。历史相对目录为 RSoft_OPTICAL_VALIDATION_1024/05_s_bend_loss。
- **文献与图件**　R5/R8。以有符号高度、配置和接收口径绘制离散去嵌散点，并用原生沿程监测描绘模态转换。



## 4.3 光波导交叉特性分析

- **研究、模型与参数**　同时登记主路直通与支路转移。交角 $\theta=\arccos|\hat t_A\cdot\hat t_B|$ 取两条局部单位切向的锐角或直角。符号曲率、端口方向和同层几何另存。
- **结果与验证**　H 的标准角 42 条包含 12 条继承 A、6 条新增 A 和 24 条 B。J 保留真实几何配对，K 保存多事件相对残差，I 比较四端口原始方向。
- **可引用与边界**　可引用离散角度、发射与接收基底及明确结构下的响应。绝对方向串扰和任意曲率、角度组合仍缺覆盖。
- **数据与原件**　[真实布线事件](00_audit/REAL_GEOMETRY_REQUIREMENTS.csv)、[H 原始索引](H_crossing_loss_convergence/raw_data_index.csv)、[I 原生观测](I_directional_crossing_crosstalk/native_port_observables.csv)、[J 原生哈希](J_real_geometry_crossing/native_trace_sha256.csv)。
- **文献与图件**　R6/R7/R12。用真实切线、事件站位与主支端口记录绘制交叉几何和方向图。

### 4.3.1 不同交叉角度下的插入损耗

- **研究、模型与参数**　同层直线孤立交叉，1310 nm、7 μm 方芯，主路基模发射，P2 接收。$\mathrm{IL}_{P2}=-10\log_{10}[(P_{P2}/P_{P1})_{\rm cross}/(P_{P2}/P_{P1})_{\rm ref}]$。三标量导模口径求功率和后取对数。
- **结果与验证**　H 新增合格标准角的基模/三标量导模（dB）为 7.5° 0.40373560/0.29596142、12.5° 0.19183306/0.17776628、25° 0.07190466/0.07124028。相应观察不确定度为 0.00101376/0.00088712、0.00063994/0.00053388、0.00040993/0.00040242 dB。对 0.25/0.175/0.125 μm 网格及步长、窗和 Padé 单项核查通过。
- **可引用与边界**　可引用六条离散孤立直交标量值。5.7021485° 的同角度直线独立样本中，插值配对基模/三模偏差为 −0.0203708/−0.00170153 dB；相同角度的实路含曲率。历史大角 FullWAVE 行为条件相对量。
- **数据与原件**　[角度表](H_crossing_loss_convergence/crossing_loss_final_v2.csv)、[配对功率](H_crossing_loss_convergence/native_paired_power.csv)、[独立补角](H_crossing_loss_convergence/off_grid_validation.csv)、[H 原始数据索引](H_crossing_loss_convergence/raw_data_index.csv)、[H 原件](H_crossing_loss_convergence/native/)。
- **文献与图件**　R7/R12。用线性功率及逐项收敛画离散插损散点，标出 A/B 与未覆盖，不连接缺点。

### 4.3.2 不同交叉角度下的串扰

- **研究、模型与参数**　P1/P2 为主路两端，P3/P4 为支路相对两个方向。绝对交叉串扰定义为 $X_{j\leftarrow i}=10\log_{10}(P_{{\rm rec},j}/P_{{\rm inc},i})$ dB，功率须按端口法向及模式校准。相对匹配通量和条件分辨线另有分母。
- **结果与验证**　I 复核 13 对历史原生设计和 52 条端口观察，未获绝对新增行。90° 的 P3/P4 六模拟合分别 8.74×10⁻⁶/9.209×10⁻⁶，匹配空白 7.396×10⁻⁶/8.082×10⁻⁶，均为 D。10.475314° 强信号 BeamPROP 基模发射前向相对值为 −23.8551 dB（基模）、−18.5674 dB（三模），属于 B 局部候选。
- **可引用与边界**　可引用明示分母的相对观察、空白读数及指定方向。I 对四端净通量符号有直接复核。换向输入、输出模式与功率基底需独立对齐，D/E 不能填等于零、绝对 dB 或通道上界。
- **数据与原件**　[串扰交接表](I_directional_crossing_crosstalk/crossing_crosstalk_final_v2.csv)、[端口校准](I_directional_crossing_crosstalk/directional_calibration.csv)、[历史线性复算](I_directional_crossing_crosstalk/historical_original_port_recalculation.csv)、[I 验证](I_directional_crossing_crosstalk/I_verification.json)、[I 原件](I_directional_crossing_crosstalk/native/)。
- **文献与图件**　R6/R7/R12。用线性信号、空白和端口方向作散点与分辨线，P3/P4、模态和源定义分面。

### 4.3.3 不同交叉结构的光学特性

- **研究、模型与参数**　J 对真实圆弧/直线结构用四重对照 $\Delta\mathrm{IL}=-10\log_{10}[(T_C/T_{C_0})/(T_S/T_{S_0})]$，下标为真实、隔离真实、直交和隔离直线。K 的联合残差 $\Delta\mathrm{IL}_{AB}=-10\log_{10}(T_{AB}T_{R0}/(T_AT_B))$，$R0$ 为全去邻参考。
- **结果与验证**　G4 事件 581 的历史基模差 −0.44422 dB 对切向发射敏感。对齐后细网格真实/直线为 0.49890/0.51881 dB，配对差 −0.01990 dB；三模差 −0.00911 dB（B）。延长端口使基模差到 +0.00787 dB。K 的 402.710 μm 双事件基准残差为 +0.035593 dB，6.714 mm 组合为 +0.032118 dB（B）。
- **可引用与边界**　可引用相同参考和特定发射下的候选差、端口灵敏度及相邻事件非加性。局部案例无法确立普适曲率修正、独立累加条件或最小安全间距。
- **数据与原件**　[J 配对明细](J_real_geometry_crossing/curvature_effect_validation.csv)、[J 场检查](J_real_geometry_crossing/field_checks_j.json)、[J 原生哈希](J_real_geometry_crossing/native_trace_sha256.csv)、[K 联合比较](K_multiple_crossing/joint_comparison.csv)、[K 原生端点](K_multiple_crossing/native_endpoints.csv)、[K 原件](K_multiple_crossing/native/)。
- **文献与图件**　R5/R12。用带符号曲率、事件站位、四组线性透过、输入纯度及近邻顺序画配对和端口敏感度图。

### 4.3.4 交叉仿真结果的可靠性分析

- **研究、模型与参数**　每个量按几何、发射、接收、归一化与配置划分验收。对 H 的合格标量点，用 $\varepsilon_{\rm obs}=\sum_k|\Delta_k|$ 记录相邻细化和单因素绝对变化；按本任务门槛控制 0.005 dB 和插损三分之一。
- **结果与验证**　H 对固定物理步长的 90° 和 64.320711° FullWAVE 配对，最大单项变化分别 0.172097 和 0.257513 dB，待核验。J 的四重线性比闭合最大误差 1.11×10⁻¹⁵ dB，输入、窗口及端口仍可改变物理比较结果。G/I 的绝对端口校准未完成。
- **可引用与边界**　可引用通过项的观测预算、失败配置与原始数据哈希。观测预算表示经过测试的差值范围，统计置信区间和严格上界缺证。45° 普适最优规则没有数值依据。
- **数据与原件**　[H 收敛](H_crossing_loss_convergence/convergence_checks.csv)、[H 独立轨迹](H_crossing_loss_convergence/independent_trace_verification.csv)、[H 验收](H_crossing_loss_convergence/H_verification.json)、[J 验收](J_real_geometry_crossing/J_verification.json)、[原始 H 索引](H_crossing_loss_convergence/raw_data_index.csv)、[I 原件](I_directional_crossing_crosstalk/native/)。
- **文献与图件**　R2/R3/R6。用逐项网格、窗、空白、离散门槛及端口结果绘制验收和失败轨迹。

## 4.4 光波导层间耦合分析

- **研究、模型与参数**　沿实际三维中心线计算最近距离 $d=\|\mathbf r_A(s_A)-\mathbf r_B(s_B)\|$，另记高度差、水平偏移、沿程重合和切角。$s_A,s_B$ 是两路弧长。区分真平行、投影交叉、升降近邻与多邻居。
- **结果与验证**　L 对六布局 5,632 路得到 328,404 个 105 μm 搜索范围内的图元区间，其中 997 个真平行候选。197 个分层样本以独立双参数优化复验，最大距离区间外残差 2.17×10⁻⁸ μm。
- **可引用与边界**　可引用已扫布局的几何筛查分母和局部物理候选。几何区间可相互重叠，不能按行累计为独立失功率。绝对方向板级串扰覆盖保持缺项。
- **数据与原件**　[近邻事件](L_interlayer_proximity/board_proximity_events.csv)、[几何复验](L_interlayer_proximity/geometry/verification.json)、[L 验收](L_interlayer_proximity/L_verification.json)、[L 原件](L_interlayer_proximity/fem/runs/)、[局部双臂输入与输出](L_interlayer_proximity/complex/)。
- **文献与图件**　R5/R9/R13。用两路最近点、连续窗口及实际层距画候选分类和覆盖分母。

### 4.4.1 平行光波导耦合

- **研究、模型与参数**　匹配孤立双芯的偶奇超模平均有效折射率之差为 $\Delta n_{\rm eff}$，$\kappa=\pi\Delta n_{\rm eff}/\lambda$，$L_c=\pi/(2\kappa)$，理想相位匹配的共向基模转移为 $P_\times=\sin^2(\kappa L)$，$L$ 是共同传播长度。
- **结果与验证**　FemSIM 的竖向 10、20 μm 阳性对照有可分辨分裂，24 μm 的打印分裂约 1.2×10⁻⁷，已到配置经验底。50 μm 原生分裂未分辨（D）。标量 Green 模型在 50 μm 给出 $\kappa=4.32503\times10^{-13}$ μm⁻¹（B）；G4 路由 610/612 共同长度 108.750 mm 的局部模型转移约 2.21408×10⁻¹⁵（−146.55 dB）。
- **可引用与边界**　可引用真平行、同偏振且相位匹配的远距工程估计及所测配置范围。原生 50 μm 的物理解、严格上界、多邻居累加与任意反向转移仍缺。
- **数据与原件**　[平行耦合表](L_interlayer_proximity/parallel_coupling_v2.csv)、[原生模式审计](L_interlayer_proximity/fem/dual_core_native_audit.csv)、[标量复算](L_interlayer_proximity/fem/scalar/scalar_summary.csv)、[实路映射](L_interlayer_proximity/mapping/board_parallel_mapping.csv)、[原件](L_interlayer_proximity/fem/runs/)。
- **文献与图件**　R5/R9/R13。用偶奇超模场、有效折射率、原生底和 Green 重叠值画分裂及转移长度图。

### 4.4.2 不同高度光波导的串扰

- **研究、模型与参数**　两三维中心线实际高差为 $h$，用成对真实/去邻有限窗检查接收基模转移 $p=P_{\rm rec}/P_{\rm inc}$；将虚端口背景 $p_{\rm blank}$ 和匹配直通分母另记。
- **结果与验证**　10 μm 高差、5°、500 μm 窗独立标量结果 7.09458×10⁻⁴，BeamPROP 6.88086×10⁻⁴，相差 0.133 dB（B）。512_E4 路由 278/498 的真实高差 50 μm、交角约 0.58905°，1/2/4 mm 窗信号低于背景 63.85/56.34/60.49 dB（D）。
- **可引用与边界**　可引用阳性对照和实际几何未分辨结果。50 μm 未分辨观测无法确立等零、任意方向值或严格上界，90° 接收亦超出单向近轴流程域。
- **数据与原件**　[跨层投影](L_interlayer_proximity/vertical_crossing_coupling.csv)、[升降近邻](L_interlayer_proximity/transition_neighbour_coupling.csv)、[原生功率](L_interlayer_proximity/fem/beam_coupling.csv)、[窗长验收](L_interlayer_proximity/complex/longitudinal_window_sensitivity.csv)、[双臂原始数据](L_interlayer_proximity/complex/)。
- **文献与图件**　R5/R13/R14。用接收口、物理高度、窗口和原始信号/背景画对照，按近轴适用性标记样本。

### 4.4.3 层间距对光学性能的影响

- **研究、模型与参数**　P 在固定几何与共同长度下改变中心距 $d$；以归一化横向场重叠计算 $\kappa(d)$，比较理想匹配时 $10\log_{10}\sin^2[\kappa(d)L]$。间距同时影响可用层数、邻居几何与竖直过渡。
- **结果与验证**　代表平行段 45、50、55 μm 的模型转移为 −124.013、−146.552、−169.048 dB（B），每个间距四条场源跨度 <0.051 dB。50 μm 原生超模仍未分辨。原生与标量验证表保留各自的窗口及误差。
- **可引用与边界**　可引用同一平行段的间距敏感度。空间利用率、实际多路串扰与制造容差的最优间距需特定布局和实测证据。
- **数据与原件**　[间距代理原始数据](P_material_fabrication_sensitivity/layer_proxy_raw.csv)、[间距汇总](P_material_fabrication_sensitivity/layer_proxy_summary.csv)、[原生超模原始量](P_material_fabrication_sensitivity/bend_layer_femsim_raw.csv)、[代理验收](P_material_fabrication_sensitivity/layer_proxy_verification.json)、[P 原件](P_material_fabrication_sensitivity/native/)。
- **文献与图件**　R5/R11/R13。用间距扫描、倏逝尾场和可用层坐标绘制单段模型趋势与几何利用情景，避免将模型值画作实测。



## 4.5 综合光学性能评价模型

- **研究、模型与参数**　统一以真实路线 $s\in[0,L]$、方向、局部端口、模式基底和几何区间为索引。每个窗口保存适用性 $V$、证据等级和可追溯功率 $p$，$V=0$ 时保留缺值及原因。名义传播、A 局部小计、B 工程候选与敏感度假设分别登记。
- **结果与验证**　M 验收分项去嵌与所有权，N 独立验证有向非相干传播及未知掩码，O 验证局部相位诊断和相干模型算式，P 验证传播系数敏感度。Q 按各方案来源和分母转用这些证据。
- **可引用与边界**　可引用接口契约、局部覆盖验证和带缺失的分项统计。完整绝对损耗、全板最大串扰及定量方案排名需要完整经验证的路线模型。
- **数据与原件**　[M 预算](M_single_channel_budget/board_per_route_loss_v2.csv)、[N 掩码](N_incoherent_multimode_network/network_validity_mask.npz)、[O 原始用例与相位](O_coherent_scattering_network/O_local_validation.json)、[P 验收](P_material_fabrication_sensitivity/P_verification.json)、[Q 结果](board_results/)。解算所用上游原生路径对应 M/N/O 的来源清单与 [归档索引](archive/)。
- **文献与图件**　R5/R6/R11。以分项预算、各类缺失掩码和数值验证用例画统一评价方法图。

### 4.5.1 单通道传输损耗模型

- **研究、模型与参数**　$\mathrm{IL}^{\rm scoped}_i=\alpha L_{i,\rm cm}+\sum_{e\in\mathcal A_i}\mathrm{IL}_e$，$\mathcal A_i$ 为规定入射及接收口径下通过 A 局部筛选并互斥的结构集合。完整链一旦含显式分流，端口透过由功率算子给出，同事件同分流只计一次。三模汇总先在线性功率域求和。
- **结果与验证**　M 验收 35,840 个实路线模式场景与 E0 占位，局部 dB 线性比复算最大差 6.25×10⁻¹⁶ dB。M 归档的 G4 基模名义加 A 小计最小/中位/最大 0.270/0.920/1.552 dB，三模 0.270/0.885/1.525 dB。该组为 M 口径，Q 的 H 局部适用筛选见逐路表。观测不确定度记录所用局部观察量，材料系数情景单列。
- **可引用与边界**　可引用小计的分量、性能分位与独立验证。相邻接头、未知模式转移与近邻相互作用的完整项仍待校准。各小计的最大通道只表示该小计极值。
- **数据与原件**　[M 逐路预算](M_single_channel_budget/board_per_route_loss_v2.csv)、[覆盖](M_single_channel_budget/loss_component_coverage.csv)、[观察量](M_single_channel_budget/loss_uncertainty_budget.csv)、[M 源清单](M_single_channel_budget/source_manifest.json)、[Q 逐路损耗](board_results/Q_route_loss.csv)、[P 原件](P_material_fabrication_sensitivity/native/)。
- **文献与图件**　R4/R5/R8。用传播/升降/交叉等局部列、未覆盖区间及通道长度绘制分量分布和代表路径。

### 4.5.2 多通道串扰模型

- **研究、模型与参数**　相位已随机化的模型使用非负的 $T_{{\rm out,in}}$，已知入射列和不超过 1。跨路线一次为直接路径，至少两次为多级路径；同一路的模态变化不增加次数。有相位关联时，接收期望功率为 $h\Gamma h^\dagger$，$h$ 为端到端复传递行，$\Gamma$ 为源协方差。同一源的不同路径先复幅相加。
- **结果与验证**　N 的 16 项解析和回归测试均通过，10%/10% 双交叉测试的直接转移为 0.18、二级返回为 0.01。O 的 19 项验证通过；直段局部相位约定下的双路径诊断给出固定相位 0.996189、均匀相位均值 0.992696。两组是算法与局部条件测试。K 的已验证相对端点适用于其联合窗口。
- **可引用与边界**　可引用拓扑、功率算子、相干协方差和缺项传播规则。绝对转移列、反射、跨求解器绝对相位和全板复矩阵仍缺；遮罩的链路不可用于估计整板最大受扰通道。
- **数据与原件**　[N 逐路多级掩码](N_incoherent_multimode_network/board_multistage_crosstalk.csv)、[N 验证](N_incoherent_multimode_network/N_verification.json)、[O 相位边界](O_coherent_scattering_network/O_verification.json)、[K 复场回还](O_coherent_scattering_network/K_scalar_phase_candidates.json)、[K 原件](K_multiple_crossing/native/)、[Q 方向覆盖](board_results/Q_crosstalk_coverage.csv)。
- **文献与图件**　R5/R6。用方向端口、事件顺序、K 四件复场和 N/O 算法原始用例绘出一次/多次转移及同源相位关系，未知边保留空白。

### 4.5.3 整体布线光学性能评价

- **研究、模型与参数**　逐方案从有类型的三维中心线计算分项和集合覆盖。定义覆盖率 $C=N_{\rm supported}/N_{\rm eligible}$，分母按路线、局部结构、唯一交叉事件、有向端口或观测分开。对同口径向量给出均值、中位数、标准差、P90/P95/P99、极值和路径组成。敏感度表达中，$\Delta \mathrm{IL}_{\rm prop}=\Delta\alpha L_{\rm cm}$。
- **结果与验证**　真实几何中 G4、可变半径、G5、G6、G7 各有 1,024 路，同层交叉分别为 1,283、1,266、4,136、4,578、4,353。512_E1 至 E4 各有 512 路；迁移最终布局同源于 E4，历史 E0 缺物理 Z。A 的源哈希与 M/P 独立长度验收支撑传播计算。逐读 A 的 47,492 个同层事件，用两臂局部曲率均为零及 10⁻⁶° 角度匹配 H 的 A 级基模标准离散节点，九布局通过这一预筛的事件数为 0。Q 另重建 E4-A 与九套 E2 全路中间导出，合计 19 个不同有类型布局、12,288 条路线、53,907 个同层交叉。全样本 H 的 A 级局部命中 0 个，B 级角度工程候选命中 6,981 个。G4 基模名义加局部 A 小计的均值/P95/最大为 0.916228/1.349696/1.551989 dB（1,024 路），512_E4 为 1.039751/1.342213/1.621369 dB（512 路）。最大值分别来自路 609 和 280。完整路线损耗和绝对串扰的有效数值均为 0 条。
- **可引用与边界**　可比较同口径分项统计与显式工程情景，查阅实际长度、连续弧、不同半径、升降高度/次数和交叉形态。局部适用率不等于整路完整率，最少交叉或最大角度不推出普遍最小损耗。G5 的几何来源保留候选验收状态。
- **数据与原件**　[路线源与哈希](00_audit/geometry_evidence.json)、[Q 方案汇总](board_results/Q_board_summary.csv)、[Q 交叉覆盖](board_results/Q_crossing_coverage.csv)、[Q 敏感度](board_results/Q_sensitivity.csv)、[Q 比较](board_results/Q_BOARD_COMPARISON_REPORT.md)、[Q 布局与别名](board_results/Q_scheme_inventory.csv)、[Q 输入哈希与验收](board_results/Q_board_verification.json)、[P 长度复核](P_material_fabrication_sensitivity/propagation_verification.json)。原始几何从 A 来源记录定位，光学原件的各局部对照见 H/J/K/L。
- **文献与图件**　R7/R11/R14。用实际路线量、各项覆盖及小计分位作比较图，另绘灵敏度分档和每方向缺项掩码。

## 4.6 本章小结

- **研究、模型与参数**　冻结 7 μm、1310 nm 名义模型下，以 $T=P_{\rm out}/P_{\rm in}$、$\mathrm{IL}=-10\log_{10}T$ 和规定端口的接收功率分数表达各研究量。有效域与证据等级随数值保存。
- **结果与验证**　可复用成果包括名义传播、十个精确 R15 升降高度、H 六条新增 A 级离散插损、本征与相位核验、真实几何分级候选和完整性掩码。A–P 验证与 Q 分项输出共同构成复现链。
- **可引用与边界**　绝对方向串扰、50 μm 矢量原生耦合、完整相干整板和加工实测条件仍待取得。保留失效与中断记录，适用名义参数和条件候选均须随结论引用。
- **数据与原件**　[总报告](MASTER_RESEARCH_REPORT.md)、[证据台账](OPTICAL_EVIDENCE_LEDGER.csv)、[实验状态](EXPERIMENT_STATUS.csv)、[复跑说明](REPRODUCTION.md)、[限制](REMAINING_LIMITATIONS.md)、[原件归档](archive/)。
- **文献与图件**　R1/R5/R6/R11。用台账的来源、等级与适用域及 Q 的覆盖分母绘制数据就绪度与缺项矩阵。

## 已核实的候选文献

- **R1** Davis, Miura, Sugimoto 与 Hirao（1996），Writing waveguides in glass with a femtosecond laser，DOI **10.1364/OL.21.001729**。玻璃直写的实验背景。 [Optica](https://opg.optica.org/ol/abstract.cfm?uri=ol-21-21-1729)
- **R2** Yee（1966），Numerical solution of initial boundary value problems involving Maxwell’s equations in isotropic media，DOI **10.1109/TAP.1966.1138693**。时域离散方法。 [IEEE](https://ieeexplore.ieee.org/document/1138693)
- **R3** Bérenger（1994），A perfectly matched layer for the absorption of electromagnetic waves，DOI **10.1006/jcph.1994.1159**。吸收边界方法。 [期刊 DOI](https://doi.org/10.1006/jcph.1994.1159)
- **R4** Marcatili（1969），Bends in Optical Dielectric Guides，DOI **10.1002/j.1538-7305.1969.tb01167.x**。弯曲辐射与近似模型。 [Wiley](https://onlinelibrary.wiley.com/doi/abs/10.1002/j.1538-7305.1969.tb01167.x)
- **R5** Yariv（1973），Coupled-mode theory for guided-wave optics，DOI **10.1109/JQE.1973.1077767**。耦合模及相位匹配。 [IEEE](https://ieeexplore.ieee.org/document/1077767/)
- **R6** Svendsen、Haakestad 与 Skaar（2013），Reciprocity and the scattering matrix of waveguide modes，DOI **10.1103/PhysRevA.87.013838**。一般端口基底下的互易条件。 [APS](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.87.013838)
- **R7** Bogaerts、Dumon、Van Thourhout 与 Baets（2007），Low-loss, low-cross-talk crossings for silicon-on-insulator nanophotonic waveguides，DOI **10.1364/OL.32.002801**。独立定义插损与串扰的异材料例证。 [Optica](https://opg.optica.org/ol/abstract.cfm?uri=ol-32-19-2801)
- **R8** Yu、Ma、Xu、Chen、Wu 与 He（2026），Ultra-Compact Low-Loss 3D Glass Waveguide Chip Using Femtosecond Laser Writing Technique，DOI **10.1002/adpr.70241**。独立 1310 nm 样品的切回与三维结构。 [Wiley](https://advanced.onlinelibrary.wiley.com/doi/10.1002/adpr.70241)
- **R9** Marcatili（1969），Dielectric Rectangular Waveguide and Directional Coupler for Integrated Optics，DOI **10.1002/j.1538-7305.1969.tb01166.x**。矩形波导和定向耦合的近似理论。 [Wiley](https://onlinelibrary.wiley.com/doi/abs/10.1002/j.1538-7305.1969.tb01166.x)
- **R10** Koshiba、Hayata 与 Suzuki（1986），Vector E-field finite-element analysis of dielectric optical waveguides，DOI **10.1364/AO.25.000010**。矢量有限元方法。 [Optica](https://opg.optica.org/ao/abstract.cfm?uri=ao-25-1-10)
- **R11** Djogo 等（2019），Femtosecond laser additive and subtractive micro-processing: enabling a high-channel-density silica interposer for multicore fibre to silicon-photonic packaging，DOI **10.1088/2631-7990/ab4d51**。84 通道独立布局的玻璃互连例证。 [IJEM](https://www.ijemnet.com/article/doi/10.1088/2631-7990/ab4d51)
- **R12** Gérard、Benech 与 Rimel（1993），Theoretical and experimental study of bends and X-crossings of waveguides made by ion-exchange on glass，DOI **10.1364/OAM.1993.FC.4**。离子交换玻璃材料的弯曲和交叉背景。 [Optica](https://opg.optica.org/abstract.cfm?uri=oam-1993-FC.4)
- **R13** Szameit 等（2006），Hexagonal waveguide arrays written with fs-laser pulses，DOI **10.1007/s00340-005-2127-4**。直接写入玻璃阵列中间距与波长的耦合关系。 [Springer](https://link.springer.com/article/10.1007/s00340-005-2127-4)
- **R14** Nasu、Kohtoku、Hibino 与 Inoue（2009），Waveguide Interconnection in Silica-Based Planar Lightwave Circuit Using Femtosecond Laser，DOI **10.1109/JLT.2009.2021775**。独立 1550 nm 玻璃和二/三维光互连背景。 [IEEE](https://ieeexplore.ieee.org/document/4895351/)


from rolling import *
def finish(tx,v,sem,sz,so,group,dm,dg,pres,z0,opt,b):
 def sgn(x):return fmt(x,5,True)
 delta=lambda a,c,k:sgn(contrast(a,c,k))
 links={
 'methods':'[验证口径](12_NUMERICAL_VALIDATION/METHODS.md)' if (d[12]/'METHODS.md').is_file() else '[复核说明](REPRODUCTION.md)',
 'figure':'[图件总表](13_FIGURES/FIGURE_INDEX.md)' if (d[13]/'FIGURE_INDEX.md').is_file() else '[整板图件](11_BOARD_EVALUATION/board_figures.csv)'}
 s=tx+f"""
**独立反射阳性对照。** 周期横向边界、正入射平面波、Δn=0.0065 的连续 Fresnel 反射为 −53.303 dB。0.12 μm 离散界面模型给出 −55.550 dB，FullWAVE 经 Yee 拟合后为 −55.545 dB，无界面空白约 −115.55 dB。吻合表明可还原这一离散界面响应。离散值距连续值仍差约 2.24 dB。平面波空白不能当作任意四端口的分辨线。见[场与解析对照](02_POWER_NORMALIZATION/fresnel_summary.csv)。

### 真几何串扰和差异归因

- **Z1778 的 323→197。** 历史 F 档分离出口约 −111 dB。独立开边界 F 档末端约 −114.14 dB，末 50 μm 的局部余量约 21.78 dB。但分离后 5.75 mm 处对沿程背景的余量约 −29.90 dB，且末端 MW 变为 −109.04 dB。背景随传播距离衰减，终点超过当地背景与中途未过线可以同时成立。共行转移、传播后残留场与数值背景仍须分开。
- **Z2177 的 367→196。** 历史原生 F 档约 −86.26 dB，独立开边界约 −99.74 dB，差约 13.49 dB。在同一入口复场、同一 C 档和同一 5.75 mm 截面，仅把简化透明边界换成完整透明边界，与独立延拓的差从 14.49 降到 3.43 dB。该结果说明边界敏感，不能拿 C 档中途的变化直接扣除 F 档终点误差。独立模型将入口场按半径 18 μm 的平滑互补遮罩拆开，保留源导附近时约 −115.19 dB，保留其余部分时约 −100.17 dB，原场约 −100.08 dB。复振幅之和可重建原场，功率不可直接相加。详见[边界及配平](05_REAL_3D_PROXIMITY/branch_method_delta.csv)、[遮罩分量](05_REAL_3D_PROXIMITY/source_decomposition.csv)。
- **178→391。** 在横向偏移约 −4.37 μm、高差 50 μm、长度 6.75 mm 的局部结构上，FemSIM 高阶子空间有约 −46 dB 的最强局部转移情景。基模超模劈裂未可靠分辨。实际入口的高阶份额、相位与后程改变最终接收功率。不能把纯奇模情景直接赋给整路。
- **O2 的 387↔396。** 真实几何提取的中心距约 51.0403 μm，反向共行约 5.75 mm。沿源传播方向产生的同向耦合场走向对方输入端。正常输出端还涉及反向散射和后程，不能把同向耦合量搬到对方正常输出。
- **312→324、530→666、741→713。** 局部奇模阳性试验、真实混合输入以及移除受导的空白分别保留。530→666 的 M 档混合复场试验中双芯约 −88.30 dB、空白约 −71.90 dB，无法判为已分辨。短段与端到端在矩阵中使用不同的有效性标记。

## 5　GPU 实际加速多少

设备为单张 RTX 4060 Laptop GPU，标称 8 GB，驱动 592.82，WDDM。实测 FullWAVE 日志同时出现 GPU 代码及设备 0。BeamPROP 和 FemSIM 使用 CPU。多任务并行仅说明多个进程能运行，不能据此给出许可证总席位。没有第二张兼容设备，无法验证多 GPU 求解。

0.12 μm 共址直导中，CPU 4 线程复测单件约 888.81 s，GPU 单任务两次中位约 42.68 s，单件加速约 20.83 倍。单卡双任务和四任务的整批吞吐比分别约 35.53 和 49.74。0.18 μm 对照的初次四线程与单 GPU 比约 17.69。数字取自指定的受控波次，其他独立任务在背景运行。后续重复见[全部波次](01_GPU_BENCHMARK/waves.csv)。不能把吞吐比外推为长域或全项目加速。

GPU 利用率随计算域、CPU 预处理、密集监视器读回、GPU 初始化和显存约束变化。对大域优先留足内存。基准、资源时间序列、异常功耗原始值、任务并发及重新评估记录均可查。[性能表](GPU_BENCHMARK.csv)及[资源状态](LIVE_STATUS.md)同时给出初筛和科学验收口径。

**独立 GPU 交叉验证。** 对 Z2177 的 C、MW 同一开边界离散任务，分别以 CUDA complex128 重算，末端复场相对 CPU 的二范数差约为 6.40×10⁻¹⁰ 和 3.69×10⁻¹⁰。MW 的 3,079 个采样截面中，接收功率大于 −140 dB 的 2,913 个截面的最大差为 2.47×10⁻⁸ dB。算子内部计时分别为 34.70 和 103.11 秒，原 CPU 记录为 588.99 和 2,722.84 秒。负载条件不同，不能据此替代 FullWAVE 的受控加速测试。见[复场和计时](05_REAL_3D_PROXIMITY/cuda_arithmetic.csv)。

## 6　50 μm 间距是否合理

保留 50 μm 规则。以 1310 nm、7 μm 方芯、折射率 1.5065/1.5000 为例，固定 1% 奇模功率、零相位失配、取扫描中较强耦合方位、共行长度不超过 100 mm 的标量情景，−30、−40、−50、−60 dB 分别约需 41.71、48.24、54.78、61.36 μm。50 μm 在该情景约 −42.70 dB，纯奇模可达约 −22.70 dB。该数字为模型敏感性，不能替代实际端口测量。小于 50 μm 的设计点仅作为机理与阳性对照。

长段交叉验证使用 FemSIM 超模、BeamPROP 传播和独立耦合模模型。短段 FullWAVE 采用同一横截面的双芯正反向联合分解。15 μm 间距、发射后 32.4 μm，单独拟合接收芯时双芯与空白都约 −13.6 dB。联合基底后双芯约 −22.28 dB、空白约 −59.57 dB。50 μm 下同一短段的原生读数约 −110.81 dB，空白约 −110.65 dB，未分辨。短段未过线不能证明长距离无串扰。参考[间距数据库](04_INTERLAYER_COUPLING/sem_scan/thresholds.csv)和[短段全矢量对照](04_INTERLAYER_COUPLING/fdtd_pairs.csv)。

**倾角与有限共行长度。** 50 μm 近邻、10 mm、1% 奇模功率的标量弱耦合情景中，取较强的奇模方位，夹角 0°、0.5°、1° 的耦合估计分别约为 −62.92、−70.66、−79.24 dB。有限直段相位抵消会随窗口位置改变，不能把三点拟合为通用单调曲线。O2 六个真实直段用傅里叶积分和直接实空间积分复核。在 742→738，交换源芯、受芯有限子域的估计是 −99.75 和 −99.78 dB。在 221→162 变成 −110.40 和 −103.88 dB。有限端面非正交重叠可解释部分差异。见[角度扫描](04_INTERLAYER_COUPLING/skew/survey/summary.csv)、[实板裸段](04_INTERLAYER_COUPLING/skew/bare_O2/summary.csv)、[端面恒等式](11_BOARD_EVALUATION/FINITE_SLAB.md)。

## 7　1024 通道的整板串扰是多少

每版非对角有向对 1,047,552 个，11 版共 {v['coverage']:,} 个。三维几何近邻为 {v['near']:,} 项，部分同向模型覆盖 {v['partial']:,} 项。尚不能给出全板绝对最大值、累计接收端、平均、P95 或 P99。覆盖率不能由几何距离代替，几何筛除也不自动证明物理零耦合。缺失项以 NaN、SQL NULL 与掩码记录。

固定 1% 奇模 SEM 情景中，O2 已建模路径的非相干累计峰值、线性功率均值转 dB、P95 和 P99 分别为 {fmt(so['sem_inbound_max_db'])}、{fmt(so['sem_inbound_mean_db'])}、{fmt(so['sem_inbound_p95_db'])}、{fmt(so['sem_inbound_p99_db'])} dB。等相位、固定随机相位和对齐幅值压力单列，后者不构成完整物理上界。详见[11 板证据](11_BOARD_EVALUATION/BOARD_REPORT.md)。

## 8　最高串扰出现在哪里

绝对最坏端暂时无法定位。固定 1% 奇模 SEM 情景下，O2 最强单对为 {so['sem_source']}→{so['sem_receiver']}，约 {fmt(so['sem_pair_max_db'])} dB，累计峰值接收端为 {so['sem_peak_rx']}。Z1778 同口径峰值接收端为 {sz['sem_peak_rx']}，Z2177 为 {sem['Z2177']['sem_peak_rx']}。换用按位置估计的真实前程模式比例和接收后程权重时，热点会改变。优先复查 329→185 与 406→201 等敏感结构，再按真实输入和接收方向做空白配对。

另一组模型把纵向相位纳入 3,978 个小角近邻的三模传播，先保留同一模态家族间的转移。在含材料损耗的 three_mode 情景，按源弧长积分时 Z1778 和 O2 的最大来源都是 329→185，峰值差为 0 dB。按接收弧长积分时 O2 最大来源转为 742→738，峰差变成 +3.6428 dB。两种有限子域在截断、跨模项和端面上仍有差异。模型依赖大于这组板间变化，当前无法对实际串扰排出可靠顺序。见[同口径对照](11_BOARD_EVALUATION/jobs/trace_summary_01/contrasts.csv)及[逐站检查](11_BOARD_EVALUATION/jobs/curve_review_01/summary.csv)。

## 9　O2 相对原方案改变了什么

- O0 采用 Z1778 别名。v3 标称预算中，平均基模插损从 {fmt(z0['v3_fund_mean_db'],6)} 到 {fmt(opt['v3_fund_mean_db'],6)} dB，最坏值从 {fmt(z0['v3_fund_max_db'],6)} 到 {fmt(opt['v3_fund_max_db'],6)} dB。对应该版本第 610 路的 2026 M 档连续传播，O2−O0 基模为 {sgn(dm)} dB，三导模为 {sgn(dg)} dB。后者小于 0.005 dB 判据。三模中基模占比变化贡献约 −0.04655 dB，显著影响基模优势。见[610 路贡献](07_COMPLETE_ROUTE_PROPAGATION/direct_610_attribution.csv)。
- 同一 1% SEM 情景下，O2−O0 的累计峰值、均值、P95、P99 差分别为 {pres} dB。O2 平均压力更低，最大压力略升。不能据此说实际串扰已经增加。O6 峰值比 O2 变化 {delta(so,sem['O6'],'sem_inbound_max_db')} dB。Z1778 相比 Z2177 峰值变化 {delta(sem['Z2177'],sz,'sem_inbound_max_db')} dB，均值变化 {delta(sem['Z2177'],sz,'sem_inbound_mean_db')} dB。评价峰值和均值会得到不同的偏好。
- G4 和 variable_radius 的 v3 每路平均同层交叉预算约 {fmt(b['G4']['v3_fund_crossing_mean_db'],5)} 和 {fmt(b['variable_radius']['v3_fund_crossing_mean_db'],5)} dB。零同层交叉取消了该预算项。改变长度、升降和曲率后，总损耗和串扰的变化不能都归给交叉数。工艺、模式、接收口径与压力需要联合评估。

## 10　论文可以使用哪些证据

**本科论文。** 可以报告历史审计与复现、同输入速度对照、无损直导相对收敛、真实几何、已配对的局部和整路测量。对 610 路务必列出档位、两种接收口径及传播计价；对 50 μm 曲线列出高阶比例、长度与模型范围。整板部分可报告工程预算与明确标注的压力情景。

**期刊研究。** 可将 Yee 端面误差、空白背景、联合模态分解、边界敏感性、真实高阶模式和接收口径作为方法与结果素材。正式绝对串扰结论仍需多网格、PML、时间窗、双向互易、动态范围、矢量模式及真实收发路径独立证据。对于未分辨点，图中显示分辨线或留空。禁止把 50 μm 基模理论值、局部奇模转移、压力情景或长段模型直接写成 1024 通道板的已验证绝对串扰。

{links['figure']} · {links['methods']} · [研究计划](MASTER_RESEARCH_PLAN.md) · [待算与待验证任务](REMAINING_TASKS.csv)
"""
 # Markdown links in generated reports must remain inside this experiment.
 bad=[]
 for url in re.findall(r'\]\(([^)]+)\)',s):
  if url.startswith(('http:','https:')):continue
  if not (R/url).is_file():bad.append(url)
 if bad:raise FileNotFoundError(bad)
 atomic(R/'FINAL_REPORT.md',lambda f:f.write_text(s,encoding='utf8'))
 print('report generated',len(s))


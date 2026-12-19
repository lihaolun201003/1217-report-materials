"""Scope-preserving Chinese report. All snapshot numbers come from their domain reports."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from rolling import *
from report_end import finish
def deliver(v):
 rows=read(R/'BOARD_COMPARISON.csv');b={x['board']:x for x in rows}
 z0=b['Z1778'];opt=b['O2']
 sem={r['board']:r for r in read(d[11]/'jobs/sem_press_compare/SEM_PRESSURE.csv')}
 so=sem['O2'];sz=sem['Z1778']
 routes=read(d[7]/'direct_610.csv')
 group={r['board']:r for r in routes if r['tier']=='M'}
 calc=lambda a,key:fmt(float(a[key]),5)
 dm=contrast(group['O0'],group['O2'],'total_db');dg=contrast(group['O0'],group['O2'],'guided_total_db')
 def shifts(a,c,keys):return '、'.join(fmt(contrast(a,c,k),4,True) for k in keys)
 pres=shifts(sz,so,['sem_inbound_max_db','sem_inbound_mean_db','sem_inbound_p95_db','sem_inbound_p99_db'])
 stages=v['recovery'];p8=v['p8'];pairs=v['ef']
 tx=f"""# RSoft 2026 三维光波导仿真与串扰研究

**{'暂停时研究报告' if (A/'PAUSE').exists() else '增量研究报告'}，{v['at']}。** 文中保留未通过项。具体数值见[结果表](FINAL_RESULTS_TABLE.md)，进程状态见[任务记录](LIVE_STATUS.md)，证据来源见[复核说明](REPRODUCTION.md)。

## 核心结论

- O2 的工程预算和第 610 路的 M 档原生连续传播都显示基模接收损耗下降。第 610 路的三导模总功率没有同等改善。用哪几种模式接收，会改变对损耗优化效果的判断。
- 50 μm 适合作为当前版图的保守几何约束。对光学串扰的判断仍取决于高阶模占比、共行长度、相位失配和接收端。证据不足以把 50 μm 宣称为所有器件的充分条件，也不足以支持直接缩小设计间距。
- 11 张有向矩阵覆盖全部通道编号。其中可用的原生整板绝对串扰项为 **{v['absolute']:,}/{v['coverage']:,}**。缺失项保留为空。最坏接收端、均值或分位数均须说明模型及覆盖范围。

{v['status']}

{v['timing']}

## 1　原来哪些仿真没有跑通

32 个停止队列共登记 1,577 个计划引用。冻结口径中 616 个已有尝试、14 个在途、947 个未启动取消。另有串行执行的在途记录，按[原始进程对照](00_HISTORICAL_AUDIT/inflight_15_reconciled.csv)区分。947 项映射到 943 个执行标识，包括别名复用和归并。[冻结清单](00_HISTORICAL_AUDIT/frozen_1577_audit.csv)与[逐项恢复状态](00_HISTORICAL_AUDIT/current_mapping_947.csv)保留原键和依赖。

历史缺口还包括 18 个 FullWAVE 直导试件的绝对校准、59 个交叉试件的方向串扰、零交叉真实通道的五个开边界输出、空间弯网格和真实整路配对。交叉角历史 320 组配对作为旧协议的有效参考，不能直接合并到新的绝对功率口径。存在仅在局部发射块写入模式、实际退回默认源的例子。7.5° 的 BeamPROP 奇模对照中，旧声明入口近乎纯基模，改成全局声明后奇模入口约为 1。详见[发射控制](08_CROSSING_ANGLE_RESEARCH/p1h_negative_control.csv)。

## 2　本轮实际完成了什么

恢复表中已有 {stages.get('COMPLETED',0)} 个执行标识完成，{stages.get('PAUSED',stages.get('RUNNING',0))} 个{'暂停' if (A/'PAUSE').exists() else '运行'}，{stages.get('NOT_STARTED',0)} 个未启动。它们只代表 947 项来源的恢复子集。新实验、审计和后处理单独计数。已有 {v['p5']} 个 P5/P6 BeamPROP 作业完成读回。M 档同端点 E/F 完整配对 {pairs.get('pairs_complete','—')}/93。P8 的联合原生结构组已读回 {p8.get('native_joint_groups','—')} 组，整路记录 {p8.get('continuous_route_cases','—')} 条。

两个分离试验中缺失的 Z1778 F 空白、两个板各自 MW 双芯与空白共五个输出已完成。10 个历史 exposure 缺项已恢复。独立开边界共得到 10 个有源与空白配对，另存原始接收投影和沿程背景。P3 真几何通道对按板重新定位，反向共行的端点方向单列。见[分离段](05_REAL_3D_PROXIMITY/open_pair_results.csv)、[曝光试验](05_REAL_3D_PROXIMITY/exposure_pairs.csv)、[第 741 路](05_REAL_3D_PROXIMITY/arc741_pairs.csv)和[整板报告](11_BOARD_EVALUATION/BOARD_REPORT.md)。

v4.0 最近一次[数据库发布记录](10_OPTICAL_DATABASE_V4/RSoft_7um_1310nm_OpticalDB_v4.0/release.json)包含 {v['db_tables']} 个数据表、{v['db_rows']:,} 行。数据库为增量快照，发布时刻可能稍早于本报告。表行数包括控制和诊断数据。[失败记录](FAILED_CASES.csv)保留退出码、原因、输入散列和后继试验。精确配置未收敛时不以替代对照冒充成功。

## 3　哪些结果实现了收敛

**相对插损。** 无损 7 μm 短直波导在 0.12 和 0.10 μm、双向、TE/TM、半域和全域、改变 PML、计算窗、时间步、终止时间、振幅、相位与网格原点等 16 个试件中，校正后最大相对插损偏差 0.00103 dB。14 个全域试件的六面相对闭合残差最大约 5.05×10⁻⁶。此结论限定于该组短直导的相对功率比。面法向核对发现两张侧面指向盒内，现逐面改为外法向。37 个对照试件与原生闭盒的最大差从约 1.15×10⁻⁴ 降到 1.15×10⁻⁷。见[改正前后对照](02_POWER_NORMALIZATION/six_face_closure.csv)，逐量验收见[直导筛查](02_POWER_NORMALIZATION/calibration_gates.csv)。

**端面采样。** 原生功率记录按 s·|s| 复原符号，文件重叠监视器按 s² 还原。分别处理 Yee 空间和时间错位，保留原始复场。0.12 μm 正向全域显式发射试件的七个监视面拟合前向功率极差约从 0.22011 dB 降为 0.000132 dB。关闭发射归一化后，原生时间平均读数应乘 1/2，与 ½ Re(E×H*) 的面积积分对照。V² 到 W 的换算独立检验。以上不消除源注入与标称功率之差。见[实测与预测](02_POWER_NORMALIZATION/yee_fields.csv)和[绝对量](02_POWER_NORMALIZATION/power_calibration.csv)。

**独立六模检验。** 取 7 μm 方芯的六支矢量本征场，依次激励并实测入射、中央和出射复幅值。在 0.12 μm、12 μm 长的区间里，实测入射矩阵按列归一后条件数约 1.010。通量度量下六阶传递矩阵给出的相对插损范围约 −0.000528 至 −0.000001 dB，和独立正定最小二乘的最坏比值差约 2.23×10⁻⁸ dB。小负值保留作数值误差。此结果只测试传递比，六个源的绝对注入值仍需逐支验收。见[传递矩阵与奇异值](02_POWER_NORMALIZATION/vector_operators.csv)、[未参与拟合的检验](02_POWER_NORMALIZATION/vector_checks.csv)。

**一次失败及辨因。** 7 μm 方芯的内置奇模源未被接受。FullWAVE 三维解析光纤源按圆芯计算，V≈2.3467，小于 LP₁₁ 截止值 2.4048。只把源直径改到 7.25 或 8 μm，保持结构为 7 μm 方芯，三个阳性对照的入口基模占比均低于 10⁻¹³。方芯矢量模采用独立文件输入。见[源定义](02_POWER_NORMALIZATION/analytic_fiber_control.csv)、[实际读数](02_POWER_NORMALIZATION/standards_results.csv)。

**空间弯及模式。** 历史重点 49 个结构的基模与三模原判据分别通过 38 和 45 个。不同收敛口径按[新网格表](06_SPATIAL_BEND_CONVERGENCE/P5_PROGRESS.md)分开。标量谱元的阶次、窗口和直接双芯本征检验验证了该标量算子的数值实现，不能由此认证全矢量极弱耦合。见[算子对照](04_INTERLAYER_COUPLING/scalar_observables.csv)。

**连续传播中的相位。** 118 路整路 M、U 档曾相差约 0.16131 dB。对齐末弯前同一截面后，历史原生末段基模差 U−M 为 −0.16123 dB。将入口三模代入独立末段传播，在 32 阶 root 方案中预测 −0.16310 dB。互换模态振幅和相位得到振幅影响约 −0.00010 dB、相位影响约 −0.16299 dB。相位以 Y 奇模相对基模为主要贡献。610 路 O2−O0 同法原生末段差 −0.09808 dB，模型几何贡献约 −0.10105 dB，前程状态贡献约 +0.00291 dB。末段与整路对齐位置不同，不能把末段值写成整路差。见[交叉替换试验](07_COMPLETE_ROUTE_PROPAGATION/terminal_models/factorial.csv)及[同面误差](07_COMPLETE_ROUTE_PROPAGATION/terminal_models/historical_errors.csv)。

**实际高阶模。** 从 18 个历史原生整路算例的 62 个弯前站中，每个几何和位置保留最细档，再要求三导模和接收窗功率的相对差不超过 5×10⁻⁴，得到 13 个几何的 38 站。奇模合计功率占比约 0.0864% 至 2.4093%，中位数约 0.3772%，其中 6 站 Y 奇模占比达到 1%。1% 是有实例支持的敏感性情景。该样本偏向重点通道，不代表整板分布。见[前程站点](07_COMPLETE_ROUTE_PROPAGATION/modal_pose/history/stations.csv)及[筛选与范围](07_COMPLETE_ROUTE_PROPAGATION/modal_pose/history/range.csv)。

**交叉损耗的相加误差。** 以第 699 路原始曲线和相同路径去臂空白做正向标量传播。F28 档 G4 七处交叉的联合基模损耗为 0.68717 dB，逐处和为 0.71813 dB。可变半径五处交叉分别为 0.57306 和 0.58890 dB。联合项从 M 到 F28 的差分别约 0.00024 和 0.00006 dB。两条线路相加误差都超过 0.005 dB，需保留相位和模态演化。该项只检验这两个结构与该模型。见[联合传播](09_MULTIPLE_CROSSINGS/route699_end_to_end.csv)、[分解](09_MULTIPLE_CROSSINGS/route699_additivity.csv)。

## 4　哪些问题仍有缺口

### 独立模型、网格与版本

第 421 路的 0.20238 dB 跨方法差异对参考传播常数敏感。在独立 FFT 传播器中把参考折射率由 1.5 改到约 1.503756，与历史 X 档基模损耗差可缩至约 −0.00416 dB。与 2026 同 F 档原生传播对照仍相差 +0.02577 dB。参考参数敏感不等于网格收敛。带 k0 表达式但未生效的输入单列为负对照，后续使用回读可核对的十进制参数。第 209 路和 V450 分别保留网格与边界筛查。见[参考传播常数检验](06_SPATIAL_BEND_CONVERGENCE/kbar/anchored_comparison.csv)、[跨方法对照](06_SPATIAL_BEND_CONVERGENCE/kbar/cross_solver.csv)、[负对照](06_SPATIAL_BEND_CONVERGENCE/kbar/negative_controls.csv)及[逐指标收敛](06_SPATIAL_BEND_CONVERGENCE/strict_grid_review.csv)。

### 绝对功率与四端口

0.12 μm 的单位功率输入经 Yee 修正后，导模功率仍比名义值高约 0.00880 dB。对同一无反射参考，通量形式和正定拟合给出的极小反向读数也能相差十余 dB。六面净通量闭合可以与虚假微弱反射同时出现。必须分别检验收支、绝对单位、模态方向与动态范围。

P1 是主臂输入，P2 是直通，P3 与 P4 是交叉双向输出。串扰始终为 10 log₁₀(P接收导模/P入射导模)。空白用于评估分辨线，未从双芯功率里相减。P2 的基模与全导模附加损耗分别对匹配直导归一。各端口的非基模功率、返回功率及净面通量单列，未分配的功率可混有截断、数值反射、基底失配和辐射，不能全部写为辐射或串扰。

远端三面试验中，90° 的 P3 全导模中心读数在 0.18、0.15、0.12 μm 依次为 −77.30、−80.25、−81.94 dB。单网格下三个端面可以相当一致，跨网格仍不稳。90° 四分之一域与半域在上述三档的 P3 中心读数差均不超过 0.0021 dB。缩域可复现原网格结果，无法消除离散误差。45° 还存在孔径尾场和非轴向源问题。最细网格的判断以[逐方向验收](03_DIRECTIONAL_CROSSTALK/directional_gates.csv)为准。复数矩阵按实际入射臂建立，缺列不补。相反方向只在真实反向激励完成后才检验互易，四分之一域只使用独立的 P1、P2、P3。见[复数基模散射列](03_DIRECTIONAL_CROSSTALK/S_fundamental_complex.csv)、[互易残差](03_DIRECTIONAL_CROSSTALK/S_reciprocity.csv)、[端口收支](03_DIRECTIONAL_CROSSTALK/balances.csv)。
"""
 return finish(tx,v,sem,sz,so,group,dm,dg,pres,z0,opt,b)



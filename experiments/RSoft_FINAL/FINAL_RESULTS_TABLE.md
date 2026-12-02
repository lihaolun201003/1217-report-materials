# 最终科研结果汇总

| 研究项目 | 冻结结果或适用场景 | 原生求解器或计算方法 | 证据状态 | 数据 |
|---|---|---|---|---|
| 直波导导模 | 6 个全矢量态，基模双态 nₑff = 1.503744364，弱导标量 3 个空间模 | FemSIM，模场及功率投影 | 多配置可复核的 7 μm 结果 | [模态](optical_database/mode_properties.csv) |
| 传播 | 0.05 dB/cm 名义输入，四长度配对拟合 0.050059 dB/cm | BeamPROP | 名义参数和实现验证 | [传播](optical_database/propagation_loss.json) |
| 平面弯曲 | R15、90° 观测包络约 7.2753×10⁻⁶ dB | FemSIM，复本征值 | 观测包络，连续极限泄漏未辨 | [弯曲](optical_database/planar_bending_loss.csv) |
| 模式失配 | 三接头 0.01601 / 0.06322 / 0.01601 dB | FemSIM，矢量互通量 | 局部基模功率重叠 | [接头](optical_database/local_mode_mismatch.csv) |
| 双圆弧升降 | R15 十高度，基模 0.04167–0.13857 dB，全导模 0.03921–0.09118 dB | BeamPROP 配对及模态投影 | 十高度达项目所设控制目标 | [升降](optical_database/s_bend_loss_final.csv) |
| 交叉插损 | 21 目标角，45°/90° 全波基模候选 0.03393 / 0.01905 dB | BeamPROP / FullWAVE，匹配直波导去嵌 | 分角度标记，全波绝对六模功率待校准 | [插损](optical_database/crossing_loss_final.csv) |
| 方向串扰 | 45° P3 基模 −66.96 dB 候选，90° −88.42 dB 条件分辨线 | BeamPROP / FullWAVE，空白及尾窗控制 | B 候选与 D 分辨线，缺值留空 | [串扰](optical_database/crossing_crosstalk_final.csv) |
| 同层平行 | 10–20 μm 可分辨超模分裂与标量系数约在 10% 内相符 | FemSIM + 标量格林重叠 | 近间距原生交叉核对 | [平行](optical_database/parallel_coupling.csv) |
| 层间耦合 | 50 μm 标量 κ ≈ 4.33×10⁻¹³ μm⁻¹，72 个有向直段重叠场景 | 耦合模 + 几何 | 不可分辨原生值，单独保留工程场景 | [层间](optical_database/interlayer_coupling.csv) |
| 真实曲率 | 事件 581 的基模最大配对差为 0.444220 dB | BeamPROP，真实几何与同角基线 | 局部几何证据，其他事件使用代理或敏感项 | [曲率](optical_database/real_curvature_crossing.csv) |
| G4 整板 | 1024 路，基模均值/P95/最大 1.0941/1.7424/2.3948 dB，全导模均值 1.0441 dB | 逐路工程预算 | 基模及全导模相对场景 | [逐路](board_results/board_per_route_final.csv) |
| G4 直接串扰 | 基模 660/2566，全导模 260/2566 | 单交叉传播及线性功率累加 | 仅有功率证据的事件，含掩码 | [覆盖](board_results/05_board_prediction/coverage.csv) |
| 五方案 | 基模均值 1.0941 / 1.0634 / 1.2520 / 1.2834 / 1.2698 dB | 统一局部预算 | 压力区间重叠，串扰覆盖不同 | [比较](board_results/scheme_comparison.csv) |

## 论文与组会图表

正文中的图号与 [PNG 和矢量下载目录](figures/) 一一对应。完整升降与曲率配对请同时引用数据表。整板分布引用时应标注为工程预算，交叉串扰图保留 D 类分辨线和各方案覆盖率。

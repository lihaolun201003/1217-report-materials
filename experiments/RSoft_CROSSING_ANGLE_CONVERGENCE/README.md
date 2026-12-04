# RSoft 交叉角度专项研究

对象为 1310 nm、7 × 7 μm 阶跃型玻璃波导。专项结果用于 1024 通道三维布线的局部交叉损耗预算。冻结的 [v1.0 数据库与整板证据](../RSoft_FINAL/)及 [Phase 5 数据与离散角度库](../RSoft_OPTICAL_VALIDATION_PHASE5/)分别保留。

- [执行摘要](EXECUTIVE_SUMMARY.md) · [研究报告](FINAL_REPORT.md) · [结果总表](FINAL_RESULTS_TABLE.md) · [适用范围与限制](LIMITATIONS.md)
- [定义、验收与复现](SPEC.md) · [逐项实验状态](EXPERIMENT_STATUS.csv) · [来源与哈希](MANIFEST.json)
- [几何审计](01_geometry_audit/) · [BeamPROP](02_beamprop_angle_sweep/) · [FullWAVE](03_fullwave_angle_sweep/) · [网格收敛](04_mesh_convergence/)
- [网格平移与旋转](05_grid_shift_rotation/) · [边界、终止时间与端口](06_boundary_time_port_controls/) · [求解器比较](07_solver_comparison/) · [光学机制](08_physical_mechanism/)
- [曲线拟合](09_curve_fitting/) · [本专项候选数据库](10_optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/README.md) · [五种整板预算](11_board_evaluation/) · [科研图件](figures/)
- [原生证据与本机恢复](evidence/) · [归档核验脚本](scripts/) · [文献](REFERENCES.md)

P0 的七档统一网格接受数据和 P1 的 0.18 μm 基础角度节点均支持大角度插损总体下降。原混合配置下 60° 附近的峰可由已测数值与配置差异改变。小角度 BeamPROP 的非单调观测和 7.5°–7.75° 浅峰区随数据保留，适用性见报告。

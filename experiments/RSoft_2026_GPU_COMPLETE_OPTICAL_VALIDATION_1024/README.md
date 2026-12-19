# RSoft 2026 光学仿真与串扰研究 · 暂停快照

2026 年 12 月 19 日 21:11:16（北京时间）冻结。已完成 3,093 / 8,952 个任务，其中原生求解 1,091 次，408 次有 GPU 设备日志。另有 24 项已暂停、5,718 项未启动、39 项失败、78 项受阻或被替代。任务包含基准与后处理，不能由任务比例推断研究完成度。

[研究报告](FINAL_REPORT.md) · [结果表](FINAL_RESULTS_TABLE.md) · [暂停明细](LIVE_STATUS.md) · [原生求解台账](NATIVE_SIMULATION_LEDGER.csv) · [失败记录](FAILED_CASES.csv) · [图件](13_FIGURES/FIGURE_INDEX.md) · [离线复核](REPRODUCTION.md)

## 可以确认的结果

- 0.12 μm 直导对照下，FullWAVE 单 GPU 相对四线程 CPU 的单任务加速约 20.83 倍。单卡四任务的批量吞吐比约 49.74 倍。[基准数据](GPU_BENCHMARK.csv)
- 第 610 路 F 档，O2 相对 O0 的基模总损耗下降 0.042034 dB，三导模总损耗增加 0.004547 dB。后者小于 0.005 dB 的判别阈值。[整路结果](07_COMPLETE_ROUTE_PROPAGATION/direct_610.csv)
- 11 张板共 11,523,072 个非对角有向通道对，961,808 个几何近邻，2,264 个有部分同向模型。**整板原生绝对串扰通过验证的条目为 0**。未知值保留 NaN 与掩码，不可用压力情景替代。[板级报告](11_BOARD_EVALUATION/BOARD_REPORT.md) · [矩阵路径和哈希](CROSSTALK_COVERAGE.csv) · [损耗对照](BOARD_COMPARISON.csv)

## 数据范围

[总台账](EXPERIMENT_STATUS.csv) · [收敛判据](CONVERGENCE_RESULTS.csv) · [待复核项](REMAINING_TASKS.csv) · [947 条历史映射](00_HISTORICAL_AUDIT/current_mapping_947.csv) · [v4 研究数据库](10_OPTICAL_DATABASE_V4/RSoft_7um_1310nm_OpticalDB_v4.0/) · [证据索引](16_RAW_EVIDENCE/started_jobs.csv)

分项表保留各自最后读回的时间，统一任务状态以暂停明细为准。原始场、求解器及运行环境保留在本机。

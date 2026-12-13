# 图件与配套数据

每张图均提供 PDF、PNG、实际绘图数据和独立入口。点击图名打开矢量版，列名和单位见各图数据与同名脚本。磁盘上的复场与矩阵另保存在对应实验目录，有效性掩码随原始结果保存。

[文件摘要与像素检查](index.csv) · [合订报告与图集](../15_final_report/RESEARCH_BRIEF.pdf) · [复现顺序](../REPRODUCE.md)

| 编号 | 矢量图 | 位图 | 绘图数据 | 生成脚本 |
|---|---|---|---|---|
| 01 | [第 637 路的倾斜双圆弧](01_skew_turn.pdf) | [PNG](01_skew_turn.png) | [772 行](data/01_skew_turn.csv) | [fig_geometry.py](../scripts/fig_geometry.py) |
| 02 | [第 741 路的穿弯长坡](02_through_ramp.pdf) | [PNG](02_through_ramp.png) | [711 行](data/02_through_ramp.csv) | [fig_geometry.py](../scripts/fig_geometry.py) |
| 03 | [第 637 路原位替换](03_matched_pair.pdf) | [PNG](03_matched_pair.png) | [1,545 行](data/03_matched_pair.csv) | [fig_geometry.py](../scripts/fig_geometry.py) |
| 04 | [出口与沿程复场分布](04_native_field.pdf) | [PNG](04_native_field.png) | [1,658 行](data/04_native_field.csv) | [fig_fields.py](../scripts/fig_fields.py) |
| 05 | [基模和奇模功率交换](05_mode_power.pdf) | [PNG](05_mode_power.png) | [2 行](data/05_mode_power.csv) | [fig_fields.py](../scripts/fig_fields.py) |
| 06 | [按净升降高度比较](06_height.pdf) | [PNG](06_height.png) | [74 行](data/06_height.csv) | [fig_scan.py](../scripts/fig_scan.py) |
| 07 | [按水平转角比较](07_turn_angle.pdf) | [PNG](07_turn_angle.png) | [68 行](data/07_turn_angle.csv) | [fig_scan.py](../scripts/fig_scan.py) |
| 08 | [空间半径敏感性](08_radius.pdf) | [PNG](08_radius.png) | [34 行](data/08_radius.csv) | [fig_scan.py](../scripts/fig_scan.py) |
| 09 | [高度与转角联合响应](09_response_surface.pdf) | [PNG](09_response_surface.png) | [62 行](data/09_response_surface.csv) | [fig_scan.py](../scripts/fig_scan.py) |
| 10 | [同件网格加密](10_grid_convergence.pdf) | [PNG](10_grid_convergence.png) | [294 行](data/10_grid_convergence.csv) | [fig_validation.py](../scripts/fig_validation.py) |
| 11 | [真实结构留出验证](11_native_prediction.pdf) | [PNG](11_native_prediction.png) | [456 行](data/11_native_prediction.csv) | [fig_validation.py](../scripts/fig_validation.py) |
| 12 | [端口损耗热力图](12_endpoint_heatmap.pdf) | [PNG](12_endpoint_heatmap.png) | [2,048 行](data/12_endpoint_heatmap.csv) | [fig_boards.py](../scripts/fig_boards.py) |
| 13 | [逐路分布与累计比例](13_channel_distribution.pdf) | [PNG](13_channel_distribution.png) | [4,096 行](data/13_channel_distribution.csv) | [fig_boards.py](../scripts/fig_boards.py) |
| 14 | [历史板均值及尾部](14_board_comparison.pdf) | [PNG](14_board_comparison.png) | [24 行](data/14_board_comparison.csv) | [fig_boards.py](../scripts/fig_boards.py) |
| 15 | [整板预算构成](15_loss_components.pdf) | [PNG](15_loss_components.png) | [12 行](data/15_loss_components.csv) | [fig_boards.py](../scripts/fig_boards.py) |
| 16 | [层间近邻与串扰掩码](16_crosstalk.pdf) | [PNG](16_crosstalk.png) | [6 行](data/16_crosstalk.csv) | [fig_mechanism.py](../scripts/fig_mechanism.py) |
| 17 | [最差通道整路复核](17_worst_route.pdf) | [PNG](17_worst_route.png) | [10,596 行](data/17_worst_route.csv.gz) | [fig_boards.py](../scripts/fig_boards.py) |
| 18 | [升降次数与损耗前沿](18_pareto_front.pdf) | [PNG](18_pareto_front.png) | [39 行](data/18_pareto_front.csv) | [fig_optimal.py](../scripts/fig_optimal.py) |
| 19 | [几何与光学方案比较](19_loss_aware_comparison.pdf) | [PNG](19_loss_aware_comparison.png) | [8 行](data/19_loss_aware_comparison.csv) | [fig_optimal.py](../scripts/fig_optimal.py) |
| 20 | [第 117 路相位敏感性](20_phase_memory.pdf) | [PNG](20_phase_memory.png) | [304 行](data/20_phase_memory.csv) | [fig_mechanism.py](../scripts/fig_mechanism.py) |
| 21 | [原位换型的几何约束](21_site_clearance.pdf) | [PNG](21_site_clearance.png) | [1,416 行](data/21_site_clearance.csv) | [fig_sites.py](../scripts/fig_sites.py) |
| 22 | [转角扫描中的模式干涉](22_turn_interference.pdf) | [PNG](22_turn_interference.png) | [202 行](data/22_turn_interference.csv) | [fig_extensions.py](../scripts/fig_extensions.py) |
| 23 | [单端面偏移代价](23_facet_offset.pdf) | [PNG](23_facet_offset.png) | [303 行](data/23_facet_offset.csv) | [fig_extensions.py](../scripts/fig_extensions.py) |
| 24 | [模型适用域与误差](24_holdout_conditions.pdf) | [PNG](24_holdout_conditions.png) | [72 行](data/24_holdout_conditions.csv) | [fig_validation.py](../scripts/fig_validation.py) |
| 25 | [接收导离开窗口的影响](25_departure_boundary.pdf) | [PNG](25_departure_boundary.png) | [6,611 行](data/25_departure_boundary.csv) | [fig_boundaries.py](../scripts/fig_boundaries.py) |
| 26 | [交叉角与直通损耗](26_crossing_angle.pdf) | [PNG](26_crossing_angle.png) | [200 行](data/26_crossing_angle.csv) | [fig_crossing.py](../scripts/fig_crossing.py) |
| 27 | [相邻交叉的联合传播](27_adjacent.pdf) | [PNG](27_adjacent.png) | [1,204 行](data/27_adjacent.csv) | [fig_interactions.py](../scripts/fig_interactions.py) |
| 28 | [参考波数和直段相位](28_reference_phase.pdf) | [PNG](28_reference_phase.png) | [6,675 行](data/28_reference_phase.csv.gz) | [fig_reference.py](../scripts/fig_reference.py) |
| 29 | [局部位置偏差与净距](29_local_tolerance.pdf) | [PNG](29_local_tolerance.png) | [979 行](data/29_local_tolerance.csv) | [fig_local_risk.py](../scripts/fig_local_risk.py) |
| 30 | [第 699 路连续交叉](30_pair_phase.pdf) | [PNG](30_pair_phase.png) | [610 行](data/30_pair_phase.csv) | [fig_pairphase.py](../scripts/fig_pairphase.py) |
| 31 | [奇模尾场和空白底噪](31_tail.pdf) | [PNG](31_tail.png) | [679 行](data/31_tail.csv) | [fig_tail.py](../scripts/fig_tail.py) |
| 32 | [双芯矢量超模](32_vector.pdf) | [PNG](32_vector.png) | [11,563 行](data/32_vector.csv.gz) | [fig_vector.py](../scripts/fig_vector.py) |
| 33 | [次数效应与高度构成](33_vertical_cost.pdf) | [PNG](33_vertical_cost.png) | [240 行](data/33_vertical_cost.csv) | [fig_vertical.py](../scripts/fig_vertical.py) |
| 34 | [升降高度和奇模相位](34_vertical_modes.pdf) | [PNG](34_vertical_modes.png) | [10 行](data/34_vertical_modes.csv) | [fig_biarc.py](../scripts/fig_biarc.py) |
| 35 | [改变弯曲面方向](35_bend_planes.pdf) | [PNG](35_bend_planes.png) | [185 行](data/35_bend_planes.csv) | [fig_planes.py](../scripts/fig_planes.py) |
| 36 | [反曲率中点和模式奇偶性](36_midpoint_sign.pdf) | [PNG](36_midpoint_sign.png) | [15 行](data/36_midpoint_sign.csv) | [fig_midplane.py](../scripts/fig_midplane.py) |
| 37 | [两侧预留长度的影响](37_footprint.pdf) | [PNG](37_footprint.png) | [72 行](data/37_footprint.csv) | [fig_footprint.py](../scripts/fig_footprint.py) |
| 38 | [近邻相互作用全程积分](38_exposure_tail.pdf) | [PNG](38_exposure_tail.png) | [2,048 行](data/38_exposure_tail.csv) | [fig_exposure.py](../scripts/fig_exposure.py) |
| 39 | [互换交叉入射端口](39_crossing_ports.pdf) | [PNG](39_crossing_ports.png) | [20 行](data/39_crossing_ports.csv) | [fig_reversal.py](../scripts/fig_reversal.py) |
| 40 | [第 897 路的偏振轴差](40_axis_balance.pdf) | [PNG](40_axis_balance.png) | [4,830 行](data/40_axis_balance.csv.gz) | [fig_axis.py](../scripts/fig_axis.py) |
| 41 | [出口后继续传播 6 mm](41_remote_plane.pdf) | [PNG](41_remote_plane.png) | [15,615 行](data/41_remote_plane.csv.gz) | [fig_escape.py](../scripts/fig_escape.py) |
| 42 | [长直段相位误差与整板均值](42_phase_pressure.pdf) | [PNG](42_phase_pressure.png) | [8,053 行](data/42_phase_pressure.csv.gz) | [fig_phase_pressure.py](../scripts/fig_phase_pressure.py) |
| 43 | [峰值改善的适用范围](43_ensemble_peak_changes.pdf) | [PNG](43_ensemble_peak_changes.png) | [264 行](data/43_ensemble_peak_changes.csv) | [fig_scenarios.py](../scripts/fig_scenarios.py) |
| 44 | [加工扰动和情景覆盖率](44_process_coverage.pdf) | [PNG](44_process_coverage.png) | [50 行](data/44_process_coverage.csv) | [fig_scenarios.py](../scripts/fig_scenarios.py) |
| 45 | [第 118 路的网格分歧](45_long_route_resolution.pdf) | [PNG](45_long_route_resolution.png) | [7,518 行](data/45_long_route_resolution.csv.gz) | [fig_interpret.py](../scripts/fig_interpret.py) |
| 46 | [关键通道的损耗取舍](46_route_tradeoffs.pdf) | [PNG](46_route_tradeoffs.png) | [22 行](data/46_route_tradeoffs.csv) | [fig_interpret.py](../scripts/fig_interpret.py) |
| 47 | [接收余段的空白背景](47_port_blank_response.pdf) | [PNG](47_port_blank_response.png) | [4,970 行](data/47_port_blank_response.csv) | [fig_receivers.py](../scripts/fig_receivers.py) |
| 48 | [保持最低峰值的代价](48_three_objectives.pdf) | [PNG](48_three_objectives.png) | [75 行](data/48_three_objectives.csv) | [fig_triple.py](../scripts/fig_triple.py) |
| 49 | [32 个情景的最低收益](49_robust_gain.pdf) | [PNG](49_robust_gain.png) | [33 行](data/49_robust_gain.csv) | [fig_robust.py](../scripts/fig_robust.py) |

在实验根目录执行以下绘图入口。先生成对应实验的表格和复场，再执行脚本。单张图的具体命令也可在索引的 `replay` 列查到。

~~~powershell
python scripts/fig_geometry.py
python scripts/fig_fields.py
python scripts/fig_scan.py
python scripts/fig_validation.py
python scripts/fig_boards.py
python scripts/fig_mechanism.py
python scripts/fig_optimal.py
python scripts/fig_sites.py
python scripts/fig_extensions.py --modes --registration
python scripts/fig_boundaries.py
python scripts/fig_crossing.py
python scripts/fig_interactions.py
python scripts/fig_reference.py
python scripts/fig_local_risk.py
python scripts/fig_pairphase.py
python scripts/fig_tail.py
python scripts/fig_vector.py
python scripts/fig_vertical.py
python scripts/fig_biarc.py
python scripts/fig_planes.py
python scripts/fig_midplane.py
python scripts/fig_footprint.py
python scripts/fig_exposure.py
python scripts/fig_reversal.py
python scripts/fig_axis.py
python scripts/fig_escape.py
python scripts/fig_phase_pressure.py
python scripts/fig_scenarios.py
python scripts/fig_interpret.py
python scripts/fig_receivers.py
python scripts/fig_triple.py
python scripts/fig_robust.py
python scripts/fig_index.py
~~~

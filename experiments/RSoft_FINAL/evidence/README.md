# 原始证据索引

[原生调用审计](NATIVE_RUN_AUDIT.md)说明执行次数和跨阶段复用口径。[逐项执行记录](native_run_ledger.csv)包含原始项目与调用记录位置。[跨阶段复用表](cross_phase_reuse.csv)以来源算例和使用阶段为键。每阶段报告、工程、原始输出、数据、程序和日志的文件级索引见[历史归档](../archive/README.md)。

下表的路径以对应的 Phase 1–4 实验目录为起点。GitHub 保留已发布的历史目录，文件级索引的 `published_path_at_baseline` 列标出基线提交下可直接取得的路径。大型原始光场从本地原始目录或已校验的压缩包读取。

| 研究问题 | 阶段 | 优先核对文件与数据 |
| --- | --- | --- |
| 本征模式与基底归一化 | 1 | `01_mode_analysis/femsim_modes.csv`、`01_mode_analysis/weak_guidance_basis.json`、`04_mode_mismatch/vector_straight_flux_gram.json` |
| 名义传播衰减的设置验证 | 1 | `02_propagation_loss/transmission.csv`、`EXPERIMENT_REPORT.md` |
| 平面圆弧的辐射包络 | 1 | `03_bending_loss/bend_arc_loss_envelope.csv`、`03_bending_loss/single_arc_propagation.csv`、`03_bending_loss/bend_eigenpairs.csv` |
| 局部曲率接头的基模重叠 | 1 | `04_mode_mismatch/fundamental_overlap.csv`、`04_mode_mismatch/overlap_matrix_partial_vector.csv` |
| 完整 R15 升降结构 | 2、3 | Phase 2 `01_s_bend_convergence/all_cases.csv`，Phase 3 `07_s_bend_final/all_cases.csv`、`s_bend_final.csv`、`S_BEND_FINAL_REPORT.md` |
| 倾斜芯区法向宽度 | 3 | `01_fullwave_solver_audit/normal_core_check.csv`、`01_fullwave_solver_audit/index_rasterization.csv`、`BEAMPROP_FULLWAVE_COMPARISON.md` |
| 交叉插损与串扰 | 3、4 | Phase 3 `02_fullwave_convergence/native_port_metrics.csv`、`05_crossing_database/native_modal_metrics.csv`，Phase 4 `02_crossing_crosstalk/native_and_inherited_evidence.csv`、`crossing_database_final.csv` |
| FullWAVE 功率归一化 | 3、4 | Phase 3 `01_fullwave_solver_audit/phasor_port_power_audit.csv`，Phase 4 `01_power_normalization/straight_quadrature_audit.csv`、`POWER_NORMALIZATION_REPORT.md` |
| 平行波导和层间串扰 | 1、4 | Phase 1 `07_interlayer_coupling/parallel_supermodes.csv`、`07_interlayer_coupling/parallel_green_overlap.csv`，Phase 4 `04_geometry_mapping/G4_parallel_neighbours.csv`、`05_board_prediction/adjacent_layer_parallel_scenario.csv` |
| 真实曲率的配对对照 | 3、4 | Phase 3 `06_real_geometry_crossing/paired_curvature_sensitivity.csv`，Phase 4 `04_geometry_mapping/minimum_angle_curvature_control.csv` |
| 真实板级几何 | 1、3、4 | Phase 1 `08_board_prediction/geometry_audit.json`、`08_board_prediction/transition_geometry.csv`，Phase 3 `crossing_geometry_classification.csv`，Phase 4 `04_geometry_mapping/G4_events.csv` |
| 逐路预算、直接串扰与五方案 | 4 | `board_summary.json`、`board_per_route_final.csv`、`05_board_prediction/coverage.csv`、`board_direct_crosstalk_matrix.npz`、`board_crosstalk_validity_mask.npz`、`scheme_comparison.csv` |
| 历史 9 μm 追溯 | 1 | `09_comparison/` 和各对照表的历史列，最终 7 μm 数据库仅保留适用的 7 μm 结果 |

对照旧倾斜截面模型、早期弯曲输出与新数据库时，同时核对几何宽度定义、计算网格、参考端口和采用的光学功率口径。Phase 1–4 的自动化脚本作为历史方法证据保留，最终归档脚本只读取文件。

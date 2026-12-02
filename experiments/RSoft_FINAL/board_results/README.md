# 整板和五方案冻结工程结果

本目录保留 Phase 4 既有数据的原始字节，来源及 SHA-256 见 [source_manifest.json](source_manifest.json)。[verified_metrics.json](verified_metrics.json) 由归档程序独立按逐路数据、事件表和矩阵重算。

- `board_per_route_final.csv` 包含 1024 路两种模式口径的损耗分量、总损耗、压力范围和已覆盖串扰。
- `crossing_event_mapping.csv` 保存 2566 个有向事件的方向、位置、曲率、插损、串扰及证据状态。
- `board_direct_crosstalk_matrix.npz` 和 `board_crosstalk_validity_mask.npz` 共享 `route_ids`。浮点矩阵在线性功率域，第一轴为源线路，第二轴为受扰输出。
- `*_power` 仅填所有局部事件有值的线路对。`*_partial_power` 保存有值事件的小计。无值位置为 NaN。`*_valid`、`*_has_crossing` 和 `*_missing` 分别标记完整值、已知几何交叉和事件缺失。
- `*_same_phase_covered_scenario` 为同相路径场景。`adjacent_parallel_scenario` 为邻层平行直段场景，两者依赖各自覆盖和模型假设。
- `04_geometry_mapping/` 与 `06_scheme_comparison/` 分别保留五方案压缩几何、交叉事件及逐路光学预算。

相对全导模插损列依赖匹配直通参考。绝对六模功率及完整网络传输尚需额外数据。

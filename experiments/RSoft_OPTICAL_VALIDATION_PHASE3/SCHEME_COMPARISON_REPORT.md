# 冻结布线方案对照

| 方案 | 交叉数 | 最小角度 ° | 冻结记录 |
|---|---|---|---|
| G4 | 1283 | 5.154 | [几何证据](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/crossing_stats.json) |
| variable_radius | 1266 | 5.702 | [几何证据](https://github.com/lihaolun201003/1217-report-materials/blob/c32fa7c7eb32b208424721aaa2611d5937c2359f/experiments/variable_bend_radius_1024/crossing_stats.json) |
| G5 | 4136 | — | [几何证据](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G5_ANGLE45_NATIVE3D_20H_1024/best_partial_v5_cleanup/validation_0/validation.json) |
| G6 | 4578 | 45.109 | [几何证据](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/03_best_feasible/g6_validation_verdict.json) |
| G7 | 4353 | 45.006 | [几何证据](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/g7_validation_verdict.json) |

冻结路由 SHA-256 与实际可识别的原语半径见 09_scheme_comparison/frozen_geometry_evidence.csv。可变半径方案需按真实半径验证弯曲和升降损耗。G6 和 G7 的几何角约束与通过光学误差验证的结论分开报告。

不同交叉数和最小角度会影响不同的损耗与串扰项。目前五个方案缺覆盖真实几何的统一光学模型，累计串扰、1266 方案的可测改变量和 45° 硬约束的通道净收益均无法可靠排序。

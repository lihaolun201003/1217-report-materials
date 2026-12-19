# 1217 汇报研究材料

## RSoft 2026 光学仿真与串扰研究 · 12 月 19 日暂停版

完成 1,091 次原生求解。11 张板的有向矩阵、结果表和 v4 数据库已归档。整板绝对串扰尚未通过验证。

[研究报告](experiments/RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024/FINAL_REPORT.md) · [结果与数据](experiments/RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024/) · [暂停记录](experiments/RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024/LIVE_STATUS.md)

## 弯中升降实验 · 从 8204 次原板直接求解

1024 路保持零同层交叉。单独输入原板，升降次数从 **8204 降到 2177**。A 组固定重排后的布局，直段升降得到 2188 次，加入 11 处弯中升降后达到目标。第 637 路在转过 63.5° 的同时上升 450 μm。

[研究报告与图解](experiments/INCLINED_TURNS_1024/direct_8204/) · [四组对照](experiments/INCLINED_TURNS_1024/direct_8204/results.csv) · [11 处改动](experiments/INCLINED_TURNS_1024/direct_8204/bends.csv) · [完整复现包](experiments/INCLINED_TURNS_1024/Direct-8204-to-2177.zip)

## 1024 路三维光波导零交叉布线

在固定 2048 个端口和 20 个高度下，1024 路全通，**0 次同层交叉，1778 次升降**。相比上一版零交叉布局，升降减少 40.6%。第 741 路在转弯时连续下降 40.75 μm。1778 次已在冻结候选库内证优，连续几何的通用下界为 1618 次。

[研究总结与第 741 路图解](experiments/ZERO_CROSSING_1024/) · [阶段比较](experiments/ZERO_CROSSING_1024/study_summary.csv) · [离线线路检查器](experiments/ZERO_CROSSING_1024/result/view.html) · [复验说明](experiments/ZERO_CROSSING_1024/METHOD.md)

## RSoft 交叉角度专项研究

[结题报告](experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/FINAL_REPORT.md) · [候选光学数据库](experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/10_optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/) · [五方案复算](experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/11_board_evaluation/) · [科研图件](experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/figures/) · [原生档案](experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/evidence/)

## 1024 通道三维光波导光学仿真

[RSoft 最终归档](experiments/RSoft_FINAL/)汇总 Phase 1–4 的局部原生求解、1024 通道整板工程预算和五方案对照。最终数据库版本为 `RSoft_7um_1310nm_OpticalDB_v1.0`。

- [科研综合报告](experiments/RSoft_FINAL/RSOFT_FINAL_REPORT.md) · [PDF](experiments/RSoft_FINAL/RSOFT_FINAL_REPORT.pdf) · [Word](experiments/RSoft_FINAL/RSOFT_FINAL_REPORT.docx)
- [执行摘要](experiments/RSoft_FINAL/EXECUTIVE_SUMMARY.md) · [最终结果表](experiments/RSoft_FINAL/FINAL_RESULTS_TABLE.md) · [科研图件](experiments/RSoft_FINAL/figures/)
- [数据库接入指南](experiments/RSoft_FINAL/OPTICAL_DATABASE_GUIDE.md) · [原始证据与归档](experiments/RSoft_FINAL/evidence/)

大型原始光场保留于本地历史归档。仓库中的[历史文件与哈希索引](experiments/RSoft_FINAL/archive/)记录原始文件位置及恢复方法。

## 其他研究

- [实验索引](experiments/INDEX.md)
- [512 通道真实拓扑迁移](REAL512_TOPOLOGY_MIGRATION_20H_R15/)

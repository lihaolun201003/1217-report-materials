# RSoft Phase 4 科研汇总

冻结 1310 nm、7×7 μm 阶跃芯区、折射率 1.5065/1.5000、R15、层距 50 μm、传播 0.05 dB/cm 和 RSoft 2020.03 CPU。
Phase 3 来源为 bf64cb69f541ba3f602c322b0c00fcf11c4bca04。

| 项目 | 证据与状态 |
|---|---|
| 传播、模式、平面弧辐射 | 冻结 Phase 1 至 3 的参数、模式及数值包络 |
| 曲率接头与完整双圆弧升降 | 冻结 10 组高度；整板仅累加完整升降 |
| 平行及层间耦合 | 复用冻结系数，并以实测几何重叠长度构建直段场景 |
| FullWAVE 功率 | 既有复场重处理，绝对六模校准仍有残差 |
| 插损和串扰 | 21 角度及 P3/P4 方向证据，按 A 至 E 标记 |
| 实际几何 | 2566 个有向事件、解析局部曲率、沿程位置及数据来源 |
| 整板 | 1024 路工程预算和带掩码的直接串扰矩阵 |
| 布线方案 | 五方案统一工程损耗情景，串扰按覆盖范围解释 |

[冻结数据审计](00_baseline_audit/source_audit.json) · [归一化](POWER_NORMALIZATION_REPORT.md) ·
[交叉数据库](FINAL_CROSSING_DATABASE_REPORT.md) · [整板](BOARD_OPTICAL_PERFORMANCE.md) · [方案对照](SCHEME_COMPARISON_REPORT.md)

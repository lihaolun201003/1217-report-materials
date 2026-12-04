# RSoft Phase 5 光学证据与布线评价

本目录归档 7 × 7 μm、1310 nm 玻璃波导名义模型的 A–Q 研究。Q 使用真实路由输出分项损耗、覆盖掩码和条件敏感度。正式库为 `RSoft_7um_1310nm_OpticalDB_v2.0`。Phase 1–4、FINAL 和现有布线优化器沿用冻结版本。

- [研究摘要](EXECUTIVE_SUMMARY.md)和[完整报告](MASTER_RESEARCH_REPORT.md)
- [Q 方案比较](board_results/Q_BOARD_COMPARISON_REPORT.md)、[方案清册](board_results/Q_scheme_inventory.csv)和[分项统计](board_results/Q_board_summary.csv)
- [正式库](optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/README.md)、[查询接口](api/optical_model_v2.py)和[独立复跑](REPRODUCTION.md)
- [证据账本](OPTICAL_EVIDENCE_LEDGER.csv)、[实验状态](EXPERIMENT_STATUS.csv)和[原生归档索引](archive/README.md)
- [论文第四章证据](THESIS_CHAPTER4_EVIDENCE.md)、[当前限制](REMAINING_LIMITATIONS.md)和[阶段目录索引](STAGE_INDEX.md)

空字段对应尚无合格值或分母。D 级分辨线按源配置保留。某类结构经几何确认不存在时，该结构的适用事件数为 0。L 的近邻模型和 P 的输入扫描为独立工程情景。
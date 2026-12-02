# RSoft 光学仿真最终归档

本目录归档 1310 nm、7×7 μm 芯区条件下的既有仿真、1024 通道工程预算和五方案对照。冻结数据库版本为 `RSoft_7um_1310nm_OpticalDB_v1.0`。

| 入口 | 内容 |
|---|---|
| [综合报告](RSOFT_FINAL_REPORT.md) · [Word](RSOFT_FINAL_REPORT.docx) · [PDF](RSOFT_FINAL_REPORT.pdf) | 按 13 个研究章节叙述原理、数值证据和算法意义 |
| [执行摘要](EXECUTIVE_SUMMARY.md) | 导师速览 |
| [最终结果表](FINAL_RESULTS_TABLE.md) · [科研表格](tables/) | 论文和组会可复用数据 |
| [光学数据库](optical_database/) · [接入指南](OPTICAL_DATABASE_GUIDE.md) | 版本、字段、适用域、缺失值和用法 |
| [整板及五方案结果](board_results/) · [科研图件](figures/) | 逐路预算、事件映射、矩阵和掩码 |
| [证据索引](evidence/) · [历史归档](archive/) | 历史文件哈希、原生求解计数及缓存证据 |
| [局限](LIMITATIONS.md) · [复现](REPRODUCTION.md) · [一致性审计](reports/INDEPENDENT_DATA_AUDIT.md) | 使用边界和无求解器核对流程 |
| [清单](MANIFEST.json) · [SHA-256](SHA256SUMS.txt) | 交付文件完整性 |

整板工程预算与直接串扰覆盖独立读取。矩阵行是源线路、列是受扰输出。空值和掩码须随矩阵传递。

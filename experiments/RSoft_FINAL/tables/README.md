# 论文和汇报用科研表格

| 表格 | 冻结来源 |
|---|---|
| [升降附加损耗](s_bend_loss.csv) | [十高度最终表](../optical_database/s_bend_loss_final.csv) |
| [各角度方向串扰](directional_crossing_crosstalk.csv) | [交叉串扰数据库](../optical_database/crossing_crosstalk_final.csv) |
| [G4 损耗统计](g4_loss_statistics.csv)及[分项贡献](g4_loss_contributions.csv) | [逐路核算结果](../board_results/verified_metrics.json) |
| [五方案损耗及方向覆盖](scheme_tradeoff.csv) | [完整五方案对照](../board_results/scheme_comparison.csv) |

表格以 UTF-8 BOM 编码保存。空白串扰保留数据缺失含义。`resolution_db` 所列条件分辨线不得当作实值绘制。两种模式口径和压力范围的定义见[综合报告](../RSOFT_FINAL_REPORT.md)。

运行 [export_research_tables.py](../scripts/export_research_tables.py) 可按冻结表原精度重新生成。

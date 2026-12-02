# 复现与校验

最终归档以 Git 基线 `dc79a23e8e169a40a6bcdd56e8f8a370a1ce0e72`、本地 Phase 1–4 历史树及冻结路由设计为输入。[原始证据](evidence/)提供路径与求解计数。[历史校验](archive/)保存逐文件 SHA-256、大文件位置和压缩包恢复链。重新整理现有结果不需要安装 RSoft。

## 直接验证与使用

从仓库根目录运行。

```powershell
python -B -m unittest discover -s experiments/RSoft_FINAL/tests -v
python -B experiments/RSoft_FINAL/scripts/archive_board.py --check
python -B experiments/RSoft_FINAL/scripts/verify_final.py
```

接口和数据库单测使用 Python 标准库。矩阵核对与整体审计需要 NumPy，图件校验还需要 Pillow。总清单和数据库清单按原始字节复核。独立核算包含 1024 路四损耗分量、两种模式的整板统计、五方案及其压力区间、定向事件线性功率与矩阵掩码。

## 从已有历史证据重建

```powershell
python -B experiments/RSoft_FINAL/scripts/freeze_optical_database.py --phase1 "<Phase 1 原始目录>" --output "<独立输出目录>"
python -B experiments/RSoft_FINAL/scripts/archive_board.py
python -B experiments/RSoft_FINAL/scripts/generate_figures.py
python -B experiments/RSoft_FINAL/scripts/build_report.py
```

数据库和图件读取历史表格。生成图件需要 NumPy、pandas、Matplotlib 和支持简体中文的字体。现有图表输入和出处见 [figures/source_index.json](figures/source_index.json)。需要从原始场重新提取图输入时，可在完整原始目录可用的环境中运行 [extract_figure_inputs.py](scripts/extract_figure_inputs.py)。Word 生成需要 python-docx 与 Pillow，PDF 由 LibreOffice 排版导出。可用 Poppler 逐页渲染核对。

应在实验副本中运行写入命令。历史求解脚本只供追溯。现有数据及程序的版本定位见[历史版本索引](archive/historical_versions.json)。

# 第二章科研插图

用于《面向1024通道高密度光互连的三维光波导自动布线系统》第二章。包含图 2-2 和图 2-4 至图 2-17，共 15 张。

- [图件清单](figure_manifest.csv)记录图号、图题、数据依据、路线编号和脚本。
- [SVG](figures/svg/)、[PDF](figures/pdf/)和 [600 DPI PNG](figures/png/)的版芯宽度均为 150 mm。SVG 中的文字已转为矢量路径，单图 PDF 内嵌字体。
- [图片总览 PDF](preview/figure_overview.pdf)按图号顺序排列，[缩略图总览](preview/thumbnail_overview.png)可一次浏览全部图件。
- [几何验证结果](validation/geometry_checks.json)记录各图的数值残差和导出检查结果。[图件审查记录](validation/figure_review.md)记录逐图审查和定性机制核对。

## 复现

保留本目录在 `1217-report-materials` 仓库中的位置，进入本目录后运行。验证环境为 Python 3.10、Matplotlib 3.10.9。系统应已安装宋体（SimSun）和 Times New Roman。也可用 `THESIS_SONG_FONT` 和 `THESIS_TIMES_FONT` 指向对应字体文件。

```powershell
python -m pip install -r requirements.txt
python make_all_figures.py
```

单独生成一张图可运行 `python -m scripts.fig_2_08`，对应脚本编号见清单。重新生成总览和验证 JSON 时使用总入口。

## 数据依据

绘图优先核对本地 `OpticalWaveguideRouter2D` 项目中的 `fslw/config.py`、`fslw/ports.py`、`inputs.py`、`fanout1024/coldstart20/model20.py`、`fanout1024/patent_structures.py` 和 `d56/index.py`。五个原始数据文件由总入口按冻结哈希检查。本地的 `experiments/COLD_START_20_HEIGHT_1024/10_best_valid` 与同仓库可复现入口的原始数据已逐项对照。[冻结基线](../experiments/variable_bend_radius_1024/00_baseline_frozen/) · [可变半径实验规范](../experiments/variable_bend_radius_1024/SPEC.md)

图 2-8 使用 G4 chain-link-4 的完整路径 852、856、458。图 2-14 使用同一基线中经分类器核对的七条平面几何片段。各片段只作刚体对齐，保留圆弧和单元之间的直线。[构型索引](data/structure_examples.json)

本地校验命令读取上述项目数据，复核五个冻结载荷、2048 个端口坐标、20 高度模型、七类组合和四个 D56 示例。运行参数指向现有的本地项目目录。

```powershell
python audit_sources.py --router-root ../../OpticalWaveguideRouter2D
```

两个早期汇报仓库用于交叉核对研究背景和基线来源。1130 仓库的 20 高度最终路线与 1217 冻结路线的 Git blob ID 一致。[11.9 汇报调研](https://github.com/lihaolun201003/11.9-second-report-all-work) · [1130 冻结路线](https://github.com/lihaolun201003/1130-report-materials/tree/8c753955674958172792ae50ba9fdd66ea056739/experiments/COLD_START_20_HEIGHT_1024/10_best_valid)

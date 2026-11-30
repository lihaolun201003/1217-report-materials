# 真实 512 通道工程数据导入

两份 CAD 原件各提供 256 条完整路径。此实验保存原始连接、单实体路径、按来源分组的二维几何和端口坐标，供后续对照。本版本发布在 `1217-report-materials` 的独立实验分支。

## 复现

本目录附带来自 `1130-report-materials` 提交 `8c753955` 的 G7 模块子集，位于 `router_snapshot/`。文件逐字节复制，可直接复用原路由系统的 CSV 读表、有限几何解析和求交函数。以下命令在本目录运行，参考环境为 Windows、Python 3.10.11。[上游 G7 代码快照](https://github.com/lihaolun201003/1130-report-materials/tree/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/01_algorithm/code_snapshot)

```powershell
python -m pip install -r requirements.txt
python convert_dxf.py
python baseline.py
python draw_baseline.py
python validate_import.py
python manifest.py
python manifest.py --check
```

验证失败时脚本写入 `validation.json` 并以非零状态退出。清单记录两个原件、派生文件和随附 G7 模块的 SHA-256。

## 文件

| 内容 | 文件 |
| --- | --- |
| 原始工程图与逐实体归类 | `original/`、[实体映射](dxf_entity_mapping.csv)、[文件清查](extraction_evidence.json)、[解析报告](dxf_parsing_report.md) |
| 路由器连接 CSV | [第一层](real_256_layer1.csv)、[第二层](real_256_layer2.csv)、[合并](real_512_combined.csv) |
| 工程数据 | [端口](real_512_ports.csv)、[带来源的连接](real_512_connections.csv)、[完整路径](real_512_original_geometry.json)、[坐标变换](coordinate_transform.json) |
| 基线数据 | [汇总](baseline_metrics.json)、[逐路](baseline_per_route.csv)、[交叉与接触](baseline_contacts.csv)、[间距](baseline_spacing.csv)、[切向变化](baseline_tangent_jumps.csv) |
| 图件 | [原始第一层](plots/original_layer1.png)、[原始第二层](plots/original_layer2.png)、[叠加图](plots/layers_overlay_xy.png)、[端口分布](plots/port_distribution.png)、[连接图](plots/connection_graph.png)、`plots/redrawn_layer*_cad.dxf` |
| 复核与审查 | [独立验证](validation.json)、[仓库审查](repository_audit.md)、[待确认](unresolved_questions.md)、[汇总报告](report.md)、[文件清单](MANIFEST.json) |

三份路由器 CSV 使用旧连接表的同一表头。适配按 `connector:row:column` 关联显式端口表，XY 取 CAD 原点平移后的坐标，`z_mm` 留空。CAD 实体的有序起终点决定 `source` 和 `target`。`inward` 的几何约定为源端沿行进切线、目标端沿反向切线。设备输入/输出语义由工程端口表确认。

工程几何 JSON 中 `vertices_xyseb` 是 CAD 原始顶点及其起宽、终宽、bulge，`primitives` 是工程坐标下的可读有限直线和有符号圆弧。数据文件的 `source_layer` 指导师所述原方案的文件层，`cad_layer` 是 DXF 图层，`cad_z_mm` 是制图平面。跨文件叠加采用两个左下角对齐的暂定坐标系，实际装配基准待确认。

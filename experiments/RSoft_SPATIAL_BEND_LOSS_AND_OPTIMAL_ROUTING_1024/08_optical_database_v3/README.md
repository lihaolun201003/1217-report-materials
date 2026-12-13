# RSoft_7um_1310nm_OpticalDB_v3.0

本版按已经登记的完整部件查询孤立附加损耗。查询范围包括 173 个真实空间组合件、10 个普通双圆弧升降和 13,414 个连续平面弧组，共 13,597 项。另有 5 个历史有交叉板各 1024 条路线的有向交叉计价。`v1.0`、`v2.0` 均保持在原历史目录。各类型数量、数值范围和证据分级见[适用域表](domain.csv)。

## 独立使用

将 [版本目录](RSoft_7um_1310nm_OpticalDB_v3.0/) 中的 `optical_model.py`、`library.csv`、`frozen_crossings.csv` 和 `release.json` 放在同一位置。运行时只需 Python 3.10 或更高版本的标准库。以下命令在版本目录执行。

```powershell
python -I -S optical_model.py --verify
python -I -S optical_model.py ../examples.jsonl
```

[示例请求](examples.jsonl)含 2177 方案的第 637 路与 1778 方案的第 741 路。每行一个 JSON 对象，输出顺序与输入相同，含实际行号及发布标识。未指定文件时读取标准输入。执行前自动核对发布文件，若有任一请求无可用数值，保留逐行回答，进程退出码为 2。发布文件损坏会在查询前中止。参见[输出样例](example_outputs.json)与[独立安装检查](standalone_check.json)。以下示例从 Python 调用，调用方先将版本目录加入模块搜索路径。

```python
import optical_model as db

release = db.verify_release()
q = db.spatial_loss('9d53944a25b629bbaaf6', scope='fund', wavelength_nm=1310)
if q['value_db'] is None:
    raise ValueError(q['reason'])
print(release, q['status'], q['value_db'], q['lower_db'], q['upper_db'])
assert db.spatial_loss('9d53944a25b629bbaaf6', wavelength_nm=1550)['value_db'] is None
```

`scope='fund'` 计接收基模，`scope='guided'` 计本研究识别的基模与两个一阶奇模的线性功率之和。两种口径都从同一基模激励出发，不能把两个 dB 数相加。截面按 7 μm × 7 μm 均匀方芯、芯包层 1.5065 与 1.5000、标量、平行移动标架，使用 1310 nm。可传入边界参数进行校验。未传的参数按 `PARAMETERS` 规定值。其他波长、偏振、材料、扭转及截面属域外。[压力情景求解](../12_robustness/README.md)另行记录。

| 函数及 JSON 操作 | 传入几何 | 返回项的物理范围 |
|---|---|---|
| `spatial_loss`，`spatial` | `part_or_id` 为完整原生部件字典或已登记标识 | `skew_turn`、`through_ramp`、`long_ramp` 整段。包括内部升降、圆弧及接头的作用 |
| `vertical_loss`，`vertical` | `height_um`，`radius_mm=15` | 绝对高度 50 至 450 μm、间隔 50 μm，另有 700 μm。只含完整普通双圆弧 |
| `planar_loss`，`planar` | `sequence_mm`，一列 [正弧长 mm, 带符号曲率 mm⁻¹] | 纯平面连续弧组，遇到直段或组合件停止。相同曲率相接的弧先合并 |
| `lookup` | `i` 为已知目录标识 | 供已做几何校验的程序批量读取 |
| `frozen_crossing_loss`，`frozen_crossings` | `board`、`route_id` 和可选的 `route_hash` | 几何及周围通道均固定的原有交叉板。改路后不能沿用 |
| `propagation_loss`，`propagation` | `length_mm`，默认 `alpha_db_per_cm=0.05` | 名义直线衰减系数乘完整三维弧长，单位 dB |
| `crosstalk` | 独立查询 | 只返回未确定状态。各假设下的部分矩阵见[串扰说明](../10_crosstalk_validation/README.md) |

完整空间部件按递归排序键、紧凑 JSON 的 SHA-256 匹配。短标识为前 20 位十六进制数，传入字典时再核对完整摘要。原生文件中的坐标、类型、方向、内部基元和其他字段均参与摘要，改动数值的 JSON 表示也可能拒绝匹配。程序不会根据端点或净高度猜测等价结构。平面弧组在[标架条件](../02_native_rsoft_models/README.md)下按首弧符号统一镜像，保留后续各弧相对弯向。索引化精度为弧长小数点后 9 位 mm 和曲率小数点后 12 位 mm⁻¹。普通升降按原半径 15 mm 的数值容差 $10^{-8}$ mm 与整 μm 高度容差 $10^{-5}$ μm 读取。

## 数据来源与失效条件

- 空间组合件以冻结时可用的最细 BeamPROP 主网格、实际长度处的直导归一结果为中心。局部去嵌后还要另计三维全长对应的名义传播损耗。不要把内部基元或单独的接头损耗再加一次。
- 普通升降以笛卡尔 BeamPROP 的双圆弧整体结果为中心，与历史 v1、标架、细化和复场重投影对照。
- 13,157 个平面弧组使用独立标量复场 F 档并保留抽样原生校验。另 257 个候选库专用弧组缺 F 读数。利用同族已测 M、F 差值的最大绝对值（基模 0.005981 dB，三导模 0.001632 dB）及两套谱元值扩大 M 档压力范围，按上端计费，标为 `scalar_M_guarded`。另有[排除对照](../11_loss_aware_milp/exclusion_results.csv)移除对应的 276 条路径。交叉沿冻结板的有向事件逐次计价，涉及角度插值和弯曲邻域的工程近似。参见[交叉实验](../03_real_geometry_simulations/planar_crossing/README.md)。
- `value_db` 为预算中心，`lower_db`、`upper_db` 为局部数值压力区间。证据等级见[数值规则](../05_numerical_convergence/README.md)。低于计量分辨能力的正值保留并注明状态。实测有符号中心值若非正，保留带符号读数并以正的压力上端计价。对未登记几何、缺失依据和不支持的工况返回 `out_of_domain` 与空值。冻结板确无交叉时，交叉项有明确的零事件证据。
- [拟合验证](../07_loss_model_fitting/README.md)评估新形状的预测风险。响应模型不覆盖目录中的观测值，也不为任意未登记几何提供外推价。该接口不能代替整路连续相干传播或实际器件测量。

[发布程序](../scripts/build_db.py)要求每个名义成本可追溯到已有记录或上述有依据的上端规则。[接口检查](../scripts/database_test.py)独立重读 31 个板文件，用原始字典、标识和两种功率定义交叉查询，同时测试 1 nm 端点修改、错误输入、损坏副本和不依赖第三方库的命令行执行。发布标识由代码和两张数据表的 SHA-256 映射确定，来源文件只需在完整实验中核对。


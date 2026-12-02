# 光学性能数据库接入指南

数据库版本为 `RSoft_7um_1310nm_OpticalDB_v1.0`。[表结构](optical_database/database_schema.md)列出每个表的主键、来源和状态。Python 接口只读本目录的 CSV 与 JSON，运行时使用标准库。

## 查询局部结构

在仓库根目录设置模块路径。

```powershell
$env:PYTHONPATH = (Resolve-Path experiments/RSoft_FINAL/api).Path
```

```python
from optical_model import (
    propagation_loss, planar_bend_loss, s_bend_loss,
    crossing_loss, crossing_crosstalk, parallel_coupling,
)

propagation = propagation_loss(150.0)
planar = planar_bend_loss(15.0, 90.0)
elevation = s_bend_loss(50, "fund")
insertion = crossing_loss(45, "guided", "line_line")
directional = crossing_crosstalk(90, "P3", "fund")
parallel = parallel_coupling(50.0, 13.5)
```

长度和半径输入为 mm，升降和中心距为 μm，角度为度。`mode_scope` 用 `fund` 或 `guided`。`guided` 在 BeamPROP 对应同偏振标量导模，在 FullWAVE 插损对应六模匹配相对情景。平行耦合返回相位匹配的线性功率分数。曲线 `geometry_type` 可用 `line_arc` 或 `arc_arc`，角度查询会标明工程代理。

查询返回 `value`、`unit`、`source`、`confidence`、`record_type`、`validity`、`interpolated`、`engineering_proxy`、`numerical_uncertainty` 和 `out_of_range`。90° 示例的基模 P3 `value` 为 `None`，条件分辨线单独返回。超域或不具备证据的结果亦返回明确状态。布线算法可据状态拒绝候选、记录覆盖缺口或合并压力场景。处理 `None` 时保持未知，不补零。

## 逐路与整板

逐路入口接收总中心线长度、平面弧、完整升降和交叉。空列表明确表示该类结构不存在。此处 150 mm 已包含平面圆弧与完整升降结构的中心线实长。使用完整升降附加损耗之后，勿再次输入升降内部接头或升降弧的损耗。

```python
from optical_model import evaluate_route

route = {
    "length_mm": 150.0,
    "planar_bends": [{"radius_mm": 15.0, "angle_deg": 30.0}],
    "s_bends": [{"height_um": 50, "radius_mm": 15.0}],
    "crossings": [{"angle_deg": 45, "structure": "line_line"}],
}
fund = evaluate_route(route, "fund")
```

整板可直接读归档中的压缩几何和事件表。事件表含入射线路、受扰线路、方向、两侧沿程位置以及局部曲率。保留方案名称用于限定实际曲率替换的适用域。整板级事件表与分别附在单路上的交叉列表择一输入。

```python
import csv
import json
from pathlib import Path
from optical_model import evaluate_board

geometry = Path("experiments/RSoft_FINAL/board_results/04_geometry_mapping")
routes = json.loads((geometry / "G4_geometry.json").read_text(encoding="utf-8"))["routes"]
with (geometry / "G4_events.csv").open(encoding="utf-8-sig", newline="") as stream:
    result = evaluate_board({"routes": routes, "crossings": list(csv.DictReader(stream)), "scheme": "G4"})
fund = result["fund"]
```

整板输出按 `fund` 和 `guided` 提供逐路预算、汇总、压力区间和稀疏有向线路对。线路对保留完整与部分功率、交叉与有效性信息。空功率表示缺少合格数据，未列出的线路对不在模型覆盖域内。串扰的路径衰减和多次路径汇总在线性功率域进行。保持 P3 与 P4 的独立性，保持候选值与数值分辨线的独立性。已发布的密集矩阵和掩码见[整板目录](board_results/)。

后续评价可把传播、平面弧、升降、插损与有向串扰作为不同目标分量。跨方案比较建议保留候选及代理比例，并将压力区间与覆盖率随工程代价一并输出。

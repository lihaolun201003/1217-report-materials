# RSoft_7um_1310nm_OpticalDB_v2.0

数据库用于 1310 nm、7 µm × 7 µm 阶跃型玻璃芯区，名义折射率为 1.5065 / 1.5000。
`database.json` 包含正式记录、来源文件 SHA-256 和源记录位置。历史 FINAL 归档继续提供
原有模式、材料和诊断数据。Phase 5 未完成验收的候选、未分辨项和工程代理保存在各阶段的
报告和结果表中。

| 记录集合 | 经确认的记录数量 | 适用域 |
|---|---:|---|
| 标量直线交叉额外插损 | 18 | 同高度、真法向 7 µm 芯、两支线都直、孤立、固定偏振下基模正向激励、对应等长直线对照 |
| R15 升降额外插损 | 20 | 10 个绝对高度，各含基模和同偏振三空间模观测量。要求相切、等半径、反向双圆弧和局部镜面对称 |
| 历史 P3 接收端标量投影 | 10 | v1.0 已归档的 P1 发射至 P3 接收局部标量量，对应入射和接收方向 |
| 名义传播系数 | 1 | `0.05 dB/cm` 乘完整三维中心线长度，材料实测不确定度为 null |

H 交叉表继承 12 条 A 记录，新增 7.5°、12.5° 和 25° 各两条 A 记录。基模口径
采用出射 M0 投影；同偏振三模口径采用出射 M0、M1、M2 的功率和。两者都以 M0 入射
和匹配直线参考为基准。适用域内按离散角度查询，仅允许 1e−6° 的数值表示误差。
5.7021484596541° 的离网格样本保留在 H 的验证表。模拟几何为直线–直线，配套实际
锚点为直线–圆弧。该样本用于离网格检验，正式节点集合沿用 H 已验收清单。

数值变化范围仅表征各来源开展的离散控制；历史范围和敏感度字段分别保留。新增六条
的敏感度为各已测试因子变化量的和，`observed_interval_db` 是按该量展开的区间。
三维升降 350、450、700 µm 的继承记录保留邻近控制验收状态。材料制造误差、
实际路线模型偏差及跨求解器绝对功率不确定度仍为空。完整路线和网络依赖 M、N、O
中定义的结构所有权、模态闭合和功率归一化。

## 调用

Python 3.10+ 使用 `api/optical_model_v2.py`。接口返回值、证据等级、状态、来源、
数值不确定度和局部适用域。`fund` 表示 M0→M0，`guided` 表示 M0→同偏振三空间模。

```python
from optical_model_v2 import crossing_loss, propagation_loss

propagation = propagation_loss(128.4)
crossing = crossing_loss(
    12.5, "fund", same_z=True, kappa_a_mm_inv=0, kappa_b_mm_inv=0,
    true_normal_core=True, isolated=True,
)
```

`lift_loss` 查询完整升降结构。 `planar_single_arc_loss`、`planar_composite_arc_loss`
和 `proximity_coupling` 保存缺失原因与对应证据位置。 `crossing_crosstalk` 默认查询
定向绝对功率；可显式选择 `observable="historical_p3_scalar"` 查看冻结的局部投影记录。
`route_subtotal` 需要每个结构的独占三维站位区间，并按一个发射／接收口径汇总。
一个 joint owner 分配同一相互作用区间。已覆盖局部小计、名义传播、工程传播场景和
完整损耗的缺失状态分别输出。`inventory_complete=True` 表示调用方已列全适用结构
事件，分母只针对该列表。

## 复核

从仓库根目录运行以下命令。生成器复核源文件、配对原始线性功率和发布等级。
`--verify-native` 额外核对本机已有的 H 工程、监视输出和结果摘要哈希。任一输入
校验失败都会中止。复核命令仅使用已有仿真数据。

```text
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/scripts/build_optical_db_v2.py
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/scripts/build_optical_db_v2.py --check
python -B experiments/RSoft_OPTICAL_VALIDATION_PHASE5/scripts/build_optical_db_v2.py --check --verify-native
python -B -m unittest discover -s experiments/RSoft_OPTICAL_VALIDATION_PHASE5/tests -p test_optical_model_v2.py
```


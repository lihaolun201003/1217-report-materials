# RSoft 7 µm / 1310 nm 光学参数库 v2.0 候选版

此版本位于交叉角度专项。历史 [v1.0 冻结库](../../../RSoft_FINAL/optical_database/) 与 [Phase 5 离散记录版](../../../RSoft_OPTICAL_VALIDATION_PHASE5/optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/) 仍按原路径和原版本使用。候选库使用哈希引用共同物理参数和历史原生记录。

| 量 | 本库来源与使用限制 |
|---|---|
| 传播 | v1.0 的 0.05 dB/cm 名义系数乘完整三维中心线长度。材料不确定度空缺。 |
| 平面弯曲辐射 | v1.0 解析弧半径、弧长及数值包络。板级原情景纳入上包络。 |
| 局部模式失配 | v1.0 原始接缝记录。完整升降已经包含局部投影效应，装配预算只使用完整结构增量。 |
| 完整升降 | v1.0 的 R15 相切反向双圆弧与对应高度匹配参考。保留两种原有读数。 |
| 同层直线交叉附加损耗 | P6 原始节点拟合的候选解。BeamPROP 和 FullWAVE 各有独立适用域与控制敏感度。 |
| 方向串扰 | P6/P1/P2 和历史局部 P3、P4 观测，候选数值与条件分辨线分列。板级绝对转移未知。 |
| 层间耦合 | v1.0 保留相位匹配情景与有限窗口记录。完整网络上下游耦合证据仍缺。 |
| 真实曲率交叉 | v1.0 配对对照和 Phase 5 诊断。历史 G4 事件 581 的单向观测只在 ID、源端、接收端、角度及两侧曲率同时匹配时可查询。 |

[库清单](database.json) 给出历史参数的 SHA256 和相关 P6 文件路径。5°–90° 目标范围内依角度、几何、求解器和读数口径检查适用域。0° 对应无独立交叉。0°–5° 原生观测见 [P2](../../02_beamprop_angle_sweep/)。

## Python 接口

将本目录加入 `sys.path`，Python 3.10 或更新版本。

```python
from optical_model import crossing_loss, crossing_crosstalk, evaluate_route, evaluate_board

fund = crossing_loss(52.0, "fund", {"structure": "line_line", "solver": "FullWAVE"})
guided3 = crossing_loss(15.0, "guided_3mode_bpm", "line_line")
guided6 = crossing_loss(60.0, "guided_6mode_fullwave", "line_line")
p3 = crossing_crosstalk(10.0, "P3", "guided_3mode_bpm")
route = evaluate_route({
    "length_mm": 150.0, "planar": {"15": 12.0},
    "elevation": [[100, 15], [100, 15]], "crossings": [],
})
board = evaluate_board({"routes": [{"route_id": "1", "length_mm": 150.0,
                                  "planar": {}, "elevation": []}], "crossings": []})
```

- `fund` 为基模。使用 `guided_3mode_bpm` 或 `guided_6mode_fullwave` 明确全导模口径。求解器重叠角可通过事件映射的 `solver` 指定。字符串 `line_line` 声明同层、真法向、孤立直线交叉假设。布线事件输入显式 `isolated: true` 才进入相同几何工程预算。
- 返回值含 `value`、`source`、`model_type`、`valid_range_deg`、`numerical_sensitivity_db` 和 `status`。空值表示未知或不适用。方向表的局部投影在 `observations`，绝对串扰数值保留空。
- 路线使用毫米制 `length_mm` 和 `planar`（半径 → 总平面弧长）。`elevation` 的每项是 `[height_um, radius_mm]`。输入明确空列表或空映射表示几何中无此分项。同一板的交叉从整板清单或逐路清单提供。
- 相对附加插损逐事件叠加属于独立局部工程预算。端面、相位、多次跨路转移、未覆盖的邻层和交叉相互作用缺少绝对模型。全导模两种观测口径和未经校准的绝对功率分别处理。

完整曲率覆盖、求解器绝对功率闭合及方向串扰标定仍限制库的冻结。五板开销与条件比较见 [整板复算](../../11_board_evaluation/)。

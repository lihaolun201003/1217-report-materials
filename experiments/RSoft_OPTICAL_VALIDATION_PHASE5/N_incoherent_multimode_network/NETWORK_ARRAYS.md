# N 数组字段与使用约定

使用 `numpy.load(path, allow_pickle=False)`。布局键为 `<layout>__<field>`。所有索引为布局内零起点。CSV 源行号从首行表头的 1 开始计数。

| 字段 | 口径 |
| --- | --- |
| `route_id, route_length_mm, route_station_offsets, station_mm` | 路号、真实全长，以及对站位数组作半开切片的偏移。沿路站位严格递增，正向和反向共享同一套几何 |
| `terminal_input_station_by_route_direction, terminal_output_station_by_route_direction` | 两列的顺序为 +1、−1。输入取向内端口，输出取相应的离开端口 |
| `terminal_port_count_by_basis` | 固定偏振标量 3 个模式或待校准矢量 6 个模式，乘以路线数和两个方向。端口索引规则为 `(route_row * 2 + direction_index) * mode_count + mode_index` |
| `edge_route_id, edge_lo, edge_hi, edge_length_mm` | 相邻几何站位和每条边的三维长度。正向为低→高，反向为高→低 |
| `edge_nominal_factor` | 整个几何长度支撑上的名义传播分量，包含未解决窗口内的那部分长度。每次走过一条边最多使用一次 |
| `edge_declared_scalar_model, edge_conditional_scalar_power` | 仅在具有 L 筛查分母且处于已知活动窗口外的直段，才报告条件标量模型功率。其余为 NaN |
| `edge_window_depth, edge_primitive_is_line` | 每道活动几何窗口的覆盖计数与直线几何分量 |
| `event_id, event_kind, event_angle_deg` | A 交叉、L 近邻、M 局部拥有者的带命名空间 ID 和类型。J 已复核交叉采用其有符号原生角度，其余 A 采用冻结锐角，L 另沿用源表符号 |
| `event_source_csv_line, event_link, event_J_orientation_b_aligned` | A 事件源自 REAL_GEOMETRY_REQUIREMENTS.csv，L 事件源自 board_proximity_events.csv，M 事件源自 route_component_intervals.csv。L 别名 link 指向布局内 A 索引，归并的 A link 指向 L 的源行号。±1 为 J 的支路正向与主路对齐关系，0 表示未提供 |
| `event_active_geometric_support, event_complete_directional_operator` | 是否计入几何窗口，及是否具备完整方向功率列。后者全部 False。K 诊断或被归并的 L 源行未另作活动拥有者 |
| `side_event, side_route, side_primitive, side_other` | 事件索引、路线、primitive 和对侧行索引。单侧事件的对侧为 −1 |
| `side_lo, side_hi, side_center, side_tangent_plus_at_center` | 相关路线的低站位、高站位、中心站位索引及递增站位单位切向。正向从低进高出，反向从高进低出。双端口同侧反射需另有独立系数 |
| `side_M_csv_line, side_M_grade` | M 中匹配的本地实体参考行及上游证据等级。−1 表示没有 M 匹配行 |
| `side_overlap_group, overlap_group_side_count` | 每路重叠窗口组的索引和规模。−1 表示非活动窗口。组内仍保留原始资料与站位，装配绝对算子时需验证联合拥有关系 |
| `exact_coo, exact_linear_power` | 完整终端矩阵以布局、基底、转移次数、输出、输入的五元组标识。转移次数索引为 0 次、1 次、≥2 次、合计。当前没有任何有效数值，默认 NaN |
| `exact_terminal_default_valid, exact_terminal_valid_coordinates` | 掩码独立保存在 `network_validity_mask.npz`。稀疏坐标缺省为 False |

# 7 μm 方芯、1310 nm 三维光波导证据库 v4.0

本次公开快照已冻结。[下载公开数据库](OpticalDB_v4.sqlite.gz) 后解压，校验 public_uncompressed_sha256。数据库为 SQLite 3。每次生成后执行完整性、版图数量、通道对总数、优先对和冻结键检查。当前时间戳、行数与文件指纹见 [release.json](release.json)。证据表名、源文件、适用范围、单位相关字段及 SHA-256 见 [evidence.csv](evidence.csv)。[pending_sources.csv](pending_sources.csv) 列出尚未生成的分表。原生场、完整工程、模式与日志按文件路径或作业键回到项目根目录和历史档案。光场文件和矩阵不再复制进 SQLite。

## 读取规则

- 线路编号从 1 开始。矩阵中源为行，受扰端为列。读取实际矩阵还须按文件元数据核对坐标约定和掩码，内部数组从 0 开始。双向路径、反向接收端口、入口与出口均分别定义。
- 功率比取 10 log₁₀。正的附加损耗表示比匹配参考多损失。串扰指标按接收导模功率对输入导模功率求比。空白只用于判断可分辨性。原始读数、理论或工程推算与准入值分列。
- SQL NULL、矩阵 NaN 和无效掩码均应保留。读到未分辨时先查背景、网格和控制，禁止把缺测计为零。不同传输路径在未知相位下不能直接相加复幅。非相干累计在同一功率分母下在线性域求和。
- 基模和三导模的工程预算按结构 id、几何、方向和模态口径检索。高阶模与六矢量导模的定义取决于波长和截面。二维标量模型中的三个模式不能直接对应为三个全矢量解。
- component_budget 只选择经验证允许替换的 2026 结果，其余保留旧预算并显示状态。legacy_component 中的工程外推仍是外推。对未认证形态不得把预算值读成测量值。整板各版图须另查 board_metrics 与 coverage。
- 监测角、局部双芯、整路传播和整板压力采用不同的实验边界。压力没有给出严格上界。directional_admitted 仅容纳已独立审定的绝对方向串扰。空表说明目前证据不足。
- SQLite 的 evidence 和 CSV 索引保留源表来源。数值列采用原始物理单位，其他列保留原始字符串。旧表中 True/False 为文本，布尔值不要直接按字符串是否非空来判断。跨时间比对优先记录本次查询的 release.json 和证据 SHA。重建前关闭占用数据库文件的外部读写窗口。

## 入口

|研究内容|数据表或视图|适用范围|
|---|---|---|
|平面弯|planar_loss、component_native、component_numerical|原始结构指纹与独立数值对照|
|普通升降|vertical_loss、vertical_reversal、vertical_coverage|同高度、同网格、同方向|
|空间弯|spatial_loss、loss_candidate、loss_trajectory|原始局部结构与网格轨迹|
|弯中升降|inclined_turn_loss、equal_pose、installed_arms|同端位姿对照和实际可行性分别查验|
|交叉损耗|crossing_320、crossing_replay、directional_relative、real_single|按角度、激励、采样面和版本区分|
|方向串扰|directional、directional_planes、directional_admitted、reciprocity|接收导模和背景，分别保留四端口|
|层间耦合|vector_section、parallel_native、scalar_sweep、spacing_scenario|截面、传播和理论情景相互独立|
|模式转换|route_modal_input、modal_operators、power_segments、site_corrections|前后程复幅、转移和窗口功率|
|真实结构及整板|target_pairs、whole_route、board_metrics、stress_all、matrix_files|原生局部、连续单路与模型分开|
|误差与适用范围|grid_gate、power_standard、vector_checks、version_checks、dielectric|每个指标的直接控制和证据等级|

## 查询

```sql
SELECT section, section_zh, count(*) AS n_tables, sum(rows) AS n_records
FROM evidence GROUP BY section, section_zh ORDER BY section;

SELECT id, mode, engineering_db, selection, new_status, decision
FROM component_budget WHERE id IN ('V450','128d3afc96369b0500a8','6ea50494bf4209ca7a7e');

SELECT angle, grid, source, port, raw_guided_db, blank_guided_db, min_margin,
       spread_raw_guided_db, all_planes_xt_pass, absolute
FROM directional WHERE series='far' AND role='branch' ORDER BY angle, grid, source, port;

SELECT board, ordered_off_diagonal, native_absolute_valid, full_board_valid
FROM coverage ORDER BY board;
```

生成脚本在上一级 [compile_v4.py](../compile_v4.py)。调度器按已提交源表变化生成新快照。若某张可选源表尚未发布，先查 evidence 和待补列表。

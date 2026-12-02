# L 整板几何复核

## 输入与输出

正式主表覆盖 G4、variable_radius、G5、G6、G7、512_E4。512_best 与 E4 的原始 JSON 哈希相同。512_E1、E2、E3 独立保存为迁移过程的对照。E0 的源 JSON 明示缺少物理高度，无法构造三维中心线。输入采用 A 阶段 REAL_GEOMETRY_REQUIREMENTS.csv 的直线、圆弧、双圆弧升降三类原始图元行，包含完整参数、路号、段号和弧长。G4、variable_radius、512_E1–4 的每一根图元均与仓库内 routes_l3d.json 的图元字典和物理高度做相等性核对。G5–7 通过 A 归档重建，历史路由文件 SHA-256 记在 verification.json。

## 几何判据

保留来自不同路由且三维中心线距 ≤105 µm 的区间。选择 105 µm 可覆盖名义 100 µm 层差两侧的有限作用区间。此数值是几何搜索半径。每段圆弧用弓高 ≤1 µm 的折线建立 STRtree 平面索引，升降的平面投影依源定义为直线。粗筛半径增加两段各一份弓高容差，随后用两条曲线的物理高度范围作下界剪枝。一对图元可以有多个空间隔开的近邻区，因此总区间数可以超过通过粗筛的图元对数。

对于等高平面内的每根曲线，先以两根曲线的实际高度差将搜索管半径换算成平面半径。有限目标曲线的等距离边界由端圆、平行偏移直线或同心偏移圆弧组成。计算所有解析边界交点，按主路弧长排序后用区间中点判断接纳。目标路同法反向复核。真实最短距离从边端、端点垂足、曲线交点和公共法线中选取。平面结果记录双精度的解析名义值，数值检查容差见 verification.json。投影切触或重合归为同一类。路由顺序固定，小编号为 A。

升降曲线按源模型分为两个相切的竖直圆弧。精确求空间任一点到有限直线、圆弧、双圆弧的距离。利用单位弧长上的距离变化率绝对值 ≤1，自适应细分并包围阈值附近的端点，端点网格 ≤0.02 µm。对每对候选弧长窗，用对应有限弦段的最小距离减去两段弓高误差作为下界，用真实曲线上的点对作为上界，必要时继续二分；距离区间宽度 ≤0.05 µm。几何界限仅对应给定名义路由模型。板级跨层光学传输还需匹配独立的局部光学验证。

## 字段与分母

- event_id 由方案、两条路号及段号、同一图元对的连续区间序号生成。源路由与图元顺序用于可复跑的一致性。
- s_a/b_min/max_mm 是该有限图元对在各自路由上的邻域弧长范围；action_a/b_geom_mm 是范围长度。它们含进入对侧端点球形邻域的长度，不能直接作为平行耦合长度。
- overlap_parallel_mm 为平行直线正交投影至共同纵轴后的真实重叠长度。axis_aligned_core_gap_um 对平行方芯依据侧向和竖向分量分别扣除 7 µm，再计算非负分量欧氏距。其余局部形态的核心边距需要具体截面方位，留空。
- s_a/b_closest_mm 及 x/y/z_a/b_mm 给出最近点见证。center_distance_um 等于此点对的三维距离。升降最小值可能略小，详见 distance_lower_um 与 distance_upper_um。
- signed_angle_deg 为按布线传播方向构造的三维切向夹角，取 0 至 180°，0° 同向、180° 反向。projected_angle_deg 使用 XY 投影切向。kappa 字段对平面圆弧保留转向，对双圆弧保留竖直平面内升、降符号。
- 同层实际交叉保留在主表中供对照。每行对应图元对的连续近邻窗，端点附近的相邻图元可各有一行。不同分母的几何事件、光学系数、独立交叉点不可直接相加。
- simultaneous_neighbours.csv 在每条主路的弧长坐标上扫过邻近区间的所有端点，输出邻居集合稳定、同时有至少两条不同邻路的区间。邻路靠近同一主路不保证彼此也在搜索半径内；共享弧长是几何量。纳入全部几何类别，包括同层实际交叉对照。
- 每板 JSON 记录保守筛选前后计数、区间类别及最近点见证。verification.json 含源文件哈希、逐行见证校验、分层独立最优化、真实 G4 共轴区间。crossing_recall.json 比对上一轮解析交点的双路弧长。optical 结果与适用性见 L 主报告。

## 复跑

从仓库根目录在 PowerShell 运行以下命令。Python 及依赖版本记录于 verification.json。板 CSV 先写临时文件，完成后原子替换。每板 JSON 记录内容哈希供汇集时检查。

```powershell
$geom = 'experiments/RSoft_OPTICAL_VALIDATION_PHASE5/L_interlayer_proximity/geometry'
python -B "$geom/screen.py"
python -B "$geom/screen.py" --scheme 512_E1 --scheme 512_E2 --scheme 512_E3
python -B "$geom/assemble.py"
python -B "$geom/verify_geometry.py"
python -B "$geom/crossing_recall.py"
python -B "$geom/simultaneous.py"
```


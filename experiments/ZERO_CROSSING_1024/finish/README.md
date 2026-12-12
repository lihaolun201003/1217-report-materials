# 在已通过验证的布局上做空间曲线替换

使用 `solve.py` 从指定母版生成局部候选，精确选择一组互不冲突的替换，最后重新检查导出的整板。支持相邻水平段、非直角弯、半径可变的水平圆弧，以及母版既有的倾斜双圆弧。原始输入目录只读。

## 快速运行

在本目录运行。`--source` 接受输入目录或 `routes_spatial.json` 文件，旁边的 `validation.json` 需有 `experimental_geometry_pass=true` 及相符的 `board_sha256`。不指定输入时使用 `../support/ten_ideas_1024/corridor/narrow`。几何层沿用项目的 Python 环境、NumPy、Shapely 2 和前几次实验的源码。

```powershell
python -B solve.py --source ../runs/x1 --out x1 --verify
python -B optimality.py x1 --verify
python -B solve.py --source ../runs/epsilon --out trial
python -B solve.py --out narrow
python -B solve.py --out fine --grid 16 --deep
python -B test_selection.py
```

- `--grid` 默认为 8，控制长坡投影长度和起点位置的等分数。`--deep` 将圆弧半径和倾斜范围的搜索列表加密。`--maximum` 默认为 8，限制一个窗口内原有的常规升降次数。
- `--reuse` 复用输出目录的候选库，重新选择并写出结果。`--verify` 做只读复验，核对输入和候选摘要，重新计算每个候选的指标、冲突图、精确解、几何输出及整板检查。两者均使用已有候选库，无需重复给出网格参数。
- `optimality.py 结果目录 --verify` 只依赖 Python 标准库，独立核验各组升降次数的上界和达到该界的可行选择。候选几何及跨线路冲突由 `solve.py --verify` 核验。
- `test_selection.py` 对 40 张含区间重叠与跨线冲突的随机小图穷举所有子集，核对三个目标的精确最优值，并测试篡改上界时能否拒绝。

## 已保存的实例

[x1](x1/validation.json) 从 1817 次升降降到 1816 次。这个实例使用倾斜弯，局部最优性证书见 [upper.json](x1/upper.json)。本目录还保留 f2、s2、s2d 与 u3 的候选和结果。

## 搜索和证明边界

1. `catalogue.py` 在同一条直线或只含一次转向的连续部件范围内搜索。遇到已有 `skew_turn` 时保留原弯并结束当前窗口，不能跨越它合并。对于可变水平半径，按原弧真实半径和角度恢复切线交点。新的直段升降或倾斜转弯须保持边界位置、方向和高度，净高度变化不超过 0.45 mm，长度不增加。
2. 直段可尝试常规 R15 短 S、两段 R15 加中间斜直线的连续长坡，或在端点同高时直接连通。弯道可在水平弯前后放置一次短 S，也可在整弯或部分角度内同步改变高度。每个候选须避开冻结输入中的全部其他路线。构造代码见 [长坡](../support/ten_ideas_1024/ramp/ramp.py) 与 [倾斜双弧](../support/elegant_3d_1024/spatial/skew.py)。
3. `select_moves.py` 建图，同一路线的区间共享任何原始部件即冲突。不同路线则检查新部件之间的真实空间间距。先按路线独立求加权区间调度的精确解。若该解中存在跨线冲突，拆成禁用其中一端和禁用另一端两种情形，递归取较好结果。目标按字典序依次最大化节省的升降次数、垂向行程（微米）和长度（逐项舍入至纳米）。
4. `upper.json` 为原部件分配非负整数。每个候选覆盖的部件整数之和必须至少达到该候选可省的升降次数。任何同路无重叠选择至多使用各部件一次，因此这些整数的总和给出上界。若出现跨线冲突，分别证明两个分支的上界。`optimality.py` 检查所有候选的覆盖不等式、分支完整性及选中方案达到的下界，独立于区间调度求解代码。
5. 精确性仅限 `catalogue.json` 中的候选及记录的互斥规则。没有证明连续几何最优，也没有涵盖先移动邻线才能出现的解。四组的 `certificate.json` 记录候选编号与目标。只对最终混合方案输出整板复验报告。
6. `check_finish.py` 逐一核对端口标识、固定端口位姿、G1 连续、板界、三维圆弧、坡道单调性和每条路线的改变量。连续间距检查复用弦距与弓高细分。同层水平线要求 0.08 mm，其他异路要求 0.05 mm。每对倾斜圆弧或一个连续长坡都按水平平台间的一次单调升降统计。`routes_finish.json` 在 `flat`、`transition`、`skew_turn` 之外支持 `long_ramp`。这是实验几何格式，原生 G3 与光损耗评估均未覆盖该扩展。

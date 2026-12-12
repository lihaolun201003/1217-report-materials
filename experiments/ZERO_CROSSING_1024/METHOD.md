# 1024 路整板求解与复验

## 目标和计数

固定原来的 1024 对端口、位置、接口高度、入射和出射方向、150 × 150 × 1 mm 板框。20 个平台高度从 −0.325 到 +0.625 mm，间距 50 μm。最小空间弯曲半径为 15 mm。同高水平段之间至少 80 μm，其他异路段按三维中心线距离至少 50 μm。曲线连接要求位置和单位切向连续。主目标是同层交叉为零，在此条件下最小化全板升降次数。

从一个平台到下一个平台的连续单调上升或下降计一次，最大净高度变化 0.45 mm。途中转向、竖向圆弧衔接斜直线均不额外计数。若中间恢复到水平平台并平走，再次升降另计一次。出发和返回接口都计入。连续斜坡使用可核验的真实曲线，中间斜段至少承担 50 μm 且不少于总高度变化的 25%。这些额外斜坡要求只限制生成器的候选范围，没有参与通用下界证明。

上一版仅接受单路垂向行程、升降次数和长度均不增加的替换。本轮允许个别线路为邻线让路。在总次数相同的解中，搜索会参考垂向行程和线长，证书只证明有限库内的最少升降次数。单路最大次数、转角、总长、损耗均没有最优性证明。

## 从端口关系到整板

1. [下界与构造](proof/README.md)利用端口在板边的交替次序、端口法向和曲率约束，证明全板最多 215 条线路全程同高。两端同高的其余每条至少两次，故下界是 1618。检查 32 × 4 种可能的满额组合，每一种都能单独放下这 215 条线。[同高构造](proof/direct.json)只含这些线。随后 [s1](runs/s1/validation.json) 已经把缺少的 809 路也接通，同时保留了 215 条同高线。
2. [构造起点](seed.cpp)以这些同高路径为障碍，尝试固定 215 条或只固定 208 条嵌套的同侧返回线。所有未固定线路重新布置。每轮优先以硬净距约束接通，必要时暂时移走少量挡路线，再逐条补回。只有 1024 路都接通才允许输出。
3. [高度搜索](search.cpp)按候选水平路径的弧长和 20 个平台高度做动态规划。允许继续平走，或在直段插入一对相切 R15 圆弧跨越最多九个间距。粗筛使用空间网格、弦段间距和弓高余量。每次更新同步增删障碍。启发式成本包括升降次数、垂向行程、长度和临时冲突价格。最终结论使用导出曲线重新计算。
4. [联动重排](chain.cpp)会整组撤销未能解决的临时冲突。 [两次升降搜索](duo.cpp)在每个可用中间高度扫描入口、出口和中间平台。[优先保留同高线路](pivot.cpp)在临时试探中保护已同高的线路，优先尝试把三次以上的路线压到两次。[投影目录](geometry.py)提供直线、公切线斜走、U 形返回、变半径以及同轴端口间的成对 S 弯。
5. [空间替换](finish/README.md)检查局部水平弯、倾斜双弧和长坡。[连续穿弯坡](merge/README.md)把两次同向升降之间的平台改为真实的带坡直线及倾斜圆弧。端点和切向保持，增加长度或累计转角的局部合并会被过滤。
6. [整路选择](master/README.md)每个端口对恰好选择一条完整路径。若两条候选存在真实净距冲突，不能同时选。选项来自多份整板，允许跨板组合。强求解模式还将同路备选与异路冲突合并为极大团，加入每团至多选一条的约束。整数规划提供可行选择，线性松弛的非负价格转成整数，按精确整数运算求下界。必要时完整分支。若下界等于可行选择的代价，得到这个库内的最优解。
7. [独立校验](master/check.py)不调用求解器。它根据存档重新展开几何、逐个核对冲突证据及互斥团，检查分支覆盖和整数下界，还会复算最终选择的全板连续净距。未列入证书的潜在冲突不会让下界虚高，最终可行性由整板检查保证。60 个随机小库用全枚举比对普通与强模式。有限库只能代表所列路径。允许新投影、移动升降位置或引入新的空间曲线后，下界需重算。

## 复核与再搜索

在仓库的 `experiments/ZERO_CROSSING_1024` 目录下运行。使用 Python 3.10 或更高版本，独立复验只依赖 NumPy 和 Shapely 2。此次复验使用 Python 3.10.11、NumPy 2.2.6 和 Shapely 2.1.2。重新求解整路选择另使用 SciPy 1.15.3。重绘第 741 路需 Matplotlib 和可用的中文字体。

建议克隆整个仓库。若使用稀疏检出，保留本目录及以下输入目录。

- [冻结端口表、工艺规则与基准几何](../variable_bend_radius_1024/00_baseline_frozen/)供通用下界证明及中心线检查使用。
- [G4 基准几何](../LOSS_AWARE_NATIVE_3D_ROUTING_1024/00_baseline_audit/G4/)供投影重建使用。[原可变半径方案](../LOSS_AWARE_NATIVE_3D_ROUTING_1024/00_baseline_audit/variable_radius/)供阶段表复算使用。
- [support](support/) 保留本轮实际使用的历史几何、投影生成器和校验内核。早期零交叉几何移除了 layer_stack 内的本机目录字段，1024 条路线的内容保持一致。相关 SHA-256 随公开文件更新，已重新核验。

在已安装上述依赖的环境中，下列命令均只读。

```powershell
python -B verify.py
python -B study_summary.py --check
python -B rebuild.py s2
python -B rebuild.py x1
python -B master/check.py master/hybrid
python -B finish/solve.py --source runs/x1 --out finish/x1 --verify
python -B merge/merge.py --source runs/u3 --out merge/u3 --verify
```

要重新生成图表，可使用 `python -B figures/route_741.py`。运行 `python -B inspect_routes.py result` 可重建离线检查器。

重新求解整路选择需安装支持 milp 的 SciPy。下列命令在另一个目录中复算同一个输入库。若有等价最优解，逐路线形可以不同。

```powershell
$inputs = (Get-Content -LiteralPath result/proof.json -Raw -Encoding utf8 | ConvertFrom-Json).inputs
$boards = $inputs | ForEach-Object { Join-Path 'result' $_.directory }
python -B master/fast.py work/repeat --strong $boards
python -B master/check.py work/repeat
python -B master/test_master.py
python -B finish/test_selection.py
```

如需从头重跑某一轮，查看 [rebuild.py](rebuild.py) 的 DATA 表。每行记录父板、投影数量、C++ 程序、随机种子、分段步长、轮数及其他参数。用对应的 C++17 程序和 `--exe`。示例如下。

```powershell
zig c++ -std=c++17 -O3 -DNDEBUG seed.cpp -o seed.exe
python -B rebuild.py s2 --exe ./seed.exe
```

试验会写入新目录 `work/trial_s2`，不替换归档。不同标准库的随机洗牌、浮点运算和编译器可能影响搜索轨迹。验收以保存的 moves.txt 与曲线为准。s1c 和 s2c 是中途保存的整板快照，后续搜索直接读取快照。复算原图时不需要重跑启发式。

## 验收边界

扩展格式使用 flat、transition、skew_turn、long_ramp、through_ramp 中的若干类型。验证沿真实圆弧和直线进行，检查板内极值、端口位姿、平台高度、单调性、切向和曲率，并以自适应细分核查净距。水平投影在不同高度可以交叠。这里的零交叉指同高物理层交叉为零。沿用原实验的几何数值容差。离线检查图是采样显示，不作为判定依据。

本次几何改变了原生 G3 的段类型或顺序。原工程、历史方案及其验证规则保持不动。没有将旧的垂直 S 弯损耗模型外推到新空间弯，也没有验证实际加工公差、光学串扰或器件插损。

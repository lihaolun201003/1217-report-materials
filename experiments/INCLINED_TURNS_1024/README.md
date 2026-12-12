# 弯中升降实验 · 1024 路三维光波导

[完整报告与汇报讲稿](direct_8204/) · [对照数据](direct_8204/results.csv) · [11 处转弯明细](direct_8204/bends.csv) · [整板验收](direct_8204/audit.json) · [离线复现包](Direct-8204-to-2177.zip)

输入一份 8204 次升降的原板，重新选择路径和高度，再让转弯和升降同时发生。A 组达标方案共 **2177 次升降，0 次同层交叉**。对照实验保持重排后的布局相同，升降只发生在直段时为 2188 次。加入 11 处弯中升降就达到目标，两组累计垂向行程同为 339.8 mm。

![原板到目标的逐步变化及弯中升降的独立贡献](direct_8204/summary.png)

## 第 637 路如何合并两次升降

两端位置与方向相同。原来的两个坡之间存在一段等高平台，新方案在水平转向 63.5° 的同时上升 450 μm。局部升降从两次变为一次，整条线路从三次变为两次。

![第 637 路局部俯视与高度曲线](direct_8204/route.png)

## 复验和从头求解

克隆仓库后，从本目录进入 [direct_8204](direct_8204/)。也可以下载[离线复现包](Direct-8204-to-2177.zip)，解压后进入 `experiments/direct_8204`。在相应目录下运行以下命令。

```powershell
python -m pip install -r requirements.txt
python -B run.py --out study/A --verify
python -B run.py --out fresh
```

[程序入口](direct_8204/run.py)只需要[原板](zero_crossing_1024/result/routes_l3d.json)这一份几何输入。本目录的其余源码目录提供几何计算和路线搜索函数。[校验清单](SHA256SUMS.txt)用于核对仓库文件，压缩包内另有一份与解压路径对应的清单。

2177 为此次指定的目标，四组试验中最低为 [2015 次](direct_8204/study/B80/result/validation.json)。最少使用 11 处弯中升降的结论仅限于 A 组固定布局和候选集。此前[多布局组合的 1778 次研究](../ZERO_CROSSING_1024/)单独保留。几何验收未覆盖光损耗和制造容差。

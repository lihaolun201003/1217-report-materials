# 1024 通道原生三维光波导损耗感知布线

本目录可独立归档。主指标是 1024 条通道基模插入损耗的算术平均值，名义传播系数为 0.005 dB/mm。研究使用 1310 nm、7 μm 方芯的 RSoft 候选数据库。全部比较保留固定拓扑、端口、20 个物理高度和各起点的冻结路线。

**研究结论、十个问题的回答和关键数字见 [FINAL_REPORT.md](FINAL_REPORT.md)。** 完整比较可用 [CSV](comparison.csv) 或 [JSON](comparison.json) 读取。每个记录均附几何和验证路径，同一几何可以对应多个种子或目标。

**用于 Chat 分析**，先读[最终报告](FINAL_REPORT.md)和[210 条结果的核心指标表](10_reports/analysis_summary.csv)。按相同起点、种子和角度策略比较 A–D 时，筛选 `stage=matched`；六个逐线优化终点归在 `stage=engineering`。复核推荐方案可读[逐通道损耗](per_route_loss.csv)、[实际交叉事件](crossing_events.csv)和[独立验收记录](validation.json)。[不可行试验](10_reports/infeasible_runs.csv)单独列出。

| 内容 | 文件 |
|---|---|
| 最低名义损耗方案 | [三维几何](08_best_solutions/routes_l3d.json) · [逐路损耗](08_best_solutions/per_route_loss.csv) · [实际交叉](08_best_solutions/crossing_events.csv) · [几何验收](08_best_solutions/validation.json) |
| 全部平面弧固定 R15 的备选方案 | [三维几何](08_best_solutions/fixed_R15/routes_l3d.json) · [验收记录](08_best_solutions/fixed_R15/validation.json) |
| 最小真实交叉角 45° 的备选方案 | [三维几何](08_best_solutions/hard45/routes_l3d.json) · [验收记录](08_best_solutions/hard45/validation.json) |
| 精确提交、输入与历史 | [版本与环境](00_baseline_audit/environment.json) · [模型与几何 SHA256](00_baseline_audit/input_sha256.csv) · [历史运行伴随文件](00_baseline_audit/contract_sha256.csv) · [基线复算](00_baseline_audit/replay) |
| 冲突图与退火 | [端口弦边表](02_weighted_conflict_graph/port_chords.csv) · [代理相关性](02_weighted_conflict_graph/state_correlations.csv) · [全高度及实际重建实验](03_simulated_annealing) |
| 三维几何与角度对照 | [候选及逐线重布](04_joint_geometry_optimization) · [逐种子记录](05_angle_constraint_experiments/runs) · [逐个几何的光学复算](05_angle_constraint_experiments/geometries) |
| 敏感性、验收与图件 | [配对情景](06_sensitivity_analysis/paired_deltas.csv) · [独立运行](07_final_validation) · [六幅图](09_figures) · [分析表](10_reports) |
| 文件校验 | [逐文件 SHA256 清单](MANIFEST.json) · [冻结源码的逐文件校验值](00_baseline_audit/source_snapshot.csv) |

## 独立复算交付的最优解

Python 3.10 及以上，安装 NumPy、Shapely 2。以下命令直接从交付的三维基元独立重建交叉事件、重新调用冻结模型，并逐一比对 1024 路损耗。复算直接读取目录中的源代码快照。

```powershell
python -B replay_best.py
```

## 在原项目环境复现实验

完整重跑可将本专项放在原 Graduation Project 下，或设置环境变量 LOSS_AWARE_PROJECT 指向该目录。完整搜索依赖同级 OpticalWaveguideRouter2D、work/1130-report-materials、1217-report-materials 和 experiments。环境变量 LOSS_AWARE_1217 可指定检出提交 a1577233 的 1217 工作树。引擎本地未建立 Git 版本的源码以 [逐文件 SHA256](00_baseline_audit/source_snapshot.csv) 和 [源码目录](01_optical_model/source_snapshot) 固定。原始光场仍在历史 RSoft 档案中。运行命令的工作目录是本专项根目录。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B audit.py --replay
python -B validate.py --baselines
python -B proxy.py
python -B bank.py
python -B validate.py
python -B experiment.py
python -B finish.py replay
python -B finish.py validate-all
python -B decode.py
python -B decode.py --verify
python -B diagnostics.py
python -B decode.py --original
python -B decode.py --original --verify
python -B refine.py
python -B -c "import refine; refine.run('G6',5); refine.run('G7',45); refine.run('G7',5)"
python -B export_best.py
python -B sensitivity.py
python -B tables.py
python -B figures.py
python -B closing.py
```

按种子、起点和几何标识分档。整板评价与独立验证按已保存的收据恢复，逐线重布每 64 条可动路线保存检查点和增量复核。全新运行应使用本专项目录的副本。读取结果或运行独立复算不会改写历史仓库。原始重建运行保留父载荷中的历史说明字符串，物理高度以被冻结的 20 高度表及实际段坐标为准。08_best_solutions 的发布几何已重新生成顶部元数据，并对发布文件重新验收。

[全流程方法和字段说明](10_reports/METHODS.md) · [光学模型契约](01_optical_model/MODEL.md)


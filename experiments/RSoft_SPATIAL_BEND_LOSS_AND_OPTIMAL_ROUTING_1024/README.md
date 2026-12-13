# 1024 通道三维零交叉光波导的空间弯损耗与布线优化

[十问摘要](EXECUTIVE_SUMMARY.md) · [图文报告 PDF](15_final_report/RESEARCH_BRIEF.pdf) · [报告全文](FINAL_REPORT.md) · [主要结果表](FINAL_RESULTS_TABLE.md) · [离线查看器](15_final_report/route-viewer.html) · [复核与导出](REPRODUCE.md)

**固定 1778 次升降，仍能同时降低平均损耗与最坏通道损耗。** 若优先控制名义峰值，选 [O2](11_loss_aware_milp/O2/routes_ramp.json)。它比认证原板 O0 少 0.008591 dB 的平均损耗，第 610 路的峰值降低约 0.03279 dB。若只追求最低均值，选 [O1](11_loss_aware_milp/O1/routes_ramp.json)。两份设计都保留 1024 路、2048 个端口位姿、20 个高度、50 μm 层距、15 mm 最小三维弯曲半径与零同层交叉。

| 选择条件 | 几何 | 升降次数 | 平均 / dB | P95 / dB | 最高 / dB |
|---|---|---:|---:|---:|---:|
| 认证原板 | [O0](11_loss_aware_milp/O0/routes_ramp.json) | 1778 | 0.804113 | 1.182587 | 1.427206 |
| 固定次数，均值优先 | [O1](11_loss_aware_milp/O1/routes_ramp.json) | 1778 | 0.795461 | 1.177897 | 1.422803 |
| 固定次数，峰值优先 | [O2](11_loss_aware_milp/O2/routes_ramp.json) | 1778 | 0.795522 | 1.177897 | 1.394421 |
| 加一次，保持最低峰值 | [Q1779](11_loss_aware_milp/Q1779/routes_ramp.json) | 1779 | 0.795272 | 1.177897 | 1.394421 |
| 放开次数，均值优先 | [O3](11_loss_aware_milp/O3/routes_ramp.json) | 1815 | 0.793116 | 1.170861 | 1.394421 |
| 固定次数，32 个情景中最小的均值收益优先 | [R4](11_loss_aware_milp/robust32/R4/routes_ramp.json) | 1778 | 0.801368 | 1.178374 | 1.427206 |

以上为 1310 nm、7 × 7 μm 方芯的**逐路基模损耗工程预算**。平均值取 1024 个 dB 值的算术平均，峰值取最大单路损耗。R4 的表中数字也取名义工况。其保证仅针对[指定情景](11_loss_aware_milp/robust32/scenarios.csv)。数值保留六位便于比较候选，不能据此推断实物精度。

[![升降次数与预测平均损耗的前沿](13_figures/18_pareto_front.png)](13_figures/18_pareto_front.pdf)

## 怎样核对这份结果

- **基准**为 [ZERO_CROSSING_1024 的认证文件](../ZERO_CROSSING_1024/result/routes_ramp.json)。SHA-256 为 `2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624`。O0 与此文件的每一个字节相同。历史合并目录中另有同次数布局，只能作为候选来源。
- **计价**用[冻结的 v3.0](08_optical_database_v3/README.md)。先校验 Z1778 的两套逐路预算，再建立[优化输入](11_loss_aware_milp/basis.json)。组合件内部连续传播，整板按完整部件去嵌后相加。没有完整建模跨部件相位记忆、全部近邻耦合及封装。
- **证明**覆盖 24 个历史输入板中去重得到的 9427 条候选与明列的子库或附加约束。74 份设计的[目标证书](optimality_certificate.json)都通过[整数重放与独立几何核验](evidence/audit/acceptance.json)。O0 的证明对象是升降次数。各光学目标限于冻结成本。连续几何的升降下界仍为 1618。
- **未覆盖项**保留为空值、掩码或排除记录。276 条候选涉及缺少细网格的平面弧组，按有依据的压力上端计价，另做完全排除的 E 组。没有任何一份设计取得完整端到端原生串扰认证。旧版 G3 的整板加工兼容性亦未认证。
- **停派**发生在 2026-12-13 03:02:56 UTC。32 个队列停止，947 个显式未启动项取消，15 个在途进程自然结束，之后原生求解新增 0 次。[停派记录](evidence/dispatch_audit.json)与[补充读数](03_real_geometry_simulations/supplement/reconciliation.csv)保留边界，后收数据不回写成本。

## 快速复核

从完整仓库进入本实验目录。下面三条命令仅用 Python 3.10 以上标准库，不调求解器。第三条将 O2 的三维路线、两种口径共 2048 行损耗和摘要写到一个新的目录。目录已存在时退出，避免覆盖。

~~~powershell
python -B -I -S scripts/release_files.py --check
python -B -I -S scripts/export_design.py --check
python -B -I -S scripts/export_design.py O2 "$HOME/spatial-O2"
~~~

完整验收、数据库查询、图件与论文表格的核对步骤见 [REPRODUCE.md](REPRODUCE.md)。打开交互页请先下载 [route-viewer.html](15_final_report/route-viewer.html)，再在浏览器中本地打开。无需安装服务。

## 数据与证据入口

| 要核查的内容 | 数据 | 说明 |
|---|---|---|
| 输入与复用 | [历史输入索引](00_baseline_audit/file_index.csv) · [旧任务](00_baseline_audit/historical_jobs.csv) | [历史审计](00_baseline_audit/README.md) |
| 真实三维结构 | [结构清单](geometry_inventory.csv) · [解析中心线](01_geometry_extraction/centerlines.json) | [几何提取](01_geometry_extraction/README.md) |
| 求解方法与读数 | [原生执行台账](native_simulation_ledger.csv) · [配对数据](03_real_geometry_simulations/beam_pairs.csv) | [原生模型](02_native_rsoft_models/README.md) · [器件与对照](03_real_geometry_simulations/README.md) |
| E、F、D 的适用域 | [同位姿比较](04_parameter_sweep/controlled_contrasts.csv) · [11 对实际替换](14_tables/local_pairs.csv) | [参数研究](04_parameter_sweep/README.md) |
| 数值与物理 | [收敛分级](numerical_convergence.csv) · [连续路线](06_physical_mechanism/continuous_routes.csv) | [误差判据](05_numerical_convergence/README.md) · [模式与辐射](06_physical_mechanism/README.md) |
| 代理与价格库 | [验证分数](model_validation.csv) · [适用域](08_optical_database_v3/domain.csv) | [模型验证](07_loss_model_fitting/README.md) · [v3.0 接口](08_optical_database_v3/README.md) |
| 12 份历史板 | [整板统计](board_comparison.csv) · [逐路分解](per_route_loss.csv) | [预算规则](09_board_evaluation/README.md) |
| 27 个设计的近邻 | [有向覆盖](crosstalk_coverage.csv) · [接收端与空白](10_crosstalk_validation/modal/local_margins.csv) | [矩阵和掩码](10_crosstalk_validation/README.md) |
| 有限库 MILP | [O0 至 O7](milp_comparison.csv) · [双目标](pareto_front.csv) · [三目标](11_loss_aware_milp/three_objectives/pareto.csv) | [选路、边界与证明](11_loss_aware_milp/README.md) |
| 工艺压力 | [整板覆盖](12_robustness/board/process_coverage.csv) · [R4 对照](11_loss_aware_milp/robust32/comparison.csv) | [稳健性](12_robustness/README.md) · [G3](12_robustness/G3/README.md) |
| 报告与复现 | [49 幅图及数据](13_figures/README.md) · [分析表](14_tables/README.md) · [交付页](15_final_report/README.md) | [脚本](scripts/README.md) · [原始证据](evidence/README.md) |

[61 项状态](EXPERIMENT_STATUS.csv)按任务列出分母、已取得数据、限制及文件摘要。`MANIFEST.json` 登记本实验的交付文件。`SHA256SUMS.txt` 同时覆盖该清单。大型原始求解目录留在本机，库内只提供选定原始证据、可复算数据与本机相对路径哈希索引。

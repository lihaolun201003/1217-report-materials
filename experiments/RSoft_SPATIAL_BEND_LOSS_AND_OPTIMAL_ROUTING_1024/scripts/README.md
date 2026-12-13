# 程序入口与证据链

从[离线复核页](../REPRODUCE.md)开始。当前归档的光学版本与路线选择已冻结。目录中同时保留了产生历史结果的程序、实验诊断、失败处理和离线核验代码。它们有不同的输入和写入范围，请按下表选择入口。

## 不写入已交付文件的复核入口

| 程序 | 用途 | 需要的资料 |
|---|---|---|
| [release_files.py](release_files.py) `--check` | 验证 SHA-256 清单。`--staged` 另查 Git 暂存区逐文件对象 | 本实验目录 |
| [verify_inputs.py](verify_inputs.py) `--git` | 回读 11 个历史目录，并比对 Git 历史 | 完整仓库和基线提交 |
| [verify_local.py](verify_local.py) | 核对本机索引的完整性。另传 `--root` 才读取原始磁盘 | 三份索引，原盘可选 |
| [export_design.py](export_design.py) `--check` | 恢复每份认证解的 1024 路精确几何和两套预算 | 本实验及历史零交叉库 |
| [acceptance.py](acceptance.py) `--full` | 复算预算、几何、前沿和整数界，临时目录隔离 | 完整仓库、[依赖](requirements.txt) |
| [replay_figures.py](replay_figures.py) | 在临时目录重画并比对数据。`--out` 另存新目录 | 仓库内场样本和表格、科学计算库、中文字体 |
| [pdf_delivery.py](pdf_delivery.py) `--check` | 逐页渲染 PDF，检查页内目标及指向本实验的外链 | 报告、图件、被引用文件、PyMuPDF 和 NumPy |

以上入口不传 `--record`。所有原始文件都保留在原实验位置。禁止用 `python -O` 执行包含科研断言的复核。单独的[数据库接口](../08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0/optical_model.py)与标准库导出工具可脱离科学计算环境使用。

## 数据是怎样生成的

以下按输入和方法列出代码，便于审查实现。它们不组成待执行队列。原生产程序可能启动外部进程、修改缓存或写入正式表格，不属于当前离线复核流程。

| 阶段 | 处理与核验 |
|---|---|
| 基线、几何、格式 | [文件与工作量](audit_inputs.py) · [三维分解](spatial.py) · [有交叉板](legacy.py) · [原始几何复核](geometry_replay.py) |
| 原生输入与台账 | [实验队列](native_queue.py) · [标架传播输入](beam.py) · [执行记录](ledger.py) · [停止与取消](freeze_audit.py) · [后收证据](freeze_late.py) |
| 部件与物理 | [成对功率](postbeam.py) · [数值分级](numerics.py) · [相位诊断](phase_split.py) · [连续性](additivity.py) · [替换表](real_tables.py) |
| 参数和模型 | [同位姿发生器](sweep.py) · [已有数据对照](controlled_analysis.py) · [模型](models.py) · [留出复核](validation_audit.py) |
| 数据库和预算 | [版本生成](build_db.py) · [接口负对照](database_test.py) · [分量清单](recipes.py) · [整板计价](board.py) · [独立核算](independent.py) |
| 原始关系复核 | [文件与配对](raw_audit.py) · [原始曲线距离](distance_audit.py) · [求解日志路径处理](archive_opt_logs.py) |
| 近邻与工艺 | [方向性近邻](neighbours.py) · [条件性模态估计](modal_xt.py) · [仿射变形](engineer.py) · [已存工艺响应](frozen_fab.py) · [交换读回](interchange_check.py) |

[停派记录](../evidence/dispatch_audit.json)固定了原生执行边界。原有控制器的历史命令和计划只能用于追溯。`consolidate.py` 的命令行已收窄到列清单，未执行的任务不进入成本和数值收敛统计。

## 优化与整数证明

1. [opt_problem.py](opt_problem.py)读取已核对的整板和候选，建立整数成本、互斥边与团。主选路由 [opt_solve.py](opt_solve.py)完成。联合目标在 [opt_joint.py](opt_joint.py)，条件性成对上限在 [opt_risk.py](opt_risk.py)。
2. [opt_geometry.py](opt_geometry.py)从原始候选恢复上界并调用原有几何规则。[distance_audit.py](distance_audit.py)另用独立距离算法验证原始曲线。单纯解码无需调用原验证器，见 [export_design.py](export_design.py)。
3. [opt_bound.py](opt_bound.py)、[opt_probing.py](opt_probing.py)构造整数对偶价格、切平面和分支。构造时有一套依赖 SciPy 1.15.3 内部 HiGHS 绑定的热启动实现。重放器 [opt_replay.py](opt_replay.py)不依赖这个绑定，完整重放通过 [acceptance.py](acceptance.py) 调用，避免覆盖已有收据。
4. [opt_catalogue.py](opt_catalogue.py)记录逐路选择。[opt_ceiling.py](opt_ceiling.py)按有数据的情景限制峰值。[opt_three.py](opt_three.py)构造升降次数、均值与峰值前沿。验收程序在每个约束格内遍历可用于该格的所有下界，并重新找出非支配三元组。
5. R4 的[整数模型](robust32.py)、[降维](robust_reduce.py)、[两棵证明树](robust_tree.py)和[独立核验](robust_verify.py)单列。由 [opt_publish.py](opt_publish.py)将其与原先 73 份结果汇入同一证书。[目标、权重、日志与适用域](../11_loss_aware_milp/README.md)列出各组具体定义。

## 图文材料的再生成

默认离线复核不需要重建这些文件。以下是归档时数据到版面的顺序。若需重新排版，应在保留历史同级目录的独立副本中操作，因为这些程序会写回副本中的正式图件、报告或统计表。

- 表格源程序为 [real_tables.py](real_tables.py)、[fig_vertical.py](fig_vertical.py) 和 [result_tables.py](result_tables.py)。[fig_index.py](fig_index.py)统一列出 32 个图件脚本和 49 个编号。[replay_figures.py](replay_figures.py)把图件和随图产生的表导向外部目录，不更新原始数据。
- [viewer.py](viewer.py) 的 `--optimized` 模式将 [HTML 模板](route-viewer.template.html)、已有几何、逐路损耗及有限的近邻信息合成单文件，输出到 `15_final_report`。各设计标识的选择由统一的几何哈希约束。
- 参考排版使用 Python 3.12.14 与 ReportLab 4.4.9。`brief_edition.py --final` 按 [章节顺序](brief_edition.py)生成 Markdown 和正文页面。随后 [brief_navigation.py](brief_navigation.py)制作导航，[pdf_delivery.py](pdf_delivery.py)合并正文与独立矢量图。后者在数值环境中执行。两个 Python 环境使用相同的临时目录设置 `SP3D`，中间文件位于其下的 `tmp/pdfs`。
- 默认正文字体为 Microsoft YaHei 的常规与粗体。可通过 `REPORT_REGULAR`、`REPORT_BOLD` 指向许可嵌入的等效中文 TrueType 字体。版心、换行与页面边界由 [brief_layout.py](brief_layout.py)检查。跨字体或跨版本重排时应重新检查图文布局。
- [project_status.py](project_status.py)根据实际记录生成阶段状态。`--record` 与 `--seal` 属归档维护选项，用于写回审计记录和校验文件。核对已发布版本时使用本页顶部的只读入口即可。

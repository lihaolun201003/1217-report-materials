# 原始记录、复算和失败处理

## 从结果追溯到一次求解

[原生台账](../native_simulation_ledger.csv)每行对应一次实际外部求解进程，包括只生成折射率剖面的任务、启动测试、旧激励、负对照和失败重试。进程数、数值设置数与独立结构数量不同。一个直参考可被多条同设置路径使用，一个结构也可能对应数十次网格或边界试验。

1. 从 [v3 部件表](../08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0/library.csv)查 `id`、`tier` 与 `method`。平面计价采用标量传播，其来源与原生校准样本另见[平面核查](../05_numerical_convergence/planar_checks.csv)。
2. 对原生项在 [主结果](../03_real_geometry_simulations/beam_pairs.csv)或[笛卡尔双圆弧](../03_real_geometry_simulations/vertical_laboratory.csv)定位样本目录和直参考。可用[配对索引](audit/all_pairs_join.csv)交叉查询，对应[保存的精确计算输入](../02_native_rsoft_models/paired/contents.json)。
3. 用相对目录与台账的 `attempt_dir` 关联。`execution_sha256` 是该次进程记录的哈希，`design_sha256` 指向实际求解的 `design.ind`。`monitor_sha256`、`final_field_sha256`、`index_sha256`、`neff_sha256` 与 `transient_sha256` 只在相应文件存在时有值。用于半矢量场形验证的分量见 `final_field`。
4. [原生文件索引](native_files.csv.gz)和[辅助计算索引](auxiliary_files.csv.gz)逐文件给出路径、字节和 SHA-256，根目录由运行时环境变量 `SP3D` 指定。相同物理文件的硬链接保留所有逻辑路径，因此逻辑字节数可以大于实际占盘量。摘要覆盖本机保留的原始数据、计算输入、执行收据、计时、日志和辅助计算。排除锁文件、暂存目录、软件、手册、机器配置及草图预览。台账、脚本、重建所需的表、代表性原生场和论文图件保存在仓库。
5. 对照[原生文件总计](native_inventory.json)、[辅助文件总计](auxiliary_inventory.json)、[内容异常表](native_hash_issues.csv)及[独立核查](audit/native_index.json)。生成脚本在最终归档时重新打开文件校验字节。独立复核脚本可仅凭仓库检查记录间是否一致。重新计算本机未上传文件的哈希则需要原盘。

## 正常退出与光学有效性

`launcher_success` 只反映返回码、超时、错误日志及约定的输出文件。正常退出不保证激励、网格、几何、信噪比或数值收敛均正确。[进程及接收条件异常](native_failures.csv)包含失败退出，以及完成后才发现输入对齐、折射率或文件名不符合预期的算例。未通过物理和数值筛选的算例保留原始记录，不得由此表自动提取损耗或串扰。

| 情形 | 核查与处置 |
|---|---|
| 初期启动超时或中断 | 最小剖面、示例及直导任务留有计时和退出状态。本机授权服务恢复工作后，重新运行激励和求解控制。中断输出不参与计价 |
| 单源文件激励没有生效 | [实际替换场的测试](../05_numerical_convergence/excitation_tests.csv)识别了只在块内声明文件的无效用法。旧激励的结果只用于追溯。改成全局文件激励并验证初场。`free_auto` 的未知选项导致解析失败，该选项已弃用 |
| 半矢量场文件名不同 | 初始执行器查找标量文件，三次成功进程被标成缺件。逐项验证实际电磁场分量、模态及原始退出状态后单列 `rechecked_vector_payload`。未将其当成标量主数据 |
| FemSIM 产生部分场后异常退出 | [诊断与复算](../10_crosstalk_validation/modal/femsim/README.md)区分异常退出和无交互的正常求解。保留进程失败状态，最终模式验证读取正常输出 |
| 倾斜离轴发射 | [第 581 个交叉](../03_real_geometry_simulations/planar_crossing/README.md)有两份旧输入未满足初场要求。启用平移和切向相位后复算，同时检查直线镜像及曲线对应端口 |
| 分段折射率在接缝处叠加 | [拒收剖面](../10_crosstalk_validation/actual_arcs/rejected_index.csv)发现局部峰值 1.513。修改重叠规则后重新提取剖面。拒收的试验不作为近邻响应 |
| 关闭接收导时对用户曲线报错 | 第 367→196 路的 C 级空白对照原本沿用用户定义的接收导渐变，剖面任务返回 0 但缺失 `out.ipf`。在同一监视坐标保留不参与折射率的均匀辅助段，校验该处仅有包层后再运行 |
| 底噪、反射、监视面与网格争议 | 这些过程可能没有任何退出错误。以[数值分级](../05_numerical_convergence/README.md)及[串扰证据级别](../10_crosstalk_validation/README.md)为准。未分辨的端口留空或使用假值掩码，不能记作零串扰 |

## 调度与时间

[各组计时](workload.csv)中 `aggregate_process_h` 是进程耗时之和，多核并行下大于墙钟时间。原生单次执行记录保留线程数、峰值驻留内存、开始和结束 UTC。可用[队列检查点](queue_progress.csv)与 `resources/` 的压缩计数记录复核实际并发、CPU 利用率及可用内存。部分队列是同一任务集的启动、预取或接续视图，不能将各视图的计划数直接相加。未重复提交的求解由计算输入、设置、模式基与求解器摘要识别。早期试验、收敛重复和重新发射验证使用独立目录。归档面向研究证据，无需在仓库暴露授权文件、机器标识或原始终端日志中的本机路径。

## 停止派发与最终核对

2026-12-13 03:02:56 UTC 按研究范围调整，[32 个队列](stopped_queues.csv)登记停止。最后一次原生启动时间为 03:01:32 UTC。[显式任务](frozen_jobs.csv)按目标去重后有 1577 条，其中 947 条尚未启动并取消，616 条已有尝试不再重试，14 条在途。另有一个已经运行的串行任务也在[15 份进程记录](inflight_at_stop.csv)内。未展开的后续计划由队列级停止处理，未生成虚拟求解编号。[审计结果](dispatch_audit.json)显示停派后新启动 0 次，15 个进程均自行退出，返回码全部为 0，最迟于 04:50:58 UTC 结束。

`catalog_refine` 队列原计划 306 项，已完成 6 项，余下 300 项随停派取消。其[控制程序](../scripts/catalog_refine.py)退出前要求原计划全部完成，因取消项触发断言。[最终检查点](queue_progress.csv)显示活动项 0，任务失败计数 0。这个控制器退出不代表已取消项通过了计算，也不属于原生任务失败。未重新启动控制器。

[独立索引复核](audit/native_index.json)统计了 2583 次原生调用，其中 BeamPROP 2529 次、FemSIM 32 次、FullWAVE 22 次，进程耗时合计约 196.24 小时。32 次带诊断标志。619 个主配对和 10 个补充配对按实际输入、参考及读数独立核查。补充配对没有进入冻结成本。[主配对关联](audit/all_pairs_join.csv)和[补充关联](audit/supplement_pairs_join.csv)分别提供来源。

| 本机相对路径索引 | 文件数 | 逻辑字节 | 范围 |
|---|---:|---:|---|
| [原生文件](native_files.csv.gz) | 51,521 | 18,489,429,710 | 求解输入、输出、执行记录及索引范围内的附属文件 |
| [辅助文件](auxiliary_files.csv.gz) | 154,887 | 108,227,281,040 | 截至 05:09:05 UTC 的辅助计算、已归档日志、调度记录和可重建缓存 |
| [单独目录与后续日志](supplemental_inventory.csv) | 6 | 7,905,515 | R4 的几何工作目录、读回负例及原始优化日志，和前两张表分开 |

[优化日志路径替换表](relative_opt_logs.csv)逐条关联 9 份原始日志和移除本机路径的发布副本。替换了绝对工作目录和 Python 调用栈中的用户目录，保留失败类型与行号。文件数按逻辑路径统计。哈希可以检查原盘，脱离原盘时可复核索引关联与公开数据。最终以[离线验收记录](audit/acceptance.json)、[整板预算复核](audit/independent_budget.json)、[原始曲线距离核查](audit/distance_validation.json)和根目录清单为准。

[独立原盘读回](audit/local_readback.json)用单独的[只读程序](../scripts/verify_local.py)校验了三份索引登记的全部文件。程序在读前读后核对文件长度与修改状态，逐个计算 SHA-256，并检查三份索引之间没有同名路径。仅核查这些已登记文件，不将索引外的临时输出计入逻辑字节。

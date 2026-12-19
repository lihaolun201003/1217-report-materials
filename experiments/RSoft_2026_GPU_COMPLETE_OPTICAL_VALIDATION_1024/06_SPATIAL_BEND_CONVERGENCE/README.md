# P5 空间弯、升降与数值收敛

[当前研究小结](P5_PROGRESS.md)按最近一轮原始结果复核生成。[数值明细](P5_PROGRESS.json)保留未舍入结果。整路和同位姿对照见相邻的 [P6](../07_COMPLETE_ROUTE_PROPAGATION/README.md)。

## 读数与边界

这里的原生传播由本机 RSoft 2026 BeamPROP 完成。单独的标量 FFT、DCT、历史 2020.03 记录和模型预报各有来源标记。BeamPROP 测量使用 CPU。GPU 性能结论只引用另行验证的硬件测试。

1. 以 1.31 µm 为标称波长，方芯边长 7 µm，包层折射率 1.5，芯包折射率差 0.0065。标准输入由归一化基模激发。随动标架模型把三维中心线分解为局部曲率段。笛卡尔升降另用固定空间坐标建模。两种模型的窗口、曲率近似和监视路径有差异，保留各自读数。
2. 记窗内总功率为 Pw，基模功率为 Pf，两种奇模功率为 Px、Py。三模功率 Pg = Pf + Px + Py。模态功率先在线性域相加。使用同版本、同网格、同激励的直导，逐面读取相同传播坐标，不插值。标准超额损耗为 −10 log₁₀(P器件/P直导)。笛卡尔升降先分别除以入口值，再与直导比较。
3. 原生读数核对设计文件、输入模基、命令、输出、日志和文件哈希。对输出复场重新做模基 Gram 正交化投影，以功率占窗内总功率的比例核查监视器。保留出口读数变化、场形差、总功率超过入射量及三模超过窗内功率的余量。文件缩放不等同于功率变化。
4. 基模和三模属于两个观测量。窗内功率与三模之差可包含未保留模态、衍射场、边界效应和投影误差。基模随传播回升可源于模态间功率回流。局部的负损耗读数和小于读出变化的量全部保留。
5. 随动标架 V450 的数值不直接替换笛卡尔升降库。O2 的 833、837、841、845 路各含一正一负，974 路只含负向。重复出现的 9 段按符号登记。其余争议部件用中心线签名 128d3afc96369b0500a8 和 6ea50494bf4209ca7a7e 唯一定位。

## 证据入口

| 问题 | 查阅文件 |
| --- | --- |
| 冻结缺口、去重、参考关系 | [930 个原始键](recovery_map_930.csv)、[动态恢复状态](historical_recovery_state.csv)、[直导对应](reference_map.csv) |
| 历史输入迁移和线程 | [迁移验证](migration_compatibility.csv)、[线程实测](thread_scaling.csv) |
| 原始实测及复算 | [原生读数](native_2026.csv)、[复核问题](postprocess_errors.csv)、[跨版差异](same_grid_2020_2026.csv) |
| 184 项和加密 | [789 项登记表](registered_grid_789.csv)、[网格覆盖](grid_coverage.csv)、[重点路段](focus_route_evidence.csv) |
| 49 个重点、15 个锚点、其他结构 | [原生网格及方法对照](convergence.csv)、[逐观测量](grid_observables.science.csv)、[附加条件](strict_grid_review.csv) |
| 分离网格、边界、参考与极化 | [单因素差异](single_factor_controls.csv)、[符号与方向](vertical_coverage.csv)、[旋转与偏振](axis_coverage.csv)、[窗口与 PML](boundary_measurements.csv) |
| 第 209、421 路的相位 | [直段相位](phase_accumulation.csv)、[相位干预复算](phase_interventions.csv)、[读出灵敏度](phase_accuracy.csv)、[方法差异分解](method_difference_decomposition.csv) |
| 平面弧、工艺、模型 | [独立任务](numeric_schedule.csv)、[独立观测量](numeric_observations.csv)、[工艺覆盖](process_coverage.csv)、[O2 与 O0 情景差异](O2_process_contrast.csv)、[预注册留出集](model_coverage_120.csv) |
| v4 准入 | [候选及未通过原因](v4_candidates.csv) |
| 正在运行与计算成本 | [轴向进度](inflight_progress.csv)、[实测吞吐量](throughput_by_model.csv)、[任务折算量](dispatcher_costs.csv) |

每个作业目录的 design.ind、case.json 或 input.json 固化求解输入及参考。task.json 记录真正执行的命令、配置、哈希与运行指标。log.txt、console.log、out.mon 和 out.fld 等为原生证据。首次迁移试验使用 archive.json 保存旧记录。重复使用的基模文件仅在新研究目录内共享。analysis_cache 只保存已核对的读数、抽样监视轨迹和中间计算数据。

完成器件传播后若直导尚未完成，[等待参考](waiting_reference.csv)先核对原始功率和轴向范围。只在两条轨迹完成并正式去嵌后才写入损耗主表。冻结键中有三个大小写等价的旧算例，另有两个直导原键实际设计相同。[926 个独立计算](historical_dispatch_926.csv)和[所需参考](historical_dispatch_references.csv)保留所有映射。

## 登记与判据

| 档 | 横向步距 µm | 纵向步长 µm |
| --- | --- | --- |
| C | 0.35 | 1.00 |
| M | 0.25 | 1.00 |
| F | 0.25 | 0.50 |
| U | 0.20 | 0.50 |
| X | 0.175 | 0.375 |
| Z | 0.125 | 0.250 |

- 历史档位按原 numerics.py 口径分类。C 作粗筛，要求至少有 C/M/F/U 四档。M 起已测相邻加密、同参数网格控制、归一化投影和端口变化分别不超过 0.005 dB。功率超额容许量为 0.0005。非正或未超过读数变化的损耗标为 UNRESOLVED。缺测项保留空白。
- 额外列明确保留 C→M 的变化和登记 X/Z 是否齐全。严格补充筛查还要求有独立 FFT F 对照，且在 0.005 dB 内，并分别做横向、纵向、窗口、边界和端口长度控制。M→F 只改步长。R 固定 F 的窗口和步长，采用 U 的横向网格。R→U 检查窗口，F→R 检查横向网格。F26 也固定另一侧的窗口重复比较。U→X 同时有多项变化，只计算加密差。
- CONVERGED 仅指表内特定观测量通过原生离散及已测同网格控制。独立方法差异、矢量偏振、弯曲模型误差、完整登记计划和 v4 准入均另列。screen.science.csv 仅把每个结构最细的 2026 主网格任务作为整条链的对应项，要求基模、三模同时通过。其他网格任务保留各自的单次读出状态。
- [独立复测设计](strict_retests.csv)选定 6 个已达 U 档的旧结构。原独立 FFT 对照有 3 个相符、3 个相差超过 0.005 dB。每个结构登记 12 个设定。该集合用于检验原结论的稳定性，不能外推为总体通过率。
- v4 的替换另需有 2026 最细档、完整登记、直导配对、同网格扰动、跨方法一致且版本漂移合格。重点件还需完成专门控制。标量 FFT 补齐的平面弧组只作为独立证据。
- PML 仅在测得相同计算窗口、边界种类和厚度后比较。可在 boundary_trace_comparison.csv 追踪相同位置的响应差。通过形状投影不能排除边界回返或复场相位累积。
- 旧版预报 72 个分数中，有两个区域留出集只覆盖子集。重新拟合与评分需等待预先冻结的标签齐备。完整留出数量和已有部分数量分列。工艺增量来自单变量局部标量计算。按 1024 路几何重新组合，未赋予制造容差和概率解释。

## 独立 FFT 直导的双偶对称校准

对居中的标量方芯基模、偶对称包层和吸收边界，直导参考在两轴反射下均为偶函数。半格点上的 160 × 160 全域离散可用 80 × 80 的正交 DCT-II 表示。四分之一截面的振幅乘 2 保持功率范数，输出再反射重建全域复场。每段的步数、末端余步和入口、出口引线保持原值。真实弯曲样品仍在双精度全域 FFT 上传播。

[五组校准](quarter_validation.csv)用当前全域原始结果逐项核对最长 56.6263 mm 的直导，比较模态复振幅、相位、功率和去嵌变化。另对短控制段比较完整出口复场。时间测量采用同一进程的 ABBA 或 BAAB 次序。[校准汇总](quarter_status.json)所列实测加速只适用于独立直导，整对加速为等时分配假设下的预计值。该试验不代表 RSoft GPU 速度。

2026-12-19 18:03:29 当地时间，已在原运行器全部退出后切换入口。仅 [已审核清单](quarter/revision_2/release.json) 中此前尚未启动的 332 批、345 个工艺计算由 numeric_worker_v2.py 读入。其他类型继续调用 [原始版本](quarter/revision_1/numeric_worker.py)。每个新版任务均复核输入、程序和参数哈希。若双偶对称检查失败，会保留诊断，并恢复原全域传播。

## 复现

物理求解只由上级 17_AUTOMATION 调度，同一任务 ID 只能有一组参数。*.queue.jsonl 是实际登记输入，*.pending.jsonl 为暂存，*.reserve.jsonl 为后备。把任务清单和各自工作目录一起保留。原 2020.03 工作树和原始输出路径分别由 prepare_migration.py 的 V、S 指明。旧目录保持只读。

- prepare_migration.py、restore_native.py 和 bpm_plan.py 负责输入归档与主设计。prepare_scaling.py 的速度比较只采纳进程专用配置文件设置线程数的运行。早期仅带命令行参数的运行保留为无控制组。
- extend_native.py、prepare_bc.py、prepare_cartesian_bc.py、prepare_qualified.py 生成补充实验。numeric_queue.py、prepare_phase.py、prepare_handoff.py 与 prepare_fabrication.py 分别准备独立传播、干预、交换入射场和工艺评估。带 worker 后缀的程序由调度器在指定工作目录中执行。
- reduce.py --incremental 由统一后处理钩子调用。无增量参数时重新生成汇总，复用已经核查的单次读数。原始哈希、网格审查、单因素对照和汇总分别见 reduce.py、aggregate.py、criteria.py 和 research_notes.py。所有脚本以自身路径寻址。请勿直接批量重启已完成的工作目录。
- phase_figures.py 绘制第 421 路的相位敏感性。fig_native.py 绘制网格和边界对照。fig_route.py、fig_power.py 生成 P6 的整路图。figures 中同时保存源表、600 dpi PNG、PDF、SVG 和低分辨率预览。图中只使用当时已复核的记录，实时表可能包含后续新增点。

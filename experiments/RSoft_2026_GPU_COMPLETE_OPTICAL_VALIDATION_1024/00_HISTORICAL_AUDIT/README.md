# 历史审计、未完成计划与版本复核

[947 条逐项映射](current_mapping_947.csv) ｜ [执行状态快照](CURRENT_947.json) ｜ [历史计划矩阵跟踪](scope/active_matrix_summary.csv) ｜ [原项目位置](source/original_roots.csv) ｜ [关键参数与出处](source/parameter_sources.csv) ｜ [P3、P4 激励变更](source/angle_revision_818.csv)

历史冻结数据库、停止标记、原始工程与输出均保留在原目录。这里保存审计、重算输入和新结果。本文中的数量按索引中的记录单位统计。队列引用、独立物理输入、原生进程、处理作业、配对和按观测量验收的数量不能直接相加。

## 947 条是怎样核出来的

| 记录层次 | 核对结果 | 证据 |
| --- | --- | --- |
| 停止记录 | 32 份，涵盖 1,733 个计划引用 | [逐队列核对](stopped_queues_rechecked.csv) |
| 去重后的计划目标 | 1,577 个，已有尝试 616 个、停止时在运行 14 个、未开始 947 个 | [逐目标审计](frozen_1577_audit.csv) |
| 停止时仍在运行 | 14 个计划内任务和另 1 个串行传播任务，均找到结束记录 | [终态复查](inflight_15_reconciled.csv) |
| 未启动部分 | 1,064 个队列引用对应 947 个目标，折合 946 个执行标识 | [冻结清单](frozen_947_audit.csv) |
| 本轮恢复 | 943 个独立作业标识，另有 1 条共用参考和 3 条旧版大小写别名 | [逐条交叉表](current_mapping_947.csv) |
| 输入一致性 | 944 个设计文件字节一致，其余 3 个仅为 PML 数字写法不同，947 条的规范化参数和辅助集一致 | [异常清单](current_mapping_exceptions.csv) |
| 依赖审计 | 1,514 条依赖边、279 条比较边，旧计划无环 | [依赖](frozen_dependencies.csv)、[比较](frozen_comparisons.csv) |

[冻结摘要](FREEZE_AUDIT.json) 列出分组。原 947 项包括 beam_mode 875、extremes 2、matched_history 26、oriented 20、exposure_checks 10、lab 7、exit_control 7。保留明确的重复性实验。原指令及输入规范归档于 legacy_specs_1577.jsonl.gz。对应的当前工作目录、作业 ID、状态和证据均在上表的逐条交叉表中。恢复映射已经建立，实际完成数和科学状态请按 [当前快照](CURRENT_947.json) 的时间读取。

## 查找清单之外的缺口

1. 十组原项目根目录全部定位。使用 [源文件索引](source/document_and_code.csv)、[关键说明](source/key_sources.csv)、[Phase 5 证据](source/phase5_evidence_162.csv)、[几何检查](source/original_geometry_checks.csv) 和 [历史任务状态](source/phase5_status_17.csv) 交叉查证。计划线索另在 scope/report_and_script_lookup.csv.gz，按原文件与行号定位。线索命中数不代表计算量。
2. [队列清点](QUEUE_REVIEW.json) 覆盖 116 个目录，另有顶层文件 4 个。共识别 63 份计划、70 个检查点、79 个日志。原冻结名单外有 84 个目录，含 41 份带原始计划的清单。[交叉核对](source/other_queue_crosswalk.csv) 将 1,877 个原设计引用归并为 960 个不同内容指纹。
3. [历史状态对照](scope/frozen_status_followup.csv) 与 [116 个目录后续](scope/queue_followup_116.csv) 给出处理去向。12 组独立计划矩阵保存于 [原始分母](scope/matrix_summary.csv)。原有条件、现有回读、尚缺值与附加科学判据分列于 [活动矩阵摘要](scope/active_matrix_summary.csv)，行级匹配详见 scope/active_matrix_rows.csv.gz。相同结构可能同时用于多个判据。
4. Phase 3 早期另有独立暂停清单。19 个批次中有 15 条待续行，展开为 60 个角色引用和 56 个独立请求。47 个有归档可直接复验，输入全部一致。原阶段和 Phase 2 共同覆盖 41 个，尚缺的 15 个包括旧 H700 边界对照与 7 对 FullWAVE。详见 [原队列](legacy_phase3/PAUSE_REPLAY.json)、[56 项对照](legacy_phase3/reconciliation_56.csv)、[迁移表](legacy_phase3/role_map_2026.csv) 与 [回读状态](legacy_phase3/STATUS.json)。
5. 工艺与波长应力旧计划共有 149,952 个角色匹配，旧版完成 139,912 个。缺失的 10,040 个逐条保存在 wave_missing_10040.csv.gz，分成 158 个数值批次，另设 3 个控制批次。[原始分母与指纹](WAVE_PLAN.json) 和 [控制点结果](wave_controls.csv) 分开登记。使用独立正向近似，不能当作原生 FDTD。
6. 方向变换及平面占用协议另有 13、43 个条件，外加 9 个名义参考。65 个角色中 2 个共用已有新输入，另外 63 个原生计算与 65 项后处理见 [清单](extra_native_manifest.csv)。[串扰恢复](xt_recovery_plan.csv) 对比原 22 个角色、缺失的 8 个旧协议输入、22 个更正输入和 16 个控制。Phase 5 B、I、K 的激励错配另有专门实验，见下节。

## 历史可用性与科学验收

[归档指纹](ARCHIVE_CHECK.json) 复验 8 组、308,954 条归档索引，指纹全部匹配。索引逻辑字节数为 159,294,663,158，包含同一内容在不同归档中的多次引用。

[失败回查](FAILURE_AUDIT.json) 从 4,901 条原生尝试中分离 [86 条标记记录](failures/native_flagged_86.csv)。再对 315 条非标准回执或需补查记录核对 1,323 份日志和回执，收录 [执行前中止](failures/prelaunch_18.csv) 与 [分类及补救证据](failures/all_nonstandard_receipts.csv)。异常退出、返回 0 但缺监视器、后续已补算以及通过单独证据复核分别保留。

| 检查 | 结果和限制 | 原始复算表 |
| --- | --- | --- |
| 直线及弯道 | 629 对基模、导模和窗口相对量与历史表的最大复算差均为 0 dB | [原生监视器回读](historical_pair_replay_629.csv) |
| 末端接收窗 | 16 项中找到 9 份可回读末场，9 份通过旧判据，6 份同时通过全部求积方式 | [末场检查](receiver_window_replay_9.csv) |
| 旧交叉角度 | 329 对原始结果含 320 对可沿用的历史记录。其余 8 对入射不足，1 对加时后联合检查失败。79 对录入的 FullWAVE 结果中 19 对基模三平面极差超过 0.005 dB | [329 对回读](crossing_329_raw_pair_replay.csv)、[历史可复用子集](crossing_320_reusable_pairs.csv)、[三平面检查](fullwave_three_plane_screen_79.csv) |
| 历史串行传播 | 35 对中 16 对满足局部背景余量，另 19 对未分辨。6 组接收站位比较中 3 组通过局部筛查 | [逐对](source/serial_pair_observations_35.csv)、[站位](source/serial_station_changes.csv) |
| 矢量模式 | 6 处截面 72 个模式共 504 份分量。由复场重建的轴向通量相对 L2 误差最高约 2.96 × 10⁻⁶，积分相对差最高约 2.01 × 10⁻⁷ | [独立通量检查](source/serial_fem_flux_72.csv) |
| 空间弯旧专项 | 189 组文件激励、581 的 10 组激励、12 组真实弯曲四联对照及 10 个额外升降工况重新回读。581 有 1 组入射未过。32 个折射率截面均通过几何核验 | [复算摘要](scope/SPATIAL_ADDITIONAL_REPLAY.json) |

这些核对说明历史值能否通过原协议重现。原数值一致不会自动消除误激励、孔径相交、模式基不正交、未收敛和背景未分辨等风险。

## 激励位置与文件作用域

[声明表](source/current_source_declarations.csv) 逐输入区分全局、局部、两者同时声明以及仅用于折射率输出的任务。[判据摘要](source/SOURCE_DECISIONS.json) 与 [需优先检查的读数](source/priority_launch_review.csv) 区分模式文件存在、回执匹配、入射功率达标与实际施加指定输入。

- 旧版指定横向文件的局部声明中有与其他输入产生完全相同原始输出的情形。[同输出对照](source/equal_raw_distinct_launch.csv) 和 [三组矢量见证](source/P5_global_vector_witnesses.csv) 比较整套分量、监视器及全局负对照。B 的斜入射与 I 的真实角度复核分别见 [B 清单](source/B_oblique_manifest.csv)、[I 清单](source/I_launch_plan_24.csv)。
- 60° 的 0.18 与 0.24 μm 两层对照表明，只在局部改变源位置不能证明实际位置发生改变。[源位干预](../08_CROSSING_ANGLE_RESEARCH/p1h_launch_z_effect.csv) 显示两档全局加局部同时改变后到达时间发生可测变化。该结果支持修正输入声明，其他几何仍须单独检查入射和端口。
- P3 与 P4 的 818 个输入角色包含 790 个 [全局加局部修订](../08_CROSSING_ANGLE_RESEARCH/launch_revision.csv)、18 个全局文件输入、8 个与基线完全一致的别名以及 2 个 225 μm 时间窗诊断。详见 [逐角色路径与哈希](source/angle_revision_818.csv)、[342 及 410 个逻辑节点映射](source/angle_plans_752.csv) 与 [汇总](source/ANGLE_REVISION.json)。修订的原生输入主要位于 ../08_CROSSING_ANGLE_RESEARCH/declared/，另有共用的 P1H 输入。旧目录和原物理键原样保留。原作业 ID 可能对应已修订的执行规范，引用时同时记录文件指纹。
- 225 μm 时间诊断依赖 150 μm 直接结果与 300 μm 延时结果。先逐列比较前 150 μm 的时间记录，再与历史 225 μm 采样轴比较。只有两者同时通过，才能把延时记录的前缀作为同口径 .tmn 时间诊断。该过程不产生独立 225 μm 原生解、复数 DFT 截面或绝对矢量功率。见 [依赖](time225/plan.json)。

## 跨项目引用

[补充计划审计](source/ANGLE_SUPPLEMENT.json) 对应 [P3 无固定工程的 72 项](source/P3_non_deck_144_roles.csv)、[126 组格点相位扰动](source/P3_shift_252_roles.csv)、[03 与 08 的独立几何对照](source/P3_external_geometry_checks_12.csv) 和 [P4 外借的 40 个短域条件](source/P4_external_contexts_40.csv)。同一对复场可支撑多个端口检查。只有匹配几何和源口径的原生任务可复用为同条件回读。

[当前依赖图](references/CURRENT_GRAPH.json) 按中央任务库核对当前命令、跨模块依赖和队列声明。动态产生的 incident.fld 在其上游尚未结束时保持待生成状态。[跨模块依赖](references/cross_section_edges.csv)、[当前输入字段](references/CURRENT_FIELD_REFERENCES.json) 与 [历史输入字段](references/HISTORICAL_FIELD_REFERENCES.json) 分开记录。

2,120 个历史打包输入中的 22,627 条模式或复场引用在打包目录内无法直接读取。[定位摘要](references/FIELD_RECOVERY.json) 与 references/recovered_field_locators.csv.gz 分别标明原工程及输出相同、仅设计与唯一辅助集相同、父场追溯、预备场固定及本轮同输入补证。只补定位，不回写历史目录。旧安装目录的示例另以 [前后变换与指纹](references/VENDOR_EXAMPLE.json) 复核。脚本与说明中的旧地址见 [重定向表](references/static_redirects.csv)。

## 重建审计表

在本目录使用 PowerShell。下列入口均只处理历史与新结果，不启动物理求解。

```powershell
python -B .\current_947.py
python -B .\scope_map.py
python -B .\angle_revision.py
python -B .\angle_supplement.py
python -B .\source_scope.py --current
python -B .\source_decision.py
python -B .\reference_audit.py --current
python -B .\phase3_report.py --verify
```

仅在重新取得原始归档或需要重新核对时，执行 verify_archive.py、source_inventory.py、reconcile_frozen.py、queue_reconciliation.py、historical_failures.py、historical_postprocess.py、historical_scope.py、crossing_replay.py、serial_replay.py、spatial_replay.py 和 phase3_pause.py。脚本中的原始位置依据 audit_common.py，复制项目后需保留原目录对应关系。参考文件分别通过 source_scope.py --history、source_decision.py --verify、reference_audit.py --history、cross_reference.py 和 reference_restore.py 重建。

本目录队列交给中央调度器管理。额外任务包括历史恢复、受控更正、显式参考及后处理，不能与 947 条映射直接合计。重新运行报告只改变新目录中的衍生表和摘要。

## 交叉角度的补充证据

[P3 与 P4 修订映射](source/angle_revision_818.csv)、[原 P3 无输入控制](source/P3_non_deck_144_roles.csv)、[网格相位](source/P3_shift_252_roles.csv) 与 [原 P4 外部对照](source/P4_external_contexts_40.csv) 均保留原角色。逐项旋转和复场复用见 [P3 补充说明](../08_CROSSING_ANGLE_RESEARCH/reconstructed/p1h_yaw/README.md)。

[600 条发射与时间角色映射](source/angle_launch_and_time_600.csv) 汇总 P1、P2、H、P4 小角及 H 延长组。P4 小角原 156 条的余量和状态见 [专表](source/P4_timing_156.csv)。入射窗、几何净空、孔径切过源面、波前到达及尾部波动各用不同证据，详见 [复核说明](../08_CROSSING_ANGLE_RESEARCH/reconstructed/p1h_arrival/README.md)。运行 angle_supplement.py 可更新上述角色对应的调度状态。

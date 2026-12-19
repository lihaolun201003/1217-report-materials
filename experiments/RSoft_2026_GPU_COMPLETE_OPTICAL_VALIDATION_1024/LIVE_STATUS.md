# 暂停快照

截至 2026-12-19T21:11:16+08:00，调度器已停止。此页固定于暂停时刻。

共登记 8,952 项。完成 3,093 项，暂停 24 项，未启动 5,718 项，失败 39 项，受阻或被替代 78 项。没有运行中的任务。

原生求解完成 1,091 项。全体任务中 15 项通过各自的收敛判据，1,412 项标为部分验证。完成数包含基准、导出、对照和后处理，不能用作研究完成率。

|队列|完成|暂停|未启动|失败|受阻或替代|总数|
|---|---:|---:|---:|---:|---:|---:|
|gpu|425|1|1545|7|68|2046|
|cpu|683|18|2704|7|10|3422|
|num|848|5|1062|6|0|1921|
|post|1137|0|407|19|0|1563|

## 暂停中的任务

原始任务日志保留挂起前最后一次写入的状态。此表与 [总台账](EXPERIMENT_STATUS.csv) 已扣除暂停期间的计时。暂停的任务不计为完成。

|任务|队列|求解器|暂停前墙钟时间 (s)|
|---|---|---|---:|
|pnx_raw_holdout_all_100|gpu|FullWAVE|155.63|
|board_nodes_Z2177_M_28|num|Independent|392.07|
|board_nodes_O2_F_28|num|Independent|336.55|
|board_nodes_Z1778_F_28|num|Independent|114.38|
|board_mix530_F_live|cpu|BeamPROP|243.01|
|cp_run_axial_0_50_F_Y_10000_off|cpu|BeamPROP|1159.8|
|p8_cG_x1|cpu|BeamPROP|309.42|
|bpm_whole_Z2177_697_F|cpu|BeamPROP|6383.24|
|bpm_whole_Z1778_118_F|cpu|BeamPROP|379.66|
|board_double_flux_M|num|Independent|167.32|
|bpm_device_6ea50494bf4209ca7a7e_Z|cpu|BeamPROP|6404.68|
|bpm_ruler_common_X|cpu|BeamPROP|6359.79|
|bpm_ruler_common_Z|cpu|BeamPROP|9885.8|
|p8_route699_G_D|num|Independent|2828.05|
|bpm_ruler_A_semiXU|cpu|BeamPROP|4146.19|
|bpm_sweep_s7ca1fcca6e1fF_M|cpu|BeamPROP|266.88|
|bpm_ruler_route_U|cpu|BeamPROP|653.88|
|bpm_whole_O1_610_F|cpu|BeamPROP|6375.71|
|bpm_efmix_F_minus_sed6a9b71b240F|cpu|BeamPROP|239.58|
|bpm_device_8239bd32f37e9082ec18_F|cpu|BeamPROP|449.87|
|bpm_device_8239bd32f37e9082ec18_U|cpu|BeamPROP|438.62|
|bpm_device_257a6c3728a32a0d14b5_F|cpu|BeamPROP|235.54|
|bpm_device_257a6c3728a32a0d14b5_U|cpu|BeamPROP|151.34|
|bpm_other_alt_Z1778_642D_F|cpu|BeamPROP|923.1|

[研究报告](FINAL_REPORT.md) · [原生台账](NATIVE_SIMULATION_LEDGER.csv) · [失败记录](FAILED_CASES.csv) · [余项](REMAINING_TASKS.csv)

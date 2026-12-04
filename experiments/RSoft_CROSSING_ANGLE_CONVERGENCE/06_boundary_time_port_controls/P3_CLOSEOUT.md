# P3 收尾与证据清单

**P3 按收缩范围收尾。** 现有数据足以证明若干配置下的输出对监视面及终止时间数值设定敏感。全角度收敛、阶梯误差大小及各因素归因保持待证。既有候选仅作为历史记录，本次收尾没有新增派发。

## 各组完成状态

| 组别 | 历史行 | 严格复用 | 独立原生完成 | 联合筛选未过 | 收尾未做 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 基准 | 24 | 20 | 0 | 0 | 4 |
| 平移 | 126 | 0 | 0 | 0 | 126 |
| 旋转 | 32 | 0 | 0 | 0 | 32 |
| 界面离散与材料导出 | 24 | 8 | 0 | 0 | 16 |
| 终止时间 | 27 | 0 | 1 | 1 | 26 |
| PML | 24 | 0 | 0 | 0 | 24 |
| 计算域 | 24 | 0 | 0 | 0 | 24 |
| 对称边界 | 11 | 0 | 0 | 0 | 11 |
| 端口 | 79 | 0 | 0 | 0 | 79 |
| **合计** | **371** | **28** | **1** | **1** | **342** |

28 条严格复用对应 20 组唯一 P0 配对，其中 8 条为同一自动共形基准的别名。平移和旋转只有预制及离线检查，材料实测、关闭共形消融、PML、域、完整域对称边界和新增端口采样均未取得独立原生配对。端口另外复用了 49 组已归档的 8/10/12 μm 抽取证据，列在历史端口报告和原生尝试索引中。49 组中的基准重合按尝试路径去重。 [逐条历史状态](p3_closeout_cases.csv) · [各组计数](p3_closeout_groups.csv) · [既有端口诊断](P3_ARCHIVED_PORT_SENSITIVITY.md)

## 可下结论的数值敏感性

- **端口。** 49 组既有配对中，11 组的三监视面基模跨度超过 0.005 dB。40°、0.24 μm 的跨度为 0.029589 dB。可分辨读数的跨面变化超过 1 dB 的有 P3 方向 11 组、P4 方向 2 组。六模只采 10 μm，外侧两面保持缺测。
- **时间。** 60°、0.24 μm 的 1.5 倍终止时间完成了匹配原生配对。两种时长在共有时段逐样本一致。固定等长终止窗下，8/10/12 μm 基模有符号差依次为 +0.006533、+0.001293、−0.005169 dB，10 μm 六模相对差为 +0.002067 dB。中心通过 0.005 dB，三面联合未通过。两个方向三面均低于条件分辨线，1 dB 筛选无法判定。 [终止时间原生验收](P3_TIME_60_G024_ACCEPTANCE.md)

这些证据覆盖本次主结论。无需为证明数值敏感性再补算，本次没有新候选。实际 Yee 采样坐标、界面离散及旋转激励等证据缺口随报告保留。P3 计算目录、候选派发文件及 P1 当前队列未改动。

## 归档和耗时

| 原生来源 | 唯一尝试 | 运行耗时合计 s | 计入 P3 独立计算 |
| --- | ---: | ---: | --- |
| P0 既有归档 | 56 | 23,552.496 | 否 |
| P1 既有归档 | 42 | 19,148.751 | 否 |
| P3 独立配对 | 2 | 381.343 | 是 |

耗时取各独立尝试 execution.json 的 time_s。同一尝试被基准、端口诊断或时间对照反复引用时只计一次，归档耗时为尝试用时之和。新 P3 两个角色为直参考 193.328 秒和交叉 188.015 秒。CSV 保存角色、证据用途、相对于逻辑根的尝试路径，以及执行记录、甲板、轨迹和日志的 SHA-256。P3 运行目录下核对到的 execution.json 共两份，均对应此完成配对。 [去重原生尝试索引](p3_closeout_attempts.csv)

| CSV 逻辑根 | 本机归档位置 |
| --- | --- |
| p0-history | Phase 3 历史目录下的 02_fullwave_convergence |
| p0-runs | <recovery-root>/rsoft-crossing-p0-native/runs |
| p0-benchmark | <recovery-root>/rsoft-crossing-p0-native/cpu_benchmark |
| p1-runs | P1 隔离工作树的 03_fullwave_angle_sweep/_p1_generated/native/runs |
| p3-native-runs | P3 隔离工作树的 05_grid_shift_rotation/_p3_native/runs |

从 P3 工作树根目录复核。脚本默认只读。同一组角色或时间标签的数值重算入口分别见两份专项报告。

~~~powershell
$p3 = 'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/06_boundary_time_port_controls'
$history = '<recovery-root>\Desktop\Graduation Project\experiments\RSoft_OPTICAL_VALIDATION_PHASE3'
$p0Native = '<recovery-root>\rsoft-crossing-p0-native'
$p1Runs = '<recovery-root>\rsoft-crossing-p1\experiments\RSoft_CROSSING_ANGLE_CONVERGENCE\03_fullwave_angle_sweep\_p1_generated\native\runs'
python -B "$p3/p3_closeout.py" --history $history --p0-native $p0Native --p1-runs $p1Runs
~~~

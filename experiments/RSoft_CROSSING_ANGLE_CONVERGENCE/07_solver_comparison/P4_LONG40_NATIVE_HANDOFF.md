# P4 40° 长域 FullWAVE 原生交接

> 已收尾。本文是历史交接，原生派发已关闭。见 [P4 存档复用与长域停发](P4_FINAL_CLOSEOUT.md)。

P1 分支快照 f8ac00b4f488f7b3e347beef28471b8fa6c297de 的 p1_scope.py 已读取 P4 清单，p1_stage_bridge.py 只提供 P3 角色桥接。p1_first_wave.py 的直接入口只接受 P1 短域矩阵，并使用该矩阵固定计算域的内存估算。P4 新增单角色 worker，复用冻结的 run_rsoft.run 及 Windows Job Object，供 P1 协调器在算例边界接入。P1 工作树、系统软件和已有原生输出均未改动，P4 未启动原生进程。

## 首个候选与实时门槛

| 角色 | 稳定 ID | 甲板 SHA-256 | 原生缓存目录键 |
|---|---|---|---|
| 匹配直参考 | fw_long_a40_g0.24_control | 7f1a2984524c455cfd9ecea0e5e9c646b33c2f2d79e87410bae409d5346e3c8c | 477a06f8ead06a2f |
| 交叉件 | fw_long_a40_g0.24_pair | 775bf9077d7f8e36282548f71d87e77030ba54ea09cfa4b2fdd4239fc86128ba | e54b603169b00aa3 |

两套甲板沿用 0.24 μm、x±50 μm、z±44 μm、y=0 对称面、2 μm PML、cT=414 μm 和主输出面 z=29.0144 μm。角色配置、36 个正交参考场和 FullWAVE/launcher 哈希逐一核验。短域 0.24/0.18 μm 是现有比较证据，与长域输入指纹不符，无法用于缓存命中。 [逐角色资源及输入指纹](p4_candidate_envelope.json)

单件估算 4,275,205,045 bytes，加 21% 原物理内存保留后，当前机器门槛为 7,815,484,260 bytes（约 7.28 GiB）。协调器最近报告 4.03 GiB。P4 dry-run 两次采到约 4.15 GiB，并观测到 FullWAVE/MPI 正在运行，两次检查均未通过。还须满足内存使用率 ≤75%、提交余量至少等于单件估算、磁盘≥1 GiB、CPU<85%、效率核 16–31 和两个原生根目录无暂停。许可由 P1 记录确认。真实预检在 P1 释放后、取得 P4 局部锁时以及原生启动前各检查适用门槛。

## 只读命令

```powershell
$p4 = '<recovery-root>\rsoft-crossing-p4\experiments\RSoft_CROSSING_ANGLE_CONVERGENCE\07_solver_comparison'
python -B "$p4/p4_long40_worker.py"
python -B "$p4/p4_long40_worker.py" --role pair
python -B "$p4/p4_long40_worker.py" --inspect --role control
python -B "$p4/p4_long40_worker.py" --reduce-pair
```

默认命令只核验两个预制输入之一并读取实时资源。返回的稳定任务键、工作脚本和候选清单 SHA 使用 LF 规范化。--inspect 只核对原生文件与验收依据。--reduce-pair 只读，需两角色均已通过端口验收。预制输入位于 prepared/dispatch/角色 ID。

## P1 桥接约定

下一次协调器可接入边界，复用现有 P3 的释放检查和进程管理方法，只有在无运行求解器且 dry-run 的 admission.eligible 与 case_dependencies_met 为真时才可释放一件。协调器保持 native_coordinator.lock 与既有 P1 native/queue.lock，写入自己的 _p1_generated/coordinator/p4_release.json，然后作为 p1_dispatch.py --run 或其 --coordinated --dispatch 的 p1_first_wave.py 子进程调用下面的角色入口。不得把单角色返回零当作已通过质量验收。P4 不直接变更 P1 桥接。协调器尚需接入这条调用路径。

```powershell
python -B "$p4/p4_long40_worker.py" --role control --coordinator-release
```

释放对象须精确包含以下字段。coordinator_pid 和 coordinator_created 取持有全局锁的实际 p1_dispatch.py 进程，创建时间为 psutil 的浮点秒。角色输入、工作脚本及候选清单的哈希从同次只读输出取值。

```json
{
  "schema": "p4-long40-worker-v1",
  "coordinator_pid": 12345,
  "coordinator_created": 1796350000.125,
  "native_licence_admitted": true,
  "job_id": "fw_long_a40_g0.24_control",
  "input_sha256": "<dry run input_sha256>",
  "stable_work_key": "<dry run stable_work_key>",
  "worker_sha256_normalized_lf": "<dry run worker_sha256_normalized_lf>",
  "envelope_sha256_normalized_lf": "<dry run envelope_sha256_normalized_lf>"
}
```

原生尝试在 P4 的 _p4_generated/native/runs/角色 ID/原生缓存键/attempt-时间戳 下独占写入。保留 execution.json、resource_trace.json、原生 stdout/stderr、log.txt、out.tmn、out.ptm、out.txt 及 success.json 的输出哈希。标志缺失、输出不全或哈希不符的旧尝试先复核，worker 不自动重跑。有效完成标志须匹配本角色甲板、求解器、参考场、选项、4 MPI 与实际效率核，原生日志须有时间步/网格/完成记录，64 列须按原生 CIndex 和掩码匹配。截止允许与目标相差不超过 P3 沿用的 0.6 μm，并分别验收两个尾窗、入射模式重叠和直通通量方向。返回码 3 是资源延期，4 是已有尝试待诊断。

原生完成但缺少端口证据时状态为 native_complete_needs_port_evidence。经复查后，在 P4 的 _p4_generated/native/quality/角色 ID.json 登记 job_id、trace_sha256、source_files_sha256、realized_ports、coordinate_tolerance_um、normal_tolerance_deg 及 verified。底层文件必须在本次 P4 原生根目录下，并提供实际采样中心和法向，不能以甲板坐标代替。verified 需逐项确认 realized_sample_grid_verified、aperture_and_other_core_clearance_verified、tm_launch_polarization_verified、oblique_input_leakage_accepted、native_flux_sign_verified、tail_stability_verified。realized_ports 键名为 P2、P3、P4、reflection、P1、P1_reference、P1_oblique_reference，每项填 point_xyz_um 与 normal_xyz。角度容差至多 1°，中心容差至多 0.125 μm。直参考返回 role_quality_pass 后方可按同一规程释放交叉件。

配对减算分别使用各原生角色的有效入射及匹配参考，对照实际网格、相同时间轴和两份实测采样面。P3/P4 按各自条件分辨线保留缺测。共同 TM 三模及绝对功率仍需要经校准的复 E/H 独立采集。

# RSoft 交叉角度与网格灵敏度

P0 已完成计算窗口，状态为 `READY_FOR_P1`。根目录 `experiment_matrix.csv` 记录全部 40 对交叉／直参考的状态。`simulation_manifest.json` 记录物理配置、执行参数及相对证据索引。原生场、原始运行日志和临时文件留在 Windows 的独立原生输出目录。

- [P0 交接与研究结果](P0_HANDOFF.md)
- [P0 任务规格](SPEC.md)
- [历史配置与复用核查](01_geometry_audit/HISTORICAL_REUSE.md)
- [原生 CPU 吞吐实测](04_mesh_convergence/P0_CPU_TUNING.md)
- [进度检查点](P0_CHECKPOINT.md)
- [去嵌结果及串扰分辨线](04_mesh_convergence/p0_native_observables.csv)
- [8/10/12 μm 直通监视面诊断](04_mesh_convergence/p0_through_plane_diagnostics.csv)
- [相邻网格筛选](04_mesh_convergence/p0_adjacent_mesh_checks.csv)、[已观测间距变化](04_mesh_convergence/p0_observed_mesh_changes.csv)、[新原生尝试与资源](04_mesh_convergence/p0_native_attempts.csv)
- [网格响应](figures/p0_mesh_response.pdf)、[同网格角度响应](figures/p0_matched_angle_response.pdf)、[角度–网格观测图](figures/p0_angle_mesh_matrix.pdf)
- [基模与六模差值图](figures/p0_modal_excess_difference.pdf)、[P3/P4 候选与条件分辨线](figures/p0_directional_resolution.pdf)、[共享主机采样](04_mesh_convergence/p0_shared_resources.csv)

## 本机复现

在独立工作树根目录运行 PowerShell。先将 `$p0Native`、`$phase3History`、`$rsoftInstall` 指向独立原生输出目录、只读 Phase 3 历史目录与已授权的 2020.03 安装目录。Phase 3 历史目录内需要 `00_baseline_audit/orthogonal_reference_fields/mode_*` 的 36 个参考场，校验值见清单。Python 需 numpy、psutil、pywin32 和 matplotlib。

```powershell
$p0 = 'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/04_mesh_convergence'
python -B "$p0/p0_run.py" --native-root $p0Native --history $phase3History --install $rsoftInstall --audit-history
python -B "$p0/p0_run.py" --native-root $p0Native --history $phase3History --install $rsoftInstall --cases a60_g0.18 a75_g0.18
python -B "$p0/p0_export.py" --native-root $p0Native
python -B "$p0/p0_verify.py" --native-root $p0Native --history $phase3History
```

省略 `--cases` 执行完整 P0 矩阵。原生结果和每例状态随完成写盘。重跑时按原生输出与输入指纹校验，有效结果直接复用。Windows 原生进程使用受限作业和低于正常的优先级。四个 MPI rank 共同计算一个算例，交叉和参考先后执行。默认每个失败的原生算例重试一次。历史归档目录只读。

本机用冻结 Phase 3 的 36 个源模场在独立目录运行其 vector_references.py，复算的 36 个正交参考场与清单 SHA-256 全部一致，功率 Gram 矩阵偏离单位矩阵的最大值约 2.22×10⁻¹⁵。复算时以独立目录作为该脚本 ROOT，准备 00_baseline_audit/reference_fields 与 01_fullwave_solver_audit。

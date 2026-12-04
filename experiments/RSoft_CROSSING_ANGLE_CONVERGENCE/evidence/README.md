# 原生证据和恢复

[历史提交清单](source_refs.json)和[逐文件来源表](history_import.csv)登记 P0–P4 和独立 Phase 5 快照。历史分支内同名文件如存在多个内容版本，以 P0 收尾为其公开主版本，其余有内容差异的版本归入 `historical/`。各制作人后续更新由 [独立补丁来源表](producer_overlays.csv)标识。保留来源分支原始提交历史。

[原生文件索引](native_file_inventory.csv)逐文件记录逻辑根、相对位置、字节数、原件 SHA256 和公开副本 SHA256。原生监视器、甲板和完整字段可依文件状态找回。公开日志和部分运行元数据以 `<recovery-root>` 代替本机用户目录。该副本和原件分别保留指纹。锁、临时进程痕迹和安装文件独立于科研证据。

| 逻辑根 | 本机位置相对约定 |
|---|---|
| p0 | `rsoft-crossing-p0-native/` |
| p1 | `rsoft-crossing-p1/experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/03_fullwave_angle_sweep/_p1_generated/` |
| p2 | `rsoft-crossing-p2/experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/02_beamprop_angle_sweep/native_local/` |
| p3 | `rsoft-crossing-p3/experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/05_grid_shift_rotation/_p3_native/` |
| p3-prepared | 同一 P3 工作树的 `05_grid_shift_rotation/prepared/` |
| p4-prepared | P4 工作树的 `07_solver_comparison/prepared/` |

复用的 Phase 3 原始运行另有旧库恢复位置以及 P0、P2 阶段各自的原生 SHA256。公开仓库包含 [P0 独立恢复台账](../04_mesh_convergence/finalization/p0_file_recovery_index.jsonl) 和 [P2 分享包与历史复用档案](../02_beamprop_angle_sweep/closeout_package/)。未发布的大型模场在本地原始档案逐文件保留。索引将原生文件与发布副本分别校验。

从仓库根运行以下读取验证。要同时核验原件，在命令末尾逐个附加 `--root ID=/path/to/archive-root`。

```text
python -B experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/scripts/native_archive.py --verify
python -B experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/scripts/build_manifest.py --verify
```

[原生执行记录](native_attempts.csv)区分成功、失败和缺少终态记录的尝试。相同求解器、角色、输入与监视器得到同一原生身份哈希。重复执行耗时仍为实际付出的计算时间。复用只保留其来源。[耗时摘要](native_runtime_summary.json)按有记录的求解器墙钟求和，并给出记录覆盖的时间窗口。部分 MPI 日志缺过程 CPU 秒，累计 CPU 仅反映明确有数据的记录。

P3 的跨库复验可传入 `p3_closeout.py --p3-runs`，由 P3 原始根提供 `runs/`。该参数用于完整原生日志与输入指纹核验。

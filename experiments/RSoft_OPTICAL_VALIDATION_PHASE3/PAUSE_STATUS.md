# RSoft Phase 3 暂停状态

已停止本项目的调度、重试和等待队列。停机后未发现本项目的求解器或 MPI 进程，2 秒整机 CPU 采样为 7.2%。

已完成 511 次原生执行，另有 7 次早期失败和 8 次本次中断。完成索引见 [completed_at_pause.csv](logs/completed_at_pause.csv)。中断算例保留原始工程、日志和本地中间数据。中断输出未用于规约。

## 中断算例

- a20_g0.24_6eb19a9836ae_control
- a90_g0.12_42f1b0667bf2_control
- a90_g0.15_4b1f9897062a_pair
- h250_g0.125_z1_p24_o0.5_BC_STBC_bend
- h350_g0.1_z1_p24_o0_BC_TBC_bend
- h450_g0.1_z1_p24_o0.5_BC_STBC_bend
- h450_g0.1_z1_p30_o0_BC_STBC_bend
- h700_g0.125_z1_p24_o0_BC_TBC_bend

## 手动恢复

收到下一步指令后，在实验目录确认 RSoft 版本和安装路径，再运行以下命令解除启动锁，并从 [pause_checkpoint.json](logs/pause_checkpoint.json) 选取单条所需命令。

    Remove-Item -LiteralPath ./PAUSED

例如，恢复本次中断的 90° 终止时间对照：

    python scripts/phase3_runs.py fw --angles 90 --grid .12 --ports 10 --half --modal --stop 150

待执行和中断批次均为文本记录。相同求解器版本和输入下，匹配缓存直接复用。升级版本后仍可使用已完成的数据，由于求解器二进制哈希发生变化，跨版本对照需按所选算例复核。中断算例从原工程重新求解，未验证可从临时场文件接续时间推进。

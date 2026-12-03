# P0 FullWAVE 吞吐实测

同一份 45°、0.24 μm 原生交叉／直参考输入用于测试。网格、自动时间步、终止时间、波导、端口、激励和提取口径固定。MPI 选项来自本机 FullWAVE 2020.03 手册 §7.D，使用既有授权安装。Windows 拓扑为 24 个物理核心（8 性能核、16 效率核）及 32 个逻辑处理器，物理内存约 15.7 GiB。

| 配置 | 配对耗时 s | 相对吞吐 | 系统平均 CPU | 单作业峰值提交内存 GiB |
|---|---:|---:|---:|---:|
| 原 4 MPI、效率核范围 | 270.266 | 1.00 倍 | 9.04% | 0.65 |
| 4 MPI、4 个性能核 | 285.406 | 0.95 倍 | 7.10% | 0.65 |
| 8 MPI、8 个性能核 | 364.703 | 0.74 倍 | 6.17% | 1.03 |
| 两个粗网格变体各 4 MPI，物理核分开 | 156.812 | 1.72 倍 | 10.02% | 各约 0.65 |

并发实测的原生运行重叠 91.97 秒。系统 CPU 峰值 19.2%，物理可用内存由约 6.13 GB 降至最低约 4.69 GB，磁盘空闲空间减少约 42.6 MB。作业提交内存、进程内存、磁盘 I/O、位于原生根目录下的证据路径见 JSON。4 核串行基线的参考算例有系统 CPU 样本。首轮指标提取在成功求解后退出，其进程 CPU 与 I/O 细项缺值。

串行 MPI 分区和受控粗网格并发均通过中心端口的光学等价筛选。45° 实测的中心 P3/P4 处于分辨线以下，其绝对串扰稳定性仍待覆盖可分辨的端口验证。4 MPI 的原配置是已测单算例最快配置。增加至 8 MPI 时吞吐下降，12 或更多 MPI 未派发。两路粗网格并发行进时仍未达到 80% CPU，继续以有效吞吐、内存和前台作业影响决定并发。

细网格继续单算例运行。0.24 μm 及更粗的独立 FullWAVE 原生变体可使用通过实测的双路方案，前提是两组物理核分开、余量检查通过且现场不存在其他 FullWAVE。生产资源压力上升时恢复串行。BeamPROP、FemSIM 或不同尺寸的 FullWAVE 矩阵需要各自实测，以上数据来自当前机器与指定负载。

90°、0.24 μm 的生产配对沿用该双路配置，约 142.797 秒，实际重叠 83.812 秒，系统 CPU 平均 9.68%、峰值 20.3%，可用物理内存最低约 4.75 GB。

在当前阶段的原生求解器自然结束后，于独立工作树根目录复现吞吐试验。变量沿用研究 README；脚本会核对原生进程和磁盘、内存余量。

```powershell
$p0 = 'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/04_mesh_convergence'
python -B "$p0/p0_cpu_bench.py" --native-root $p0Native --history $phase3History --install $rsoftInstall
python -B "$p0/p0_cpu_light_probe.py" --native-root $p0Native --history $phase3History --install $rsoftInstall
python -B "$p0/p0_run.py" --native-root $p0Native --history $phase3History --install $rsoftInstall --measured-cpu-profile --cases a60_g0.12 a75_g0.12
```

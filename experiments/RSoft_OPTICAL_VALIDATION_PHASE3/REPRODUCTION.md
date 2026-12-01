# 复现方法

## 环境

使用 Windows 与 RSoft 2020.03。脚本从 CAD 桌面快捷方式探测软件安装目录。BeamPROP 和 FullWAVE 已实际运行，FullWAVE 主任务使用四个本机 MPI rank。Python 需 NumPy、SciPy、Matplotlib 和 psutil。原生命令、求解输出、时间窗与网格信息见各算例目录。路径散列避免部分旧版程序超过 Windows 文件名长度。

标准全波对照把原生重叠与功率监视器拆开，并验证 Y 镜面对称。模式参考源位于 00_baseline_audit/reference_fields。原生本征场与派生正交基不同，运行记录保存实际输入的哈希。

## 关键命令

    python scripts/vector_references.py
    python scripts/phase3_runs.py fw --angles 45 --grid .18 --pad 20 --stop 120 --ports 10 12 14 --half --modal
    python scripts/phase3_runs.py fw --angles 90 --grid .15 --half --modal
    python scripts/phase3_runs.py fw --angles 90 --grid .12 .10 --half --modal --ports 10
    python scripts/phase3_runs.py fw --angles 45 --grid .18 --pad 20 --stop 120 --ports 12 --half --ortho
    python scripts/beamprop_normal_core.py --angles 45 --grid .175 .125 --order 0 1 2 3
    python scripts/beamprop_normal_core.py --angles 45 --grid .18 --index
    python scripts/convergence_runs.py --heights 350 450 --grid .10 --workers 1 --timeout 3000
    python scripts/real_crossing.py <冻结G4的routes_l3d.json> --grid .175 .125
    python scripts/reduce_phase3.py
    python scripts/reduce_sbend.py
    python scripts/compare_phase3.py
    python scripts/board_budget.py
    python scripts/write_reports.py

数值清单包含已购软件版本、原生命令、超时、运行时长、成功状态、可采集的进程资源及原始输出 SHA-256。缓存只在原始输入与输出哈希匹配的条件下命中。每次失败保留独立目录。

大型原始场文件保存在本地归档，解压到实验目录时应保持内部相对路径。MANIFEST.json 标记了归档文件与原生输出的字节数及校验哈希。已归档的大场输出也可由对应的 design.ind 与 execution.json 重建。

## 暂停后恢复

恢复阶段增加 pywin32。运行器在 Windows Job Object 内启动求解进程树，FullWAVE 和 BeamPROP 分别只占一个调度位。优先级、亲和性、主机占用及暂停策略见 [CPU 与内存记录](CPU_RESOURCE_REPORT.md)。

暂停前的输入和输出索引位于 logs/pause_checkpoint.json 与 logs/completed_at_pause.csv。新一次尝试与旧尝试使用独立目录。需要恢复时先核对 RSoft 2020.03 二进制 SHA-256，再移除实验根目录的 PAUSED。创建 PAUSED 会停止提交并中断当前尝试。

    python scripts/fullwave_port_fields.py --angle 45 --grid .30 --stop 145
    python scripts/fullwave_port_fields.py --angle 90 --grid .24 --stop 145
    python scripts/fullwave_port_fields.py --angle 45 --grid .22 --stop 150
    python scripts/fullwave_port_fields.py --angle 90 --grid .24 --stop 175 --periods 8
    python scripts/fullwave_port_fields.py --angle 90 --grid .18 --stop 160 --periods 8 --half --only control
    python scripts/reduce_port_fields.py
    python scripts/convergence_runs.py --heights 250 --grid .125 --offset .5 --workers 1 --timeout 4500
    python scripts/convergence_runs.py --heights 350 450 --grid .10 --boundary BC_TBC --workers 1 --timeout 4500
    python scripts/convergence_runs.py --heights 450 --grid .10 --offset .5 --workers 1 --timeout 4500
    python scripts/convergence_runs.py --heights 450 --grid .10 --pad 30 --workers 1 --timeout 4500
    python scripts/phase3_runs.py fw --angles 90 --grid .15 --ports 10 --stop 110 --half --modal --dt .0655 --retries 0
    python scripts/phase3_runs.py fw --angles 90 --grid .12 --ports 10 --stop 150 --half --modal --retries 0
    python scripts/phase3_runs.py fw --angles 45 --grid .10 --pad 18 --xpad 16 --ypad 8.5 --stop 120 --ports 12 --half --ortho --retries 0
    python scripts/phase3_runs.py fw --angles 45 --grid .12 --pad 18 --xpad 16 --ypad 8.5 --stop 120 --ports 12 --half --ortho --retries 0
    python scripts/phase3_runs.py fw --angles 45 --grid .12 --pad 18 --xpad 16 --ypad 8.5 --stop 120 --ports 12 --half --ortho --dt 0.05458333333333333 --retries 0
    python scripts/phase3_runs.py fw --angles 45 --grid .18 --pad 20 --stop 120 --ports 10 12 14 --half --modal --pml 3 --retries 0
    python scripts/fullwave_port_fields.py --reference-config logs/a45_g0.1_4cdfa237d83f_control_config.json --periods 8
    python scripts/real_crossing.py <冻结G4的routes_l3d.json> --events 8 256 36 --grid .25 .175
    python scripts/reduce_sbend.py
    python scripts/reduce_phase3.py
    python scripts/compare_phase3.py
    python scripts/board_budget.py
    python scripts/board_crossings.py
    python scripts/write_reports.py
    python scripts/resume_reports.py
    python scripts/figures_phase3.py

复场试验使用本机 FullWAVE 2020.03 手册第 5.B、5.C.7、5.F 及附录 D 的端口坐标、重叠监视器、DFT 和功率量纲。原生空间场和时间轨迹随算例发布。用于逐路场景的原生来源与工程插值端点在 CSV 中逐项列出。


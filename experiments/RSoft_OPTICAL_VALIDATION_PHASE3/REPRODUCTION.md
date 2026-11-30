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


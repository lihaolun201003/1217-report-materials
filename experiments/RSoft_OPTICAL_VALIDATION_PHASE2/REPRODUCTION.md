# Phase 2 复现说明

使用 Windows、RSoft 2020.03 和 Python 3.10+。Python 依赖 NumPy、SciPy、Matplotlib、psutil。RSoft 通过公共桌面快捷方式或环境变量 RSOFT_ROOT 定位。优先调用上一阶段的冻结模场和几何文件。可通过 RSOFT_PHASE1 指定原始本地实验归档，并运行 export_baseline.py 验证源清单与原始数据。仓库中的 reference_fields 保存实际使用的输入模场。

每个配对的 execution.json 列出设计文件、辅助输入文件哈希、求解命令、耗时、预期输出和返回码。success.json 只接受实际生成目标文件且通过执行检查的运行，用文件哈希支持续跑。MPI 探针以厂商附带案例验证本机两进程执行。MPI 运行的进程峰值字段由启动器采集，计算内存还需查原生日志中的估算。

```powershell
python scripts/convergence_runs.py --grid .35 .25 --workers 3
python scripts/convergence_runs.py --grid .20 --workers 2
python scripts/convergence_runs.py --heights 700 --grid .5
python scripts/convergence_runs.py --heights 150 200 250 300 350 400 450 700 --grid .175
python scripts/convergence_runs.py --heights 150 250 350 450 700 --grid .125 --timeout 1700
python scripts/convergence_runs.py --heights 700 --grid .125 --offset .5 --timeout 1700
python scripts/convergence_runs.py --heights 50 100 200 700 --grid .20 --step .5
python scripts/convergence_runs.py --heights 50 100 200 700 --grid .20 --pad 30
python scripts/convergence_runs.py --heights 50 100 200 700 --grid .20 --offset .5
python scripts/convergence_runs.py --heights 50 100 200 700 --grid .20 --boundary BC_TBC
python scripts/arc_index_audit.py
python scripts/crossing_runs.py wide --angles 5 5.153763 10 15 20 30 45 --grid .35 .25 .20 --workers 2
python scripts/crossing_runs.py fdtd --angles 90 --grid .18 --pad 18 --ypad 10 --pml 2 --stop 110 --ports 8 10 12 --modal
python scripts/crossing_runs.py fdtd --angles 90 --grid .15 --pad 18 --ypad 10 --pml 2 --stop 110 --ports 8 10 12 --modal --separate --only control
python scripts/crossing_runs.py fdtd --angles 90 --grid .15 --pad 18 --ypad 10 --pml 2 --stop 110 --ports 8 10 12 --modal --separate --only pair --mpi 4 --timeout 2000
python scripts/crossing_runs.py fdtd --angles 90 --grid .12 --pad 18 --ypad 10 --pml 2 --stop 110 --ports 8 10 12 --modal --separate --mpi 4 --timeout 2600
python scripts/crossing_runs.py fdtd --angles 45 --grid .18 --pad 20 --ypad 10 --pml 2 --stop 120 --ports 10 12 14 --modal --separate --only control
python scripts/crossing_runs.py fdtd --angles 45 --grid .18 --pad 20 --ypad 10 --pml 2 --stop 120 --ports 10 12 14 --modal --separate --only pair --mpi 4 --timeout 2000
python scripts/crossing_runs.py fdtd --angles 60 75 --grid .24 --pad 18 --ypad 10 --pml 2 --stop 145 --ports 10 --separate --mpi 2
python scripts/crossing_runs.py fdtd --angles 90 --grid .24 --pad 18 --ypad 10 --pml 2 --stop 100 --ports 10 --separate --mpi 2
python scripts/crossing_runs.py fdtd --angles 90 --grid .24 --pad 18 --ypad 10 --pml 3 --stop 100 --ports 10 --separate --mpi 2
python scripts/crossing_runs.py fdtd --angles 90 --grid .24 --pad 18 --ypad 10 --pml 2 --stop 145 --ports 10 --separate --mpi 2
python scripts/reduce_phase2.py
python scripts/reduce_crossings.py
python scripts/delivery.py
python scripts/write_reports.py
python scripts/verify_phase2.py
python scripts/package_phase2.py
```

实际执行的设置按原始日志为准。全波参数逐档运行，细网格应按空闲物理内存调整并行数量。大体积原始最终场和折射率截面留在本地实验目录，MANIFEST.json 的 in_repository 字段记录提交范围。S 弯复数场独立投影需要本地 out.fld，或者重新运行对应 .ind 和辅助模场。仓库包含原始端口输出、关键 CSV、图表和工程配置。

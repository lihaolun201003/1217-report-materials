# P2 BeamPROP 原生扫描与收敛

研究波长为 1.310 µm，芯层折射率为 1.5065，包层折射率为 1.5000。直波导截面为 7 × 7 µm，斜波导在实验室 X 截面的输入宽度取 7/cosθ µm，因此其实际法向宽度为 7 µm。几何、FemSIM 三空间模基底及基模入射沿用 `RSoft_OPTICAL_VALIDATION_PHASE3` 的法向修正版。基线采用 0.25 µm 横向网格、0.35 µm 传播步长、24 µm 窗口边缘余量、(2,2) Padé Direct 和简单透明边界。所有结果使用三维标量 BeamPROP。

0° 时两条中心线重合，四个独立端口不存在。每个正角度在输入和几何输出处将中心线横向拉开至 26 µm，传播长度为 52/tanθ µm。提取审计还记录实际监视采样处的中心间距，要求输出处至少 20 µm，输入斜端投影相对直端基模小于 10⁻⁶，交叉与直参考的入射基模重叠相对差小于 10⁻⁵。极小角度使用完整增长后的传播域。网格和角度取实际 µm 和度数。

交叉与直参考共享同一物理域、边界、离散、激励、端口投影和监视器。直参考的斜波导设为 `PROF_INACTIVE`，以同时量得 P3 的空白背景。两者各自用输入基模重叠归一化，附加插损为透射比之比的 −10 log₁₀。三导模口径为同一标量偏振的基模与两支高阶空间模；全矢量 FullWAVE 的绝对全导模校准仍有独立问题。正向 P3 候选值要求同时高于空白和末端区间功率变化 10 dB。P4 和反射在当前前向计算中不可获得。平面总功率监视器保留为诊断量。

## 文件

- `p2_queue.csv` 含基础角度、峰值邻域和单因素控制的状态、两份原生证据相对路径与文件 SHA-256。
- `beamprop_baseline_native.csv`、`beamprop_peak_neighbors_native.csv` 与 `beamprop_convergence_native.csv` 含配对核验通过的数值结果。基础表按真实角度排序。
- `beamprop_runtime_resources.csv` 含 Windows Job Object 进程树 CPU 时间、峰值提交量、峰值工作集、墙钟耗时及主机资源样本。新算例用 `idle` 优先级，续跑若识别到 P0 的专用亲和集合则使用其余逻辑 CPU。
- `p2_status.json` 是由可核验原生证据生成的状态快照。图件来自同目录 CSV，并标注 P3 候选或条件门槛。
- `native_local/` 原始目录里的设计、监视文件、原生日志和运行记录可单独归档。文件场、临时模式输入和 solver stdout/stderr 默认保留本机。复用的标量模态输入位于 Phase 3 基线审计目录。

## 运行与恢复

在 P2 worktree 根目录使用现有合法 RSoft 2020.03 安装和 Python 3.10（NumPy、psutil、pywin32、Matplotlib）。

```powershell
$step = 'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/02_beamprop_angle_sweep'
python -B "$step/run_p2.py" --rsoft-root "$env:RSOFT_ROOT"
python -B "$step/export_p2.py"
```

`--pilot` 只运行 39° 直参考，`--inventory` 只校验已存证据。P2 阶段目录中的运行锁由 Windows 持有，进程退出时自动释放。P2 阶段目录的 `PAUSED` 可暂停 P2。`dispatch_status.json` 记录资源延后原因。移除操作者的暂停标记后重新执行同一续跑命令。仅需特定补测时，将 `P2_QUEUE_PHASE` 设为 `baseline`、`peak` 或 `small`。阶段正常续跑时清除该临时环境变量。每个算例只在原生结束记录、成功退出和监视器检查都通过之后生成完成指针。历史证据要求同一 solver 二进制、设计、选项和模式输入的哈希；增量开始前复核已归档的 `out.mon` 哈希。

网格与传播步长覆盖任务书给出的八级和六级，按代表角分组独立改变单个参数。另设 X/Y 同步网格偏移、宽窗口、全透明边界和 Padé 对照，以及峰值左右邻域的配对细化。0.75° 和 2° 的大幅峰值候选增加原生角度补点及单因素横向网格或传播步长复核。0.005 dB 和 1 dB 是变化容限；相邻两次近似相等只可作为局部数值观察。

同机 P0 可用独立 CPU 亲和集合时，经实测验证许可和资源后可将本地 worker_limit.local 写为 2。运行时逐批检查主机物理内存、提交余量、CPU 压力和可用亲和集合，并在余量不足时使用单例。默认单例。

一次受保护的空闲主机重试可使用环境变量 P2_IDLE_HOST_RETRY=1。该复核依据最后一项原生作业的实测提交量。它要求连续采样中无 FullWAVE 活动，并同时满足至少 3.5 GiB 的物理可用量和 1.75 GiB 的提交余量。FullWAVE 恢复时立即停止此重试。普通续跑沿用原共享门槛。

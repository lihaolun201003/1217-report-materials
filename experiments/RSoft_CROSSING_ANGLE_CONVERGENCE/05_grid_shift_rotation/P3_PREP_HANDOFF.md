# P3 准备交接

**P3_PREPARED_NATIVE_HELD**。本批只核对已归档证据并离线构造输入。P3 新增原生算例为零。原生派发须等根线程确认结束与 P1 冲突的计算窗口。

## 比较基线与首批

P0 固定于 a126185ffbc610d494368a7a914739bc673230d7，P1 固定于 ed8c7409e2b86be7aedcee75f1f8d30ec44fa673。以 45°、60°、75°、90° 为锚点，分别使用 0.24 和 0.18 μm 独立基线。P1 的 55°、57.5°、60°、62.5°、65° 在两档网格下基模、六模相对插损均逐点降低。60° 的 0.24 μm 基模/六模为 0.079161/0.074534 dB，0.18 μm 为 0.036043/0.034554 dB。两档的 57.5° 到 60° 基模差约 −0.003245 和 −0.001512 dB，可用于比较灵敏度，极值证据仍为 C 类。 [P1 邻域快照](p3_p1_neighborhood.csv)

首批在 60°、0.24 μm 对照 P0 基线，先排 1.5 倍终止时间和三组半格平移，再排 4 μm PML 和约 1.25 倍域。随后用 0.18 μm 作相同的六对配对。矩阵分别标示 first_024 与 confirm_018。再依据实测选择各方向四相位、其余锚点及较细网格。可先用 P0 归档的 8/10/12 μm 基模对照。60° 两档的最大跨度约 0.00273/0.00247 dB，45°、0.10 μm 约 0.00575 dB。 [平移及旋转矩阵](p3_grid_rotation_matrix.csv) · [其他独立控制矩阵](../06_boundary_time_port_controls/p3_boundary_time_port_matrix.csv) · [P0 监视面复核](../04_mesh_convergence/p0_through_plane_diagnostics.csv)

两表共 328 个不同条件，表间共用 P0 父基线。每个父基线代表零平移、零旋转、1 倍时间、2 μm PML、1 倍域、10 μm 六模中心面、16 μm 方孔径和 y=0 TM 对称半域。deck_prepared 表示可离线构造甲板。rotation_port_unverified、disable_switch_unverified、export_pending 和 offline_after_phasors 对应原生旋转端口、禁用共形开关、实际材料导出和复场采集仍待落实。

## 几何与网格

- x、z 为交叉平面的横向坐标，y 为芯层高度方向。每轴取 0、0.25、0.5、0.75 格和全部组合。请求移动计算域的两个轴以获得相对网格相位，波导、源和端口留在原世界坐标。由于有限域边界同步移动至多 0.75 格，首例须从实际网格或材料样本复核相位、cΔt、源面与采样点。若相位被吸附或所得变化接近 0.005 dB，先建立独立扩域对照，再以该域的零相移作为对照重新测试。
- 整体绕 +y 轴旋转。描述接口给出变换后两臂轴、源位置、传播方向、TM 偏振基、E/H 旋转、监视位置与法向，以及匹配参考。FullWAVE 2020.03 手册 §4.C.4（PDF 页 56–57）区分设置激励面和启用 Tilt，§4.H.3（页 68）说明主方向在角度分界处可切换。先验证原生导模激励位置、相位斜率、方向、偏振、基模重叠及各端口采样轴和通量号，特别核对 45° 分界和直参考。随后在域加宽时检验不同出射方向与 PML 的作用。几何与通量等价的非原生测试已经完成，原生旋转端口仍未验证。
- 导出交叉、仅直通臂、仅斜臂三组实际材料切片，保存源文件、坐标、版本、操作和哈希。同一采样配置覆盖 x,z∈[-17,17] μm、y∈[-5,5] μm。若将 CAD 半域材料镜像补全，根据几何材料对称性延拓并记录原坐标。将样本整理为 NPZ，字段为 x,y,z,pair_n,straight_n,cross_n，数组形状 (nx,ny,nz)。提供 JSON，包含 source（rsoft_cad_index 或 fullwave_yee_material）、description、case_id、exporter_version、quantities、raw_sha256、samples_sha256。Yee 系数如果按场分量导出，应分量各自注册，保留原始介电系数及采样格。
- p3_geometry.py 在 ±10 μm 的共同 xz 窗口统计等效并集体积、按三份材料场包含排除后的重叠体积、半对比法向宽、等效法向宽与面积、过渡格，保留切片数据用于观察阶梯结构。解析重叠体积为 7³/sinθ μm³。CAD 材料切面参照 FullWAVE 2020.03 手册的 Display Material Profile 教程（PDF 页 176–178、185）。Phase 3 曾通过 BeamPROP CAD 得到材料栅格样本。当前还需确认能否导出 FullWAVE 各 Yee 介电系数，CAD 样本按 CAD 几何离散证据归档。
- FullWAVE 2020.03 手册 §3.D、§6.A.2（PDF 页 33、106）确认适用时自动采用共形亚网格处理。手册核查尚未确认逐例关闭方法或本结构上的各分量效果。关闭条件保留未确认。锁文件记录两本本机手册的 SHA-256。

## 复现与续跑

从 <recovery-root>\rsoft-crossing-p3 运行。以下只读归档或离线生成，预制输入放在工作树内忽略目录。

~~~powershell
$p3 = 'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/05_grid_shift_rotation'
$history = '<recovery-root>\Desktop\Graduation Project\experiments\RSoft_OPTICAL_VALIDATION_PHASE3'
$p0Native = '<recovery-root>\rsoft-crossing-p0-native'
$install = 'C:\Synopsys\PhotonicSolutions\2020.03\RSoft'
python -B "$p3/p3_verify.py" --history $history --p0-native $p0Native --install $install
python -B "$p3/p3_prepare.py" --describe a60_g0.24_yaw_22.5
python -B "$p3/p3_prepare.py" --prepare a60_g0.24_shift_x0.5_z0 --out "$p3/prepared/a60_g0.24_shift_x0.5_z0"
python -B "$p3/p3_geometry.py" --angle 60 --yaw 22.5 --grid 0.18
~~~

预制操作核查锁版本，现有文件有相同哈希才复用，两份甲板落盘后才生成 prepared.json。脚本没有原生派发接口。交接计算窗口后检查当前原生活动、物理可用内存、提交余量和磁盘，沿用 P0/P1 单算例 4 MPI、效率核 16–31、每 rank 1 线程。按实际 PML、计算域和对称范围重估格点和峰值内存。按实际时间步数重新估计长时间组开销。有资源不足就记录延期并保留参数。

为 P3 设独立原生证据根。每次尝试归档 pair/control 甲板和辅助场哈希、资源记录、输入参数、原生输出及哈希、日志、cT、cΔt、实际格点、端口采样和提取版本。从 prepared 进入 running 后逐角色验收，只有两边验收通过才标识 verified。中断后先核查同一角色是否已留下完整原生证据，再补跑缺项。延迟重试使用新的尝试目录，保留失败原因。当端口、cΔt 或实测几何未通过预检，把结果记为质量失败或因素耦合，按相同条件诊断。 [独立控制规程](../06_boundary_time_port_controls/README.md)

离线核验构造了 512 份甲板，16 份 P0 基准输入哈希一致。另复核 80 个 P0 归档文件、两份可执行文件、36 份参考场、40 行 P1 快照、20 组旋转几何与通量等价、3 组合成材料栅格。60°、0.18 μm 的旧原生轨迹按固定窗口复算为 0.0360434429 dB / 0.0345540404 dB。 [配置锁](p3_config_lock.json) · [离线核验](p3_prep_checks.json)

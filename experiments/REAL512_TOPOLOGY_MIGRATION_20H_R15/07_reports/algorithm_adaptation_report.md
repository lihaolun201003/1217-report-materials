# 1130 算法继承与 512 接入

以 1130 的 `8c753955674958172792ae50ba9fdd66ea056739` 提交为代码及验收依据。实际导入该提交 G7 配套的 `code_snapshot/four_side_1024`。读取冷启动的已验收 20 高度 profile。源历史代码和 1024 输出保存在原位置。

| 历史模块 | 与本实验的连接 |
|---|---|
| `COLD_START_20_HEIGHT_1024` 和 `coldstart20/bootstrap.py` | 在导入路由模块之前安装 20 高度。转接 profile 与测量文件继续沿用原层号。取消旧驱动对 1024 连接文件、368 路人工 U 型以及各类别数量的入口依赖。 |
| `fslw/ports.py` | 调用原 MPO 端口生成器，按输出 Y 物理排序冻结 W/E 的两行端口，保留 CAD 的有序源/目标。 |
| `nonc4/assign_opt.py` 与 `g5/layer_solver.py` | E2 调用原多重启图分割。随后套用同一 Metropolis 换层/降温机制并增量维护邻居代价，将严格 D56 失败对作为几何冲突，五种子并行。G5 图着色代码用于对照审查，其原 45° 冲突前提没有进入本实验。 |
| `geometry.py`、`layer2d.py`、`g6/geometry.py` | 复用精确圆角和直线/圆弧基元。E1 追加 G6 对边短 S、Z 弯和组合圆弧候选。E2 用自由角圆角构造平段，并复用 G6 的 3D 端口扇出装配。 |
| `fsd25d/path3d.py`、`native3d/transition.py`、`native3d/excursion2.py` | 用原解析双圆弧升降段装配真实 3D 路径，E3 从实际事件的弧长位置选择两个直线锚点，允许中间平台跨越原来的圆弧。 |
| `xyzrouter/local_reroute.py`、`xyzrouter/optimizer.py`（G1/G2/G3）和 `g4/joint_world.py` | 审查原候选优先级、3D 世界检查及原子替换。新驱动在真实 512 路邻居集合动态选择热点，借用原 World 的 ignore/restore/replace 和局部增量审计。旧的 1024 专用 warm start、人工分组和整批 ALNS 驱动没有直接运行。 |
| `g6/geometry.py`、`g7/sa.py`、`g7/frozen.py` | E4 复用 G6 生成器和 G7 的候选池、真实同层事件增量、Metropolis 和 best checkpoint 模式。在原 G7 主体段冻结策略基础上，允许改动原 Native3D 身体平段内的小窗口，端点位姿、原 lead 和全部升降段冻结。保留 G7 固定结构原则，按 512 路端口和 E3 实物几何扩展冻结比较。 |
| `native3d/validate_native3d.py`、`reheight21/validate21.py`、`fslw/validate_fslw.py` | 独立进程重读导出，复用原连续性、曲率、厚度边界、玻璃中心线边界、World/self 检查、严格 D56 和过渡最小距离扫描。 |
| `g5/validate_g5_angle.py` | 独立解析线弧求交用于复算同层事件，交叉角按原 D56 真横穿口径。将变高段投影为其真实 XY 直线，按双圆弧公式在交点复算 Z，跨高投影事件另计。 |

## 物理与验收参数差异

- 旧模型接口 0.000/0.500 mm 与 21 高度模型均不用于本实验。20 高度配置为 +0.025/+0.525 mm 接口层，18 个主体层，删除旧高度号 19。20 高度中高度号 20 对应 −0.025 mm。
- 用户规格以 R15 为下限。旧脚本用等号检查某些已冻结平面圆弧。适配器对平面圆弧使用原容差下的半径下限，对真实升降维持原 R15 双圆弧判据及采样曲率检查。
- 近切接触仍按 D56 原有的 5° 真横穿判定拒绝。45° 来自后续 G5–G7 单独工况，这里仅报告角度分布。
- E2 初始层域采用两端的分隔带避免同列端口升降互扰。这是本次计算预算下的候选约束。E3 局部主体和重分层候选从可用物理层尝试跨带，经原净距验证放行。两接口共享高度的所有可能组合未穷尽。
- 验证规模和连接标识来自冻结 CSV。E1 显式覆盖 512 个 ID 的成功/失败分区。最小值以工程中心线口径报告，已有合法交叉窗口只在同高度适用。生成结果以精确线/圆弧及完整解析双圆弧参数导出。

算法来源见 [1130 冻结快照](https://github.com/lihaolun201003/1130-report-materials/tree/8c753955674958172792ae50ba9fdd66ea056739/experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/01_algorithm/code_snapshot) 和 [20 高度独立验证报告](https://github.com/lihaolun201003/1130-report-materials/blob/8c753955674958172792ae50ba9fdd66ea056739/experiments/COLD_START_20_HEIGHT_1024/12_reports/validator_report.md)。

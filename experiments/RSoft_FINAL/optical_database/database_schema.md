# RSoft 7 μm 光学性能数据库 v1.0

版本为 `RSoft_7um_1310nm_OpticalDB_v1.0`。CSV 为 UTF-8，第一行为字段名。JSON 为 UTF-8，缺失数值采用 `null`。CSV 空格位表示缺失字段；数值 0 保留其观测或结构含义。CSV 中的布尔值为 `True` 或 `False`。数据库采用名义 1310 nm 波长、法向 7×7 μm 阶跃芯区、芯区折射率 1.5065 和包层折射率 1.5000。布线芯区占用约束和实际中心线间距须由布线几何单独解释。

## 表与主键

| 文件 | 主键或组织 | 数值口径 |
|---|---|---|
| `material_parameters.json` | 冻结配置 | 名义材料参数及研究设计配置 |
| `mode_properties.csv` | `basis, configuration, mode_index` | FemSIM 有效折射率及模场指标。基准含六个矢量态和三个弱导标量空间模 |
| `propagation_loss.json` | 名义模型和直波导控制序列 | `alpha_db_per_cm` 为输入。配对拟合为输入验证，拟合残差为数值量 |
| `planar_bending_loss.csv` | `radius_mm, angle_deg` | `max_abs_computed_db_per_cm` 和 `max_abs_computed_arc_db` 为虚部观测包络 |
| `local_mode_mismatch.csv` | `junction` | R15 接头的基模子空间平均保留功率及 `mismatch_db` |
| `s_bend_loss_final.csv` | `height_um` | `lfund_db`、`lguided_db` 各有独立观测差。R15 完整双圆弧 |
| `crossing_loss_final.csv` | `angle_deg, mode_scope` | 21 个目标角度。每角两条配对附加插损记录 |
| `crossing_crosstalk_final.csv` | `angle_deg, mode_scope, direction` | 21 个目标角度。每角四条独立方向和模式口径记录 |
| `crossing_crosstalk_selection.json` | 每项的 `key` 为角度、模式口径和方向 | Phase 4 原生选择节点。最终查询限制在 5–90°，未分辨节点阻断插值 |
| `parallel_coupling.csv` | `center_spacing_um, method, case` | FemSIM 超模分裂与标量格林重叠分行。耦合系数 κ 的单位为 μm⁻¹ |
| `interlayer_coupling.csv` | 按 `method` 区分数据子表 | 垂直中心间距的模型扫点、50 μm 直接分辨记录、投影交叉和升降邻接诊断 |
| `real_curvature_crossing.csv` | `evidence_phase, event_id, grid_um, scope` | 同角曲线与直线配对。差值为曲线减直线，局部源方向为 G4 A 侧 |
| `database_manifest.json` | 相对文件路径 | 冻结载荷及输入表的 SHA256，各自使用文件原始字节 |

`fund` 为基模。BeamPROP 的 `guided` 为同一偏振下的三个标量导模空间分量。FullWAVE 的 `guided` 附加插损为配对相对六模重叠场景。全导模绝对功率的校准欠缺，对应方向串扰保留缺失。

CSV 公共字段 `data_version`、`wavelength_nm`、`normal_core_um`、`core_index`、`cladding_index` 固定适用配置。`source` 指向输出表或原生运行目录，复合来源以 ` | ` 分隔。`method`、`unit` 和 `applicability` 记录读数方法、单位和有效范围。`precision_state`、`record_type` 和 `validity` 分别表示精度判断、来源类别和使用状态。带单位后缀的字段以该后缀为准。串扰 `reported_power` 和 `background_power` 为配置诊断功率比，`value_db` 为合格候选读数，`resolution_db` 为条件分辨线。相邻插值行可能只有插值功率，没有独立的原始配置背景。

## 数据状态

| 精度状态 | 可用范围 |
|---|---|
| A | 达到来源研究设定的数值控制 |
| B | 有限精度候选或明确标记的工程估计 |
| C | 有独立证据的严格上界。Phase 4 最终串扰表无该类实例 |
| D | 当前计算配置低于分辨能力。可保留条件分辨线、噪声读数或观测包络 |
| E | 缺少合格数据 |

`record_type` 分别编码 `native_simulation`、`native_solve_derived`、`derived`、`interpolated_estimate`、`engineering_model`、`resolution_line`、`resolution_envelope`、`strict_upper_bound`、`nominal_input` 和 `missing`。`validity` 保留当前用法，涵盖 `applicable`、`candidate`、`resolution_only`、`envelope_only`、`bound_only`、`diagnostic_only`、`missing` 以及选择节点的两种插值状态。局部模场重叠留作诊断，完整升降损耗已经包含可在配对计算中观测的内部效应。

## 查询规则

- 圆弧半径支点为 5、10、15、20、25、30、40、50 mm。表内 5 和 10 mm 为诊断。设计入口要求半径至少 15 mm。支点之间沿用 Phase 4 的较大相邻单位长度包络，外侧无外推。
- 完整 R15 双圆弧按冻结高度查询。无匹配高度或半径时结果缺失。
- 插损在相邻有效 dB 支点间插值，间距至多 15°。串扰在相同求解器的相邻定向有效节点间以线性功率插值，间距至多 12.5°。未分辨节点、反向数据缺口和求解器变化阻断相应插值。查询结果记录是否采用工程代理。
- G4 的实际事件修正限定于资格合格的配对、已核对的角度及曲率和 A 到 B 方向。事件 581 有两组网格，满足局部工程候选筛选。相近的同号浅角圆弧情况可引用其敏感度幅度作为压力场景。其余未配对曲率仅保留代理或缺失状态。
- 平行耦合沿用等同导波结构、同相向传播、理想相位匹配的标量功率模型及 κ 对数插值，中心间距适用 10–100 μm。较大间距的系数是场重叠计算，50 μm 的 FemSIM 直接分裂仍低于其分辨能力。

观测差和压力区间是数值敏感度描述。单配置插损的原始灵敏度字段可写 0，查询将缺少跨设置对照的该值返回为未知。Phase 4 压力区间计算保留该阶段的数值规则和回退假设。数据库中的名义 α 没有实测材料不确定度。

## 完整性

`database_manifest.json` 自身由 FINAL 总清单记录。冻结脚本使用 Phase 1、3、4 的既有结果，Phase 3 的升降行保留其 Phase 2 继承路径。Phase 1 工作目录若位于本地 `仿真/`，归档清单仍使用仓库中规范的 `experiments/` 来源相对路径。

# 11　整板损耗、真实近邻与串扰

先看 [板级结论](BOARD_REPORT.md) 和 [数据索引](board_catalog.csv)。后者可直接供 v4.0 数据库导入。表中 path 相对本轮 1024 实验根目录，sha256 逐文件核验。每次发布时在 jobs/catalog_*/ 保存不可变的同版快照。

## 建议阅读顺序

|需要核对的问题|数据入口|可支持的结论|
|---|---|---|
|逐版损耗、风险与排序|[11 板总表](jobs/release_01/BOARD_COMPARISON.csv) · [55 组板间差](jobs/release_01/BOARD_DELTAS.csv)|标称预算和条件压力分别比较|
|逐通道成本|[候选部件门控](jobs/overlay_02/candidate_gate.csv) · [逐路预算](jobs/overlay_02/v4_per_route.csv.gz) · [连续模型](jobs/continuous/continuous_routes.csv.gz)|分基模、三导模及模型偏差|
|每项物理证据的覆盖|[有向矩阵登记](jobs/release_01/CROSSTALK_COVERAGE.csv) · [受扰端表](jobs/release_01/RECEIVERS.csv.gz)|查询每个模型覆盖的通道和未分辨数|
|用户指定的 14 个通道对|[几何复核](jobs/targets/directed_14.csv) · [分层结果](jobs/release_01/PRIORITY_14.csv) · [原始轨迹](jobs/targets/routes_analytic.json)|分离最小距、共行区间和方向|
|模式转换与真实结构|[前程复幅](jobs/states28/incident.csv) · [复传递](jobs/structure_v1/mode_transfer.npz) · [入口与后程修正](jobs/structure_v1/real_structure_corrections.csv)|实际入射、重置基模、模间干涉、受扰后程|
|O2 387 与 396|[同向场抵达另一输入端](jobs/counter_sem/wrong_terminal.csv) · [反向标架](jobs/reverse/port_transfer.npz)|标明 IN→IN 和用户关心的 IN→OUT|
|非平行与三路以上邻近|[非平行区域](jobs/angle_audit/summary.csv) · [沿程敏感性](jobs/skew_v1/summary.csv) · [直段多芯](jobs/cluster_evolve/cluster_summary.csv)|诊断投影选择、相位抵消及同时接近|
|压力核与未知相位|[独立核](jobs/sem_press_compare/SEM_PRESSURE.csv) · [尾项试验](jobs/radial_sensitivity_1/tail_choices.csv) · [相位抽样](jobs/radial_sensitivity_1/random_phase.csv)|评估固定假设改变时排名是否稳定|
|近邻方向与极性|[有符号奇模](SIGNED_DIRECTION.md) · [两板共同覆盖](jobs/signed_summary_01/common.csv) · [极性](jobs/signed_gauge/overlap.csv)|识别对统计集合和模态方向敏感的局部排序|
|沿程积分与峰值来源|[逐点模态方法](NODAL_METHOD.md) · [两板差值](jobs/trace_summary_02/contrasts.csv) · [32 个真实方向](jobs/curve_review_03/pivots.csv)|区分集合变化、角度相位及前后程演化|
|有限端面与空白|[530 余量](FINITE_WINDOW.md) · [两个有限直段交域](FINITE_SLAB.md) · [直弧接缝](CURVED_FACES.md)|区分体积分、端面重叠、模板残差、额外场与物理端口|
|图件|[完整图件索引](board_figures.csv) · [图件来源与脚本](board_figure_data.csv)|PDF、600 dpi PNG 和低分辨率预览分开保存|

## 对象与方向

板编号和 route_id 共同定位通道。Z1778 与 O0 另经文件哈希核实。未按编号把 O2 的轨迹替换为旧板。波导中心线采用原版图三维坐标，长度表按列名区分 mm 和 µm。所有版图工作波长为 1.31 µm，方芯边长为 7 µm，芯、包层折射率为 1.5065、1.5。

沿各路输入到输出的弧长定义正向。局部 X、Y 和切向量组成右手标架。直段计算的横向偏置定义为目标中心减源中心，在源标架中投影。角度 0° 对应同向，180° 对应反向。反向段即使发生强烈的同法向共行耦合，场也朝被动路输入端传播。反射、散射及真正反向相位匹配需要另外求解。

板级文件按源为行、接收为列。CSV 和 route_ids 的编号为 1 至 1024。NumPy 下标及明确带 index0、row0 后缀的索引从 0 开始。距离筛选采用包围盒、空间索引和解析弧线最近距区间。100 µm 为计算筛选阈值，50 µm 为现有版图设计约束。几何远对没有被赋予零串扰。

## 三种局部积分为何给出不同峰值

先给每路源相同的发射功率。对同一来源的积分点保留复相位，在受端先合并同一输出模式的振幅。不同源互不相关时，三模功率和再按源相加。下列统计只覆盖同向、夹角在 5° 以内、最近站接近公共法线的 3,978 个有向近邻。一个通道对只跟踪这个代表站所属的作用区。每版参与统计的受端必须至少有一个合格源。其它受端仍为未知。

1. **冻结最近站的模态方向。** [方向表](jobs/signed_summary_01/samples.csv) 先算径向暴露，再把最近站的 X、Y 符号、相对极性和后程映射赋给整个作用区。这会把远离最近点的贡献也按该站的相位合并。O2 减 Z1778 的累计峰差在各自合格集合上是 −7.2851 dB。改用两板都合格的 308 对、188 个受端后，峰差变成 +3.5058 dB。这个变化只来自统计集合。
2. **沿真实轨迹积分同族耦合。** [逐对结果](jobs/trace_summary_01/observations.csv) 用实际间距、弧长和转动标架逐点更新基模到基模及两个奇模之间的系数。两边轴向相位差会使同一作用区内的场互相抵消。主组用 180 µm 截断，末 20 µm 平滑减至零，另测 140 和 220 µm。沿源路积分时，两板峰值都由 329→185 主导，差值为 0 dB。改用受路积分时，O2 的主源移到 742→738，两板峰差为 +3.6428 dB。此处两种统计集合给出相同峰差。两侧是对同一次传递的两种投影，不能把它们相加。
3. **在真实芯截面计算全部九个模态项。** [首轮抽查](jobs/curve_review_01/summary.csv) 对截面内每个积分点求另一条轨迹上的法向投影，计入横向相位、弯曲体元和基模与奇模之间的传递。再让入射和后程复幅沿作用区变化。以 O2 的 M 级积分、h28w 前后程为例，742→738 的源侧与受侧三模结果分别为 −100.603 和 −100.567 dB，329→185 为 −113.310 和 −103.412 dB。两者均含传播计价。首轮 16 个方向中有 9 个的两侧差异超过 1 dB。只有在低残差且两侧相符时，才可用这样的压力值筛查候选。

扩至 [四板 32 个方向](jobs/curve_review_03/summary.csv) 后，网格、窗口和基底变化均小于 1 dB，但 22 个方向的两侧投影仍相差超过 1 dB。[逐点模态方法](NODAL_METHOD.md) 说明了两侧的积分角色、同一源不同位置的相干叠加和不同源的相位试验。3,978 个有向近邻仅占全部有向对的 0.03452%，占几何近邻的 0.41360%。

沿真实轨迹更新系数能检验模型假设，却没有自动补齐端面重叠、其它不相连的作用区、辐射场、耗尽、反射和偏振。计算差值比信号低 10 dB 只检验数值稳定性。原生空白和实际被动端口仍需独立核实。[有限端面测试](FINITE_SLAB.md) 说明截断导致的投影差异可以远大于积分误差。这里的结果均不作为完整整板串扰排序、物理上界或新损耗库的替换依据。

## 进一步核查

有限窗内的模式重叠、配对空白和真实混合场见 [通量与读出专项](FINITE_WINDOW.md)。逐图读取 [图件索引](board_figures.csv) 和 [输入文件与哈希](board_figure_data.csv)。整板压力比较默认使用 16 阶谱元、96 µm 半窗的标量径向核和 1.0 µm 弧长积分步长。Green 压力对照的弧长步长为 0.5 µm。三版另做 [两套核的 0.4 µm 同步加密试验](jobs/matched_four/board_differences.csv)。旧版矩阵内的 Green 与独立 SEM 数组用途相同，不能累加。

## 矩阵字典

每板存放在 jobs/matrix_版号/版号_directed.npz。11 份矩阵共含 11,523,072 个非对角有向位置。所有功率以线性比值存放，分贝仅用于展示。显式读取各数组对应的掩码后再累计。

|字段|解释|
|---|---|
|absolute_native_guided_power、absolute_native_fund_power、absolute_native_valid|原生端到端物理值与有效性。未验收项为 NaN、False|
|unresolved_native_mask|指明原生端口未分辨的非对角项。对角线另行排除|
|physical_engineering_estimate_power、physical_engineering_valid|经标定的完整物理预测预留位置，未完成交叉验证时维持缺失|
|near_100um、gap_lo_um、gap_hi_um|解析筛选及最近距区间。未筛中的距离没有精确数值|
|coprop_count、counter_count、crossing_count|直段共行、反向和同层登记交叉次数。次数不等于受扰功率|
|local_native_F_output_power、local_native_F_floor_power、local_native_observed、local_native_output_screen|旧档特定局部截面的原生读数和背景。可观测与通过初筛分开|
|co_sem_*、co_green_*、co_theory_mask|两套标量核在符合标架要求的同向直段上的贡献，含真实前后程。多段同源保留复相位|
|co_theory_1db_sensitivity_screen|所列离散与模型变化中的 1 dB 敏感性检查，不含原生配对空白|
|hybrid_odd_peak_site_power、hybrid_odd_mask、hybrid_odd_event|历史全矢量奇模块加标量历史在单一位置的最大偏振条件值。新 2026 截面另表保存|
|stress_fund_*、stress_odd_*、stress_1pct_power、stress_mask|原 Green 径向压力核与 1% 奇模混合情景，积分区间仅约束空间离散|
|nearest_witness_class、all_class_bits、source_layer_rank|代表性最近点类别、所有类别位图和接触处的源层序。0 层号表示过渡段或未归层|

新 SEM 径向核在 jobs/sem_press_版号/stress.npz 中独立保存。两种情景切勿相加。取 0.99 × fund_upper + 0.01 × odd_upper 可复算 SEM 的固定 1% 情景。对超过 100 µm 的部分保留 100 µm 处的幅度系数。该规则会夸大远处贡献，且忽略角度相消和实际模场变化。它没有严格上界的含义。

## 可复核的 Python 读取示例

在本目录用 Python 读取已生成的数据。示例只对具备压力值的位置做列和，并同时返回缺失数量。

~~~python
from pathlib import Path
import numpy as np

base = Path("jobs")
tag = "O2"
with np.load(base / f"sem_press_{tag}" / "stress.npz", allow_pickle=False) as data:
    valid = data["stress_mask"]
    ratio = 0.99 * data["fund_upper"] + 0.01 * data["odd_upper"]
    assert np.array_equal(np.isfinite(ratio), valid)
    sources = valid.sum(axis=0)
    total = np.nansum(ratio, axis=0)
    total[sources == 0] = np.nan
    j = np.nanargmax(total)
    i = np.nanargmax(ratio[:, j])
    print(tag, i + 1, j + 1, 10 * np.log10(total[j]), 1023 - sources[j])

with np.load(base / f"matrix_{tag}" / f"{tag}_directed.npz", allow_pickle=False) as data:
    native_mask = data["absolute_native_valid"]
    native = data["absolute_native_guided_power"]
    assert np.isnan(native[~native_mask]).all()
    print("Accepted native endpoints", native_mask.sum())
~~~

当同一源的多个作用区可以使用同一复场参考时，先叠加场，再计算接收三模模平方之和。不相关源按功率相加。所有源同相和均匀随机相位只作为单一接收模式上的压力对照。不能从某一路插入损耗倒推其它通道的串扰。

## 光场文件

- jobs/states28/states.npz 的 incident 轴为前程编号、模型层级和三模分量。post_transfer 轴为后程编号、层级、输出模和输入模。三模次序为 0、X 奇模、Y 奇模。前后程使用 100 µm 参考引线。
- jobs/structure_v1/mode_transfer.npz 中的 site_transfer 是单个耦合段 3 × 3 复映射，port_transfer 包含隔离受扰后程与 0.005 dB/mm 传播计价。row0 连接 CSV 与 NPZ。每个位置只能用于对应板、通道、区间与模式约定。
- 各 near28、near24 作业保存 complex_states.npz。launch[k] 是源路在本近邻的实际孤立传播复幅。own_tail[receiver_tail_row0[k]] 是接收路自其对应位置向自身输出端的映射。该向量与矩阵之间尚缺经过绝对标定的每一对局部传递算子。
- 各 apply_* 作业中 operators.npz 保留两芯局域化基、Poynting 功率度量、相对传播常数和事件复矩阵。显示小数位造成的量化线不等于实测数值背景。绝对端口通过还需要成对空白、网格、边界、完整传播方向与功率归一化。
- mix530 和 mix312 系列的 src 是孤立真实前程。join 逐字节复制输出复场供 live 与 blank 共用。idx_live 和 idx_blank 检查中面材料。summary 中 traces.npz 保留功率、相位和沿程背景。projection 系列按真实采样网格修正文件功率。ctrl 系列独立测试投影、相位反转和残差，不能以场相减取代原始读数。

## 来源与重算

每个任务目录保留 task.json、console.log 及对应结果。task.json 记录进程层完成情况，checks.json 和各表的 status、valid 字段用于科学验收。快照索引中的 absolute_valid 专指完整物理端口转移，不是对几何或文件哈希的否定。板级清单中的 PROJ、V3、RAW、EXP 由 [board_base.py](board_base.py) 解析。

原生求解和数值批次统一通过 本机调度器 运行。各批次的命令、资源、前置依赖和期望产物保留在本地队列中。继续或恢复任务时保留原记录。重算改变配置时分配新任务编号和新目录，避免覆盖前一轮证据。所有历史数据只读。归档的失败记录与后续成功记录分别列出。

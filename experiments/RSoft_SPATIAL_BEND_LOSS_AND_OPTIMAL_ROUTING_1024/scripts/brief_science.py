"""Pages with explicit separation between native, numerical and site-level results."""
from brief_chapters import *
GRID=['C','M','F','U','X']
def scan(c):
    data=table(SWP+'/controlled_summary.csv')
    subset={(v['model'],v['contrast']):v for v in data if v['scope']=='fund' and v['selection']=='all'}
    observations=table(SWP+'/native_sweep.csv')
    assert len(observations)==2 and all(v['tier']=='U' and v['family']=='F' for v in observations)
    c.title('等位姿扫描','等端点的倾斜双弧和穿弯长坡如何选择','同一对的起止位置、切向、净升降量和圆弧半径一致。以下差值均取前者减后者，单位 dB。')
    c.stripe('在本组 93 对合成器件中，五弧穿弯长坡 F 的基模附加损耗均高于倾斜双弧 E。三种独立程序或传播近似的平均差为 0.170 至 0.172 dB。原生扫描只取得两个 F 点，不能据此宣称已逐对验证。')
    c.section('使用已有连续复场结果进行同条件比较')
    rows=[['计算方法','差值','对数','前者更低','均值差','含传播差','最小差','最大差']]
    for z,pairs in [('F-E',['FFT_F','s28w','h28w']),('E-D',['h28w']),('F-D',['h28w'])]:
        for tag in pairs:
            v=subset[tag,z]
            rows.append([{'FFT_F':'分步傅里叶 F','s28w':'近轴谱元 28','h28w':'前向谱元 28'}[tag],z.replace('-','−'),v['n'],v['n_lower'],
                *[delta(v[k],4) for k in ['mean_delta_db','mean_delta_with_prop_db','min_delta_db','max_delta_db']]])
    c.table([86,44,37,58,67,74,72,72],rows,height=21.7,pt=9.3,emph=[1],notes='分步傅里叶 F 中的 F 表示细网格。比较栏中的 F 表示长坡。两种谱元模型共用横向离散。对 52 组标准上升试件，仅 29 组能放入两次传统升降 D。其余 15 组直段过短，8 组只有一级高度可分。')
    c.section('几何采样决定结论的范围')
    c.paragraph('先取 68 对，再按局部变化量和线性残差增加 25 对。净高度绝对值 50 至 450 μm，转角 5° 至 90°，半径 15 至 50 mm，含下降与非层格诊断点。E 由中间切向的仰角确定，F 通常两侧各留 2 mm 斜直段，峰值仰角取穿弯仰角的 4 倍。补齐端点所需的直段一并传播。',after=5)
    c.paragraph('在分步傅里叶细网格中，F 减 E 的范围为 0.00228 至 0.60258 dB，其中 1 对小于 0.005 dB。图 09 的底色仅帮助读出趋势。实际曲线对角度、高度均有峰谷，不能沿高度单调插值。',after=5)
    c.section('两个选择性原生锚点')
    a=[['水平角','高差 / μm','半径 / mm','原生基模','原生三导模','预报减原生']]
    for v in observations:
        a.append([v['theta_deg']+'°',v['height_um'],v['R_mm'],n(v['fund_db'],5),n(v['guided_db'],5),delta(v['delta_fund_db'],5)])
    c.table([68,79,80,90,91,104],a,height=21.4,after=6)
    c.note('两次均为 BeamPROP U 档。预报取事前保存的传播模型。两点位于高损耗区域，未用来拟合，不能代表全域误差。')
    c.paragraph('在 15 mm 半径的正向 62 对中，F 减 E 的平均差为 0.18841 dB。较大半径的 15 对中为 0.05971 dB。两组的角度和高度构成不同，直接比较均值不能单独识别半径效应。图 08 改为固定角度与高度。',after=3)
    c.sources([('几何域',SWP+'/controlled_domain.csv'),('比较汇总',SWP+'/controlled_summary.csv'),('原生锚点',SWP+'/native_sweep.csv'),('图 06',6),('图 07',7),('图 08',8),('图 09',9)])
def sites(c):
    base=SWP+'/installed_sites/'
    trials=table(base+'site_feasibility.csv')
    valid=[u for u in trials if u['clearance_pass']=='True']
    rows=idx(base+'site_ranges.csv','id','scope','view')
    assert len(trials)==36 and len(valid)==4
    c.title('可安装性','孤立器件损耗更小，能否替换到实际板上','将候选放回原位置，其他 1023 条路线保持不动，再检查间距、长度和整路传播历史。')
    c.stripe('36 种换型中，7 种没有足够的直段，29 种能匹配位姿，其中 25 种与邻线的间距不足。只有 4 种能原位安装。它们单独存档，未加入 9427 条完整路径的认证域。')
    c.section('四个通过几何复核的位置')
    a=[['所在板','路线','换型','本件差值范围 / dB','整路差值范围 / dB']]
    for r in valid:
        def span(h):
            v=rows[r['id'],'fund',h]
            return delta(v['low_delta_including_prop_db'],4)+' 至 '+delta(v['high_delta_including_prop_db'],4)
        a.append([r['board'],r['route_id'],r['original_family']+' → '+r['other_family'],span('local'),span('whole')])
    c.table([70,50,64,161,162],a,height=23.5,emph=[2],notes='试放减原件，均含实际弧长的传播项。范围只取 h28w 和 s28w 两个完整复场模型的较低及较高预测。未将两值之间的范围当作概率区间。')
    c.paragraph('第 642 路从穿弯长坡换成传统 D，两个模型均给出本件减损，计入前后程后一个为负、一个为正。Z2177 的第 697 和 701 路原位改为 E，在两种整路模型中均降低损耗。其余线路仍会约束所能采用的形状。',after=6)
    c.section('长坡什么时候有用')
    c.paragraph('同半径、同端点下若能布置 E，优先检验 E。直段长度、端部切向和邻线使双弧不可用时，长坡允许把高度变化分摊到弯道及其两侧，可能减少一次完整升降。例如 Z1778 第 741 路，拟议中的 E 能对齐端点，却会与第 713 路相交。')
    c.paragraph('只有 83 个 E 和 50 个 F 满足本组局部路由条件。另一个改变两侧预留长度的试验以三弧长坡替代五弧长坡。按 ±0.005 dB 判别，两个谱元模型共同支持三弧长坡在 72 组中的 18 组优于 E，50 组劣于 E。不能把 93 对的方向推广到所有长坡。',after=6)
    c.section('不把不合格的对照当成可用路径')
    c.paragraph('例如第 589 路的传统 D 在 M 档比原件多损失 0.12177 dB。几何检查还发现它穿过第 158 路。保留这项局部读数仅用于解释，不能让它参与整板选路。',after=3)
    c.note('以 5°、300 μm 为例，左右各留 4 mm 时，两个传播模型均给出三弧长坡比 E 多损失约 0.045 dB。各留 15 mm 时则少损失 0.042 至 0.068 dB。这里给出的仅为受控局部模型对照。')
    c.sources([('位置约束',base+'site_feasibility.csv'),('局部与整路',base+'site_ranges.csv'),('补充原生值',NAT+'/supplement/local_site.csv'),('图 21 原位',21),('图 37 预留长度',37)])
def convergence(c):
    test=table('numerical_convergence.csv')
    pri={s:[r for r in test if r['scope']==s and r['priority']=='True'] for s in ('fund','guided')}
    assert all(len(v)==49 for v in pri.values())
    c.title('数值可靠性','同一档位的相近读数能说明什么','对 49 件重点试件按实有数据比较。0.005 dB 作为部件筛选阈值，未将其当成整板误差上限。')
    c.stripe('49 件的 M、F 基模差均小于阈值。再从 F 到 U，有 8 件超过阈值。合并相邻档与边界、计量等检查后，基模有 38 件、三导模有 45 件通过所测条件。')
    c.section('同一器件上的直接差值')
    rows=[['比较','件数','基模通过','三导模通过','基模最大差','三导模最大差']]
    for field,k in [('MF_abs_db','M → F'),('FU_abs_db','F → U'),('UX_abs_db','U → X'),
                    ('max_output_plane_span_db','出口移动'),('max_projection_shape_db','复场再投影'),('fft_cross_difference_db','独立分步差')]:
        cols=[[abs(float(r[field])) for r in group if r[field]] for group in pri.values()]
        rows.append([k,len(cols[0]),*[sum(z<=.005 for z in col) for col in cols],*[n(max(col),6) for col in cols]])
    c.table([112,48,72,77,96,106],rows,pt=9.3,height=21.4,emph=[2],notes='差值单位 dB。独立分步差是与另一传播近似的差异，表中的通过只表示该项差值在阈值内。再投影已扣除场文件整体尺度。')
    c.section('空间和步长分开看')
    c.paragraph('C、M、F、U、X 的横向步距依次为 0.35、0.25、0.25、0.20、0.175 μm，纵向依次为 1、1、0.5、0.5、0.375 μm，半窗依次为 24.5、24、24、26、24.5 μm。M 到 F 主要改变纵向步长。F 到 U 同时改变横向网格和半窗，不能把差值只归给步长。',after=6)
    c.paragraph('扩大窗口的 9 件中，基模最大变化 0.00142 dB。7 件吸收边界对照最大变化 0.02162 dB，超过筛选值。另 7 件将纵向步长改为 0.25 μm，最大变化 0.00013 dB。跨传播近似的差异另列，避免将同求解器收敛等同于器件验证。')
    c.section('哪些数据看上去完整但仍不能算收敛')
    c.paragraph('173 个空间几何和 11 个传统对照在 M 档齐备。冻结时 C、F、U、X 各有 53、57、53、12 件。采用最细可用值，184 件基模中 38 件通过所测网格，131 件为候选，15 件未收敛。近噪声的正值保留数值和分辨标记。',after=3)
    c.note('分级按每一接收口径分别执行。先判断入口、投影尺度、端面变化与窗口功率，再检查相邻档和同档单因素扰动。缺相邻档没有被计为通过。压力宽度至少含计量差、已观测加密差和 0.0005 dB 的工程下限，并纳入已有的替代传播近似。')
    c.sources([('收敛清单','numerical_convergence.csv'),('单因素',NUM+'/single_factor_checks.csv'),('参考监视面',NUM+'/straight_reference.csv'),('图 10 加密',10),('图 25 边界',25)])
def generalize(c):
    d=idx('model_validation.csv','split','method','scope')
    test=lambda k:d['real_priority',k,'fund']
    v=test('straight_s24w');g=d['real_priority','straight_s24w','guided']
    c.title('部件预测','独立留出 38 个真实几何，检验预测误差','目标量是对应输入条件下的 BeamPROP M 档出口附加损耗。表内误差均为 dB。')
    c.stripe(f'以直导拍长校准的 s24w 谱元模型，在这组留出件上的基模 MAE 为 {n(v["mae_db"],6)} dB，最大绝对误差 {n(v["max_abs_db"],6)} dB。三导模 MAE 为 {n(g["mae_db"],6)} dB。该结果只支持同口径的部件预测。')
    c.section('同一批真实几何的基模比较')
    rows=[['方法','R²','RMSE','MAE','P95 绝对误差','最大误差']]
    for k,label in [('jump_nnls','曲率跳变 NNLS'),('inverse_distance','反距离加权'),('piecewise_ridge','分组岭回归'),
      ('quadratic_ridge','二次响应面'),('matern_gp','Matérn 高斯过程'),('independent_F','分步傅里叶 F'),
      ('forward_h28w','前向谱元 28'),('straight_s24w','直导校准谱元 24')]:
        q=test(k)
        rows.append([label,n(q['r2'],5),*[n(q[a],5) for a in ['rmse_db','mae_db','q95_abs_db','max_abs_db']]])
    c.table([125,63,74,74,98,78],rows,height=20.7,pt=9.15,emph=[8],notes='全表列出 12 种方法。回归训练、误差校准、留出分别为 108、27、38 个真实几何，按结构分组隔离。直导模型由直导实验定参，不用留出件响应做拟合。')
    c.section('误差分布比拟合优度更有用')
    c.paragraph(f'校准谱元的残差中位数为 {delta(v["median_db"],6)}，第 5 和第 95 百分位为 {delta(v["q05_db"],6)} 和 {delta(v["q95_db"],6)}。有 {v["over_005"]} 件误差超过 0.005。校准集标称 90% 半宽 {n(v["radius90_db"],6)} 只覆盖 {pct(v["empirical_interval_fraction"])} 的留出件，不能外推为保证。',after=6)
    c.section('额外分组的证据等级')
    u=[d[k,'straight_s24w','fund'] for k in ['angle_30_to_60','height_400_plus']]
    c.paragraph(f'沿用已划分的区域后再取真实件，30° 至 60° 共 {u[0]["n"]} 件，高差至少 400 μm 共 {u[1]["n"]} 件，基模 MAE 分别为 {n(u[0]["mae_db"],6)} 和 {n(u[1]["mae_db"],6)}。两组可能重叠，属于回顾性分析。大半径与加密域只有独立分步标签，未视为新增原生验证。',after=4)
    c.paragraph('以弧长和有向曲率向量的内积矩阵建立分组，使可能等价的镜像与旋转不跨越训练及测试集合。受控样本 186 件只在辅助分析中提供独立分步标签。拟合误差不足以为任意新路径指定保守上界，故 v3.0 不在未知几何上自动调用回归。',after=4)
    c.sources([('模型评分','model_validation.csv'),('样本定义',FIT+'/frozen_protocol.json'),('残差',FIT+'/held_out_predictions.csv'),('辅助分步检验',FIT+'/fft_validation.csv'),('图 11',11),('图 24',24)])
if __name__=='__main__':
    c=Book('scan_check',True)
    for f in [scan,sites,convergence,generalize]:f(c)
    c.save()

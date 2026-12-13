"""Whole-board bills and their failure modes from already aggregated evidence."""
from brief_chapters import *
DB='08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
SUP=NAT+'/supplement'
W=MECH+'/whole'
BOARDS=['G4','variable_radius','G5','G6','G7','Z8204','Z2993','Z2188','Z2177','Z2170','Z2015','Z1778']
def budget(c):
    r=obj(DB+'/release.json');s=obj('08_optical_database_v3/standalone_check.json')
    assert r['baseline_sha256'].startswith('2085cb25') and s['release']==r['release_id']
    assert r['tiers']==dict(X=9,U=33,F=8,M=123,lab=10,scalar_F=13157,scalar_M_guarded=257)
    c.title('光学数据库','从去嵌部件到逐路总损耗','OpticalDB v3.0 只接受登记过的几何和条件。历史 v1、v2 保留原文件及各自的入射定义。')
    c.stripe('基模和三导模分别计价。取一段的出口监视功率 P 和同位置直导功率 A，附加损耗为 −10 log10(P/A)。每条路线另加 0.005 dB/mm 乘以三维真弧长。')
    c.section('13,597 条部件记录如何使用')
    c.table([117,54,343],[['类别','数量','名义值与证据边界'],
       ['倾斜双圆弧 E','29','三类空间件均按整件 BeamPROP 计价'],
       ['穿弯长坡','115','173 件合计有 M 级 123 件、F 级 8 件'],
       ['其他长坡','29','另有 U 级 33 件、X 级 9 件，均保留数值状态'],
       ['普通垂直双弧','10','半径 15 mm 的笛卡尔标量档，绝对高度离散查表'],
       ['平面圆弧块','13,157','独立分步复场细网格，保留连续相邻弧的传播'],
       ['平面块缺细网格','257','取工程压力上端，另做完全排除的优化']],left=(0,2),pt=9.35,height=22.7,
          notes='另存 5120 个有交叉方案的逐路交叉汇总，以板号和完整路线指纹匹配。两条同层相交路线各自承担本方向直通损耗。')
    c.section('计算顺序')
    c.paragraph('按真实路线逐段识别平面弯、普通升降、倾斜双弧、穿弯长坡及其他长坡。每个空间组合件只取一笔附加损耗，内部弯道、斜直线和接头不再重复收费。三导模功率先在线性域求和。各段相加得到孤立部件预算，不能还原不同部件之间的复相位。')
    c.paragraph('没有同层交叉时，这一交叉损耗项为零。尚未分辨的层间串扰没有进入总损耗或掩码有效值。未知部件、改变材料、改变模式或域外几何均返回缺项。程序核对了 346 个空间件及口径查询，并拒绝 173 个几何坐标偏移 1 nm 的变体。')
    c.section('为什么还提供第二套优化')
    c.paragraph('257 个缺细网格的平面块只出现在候选库。使用同族已测的 M、F 差值及两种谱元结果扩展压力范围，再按上端计费。该处理影响 276 条候选，不影响原板。将它们全部排除后，仍可在 9151 条路径上独立求解。',after=4)
    c.sources([('版本',DB+'/release.json'),('适用域','08_optical_database_v3/domain.csv'),('查询接口',DB+'/optical_model.py'),('独立测试','08_optical_database_v3/standalone_check.json'),('复算入口','scripts/board.py')])
def boards(c):
    v=idx('board_comparison.csv','board','scope');q=v['Z1778','fund']
    c.title('历史板统一复算','1778 次原板的平均基模损耗为 0.80411 dB','每板 1024 路。下表的均值、P95、最大值为基模总损耗，三导模列给出三支导模合计的平均损耗。')
    c.stripe(f'平均三维长度 {n(q["mean_length_mm"],4)} mm，故名义传播损耗为 {n(q["propagation_mean_db"],6)} dB，占总均值 {pct(q["propagation_share"])}。第 {q["worst_route_id"]} 路最差，为 {n(q["max_db"],6)} dB。')
    body=[['原方案','升降','同层交叉','均值','P95','最大值','三导模','最差路线']]
    for k in BOARDS:
        r=v[k,'fund'];g=v[k,'guided']
        assert not int(r['unknown_terms']) and not int(g['unknown_terms'])
        body.append([which(k),r['lifts'],r['crossings'],*[n(r[z],5) for z in ('mean_db','p95_db','max_db')],n(g['mean_db'],5),r['worst_route_id']])
    c.table([78,47,59,70,67,67,67,62],body,height=20.8,pt=9.35,emph=[2,12],notes='同层交叉按无序事件计数。均值为各路 dB 的算术平均。热力图按真实端口次序排列，不能把两端的同一路重复计入统计。')
    c.section('从分布看尾部')
    a=[['基模 / dB','最小','中位数','P99','标准差','极差','线性均值']]
    for k in ['variable_radius','Z2177','Z1778']:
        r=v[k,'fund']
        a.append([which(k),*[n(r[t],4) for t in ['min_db','median_db','p99_db','std_db','range_db']],pct(r['mean_through_power'],1,2)])
    c.table([89,61,68,71,72,66,86],a,height=21,pt=9.35,emph=[3],after=6)
    c.paragraph('线性均值先将每路 dB 还原为功率传输比，再按输入功率相同求平均。Z1778 有 9 条路线用到未收敛部件。全部路线能得到预算值，与全部部件具有相同的验证强度是两个问题。',after=3)
    c.sources([('全表','board_comparison.csv'),('逐路','per_route_loss.csv'),('图 12 端口',12),('图 13 分布',13),('图 14 对比',14),('图 15 构成',15),('图 17 尾部',17)])
def deltas(c):
    data=idx(BO+'/mean_contrasts.csv','board','minus','scope')
    r=data['variable_radius','Z1778','fund']
    rows=[['参考方案','均值差','P95 差','最大差','同源压力范围','平均功率增幅']]
    for k in ['G4','variable_radius','Z8204','Z2993','Z2188','Z2177','Z2015']:
        a=data[k,'Z1778','fund'];x=float(a['received_power_ratio_reference_over_baseline'])-1
        rows.append([which(k),*[n(a[p],5) for p in ('baseline_minus_reference_db','delta_p95_db','delta_max_db')],
                n(a['shared_lo_db'],4)+' 至 '+n(a['shared_hi_db'],4),pct(x,1,2)])
    c.title('整板差异','从可变半径布线到零交叉，收益来自哪里','前三个差值均按参考板减 Z1778 计算，正值表示 Z1778 损耗较低。功率增幅按线性平均值之比计算。')
    c.stripe('相对原可变半径方案，Z1778 平均少损失 0.23586 dB，线性平均接收功率增加 5.47%。最大贡献是三维总长缩短。消除同层交叉对应其中约 0.07797 dB。')
    c.section('相对同一个 Z1778 的改变量')
    c.table([81,60,61,66,137,90],rows,height=22,emph=[2,3,6],pt=9.25,
       notes='单位 dB。使用同一部件的相同损耗系数，先把两板用量相减，再按差值正负选择压力端点。所列范围只针对均值差，未加相位或传播率变化。')
    c.section('可变半径方案减 Z1778 的逐项分解')
    keys=['propagation','planar_bend','vertical_transition','skew_turn','through_ramp','long_ramp','crossing']
    a=[float(r[k+'_difference_db']) for k in keys]
    assert abs(sum(a)-float(r['baseline_minus_reference_db']))<1.e-10
    c.table([81,84,89,85,91,75],[['传播','平面弯','垂直双弧','空间组合件','同层交叉','合计'],
            [delta(x,5) for x in [*a[:3],sum(a[3:6]),a[6],sum(a)]]],left=(),pt=9.6,height=23,emph=[1],after=7)
    c.paragraph('若名义传播率从 0.05 改成 0.04 或 0.06 dB/cm，其余输入固定，两板均值差分别为 0.20754 和 0.26418 dB。仅切回历史 v2 的交叉计价则为 0.28942 dB。这些变化量衡量模型选择的影响。',after=6)
    c.section('升降次数只能解释部分差异')
    c.paragraph('Z8204 已实现零交叉，却比原可变半径板多损失 0.28086 dB。沿 Z8204、Z2993、Z2177、Z1778 的历史序列，升降次数与均值同时下降。Z2188 换成 Z2177 后均值仅降 0.000738 dB。同次数换路或增加一次升降仍能继续改善。',after=4)
    c.sources([('配对压力',BO+'/mean_contrasts.csv'),('传播率与旧模型',BO+'/model_scenarios.csv'),('分量明细','board_comparison.csv'),('图 14',14),('图 15',15)])
if __name__=='__main__':
    c=Book('budget_check',True)
    for a in (budget,boards,deltas):a(c)
    c.save()

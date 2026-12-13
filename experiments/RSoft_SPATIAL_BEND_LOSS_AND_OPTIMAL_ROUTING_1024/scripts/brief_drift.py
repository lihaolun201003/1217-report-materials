"""Board-level diagnostic of common versus independent modal phases."""
from brief_chapters import *
PRESS=MECH+'/phase_pressure/'
def pressure(c):
    t={};pairs={}
    for k in ('h28w','s28w'):
        records=table(PRESS+k+'_history_board.csv')
        for r in records:
            if r['board']=='Z1778' and r['scope']=='fund':t[k,int(float(r['range_deg_per_cm']))]=r
        pairs[k]=[r for r in table(PRESS+k+'_history_paired.csv') if r['scope']=='fund' and float(r['range_deg_per_cm'])==30.]
    base=t['h28w',30]
    assert all(r['fixed_nominal_worst_proved']=='True' and int(r['nominal_worst_route'])==610 for r in t.values())
    span=float(base['board_mean_width_db'])
    c.title('相位压力','平均损耗相近时，单路还能变化多少',
        '固定各通道几何与材料。在内部长度至少 6 mm 的直段末尾，同时改变两支奇模的相对相位。')
    c.stripe(f'Z1778 的前向模型中，公共相位漂移在每厘米 ±30° 内变化，整板平均基模损耗的极差为 {n(span,5)} dB。逐路计算则有 {base["n_spans_gt_05"]} 路极差超过 0.05 dB，第 {base["max_span_id"]} 路达到 {n(base["max_span_db"],4)} dB。')
    c.section('各路承受同一漂移率')
    a=[['传播模型','漂移率','平均损耗范围','最差损耗范围','单路最大极差','路线']]
    for tag,label in [('s28w','近轴'),('h28w','前向')]:
        for w in [3,30]:
            r=t[tag,w]
            def rng(prefix):return n(r[prefix+'_min_db'],5)+' 至 '+n(r[prefix+'_max_db'],5)
            a.append([label,'±'+str(w)+'°/cm',rng('board_mean'),rng('board_worst'),n(r['max_span_db'],5),r['max_span_id']])
    c.table([60,67,116,116,85,49],a,pt=9.25,height=24,emph=[4],notes='单位为 dB，含名义传播。步距 0.05°/cm。漂移幅度参考第 117 路不同数值模型的相位差，属于压力假设。')
    c.paragraph(f'两模型的最高基模损耗都落在第 610 路。用各通道响应曲线的二阶导数限制相邻扫描点之间的变化，前向模型中第 610 路与其他各路的损耗差至少为 {n(math.floor(float(base["fixed_worst_lower_margin_db"])*1.e4)/1.e4,4)} dB。该下界没有计入模型本身的偏差。')
    c.section('换成空间升降后，哪几路的优劣会反转')
    sets={k:[int(r['route_id']) for r in v if r['route_id']!='0' and r['sign_switch_observed']=='True'] for k,v in pairs.items()}
    assert sets==dict(h28w=[139,629,697,873],s28w=[139,629,697,873])
    a=[['模型','始终降低','始终升高','出现反向','全板平均差范围 / dB']]
    for k,name in [('s28w','近轴'),('h28w','前向')]:
        v=pairs[k];w=[r for r in v if r['route_id']!='0']
        g,=[r for r in v if r['route_id']=='0']
        a.append([name,sum(r['always_below_proved']=='True' for r in w),sum(r['always_above_proved']=='True' for r in w),
             len(sets[k]),delta(g['min_db'],6)+' 至 '+delta(g['max_db'],6)])
    c.table([66,91,91,90,170],a,pt=9.25,height=23,emph=[2],after=8)
    c.paragraph('取 Z2177 减 Z2188 的整路基模损耗。11 个对应位置中，第 139、629、697、873 路在两模型里均出现符号变化。两板平均差的符号始终相同。')
    c.section('如果每段相位独立变化')
    c.paragraph(f'令各段附加相位独立且在整周期上均匀分布，按复振幅展开精确平均每路的线性功率，再转 dB。前向模型的 Z1778 平均为 {n(base["averaged_power_mean_db"],5)} dB。独立均匀相位只是一种极限假设，无法据此推定成品率。',after=2)
    base=FIT+'/propagator/full_route/completed_summary.csv'
    stats=[r for r in table(base) if r['tier']=='both' and r['group']=='common_after_both' and r['scope']=='fund']
    assert len(stats)==2 and all(r['n']=='7' for r in stats)
    c.section('仅用两个模型登记后才启动的七组整路对照')
    c.paragraph('让直段相位取决于预测的入射奇模占比，基模 MAE 从 0.010684 降至 0.000674 dB，最大误差从 0.031793 降至 0.002470 dB。调整受早期数据启发，比较只针对同网格 BeamPROP 的数值读数，不能外推到实物相位。',after=3)
    c.sources([('登记后复核',base),('相位假设',PRESS+'README.md'),('前向模型',PRESS+'h28w_history_board.csv'),('配对结果',PRESS+'h28w_history_paired.csv'),('独立核对','evidence/audit/phase_history.json'),('图 42 相位',42)])
if __name__=='__main__':
    c=Book('pressure_check',True);pressure(c);c.save()

"""Measured power balance, vertical loading and dimensional tolerances."""
from brief_chapters import *
def vertical_cost(c):
    laboratory=table(NAT+'/vertical_laboratory.csv')
    assert len(laboratory)==10
    records=idx('14_tables/vertical_count_mix.csv','board','scope')
    selected=records['Z1778','fund']
    c.title('普通升降的权重','普通双圆弧的损耗随高度非单调变化','C 组采用完整的垂直双圆弧，半径 15 mm。表中附加损耗已去除直参考，单位均为 dB。')
    c.stripe(f'Z1778 有 {selected["ordinary_count"]} 次普通双圆弧升降。按实用高度加权后，单次基模均值为 {n(selected["mean_per_transition_db"],5)} dB，对全板每路平均贡献 {n(selected["ordinary_per_channel_db"],5)} dB。其余 17 件空间结构另行整件计价。')
    data=[['高度 / μm','横向网格 / μm','步长 / μm','基模','三导模','基模减旧值']]
    for v in sorted(laboratory,key=lambda r:float(r['height_um'])):
        data.append([v['height_um'],n(v['dx_um'],4),n(v['dz_um'],3),n(v['fund_db'],5),n(v['guided_db'],5),delta(v['fund_change_from_v1_db'],5)])
    c.table([84,107,82,74,74,91],data,height=19.5,pt=9.25,emph=[1,2,4],after=8,
              notes='每一行是独立物理坐标系原生输入。旧值指原 v1 库。入口文件、实际末端监视行和参考归一化均重新核对，未覆盖原始记录。')
    c.paragraph('50 μm 到 100 μm 时，基模损耗反而降低。到 200 μm 时，又高于 250 μm 和 700 μm。双圆弧的中点反曲率连接会改变奇模激发和相干叠加，因而即使最小半径相同，按高度线性计价也不可靠。')
    c.section('将次数减少和高度构成分开')
    labels=['variable_radius','Z8204','Z2993','Z2177','Z2015']
    data=[['方案','普通升降数','每路贡献','次数效应','高度效应','合计差值']]
    for tag in labels:
        v=records[tag,'fund']
        data.append([which(tag),v['ordinary_count'],n(v['ordinary_per_channel_db']),*[delta(v[k])for k in ('count_effect_db','height_mix_effect_db','net_excess_vs_Z1778_db')]])
    c.table([96,83,82,84,82,84],data,emph=[2],pt=9.4,height=20.7,after=6)
    c.note('差值取该方案减 Z1778，只计普通升降。先固定 Z1778 的单次均价，改变次数再替换实际高度分布。Z8204 使用更多小高度升降，高度效应抵消了部分次数效应。')
    c.sources([('等长对照',NAT+'/vertical_laboratory.csv'),('每路贡献','14_tables/vertical_count_mix.csv'),('图 33 高度分布',33),('图 34 模式',34),('图 36 反曲率',36)])
def registration(c):
    T=ROB+'/registration'
    r=idx(T+'/native_offset.csv','case')
    q=next(v for v in table(T+'/local/summary.csv')if v['tag']=='Z1778' and float(v['support_mm'])==2)
    assert int(q['simultaneous_shortfalls_at_least'])==428 and float(q['trial_gap_at_center_um'])==49.5
    aff=idx(ROB+'/board/affine_geometry.csv','tag','setting')
    geom=idx(T+'/Z1778_margin.csv','model','group')
    c.title('制造压力','保持端口不动，局部间距仍可能跌破下限','以下扰动均为假设，用来识别需要测量的工艺量。没有据此推算合格率。')
    c.stripe('Z1778 的许多相邻层中心线在投影交点恰好相隔 50 μm。各向对方移动 0.25 μm 后，交点间距只剩 49.5 μm。即使新增弯曲很小，间距也会先失效。')
    c.section('一组可以同时发生的局部偏差')
    c.paragraph(f'在长 2 mm 的直段内施加幅度 0.25 μm 的四次正弦形竖向偏差。端点位置和切向不变，端部前三阶导数均为零。Z1778 有 {fmt_sum(q["admissible_crossings"])} 处投影交点允许这样放置扰动，涉及 {q["incident_routes"]} 条通道。')
    c.paragraph(f'选出互不共享路线的交点，可同时构造出至少 {q["simultaneous_shortfalls_at_least"]} 对间距不足。局部最小曲率半径仍有 {n(q["local_min_R_mm"],2)} mm，坡度的最大附加值仅为 {n(q["peak_added_slope"],6)}。若对每对路线各自选择最坏方向，达到风险条件的有 {fmt_sum(geom["offset_025","all"]["witnessed_rule_shortfalls"])} 对，后一个计数不可用于同时违规统计。')
    c.section('端面耦合的代价应单列')
    data=[['相对偏移 / μm','入口基模 / dB','入口三导模 / dB','基模减三导模 / dB']]
    for u in (.25,.5,1.,2.):
        v=r['F_'+str(u)+'_0.0']
        a,b=float(v['input_fund_db']),float(v['input_guided_db'])
        data.append([n(u,2),n(a,5),n(b,5),n(a-b,5)])
    c.table([111,118,125,151],data,pt=9.5,height=22.,emph=[3],after=7,
        notes='沿横向移动入射场，用 1.5 mm 直导核对。横向步长 0.175 μm，轴向步长 0.5 μm。没有证据表明每个内部接头都发生相同端面错位，因此不累计到每个弯道。')
    c.section('整体尺度变化会影响端口位置')
    c.paragraph(f'层间距缩小 2% 后，50 μm 变为 49 μm，得到 {fmt_sum(geom["pitch_minus","all"]["witnessed_rule_shortfalls"])} 对间距不足。层距增加 2% 后，{aff["Z1778","pitch_plus"]["n_routes_below_15mm"]} 条路线会违反最小半径要求，最小值约 {n(aff["Z1778","pitch_plus"]["min_radius_mm"],5)} mm。仅在板面内缩小 0.1% 则有 {aff["Z1778","xy_minus"]["n_routes_below_15mm"]} 条路线违反该要求。')
    c.note('这里的均匀标定误差与上面的端口固定局部偏差分开计算。物理通道形变后的距离、半径和光场均需在实际工艺条件下再测。')
    c.sources([('局部形变',T+'/local/summary.csv'),('端面记录',T+'/native_offset.csv'),('尺度变化',ROB+'/board/affine_geometry.csv'),('图 23 端面',23),('图 29 位置偏差',29)])
def energy(c):
    cases=[('Z2177 第 637 路','9d53944a25b629bbaaf6','Z2177_637'),('Z1778 第 741 路','0693711f4af8acc4113c','Z1778_741')]
    r=idx(NAT+'/beam_pairs.csv','id','tier')
    escape=idx(MECH+'/escape/trials.csv','name','grid','mode')
    c.title('功率分解','基模减少的功率去了哪里？','F 级网格，输入均为同一支基模。以下比较完整部件的去嵌损耗，不含三维弧长的传播衰减。')
    c.stripe('先分出基模与两个奇模之间的功率交换，再检查三导模以外的场。第 741 路出口仍有较多能量留在计算窗口内，它们是否继续沿芯区传播，需要移动接收面检验。')
    a=[['测量量','Z2177 第 637 路','Z1778 第 741 路']]
    for label,key in [('基模附加损耗 / dB','fund_db'),('三导模附加损耗 / dB','guided_db'),('窗口总功率的损耗 / dB','window_db'),('基模与三导模损耗差 / dB','conversion_db')]:
        a.append([label,*[n(r[t,'F'][key],5)for _,t,name in cases]])
    for label,op in [('沿程奇模合计峰值',lambda z:z['peak_odd']),('出口两奇模合计',lambda z:float(z['end_oddX'])+float(z['end_oddY'])),('出口未投影部分',lambda z:z['end_nonbasis'])]:
        a.append([label,*[pct(op(r[t,'F']),1,4) for _,t,name in cases]])
    c.table([202,154,154],a,emph=[1,2,7],height=21.7,after=6)
    c.paragraph('三个损耗都以同配置直导的相应功率为分母。三导模功率为基模与两个奇模的功率和。出口未投影部分等于窗口总功率减去三导模功率，百分比均相对于入射功率。')
    c.section('延长出口而不重新注入基模')
    a=[['输入复场','起点剩余 / ‰','末端剩余 / ‰','窗口净流出 / ‰','三导模变化 / dB']]
    for site in ['V50','D637','Z2177_637','Z1778_741']:
        v=escape[site,'F','handoff']
        name={'V50':'垂直 50 μm','D637':'637 传统','Z2177_637':'637 倾斜','Z1778_741':'741 穿弯'}[site]
        a.append([name,*[n(float(v[z])*1000,4)for z in ['start_R','end_R','window_escape']],delta(v['guided_change_db'],5)])
    c.table([100,100,97,107,107],a,pt=9.,height=22,emph=[4],after=7)
    c.paragraph('在已有参考面后接 6 mm 直导。逐点导入原出口的完整复场，校正文件读取器的整场归一化。对第 741 路，窗口减少的份额与未投影场的消失近似对应，三导模功率几乎不变。')
    if not c.draft:
        a=idx(MECH+'/escape/sensitivity.csv','name','tier','mode')
        err=max(abs(float(a[s,'F','continuous']['delta_guided_post_db']))for s in ['Z1778_235','Z1778_741'])
        c.note(f'第 235 与 741 路另作连续延伸求解，与文件交接后末端三导模损耗的最大差为 {n(err,7)} dB。有限窗口、投影与边界仍有误差，窗口流出不能直接解释为无穷远辐射通量。')
    else:c.note('有限窗口、投影与边界仍有误差，窗口流出不能直接解释为无穷远辐射通量。')
    c.sources([('原生功率',NAT+'/beam_pairs.csv'),('延长直导',MECH+'/escape/trials.csv'),('图 04 场',4),('图 05 模态',5),('图 41 远端',41)])
if __name__=='__main__':
    b=Book('mechanism_check',True)
    for f in (vertical_cost,energy,registration):f(b)
    b.save()

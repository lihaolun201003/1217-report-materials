"""Budget MILPs, certificate interpretation and trade-offs."""
from brief_chapters import *
def milp(c):
    a=idx('milp_comparison.csv','board')
    labels=['原几何解','定次数均值','定次数峰值','均值','峰值','均值加峰值项','工程权衡','压力上端均值']
    rows=[['组别与目标','升降','换路','基模均值','基模 P95','基模峰值','三导模均值']]
    for i,label in enumerate(labels):
        tag='O'+str(i);q=a[tag]
        assert int(q['unknown_terms'])==0 and q['worst_route_id']=='610' and q['geometry_pass']=='True'
        rows.append([tag+'  '+label,q['lifts'],q['changed'],*[n(q[k],6) for k in ('mean_db','p95_db','max_db','guided_mean_db')]])
    c.title('损耗感知优化','固定 1778 次升降，最坏通道还能改善','每个设计选出 1024 条完整光路，硬约束相同。以基模损耗为目标，三导模合计与 P95 独立报告。')
    c.stripe('在必须保留 1778 次升降的条件下，优先选 O2 作为名义设计。相对均值最低的 O1，它只多付出 0.0000605 dB 的均值，就把第 610 路的损耗再降低 0.02838 dB。')
    c.section('原始方案与七种优化目标')
    c.table([112,45,42,77,77,77,83],rows,pt=9.1,height=22.5,emph=[1,3,4],after=8,
        notes='光学列均为名义 dB。换路按相对 O0 的路径哈希变化数统计。O2 与 O4 在峰值并列时再优化均值。O3、O4、O5 所达目标相同，实际选路并不相同。')
    c.section('从 O1 换到 O2，对哪些通道有代价')
    d=idx(MIP+'/per_route_loss.csv','board','route_id','scope')
    comp=idx(MIP+'/shared_pressure.csv','left','right','scope')['O2','O1','fund']
    v=[['通道','升降数变化','O1 长度','O2 长度','O1 损耗','O2 损耗','损耗变化']]
    for k in ['610','614','615']:
        x,y=[d[m,k,'fund'] for m in ('O1','O2')]
        v.append([k,x['lifts']+' → '+y['lifts'],n(x['length_mm'],3),n(y['length_mm'],3),n(x['total_db'],5),n(y['total_db'],5),delta(float(y['total_db'])-float(x['total_db']),5)])
    c.table([50,82,75,75,74,74,80],v,height=21.5,pt=9.5,emph=[1],after=7)
    c.paragraph(f'长度单位 mm。共有 {comp["different_hashes"]} 路改变，其中 5 路基模损耗下降、2 路上升，另 5 路在比较精度内不变。第 610 路增加一次升降，却因总长和升降高度组合变化而获益。第 614 路付出约 0.147 dB 的代价，仍低于新的最大值。',after=6)
    c.note('相对 O0，第 610 路的普通升降从 300、100、200 μm 改为 300、250、50、100 μm。普通升降分量从 0.30818 降至 0.28564 dB。')
    c.paragraph('相对 O0，O2 有 336 路改善、109 路上升，其余保持原值或变化低于比较精度。最坏通道的改善并不意味着每条光路都有收益。',after=4)
    c.sources([('八组对比','milp_comparison.csv'),('逐路结果',MIP+'/per_route_loss.csv'),('O2 几何',MIP+'/O2/routes_ramp.json'),('图 19',19),('图 46',46)])
def method(c):
    a=idx('milp_comparison.csv','board')
    cert=obj('optimality_certificate.json')
    f=cert['finite_library']
    assert (f['candidates'],f['geometric_witnesses'],f['base_cliques'])==(9427,62871,15438)
    c.title('组合优化证书','哪些最优性可以逐条复核','按整条路径定价，保留原冲突图。每条通道恰选一条候选，互斥候选不能同时选中。')
    c.stripe('对 9427 条完整路径，整数化后各组的可行上界等于经复核的下界。零间隙只约束该路径库和对应目标。一般连续几何的升降次数下界仍为 1618，距可行值尚有 160 次。')
    c.section('主目标的上下界')
    rows=[['组别','度量','下界','上界','间隙','限制或次目标']]
    names=['次数','均值 dB','最大 dB','均值 dB','最大 dB','联合分','工程分','压力均值 dB']
    add=['历史证明','1778 次','1778 次，再降均值','无次数上限','再降均值','均值 + 0.1 × 峰值','逐对压力和峰值','部件压力上端']
    for i,name in enumerate(names):
        tag='O'+str(i);u=a[tag];p=0 if not i else 9
        assert int(u['integer_lower'])==int(u['integer_upper']) and float(u['gap'])==0
        rows.append([tag,name,n(u['lower'],p),n(u['upper'],p),'0',add[i]])
    c.table([43,82,105,105,43,137],rows,height=21.7,pt=9.3,emph=[2,3,4],left=(0,1,5),after=6,
         notes='每条路径先按 10^−9 dB 取最近整数单位。对均值本身，舍入误差不超过 0.5 × 10^−9 dB。表中位数只用于证书复核，无法代表光学精度。')
    c.section('如何独立验证')
    c.paragraph('用 15,438 个互斥团覆盖 62,871 条冲突边。对每个团，已选条数至多为一。把通道选择等式、冲突约束与次数上限组合为对偶下界，必要时加入取整割、隐含冲突并按候选二分。独立脚本仅用整数算术复查分支覆盖及叶节点的下界。',after=6)
    c.paragraph('若以 t 限制最坏通道，逐路先求所有可选损耗的最小值，再取其中最大者，得到峰值下界。第 610 路给出 1.394420792 dB。O2 和 O4 均达到该值。O5 同时达到均值与峰值下界，因此也达到两者正权组合的下界。',after=6)
    c.note('求解器原始日志单列。O5 浮点相对间隙约为 1.37 × 10^−16，另有上述整数证明。每份上界均通过独立几何复核。')
    c.section('复算 O1 的目标值')
    c.paragraph('O1 的整数总和为 814,552,422,005，除以 1024 和十亿，得到 0.795461349614 dB。46 个取整割使该组无须继续分支。O2 在最坏值约束下的次目标整数总和为 814,614,351,730，O3 无次数限制时为 812,151,009,593。',after=5)
    c.sources([('总证书','optimality_certificate.json'),('原始基线',MIP+'/basis.json'),('下界复核','scripts/opt_replay.py'),('几何复核','scripts/opt_geometry.py'),('O2 检查',MIP+'/O2/validation.json')])
def front(c):
    x=idx('pareto_front.csv','lifts')
    assert len(x)==38 and all(float(x[str(i)]['mean_db'])<float(x[str(i-1)]['mean_db']) for i in range(1779,1816))
    p=idx(MIP+'/shared_pressure.csv','left','right','scope')
    c.title('升降次数与损耗','只增加一次升降，就能打破 1778 次的均值纪录','固定几何约束，逐个放宽全板的升降次数上限。每个上限下分别最小化全板的名义基模平均损耗。')
    c.stripe('从 1778 到 1815 次，38 个解的均值逐次严格下降，实际次数均等于对应上限。1815 次已达到无次数约束的下界。更多升降不再给出更优的均值。')
    c.section('从前沿中选取十个位置')
    rows=[['次数','均值','相比前一次降低','相比 O0 降低','最大值','均值压力上端']]
    for i in [1778,1779,1780,1785,1790,1794,1800,1805,1814,1815]:
        q=x[str(i)]
        assert float(q['gap'])==0 and q['geometry_pass']=='True'
        rows.append([str(i),n(q['mean_db'],7),n(q['marginal_gain_db'],7) if i>1778 else '起点',
                 n(-float(q['mean_delta_vs_O0_db']),7),n(q['max_db'],6),n(q['mean_upper_pressure_db'],6)])
    c.table([51,83,105,99,80,96],rows,emph=[1,2,10],height=21,pt=9.25,after=7,
        notes='单位 dB。边际改善以相邻整数上限为基准，表中省略了部分中间行。最大值取本次选出的解，未作为次目标，因此可随上限放宽而升高。')
    c.section('为什么多一次反而更低')
    r=p['P1779','O1','fund']
    c.paragraph(f'与 O1 相比，1779 次方案换了 {r["different_hashes"]} 条路径。第 593 路移除高损耗穿弯长坡，多用一次升降，整路损耗降低 0.14453 dB。第 717 路再降低 0.11079 dB。其余通道相抵后，均值净降 0.00024933 dB。',after=6)
    c.paragraph(f'按相同部件共享系数计算，1779 次减 O1 的均值差仍在 {delta(r["shared_lo_db"],6)} 至 {delta(r["shared_hi_db"],6)} dB 之间。七种保留模式历史的计算也都给出相同方向，均值降低 0.000209 至 0.000348 dB。该量级不能等同为实物可分辨的收益。',after=6)
    c.note('38 个点均有零间隙证书。1797 次上限的一次下界构造未闭合，保留失败日志，再用候选可行性推断补全证明。')
    c.section('收益主要集中在最初几次放宽')
    c.paragraph('以 O1 到 O3 的全部均值改善为基准，放宽到 1785 次已取得 54.1%，1794 次取得 80.1%，1810 次取得 98.1%。如果同时重视最坏通道，应查看该列具体数值。1794 次的均值最优解峰值反而高于 1785 次的解。',after=5)
    c.sources([('完整前沿','pareto_front.csv'),('换路代价','13_figures/data/46_route_tradeoffs.csv'),('共享系数',MIP+'/shared_pressure.csv'),('整路模型',MIP+'/history_contrasts.csv'),('图 18',18)])
if __name__=='__main__':
    c=Book('milp_check',True)
    for a in (milp,method,front):a(c)
    c.save()

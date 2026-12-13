"""Crossed objectives, conditional risk and uncertainty."""
from brief_chapters import *
TD=MIP+'/three_objectives'
CE=MIP+'/ceilings'
def triple(c):
    summary=obj(TD+'/summary.json')
    assert (summary['efficient_triples'],summary['grid'],summary['proofs'])==(53,114,59)
    rows=idx(TD+'/pareto.csv','board')
    profiles=[r for r in table(TD+'/profiles.csv') if (r['left'],r['right'])==('Q1779','O2')]
    assert len(profiles)==22 and all(float(r['delta_mean_db'])<0 and float(r['delta_peak_db'])==0 for r in profiles)
    c.title('三个目标','能否只多一次升降，又保住最低峰值','进一步把最坏通道损耗设为约束。在升降、均值、峰值三项中，任一项的改善都可能要牺牲另一项。')
    c.stripe('可以。Q1779 与 O2 的最坏通道同为第 610 路，损耗都是 1.394421 dB。只需重选 10 条路径，升降总数从 1778 变成 1779，平均基模损耗再降 0.00024933 dB。')
    c.section('相同上限下，优先控制峰值要付出多少')
    a=[['升降上限','均值优先','最低均值','保峰方案','保峰均值','增加量 / μdB']]
    for k,l in [('O1','O2'),('P1779','Q1779'),('P1783','Q1783'),('P1784','P1784'),('P1794','Q1794'),('P1802','Q1802'),('O3','O3')]:
        v,u=rows[k],rows[l]
        assert v['lifts']==u['lifts']
        a.append([v['lifts'],k,n(v['mean_db'],7),l,n(u['mean_db'],7),n((int(u['mean_lower_sum_ndb'])-int(v['mean_lower_sum_ndb']))/1024000,2)])
    c.table([74,76,96,76,96,96],a,height=21.,pt=9.35,emph=[2,4,7],after=7,
       notes='1 μdB 代表 0.000001 dB。保峰方案在达到全库最低峰值的前提下再优化均值。38 个上限中有 23 个可同时实现两个单目标的最优值。')
    c.section('53 个非支配组合是如何得到的')
    c.paragraph('可行峰值取自完整路径的离散成本。逐路最小值给出峰值下界。超过原均值前沿最大峰值的解，至少被同次数上限下的均值解支配。在这段范围内，库中只有第 610 路提供的三个数值。',after=5)
    c.paragraph('将 38 个次数上限分别与三个峰值上限组合。若原解已满足较严上限，其下界仍有效。114 组约束共需 59 份证明，其中新增 20 份。去重后，峰值 1.394421、1.414457、1.422803 dB 分别对应 38、9、6 个非支配结果。',after=6)
    c.section('对 22 个共同情景重算同一对设计')
    c.paragraph('Q1779 减 O2 的均值差在 −0.000434 至 −0.000035 dB 之间，所有情景中两者的峰值都相同。就 v3.0 而言，共用部件系数后的差值区间仍低于零。该优势依赖计算假设，远小于个别路线的网格分歧。',after=3)
    c.section('哪些路径发生变化')
    c.paragraph('第 593 路承担唯一增加的升降。换路后的第 593、717 路合计降低 0.25532 dB。也有 4 路上升，其中第 945 路增加 0.02218 dB。与 P1779 相比，Q1779 的平均损耗增加 0.0000605 dB，峰值降低 0.02838 dB。',after=6)
    c.sources([('114 组约束',TD+'/cap_grid.csv'),('53 个组合',TD+'/pareto.csv'),('22 种情景',TD+'/profiles.csv'),('Q1779 几何',MIP+'/Q1779/routes_ramp.json'),('图 48',48)])
def constraints(c):
    r=idx('milp_comparison.csv','board')
    p=idx(MIP+'/shared_pressure.csv','left','right','scope')
    z=obj(MIP+'/O6/pair_replay.json')
    assert z['all_directed_screen']==1024*1023 and not z['physical_crosstalk_verified']
    c.title('工程权衡','把近邻风险作为两条路径共同的约束','O6 使用几何压力筛查，O7 以部件上端成本优化。两组均未把实物串扰或加工良率视为已知量。')
    c.stripe('O6 选择 1794 次升降，在最低峰值限制下得到 0.793776 dB 的均值。O7 选择 1815 次升降，将局部压力上端均值从 O0 的 0.816342 降到 0.805479 dB。')
    c.section('O6 的权重与路径对约束')
    c.paragraph('设每路工程分为基模 dB 数值，加 0.001 乘长度的毫米数、0.05 乘升降次数，以及 0.01 乘两种扰动中半径降到 15 mm 以下的次数。两种扰动为层距增加 2% 和平面缩小 0.1%。最小化平均分，这些权重是假设的设计偏好。',after=6)
    c.paragraph('在 1.394420792 dB 的峰值限制下，要求每个有向近邻的压力功率不高于 O0 最大值的四分之一。对违反条件的候选组合逐对加互斥约束。经六轮求解，复核了 46 个通道对的 3818 组候选并加入 565 个互斥条件。',after=6)
    a=[['方案','近邻有向对','单对最大 / dB','最坏接收端 / dB','平均损耗 / dB']]
    m=idx('crosstalk_coverage.csv','board')
    for k in ['O0','O2','Q1779','O3','O6']:
        v=m[k]
        a.append([k,fmt_sum(v['within_screen']),n(v['stress_worst_pair_db'],3),n(v['stress_max_inbound_db'],3),
                 n(r[k]['mean_db'] if k in r else obj(MIP+'/Q1779/solution.json')['statistics']['mean_db'],6)])
    c.table([57,94,116,125,120],a,emph=[5],height=21.,pt=9.3,after=7,
       notes='中间两列 dB 为同一几何压力情景，接收端按线性功率相加。对 O6 独立回读 1,047,552 个非对角有向单元，单对峰值 −143.215 dB，满足设定阈值 −143.141 dB。该阈值没有实测隔离度含义。')
    c.section('遗漏的路径对会让证明失效吗')
    c.paragraph('求解时只加入一部分已确认的互斥条件，得到放宽问题的最优下界。再用全板筛查验证所选解满足全部逐对限制。这个解给出原问题上界。如果两个界相等，即使没有提前穷举所有候选组合，最优性依然成立。',after=5)
    c.paragraph('第一轮已检查 28 个通道对，却仍出现 −140.123 dB 的超限组合。新增冲突可以使最不利的接收端改变。第六轮不再发现违规，此时最优工程分为 1.020600。',after=6)
    c.section('O7 如何处理不确定性')
    c.paragraph('各部件成本在各自的压力区间内独立取值。同一部件在所有路线中共用系数。因为用量非负，令所有系数同时取上端就得到最坏平均预算。O7 比 O3 付出 0.000126 dB 名义均值，将上端均值再降约 0.000104 dB。',after=5)
    c.note('这一目标未包含长程相位不确定性。O3 减 O1 的均值差在共享部件系数下为 −0.005632 至 +0.000888 dB，二者排序可能改变。')
    c.sources([('工程权重',MIP+'/O6/weights.csv'),('六轮求解',MIP+'/O6/iterations.csv'),('逐对回读',MIP+'/O6/pair_replay.json'),('O7 解',MIP+'/O7/solution.json'),('共享压力',MIP+'/shared_pressure.csv')])
def robust(c):
    r=idx(CE+'/results.csv','board')
    c.title('稳健性','模型变了，最低峰值还能维持吗','每种情景都和同一情景下的 O0 对比。所有损耗为 dB，正的最大变化表示至少有一次比 O0 更差。')
    c.stripe('O2 在 22 种情景中均降低平均损耗，但有 11 种情景的峰值更高。若要求每种情景下的峰值都不超过原板，固定 1778 次时应改选 R0，名义均值为 0.795475 dB。')
    c.section('相同设计在各情景中的反应')
    a=[['组别','名义均值','名义峰值','均值变化范围','峰值最大变化','峰值升高次数']]
    for k in ('O1','O2','O3','O7','R0','R1','R2','R3'):
        q=r[k]
        assert q['n_positive_means']=='0'
        a.append([k,n(q['v3_mean_db'],6),n(q['v3_max_db'],6),delta(q['min_mean_change_db'],5)+' 至 '+delta(q['max_mean_change_db'],5),delta(q['max_peak_change_db'],6),q['n_positive_peaks']+' / 22'])
    c.table([46,76,75,146,88,85],a,emph=[2,5,8],height=21.5,pt=9.1,after=7,
       notes='包含 v3.0、4 种连续谱元模型、3 种相位模型，以及 7 种单因素变化各自对应的两种前向分辨率。它们共享物理假设，不能把出现次数解释成概率。')
    c.section('固定次数下的四项补充求解')
    c.paragraph('R0 对每个候选检查全部 22 个峰值上限，保留 9369 项后最小化均值。第 610 路的 11 种候选仅有原选择通过，所以名义峰值保持不变。R2 只约束较细的 11 个情景，得到相同的名义目标值，另 11 个情景复核也都通过。',after=6)
    c.paragraph('R1 要求名义峰值仍为 O2 的最小值，再最小化所有情景相对 O0 的最大峰值增加量。仅第 610 路就在芯宽减小的情景中给出 0.022490048 dB 的下界。R1 达到该界后再最小化均值。',after=6)
    c.paragraph('R3 再排除全部缺平面细网格或缺任一局部扰动数据的选项，同时施加 22 个峰值上限和 10 个局部扰动上限。剩余 8318 条候选。32 个情景的峰值均与 O0 持平，平均损耗均降低，最小改善约 0.000074 dB。',after=5)
    c.note('四组均有整数零间隙证明。R0、R1、R2 各使用 44 条带平面保守代价的路线。R3 的该项计数为零。')
    c.section('实际限制通道会转移')
    c.paragraph('在较细的前向模型里，把方芯边长增至 7.25 μm，O0 的最坏通道损耗为 1.367499 dB。O2 改由第 421 路限制，峰值达到 1.430762 dB。O3 则改由第 696 路限制，达到 1.449055 dB。只检查第 610 路会漏掉两种风险。',after=4)
    c.sources([('逐情景',CE+'/evaluation.csv'),('工艺对照',CE+'/process_report.csv'),('筛选记录',CE+'/filters.csv'),('四组证书',CE+'/certificate.json'),('图 43',43)])
def exclusions(c):
    e=idx(MIP+'/exclusion_results.csv','board')
    o=idx('milp_comparison.csv','board')
    values=idx(MIP+'/shared_pressure.csv','left','right','scope')
    c.title('覆盖敏感性','排除缺细网格的候选后，结论会反转吗','冻结的 9427 条候选中，276 条使用了至少一个平面保守代价。将它们整体排除，再对五个目标求解。')
    c.stripe('排除后，固定次数的最低均值为 0.796781 dB，最低峰值仍为 1.394421 dB。若放开次数，最低均值为 0.794690 dB，对应 1819 次升降。两种结论都保留，但最优次数改变了。')
    c.section('同目标、不同路径库')
    a=[['对照','升降次数','均值','主库均值','均值代价','峰值','平均压力上端']]
    for k,v in e.items():
        r=o['O'+k[1:]]
        a.append([k+' / '+r['board'],v['lifts'],n(v['mean_db'],6),n(r['mean_db'],6),delta(float(v['mean_db'])-float(r['mean_db']),6),n(v['max_db'],6),n(v['mean_pressure_hi_db'],6)])
    c.table([65,62,76,76,79,74,91],a,emph=[1,2,3],height=22.,pt=9.05,after=7,
       notes='单位 dB。E1、E2、E3、E4、E7 的组别前缀表示排除试验，与空间结构分类中的 E 型无关。两种口径的逐路预测均使用同一 v3.0。')
    c.section('如何比较两份设计的压力区间')
    c.paragraph('以相同部件为单位取用量之差。若差为正，取其下端时对差值最有利，反之取上端。将所有项累加，再除以 1024，得到同一部件在两板上取同一参数时的均值差范围。',after=5)
    a=[['左减右','名义差','压力下端','压力上端','结论']]
    for x,y in [('O2','O0'),('E2','O0'),('O3','O0'),('E3','O0'),('E3','O3'),('O2','O1'),('O3','O1')]:
        u=values[x,y,'fund']
        a.append([x+' − '+y,*[delta(u[k],6) for k in ('difference_db','shared_lo_db','shared_hi_db')],
          '均值较低' if float(u['shared_hi_db'])<0 else '均值较高' if float(u['shared_lo_db'])>0 else '可能反转'])
    c.table([83,100,104,106,109],a,height=20.,pt=9.25,emph=[2,7],after=6)
    c.note('排除细网格缺口也未消除标量近似、局部未收敛及整路历史误差。以上范围是压力情景，未采用概率分布。')
    c.section('怎样理解两种排除规则')
    c.paragraph('E 组只排除平面细网格缺项。R3 还要求十种局部工艺变化都有现成数据，并检查峰值。库中有 1032 个候选缺局部变化记录，部分与 276 条平面缺项重合。这些限制解释了为什么 R3 的均值高于 E2。',after=5)
    c.sources([('排除结果',MIP+'/exclusion_results.csv'),('配对区间',MIP+'/shared_pressure.csv'),('逐路预算',MIP+'/library_budgets.csv.gz'),('E2 验证',MIP+'/E2/validation.json')])
if __name__=='__main__':
    c=Book('options_check',True)
    for a in (triple,constraints,robust,exclusions):a(c)
    c.save()

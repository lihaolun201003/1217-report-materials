"""Study chapters whose underlying observations are independent of the MILP."""
from brief_chapters import *
from brief_sparks import bins_plot,phase_plot
CROSS=NAT+'/planar_crossing'
EM=X+'/modal'
def crossing(c):
    by=idx(CROSS+'/file_mode/node_validation.csv','scope','angle_deg')
    local=table(CROSS+'/fullwave_file/fullwave_through.csv')
    fw={(int(float(q['angle_deg'])),float(q['grid_um'])):q for q in local if q['observable']=='fund_pair' and q['mode']=='tm' and q['full_y']=='False' and q['port']=='P2'}
    totals={a['board']:a for a in table(CROSS+'/event_groups.csv') if a['dimension']=='total'}
    assert sum(int(r['physical_events']) for r in totals.values())==15616
    var=totals['variable_radius'];bins=[r for r in table(CROSS+'/event_groups.csv') if r['board']=='variable_radius' and r['level'] in ['[5,10]','(10,20]']]
    small=sum(int(r['physical_events'])for r in bins);v=sum(float(r['fund_share'])for r in bins)
    c.title('历史交叉重算','可变半径方案中，浅角交叉贡献了多少损耗？','在五份有交叉的历史布局中复原 15,616 个交点。每个交点计两条通道，各保留两种功率口径。')
    c.stripe(f'可变半径方案有 {var["physical_events"]} 个交点，其中不超过 20° 的只有 {small} 个，却贡献了基模交叉损耗的 {pct(v)}。取消交叉可消去的这一分量为每路 {n(var["fund_db_per_channel"],5)} dB。')
    bins_plot(c,[r for r in table(CROSS+'/event_groups.csv') if r['board']=='variable_radius'])
    c.section('相同入射模式，按入射通道分别计价')
    data=[['锐交角','BeamPROP 基模','三导模','时域 0.15 μm','时域 0.12 μm','末两档差值']]
    for a in (5,10,20,30,40,60,90):
        b,g=[by[s,str(float(a))] for s in ['fund','guided']]
        pair=[float(fw[a,h]['relative_db']) for h in (.15,.12)] if a in (40,60,90) else []
        row=[str(a)+'°',n(b['F_db'],5),n(g['F_db'],5)]
        row.extend([n(x,5) for x in [*pair,abs(pair[0]-pair[1])]] if pair else ['未取样']*3)
        data.append(row)
    c.table([58,111,65,93,93,80],data,pt=9.4,emph=[1,5],height=21.3,after=8,
        notes='表中均为 dB。左两列取文件激励的标量宽角细网格。右侧仅比较 FullWAVE 在 TM 模态输入下的同网格同端口基模直通功率。两种算法与端口定义仍有差异。')
    c.paragraph('以 75 个角度的原生细网格解为节点，节点之间按角度线性插值。62,464 条方向与功率记录中，25,924 条命中原生角度，36,540 条使用插值。命中角度不代表交点两侧的整段曲率与相邻波导都已经复现。')
    c.section('交叉处的端口必须对应')
    rev=table(CROSS+'/curved/swapped/swapped.csv')
    assert len(rev)==20
    m=lambda col:max(abs(float(q[col]))for q in rev)
    c.paragraph(f'G4 第 581 个交叉发生在两支弯导之间。第 723 和 743 路用相同顺序取两端跨度时，基模差可达 {n(m("delta_fund_db"))} dB。交换到空间上对应的端口后，20 组基模差均小于 0.002 dB。')
    c.paragraph(f'同样交换后，三导模功率和对应的损耗差仍可达 {n(m("swapped_guided_db"))} dB。两次均只发射基模，接收端却合计三支模式。这一差异不能判作材料非互易。')
    c.note('交点彼此接近也会改变增量损耗。实际位置、圆弧截取与相邻交叉的连续计算另列压力。历史比较统一沿用角度表，未将重叠的修正试验再次相加。')
    c.sources([('事件计价',CROSS+'/event_groups.csv'),('时域对照',CROSS+'/fullwave_file/fullwave_through.csv'),('图 26 浅角',26),('图 27 相邻交点',27),('图 39 反向检验',39)])
def phase(c):
    survey=idx(MECH+'/turn_modes/summary.csv','level','group')
    r=idx(MECH+'/line117_diagnosis.csv','source','tier')['verified','M']
    sweep=table(MECH+'/line117.csv')
    assert len(sweep)==301
    def gap(col):
        x=[float(a[col])for a in sweep]
        return n(max(x)-min(x),5)
    c.title('相位与干涉','弯曲半径相同，损耗仍会出现峰谷','奇模在前一个弯道受激，经过直段或斜圆弧后，以不同的相对相位进入下一次转换。')
    c.stripe(f'以第 117 路为例，直段只有 {n(float(r["length_um"])/1000.,3)} mm。两种算法的奇偶模拍长相差约 1.18 μm，经过这段直导后，相对相位已错开 {n(r["phase_slip_deg"],1)}°。')
    c.section('改变一段直导，其他传播条件保持不变')
    c.paragraph(f'BeamPROP 中网格拍长为 {n(r["beam_beat_um"],3)} μm，独立傅里叶细网格为 {n(r["fftF_beat_um"],3)} μm。用同一复场推进计算 301 个直段扰动，长度从原值减小 300 μm 到增加 300 μm。')
    c.table([205,150,155],[['同一结构的数值对照','基模 / dB','三导模 / dB'],
        ['直段扰动下的损耗极差',gap('fund_db'),gap('guided_db')]],height=25.,emph=[1],after=9)
    phase_plot(c,sweep)
    c.paragraph(f'将拍长差换算为等效的轴向相位修正，基模损耗差从 {n(r["raw_residual_db"],5)} 降至 {n(r["remaining_residual_db"],5)} dB。这个回算用于解释分歧。直接改变直段长度可能破坏既定端口位置。')
    c.section('把斜弧中的干涉项单独拿掉')
    c.paragraph('在 15 mm 半径的穿弯长坡中，用前向谱元模型 h28w 将斜圆弧上的复场投到局部本征分量。横向奇模与主分量的拍长约为 394.34 μm。保留各自功率、仅移除该奇模与其余场在接收端的互项，可检验快速振荡的来源。')
    data=[['高度','样本','周期 / °','原极差 / dB','移除后 / dB','差分标准差比']]
    for h in (50,100):
        q=survey['h28w','theta'+str(h)]
        data.append([str(h)+' μm',q['n'],n(q['period_from_phase_deg'],3),n(q['fund_db_range'],5),n(q['phase_scrambled_db_range'],5),pct(q['std_1st_difference_after_over_before'],1,2)])
    c.table([76,53,70,94,97,112],data,height=23.,after=8)
    c.paragraph('移除互项后，相邻角度之间的短周期起伏大幅减弱，但仍有慢变的背景损耗。因此，用单调角度曲线外推到整个空间结构，可能错过局部极值，甚至给出相反的替换方向。')
    c.note('沿程保持复振幅。拟合拍长、移除互项和轴向修正只作机理解释，不能作为制造优化后的直接观测。')
    c.sources([('诊断记录',MECH+'/line117_diagnosis.csv'),('本征分解',MECH+'/turn_modes/summary.csv'),('图 20 相位',20),('图 22 干涉',22),('图 28 参考波数',28)])
def local_xt(c):
    first=idx(EM+'/odd_receiver.csv','tier')
    risk=idx(EM+'/incident/high_risk_controls.csv','board','tier')
    exposure=idx('crosstalk_coverage.csv','board')
    q=first['M'];r=exposure['Z1778']
    assert int(r['direct_native_resolved'])==0
    c.title('串扰证据','零交叉后，近邻仍可接收奇模功率','先验证局部的能量转移，再检查长前程、转弯后的出窗、接收端场形与空白背景。')
    c.stripe(f'Z1778 中，100 μm 筛选范围内有 {fmt_sum(r["within_screen"])} 个有向对，{r["parallel_partial_pairs"]} 个对包含可计算的同向平行段。完整端口对尚无可直接填入原生有效掩码的数值。')
    c.section('局部实验为什么采用空白对照')
    c.paragraph('监视器也会接收发射导的模式尾部、辐射和边界反射。移除相邻芯但保留发射、监视位置与传播条件，得到背景读数。有芯功率须高于规定背景至少 10 dB，并检验不同网格的一致性。不能在 dB 域相减后宣称获得了净串扰。')
    c.paragraph(f'第 178 路与第 391 路的平行区，以扩展尾场的纯 Y 奇模作受控输入。对源芯模正交化后，M 级的有芯与空白读数分别为 {n(q["orthogonal_db"],2)} 和 {n(q["orthogonal_blank_db"],2)} dB。这是纯奇模输入下的局部传递，实线路径的奇模占比另由上游决定。')
    pure=[['纯奇模控制','横向 / μm','步长 / μm','半窗 / μm','有芯 / dB','空白 / dB']]
    for k in ['C','M','F','pad']:
        e=first[k]
        pure.append([k if k!='pad' else '宽窗',n(e['h_um'],2),n(e['dz_um'],1),n(e['pad_um'],1),n(e['orthogonal_db'],3),n(e['orthogonal_blank_db'],2)])
    c.table([103,83,83,83,83,82],pure,pt=9.1,height=19.8,after=6)
    c.note('仅在接收投影时消除已知发射芯模的重叠。该操作可降低模板串入，仍不能消除所有数值辐射。')
    c.section('从基模出发，连续保留实际前程')
    rows=[['方案和方向','网格','局部预测','有芯','空白','分辨余量']]
    for tag in ('Z2177','Z1778'):
        for t in ('C','M'):
            v=risk[tag,t];u=v['source']+'→'+v['victim']
            rows.append([tag+'  '+u,t,*[n(v[k],2) for k in ('conditional_local_model_db','active_db','blank_db','margin_db')]])
    c.table([131,47,91,67,70,88],rows,height=22.5,emph=[2],after=9,
        notes='单位 dB。取共同直段末端。余量使用空白及短程波动中较强的一项。局部预测使用模拟前程和近邻耦合模型。')
    c.paragraph('367→196 的局部信号在 M 级超过背景。323→197 即使与局部模型相近，也没有越过空白。两者继续传播到出口时，转弯和出窗会改变背景。相同入口条件下的有芯与空白须一直比较到端口。')
    c.note('完整矩阵以行为发射端、列为接收端，通道编号 1 至 1024。未知值为 NaN，掩码为假。完整端口、局部有效对和工程情景各有独立的数组。')
    c.sources([('掩码统计','crosstalk_coverage.csv'),('局部实算',EM+'/incident/high_risk_controls.csv'),('图 16 矩阵',16),('图 25 分支',25),('图 32 矢量模式',32)])
def stress_xt(c):
    levels=table(EM+'/exposure/receiver_audit/all_results.csv')
    finest=[r for r in levels if r['finest']=='True']
    assert len(finest)==28 and max(float(r['outside_db']) for r in finest)==0
    high=[];body=[['方案','最敏感接收端','接收总和 / dB','中位数 / dB','达 −70 dB 路数']]
    for t in ('Z1778','Z2177'):
        p=table(EM+f'/exposure/{t}_cutoff.csv');x,y=p[-2:]
        assert x['side']=='lower' and y['side']=='upper' and x['max_receiver']==y['max_receiver']
        assert x['count_ge_minus70']==y['count_ge_minus70']
        high.append(x['max_receiver'])
        span=lambda k:n(x[k],3)+' 至 '+n(y[k],3)
        body.append([t,x['max_receiver'],span('strongest_inbound_db'),span('median_db'),x['count_ge_minus70']])
    c.title('串扰压力','把真实的弯曲近邻也列入筛查','这是人为设定的工程压力，实际隔离度仍然未知，数值不能作为可信上限。')
    c.stripe(f'给定沿程奇模功率 1%，两份布局的最敏感接收端分别为第 {high[0]} 与第 {high[1]} 路。较低的最坏接收功率与较少的高风险通道并不一定同时出现。')
    c.section('每个弧长点都采用对应距离的强耦合方向')
    c.paragraph('先算发射中心线上每一点到接收整路的最短距离。将同向直导耦合模型按这个距离沿源路径积分，假设近邻全程同相，再分别对基模、最强奇模的振幅积分取平方。给两组功率分配 99% 和 1% 权重。不同源在接收端按非相干功率相加。')
    c.paragraph('即使两路实际上斜交或反向，这一压力试验仍按同向平行处理。它把空间接近程度转为可比的量，没有计入相位失配和出口传播衰减，也可能漏掉真实制造缺陷。')
    c.table([65,92,126,126,105],body,pt=9.1,height=24,after=7,
        notes='取 140 μm 远端封顶。区间只反映这一给定离散模型的数值积分包络，不包含材料、振幅比例和耦合机制的误差。−70 dB 用作比较标记，并非器件规范。')
    c.section('改变奇模功率比例，最敏感的通道对也可能改变')
    levels={t:[r for r in table(EM+f'/exposure/{t}_limits.csv') if float(r['step_um'])==.5]for t in ['Z1778','Z2177']}
    c.paragraph('用相同的 100 μm 远邻封顶作比较，Z1778 在只含基模时最强单对的模型压力约为 −170.22 dB。若沿程有 0.1% 奇模，最强单对达到 −74.94 dB。奇模比例增至 1% 则为 −64.94 dB。Z2177 的最强单对也从 197→332 变为 196→367。')
    assert n(levels['Z1778'][2]['peak_upper_db'],2)=='−64.94' and levels['Z2177'][0]['source']=='197'
    c.section('独立地将每个接收端与所有 1023 个源相配')
    data=[['方案和通道','100 μm','140 μm','200 μm','260 μm']]
    for t,j in [('Z1778',324),('Z1778',1),('Z2177',367),('Z2177',403)]:
        v=[r for r in finest if r['board']==t and int(r['receiver'])==j]
        assert len(v)==4
        data.append([t+'  #'+str(j),*[n(r['sum_db'],4) for r in v]])
    c.table([144,92,92,92,92],data,height=22,emph=[1,3],after=8)
    c.paragraph('表中各列单位为 dB。对风险较高的通道，140 到 260 μm 的远邻处理只改变约万分之一 dB。弱端却可改变数 dB 甚至更多。给微弱信号按小数点后差异排序没有依据。')
    c.sources([('几何积分',EM+'/exposure/README.md'),('全部来源复算',EM+'/exposure/receiver_audit/all_results.csv'),('图 38 远邻',38)])
if __name__=='__main__':
    c=Book('evidence_check',True)
    for f in [crossing,phase,local_xt,stress_xt]:f(c)
    c.save()

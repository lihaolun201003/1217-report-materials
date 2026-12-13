"""Continuous histories and the limits of the receiver experiment."""
from brief_chapters import *
SUP=NAT+'/supplement/'
def history(c):
    comp=table(MECH+'/whole/native_whole.csv')+table(SUP+'whole_routes.csv')
    data={(r['board'],int(r['route_id']),r['tier'][-1],r['scope']):r for r in comp}
    assert len(comp)==len(data)==30
    q=obj(SUP+'route118.json')
    f=data['Z1778',16,'F','fund']
    c.title('连续整路','把各段损耗相加，会漏掉多少传播历史','15 组整路与等长直导对照。全程沿同一路光场推进，输出功率加回三维弧长对应的传播衰减。')
    c.stripe(f'第 16 路的 F 级基模损耗比部件预算低 {n(-float(f["BP_minus_sum_db"]),5)} dB。第 118 路从 M 级换到 U 级，基模损耗相差 {n(-q["exit_delta_fund_db"],5)} dB。两种差别均大于多组优化方案之间的均值差。')
    c.section('整路 BeamPROP 与局部预算')
    a=[['板与通道','网格','基模整路','基模预算','基模差','全导模差']]
    for k,net,t in sorted({k[:3] for k in data},key=lambda a:(a[0],a[1],'MFU'.index(a[2]))):
        v=data[k,net,t,'fund'];u=data[k,net,t,'guided']
        a.append([k+'  /  '+str(net),t,n(v['native_with_propagation_db'],6),n(v.get('v3_db',v.get('v3_isolated_db')),6),delta(v['BP_minus_sum_db'],6),delta(u['BP_minus_sum_db'],6)])
    c.table([102,54,89,89,89,89],a,emph=[3,7,8,12],pt=9.35,height=19.2,after=6,
        notes='单位 dB，差值取整路减预算。第 610 路只检查原始 Z1778。第 697 路仅有 Z2188 的整路记录，不能据此比较两种布线。样本有意覆盖敏感路线，不推断全板平均残差。')
    c.section('第 118 路的分歧集中在末次升降')
    c.paragraph(f'对齐 {fmt_sum(q["n_matched_samples"])} 个原始监视位置。通过 {n(q["long_straight_mm"],3)} mm 直段后，进入末次升降前两级基模损耗只差 {n(abs(q["before_delta_db"]),5)} dB。到 {n(q["first_above_005_after_long_straight_mm"],2)} mm，差值已超过 0.005 dB。出口全导模和窗口功率折算的损耗分别相差 {n(abs(q["exit_delta_guided_db"]),4)} 和 {n(abs(q["exit_delta_window_db"]),4)} dB。',after=6)
    c.paragraph(f'由直导拍长外推，奇偶模相位可错开约 {n(q["beat_slip_magnitude_deg"],1)}°。事先登记的相位模型复现两级基模读数，误差均小于 0.000253 dB。两级同时改变了横纵网格与窗口，这个吻合只能解释离散计算，连续极限仍未确定。',after=5)
    c.note('M 和 U 的横向步距分别为 0.25 和 0.20 μm，纵向为 1 和 0.5 μm，半窗为 24 和 26 μm。保留两种结果，均未替换 v3.0 的部件系数。')
    c.sources([('整路记录',MECH+'/whole/native_whole.csv'),('补充记录',SUP+'whole_routes.csv'),('预登记复查',SUP+'route118_prediction.csv'),('共同采样',SUP+'route118_trace.csv'),('图 45',45)])
def xt_tail(c):
    p=X+'/modal/'
    cases=obj('evidence/audit/port_contrast.json')['cases']
    v=idx(p+'local_margins.csv','board','tier','location')
    assert len(v)==24 and all(r['full_pair_valid']=='False' for r in v.values())
    c.title('串扰证据','接收导出口能否排除空白背景','选择 Z1778 的第 323 路至第 197 路、Z2177 的第 367 路至第 196 路，分别跟随接收导至出口。')
    c.stripe('两个局部实验的出口信号在四套配置下都超过背景至少 10 dB。它们覆盖了实际入射前程和接收余段，但未包含两个完整端口之间的全部耦合，整板有效掩码保持为空。')
    c.section('沿程分辨能力随位置改变')
    rows=[['路径和监视位置','有芯','空白','判别底','余量','局部判定']]
    for k,name,labels in [('Z1778','323 → 197',[('common','共程末'),('after_separation','分离后 5 mm'),('before_last_turn','末弯前'),('output','接收端')]),('Z2177','367 → 196',[('common','共程末'),('output','接收端')])]:
        for loc,label in labels:
            r=v[k,'F',loc]
            rows.append([name+'   '+label,*[n(r[key],2) for key in ('active_db','blank_db','floor_db')],delta(r['contrast_db'],2),'通过' if r['local_pass']=='True' else '未通过'])
    c.table([163,71,74,74,58,70],rows,pt=9.35,height=22.,emph=[4,6],after=8,notes='F 级，单位 dB。各读数按发射导入口功率归一化。取监视面前约 25 μm 的空白峰值与有芯功率极差中较大的一项作判别底，余量为有芯功率除以该值后换算的 dB。')
    c.paragraph('第 323 路与第 197 路共程 6.25 mm。分离时发射导逐渐离开局部窗口，空白功率短时升高，至末弯前已明显回落。即使 F 级在末弯前通过，宽窗 W 级的同一处余量也只有 1.29 dB。',after=6)
    c.section('只比较两个实验的最终接收面')
    a=[['方向','C','M','宽窗 W','F','极差','最低余量']]
    for s in cases:
        a.append([str(s['source'])+' → '+str(s['receiver']),*[n(v[s['board'],t,'output']['active_db'],3) for t in 'CMWF'],n(s['max_change_db'],3),n(s['minimum_local_margin_db'],2)])
    c.table([94,70,70,74,70,60,74],a,height=23,pt=9.3,after=8)
    c.paragraph('这些有芯功率保留了局部散射、尾场与模式转换。完整双路的其余区段、发射导离窗后的反馈、其他通道的同时激励和相干叠加均未验证。矩阵中未覆盖的单元保持缺失，不能从这两个数外推最坏累计串扰。',after=5)
    c.section('数值背景本身也有峰值')
    c.paragraph('读取 F 级沿程采样，Z1778 的空白信号在共程结束后约 2.35 mm 达到 −48.78 dB。Z2177 在约 2.31 mm 达到 −47.76 dB。这些峰值来自移除了接收芯的对照，不能解释成两路之间发生了同等强度的功率交换。',after=6)
    c.note('第二组包含 22.61 mm 共程。图 47 从两导分离处开始标距离，读图时可同时核对两条空白曲线和接收面的位置。')
    c.sources([('原始对照',p+'port_1778/continuous_checks.csv'),('弯曲近邻',p+'bent_neighbour/continuous_checks.csv'),('24 个监视面',p+'local_margins.csv'),('独立回读','evidence/audit/port_contrast.json'),('图 47',47)])
if __name__=='__main__':
    c=Book('boundaries_check',True)
    for a in (history,xt_tail):a(c)
    c.save()

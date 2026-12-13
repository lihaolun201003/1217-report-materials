"""Two additional sections for the matched-profile and independent audits."""
from brief_chapters import *
def guarantee(c):
    folder=MIP+'/robust32'
    data=idx(folder+'/scenarios.csv','scenario')
    cert=obj(folder+'/R4/verified_minimax.json');alt=obj(folder+'/R4/verified_alternate.json')
    assert cert['lower']==alt['upper']==-2615580019 and cert['states']==133191 and alt['states']==110977
    assert len(data)==32 and all(float(r[t+'_peak_gain_db'])==0. for r in data.values() for t in ('R3','R4'))
    c.title('稳健选择','32 个情景里，最少能改善多少','将每份方案与相同情景下的原板逐一配对。比较的是全板平均损耗降幅，单位 dB。')
    c.stripe('固定 1778 次升降且逐情景保持原板峰值，R4 的最小平均降幅为 0.002554 dB。与名义优先的 R3 相比，R4 在名义条件下少改善 0.001018 dB。')
    c.section('在相同的 8318 条候选中选择')
    c.paragraph('排除缺少任一必要响应、含平面保守计费或超过原板任一情景峰值的路线。R3 最小化名义均值。R4 将每个情景的平均损耗减去原板同情景均值，再把最大的差值降到最低。',after=7)
    a=[['条件','O0 均值','R3 降幅','R4 降幅','R4 峰值','限制路']]
    for k,t in [('v3','名义预算'),('h24w_contrast_minus','前向 24，折差减小'),('h28w_contrast_minus','前向 28，折差减小'),('contrast_minus','局部，折差减小'),('width_plus','局部，芯宽增大')]:
        v=data[k]
        a.append([t,*[n(v[x],6) for x in ('O0_mean_db','R3_mean_gain_db','R4_mean_gain_db','R4_max_db')],v['R4_worst_net']])
    c.table([131,83,83,83,83,48],a,height=21.,pt=9.15,emph=[2,4],after=6,
       notes='受舍入影响，表中最小值看似并列。R4 的限制情景是同网格局部差分的折射率差减小 5%。前向 24 和 28 为两种谱元分辨率。')
    c.section('整数证明对应的是哪一个目标')
    c.paragraph('32 项均按每条路线 10^−9 dB 量化。假设还能改善一个整数单位，构成联合不等式。非负组合给出下界，排除不可能的选择，再穷举互补分支。两份证明分别重放 133,191 与 110,977 个状态。上下界同为 −2,615,580,019 / (1024 × 10^9) dB。',after=7)
    c.section('最小平均收益的限制')
    c.paragraph('相对 O0，R4 更换 444 路。名义条件下 185 路改善、200 路变差。第 742 路在前向 24 的折射率差增大情景中多损耗 0.301840 dB。控制全板峰值仍允许单路变差。',after=6)
    c.note('32 个情景没有概率权重。若按同一部件共享的局部压力区间考察，R4 减 O0 的均值范围为 −0.007796 至 +0.002349 dB，仍可能反转。')
    c.sources([('逐情景',folder+'/scenarios.csv'),('逐路风险',folder+'/R4/route_risk.csv'),('主证明',folder+'/R4/verified_minimax.json'),('第二证明',folder+'/R4/verified_alternate.json'),('共享误差',folder+'/shared.csv'),('图 49',49)])
def receipts(c):
    raw=obj('evidence/audit/native_index.json')
    check=obj('evidence/audit/distance_validation.json')
    late=idx(NAT+'/supplement/late_grids.csv','id','scope')
    q=late['7a6d4befd1a35f7ebd51','fund']
    assert raw['attempts']==2583 and raw['flagged']==32 and raw['paired']['n']==619 and raw['supplement']['n']==10
    assert check['selected_boards']['solution_count']==74 and check['forbidden_pairs']['confirmed']==62871
    assert check['selected_boards']['distinct_co_selected_option_pairs']==1847648
    assert .0053765<float(q['difference_v3_db'])<.0053767
    c.title('证据审计','从原始记录到上下界的独立复核','分别检查光学收据、曲线距离、逐项预算和整数证明。文件完整性与数值收敛采用不同标准。')
    c.stripe('原生文件复读无摘要差异。停派后没有启动新的原生求解，15 个在途进程均正常退出。最后结束的第 235 路仍未通过基模 0.005 dB 筛选。')
    c.section('原生记录的数量与用途')
    a=[['记录层次','数量','复核范围'],['外部求解进程','2,583','含 32 条异常或需单列解释的记录'],
       ['原生文件','51,521','本地重新读取，核对执行收据及 SHA-256'],['冻结配对','619','609 条标架记录与 10 个笛卡尔双弧'],
       ['补充配对','10','另核对 7 份直参考及实际接收面'],['历史整板逐路','24,576','12 份设计，每份 1024 路，两种口径']]
    c.table([122,71,317],a,pt=9.6,emph=[3,4],height=21.8,left=(0,2),after=7,
         notes='脚本独立重算逐路分量，最大差 2.23 × 10^−15 dB 以内。该误差只衡量算术复算。')
    c.section('停派后的实际变化')
    c.paragraph('第 235 路的 Z 档读数为 0.280058 dB，冻结时 X 档为 0.274681 dB。更细一档高出 0.005377 dB，仍落在原压力区间。仅将新获得的四个同类部件读数代入作差，原板名义均值增加 0.00000525 dB，O1 和 O2 的均值均不受影响。',after=6)
    c.section('上界检查可行性，下界检查互斥关系')
    c.paragraph('另一套程序从原始端点和圆心重建 108,577 段线弧，无需优化器的分段编号。用解析投影极值和区间二分检查 74 份解中共同出现的 1,847,648 对不同候选，均通过。独立核对端口、切向、升降与全部 20 个高度。',after=6)
    c.paragraph('对原库中的每条冲突边，另找出一对距离低于规则的点。62,871 条均有见证，其中 40,272 条使用同层 80 μm 规则，其余使用 50 μm。最接近阈值的见证仅差约 0.00000243 μm。',after=5)
    c.note('独立浮点净距复核的容差为 0.000002 μm。以上数字只描述名义坐标与证明重放，对制造裕量和实测干扰均无保证。')
    c.sources([('原生台账','evidence/audit/native_index.json'),('补充网格',NAT+'/supplement/late_grids.csv'),('整板变化',NAT+'/supplement/board_sensitivity.csv'),('几何审计','evidence/audit/distance_validation.json'),('冲突见证','evidence/audit/geometric_edges.csv.gz')])


"""Board evidence, directional masks and robustness analysis."""
from report_common import *
def g4_page(p,d):
    p.page('03   整板串扰','G4 的局部强耦合集中在少数小角交叉','g4_event_terms  /  g4_projected  /  near_g4_agreement  /  check_g4_history')
    p.figure(5,gap=4)
    p.section('局部交叉复核   /   相对入射基模的功率，单位 dB')
    v=d.t('near_g4_agreement','1 order by event,source,h,dz')
    rows=[]
    for (e,i,j),h in v.groupby(['event','source','receiver']):
        r=h.iloc[0]
        rows.append([str(e),pairname(i,j),f(r.angle,3)+'°',' / '.join(f(x) for x in h.active_db),
            f(db(r.power)),f(h.bpm_model_delta_db.abs().max(),3),f(h.margin_db.min())])
    p.table(['编号','通道对','夹角','原生 BeamPROP','独立传播','最大差','裕量'],rows,[45,76,62,116,69,61,57],'llrrrrr',
        n=9.25,rowh=19.4,compact=True)
    p.note('原生结果逐档列出。编号 542、568、586 各一档，581 两个方向各两档。数值背景取末段波动与匹配空白中的较大者。两种方法均采用前向标量近似，符合程度只支持局部数量级。')
    s=d.note('strong_share')
    p.para(f'一阶近似未通过内部筛选的强交叉共 {int(d.note("strong_events"))} 处。按角度、两臂曲率及镜像关系归并为 {int(d.note("checked_geometry_count"))} 组真实几何。逐组用独立分步傅里叶方法计算两种发射方向及匹配空白。横向网格为 0.25 和 0.175 µm，纵向步长不超过 0.35 和 0.175 µm。两档最大差 {f(d.note("max_mesh_db"),3)} dB，最低裕量 {f(d.note("min_margin_db"))} dB。')
    p.para(f'在 G4 的局部交叉功率和中，以上 44 处贡献 {P(s)}。只保留这些事件，743 的峰值为 {f(d.board("G4","shallow").max_rx_db,4)} dB，计入其余交叉后为 {f(d.board("G4","cross_local").max_rx_db,4)} dB。强弱排序主要由这批真实小角弧线决定。')
    a=d.one('check_g4_history',"level='F28' and operator='BeamPROP' and uncertain='guided'")
    p.para(f'历史 F28 模式记录在第 542 处交叉前 {f(a.before_event_um,1)} µm 给出基模功率 {a.P0:.4f}、奇模功率 {a.Podd:.4f}。只缩放基模，699→16 变为 {f(a.scaled_fund_db)} dB。假设到局部入射面无模式再分配、耦合算子无增益，允许奇模任意相位后为 {f(a.passive_min_db)} 至 {f(a.passive_max_db)} dB。此检验未含辐射和后续传播。',n=10.2,lead=16.6,gap=0)
def evidence_page(p,d):
    p.page('03   整板串扰','先确定接收方向，再区分三种证据','board_manifest  /  board_summary  /  board_masks  /  evidence_candidates  /  raw_directional_arc',
        '矩阵第一个下标是发射通道，第二个下标是接收通道。每板有 1024 × 1023 = 1,047,552 个非对角有向对。接收端的累计功率沿同一列求和。')
    p.section('原生仿真   /   完整输入到指定输出')
    v=d.t('board_manifest').set_index('board');b=d.t('raw_board_compare').set_index('board')
    rows=[]
    for name in FOCUS:
        q=v.loc[name];r=b.loc[name]
        rows.append([case_name(name),str(int(r.lifts)),f'{q.cross_events:,}',f'{q.near:,}',str(q.observed),str(q.native_valid),str(q.model_valid)])
    p.table(['方案','升降数','交叉数','100 µm 近邻','原生局部对','原生绝对对','模型绝对对'],rows,[72,52,55,82,73,73,73],n=9.1,rowh=21.5,compact=True)
    p.note('近邻为既有几何筛选的有向对。原生局部对按已登记的真实结构去重，包括未超过背景的读数。交叉数按物理事件计。末两列为通过完整证据链验收的有向对数。')
    p.para('模块化原生试件覆盖了部分交叉、平行段和升降窗口。验收同时要求正确的指定输出、完整作用区、入射与受端校准、复场方向、匹配空白、足够信噪比、边界和网格验证。未覆盖项保留未知，因此四板的绝对最大单对、峰值受端、均值、P95 和 P99 均未知。')
    p.section('工程模型   /   可核对的方向子集，单位 dB')
    rows=[]
    for k in FOCUS:
        q=d.board(k,'trace_s')
        rows.append([case_name(k),f'{int(q.covered_pairs)} / {int(q.covered_receivers)}',pairname(q.source,q.receiver),
                     f(q.max_pair_db),f(q.max_rx_db),f(q.mean_db),f(q.p95_db),f(q.p99_db)])
    p.table(['方案','有向对 / 端','最强方向','单对','累计峰值','均值','P95','P99'],rows,
            [70,71,73,54,62,54,54,54],n=9.05,rowh=21.5,compact=True,align='lclrrrrr')
    p.note('每个受端只累加通过检验的源，均值及分位数只在有贡献的受端中计算。单对峰值和累计峰值相同，源于峰值列的单一主导贡献。不能跨不同覆盖范围直接作器件排名。')
    p.para('对两种弧长参数分别做三模式相位积分，使用实际前后程。检查最近两档步长、140 至 220 µm 局部窗口、传播基和两种参数化。功率变化均须不超过 1 dB，复场数值差还须低于信号至少 10 dB。表中只保留同时通过的有向对，取源弧长结果。这个差值检验不替代原生空白。')
    p.para('O0 和 O2 的最强方向均为 183→399。该最近作用区的间距为 50.00 µm，夹角约 0.679°。只计同向平行直段并通过灵敏度检查时，两板的最强方向变成 323→197，约 −110.04 dB。采用的作用区不同，通道排序也会改变。')
    p.section('条件压力   /   所有源均发射单位功率')
    p.para('将每个有向对的条件比值记为 Pij。受端 j 的累计功率为所有 i≠j 的 Pij 之和。最大单对直接取最大的 Pij，累计峰值取最大列和。均值取列和的算术平均，再以 10 log10 换算。P95 和 P99 在列和上按线性插值求分位数。不同源之间不叠加相位。',gap=0)
def pressure_page(p,d):
    p.page('03   整板串扰','零交叉移除了强耦合结构，净收益依赖模型','board_summary  /  board_receivers  /  board_comparison  /  g4_event_terms  /  raw_sem_qa')
    p.figure(6,gap=4)
    p.section('拆开交叉项   /   接收端累计峰值，单位 dB')
    rows=[]
    for k in FOCUS:
        vs=[d.board(k,key) for key in ['sem_0','sem_1','sem_100','combined','combined_path']]
        rows.append([case_name(k)]+[f(v.max_rx_db) for v in vs]+[str(int(vs[3].n_ge_m60))])
    p.table(['方案','纯基模','1% 奇模','纯强奇模','加入交叉','另计距离权重','达 −60 dB 端数'],rows,
            [73,56,59,66,66,83,87],n=9.05,rowh=21,compact=True)
    p.note('前三列都排除交叉对。后两列沿用 1% 奇模的非交叉项。最后一列按加入交叉、未加距离权重的累计值统计。极低的基模数字只是模型输出，不代表可分辨水平。')
    p.para('非交叉项根据真实路径间距积分，径向谱元系数取采样方位包络。基模与奇模功率按 0.99 和 0.01 加权。100 µm 以外沿用 100 µm 的尾项，忽略实际相位失配与反向选择。原数据把这一档记为 upper。它只表示模型的高侧情景，不能充当全波严格上界。')
    p.para(f'G4 旧压力情景排除了 2,442 个含交叉的有向对，峰值端 612 主要受 610 和 611 两路影响。按方向核对 1,283 处交叉得到 {int(d.note("p3_count")):,} 个 P3 和 {int(d.note("p4_count"))} 个 P4 项。其中 88 项采用弧线标量传播，余下 2,478 项采用已有切线一阶模型。每处按单位局部基模作用，{int(d.note("repeated_pairs"))} 个多交叉有向对内按功率相加。含交叉对只计这些交叉，未另加该对的近邻项。')
    a=d.board('G4','combined');b=d.board('O2','combined')
    p.para(f'加入交叉后，G4 峰值端由 612 变为 743，后者累计功率约为一个单位源的 {P(lin(a.max_rx_db))}。交叉项另按历史每毫米 0.005 dB 对源前程和受端后程加权，峰值仍为 743。该对照未模拟后程的模式筛选、再散射或多路径相位。')
    p.focus(f'G4 与 O2 的条件峰值相差 {f(a.max_rx_db-b.max_rx_db)} dB。这个差同时包含交叉与近邻几何变化。零交叉的结构优势明确，现有数据不能给出仅由去除交叉造成的绝对改善量。',0,0)
def trade_page(p,d):
    p.page('03   整板串扰','O2 的平均与尾部下降，峰值变化很小','board_comparison  /  check_o2_changes  /  raw_refinement  /  raw_board_compare')
    p.figure(7,gap=4)
    p.section('O2 减 O0   /   正值表示串扰增加，单位 dB')
    rows=[];items=['max_pair_db','max_rx_db','mean_db','p95_db','p99_db']
    for k,t in [('sem_1','全部编号对，1% 奇模'),('same_no_counter','共同排除反向平行段'),('matched_trace_s','共同近邻，源弧长'),('matched_trace_r','共同近邻，受端弧长'),('matched_co','共同同向平行段')]:
        v=d.change(k);n=int(d.board('O2',k).covered_pairs)
        rows.append([t,f'{n:,}']+[signed(v[key]) if abs(v[key])>=.0005 else '0.000' for key in items])
    p.table(['比较口径','共同有向对','单对','峰值','均值','P95','P99'],rows,[139,70,55,56,56,54,54],n=9.15,rowh=20.15,
            compact=True,accent=(0,))
    p.note('前两行是条件压力情景，后三行为模型子集。最近邻两行均覆盖 122 个受端。同向直段行覆盖 114 个受端。表中 0.000 表示差值在所示精度内为零。')
    t=d.t('check_o2_changes').set_index('receiver');c=d.change('sem_1')
    p.para(f'在 1% 奇模情景，O0 的峰值端是 324，O2 为 391。324 本身下降 {f(-t.loc[324].change_db)} dB，391 上升 {f(t.loc[391].change_db,3)} dB。全板有 {int(c.rise_1db)} 个受端上升超过 1 dB，{int(c.drop_1db)} 个下降超过 1 dB。既有 0.4 µm 步长的复核给出峰值差 +0.0225 dB，与基础步长接近。')
    p.para(f'最大升幅在 387，变化 {signed(t.loc[387].change_db,2)} dB。O2 的 396→387 占该列 {P(t.loc[387].new_share)}，但它是反向平行对。共同去掉这类通道对后，387 的差缩至 {signed(t.loc[387].noncounter_difference_db,4)} dB。该变化是方向假设的敏感性，不能直接当作输出端恶化。')
    a=d.one('raw_board_compare',"board='Z1778'");b=d.one('raw_board_compare',"board='O2'")
    p.focus(f'沿用已有 v3 基模记录，平均损耗由 {f(a.v3_fund_mean_db,4)} 降至 {f(b.v3_fund_mean_db,4)} dB，最差值由 {f(a.v3_fund_max_db,4)} 降至 {f(b.v3_fund_max_db,4)} dB。与串扰结果合看，局部风险发生转移，尚无稳定的全板代价。',0,0)


from report_common import *

def spacing_page(p,d):
    p.page('02   三维近邻','50 µm 适用于哪些平行长度和奇模份额','near_spacing  /  raw_radial  /  raw_poses  /  near_process_rule  /  near_parallel_sections')
    p.figure(3)
    v=d.t('near_spacing',"length_mm=100 AND odd_fraction=0.01 order by target_db DESC")
    rows=[]
    for r in v.itertuples():
        lim='> '+f(r.range_mm) if r.length_limit_exceeds_range else f(r.max_length_mm_in_range)
        rows.append([f(r.target_db,0),f(r.minimum_spacing_um),pct(r.max_odd_at_length,4 if r.target_db==-60 else 3),lim])
    p.table(['单对目标 / dB','所需间距 / µm','50 µm 允许奇模份额','50 µm 允许长度 / mm'],rows,[87,111,140,137],
        n=9.45,rowh=21,accent=(2,))
    p.note('前两项设计量按 100 mm 计算。求间距、长度时设奇模占 1%。超过 108.75 mm 表示在已有长度范围内尚未触及阈值。四个目标仅用于说明设计余量，未替项目设定合格线。')
    p.section('这些条件怎样得到')
    r=d.one('raw_radial','d=50')
    p.para(f'相同材料和截面的两条波导按零失谐传播。设奇模功率份额为 η，单对功率为 (1−η) sin²(κ0 L) + η sin²(κ1 L)。在 50 µm 处，谱元模型给出 κ0 = {r.max_k0:.3e}、κ1 = {r.max_kodd:.3e}，长度单位为 µm。二者分别取方位包络，奇模耦合矩阵取最大奇异值。极弱基模项只作模型量。')
    s=d.one('raw_poses',"cohort='finest_per_geometry' AND omission_screen=1 AND metric='eta' AND threshold=.01")
    p.para(f'既有模式传播中，按几何保留最细档且通过遗漏项检查后，有 {int(s.unique_geometries)} 个几何、{int(s.stations)} 个站点。奇模份额中位数为 {pct(s["median"],3)}，范围 {pct(s["min"],3)} 至 {pct(s["max"],3)}，其中 {int(s.at_least)} 个站点达到 1%。因此 1% 是压力假设，不能解释为总体分位数或上限。')
    p.focus('O0 与 O2 的既有同向层间平行段最长 6.75 mm。G4 则有 50 µm 间距持续 108.75 mm 的区段。前者在所示单对条件下有余量，后者要检查奇模激励和串扰指标。',gap=0)
def near_page(p,d):
    p.page('02   三维近邻','同层、层间及多波导耦合的数量级','near_observations  /  raw_cross_method  /  raw_fdtd_near  /  raw_arrays  /  raw_angle_projection',
        'X、Y 表示沿局部横向或高度方向为奇对称的空间模式。下表的同层试件把中心线水平分开 50 µm，用于隔离方向效应。既有零交叉工艺规则另给同层平面间距 80 µm。')
    p.section('原生仿真   /   50 µm 间距，10 mm 作用长度')
    cases=[('同层','X 奇模','same_X'),('同层','Y 奇模','same_Y'),('层间','Y 奇模','cp_run_axial_0_50_M_Y_10000'),
           ('层间','基模','cp_run_axial_0_50_M_0_10000'),('层间三波导','Y 奇模','cp_run_triple_0_50_M_Y_10000')]
    q=d.t('near_observations').set_index('case_key');rows=[]
    for shape,mode,k in cases:
        r=q.loc[k];rows.append([shape,mode,f(r.raw_db),f(r.blank_db),f(r.margin_db),'局部可辨' if r.local_screen else '背景未分开'])
    p.table(['结构','发射模式','信号 / dB','空白 / dB','裕量 / dB','结论'],rows,[94,87,78,77,78,86],'llrrrc',n=9.65,rowh=21.5)
    p.note('均为 BeamPROP 受端导模和。裕量采用匹配空白与末段波动形成的背景，沿用各试件的既有定义。三波导行只有一个发射源，读数是其中一条相邻臂的功率。')
    same=d.native('same_X');v=d.native('same_Y')
    p.para(f'同层只改变入射奇模方向，功率相差 {f(same.active_db-v.active_db)} dB。层间强奇模的两档 BeamPROP 读数相差约 0.003 dB，独立谱元结果为 −42.93 dB，FemSIM 的 Ey 候选为 −42.50 dB。这里可辨的是强奇模条件下的局部耦合。')
    fd=d.one('raw_fdtd_near','d_um=50 and z_um=18')
    p.para(f'已有 FullWAVE 层间短试件中，X 奇模离发射面 {f(fd.from_launch,1)} µm 的末截面读数为 {f(fd.all_raw_dB)} dB，空白为 {f(fd.all_blank_dB)} dB。这个短段没有分辨出耦合信号。基模也不能据 10 mm 试件的低读数断言无串扰。')
    p.section('真实几何   /   最强同向平行段的 1% 奇模条件值')
    v=d.t('near_parallel_sections',"sense='co' AND board in ('G4','Z2177','Z1778','O2')")
    tab=[]
    for k,lev in [('G4',0),('Z2177',0),('Z1778',0),('O2',0),('O2',1)]:
        s=v[(v.board==k)&(v.is_same_height==lev)].sort_values(['f1_ind_db','source'],ascending=[False,True]).iloc[0]
        tab.append([case_name(k),'同层' if lev else '层间',pairname(s.source,s.receiver),f(s.gap_um,3),f(s.length_um/1000),f(s.f1_ind_db)])
    p.table(['方案','类别','示例通道对','中心距 / µm','长度 / mm','局部值 / dB'],tab,[81,56,88,87,75,83],'lllrrr',n=9.5,rowh=20)
    p.note('同一结构在两个方向可能并列。表中使用实际横向偏移的耦合系数。在 O2 登记的同层直段中，同向、反向的最小间距分别为 82.319 和 81.719 µm。')
    p.section('不同高度的投影交叉与多邻居')
    u=d.t('raw_angle_projection',"d_um=50 and length_mm=10 and yaw_deg in (0,0.5,1) order by yaw_deg")
    p.para('两层相距 50 µm，作用窗长 10 mm。以平行为对照，斜交时投影在窗中心相交。偏角为 0°、0.5°、1° 时，弱耦合模型在 1% 奇模下依次为 '+'、'.join(f(x) for x in u.odd_power_1pct_incoherent_db)+' dB。偏角缩短有效耦合长度并引入失配。')
    w=d.t('raw_arrays',"d_um=50 and L_mm=100 and input_odd_fraction=.01").set_index('layout')
    p.para('相同 50 µm、100 mm、1% 奇模条件下，各外部通道以单位功率非相干发射。单邻、两侧各一邻、六邻环形的中心累计值依次为 '+'、'.join(f(w.loc[k].incoherent_db) for k in ('pair','triple','ring7'))+' dB。仅凭最小距离无法限制多源总功率。',gap=0)
def real_page(p,d):
    p.page('02   三维近邻','指定真实通道的串扰分别走向哪个端口','near_routes  /  near_beam_pairs  /  near_fem_replay  /  raw_reverse  /  raw_cluster',
       '真实几何按作用区和传播方向对齐。局部接收截面、邻路输入端与邻路指定输出端对应不同物理量。')
    v=d.t('near_routes',"in_focus=1")
    p.section('工程模型   /   同向平行段，单位 dB')
    psel=[('Z1778',178,391),('Z1778',323,197),('Z2177',367,196)]
    rows=[]
    for k,i,j in psel:
        r=d.real(k,i,j)
        rows.append([pairname(i,j),f(r.gap_um,3),f(r.length_mm),pct(r.odd_incident_fraction,3),f(r.co_section_strong_odd_db),
                     f(r.co_mixed_local_db),f(r.co_db)])
    p.table(['方向','距 / µm','长 / mm','入射奇模','纯强奇模','混合局部','含前后程'],rows,[75,60,60,67,65,65,73],n=9.25,rowh=22,compact=True)
    p.note('前两对在 O0 和 O2 的几何和本项读数相同，第三对在 Z2177。混合局部采用原模式传播的相位和幅度。末列只计同向直段的相互作用与两侧传播，未覆盖所有近邻。')
    k=d.real('Z2177',367,196)
    p.para(f'367→196 的平行段间距为 {f(k.gap_um,3)} µm。沿全路另有 {f(k.nearest_anywhere_um)} µm 的最近点，切线夹角 {f(k.nearest_angle_deg,3)}°。若直接按 50 µm 平行 22.61 mm 计算，会把两处不同结构混在一起。')
    p.section('局部原生结果   /   强奇模与超模分裂')
    a=d.native('178_matchedM');b=d.native('178_mesh')
    p.para(f'178→391 的横向偏移约 −4.365 µm，高度差 50 µm。纯 Y 奇模发射时，BeamPROP 的 0.25 与 0.20 µm 横向网格分别给出 {f(a.active_db)}、{f(b.active_db)} dB。纵向步长由 1 改为 0.5 µm，左边界另移 0.1 µm。两档差 {f(abs(a.active_db-b.active_db))} dB，最小背景裕量 {f(min(a.margin_db,b.margin_db))} dB。')
    h=d.t('near_fem_replay',"band='odd' ORDER BY pad_um")
    tab=[]
    for k,i,j in psel:
        sub=h[h.source==i]
        tab.append([pairname(i,j),' / '.join(f(x,0) for x in sub.pad_um),' / '.join(f(x,3) for x in sub.conditional_best_db),
                    f(sub.display_floor_db.iloc[0]),f(np.ptp(sub.conditional_best_db),3) if len(sub)>1 else '—'])
    p.table(['真实结构','外扩 / µm','奇模最强通道 / dB','位数背景 / dB','窗口差 / dB'],tab,[81,81,131,99,84],n=9.55,rowh=21.75)
    p.note('FemSIM 由 12 个矢量超模重算通量正交子空间，再取传输矩阵的最大奇异值平方。位数背景只反映有效折射率输出精度。三对的基模分裂均未通过该检验。破折号表示没有相应对照。')
    u=d.real('O2',178,391)
    p.para(f'在 178→391 上，纯强奇模的模型读数为 {f(u.co_section_strong_odd_db)} dB。换成真实前程的混合场后，奇模只占 {pct(u.odd_incident_fraction,3)}，并且方向与最强耦合态不同，局部值降至 {f(u.co_mixed_local_db)} dB。再投影到后程的接收模态，得到 {f(u.co_db)} dB。这三个量分别回答不同的入射与接收问题。')
    p.section('387 与 396   /   反向平行的近邻')
    a=d.real('O2',387,396);b=d.real('O2',396,387)
    p.para(f'O2 中两路以 {f(a.gap_um,3)} µm 间隔反向平行 {f(a.length_mm)} mm。以 387 或 396 发射，局部耦合波沿邻路反向返回其输入端。模型的 387→396 与 396→387 输入端比值分别为 {f(a.counter_model_IN_to_IN_only_db)}、{f(b.counter_model_IN_to_IN_only_db)} dB。两路指定输出端的串扰均未知。')
    p.section('多个邻臂同时存在时')
    p.para(f'O2 的 h28w 传播模型包含 {int(d.note("cluster_count"))} 个多邻居局部区段，最多 {int(d.note("cluster_max_n"))} 个邻臂。同一入射源下，多波导联立传播与逐对局部功率和之差最大 {d.note("max_cluster_difference"):.2e} dB。这个结果只检验既有弱耦合子集，不能用于多源整板绝对验收。',gap=0)
def background_page(p,d):
    p.page('02   三维近邻','末端信号高于空白，仍需检验中间传播和边界','near_tail_checks  /  raw_native_2020  /  raw_branch_window  /  near_beam_pairs  /  raw_short_exposure')
    p.figure(4)
    p.section('323→197 与 367→196   /   开窗分段传播')
    t=d.t('near_tail_checks','1 order by source')
    rows=[[pairname(v.source,v.receiver),f(v.native_f_common_db),f(v.native_f_terminal_db),f(v.ind_f_terminal_db),
         f(v.fft_mw_db),f(v.margin_5750_db),f(v.margin_f_db)] for v in t.itertuples()]
    p.table(['通道对','共同段末','原生 F','独立 F','独立 MW','5.75 mm 裕量','末端裕量'],rows,[68,65,60,60,69,87,65],n=9.15,rowh=21.5,compact=True)
    p.note('单位 dB。F 为各方法的细化档，MW 为独立方法的加宽窗口档。表中共同段末为原生 F 读数，5.75 mm 位于共同段之后。')
    x=t.iloc[0];y=t.iloc[1]
    p.para(f'323→197 的末端裕量虽有 {f(x.margin_f_db)} dB，共同段后 5.75 mm 处却低于背景。独立方法从 F 到 MW 漂移 {f(abs(x.ind_f_terminal_db-x.fft_mw_db))} dB。367→196 的原生四档末端极差只有 {f(y.native_span_db)} dB，但两种 F 结果相差 {f(abs(y.cross_solver_delta_db))} dB。切换边界或分段选择会改变弱信号，两个末端都不具备绝对验收条件。')
    p.section('741→713   /   升降直段邻近水平圆弧')
    rows=[]
    for k in ('Z1778','O2'):
        a=d.real(k,741,713);b=d.native('741_'+k+'_pre')
        rows.append([case_name(k),f(a.gap_um,3),f(a.angle_deg,2)+'°',pct(b.odd_fraction,3),f(b.active_db),f(b.blank_db),f(b.margin_db)])
    p.table(['方案','间距 / µm','夹角','入口奇模','信号 / dB','空白 / dB','裕量 / dB'],rows,[76,67,62,63,68,68,68],n=9.25,rowh=20.75,compact=True)
    p.para('本轮沿用 160 µm 真实窗口和已有前程复场，分别保留与移去邻臂。两版信号均未达到 10 dB 裕量。O2 既有两档纯基模对照也未检出。当前窗口没有分辨出这一路耦合，无法由信号差给两个方案排序。')
    near=d.one('raw_short_exposure',"source=530 and receiver=666 and tier='F'")
    p.para(f'另一个可辨的局部参照为 O0 的 530→666。以纯 Y 奇模激励 6 mm 弧线邻近升降段试件，末端为 {f(near.active_db)} dB，局部裕量 {f(near.margin_db)} dB。与整段空白峰值相比仅余 {f(near.all_path_margin_db)} dB，证据仅限末截面。',n=10.2,lead=16.5,gap=0)

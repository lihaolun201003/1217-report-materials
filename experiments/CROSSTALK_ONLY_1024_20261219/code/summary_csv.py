"""Single long-format CSV. Each value has a unit, evidence status and trace key."""
from results import *
from sources import export_csv
STATS=[('max_pair_db','最大单对'),('max_rx_db','最大累计接收端'),('mean_db','接收端功率平均'),('p95_db','接收端 P95'),('p99_db','接收端 P99')]
CLASSES={'native':'原生仿真','engineering':'工程模型','diagnostic':'数值诊断','stress':'条件压力'}
EXTRA_COLS=['角度_deg','中心距_um','长度_mm','网格_um','分支与模态','参考背景_dB','最小裕量_dB','截面极差_dB','网格差_dB','覆盖有向对','受端样本数']
def rows(d):
    out=[]
    def push(task,cls,tag,tech,metric,value,status,note,table,ref,unit='dB',i=None,j=None,**kw):
        out.append({'问题':task,'证据层':cls,'方案或试件':case_name(tag),'方法或工况':tech,
            '源通道':i,'接收端或目标通道':j,'指标':metric,'数值':value,'单位':unit,'有效性':status,
            '适用范围或限制':note,'证据表':table,'检索键':ref,**kw})
    T1='1 波导交叉';T2='2 三维近邻';T3='3 整板串扰'
    planes=d.t('primary_crossings','1 order by case angle when 75 then -3 when 90 then -2 when 45 then -1 else angle end,h,port,mode')
    for a in planes.itertuples():
        path=a.key+'|'+a.port+'|'+a.mode
        st='相邻网格初筛通过' if a.grid_pass else '仅单网格局部初筛通过' if a.plane_pass else '未通过局部初筛'
        v={'角度_deg':a.angle,'网格_um':a.h,'分支与模态':a.port+' '+mode_name(a.mode),'参考背景_dB':a.center_floor_db,'最小裕量_dB':a.min_margin_db,
             '截面极差_dB':a.span_db,'网格差_dB':a.mesh_max_db}
        push(T1,'原生仿真','直波导','FullWAVE','中心截面读数',a.center_db,st,
           f'P1 入射，半孔径 8 µm，半径 {a.radius:g} µm。局部相对功率。'+('四分之一域仅有 P3。' if a.quadrant else ''),'cross_results',path,**v)
        push(T1,'原生仿真','直波导','FullWAVE','绝对交叉串扰',a.absolute_xt_db,'有效' if a.qualified else '未知',
            '全部核验通过' if a.qualified else '未满足或缺少 '+str(a.reasons),'cross_results',path,**v)
    for a in d.t('raw_angle_survey',"angle in (5,10,15,20,30,40,45,60,75,90) AND approximate_status='PARTIALLY_VALIDATED' order by angle,receive").itertuples():
        push(T1,'工程模型','直波导','一阶切线近似','局部侧臂导模',a.branch_all_db,'模型子集',
              '局部标量近似，未通过内部算子检验的角度省略','raw_angle_survey',str(a.angle)+'|'+a.receive,角度_deg=a.angle,分支与模态=a.receive)
    for a in d.t('cross_sensitivity',"kind in ('origin','late','pml') AND mode='all'").itertuples():
        push(T1,'数值诊断','75° 直波导','FullWAVE '+a.kind,'三截面最大绝对差',a.max_abs_db,'通过' if a.max_abs_db<=1 else '未通过',
              '控制项只适用于所列网格','cross_sensitivity',a.key+'|'+a.port+'|'+a.kind,角度_deg=75,网格_um=a.h,分支与模态=a.port+' 全部导模')
    for a in d.t('near_g4_agreement','1 order by event,source,h,dz').itertuples():
        kw={'角度_deg':a.angle,'长度_mm':a.L_um/1000.,'网格_um':a.h,'参考背景_dB':a.observed_floor_db,'最小裕量_dB':a.margin_db,'分支与模态':'局部基模入射，接收全部导模'}
        push(T1,'原生仿真','G4','BeamPROP 交叉 '+str(a.event),'弧线交叉局部读数',a.active_db,'局部检验通过' if a.local_screen else '诊断',
            '工作窗口末端，仅适用于局部几何，网格档数 '+str(a.n_native_levels),'near_g4_agreement',a.label,i=a.source,j=a.receiver,**kw)
    for a in d.t('check_straight',"tier='F'").itertuples():
        push(T1,'工程模型','直波导','标量分步传播','局部正向串扰',a.xt_db,'模型内检验' if a.local_screen else '诊断',
          '弱导近似，端点间隔 26 µm，不能等同于 FullWAVE 接收窗口','check_straight',a.key,角度_deg=a.angle,网格_um=a.h)
    for a in d.t('near_observations',"board!='G4' order by board,source,receiver,case_key").itertuples():
        st='局部门槛通过' if a.local_screen else '未通过，保留读数'
        value=a.raw_db if (a.solver!='FemSIM' or a.local_screen) else None
        if pd.isna(value):st='未知'
        push(T2,'原生仿真',a.board,a.solver,a.stage+'读数',value,st,a.interpretation,'near_observations',a.case_key,
             i=a.source,j=a.receiver,中心距_um=a.gap_um,长度_mm=a.length_mm,网格_um=a.h_um,分支与模态=a.launch,参考背景_dB=a.background_db,最小裕量_dB=a.margin_db)
    for a in d.t('near_routes',"in_focus=1 order by source,receiver,board").itertuples():
        v=dict(i=a.source,j=a.receiver,角度_deg=a.angle_deg,中心距_um=a.gap_um,长度_mm=a.length_mm if a.length_mm>0 else None)
        tok=f'{a.board}|{a.source}|{a.receiver}'
        for name,value,valid in [('原生仿真',a.absolute_native_db,a.native_absolute_valid),('工程模型',a.absolute_model_db,a.model_absolute_valid)]:
            push(T2,name,a.board,'完整输入至指定输出','绝对单对',value,'有效' if valid else '未知','需覆盖所有作用区与正确方向','near_routes',tok,**v)
        for f,label,cond in [('co_section_strong_odd_db','强奇模局部',True),('co_mixed_local_db','真实前程混合局部',True),
            ('co_db','同向直段含前后程',a.co_checked_mask),('trace_s_db','最近作用区源弧长',a.trace_joint_mask),
            ('counter_model_IN_to_IN_only_db','反向平行回到对端输入',True)]:
            val=getattr(a,f)
            if pd.isna(val):continue
            push(T2,'工程模型',a.board,'模式传播',label,val,'条件估计' if cond else '模型检验未过',
                 'IN→IN，不计入指定输出' if a.sense=='counter' else '只含已建模的局部相互作用','near_routes',tok,**v)
        push(T2,'条件压力',a.board,'径向谱元 1% 奇模','单对包络',a.stress_1pct_db,'条件值' if a.sem_mask else '缺失',
            '按距离估算，忽略相位失配与方向选择','near_routes',tok,**v)
    for a in d.t('near_tail_checks').itertuples():
        for f,method in [('ind_f_terminal_db','独立传播 F'),('fft_mw_db','独立传播 MW'),('cross_solver_delta_db','原生 F 减独立 F')]:
            push(T2,'数值诊断',a.board,method,'分段末端对照',getattr(a,f),'通过' if a.stable_both else '跨方法不稳定',
                 '共同作用区后保留接收端的分段模型','near_tail_checks',a.board+'|'+str(a.source),i=a.source,j=a.receiver)
    for a in d.t('near_spacing','odd_fraction=.01 AND length_mm IN (10,100) ORDER BY length_mm,target_db DESC').itertuples():
        ref=f'{a.length_mm}|0.01|{a.target_db}';tier=f'单对 1% 奇模，目标 {int(a.target_db)} dB'
        for metric,val,unit in [('条件最小中心距',a.minimum_spacing_um,'µm'),('50 µm 允许奇模份额',100*a.max_odd_at_length,'%')]:
            push(T2,'条件压力','双波导',tier,metric,val,'条件值','相同波导、相位匹配、分别取最强方位，非设计许可','near_spacing',ref,unit,中心距_um=50,长度_mm=a.length_mm)
    for a in d.t('near_spacing',"target_db=-50 AND length_mm in (10,100) and odd_fraction in (0,.001,.01,1)").itertuples():
        push(T2,'条件压力','双波导','径向谱元 '+str(a.odd_fraction*100)+'% 奇模','50 µm 单对',a.pred_db,'条件值',
            '零失谐、两族功率非相干叠加，极弱值没有物理分辨率保证','near_spacing',f'{a.length_mm}|{a.odd_fraction}|-50',中心距_um=50,长度_mm=a.length_mm)
    for a in d.t('raw_arrays',"d_um=50 AND L_mm=100 and input_odd_fraction=.01").itertuples():
        push(T2,'条件压力',a.layout,'多波导 1% 奇模','中心接收端非相干合计',a.incoherent_db,'条件值',
           f'{a.n_external} 个等功率外部源，相对一个单位源','raw_arrays',a.layout+'|50|100|0.01',中心距_um=50,长度_mm=100)
    for a in d.t('raw_angle_projection',"d_um=50 and length_mm=10 AND yaw_deg IN (0,0.1,0.5,1)").itertuples():
        push(T2,'条件压力','不同高度投影交叉','弱耦合 1% 奇模','局部单对',a.odd_power_1pct_incoherent_db,'条件值',
           '局部直线，固定高度，居中相交，不等同于弧段','raw_angle_projection',f'50|10|{a.yaw_deg}',角度_deg=a.yaw_deg,中心距_um=50,长度_mm=10)
    par=d.t('near_parallel_sections',"board in ('G4','Z2177','Z1778','O2') and sense='co'")
    for a in par.loc[par.groupby(['board','is_same_height']).f1_ind_db.idxmax()].itertuples():
        push(T2,'条件压力',a.board,('同层' if a.is_same_height else '层间')+'平行 1% 奇模','最强同向单段',a.f1_ind_db,'条件值','模式最大奇异值，未含前后程','near_parallel_sections',
            f'{a.board}|{a.event}|{a.source}',i=a.source,j=a.receiver,中心距_um=a.gap_um,长度_mm=a.length_um/1000.)
    methods=['native_abs','model_abs','trace_s','co_checked','combined','sem_1','sem_0','sem_100','shallow','cross_local','combined_path','common_sem','same_no_counter','matched_trace_s','matched_trace_r','matched_co']
    boards=FOCUS+[b for b in d.t('board_manifest').board if b not in FOCUS]
    s=d.t('board_summary')
    for tag in boards:
        for key in (methods if tag in FOCUS else ['native_abs','model_abs','trace_s','sem_1']):
            r=s[(s.board==tag)&(s.method==key)]
            if not len(r):continue
            a=r.iloc[0];ref=tag+'|'+key
            extra=[('mean_pair_db','有向对功率平均'),('p95_pair_db','有向对 P95'),('p99_pair_db','有向对 P99')] if tag in FOCUS and key in ('native_abs','model_abs','combined','sem_1','trace_s') else []
            for col,title in STATS+extra:
                v=a[col]
                if pd.isna(v):st='未知'
                elif key in ('native_abs','model_abs'):st='完整验收'
                elif a.layer=='stress':st='情景覆盖完整' if a.complete else '情景子集'
                else:st='仅覆盖子集'
                i,j=(a.source,a.receiver) if col=='max_pair_db' else (None,a.max_rx_id if col=='max_rx_db' else None)
                push(T3,CLASSES[a.layer],tag,key,title,v,st,a.scope,'board_summary',ref,i=i,j=j,覆盖有向对=a.covered_pairs,受端样本数=a.covered_receivers)
    for a in d.t('board_comparison',"method in ('combined','common_sem','same_no_counter','matched_co','matched_trace_s','matched_trace_r') AND same_directed_support=1").itertuples():
        for col,title in STATS:
            push(T3,CLASSES[a.layer],case_name(a.second)+' 减 '+case_name(a.first),a.method,title+'差',getattr(a,col),'差值',
                '同一编号对集合。正数表示后一方案串扰增加。不同方案结构变化不作单因素归因。','board_comparison',
                a.first+'|'+a.second+'|'+a.method,受端样本数=a.common_rx)
    for a in d.t('check_o2_changes','receiver in (324,391,387,396)').itertuples():
        push(T3,'条件压力','O2 减 Z1778/O0','sem_1','同一受端变化',a.change_db,'差值','源编号为 O2 主贡献者','check_o2_changes',str(a.receiver),i=a.new_source,j=a.receiver)
    t=pd.DataFrame(out)
    for c in ['源通道','接收端或目标通道','覆盖有向对','受端样本数']:t[c]=t[c].astype('Int64')
    return t[['问题','证据层','方案或试件','方法或工况','源通道','接收端或目标通道','指标','数值','单位','有效性','适用范围或限制']+EXTRA_COLS+['证据表','检索键']]
def build(d,preview=False):
    t=rows(d)
    require(t.loc[t.有效性=='未知','数值'].isna().all(),'unknown must not be interpreted as zero')
    file=CACHE/'preview.csv' if preview else SUMMARY
    export_csv(file,t)
    print('CSV',len(t),'rows including',t.数值.isna().sum(),'undefined')
    return t
if __name__=='__main__':build(*arguments())

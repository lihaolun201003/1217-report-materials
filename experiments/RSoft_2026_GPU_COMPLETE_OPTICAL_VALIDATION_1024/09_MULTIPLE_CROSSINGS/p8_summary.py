"""Update the compact P8 record using only reduced, measured observables."""
from p8_decisions import *
def present(v,n=6):
    if v in (None,''):return '—'
    if isinstance(v,(float,int)):return f'{v:.{n}f}'
    try:return f'{float(v):.{n}f}'
    except ValueError:return v
def short_table(lines,names,values):
    values=list(values)
    if not values:
        lines+=['尚无完成回读的配对。',''];return
    lines+=['| '+' | '.join(names)+' |','| '+' | '.join(['---']*len(names))+' |']
    for data in values:
        lines+=['| '+' | '.join(str(v) if v not in (None,'')else '—' for v in data)+' |']
    lines+=['']
def stage_label(r):return 'G4'if r['board']=='G4'else'可变半径'
def update(summary):
    lines=['# 第 699 路与高风险交叉的实测记录','',
      '更新时间 '+summary['utc']+'。本页由 p8_tables.py 按已完成并复核的原始文件重建。','',
      f"已登记 {summary['registered']} 项任务，其中 {summary['solver_and_compute_completed']} 项计算或处理流程已结束，{summary['evidence_indexed']} 项已有判读。任务中含参考、折射率检查及后处理，不能按这个总数统计独立交叉。",
      '', '## 主要判据','',
      '本页 ΔL 表示联合插损减去各独立插损的和。正数对应独立相加低估损耗，负数对应高估。0.005 dB 是本研究的插损初筛线，测得的差异及各自数值稳定性分列。下表为仿真读数，均未校准为真实器件的绝对四端口串扰。',
      '', '## 真实七交叉与五交叉整路','',
      '每一条主线与两条控制路径使用相同的数值总长度。联合附加损耗与孤立和分别以同路径去臂与各事件局部去臂为参考，底损则比较无臂路径与同长直线。下表报告基模结果，单位均为 dB。','']
    route=[r for r in entries('route699_additivity.csv')if r['scope']=='fund']
    short_table(lines,['版图','档位','交叉数','无臂底损','联合附加','孤立和','ΔL','含底损总计'],
        ([stage_label(r),r['tier'],r['events'],*[present(r[k])for k in ['geometry_blank_db','relative_joint_db','isolated_sum_db','joint_minus_sum_db','routed_joint_db']]]for r in route))
    conv=[r for r in entries('route699_convergence.csv') if r['scope']=='fund' and r['observable']in ('joint_minus_sum_db','relative_joint_db')]
    short_table(lines,['版图','观测量','M−C','F28−M','D−M','MW−M','状态'],
       ([stage_label(r),'联合附加' if r['observable']=='relative_joint_db'else 'ΔL',*[present(r[k]) for k in ['coarse_to_mid_db','mid_to_fine_combined_db','half_step_minus_mid_db','wider_minus_mid_db']],r['status']]for r in conv))
    lines+=['详见 [分项分解](route699_additivity.csv)、[逐项收敛](route699_convergence.csv) 与 [复场重读](route699_readback.csv)。C 与 M 同时改变网格、步长和边界，F28 细化横向网格及纵向步长，D 只改步长，MW 改横窗和吸收层。','',
        '## 原生 BeamPROP 四组对照','',
        '主线、仅含第一支臂、仅含第二支臂、双臂联合四组采用同一窗口和入射。下表为实际间距的 M 档基模。端面极差取三种含交叉几何各自末端监视平面极差的最大值。','']
    native=[r for r in entries('joint_699_native.csv')if r['variant']=='m']
    short_table(lines,['版图','事件','间距 μm','联合 dB','孤立和 dB','ΔL dB','端面极差 dB','档内状态'],
        ([stage_label(r),r['events'],present(r['separation_um'],3),*[present(r[k])for k in ['AB_fund_db','fund_additive_db','fund_interaction_db','fund_max_port_span_db']],r['status']]for r in native))
    decisions=[r for r in entries('joint_699_native_decisions.csv') if r['quantity']=='interaction']
    short_table(lines,['版图','模式','已测组数','待测组数','超限组','最大成对变化 dB','状态'],
        ([stage_label(r),r['scope'],len(json.loads(r['available'])),len(json.loads(r['pending'])),', '.join(json.loads(r['change_exceeds_005'])) or '—',present(r['max_abs_change_db']),r['status']]for r in decisions))
    lines+=['超限组按 [原生配对判据](joint_699_native_decisions.csv) 标识。反向发射、改变交叉间距的受控干预单独列在 [完整原生表](joint_699_native.csv)。','',
          '## 相位与间距','',
          '本节采用独立正向标量传播，基模入射。全场值保留出射复场，投影值只保留切面的参考导模，功率和去掉模间交叉项。功率和只作为非相干诊断。','']
    phase=[r for r in entries('midpoint_interference.csv') if r['tier']=='U'and r['scope']=='fund']
    short_table(lines,['事件','实际间距 μm','全场 ΔL','导模投影 ΔL','非相干 ΔL','全场与投影差'],
         ([r['events'],present(r['physical_separation_um'],3),*[present(r[k])for k in ['stored_full_interaction_db','projected_interaction_db','incoherent_interaction_db','full_minus_coherent_db']]]for r in phase))
    lines+=['下表按 2 μm 公共目标步距选取各档目标两侧的真实样本，若正好命中则只取该样本。所有邻点观察值都高于 +0.005 dB、都低于 −0.005 dB、都在带内及其余情况分别统计。未作插值。','']
    scan=[r for r in entries('spacing_support.csv') if r['scope']=='fund']
    short_table(lines,['事件','已测档','范围 μm','目标数','全高','全低','全在带内','跨界','待测档'],
      ([r['events'],','.join(json.loads(r['available'])),present(r['min_target_um'],1)+'–'+present(r['max_target_um'],1),
         r['common_targets'],r['positive'],r['negative'],r['in_band'],r['straddling'],','.join(json.loads(r['pending'])) or '—']for r in scan))
    sign_flip=[r['events']for r in scan if int(r['positive'])and int(r['negative'])]
    if sign_flip:lines+=['在 '+' 与 '.join(sign_flip)+' 的已测间距内，ΔL 出现双向超限区段。孤立相加会随间距交替高估与低估，不能由距离单独判定。','']
    lines+=['上述计数只描述离散扫描。实际版图的判定还要看原位网格、端面、边界、作用臂及入射模态。若相加误差超过设计预算或对相位敏感，应保留联合复场。若误差和网格依赖尚未区分，应暂留联合模型并补齐控制。','',
      '可核对 [样本包络](spacing_support.csv)、[连续采样段](spacing_runs.csv)、[名义间距收敛](fft_nominal_convergence.csv) 与 [切面分量](midpoint_interference.csv)。','',
      '## 历史高风险实例','',
      '下表为旧几何的 2026 迁移。29 与可变半径 508 的两支臂均复核过完整路径、交叉坐标和弧长，仅在板级计数时拆分。Δ版本指本版与历史基模损耗的差。','']
    migration=list(entries('migration_2026.csv'))
    short_table(lines,['事件','输入路','几何','档位','基模 dB','导模 dB','Δ版本 dB','基模面差 dB','档内状态'],
       ([r['event'],r['source'],r['geometry'],r['grid'],*[present(r[k])for k in ['2026_fund_db','2026_guided_db','new_minus_old_fund_db','fund_span_db']],r['status']]for r in migration))
    cases=list(entries('single_through_decisions.csv'))
    joints=[r for r in cases if r['variant'] in ('m','f','x') and r['scope']=='fund']
    short_table(lines,['版图','事件','输入路','档位','新几何基模 dB','端面差 dB','投影差 dB','档内状态'],
       ([stage_label(r),r['event'],r['incident'],r['variant'],*[present(r[k])for k in ['relative_IL_db','monitor_plane_span_db','projection_difference_db']],r['status']]for r in joints))
    rx=[x for x in entries('receiver_screen.csv')if x['scope']=='guided'and float(x['height_um'])>0]
    lines+=['## 高度干预的邻臂筛查','',
       '下表区分错层投影中可读的正向标量导模信号与无分辨能力的测量。最低可读线由无臂背景加 10 dB 得到，还需通过复场投影及端面稳定性检查。垂直于传播轴的接收臂没有可比较的 z 法向输出。','']
    short_table(lines,['版图','事件','高度 μm','工况','最低可读线 dB','候选 dB','状态'],
       ([stage_label(r),r['event'],present(r['height_um'],0),r['variant'],present(r['minimum_signal_db'],3),present(r['provisional_scalar_db'],3),r['local_signal_status']]for r in rx))
    lines+=['源表包括 [插损分项](single_through_decisions.csv)、[接收背景](receiver_screen.csv) 与 [截面复核](index_sections.csv)。无候选读数的行保留空值，不当作零串扰。','']
    lines+=['## 相邻交叉与三角形交叉群','',
       '两版分别保留 1,283 与 1,266 处交叉。只按路径几何和位置合并跨版重复项后，共 2,357 个物理交叉位置，4,714 个入射方向。两版共有 1,058 条多交叉路径、3,804 个相邻间距。三角群是沿同一主线的两个旧截取窗口发生重叠的全部三个实例。另有 1,424 个间距虽落入本次 699 间距扫描范围，但结构不同，不能沿用其读数。','',
       '可变半径版第 559、744、980 路两两交叉。每次选一条路入射，依次验证去除双臂、单独保留两侧臂、保留全部三条圆弧四种几何。完整几何包含入射路以外另两支臂相交的第三个顶点。','',
       '![第 690 交叉邻域的三个实际交叉及局部坐标](figures/review_P8_04_triangle_690.png)','']
    if summary.get('triangle'):
        t=summary['triangle']
        lines+=[f"已核查 {t['index_profiles']} 片原生折射率导出。21 个位置中，最终采用的几何已有 {t['final_round_accepted']} 处通过。近垂直支臂的原生 ARC_FREE 输出与 7 μm 同心圆带不符，改用线性变宽的短段表达真实边缘。对照原始片与修正片的误差，见 [截面判读](triangle_material_comparison.csv)。",
          '',f"独立标量法已从 {t['field_replays']} 片复场重新积分。下表以正向基模为准，ΔL 单位为 dB。F、U 用于标量网格对照，m、f 用于 BeamPROP 网格对照。层内重复性和整套网格判据分别报告。",'']
    tri=jread(ROOT/'triangle_690_geometry.json')['arcs']
    records=[r for r in entries('triangle_interactions.csv')if r['scope']=='fund'and r['tier']in ('F','U','m','f')]
    short_table(lines,['通道','事件','间距 μm','方法','档位','联合','孤立和','ΔL','末段极差'],
       ([r['route'],r['events'],present(tri[r['route']]['spacing_um'],3),r['method'],r['tier'],
          *[present(r[k])for k in ['joint_db','independent_sum_db','interaction_db','interaction_span_db']]]for r in sorted(records,key=lambda x:(x['route'],x['method'],x['tier']))))
    all_tiers=[r for r in entries('triangle_convergence.csv')if r['scope']=='fund'and r['observable']=='interaction_db']
    short_table(lines,['通道','方法','已读档位','待测档位','ΔL 最小值','ΔL 最大值','最大对照差','档间状态'],
       ([r['route'],r['method'],r['completed'],r['pending'],*[present(r[k])for k in ['observed_min_db','observed_max_db','largest_checked_delta_db']],r['status']]for r in all_tiers))
    lines+=['数值结论只涉及主路的相对通过功率。高角度侧臂、逆向传播和偏振变化须由四端口结果独立判断。','',
        '可复核 [两版间距清单](adjacent_intervals_3804.csv.gz)、[重合引用](event_aliases_384.csv)、[几何坐标](triangle_690_geometry.json)、[复场校验](triangle_field_replay.csv) 与 [各档差值](triangle_convergence.csv)。','',
        '## 75° 四端口结果的适用范围','',
        '75° 实测基准是直线交叉。两个实际版图均无精确 75° 事件。最接近的 G4 1009 在 642 与 836 路之间，锐角 74.954972°，为直线与圆弧交叉。按局部锐角坐标，邻线出端对应 P4。此端口映射只确定方向，不能代替真实圆弧的光场。','',
        '在 2026 远端面组中，0.12 与 0.10 μm 两档的 P3、P4 全导模变化均在 1 dB 内。两端口基模最大变化为 2.178 与 4.329 dB。旧短域、2026 重放及远端面组的入射定义、监视面和投影功率分列于 [75° 对照表](angle_75_protocols.csv)。保留原来的 320 组配对。','']
    store(ROOT/'P8_RESULTS.md','\n'.join(lines))
if __name__=='__main__':update(jread(ROOT/'SUMMARY.json'))

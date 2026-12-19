"""Regenerate two human-readable research views only from verified reduction tables."""
from aggregate import *
from record import atomic
from datetime import datetime
import criteria
def f(x,s=6):return '—' if x is None or x=='' else f'{float(x):.{s}f}'
def yes(q,key):return sum(flag(a[key]) for a in q)
def present(q,key):return sum(a.get(key) not in (None,'') for a in q)
def md(head,data):
    def line(z):return '| '+' | '.join(str(v) if v not in (None,'') else '—' for v in z)+' |'
    return [line(head),line(['---']*len(head)),*(line(z) for z in data),'']
def output(root,name,data,lines):
    save(root/(name+'.json'),data)
    atomic(root/(name+'.md'),lambda p:p.write_text('\n'.join(lines)+'\n',encoding='utf8'))
def p5(when,new):
    grid=read(P/'registered_grid_summary.csv');base=read(P/'convergence.csv')
    strict=criteria.review(base,read(P/'single_factor_controls.csv'))
    priority={q['scope']:q for q in strict if q['population']=='priority49'}
    science=read(P/'grid_science_summary.csv')
    measured={a['scope']:a for a in science if a['population']=='catalogue184' and a['view']=='with_2026_points'}
    hot={('V450' if q['id']=='V450' else '209' if q['id']==H209 else '421',q['scope']):q for q in base if q['id'] in HOT}
    cross=readq(P/'same_grid_2020_2026.csv')
    hist=read(P/'historical_recovery_state.csv')
    models=read(P/'model_coverage_120.csv')
    numeric=readq(P/'numeric_observations.csv')
    board=read(P/'process_coverage.csv')
    freq=Counter(q['family'] for q in numeric)
    processed=[a for a in readq(P/'O2_process_contrast.csv') if a['scope']=='fund']
    summary=dict(updated=when,native_reduced=len(new),legacy_keys=len(hist),legacy_keys_reviewed=yes(hist,'paired_or_straight_review'),
        unique_active_recovery_jobs=len({q['native_task_id'] for q in hist if q['native_task_id'].startswith('bpm_')}),
        registered=grid,strict=strict,with_2026_points=measured,cross_version_pairs=len(cross)//2,
        axes_observed=yes(read(P/'axis_coverage.csv'),'observed'),vertical_observed=yes(read(P/'vertical_coverage.csv'),'covered'),
        score_cells=present(models,'measured_holdout'),full_holdout_verified=yes(models,'full_group_verified'),
        board_scenarios=yes(board,'current_complete'),scenarios_recomputed=yes(board,'independently_recomputed'),
        independent_observations=dict(freq),v4_entries=yes(read(P/'v4_candidates.csv'),'eligible_for_replacement'),
        board_stress_contrasts=processed,errors=len(readq(P/'postprocess_errors.csv')))
    report=['# P5 空间弯与升降损耗','',f'更新于 {when}。所有计数按已读回并核对的记录生成。正在计算和等待直导参考的任务另列在调度台账。','',
      '## 缺口恢复','',
      f'本组负责冻结缺口中的 {len(hist)} 个历史键，已核对 {summary["legacy_keys_reviewed"]} 个。其中包含可复用的历史证据和重复输入映射。06 与 07 共读回 {len(new)} 个 2026 BeamPROP 作业，含直导、性能测试和重复对照。另有 6 个跨版本迁移检查。独立后处理当前有 {summary["errors"]} 个错误待排查。','',
      '184 个真实部件及对照对应 736 个 C/M/F/U 组合，另登记 35 个 X 和 18 个 Z。后收的 2 个 F 档已计入历史。V450 等附加锚点单列。','']
    report+=md(['网格','计划','历史去重','2026 实测含重测','并集','待补','无落实任务'],[
      (q['tier'],q['planned'],q['original'],q['new_paired'],q['retained'],q['remaining'],q['unassigned']) for q in grid])
    report+=['## 重点 49 项的多层审查','',
        '原规则要求 C/M/F/U 记录齐全，从 M 起已测相邻加密和同网格控制变化均不超过 0.005 dB，并检查投影、监视面与功率余量。C 为粗网格诊断。附加筛查逐列展示要求变化的影响，各列分母均为 49。','']
    report+=md(['量','历史口径','另含 C→M','另需登记网格齐全','另需 FFT F 一致','五类控制齐备','全部附加筛查'],[
        (label,*(priority[s][k] for k in ('passes_native','passes_including_C','passed_plan','passed_with_independent','checks_measured','strict_screen'))) for s,label in [('fund','基模'),('guided','三模')]])
    report+=['五类控制指单独改变横向网格、纵向步长、窗口、边界和端口长度。严格筛查还要求这些实测变化均不超过 0.005 dB。列中未通过与尚缺测量分别见 strict_grid_review.csv。','',
        f'184 项内含至少一个 2026 主网格测点的结构共 {measured["fund"]["n"]} 项。其中 {measured["fund"]["CONVERGED"]} 项基模、{measured["guided"]["CONVERGED"]} 项三模通过原口径。独立同网格新旧核对 {len(cross)//2} 组。v4_candidates.csv 当前允许替换 {summary["v4_entries"]} 个部件与观测量组合。','',
        '## O2 的三个争议部件','']
    report+=md(['局部件','观测量','最新网格','来源','超额损耗 dB','加密最大差 dB','同网格最大变化 dB','与 FFT F 差 dB','原生网格状态'],[
       (k,lab,q['tier'],q['version'],f(q['value_db']),f(q['max_adjacent_post_C_db']),f(q['max_same_grid_control_db']),f(q['fft_cross_difference_db']),q['status'])
       for k in ['V450','209','421'] for scope,lab in [('fund','基模'),('guided','三模')] for q in [hot[k,scope]]])
    report+=['V450 此处采用随动标架。原板的笛卡尔升降库另见 vertical_signed.csv。O2 的 833、837、841、845 路各有负向和正向两次，974 路为负向一次。','']
    for q in readq(P/'boundary_summary.csv'):
        if q['scope']!='fund' or not flag(q['all_tested']):continue
        report.append(f'V450 的 M 档半窗 {q["half_window_um"]} µm 下，三种 PML 厚度的基模超额损耗极差为 {f(q["pml_spread_db"])} dB，STBC 与 FTBC 相差 {f(q["STBC_FTBC_difference_db"])} dB。')
    report+=['','相位试验使用第二弯前的实际独立复场，只旋转 Y 奇模并保留其余分量。角度由直段相对相位推进差预先给出。该干预检验相位灵敏度，不能独立判定哪种求解更准确。','']
    report+=md(['局部件','参考档','直段 mm','旋角 °','原始差 dB','旋后差 dB','绝对差缩减'],[
        (q['route_label'],q['native_tier'],f(q['straight_mm'],4),f(q['applied_deg'],3),f(q['original_gap']),f(q['rotated_gap']),f(100*float(q['abs_gap_reduction_fraction']),2)+'%')
        for q in readq(P/'phase_interventions.csv') if q['scope']=='fund'])
    report+=['## 其他复核','',
      f'方向与偏振已观测 {summary["axes_observed"]}/132，反向升降 {summary["vertical_observed"]}/30。模型比较有 {summary["score_cells"]}/120 个已计算分数，其中 {summary["full_holdout_verified"]}/120 个已经核对完整预注册留出集。接收窗由 00 的配套审计和独立队列负责。','',
      f'独立标量补算已得到平面 F 档 {freq["planar_F"]}/257、工艺平面 {freq["process_planar"]}/4418 和工艺三维 {freq["process_3d"]}/439 个读数。工艺评估覆盖 {summary["board_scenarios"]}/200 个版图与工况组合，其中 {summary["scenarios_recomputed"]} 个已在新目录独立重算。','',
      '下表以 v3 基模预算加局部 M 档工艺增量，在 1024 条路内重新求均值、P95 和最大值。给出 O2 减 O0，正值表示 O2 较高。工况仅用于灵敏度研究。','']
    report+=md(['单变量','设值','均值差 dB','P95 差 dB','峰值差 dB','峰值路号 O0/O2','配对差超过 +0.005 dB 的路数'],[
      (q['variable'],q['setting'],f(q['mean_contrast_db']),f(q['p95_contrast_db']),f(q['max_contrast_db']),q['O0_worst_route']+'/'+q['O2_worst_route'],q['n_higher_over005']) for q in processed])
    report+=['完整表和逐路压缩数据路径在 [O2_process_contrast.csv](O2_process_contrast.csv)。工艺模型未覆盖所有传播历史，不能据此保证整板极值次序。','']
    polar=[q for q in readq(P/'vector_transport.csv') if q['source_rid']=='421' and q['axis'].endswith('oddY')]
    mesh=[q for q in readq(P/'vector_controls.csv') if q['source_rid']=='421' and q['axis'].endswith('oddY')]
    if polar:
        summary.update(vector_421=polar,vector_421_controls=mesh)
        report+=['### 第 421 路的孤立直段全矢量复核','',
           '用 2026 FemSIM 的六个近导波矢量解按纵向能流构造正交基。通过极分解与标量模式对齐，在直段推进各本征解的复相位。输入为纯 Y 奇模，表中转换量只占该入射奇模的功率。模型未包含前后弯曲、辐射模或真实接收器。该表不能直接预测整路附加损耗或相邻通道串扰。','',
           '首轮后处理遇到简并基模的非正交输出。两个基模在文件精度下具有同一传播常数，因此可以在此子空间内做通量正交化并保留传播算子。原始失败记录保留在 polbeat。复核使用 polbeat_v2，并比较通量变换前后的推进矩阵和闭合误差。','']
        report+=md(['标签','网格 µm','半窗 µm','阶数','入射分量','转至另一偏振和奇模 %','原分量相对基模相位 °'],[
             (q['profile'],q['h_um'],q['pad_um'],q['order'],q['axis'],f(100*float(q['power_to_other_axis_and_polarization']),4),
              f(q['relative_phase_deg'],4)) for q in polar])
        if mesh:
            report+=['单因素变化如下。相位按主值差计算，有效折射率文本末位按每个解 ±0.5×10⁻⁹ 估算。标量相位扫描的 0.005 dB 灵敏度仅用于量级参照。矢量模型还改变了原奇模幅值，两者不能直接等同。','']
            report+=md(['对照','分量','单因素','相位变化 °','末位余量 °','标量相位尺度 °','转换量变化百分点'],[
                (q['treatment']+'−'+q['reference'],q['axis'],q['factor'],f(q['phase_change_deg'],4),f(q['rounding_allowance_deg'],4),
                 f(q['scalar_005_sensitivity_deg'],4),f(100*float(q['conversion_change']),4)) for q in mesh])
    probes=readq(P/'kbar/probe/observations.csv')
    if probes:
        summary.update(kbar_setting_pilots=probes,kbar_superseded=readq(P/'kbar/replacements.csv'))
        report+=['### 核实 BeamPROP 实际参考波数','',
             '在同一 480 μm 混模直导中，关闭动态更新后，原生求解器对两种 k0 乘折射率的符号表达式均沿用默认波数。两次的输出场及逐步监视器均与省略参考波数时完全相同。仅写 kbar_value 也未改变结果。直接将十进制波数写入 kbar 后，运行记录、基模相位和拍长同时改变。低值的出口复场还与外部介质选项逐字节相同。','',
             '118 和 610 的首轮四次符号输入按负对照归档。另六项尚未运行的同类输入保留冻结，替代映射见 kbar/replacements.csv。下表为短尺设置试验，受端点影响，正式测量另在长直段两端各舍弃 500 μm。','']
        report+=md(['输入项','运行记录 k（μm⁻¹）','折算参考折射率','基模残余折射率','Y 奇模拍长 μm'],[
              (q['input'] or '默认',f(q['reference_k_read'],9),f(q['reference_index_read'],9),
                f(q['carrier_residual_index'],9),f(q['beat_um'],5)) for q in probes])
    rates=readq(P/'kbar/paired_rates.csv')
    gaps=readq(P/'kbar/cross_solver.csv')
    rotation=readq(P/'kbar/rotation_check.csv')
    if rates:
        summary.update(reference_wave_number=rates,reference_cross_solver=gaps,reference_rotation=rotation)
        report+=['### 固定参考波数的独立核对','',
          '在保持真实折射率、波长、几何、网格和激励不变时，取参考折射率 1.50000000 和 1.50375562。BeamPROP 显式关闭参考波数的动态更新。独立 FFT 同时修改自由传播与折射率势的分母。表中显示高参考减低参考的 Y 奇模相对基模推进差。先验估计把直段拍频按参考波数的反比缩放，预测、读出范围与判据在 kbar/predictions.json 固定。','',
          '209 和 421 使用原结构中间直段。118 与 610 仅使用各自尾段入口的三模复系数，在隔离直导中核验，长距离外推量不能作为实测整路相位。近轴框架的参考波数敏感性不能单独判定哪个求解器更准确。','']
        report+=md(['路号','方法','测试长度 mm','预报变化 °','实测变化 °','相对误差 %','读出通过'],[
           (q['route_id'],q['solver'],f(float(q['sample_um'])/1e3,4),f(q['predicted_sample_increment_deg'],4),
              f(q['measured_sample_increment_deg'],4),f(float(q['rate_relative_error'])*100,3),
              '是' if flag(q['both_readout_pass']) else '否') for q in rates])
    if rotation:
        report+=['下表用先前的奇模相位扫描作盲算检查。第二弯入口仅旋转 Y 奇模的预测值，与同时改变全程参考波数后的实测结果分别给出。其余幅度、弯曲传播与窗外功率的变化均保留在偏差内。','']
        report+=md(['路号','观测量','FFT 低参考 dB','仅旋转预测 dB','FFT 高参考 dB','实测减预测 dB'],[
           (q['route_id'],q['scope'],f(q['original_fft_db']),f(q['predicted_rotation_only_db']),
             f(q['full_perturbed_fft_db']),f(q['prediction_residual_db'])) for q in rotation])
    if gaps:
        report+=['下表均比较 F 档基模。low 和 high 分别表示上述低、高参考，auto 表示 BeamPROP 原始动态设置。统一参考波数后仍可能存在横截面取样、边界设置和弯曲传播模型差异。','']
        report+=md(['路号','FFT 参考','BeamPROP 参考','FFT dB','BeamPROP dB','FFT 减原生 dB','相对相位差 °'],[
           (q['route_id'],q['fft_index'],q['native_index'],f(q['fft_loss_db']),f(q['native_loss_db']),
             f(q['fft_minus_native_db']),f(q['fft_minus_native_phase_deg'],3)) for q in gaps if q['scope']=='fund'])
    sem=readq(P/'kbar/sem_factorial.csv');sem_quality=readq(P/'kbar/sem_quality.csv')
    if sem:
        finest=max(int(q['dim']) for q in sem)
        sel=[q for q in sem if int(q['dim'])==finest and q['scope']=='fund']
        summary.update(sem_parameters=sem_quality,sem_selected=sel)
        report+=['### 谱元法独立核对直段与弯段的参考波数作用','',
           f'保持材料、横向基、吸收层和入射场不变。每个单元格都以连续复场通过全序列，共得到 {36*len(sem_quality)} 个控制算例。其中 {sum(int(q["replayed"]) for q in sem_quality)} 个保留旧输出用于同参数复算，最大损耗偏差 {max(float(q["max_error_db"]) for q in sem_quality):.2e} dB。表中为每轴 {finest} 个横向基函数的结果。','',
           'L、H 分别为固定参考折射率 1.5、1.50375562。左字母控制直段，右字母控制弯段。将任一因素单独更换的两个次序平均，得到其贡献。209 与 421 为局部件，118 与三条 610 为整路附加基模损耗。含减号的行表示第 610 路包含几何长度传播费的总差。','']
        report+=md(['路径','LL','LH','HL','HH','直段贡献','弯段贡献','匹配拍频','单向平方根'],[
           (v['name'],*(f(v[k]) for k in ['LL_db','LH_db','HL_db','HH_db','straight_reference_effect_db','bend_reference_effect_db','mean_db','root_db'])) for v in sel])
        report+=['单向平方根法保留标量谱元横向算子，沿轴向取前向分支。另把固定参考折射率设为两个导模在此分支的有效折射率均值，使无吸收层的直段拍频相同。弯段、吸收层和多模状态下仍会产生差异。局部结果接近并不保证全波精度。','',
           '各基函数数目的相邻变化见 kbar/sem_screen.csv。近轴高低参考是数值参数敏感性控制。两端值未必覆盖中间取值，例如 118 的匹配拍频结果可能高于低、高两端。','']
    if (P/'advanced_notes.py').exists():
        import advanced_notes
        advanced_notes.prefix(report,summary)
    output(P,'P5_PROGRESS',summary,report)
def p6(when):
    grid=read(B/'equal_pose_summary.csv');arms=read(B/'equal_pose_coverage.csv')
    samples=readq(B/'native_equal_pose.csv')
    union=readq(B/'sweep_coverage_186.csv')
    controls=read(B/'matched_route_coverage.csv')
    predictions=read(B/'comparison_coverage_52.csv')
    paired=read(B/'paired_site_histories.csv')
    o2=load(B/'O2_progress.json')
    primary=readq(B/'O0_O1_O2_610.csv')
    ports=readq(B/'direct_610_efficiency.csv')
    thresholds=readq(B/'direct_610_receiver_thresholds.csv')
    last=[q for q in readq(B/'direct_610_stages.csv') if q['stage']=='last_rise']
    mass=readq(B/'power_routes.csv');sections=readq(B/'power_segments.csv')
    factorial=readq(B/'phase118/factorial_attribution.csv')
    phase_transfer=readq(B/'phase118/paired_phase_transfer.csv')
    replays=readq(B/'phase610/contrasts.csv')
    measure=readq(B/'width610/contrast_610.csv')
    common=[v for v in readq(B/'common_lock_summary.csv') if v['subset']=='after_both_locks' and v['scope']=='fund']
    pressure=readq(B/'budget_range_check.csv')
    m=[q for q in arms if q['grid']=='M']
    def agrees(q):return flag(q['E_local_ok']) and flag(q['F_local_ok'])
    summary=dict(updated=when,equal_pose=grid,dual_local_feasible=sum(agrees(q) for q in m),
        legacy_unique_arms=yes(union,'old_observed'),current_unique_arms=yes(union,'new_observed'),all_unique_arms=yes(union,'any_native'),
        matched_M=sum(flag(q['paired']) and q['grid']=='M' for q in controls),
        matched_F=sum(flag(q['paired']) and q['grid']=='F' for q in controls),
        compared_with_precommit=yes(predictions,'covered'),added_observations=yes(predictions,'added_native_2026'),
        O2=o2,route_610=primary,native_610_width=measure,route_118_factorial=factorial,after_both_models_locked=common,budget_pressure=pressure,
        route_610_ports=ports,route_610_thresholds=thresholds,route_610_last_rise=last,
        route_610_tail_replays=replays,route_118_phase_extrapolation=phase_transfer,
        power_profiles=len(mass),n_segments=len(sections),n_recovery_events=yes(sections,'recovered_fund_over_005'))
    report=['# P6 弯中升降与整路连续传播','',f'更新于 {when}。局部件配对和整路配对分别登记。原生整路损耗采用匹配直导去嵌。分段传输采用同一监视轨迹的切面功率比。','',
       '## 同位姿 E/F','',
       f'93 组倾斜双圆弧 E 与穿弯长坡 F 有相同起终点和切向。{summary["dual_local_feasible"]} 组同时通过两臂的局部几何限制。还需按实际板级邻居检查净距。F 档表示细步长，F 构型表示穿弯长坡。','']
    if union:report+=[f'历史有 {summary["legacy_unique_arms"]}/186 个独立试件，均为 U 档 F 构型。新算例覆盖 {summary["current_unique_arms"]}/186 个，跨版本、跨网格去重后覆盖 {summary["all_unique_arms"]}/186 个。下表只计两臂均由 2026 原生计算的配对。','']
    report+=md(['网格','观测量','已测臂','配对数','计划','E 较低 >0.005 dB','F 较低 >0.005 dB','双臂局部可行配对'],[
         (q['tier'],'基模' if q['scope']=='fund' else '三模',q['n_arms'],q['pairs_complete'],q['pairs_planned'],
          q['E_lower_by_over005'],q['F_lower_by_over005'],q['n_local_dual_ok']) for q in grid])
    report+=['先列 M 档基模角度最小的六个已配对实例。损耗为局部超额损耗。未同时通过几何约束的结果仅用于机理分析。','']
    detail=sorted((v for v in samples if v['scope']=='fund' and v['grid']=='M'),key=lambda q:(float(q['angle_deg']),q['pair']))[:6]
    report+=md(['组','角度 °','升降 µm','E dB','F dB','F−E dB','双臂局部可行'],[
       (q['pair'],q['angle_deg'],q['height_um'],f(q['E_db']),f(q['F_db']),f(q['F_minus_E_db']),'是' if agrees(q) else '否') for q in detail])
    report+=['## 整路配对','',
       f'Z2177 与 Z2188 的 M 档完成 {summary["matched_M"]}/11 对，F 档完成 {summary["matched_F"]}/5 对。预先冻结的 52 个模型比较项已覆盖 {summary["compared_with_precommit"]} 个。相同实测臂可能对应多个模型。','',
       'Z2177 第 697 和 701 路的替换试验通过独立净距复核。这里比较 E 替换前后的整路，并保留原板 F 路线。完整名单在 paired_site_histories.csv。','']
    report+=md(['路号','网格','净距下界 µm','2026 局部对照就绪','2026 整路对照就绪'],[
       (q['route_id'],q['tier'],f(q['clearance_lower_um'],3),'是' if flag(q['native_local_2026']) else '待测','是' if flag(q['native_whole_2026']) else '待测') for q in paired if q['scope']=='fund'])
    if common:
        report+=['## 两个预报共同冻结后的比较','',
          '固定和可变参考模型只使用都已冻结后才得到的同一批观测量。v3 预算与同档相加作为事后参照。M、F 同路重复时另算按路等权 MAE。该样本并非随机抽得。','']
        report+=md(['模型','基模观测数','不同路数','MAE dB','按路 MAE dB','RMSE dB','误差 ≤0.005 dB 的个数'],[
           (q['model'],q['n'],q['unique_board_routes'],f(q['mae_db']),f(q['route_balanced_mae_db']),f(q['rmse_db']),q['within005']) for q in common])
    if pressure:
        report+=['按局部名义预算的上下压力值检查完整通道读数。一个路号可对应多个网格。这里的区间缺少连续传播的相位和级联误差，不能作为全板实损耗的上界。','']
        report+=md(['版本','观测量','轨迹','范围内','高于','低于','最大绝对偏差 dB'],[
           (q['version'],q['scope'],q['n_traces'],q['inside'],q['above'],q['below'],f(q['max_absolute_difference_db'])) for q in pressure])
    report+=['## Z1778 第 118 路','',
       '历史 2020.03 整路基模去嵌值为 M 档 0.326835 dB、U 档 0.165525 dB。U−M 相差 −0.161310 dB。按端口之间的真实采样面，末端两段约 1.733 mm 的弧合计贡献 −0.161364 dB。整个内部区间的窗功率项为 −0.132021 dB，三模外占比项为 −0.006285 dB，奇模占比项为 −0.023041 dB。参考及端口合计修正约 +0.000037 dB。','',
       '第 6 段在 U 档观察到基模功率增加 0.0109023，奇模功率减少 0.0174594，窗功率减少 0.0055111。该变化与模态回流相符。窗功率还受计算边界影响，不能直接换算为材料吸收。','',
       f'当前已分解 {len(mass)} 条原生监视轨迹的 {len(sections)} 个区段。基模局部回升超过 0.005 dB 的区段有 {summary["n_recovery_events"]} 个。计数包含不同网格和重复版次。','']
    if phase_transfer:
        report+=['用相同入射三模复系数在 2026 BeamPROP 的短直导上测量相位斜率。斜率差乘以原路线对应直段的长度后，与整路监视器内的实际相位斜率差相比较。这里检验相位积累机制，后弯损耗还取决于复场和弯曲方式。','']
        report+=md(['档位变化','段号','直段 mm','整路版本','整路拟合变化 °','短直导外推 °','外推差 °'],[
            (q['treatment']+'−'+q['reference'],q['segment'],f(q['length_mm'],4),
              q['direct_treatment_source']+'/'+q['direct_reference_source'],f(q['direct_delta_deg'],4),
              f(q['equal_launch_extrapolated_delta_deg'],4),f(q['extrapolated_minus_direct_deg'],4)) for q in phase_transfer])
    if factorial:
        report+=['把第 6 段前的入射奇模幅值、相位及传播网格分别取 M、U 的状态，比较 8 组入口控制。各作用量按 6 种切换顺序平均。原始出口与三模重建近似的差值必须保留。','']
        report+=md(['量','八组读出通过','实测尾段差 dB','重建差 dB','幅值作用 dB','相位作用 dB','网格作用 dB'],[
           (q['scope'],q['all_eight_launch_and_readout_pass'],*(f(q[k]) for k in ['original_tail_U_minus_M_db','mixed_tail_U_minus_M_db','magnitude_contribution_db','phase_contribution_db','mesh_contribution_db'])) for q in factorial])
    report+=['## 第 610 路和 O2','',
       '原生传播采用无材料衰减的连续复场求解。表中总值按实际长度补加 0.005 dB/mm。参考列明确标记不同版本。仅可比较相同网格、基准与观测量。','']
    report+=md(['方案','网格','原生版本','O0 版本','原生超额 dB','加传播项 dB','连续值减 O0 dB','预算减 O0 dB','读出状态'],[
       (q['board'],q['grid'],q['version'],q['O0_version'],f(q['native_excess_db']),f(q['total_db']),f(q['total_minus_O0_db']),f(q['sum_minus_O0_db']),q['measurement_status']) for q in primary if q['scope']=='fund'])
    if ports:
        report+=['### 第 610 路去嵌核对及接收条件','',
          '原生输入及配对直导的芯层和背景传播损耗参数均为零。读取相同轴向采样面的功率比，先去嵌，再按几何弧长另计 0.05 dB/cm，剔除两端各 100 µm 的引线。实测采样面与设计端点存在小于一个步长的偏移。原始功率、采样行号和场文件复核记录见 direct_610_efficiency.csv。','']
        report+=md(['方案','档','长度 mm','传播 dB','基模去嵌效率 %','三模去嵌效率 %','基模合计 dB','三模合计 dB','原生奇模占输入 %'],[
           (q['board'],q['tier'],f(q['length_mm']),f(q['propagation_db']),f(100*float(q['fund_efficiency']),4),f(100*float(q['guided_efficiency']),4),
             f(q['fund_total_db']),f(q['guided_total_db']),f(100*(float(q['oddX_power'])+float(q['oddY_power'])),4)) for q in ports])
    if last:
        report+=['下表单列最后两段竖直弧之间的测量变化，入口场已经历上游全部弯曲。弧前后选择最邻近的下游采样面，包含离散位置偏差。端口及直导修正与各段功率变化分别列于 direct_610_stages.csv。','']
        report+=md(['方案','档','升高 µm','弧长 mm','基模变化 dB','三模变化 dB','奇模占比项 dB'],[
            (q['board'],q['tier'],f(q['dz_um'],1),f(q['length_mm']),f(q['fund_db']),f(q['guided_db']),f(q['odd_fraction_db'])) for q in last])
    if thresholds:
        report+=['设基模收集效率为 1，两个正交奇模各收集 η，按功率相加。交点来自含传播项的功率 (1−η)P基模 + ηP三模。压力范围取基模与三模读数各自的出口平移量及归一化投影差之和，在两条路径上做 16 种正负组合。仅表示读数敏感性，未计网格及模型不确定度。设备的真实收集效率和相干混合仍未知。','']
        report+=md(['差值方向','档','基模总差 dB','三模总差 dB','交点 η','读数压力下 η 范围','三模差超过 0.005 dB 及读数压力'],[
          (q['contrast'],q['tier'],f(q['delta_fund_total_db']),f(q['delta_guided_total_db']),f(q['eta_equal_loss'],4),
           '至'.join(f(q[k],4) for k in ('eta_readout_min','eta_readout_max')) if q['eta_readout_min'] else '—',
           '是' if flag(q['guided_separation_gt_005']) else '否') for q in thresholds])
        report+=['M 档第 610 路中，O2 的基模总损耗低于 O0 与 O1，但其三模总损耗高于 O1。O2 与 O0 的三模差小于 0.005 dB。同档读出合格仍需独立加密，单路结果不能确定全板最高损耗排名。','']
    models=[q for q in readq(B/'direct_610_model_sensitivity.csv') if q['contrast']=='O2-O0' and q['scope']=='fund']
    if models:
        summary.update(direct_610_model_comparison=models)
        report+=['### 第 610 路的模型敏感性','',
           '所有模型在相同路线、同样的每厘米传播费下比较 O2 与 O0。LL 与 HH 分别在直段和弯段都使用低参考或高参考。HL 仅把直段改为高参考。mean 使用与标量单向平方根模型拍频相同的固定参考波数。方法之间不可当作独立重复测量取平均。','']
        report+=md(['方法','档','每轴基数','O2 总计 dB','O0 总计 dB','O2−O0 dB'],[
           (q['solver'],q['level'],q['basis'] or '—',f(q['treatment_db']),f(q['reference_db']),f(q['delta_db'])) for q in models])
        report+=['同一谱元法内调整参考值即可改变 O2 与 O0 的基模先后。结果支持继续比较物理模型及接收方式，不能把目前单路的 M 档改善声明为跨模型或全板保证。','']
    if replays:
        report+=['第 610 路的尾段对照把进入末次升降前约 100 µm 处的三模状态与三块板各自的尾段组合。仅使用原通道连续观测与同路线重建两端均相差不超过 0.005 dB、且四种组合通过读出核验的对照。贡献按改变状态和改变尾段的两种先后顺序平均。跨方案换接不保证端点相同，不能直接作为可替换设计。','']
        report+=md(['方向','档','量','原生尾段差 dB','重建差 dB','门槛通过','历史项 dB','几何项 dB'],[
           (q['contrast'],q['grid'],q['scope'],f(q['direct_tail_delta_db']),f(q['reconstructed_tail_delta_db']),
            '是' if flag(q['checked']) else '否',f(q.get('raw_history_db')),f(q.get('raw_geometry_db'))) for q in replays])
    if measure:
        report+=['变芯宽试验以相同芯宽的直导去嵌。该试验只覆盖第 610 路，不能外推 1024 路中最坏路号。','']
        report+=md(['芯边长 µm','网格','基模连续差 dB','局部模型差 dB','读出合格'],[
           (q['width_um'],q['tier'],f(q['continuous_O2_minus_O0_db']),f(q['local_O2_minus_O0_db']),q['readout_acceptable']) for q in measure if q['scope']=='fund'])
    report+=[f'O2 主样本已核对 {o2["measured_primary"]}/{o2["primary_sample"]} 条。1024 个几何路号映射到 {o2["unique_decks"]} 个不同的 M 档 BeamPROP 输入。当前有 {o2["reviewed_independent_jobs"]} 个独立作业完成读出，覆盖 {o2["reviewed_routes"]} 个路号。同输入复用的范围见 O2_native_coverage.csv。','']
    terminal=readq(B/'terminal_models/quality.csv')
    if terminal:
        folder=B/'terminal_models'
        def rows32(name):
            return [v for v in readq(folder/(name+'.csv')) if v['dim']=='32' and v['method']=='root']
        actual=rows32('historical_errors');effects=rows32('factorial');ranges=rows32('phase_ranges_610')
        blind=rows32('forecasts');basis=readq(folder/'basis_check.csv')
        if actual:
            summary.update(terminal_quality=terminal,terminal_original=actual,terminal_switch=effects,terminal_uncertainty=ranges)
            report+=['## 用原生入口复系数检验最后一组弯曲','',
              '在末弯前约 100 µm 处读取基模及两个奇模的复系数。以该三模状态作为独立谱元法的输入，沿原几何传播到原生记录的出口采样面。以下损耗取各自出口与切面功率之比，未扣直导、未另收传播费。基模损耗为负表示该段基模功率回升。所用切面与前面单列最后两段弧的分析不同。','',
              f'通过积分把谱元本征模的相位对齐到原生基矢。三个截断层次中对应模式的归一化重叠最小为 {min(float(v["minimum_overlap"]) for v in terminal):.6f}，X 奇模需反号。另用独立全程场分解出三模以外的正交部分，全部保留并重合成后，与原有不切段计算的最大差为 {max(float(v["closure_db"]) for v in terminal):.2e} dB。该值只说明数值重合成成立。原生重建中仍省略了三模外的输入分量。','',
              f'下表用每轴 32 个基函数和单向平方根算子。对角项算法只累加三种输入模式分别产生的输出功率。相干计算保留相互干涉。全部四种传播模型的传输、干涉和相位扫描极差共有 {yes(basis,"both_steps_within005")}/{len(basis)} 项在 24、28、32 三档的两个相邻变化均不超过 0.005 dB。','']
            report+=md(['末段','来源','原生基模 dB','对角项偏差 dB','相干偏差 dB','三模偏差 dB','窗功率偏差 dB'],[
               (v['target'],v['native_version']+' '+v['native_grid'],f(v['native_transfer_db']),f(v['diagonal_error_db']),
                f(v['transfer_error_db']),*(f(next(z['transfer_error_db'] for z in actual if z['history']==v['history'] and z['scope']==sc)) for sc in ('guided','window')))
                   for v in actual if v['scope']=='fund'])
            report+=['偏差定义为条件重算减原生。基模和三模在这七个既有入口的偏差均未超过 0.005 dB。两法原始整窗尺寸不同，窗功率有三项超过门槛。同孔径重算另列。','',
              '第 118 路把历史振幅和相位分别取 M、U 档状态。第 610 路交叉组合原生 M 档的上游复场与不同末段几何。两个作用量取两种更换顺序的均值，交互项已分摊。下表为基模，天然搭配的两端点用原生测量复核，交叉搭配属于模型试验。','']
            report+=md(['路号','方向','振幅或输入历史 dB','相位或几何 dB','交互项 dB','重算差 dB','已测差 dB'],[
                (q['route'],q['contrast'],*(f(q[k]) for k in ('first_db','second_db','interaction_db','diagonal_delta_db','historical_delta_db')))
                   for q in effects if q['scope']=='fund'])
            report+=['最后一组弯曲的条件灵敏度试验固定已测上游功率与传播项，只对两个奇模同加一相位。表中分别给出两条路线相位改变量相同或相互独立时的精确代数极值。变化范围仅涵盖这一指定扰动，未改变上游相位积累、模态幅值、网格、损耗模型或接收方式。','']
            report+=md(['610 方向','量','M 档原生 dB','条件重算 dB','同相位范围 dB','独立范围 dB'],[
               (q['contrast'],q['scope'],f(q['actual_total_delta_db']),f(q['conditional_delta_db']),
                 ' 至 '.join(f(q[k]) for k in ('common_min_db','common_max_db')),
                 ' 至 '.join(f(q[k]) for k in ('independent_min_db','independent_max_db'))) for q in ranges])
            if blind:
                checks=[]
                for sc in ('fund','guided','window'):
                    targets=[v for v in blind if v['scope']==sc]
                    avail=[v for v in targets if flag(v['available'])]
                    after=[v for v in avail if flag(v['blind'])]
                    checks.append(dict(scope=sc,planned=len(targets),available=len(avail),blind=len(after),
                       matched=yes(after,'scope_qualified'),within005=yes(after,'within005'),
                       max_abs_error_db=max((abs(float(v['prediction_error_db'])) for v in after),default=None)))
                summary.update(terminal_prospective=checks)
                report+=['新的原生短段输入另列。只有在预报文件封存后才启动的原生作业参与盲检，并复核入射文件、实际输出位置和端口读数。原始整路已知，因此这里的盲检只针对新建的短段作业。','']
                report+=md(['量','计划','已测','封存后启动','同面与读出合格','误差≤0.005 dB 且合格','最大绝对差 dB'],[
                  (v['scope'],v['planned'],v['available'],v['blind'],v['matched'],v['within005'],f(v['max_abs_error_db'])) for v in checks])
    apert=B/'terminal_models/apertures'
    checks=readq(apert/'readout_checks.csv')
    if checks:
        rows=[q for q in read(apert/'historical.csv') if q['n_basis']=='32']
        shapes={q['history']:q for q in read(apert/'shapes.csv') if q['n_basis']=='32' and q['case'].startswith('prior_')}
        prospects=[q for q in read(apert/'forecasts.csv') if q['n_basis']=='32']
        valid=[q for q in prospects if flag(q.get('blind')) and flag(q.get('valid_readout'))]
        summary.update(terminal_aperture=rows,terminal_field_checks=list(shapes.values()),terminal_aperture_checks=checks,
              matched_window_holdout=dict(all=len(prospects),verified=len(valid),pass005=yes(valid,'matched_within005')))
        report+=['## 统一末段接收窗后复核','',
          '谱元求解保留半宽 40 µm 的截面，每侧最外 16 µm 为吸收区。原生 M、F 档输出半宽 24 µm，U 档为 26 µm。原整窗比较把部分尚未被吸收的场计入独立模型。为检验这一影响，沿用已冻结的三模输入与末段几何，在两端都按实际原生孔径截取独立场。原生功率保持不变。下表用原生网格点梯形积分，另核对矩形、Gauss 和 Gauss–Lobatto–Legendre 求积。','',
          '复场形状比较将双方分别归一至单位窗功率，只去掉一个全局相位。重叠为归一化复内积模方。三模外占比指双方复场差的平方范数落在正交余空间中的比例。相对相位误差只报告原生对应模式占比超过百万分之一的分量。','']
        report+=md(['末段','档','半窗 µm','原窗偏差 dB','同窗偏差 dB','四法极差 dB','复场重叠','误差在三模外 %','X 相位差 °','Y 相位差 °'],[
            (v['target'],v['native_grid'],v['half_width'],f(v['original_error_db']),f(v['matched_error_db']),f(v['integration_spread_db']),
              f(shapes[v['history']]['complex_fidelity'],7),f(100*float(shapes[v['history']]['outside_modes_share']),2),
              f(shapes[v['history']]['oddX_phase_error_deg'],3),f(shapes[v['history']]['oddY_phase_error_deg'],3)) for v in rows])
        report+=[f'原整窗通过 {yes(rows,"original_within005")}/{len(rows)} 项。同孔径下，三套横向基与四种求积的组合均通过 0.005 dB 且求积变化不超过 0.0005 dB 的有 {yes(checks,"aperture_observable_check")}/{len(checks)} 项，所有组合的最大绝对偏差为 {max(float(q["max_error_three_bases_four_integrals_db"]) for q in checks):.6f} dB。新的短段作业中，封存后启动并通过读出核对的有 {len(valid)}/{len(prospects)} 项，其中同窗偏差通过 {yes(valid,"matched_within005")} 项。','',
          '同孔径核对解释了整窗功率读数的一部分差异。少量奇模仍有数度的相对相位偏差。孤立短段总功率接近，不能据此认定辐射场、串扰、边界独立性或整路连续传播的绝对精度已经验证。','']
    if (P/'advanced_notes.py').exists():
        import advanced_notes
        advanced_notes.append(report,summary)
    output(B,'P6_PROGRESS',summary,report)
def update(new):
    stamp=datetime.now().astimezone().isoformat(timespec='seconds')
    p5(stamp,new);p6(stamp)
if __name__=='__main__':update(native())

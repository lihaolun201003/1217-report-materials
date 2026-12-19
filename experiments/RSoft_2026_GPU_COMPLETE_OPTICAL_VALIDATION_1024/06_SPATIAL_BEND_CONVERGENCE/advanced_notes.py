"""Compact evidence and limitations for additional P6 validation."""
from aggregate import *
from research_notes import f,md
D=B/'modal_pose';H=D/'history';N=D/'native';T=B/'reference_audit'
def percent(x,d=3):return f(float(x)*100,d)
def signed(x):
    if x in (None,''):return '—'
    return f'{float(x):+.6f}'
def modal(report,summary):
    quality=readq(D/'quality.csv');rows=readq(D/'summary.csv')
    if len(quality)!=12 or not rows:return
    pop=[r for r in rows if flag(r['local_only']) and flag(r['positive_height_only'])]
    ef=[r for r in pop if r['contrast']=='F-E']
    phi=read(D/'mirror.csv');eligible=[r for r in pop if r['eta']=='0.01' and r['contrast']!='F-E']
    summary.update(modal_pose_quality=quality,modal_pose_sensitivity=ef,modal_pose_alternatives=eligible)
    report+=['## 同一入射复振幅下的器件排序','',
        '沿用 93 组有符号同位姿 E/F 试件，另有 29 组允许布置传统升降。E 是倾斜双圆弧，F 是穿过弯道的长坡。D 在等高平面弯两侧紧邻布置传统 S 形升降，Dhalf 把每一侧余下直段的一半移至升降和弯道之间。两种 D 的长度相等，空间位置不同。仅检验局部位姿和器件几何，装板净距尚需另验。','',
        '在器件标称起点前 100 µm 的入射面，令基模复振幅为正实数 √(1−η)，两奇模复振幅满足 |X|²+|Y|²=η。两臂共用同一输入向量，各自沿完整器件传播并匹配同长度、同入射态的直导。比较出口基模以及三导模功率和。总差计入每毫米 0.005 dB 的传播损耗一次，排除外加的两段 100 µm 引线。','',
        f'独立标量谱元计算含单向平方根及近轴两种传播法，保留导模子空间以外的中间场。仅在输入和最终读数使用三模投影。纯基模差分回放 {sum(int(v["contrast_replays"]) for v in quality)} 条，最大绝对偏差 {max(float(v["max_pure_contrast_error_db"]) for v in quality):.2e} dB。12 组正负高度配对在翻转 Y 基矢后，矩阵元素最大偏差 {max(float(v["operator_mirror_gap"]) for v in phi):.2e}。','',
        '下表仅计双臂局部可行且高度为正的 42 种独立几何。以 0.005 dB 为分辨阈值，纯基模时两模型均给出 E 较低。固定奇模比例后，在复振幅球面上求功率比的极值。若同一个候选向量在两模型中都使 F 低过阈值，即记为“可翻转”。若两模型在整个球面上都使 E 低过阈值，记为“E 始终低”。其余为未定，不能把任一模型的独立最优相位作为两模型的共同证据。','']
    report+=md(['奇模功率 %','口径','样本','E 始终低','可翻转','未定'],[
        (percent(v['eta'],1),v['scope'],v['pairs'],v['second_always_lower'],v['opposite_to_pure'],
         int(v['pairs'])-int(v['second_always_lower'])-int(v['opposite_to_pure'])) for v in sorted(ef,key=lambda w:(float(w['eta']),w['scope']))])
    report+=['奇模功率 1% 时，继续比较传统升降。下表前两列排序取自纯基模输入；“可翻转”只统计纯态排序已明确且存在共同反向输入的几何。','']
    report+=md(['对照','口径','局部可行','纯态前者低','纯态后者低','1% 可翻转'],[
        (v['contrast'],v['scope'],v['pairs'],v['pure_first_lower'],v['pure_second_lower'],v['opposite_to_pure']) for v in eligible])
    report+=['结果适用范围为该标量模型、给定空间参考系、固定 η 和三模输入。极值和转序比例都不是实际线路发生概率。复振幅、直导、极值及复算证据保存在 modal_pose 各批次目录和 decisions.csv。','']
def history(report,summary):
    ranges=[r for r in readq(H/'range.csv') if r['metric']=='eta' and r['cohort']=='finest_per_geometry' and flag(r['omission_screen'])]
    if not ranges:return
    rows=read(H/'stations.csv');q=ranges[0]
    closest=[r for r in read(H/'nearest.csv') if r['cohort']==q['cohort'] and flag(r['omission_screen'])]
    projected=[r for r in readq(H/'projected_summary.csv') if flag(r['positive_height']) and flag(r['finest_per_geometry'])]
    nominated=[r for r in projected if r['pair'] in ('ed6a9b71b240','80703a2e93ce')]
    summary.update(modal_history_ranges=ranges,modal_history_nearest=closest,modal_history_trials=nominated)
    report+=['### 来自真实线路的弯前状态','',
        '只读取已闭合、按真实装板几何传播的原生监视器。前程已有转弯且当前弯段前有至少 101 µm 连续直段时，取弯前约 100 µm 的原生采样行，站位取整和距离误差均保留。按几何哈希和段号去重，保留最细网格，同档取 2026。导模和与窗功率的相对差绝对值超过 0.0005 的站另列。','',
        f'原始 {len(read(H/"routes.csv"))} 条整路传播记录共有 {len(rows)} 站，去重 {sum(flag(v["finest_per_geometry"]) for v in rows)} 站。筛后保留 {q["unique_geometries"]} 种几何、{q["stations"]} 站。两奇模占三导模功率和的比例为 {percent(q["min"],4)}% 至 {percent(q["max"],4)}%，中位数 {percent(q["median"],4)}%。达到 1% 的有 {next(v["at_least"] for v in ranges if v["threshold"]=="0.01")} 站。5% '+('位于当前观测范围外，仅作压力试验。' if float(q['max'])<.05 else '位于观测范围内。'),'',
        '以 d=√(1−|uᴴv|²) 衡量归一化三模态与合成试验输入的距离。d=0 对应只差整体相位。段号按原始几何从 0 算起。','']
    report+=md(['Y 目标相位','板','路','档','段','X %','Y %','Y 相位 °','d'],[
        ('−90°' if v['trial']=='minus' else '+90°',v['board'],v['route_id'],v['tier'],v['segment'],
          percent(v['x_fraction'],4),percent(v['y_fraction'],4),f(v['phase_Y_deg'],3),f(v['distance'],5)) for v in closest])
    report+=['将各站三模态归一化，保留 X、Y 相对基模的相位，并以原生基矢约定代入假设器件两臂。仅计同一前程态在两种标量传播模型下均翻转纯基模排序的站。','']
    report+=md(['器件组','口径','前程态数','翻转数','平方根模型最小差 dB','最大差 dB'],[
        (v['pair'],v['scope'],v['measured_states'],v['opposite_to_pure'],signed(v['min_h_db']),signed(v['max_h_db'])) for v in nominated])
    report+=['实际取样面位于下一段弯前，合成试验取样面位于整个器件入口前。器件内部可能还有直段，进入首弯时的相位将继续改变。条件代入省略上游辐射场，也没有重布线路或调整空间姿态。由此得到的排序变化不代表被采样通道已经安装这些器件。','']
def trials(report,summary):
    rows=readq(N/'matches.csv');forecast=readq(N/'model_grid.csv')
    if not forecast:return
    ready=[v for v in forecast if v.get('adjacent_screen')]
    summary.update(native_mix_predictions=forecast,native_mix_observations=rows,native_mix_grid=readq(N/'grid_controls.csv'))
    report+=['### 原生混合输入的预报与验证','',
        '在首批八组独立传播计算后，选取两组局部几何可行的试件。ed6a9b71b240 为 5°、+200 µm，80703a2e93ce 为 10°、+250 µm，半径均为 15 mm。输入向量取 [√0.99, 0, ±0.1i]，纯基模控制取 [1, 0, 0]。相位指 z=0 处 Y 奇模相对于基模的相位。两组都做 −90°，第一组另做 +90°。仅在预报文件封存后发起的新增混模算例属于预报核对。','',
        f'局部独立模型按 24、28、32 个横向基函数逐轴复核。已形成 {len(ready)}/{len(forecast)} 条相邻精度对照，通过 0.005 dB 的为 {sum(flag(v["adjacent_screen"]) for v in ready)} 条。'+(f'最大相邻差 {max(float(v["max_adjacent_change_db"]) for v in ready):.6f} dB。' if ready else ''),'',
        '同版原生对照须具有相同源文件散列并逐采样面对齐直导。下表给出总损耗 F−E，正值表示 E 低。模型偏差取 28 阶模型减原生。原生读出通过只说明已通过该档的功率、出口读出和入射条件检查，跨网格精度另见 grid_controls.csv。','']
    if rows:
        report+=md(['组','档','入射','口径','实算 dB','平方根偏差','近轴偏差','读出','相对纯态翻转'],[
          (v['pair'][:6],v['grid'],{'pure':'纯','minus':'−90°','plus':'+90°'}[v['launch']],v['scope'],signed(v['delta_total_db']),
           signed(v['h_error_db']),signed(v['s_error_db']),'通过' if flag(v['passes_readout']) else '复核',
           ('是' if flag(v['direct_reversal']) else '否') if v.get('direct_reversal') else None) for v in rows])
    mixed=[v for v in rows if v['launch']!='pure']
    report+=[f'原生混合入射双臂已闭合 {len(mixed)//2}/9 组网格对照，按两种接收口径计 {len(mixed)} 条。两种独立传播模型都给出正确且可分辨符号的有 {sum(flag(v["both_sign_confirmed"]) for v in mixed)} 条，两模型差值误差都不超过 0.005 dB 的有 {sum(flag(v["both_numeric_within_005"]) for v in mixed)} 条。未完成的网格不计作通过。','']
def ruler(report,summary):
    rows=readq(T/'summary.csv')
    if not rows:return
    pairs=[r for r in readq(T/'pairs.csv') if r['model']=='variable']
    proof=load(T/'proof.json')
    summary.update(ruler_audit_overview=rows,ruler_audit_pairs=pairs,ruler_audit_controls=proof)
    report+=['## 直导参照能解释多少预测差异','',
        '对于每条臂，用同一输入面和同一输出面计算未经直导校正的损耗 A 和直导自身损耗 S，再保留输入归一化残差。模型减原生的附加损耗偏差等于 A 的差值、原生 S 减模型 S，以及归一化项三者之和。两板比较时对这三项逐项做差。各项均以 dB 表示。','',
        f'冻结预测中以直导传播算子独立恢复分母。{proof["fixed_controls"]} 条原存固定参考功率最大偏差 {proof["max_fixed_ruler_gap"]:.2e}，另以全场检查 {proof["direct_controls"]} 条，三模复振幅向量最大差 {proof["max_direct_gap"]:.2e}。{proof["locked_prediction_controls"]} 条已存器件预测值保持不变。','',
        '下表包含原有与新增整路数据，重复几何和版本都保留。每项按网格及版本单列，不应用本表计数声称独立盲测精度。','']
    report+=md(['口径','模型','记录','最大绝对差','直导最大项','超 0.005','去掉直导项后仍超限'],[
        (r['scope'],r['model'],r['measurements'],f(r['max_abs_error_db']),f(r['max_abs_ruler_contribution_db'],8),r['over_005'],r['still_over_005_without_ruler']) for r in rows if r['subset']=='all'])
    report+=['重要配对采用随入射态调整参考波数的冻结模型。每行都标出两个原生版本，依次对应差值的前者和后者。相同几何的跨版对照另保留，不能与同版配对合并。','']
    report+=md(['路','对照','档','前者版本','后者版本','口径','预测偏差','未校正项','直导项'],[
        (r['route_id'],r['contrast'],r['left_grid'] if r['left_grid']==r['right_grid'] else 'U−M',r['left_version'],r['right_version'],
           r['scope'],signed(r['model_minus_native_db']),signed(r['raw_contribution_db']),f'{float(r["ruler_contribution_db"]):+.3e}') for r in pairs
        if not (r['contrast'].startswith('O') and r['pairing']=='mixed')])
    report+=['未校正项仍包含传播算法、导模基底、边界、实际读出面取整和相位累积等影响。分母差分小只能排除该项独自解释观测偏差的可能，不能量化两套计算共有的偏差。完整明细见 reference_audit。','']
def prefix(report,summary):
    rows=readq(P/'kbar/prefix_summary.csv')
    if not rows:return
    summary.update(terminal_intervention=rows)
    report+=['## 第 209、421 路的末弯入口替换试验','',
        '为分辨参考波数变化后仍存在的差异，以 F 档独立 FFT 的固定低参考结果作起点。末弯输入按基模、Y 奇模和其余复场三项精确分解。分别传播后保留三列输出，复合结果已与整段直接传播核对。两种方法的 Y 模方向由截面积分对齐。','',
        '从 2026 年原生 F 档监视器取末弯入口两侧最近的采样面。用已拟合的直段相对相位斜率把 Y 模相位修正到解析接点。功率直接采用各自采样值。X 奇模功率小于 10⁻⁶，保留 FFT 原有的其余复场。分别只替换相位、只替换基模与 Y 模幅度、同时替换两者，比较末段输出。','',
        '表中偏差均为 FFT 减原生，单位为 dB。相位和幅度分量分别取两种替换次序中的平均变化量。两项加直导校正和剩余差，等于原始偏差。表中报告较近的采样行，另保留另一侧输入及两次结果的差。此处 low、high、auto 指原生参考波数，作为起点的独立 FFT 始终取 low。','']
    report+=md(['路','原生','口径','原差','相位差 °','相位项','幅度项','直导项','余差','仅换相位后','同时替换后'],[
        (v['route_id'],v['native_variant'],v['scope'],signed(v['original_gap_db']),f(v['native_minus_fft_phase_deg'],3),
           signed(v['phase_contribution_db']),signed(v['amplitude_contribution_db']),signed(v['ruler_contribution_db']),
           signed(v['tail_residual_db']),signed(v['after_phase_gap_db']),signed(v['after_amplitude_phase_gap_db'])) for v in rows])
    report+=[f'末弯入口两侧的替换结果最大差 {max(float(v["station_substitution_spread_db"]) for v in rows):.2e} dB。去掉 FFT 其余复场的最大变化 {max(abs(float(v["residual_removal_sensitivity_db"])) for v in rows):.6f} dB。两项都只描述本组试件。','',
        '末段余差仍包含数值传播形式、模式投影、边界和读出面取整等影响。本试验借用了原生实测的前程状态来检验机制，不能据此评定独立预报精度或批准数据库替换。','']
def gpu(report,summary):
    tests=readq(P/'cuda/checks.csv')
    if not tests:return
    rows=readq(B/'cuda/readings.csv');native=readq(B/'cuda/native_comparison.csv');comp=readq(B/'cuda/contrasts.csv')
    summary.update(cuda_checks=tests,cuda_routes=rows,cuda_comparison=native,cuda_contrasts=comp)
    report+=['## 独立 CUDA 连续传播核验','',
         '先以完整 CPU 轨迹为对照，保留各段剩余步长、入射基矢、截面网格和直导，器件与直导同时作复双精度 FFT 推进。CPU 复算取自原始已归档运行，GPU 计时包含独立进程及读取、校验和写入开销。不同时间的主机负载可能不同。比例仅针对这一数值实现，不能换算成 BeamPROP 或 FullWAVE 的加速比。','']
    report+=md(['CPU 对照','采样面','CPU 秒','GPU 秒','耗时比','末场 L² 差','最大损耗差 dB','最大相位差 °'],[
         (v['host_id'].replace('bnum_mech_',''),v['stations'],f(v['host_elapsed_s'],2),f(v['process_s'],2),f(v['wall_ratio'],2),
          f'{float(v["terminal_l2"]):.2e}',f'{float(v["db"]):.2e}',f'{float(v["output_phase_deg"]):.2e}') for v in tests])
    if not rows:return
    report+=['实际线路对照使用与原生档位相同的标称横向间距、最大传播步长及宽度。在各解析端点补足余步。直导保留全部分段而将曲率置零。独立算法采用 1.5 的固定参考、随动标架和每侧外缘 8 µm 吸收层，与原生 STBC 的边界、参考波数和基底处理不同。器件沿途不重置复场。','']
    report+=md(['板','路','档','口径','附加 dB','直导 dB','传播 dB','累计 dB','末直段极差 dB'],[
         (v['board'],v['route_id'],v['grid'],v['scope'],f(v['excess_db']),f(v['ruler_db']),f(v['propagation_db']),
           f(v['total_db']),f(v['range_'+v['scope']+'_db'])) for v in rows])
    if comp:
        report+=['以下差值使用累计损耗。原生前后臂版本分别列出，未闭合的原生对照留空。','']
        report+=md(['试验','口径','独立差值','原生前者','原生后者','原生差值','偏差','直导项'],[
             (v['contrast'],v['scope'],signed(v['cuda_total_difference_db']),v.get('native_left'),v.get('native_right'),
              signed(v.get('native_total_difference_db')),signed(v.get('error_db')),signed(v.get('ruler_contribution_db'))) for v in comp])
    report+=['沿程三模相位、长直段拍长、出口面取整和同面直导偏差见 cuda 目录。CPU 对照验证后端的一致性，独立模型的物理差异及读出极差另行保留。','']
def outputs(report,summary):
    root=D/'complex_outputs'
    stats=[v for v in readq(root/'summary.csv') if v['launch']=='pure' and v['grid']=='M']
    if not stats:return
    cases=[r for r in read(root/'arms.csv') if r['grid']=='M' and r['method']=='h28w' and r['launch']=='pure' and r['pair']=='ed6a9b71b240']
    summary.update(exit_state_summary=stats,exit_state_example=cases)
    report+=['### 出口功率接近时仍需核对相位','',
         '只统计 2026 年原生 M 档的纯基模入射。模型与原生都按各自等长直导去嵌。“双臂”表示 E 和 F 两个单臂偏差均不超过 0.005 dB，“差值”表示 F−E 偏差不超过 0.005 dB。“抵消”表示差值通过但至少一臂超限。正高度局部样本去掉镜像，并要求两臂局部几何均可行。','',
         '奇模相位仅在模型和原生的该模式功率都大于 10⁻⁶ 时比较。用对应档直导的历史拍长修正标称与实测面之间不足一步的距离，并保留原始相位。相位统计只取差值通过的样本，在每一对的两臂及各可读奇模中取最大绝对误差。','']
    report+=md(['样本','模型','口径','读出通过','双臂','差值','抵消','平均绝对差 dB','相位中位 °','相位最大 °'],[
        ('正高度局部' if v['cohort']=='local_positive' else '含镜像',v['method'],v['scope'],v['readout_ok'],v['arm_pair_within005'],
         v['contrast_within005'],v['cancellation'],f(v['contrast_mae_db']),f(v['median_phase_error_deg_when_delta_passes'],3),
         f(v['peak_phase_error_deg_when_delta_passes'],3)) for v in stats])
    report+=['以 5°、+200 µm 试件为例。保持实测各模功率，把可靠奇模的相对相位改成平方根谱元模型的值。分别将原三模向量和改相位后的三模向量归一到单位范数，记作 u 和 v。对任意满足 0 ≤ A ≤ I 的后续无源功率读出，|uᴴAu−vᴴAv| 的上界为 √(1−|uᴴv|²)。由 uuᴴ−vvᴴ 的最大和最小特征值即可复核。此处只给出可辨识范围，不代表实际下游器件一定实现该变化。','']
    if cases:
        report+=md(['臂','基模损耗偏差 dB','Y 奇模功率 %','Y 相位偏差 °','只换相位的上界 %'],[
            (v['family'],signed(v['fund_error_db']),percent(v['Y_native_power'],3),signed(v['Y_aligned_error_deg']),percent(v['phase_only_distance'],3)) for v in cases])
    report+=['完整相对相位、三模复振幅重叠和未归一化的读出上界见 modal_pose/complex_outputs。上界不含辐射场，也不用于给串扰定值。','']
def conditional(report,summary):
    d=T/'conditions'
    if not (d/'status.json').is_file():return
    details=load(d/'status.json');evidence=read(d/'empirical.csv')
    data=read(d/'contrasts.csv');totals=read(d/'summary.csv')
    main=[q for q in data if q['model']=='variable' and q['left']=='O2' and q['scenario']=='reference_005']
    peaks=[q for q in totals if q['model']=='variable' and q['scenario']=='reference_005']
    summary.update(conditional_contrast=main,conditional_coverage=evidence,conditional_peaks=peaks)
    n=details['prior_replay']['rows']
    gap=max(details['prior_replay']['peak_replay_error_db'].values())
    report+=['## 全板连续模型的条件排序','',
        f'从原始冻结预测恢复直导归一后，与历史动态参考的 {n:,} 条逐路记录核对，最大差 {gap:.2e} dB。每个档位、每个读出口径独立处理。只有板内三维几何及解析序列都相同、同档读出已通过的 2026 年原生记录才固定为实测值。其他路号沿用连续模型。按真实长度计入 0.05 dB/cm 的传播项一次。','',
        '下表列出动态参考模型在每个未测路号允许 ±0.005 dB 扰动时的结果。两板共有的完全相同几何和分段共用一项误差。均值之差中公共项抵消。求最大值之差时，逐路假定一项达到正端点，其余项达到负端点，再交换两板方向。如此得到当前假设下可能的最小和最大差。表内均为前板减后板，负值表示损耗下降。','']
    report+=md(['前−后','档','口径','锚定路数','共同几何','平均差','平均差范围','最差路之差','最差路之差范围'],[
        (q['left']+'−'+q['right'],q['grid'],q['scope'],q['left_anchors']+'/'+q['right_anchors'],q['shared_geometries'],
        signed(q['mean_delta_db']),signed(q['mean_lo_db'])+' 至 '+signed(q['mean_hi_db']),
        signed(q['max_delta_db']),signed(q['max_lo_db'])+' 至 '+signed(q['max_hi_db'])) for q in main])
    report+=['固定已测读出只检验尚未测量的路号对排序的影响。不能由此推断已测量的通道已达到网格收敛。不同档位得出相反排序时，优先补齐对应整路读出。固定参考模型和按同档历史最大偏差加压的结果均单列在 reference_audit/conditions。历史样本包含 2020.03 和 2026 两版，压力大小不构成置信区间。','']
    report+=md(['板','档','口径','当前最差路','610 以外最差路','610−其他最大 dB','使 610 不再独居第一的最小扰动 dB','候选数'],[
        (q['board'],q['grid'],q['scope'],q['worst_id'],q['closest_other'],signed(q['route610_minus_other_db']),
         f(q['smallest_perturbation_to_unseat_610_db']),q['n_candidates']) for q in peaks])
    report+=['若 610 已非唯一最差，所需扰动记为 0。若所有未测项均补齐且 610 仍独居第一，该列留空。导模和基模的损耗排序分别核对。','']
def paired_change(report,summary):
    base=B/'contrast_O1_O2'
    if not (base/'summary.csv').is_file():return
    plan=load(base/'protocol.json');proof=load(base/'archive_check.json')
    table0=read(base/'summary.csv');pairs=read(base/'pairs.csv');states=read(base/'states.csv')
    summary.update(O1_O2_cancellation=table0,changed_route_states=states,cancellation_identity=proof)
    same='、'.join(map(str,plan['changed_unchanged_length']))
    changed='、'.join(map(str,plan['changed']))
    report+=['## O2 与 O1 的成对损耗差','',
        f'O1 和 O2 共有 {plan["unchanged"]} 条路线的三维几何、解析分段和真实长度完全相同。在逐条孤立传播假设下，这些通道同档损耗相减后为零。只需比较第 {changed} 路。将 12 个有符号差按“ O2 减 O1 ”相加再除以 1024，即得全板通道损耗算术均值之差。第 {same} 路保持弧段、曲率顺序和总长不变，只有直段长度重排，局部损耗相加模型对这五路给出零变化。','',
        f'用 11 种模型和两种读出口径共 {proof["n_total"]:,} 条冻结预测逐项复核，12 路差分与 1024 路直接求平均的最大差为 {proof["max_identity_gap_db"]:.2e} dB。几何长度引起的全板平均变化为 {plan["mean_propagation_delta_db"]:+.9f} dB。完整的原生或 CUDA 结果仅在 12 对均读出后填入。原生与独立算法分列，仍须分别核对每一臂的出口稳定性。','']
    def scaled(q,k):return '—' if not q.get(k) else f'{float(q[k])*1.e6:+.2f}'
    report+=['各列差值以 10⁻⁶ dB 为单位。“等长五路”表示五路对整板均值差的净贡献。“扰动门槛”假定 24 个变化臂各自可在同一幅度内变化，列出使当前均值差恰好归零所需的最小单臂误差。','']
    report+=md(['来源','口径','已收臂数','成对','双臂读出通过','全板均值差','等长五路','扰动门槛','状态'],[
        (z['method'],z['scope'],z['received_arms'],z['ready_pairs'],z['accepted_pairs'],scaled(z,'mean_delta_db'),
         scaled(z,'straight_redistribution_contribution_db'),scaled(z,'uniform_arm_shift_to_tie_db'),z['status']) for z in table0])
    report+=['下表给出每条变化路线的基模损耗差，单位为 dB。M、F、U 使用历史动态参考连续模型。读出尚未闭合时留空。','']
    lookup={(z['method'],int(z['route_id'])):z for z in pairs if z['scope']=='fund'}
    report+=md(['路号','v3 局部','M','F','U','独立 CUDA M','原生 M'],[
        (i,*(signed(lookup[k,i].get('delta_db')) for k in ('v3','dynamic_M','dynamic_F','dynamic_U','CUDA_M','BeamPROP_M')))
         for i in plan['changed']])
    report+=['此处的抵消适用于同输入、同参考、同算法且逐条独立的传播。引入邻路耦合或接收器差异后，即使两条通道自身几何相同，环境也可能不同。该恒等式不能推出两板的绝对峰值、平均透射率或串扰。逐路功率的线性均值之差另列于 contrast_O1_O2/summary.csv。','']
def drift(report,summary):
    d=B/'cuda_step';pack=B/'cuda_pack'
    rows=readq(d/'controls.csv')
    if not rows:return
    jobs=readq(pack/'timing.csv');obs=readq(pack/'readings.csv')
    compare=readq(d/'contrast.csv');budget=readq(d/'pair_budget.csv')
    fields=[v for v in readq(d/'field_change.csv') if v['comparison']=='finest_measured']
    summary.update(packed_process_timing=jobs,step_sensitivity=compare,paired_error_budget=budget,terminal_field_changes=fields)
    report+=['## 独立传播的直导误差与纵向步长','']
    if jobs:
        report+=[f'首批 44 条整路独立验证另用双路进程。已完成 {len(jobs)}/22 批、{len(obs)//2} 个试件。每项从居中基模重新开始并同时推进自己的等长直导。每批只共用坐标、模式基底和运行库缓存。两路间不传递光学状态。','',
             f'当前总进程时间 {sum(float(a["process_s"]) for a in jobs):.2f} 秒，推进事件合计 {sum(float(a["compute_s"]) for a in jobs):.2f} 秒。主机进程峰值 {max(float(a["host_rss_mib"]) for a in jobs):.1f} MiB，GPU 张量池峰值 {max(float(a["peak_pool_mib"]) for a in jobs):.1f} MiB。张量池不包含显卡驱动和其他进程。','']
    report+=['独立分裂步算法对横向差分动能 K 施加 exp(iKΔz)。方格间距为 Δx，背景波数为 β₀ 时，最大 |K| 为 4/(β₀Δx²)。当最大 |K| 与基模包络传播常数之和乘以 Δz 达到 2π，离散频率可能出现相差整周的分量。每一步的自由场算子仍保持范数，频率折叠本身不能证明误差来源。','',
         '下表列出短段核验、首个等长路线对和第 26 路步长控制，并保留所有已完成线路的对照。直导衰减拟合剔除前 0.5 mm 或 1% 长度中的较大值。“带内功率”在直导末场中取 |K| 与 2π/Δz 减实测包络传播常数之差小于 0.02 rad/µm 的频点。未落入频点时列空。','']
    select=[z for z in rows if z['kind']=='backend_check' or z['route_id'] in ('9','26','118')]
    report+=md(['试件','Δx µm','Δz µm','折叠临界 µm','直导 dB','拟合 dB/cm','频点数','带内功率','直导相移 °'],[
        (z['label'],f(z['dx_um'],3),f(z['dz_um'],4),f(z['critical_first_step_um'],5),f(z['fund_ruler_db']),
         f(z['ruler_db_per_cm'],7),z['frequencies_in_shell'],f'{float(z["reference_power_shell_002"]):.2e}' if int(z['frequencies_in_shell']) else None,
         signed(z['drift_deg'])) for z in select])
    if compare:
        report+=['第 26 路仅改变最大纵步长，分段末尾均按实际几何余量补步。下表中校正差等于原始器件差减直导差。每档单列两路中较大的直导损耗绝对值。','']
        report+=md(['纵步 µm','口径','器件差','直导差','校正差','单臂直导最大值','两臂出口极差和'],[
            (f(q['dz_um'],5),q['scope'],signed(q['raw_delta_db']),signed(q['ruler_delta_db']),signed(q['O2_minus_O1_db']),
              f(q['max_single_reference_db']),f(q['readout_sum_db'])) for q in compare])
    if fields:
        report+=['在完全相同的横向采样点比较复场。保真度为归一化重叠的平方。同时给出去除整体相位前、去除后及再归一后的 L² 差。','']
        report+=md(['板','路','粗步','细步','对象','保真度','原始 L²','去相位 L²','归一形状 L²'],[
            (q['board'],q['route_id'],f(q['coarse_step_um'],4),f(q['fine_step_um'],4),q['field'],f(q['fidelity'],8),
             f(q['raw_l2']),f(q['aligned_l2']),f(q['normalized_aligned_l2'])) for q in fields])
    report+=['误差表见 cuda_step。0.5 µm 仅作为目前最细的对照步长。纵步变化和出口读出极差用于敏感性分析，不是连续极限的误差上界。不同横向网格的复场不直接相减。','']
def straight_control(report,summary):
    d=B/'cuda_step/straight'
    if not (d/'processed.json').exists():return
    records=read(d/'readings.csv');gates=read(d/'tests.csv');meta=load(d/'processed.json')
    h=load(B/'cuda_step/archive/proof.json');a,b=h['conditions'];u=read(d/'timing.csv')
    summary.update(straight_legacy_check=h,straight_control_checks=gates,straight_control_readings=records,straight_cuda_timing=u)
    report+=['### 同长直导的数值分辨能力','',
         f'从历史独立标量库逐项核对 {h["checked_outputs"]} 份输入与输出。按末面基模损耗除以含数值引线的直导长度，{a["observations"]} 个未达到整周条件的记录至多为 {a["max_db_cm"]:.3e} dB/cm，{b["observations"]} 个达到条件的记录为 {b["min_db_cm"]:.3e} 至 {b["max_db_cm"]:.3e} dB/cm。后者只包含 {b["geometries"]} 个不同几何，网格、窗口、吸收设置不完全匹配。该历史比较用于提出机制假设。','',
         f'新试验在同一根 4.5 mm 直导上，每隔 75 µm 保留复振幅、三导模和窗口功率。已取得 {len(records)}/34 个格点和 {len(gates)}/8 个预先限定的检查，其中 {meta["passed"]} 个通过。线性功率恒等式 1−P₀ = (1−P窗)+(P窗−P₀) 的最大闭合误差为 {meta["max_energy_closure"]:.2e}。不附加材料损耗。','',
         '下表按网格逐项列出误差。偶偶对称的基模不能占据两个方向的奇对称奈奎斯特行列，故临界纵步使用实际可用的最大偶对称动能。相位差相对于同一横向离散算子的无吸收基模。形状差去掉整体相位并各自归一。去吸收对照只用于验证范数守恒。','']
    report+=md(['边长格点','横向 µm','纵向 µm','临界 µm','吸收层','基模 dB','窗口 dB','相位差 °','形状 L²','带内功率'],[
         (q['n'],f(q['pitch_um'],3),f(q['step_um'],5),f(q['critical_even_step_um'],5),'关' if flag(q['no_absorber']) else '开',
          f'{float(q["endpoint_fund_db"]):.3e}',f'{float(q["endpoint_window_db"]):.3e}',f(q['envelope_drift_deg'],5),
          f'{float(q["normalized_l2"]):.2e}',f'{float(q["end_shell"]):.2e}' if int(q['even_count_002']) else '—') for q in records])
    if len(records)==34:
        key={z['label']:z for z in records}
        def shift(a,b):return float(key[b]['endpoint_fund_db'])/float(key[a]['endpoint_fund_db'])
        report+=[f'当纵步从 0.68182 增至 0.71429 µm 时，192² 和 224² 的基模损耗分别放大 {shift("n192_r110","n192_r105"):.1f} 和 {shift("n224_r110","n224_r105"):.1f} 倍。320² 在 0.34091 至 0.34884 µm 的变化为 {shift("n320_r220","n320_r215"):.1f} 倍。260² 跨越临界的 0.44118 至 0.45455 µm 仅为 {shift("n260_r170","n260_r165"):.2f} 倍。','',
             '出现附加相位匹配频带还需要实际频点和非零耦合才能形成明显偏差。保留吸收层时外泄场被吸收，关掉吸收层后总功率可保持不变，但基模功率仍可能偏低。数值外泄不能用作邻路串扰。原线路各自的同长直导始终单独保留。','']
def mesh_budget(report,summary):
    d=B/'cuda_grid'
    if not (d/'processed.json').exists():return
    analysis=load(d/'processed.json');pairs=readq(d/'factors.csv');support=readq(d/'support.csv')
    native=[v for v in readq(d/'native_errors.csv') if flag(v['same_nominal_grid'])]
    summary.update(mesh_budget=analysis,mesh_joint_checks=pairs,mesh_support=support,mesh_native=native)
    report+=['### 真实通道的网格与质心检查','',
         f'固定 42 个试件，其中 12 个沿用已登记任务，30 个新试件存储沿途横纵两条强度边际分布。当前已读取 {analysis["n_readings"]}/42 项。主检 Z1778 第 118 路和 O2 第 610、26 路，另检查 O1 第 26 路、Z2188 第 897 路和 O2 第 391、833 路。独立标量计算与原生结果分开。','',
         'F 和 U 采用对应原生档的标称间距与宽度。固定同一几何时，横向间距按 0.25、0.20、0.16 µm 变化，纵步按 0.5、0.375、0.25 µm 变化，半窗按 24、26、30 µm 变化。每次只改一项。F 与 U 的直接比较同时改动多个因素，单列为联合变化。各标签的准确参数见 cuda_grid/index.csv。','',
         '以随动横截面坐标中的光强一阶矩定义质心。完整截面与公共 ±16 µm 孔径结果分别保留。每个模式按原始功率及匹配直导归一功率各比较一次。0.005 dB 为损耗门槛，质心的 20、50、100 nm 与单位功率对应的 0.001151 只作敏感性刻度。汇总表取 50 nm，未将其定作器件验收标准。','']
    focus=[q for q in pairs if q['route'] in ('Z1778_118','O2_610','O2_26')]
    report+=md(['通道','前档','后档','变量','基模差 dB','导模差 dB','末面质心差 µm','三模最大功率差','直导归一后','直接截面数'],[
         (q['route'],q['coarse'],q['fine'],q['dimension'],signed(q['fund_db']),signed(q['guided_db']),
          f(q['center_um'],5),f(q['peak_modal_power_abs_delta']),f(q['peak_referenced_modal_abs_delta']),
          q['direct_centers']+'/'+q['interfaces']) for q in focus])
    if native:
        report+=['以下仅列相同标称网格的独立计算减原生结果。保留实际读出面的位置偏差。','']
        report+=md(['通道','档','原生版本','端面差 µm','基模差 dB','导模差 dB','质心差 µm','三模最大功率差','直导归一后'],[
            (q['route'],q['grid'],q['release'],signed(q['endpoint_shift_um']),signed(q['fund_db']),signed(q['guided_db']),
             f(q['center_um'],5),f(q['peak_modal_power_abs_delta']),f(q['peak_referenced_modal_abs_delta'])) for q in native])
    report+=['质心接近只表示强度的一阶矩接近。模式功率、末面相位和沿程变化需另行检查。旧任务缺失沿途强度截面时只比较实际保存的面，三模重建质心不计为全场读出。独立算法的筛查结果不能用来宣告原生网格已经收敛。','']
def phase_windows(report,summary):
    d=N/'phase'
    if not (d/'manifest.json').exists():return
    source=load(d/'manifest.json');arcs=read(d/'summary.csv');thresholds=read(d/'onset.csv')
    cases=load(D/'plan.json')['labels']
    closure=readq(d/'superposition.csv');syntheses=readq(d/'reconstructed.csv')
    summary.update(local_phase_intervals=arcs,local_phase_thresholds=thresholds,
                   measured_superposition=closure,measured_reconstruction=syntheses)
    report+=['### 固定 Y 奇模功率时的相位范围','',
        '相位指器件前 100 µm 的发射面上 Y 奇模相对于基模的相位。仅考查 X 奇模为零、Y 奇模功率占比 η 的情形。每种器件及直导均按同一个入射复向量计算。以下角度由独立谱元结果推出，原生测试仅测了个别相位。','',
        '在基模和 Y 奇模构成的输入空间，令 r = √[η/(1−η)]，则每项读出功率与 A₀₀ + 2r Re(A₀Y eⁱᵠ) + r² Aᵧᵧ 成正比。A 是对应输出投影映射的厄米二次型。比较 F 与 E 的功率比，并同时保留各自对应的直导分母与传播费。令 t = tan(φ/2)，清除分母后以实四次式求解总损耗差为 −0.005、0 和 +0.005 dB 的相位。另验 ±180° 接缝与每度取样。','',
        f'回放 {source["checked_predictions"]} 条归档预测值的最大绝对偏差为 {source["max_replay_error_db"]:.2e} dB，全部交点回代的最大残差为 {source["max_root_error_db"]:.2e} dB。下表只列两种传播法各用 24、28、32 阶共六种设置均支持 F 损耗低至少 0.005 dB 的开区间。固定相位 −90° 时另在 0 至 5% 范围求解该条件首次成立所需的 Y 奇模功率。','']
    data=[]
    for r in arcs:
        spec=cases[r['pair']]
        z=[float(q['first_eta_F_lower_by_005'])*100 for q in thresholds if q['pair']==r['pair'] and q['scope']==r['scope']]
        assert len(z)==6
        data.append((f'{spec["angle_deg"]:g}° / {spec["height_um"]:+g}',r['scope'],
            ' 至 '.join(f(t,2) for t in r['F_arcs'].split(' / ')),f(r['F_deg'],2),
            f'{min(z):.4f} 至 {max(z):.4f}',f(r['max_sampled_model_span_db'])))
    report+=md(['弯角与高度 µm','口径','η=1% 时 F 较低区间 °','角宽 °','−90° 的门槛 %','逐度最大模型极差 dB'],data)
    report+=['角宽仅表示该输入子空间在给定判据下的几何范围。不能把它解释为真实线路的相位分布、翻转概率，或已实测的连续角域。','']
    if closure:
        report+=['#### 原生复场的事后叠加检验','',
            '在同版、同一网格、同一器件输入面，用纯基模和 −90° 两列的基模及 Y 奇模实测复振幅解二元方程，求出合成 +90° 所需的两系数。保持两系数不变，将两列的出口复振幅按线性关系叠加，再与 +90° 直接测量值比较。直导只在与器件相同的监视面上比较三模。相对 L² 差以直接测量的范数为分母。','']
        report+=md(['试件','档','臂','对象','三模相对 L²','完整场相对 L²','基模差 dB','导模差 dB'],[
            (v['pair'][:4],v['grid'],v['arm'],'器件' if v['target']=='device' else '直导',
             f'{float(v["end_relative_l2"]):.3e}',f'{float(v["field_l2"]):.3e}' if v.get('field_l2') else '—',
             signed(v['fund_db']),signed(v['guided_db'])) for v in closure])
    if syntheses:
        report+=md(['试件','档','口径','实测 F−E','合成 F−E','合成减实测','直导贡献','平方根偏差','近轴偏差'],[
            (v['pair'][:4],v['grid'],v['scope'],signed(v['measured_db']),signed(v['reconstructed_db']),
             signed(v['closure_error_db']),f'{float(v["straight_contribution_db"]):+.2e}',
             signed(v['h_prior_error_db']),signed(v['s_prior_error_db'])) for v in syntheses])
        report+=['这项检验使用了同一原生传播器的两个已测输出，不能当作独立预报。残差同时包含读取精度、离散算法、源场归一和可能的传播参考变化，不能将其单独归因为器件非线性。','']
def hardware(report,summary):
    d=B/'cuda_grid'
    if not (d/'workload.json').exists():return
    tiers=read(d/'resource_tiers.csv')
    event=readq(d/'event_samples.csv')
    summary.update(gpu_resources=tiers,gpu_fft_events=event)
    report+=['### 独立 GPU 队列的实测资源和估时','',
            'cudaBPM 组每次只运行一个进程，清单请求同卡上限为两个。主调度器另按显卡和主机内存的可用量判断是否允许与其他组共用显卡。实测同卡数根据各任务启动与结束时刻交集计算。GPU 设备监测值属于整张卡，表内张量池不含驱动和其他 CUDA 运行库占用。','']
    report+=md(['组别','已读/登记','主存申请 MiB','显存申请 MiB','进程峰值 MiB','张量池峰值 MiB','实际同卡最多进程','与 FullWAVE 重合 s','未启预计小时'],[
        (v['family'],v['read']+'/'+v['processes'],v['ram_mib'],v['vram_mib'],v.get('max_rss_mib') or '—',
         v.get('max_tensor_pool_mib') or '—',v.get('max_total_gpu_process_peak') or '—',f(v.get('concurrent_fullwave_s'),1),
         f(v.get('pending_typical_h'),3)) for v in tiers])
    report+=['估时按同一 FFT 尺寸下设备事件的每步用时中位数乘以精确分段步数，再加一次进程额外开销。只计尚未启动的任务。尺寸相同的实测可能只有一个，沿程剖面存储和同卡竞争会改变用时。该表不代表预计交付时间。FFT 格点更新量也不能与时域电磁计算的单元步数等同。','']
def append(report,summary):
    for fn in (modal,history,trials,phase_windows,outputs,ruler,conditional,paired_change,gpu,drift,straight_control,mesh_budget,hardware):fn(report,summary)

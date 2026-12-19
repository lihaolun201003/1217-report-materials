"""Catalogues for P5/P6 integration. A file entry never promotes individual measurements."""
from aggregate import *
from datetime import datetime
SPATIAL=[
('phase','Z1778 O2','kbar/prefix_summary.csv kbar/prefix_stations.csv kbar/reference_decomposition.csv','209 和 421 的 FFT 低参考末弯复振幅列分解。实测前程相位、幅度分别代入并对替换顺序作对称平均。该对照为事后诊断。'),
('performance','209 421','cuda/check_209_add/input.json cuda/check_209_add/receipt.json cuda/check_421_dx/input.json cuda/check_421_dx/receipt.json cuda/checks.csv','双精度 GPU 和 CPU 后端的相同输入复场、端面与直导核对。墙钟比例只适用于该独立算法。'),
('progress','all','P5_PROGRESS.md P5_PROGRESS.json','动态结果摘要，范围和未完成项见正文'),
('history','all','migration_compatibility.csv same_grid_2020_2026.csv historical_recovery_state.csv recovery_map_930.csv reference_map.csv historical_dispatch_926.csv','历史与新版输入去重、依赖和重算状态'),
('performance','all','thread_scaling.csv quarter_validation.csv rate_by_solver.csv remaining_by_family.csv dispatcher_costs.csv','线程、资源、单任务工作量及等价性控制'),
('readout','all','native_2026.csv waiting_reference.csv postprocess_errors.csv numeric_observations.csv','包括参考和诊断。未取得参考者不能计算去嵌量'),
('spatial','all','registered_grid_789.csv registered_grid_summary.csv convergence.csv grid_science_summary.csv grid_observables.science.csv single_factor_controls.csv strict_grid_review.csv strict_grid_summary.csv strict_retests.csv','网格及控制证据。标量基模与三模分列'),
('library','all','v4_candidates.csv','只按 eligible_for_replacement 逐条判断，未通过项不替换'),
('orientation','all','axis_checks.csv axis_coverage.csv axis_summary.csv vertical_coverage.csv vertical_signed.csv','方向、镜像、半矢量与正反升降。笛卡尔与随动坐标分列'),
('focus','O2','focus_inventory.csv focus_route_evidence.csv boundary_coverage.csv boundary_measurements.csv boundary_trace_comparison.csv boundary_summary.csv','高风险部件及外边界控制，含 V450'),
('phase','O2','phase_accumulation.csv phase_interventions.csv phase_accuracy.csv phase_rotation_diagnostics.csv method_difference_decomposition.csv','209/421 直段相位、受控旋转及历史跨方法差异'),
('handoff','O2','handoff/launches.csv handoff/native_readings.csv','独立复场传入原生后弯的条件控制'),
('vector','all','vector_phase_scale.csv vector_transport.csv vector_controls.csv vector_precision.csv vector_scalar_phase.csv','FemSIM 孤立直段、六个正交化矢量解。功率分母为输入奇模，不计总路线损耗'),
('reference','all','kbar/predictions.json kbar/predictions.csv kbar/correction.json kbar/measurements.csv kbar/paired_rates.csv kbar/rotation_check.csv kbar/cross_solver.csv kbar/anchored_comparison.csv','分母干预、先验和实际响应。原生与独立求解分别核对'),
('reference_controls','all','kbar/probe/designs.json kbar/probe/observations.csv kbar/replacements.csv kbar/negative_controls.csv','原生设置是否生效的短程对照、未生效请求及替代映射。保留初次请求并逐条核对实际值'),
('spectral','all','kbar/sem_guide_benchmarks.csv kbar/sem_quality.csv kbar/sem_factorial.csv kbar/sem_readouts.csv kbar/sem_screen.csv','横向谱元稳定性及标量参考波数两因素实验，含完整对照'),
('process','all','process_coverage.csv process_board_summary.csv process_summary.csv O2_process_contrast.csv O2_process_verification.csv','局部工艺模型及板级重算，不含全通道连续累积的相位误差'),
('prediction','all','model_coverage_120.csv model_fit_coverage.csv model_splits.csv model_validation.csv','预注册留出集覆盖及模型分数')]
ROUTES=[
('gpu_concurrency','all','cuda_grid/workload.json cuda_grid/resource_tiers.csv cuda_grid/event_samples.csv cuda_grid/workload.csv','独立双精度复场 GPU 队列。列明同卡与同组上限、主机和显存双门槛、张量池、同卡工作重叠和同尺寸工作量估计。与原生 FullWAVE 分开。'),
('phase_range','E F','modal_pose/native/phase/manifest.json modal_pose/native/phase/checks.csv modal_pose/native/phase/powers.csv modal_pose/native/phase/onset.csv modal_pose/native/phase/phase_roots.csv modal_pose/native/phase/summary.csv modal_pose/native/phase/curves.csv modal_pose/native/phase/intervals.csv modal_pose/native/phase/superposition.csv modal_pose/native/phase/reconstructed.csv','两组同位姿试件六种标量传播配置的共同翻转角域、原生三种相干发射的事后叠加检验。入射面位于器件前 100 µm。相位区间是条件预测，不是发生概率。'),
('route_mesh','Z1778 Z2188 O1 O2','cuda_grid/protocol.json cuda_grid/index.csv cuda_grid/states.csv cuda_grid/processed.json cuda_grid/readings.csv cuda_grid/interfaces.csv cuda_grid/timing.csv cuda_grid/factors.csv cuda_grid/field_overlaps.csv cuda_grid/native.csv cuda_grid/native_errors.csv cuda_grid/native_fields.csv cuda_grid/support.csv','三条重点整路及四条对照路线。横向步长、纵步和窗口单变量检查，三模绝对功率、质心和匹配窗口复场独立报告。另存每条线路的质心轨迹。'),
('archived_straight','all','cuda_step/archive/proof.json cuda_step/archive/readings.csv cuda_step/archive/groups.csv cuda_step/archive/differences.csv','历史独立标量计算 1026 条原始直导对照。以端点损耗除直导总长，数值临界条件按每档网格单列。'),
('step_controls','all','cuda_step/straight/protocol.json cuda_step/straight/predictions.csv cuda_step/straight/readings.csv cuda_step/straight/bands.csv cuda_step/straight/traces.csv cuda_step/straight/budget.csv cuda_step/straight/replay.csv cuda_step/straight/timing.csv cuda_step/straight/tests.csv cuda_step/straight/processed.json','4.5 mm 直导复双精度对照，保存每一数值格点的末场、相位、功率和通带。另检验去掉吸收层后的范数，与真实材料损耗及邻路串扰分开。'),
('step_size','O1 O2 O0 Z1778','cuda_step/protocol.json cuda_step/index.csv cuda_step/controls.csv cuda_step/spectra.csv cuda_step/drift_processed.json cuda_step/contrast.csv cuda_step/pair_budget.csv cuda_step/error_budget.csv cuda_step/field_change.csv','独立 FFT 配准场与直导误差预算。第 26 路固定间距和窗口，仅改最大纵步。相位折叠条件只给出可能的数值共振区间。'),
('modal_output','E F','modal_pose/complex_outputs/arms.csv modal_pose/complex_outputs/pairs.csv modal_pose/complex_outputs/summary.csv','仅含 2026 年原生 E/F 双臂。与两种谱元模型比较功率、相对相位、读出面取整和三模态距离。任意无源读出的最大功率差为数学上界。'),
('CUDA','Z1778 O0 O1 O2 Z2177 Z2188','cuda/protocol.json cuda/index.csv cuda/qualification.json cuda/readings.csv cuda/timing.csv cuda/slopes.csv cuda/sections.csv cuda/phase_comparison.csv cuda/native_comparison.csv cuda/contrasts.csv','与原生标称网格及宽度匹配的独立标量全程传播。步长余量按几何积分，直导同长度同分段。边界和参考波数方法不同。'),
('coherent_pose','D E F','modal_pose/plan.json modal_pose/quality.csv modal_pose/mirror.csv modal_pose/extrema.csv modal_pose/decisions.csv modal_pose/summary.csv','93 组同位姿器件的三模条件极值、复振幅、镜像重排与同一输入的双模型复核。'),
('incident_history','Z1778 Z2177 Z2188 O0 O1 O2','modal_pose/history/routes.csv modal_pose/history/stations.csv modal_pose/history/nearest.csv modal_pose/history/range.csv modal_pose/history/projected.csv modal_pose/history/projected_summary.csv','已测整路弯前状态的功率、相位和归一化系数。对假设局部器件的代入不代表实际装板。'),
('native_mixture','E F','modal_pose/native/protocol.json modal_pose/native/predictions.csv modal_pose/native/native_jobs.csv modal_pose/native/model_grid.csv modal_pose/native/model_readings.csv modal_pose/native/readings.csv modal_pose/native/launch_planes.csv modal_pose/native/matches.csv modal_pose/native/grid_controls.csv modal_pose/native/error_components.csv modal_pose/grid_retry.json','同位姿原生混合入射与纯基模对照，三阶独立网格复核、相位定义、直导校正及预测偏差分解。'),
('reference_audit','Z1778 Z2177 Z2188 O0 O1 O2','reference_audit/input.json reference_audit/proof.json reference_audit/calibration.csv reference_audit/direct.csv reference_audit/sequences.csv reference_audit/predictions.csv reference_audit/observations.csv reference_audit/pairs.csv reference_audit/summary.csv reference_audit/pair_summary.csv','已冻结预测不变，恢复直导项后按同版和跨版拆分原生测量偏差，保留输入面和读出面对齐证据。'),
('progress','all','P6_PROGRESS.md P6_PROGRESS.json','连续传播、配对及控制状态'),
('poses','all','equal_pose_coverage.csv equal_pose_summary.csv native_sweep_arms.csv native_equal_pose.csv sweep_coverage_186.csv sweep_legacy_anchors.csv EF_geometry_groups.csv equal_pose_signed.csv signed_EF_mirrors.csv','同端点与切线的 E/F 对，局部可行性与板级净距分别核验'),
('sites','Z2177 Z2188','traditional_equal_pose.csv traditional_equal_pose_summary.csv installed_site_native.csv site_whole_controls.csv paired_site_histories.csv peak_native.csv','弯中升降、传统升降与同位姿全通道替换'),
('matched','Z2177 Z2188','matched_route_coverage.csv Z2177_minus_Z2188.csv','整路 M 和 F 成对观测量'),
('comparison','all','frozen_route_budgets.csv locked_predictions_52.csv comparison_coverage_52.csv matched_prediction_observations.csv prediction_errors.csv prediction_summary.csv common_lock_summary.csv common_lock_contrasts.csv budget_range_check.csv','冻结预报与实际观测，逐路并列事后预算'),
('continuous','all','continuous_observations.csv complete_route_grid_changes.csv route_migration.csv section_evolution.csv power_routes.csv power_segments.csv power_step_contrast.csv power_balance.json','连续复场读数与真实采样面功率平衡，端口和参考修正单列'),
('route118','Z1778','phase118/historical_input_states.csv phase118/beat_variation.csv phase118/phase_single_factor.csv phase118/beat_transfer_checks.csv phase118/paired_phase_transfer.csv phase118/native_mixed_tail.csv phase118/factorial_decomposition.csv phase118/factorial_attribution.csv','第 118 路长直段相位及三因素尾段诊断'),
('route610','O0 O1 O2','O0_O1_O2_610.csv direct_610.csv direct_610_attribution.csv direct_610_efficiency.csv direct_610_grid.csv direct_610_stages.csv','第 610 路同版本直导归一与分段功率，传播费按 0.05 dB/cm 只计一次'),
('receiver','O0 O1 O2','direct_610_receiver_thresholds.csv direct_610_receiver_curves.csv','第 610 路正交模的条件收集效率，真实接收器未知'),
('spectral','O0 O1 O2','route_reference_models.csv direct_610_model_sensitivity.csv','冻结原始谱元、连续传播、参考敏感性。不同方法之间不作平均'),
('terminal','all','terminal_models/plan.json terminal_models/quality.csv terminal_models/conditional.csv terminal_models/full_field_closure.csv terminal_models/historical.csv terminal_models/historical_errors.csv terminal_models/forecasts.csv terminal_models/factorial.csv terminal_models/phase_ranges_610.csv terminal_models/basis_check.csv','实测三模状态驱动谱元末段，含原生复核、控制预报、相位响应和横向基稳定性。只能解释条件传输'),
('replay','O0 O1 O2','phase610/M/protocol.json phase610/M/source.csv phase610/quality.csv phase610/measured.csv phase610/contrasts.csv','第 610 路受控换接。仅在重建误差合格时作尾段定量解释'),
('aperture','all','terminal_models/apertures/plan.json terminal_models/apertures/quality.csv terminal_models/apertures/historical.csv terminal_models/apertures/shapes.csv terminal_models/apertures/readout_checks.csv terminal_models/apertures/forecasts.csv','统一接收窗和输出面后复核原始功率比。整窗、梯形、矩形及两类高阶求积并列，另列复场形状及剩余相位差。'),
('width','O0 O2','width610/native_610.csv width610/contrast_610.csv','第 610 路等芯宽参考独立比较'),
('conditional','O0 O1 O2','reference_audit/conditions/status.json reference_audit/conditions/replay.json reference_audit/conditions/algorithm_tests.json reference_audit/conditions/empirical.csv reference_audit/conditions/per_route.csv.gz reference_audit/conditions/summary.csv reference_audit/conditions/contrasts.csv reference_audit/conditions/candidates.csv','仅同档、同序列、同几何、读出通过的 2026 原生记录可固定为观测，其余保留连续模型。条件压力范围不代表网格收敛或置信限。'),
('common_routes','O1 O2','contrast_O1_O2/protocol.json contrast_O1_O2/mapping.csv contrast_O1_O2/plan.csv contrast_O1_O2/dispatch.csv contrast_O1_O2/tasks.csv contrast_O1_O2/states.csv contrast_O1_O2/segments.csv contrast_O1_O2/changes.csv contrast_O1_O2/archive_check.json contrast_O1_O2/archive_identity.csv contrast_O1_O2/legacy_arms.csv contrast_O1_O2/measured_arms.csv contrast_O1_O2/pairs.csv contrast_O1_O2/summary.csv contrast_O1_O2/comparison.csv contrast_O1_O2/processed.json','O2 减 O1 的 1024 路孤立连续损耗均值差。1012 项相同，仅需配对其余 12 路。均值差与逐路极值分开，局部相加、谱元、原生及独立 CUDA 分开。'),
('CUDA_pair','O1 O2','cuda_pack/protocol.json cuda_pack/index.csv cuda_pack/groups.csv cuda_pack/release.json cuda_pack/timing.csv cuda_pack/arms.csv cuda_pack/readings.csv cuda_pack/sections.csv cuda_pack/slopes.csv cuda_pack/native_comparison.csv','一个进程两条线路，各自从基模和独立同长直导起步。显存只列张量池，进程总时间和推进时间分别记录。'),
('sample','O2','O2_selection.csv O2_route_inventory.csv O2_native_coverage.csv O2_measured_routes.csv O2_sample_reception.csv O2_strata_audit.csv O2_readout_mask.csv O2_sample_gate.json','1024 路号的真实样本、等价输入、待测和准入状态'),
('extension','O2','resume_O2/protocol.json resume_O2/dispatch.csv resume_O2/routes.csv resume_O2/tasks.csv resume_O2/progress.csv O2_release_status.json O2_release_history.jsonl','1024 条几何映射至 973 份独立 M 档输入，核对发射场、命令、直导、序列与输入文件。614 和 643 属额外峰值对照，独立于冻结样本。')]
FIG={
'Fig_P6_incident_phase':('fig_efmix.py','局部试件在混入 1% Y 奇模时的相位响应','曲线分别为 28 阶标量平方根和近轴传播法。灰带为两种方法在 24、28、32 阶的极差。绿底为六组均给出 F 低于 E 超过 0.005 dB 的输入相位。菱形和水平点线为原生 M 档混合发射和纯基模对照。仅在输入面定义相位。'),
'Fig_P6_reference_step':('fig_drift_v2.py','独立分裂步直导的纵步敏感性与频谱','4.5 mm 居中直导。虚线为自由传播相位差一周的位置。频谱为末场投去初始基模后的归一化傅里叶功率。'),
'Fig_P5_phase_correction':('fig_prefix.py','同为 F 档时末弯相位与参考波数的关系','曲线来自独立 FFT 低参考下旋转 Y 奇模。点为原生录得的损耗与相对相位变化。下排表示仅换相位及同时替换幅度后的残差，阴影为 ±0.005 dB。'),
'Fig_P6_modal_pose':('fig_pose.py','同位姿 E/F 与传统升降的入射相位敏感性','a、b 为两种独立标量传播法在同一复振幅下均可翻转的结构数。c、d 为纯 Y 奇模混入，底色为平方根传播模型的基模总损耗差，线为 −0.005 dB，圆圈标示原生试验输入。'),
'Fig_P5_boundary_response':('fig_native.py','V450 的边界响应','随动标架下原生 M 档，同一内窗与 PML 厚度影响'),
'Fig_P5_grid_convergence':('fig_native.py','空间弯网格变化','版本合并的截面功率观测量，截点以原始记录为准'),
'Fig_P5_phase_memory':('phase_figures.py','第 209 与 421 路相位记忆','直段相位推进与只旋转一个奇模的受控复场响应'),
'Fig_P5_process_sensitivity':('fig_research.py','O2 相对 O0 的工艺敏感性','标称加局部 M 档增量，不代表工艺实测'),
'Fig_P5_vector_beat':('fig_propagation.py','孤立直段的矢量奇模传播','同轴相位与两种偏振间的转移。转移分母为纯奇模输入'),
'Fig_P5_kbar':('fig_kbar.py','固定参考波数的两因素核对','独立 FFT 与谱元分开，区分直段和弯段贡献'),
'Fig_P6_118_history':('fig_route.py','第 118 路长直段的模式历史','原 2020.03 监视器的 M/U 实测相位'),
'Fig_P6_610_continuous':('fig_research.py','第 610 路原生连续损耗','2026 M 档，同一长度参考及传播费'),
'Fig_P6_610_receiver':('fig_propagation.py','第 610 路各段与接收器响应','监视器直接测量与条件收集比例分别绘制'),
'Fig_P6_610_models':('fig_kbar.py','第 610 路跨模型变化','标量法的条件对照，不能作全板外推'),
'Fig_P6_terminal_fields':('fig_suffix_v2.py','末段三模相干传输与相位响应','独立预报和原生同面观测。610 细线为各路独立相位变化，粗线为相同变化，符号为实测。'),
'Fig_P6_aperture':('fig_aperture.py','末段对照的同孔径复场核验','421 的原生、谱元和残差复场幅值以原生峰值归一。相位只作单一全局对齐。右下角列出同孔径与原始整窗偏差。'),
'Fig_P6_EF_early':('fig_research.py','同位姿早期 E/F 对照','保留未通过两臂局部几何条件的早期样本'),
'Fig_P6_EF_population':('fig_research.py','同位姿 E/F 累计观测','测量样本分布，非随机总体，几何可行性另标'),
'Fig_P6_frozen_predictors':('fig_research.py','预报与观测的独立对照','两种模型都已冻结后才取得的相同观测子集'),
'Fig_P6_power_balance':('fig_power.py','整路模态功率再分配','原生端点的功率变化，窗内与三模内能量分别计量')}
def unit(g):
    if g=='performance':return 's,steps,threads,MiB'
    if g in ('history','progress','sample'):return 'records,counts,status'
    return 'dB,linear power,um,mm,deg as specified in headers'
def build(root,descriptors,file):
    rows=[];data=[]
    for group,board,files,scope in descriptors:
        for name in files.split():
            p=root/name
            if not p.is_file():continue
            note='单项状态见表内。未测量处保留空值。'
            if name=='v4_candidates.csv':note='按观测量的单项准入列筛选。'
            rows.append(dict(section='P5' if root==P else 'P6',kind=group,board=board,path=p.relative_to(R).as_posix(),
              sha256=sha(p),units=unit(group),scope=scope,tier='per_record',status='PARTIALLY_VALIDATED',
              absolute_valid=False,notes=note))
    out=root/'figures'
    for pdf in sorted(out.glob('*.pdf')):
        name=pdf.stem
        if name not in FIG:continue
        script,title,scope=FIG[name]
        csvs=[v for v in sorted(out.glob(name+'*.csv'))]
        if name=='Fig_P5_phase_memory':csvs=[P/'phase_interventions.csv',P/'phase_accuracy.csv',out/'P5a_drift.csv',out/'P5b_odd.csv']
        assert csvs and all(v.is_file() for v in csvs)
        src=' | '.join(v.relative_to(R).as_posix() for v in csvs)
        for p in (pdf,out/(name+'.svg'),out/(name+'.png')):
            assert p.is_file()
            data.append(dict(key=name,script=(P/script).relative_to(R).as_posix(),subject=title,scope=scope,
               source=src,file=p.relative_to(R).as_posix(),sha256=sha(p),at=datetime.fromtimestamp(p.stat().st_mtime).astimezone().isoformat(timespec='seconds')))
    assert len({r['path'] for r in rows})==len(rows)
    table(root/file,rows)
    if data:table(out/'figure_catalog.csv',data)
def update():
    build(P,SPATIAL,'spatial_catalog.csv');build(B,ROUTES,'route_catalog.csv')
if __name__=='__main__':update()

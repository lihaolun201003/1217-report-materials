"""Preserve every failed attempt in the live export and distinguish reruns from alternative controls."""
from pathlib import Path
import re
def enrich(rows,R):
 states={q['id']:q for q in rows}
 fixes={
 'hook_sheetcheck_1797681275':('单一纵向波数校正误读外部混合场空列','单模表只处理名义解析基模，外部场交给六模算子，保持空项','post_sheet_singlefix'),
 'hook_sheetcheck_1797681179':('单一纵向波数校正误读外部混合场空列','单模表只处理名义解析基模，外部场交给六模算子，保持空项','post_sheet_singlefix'),
 'pw_v2_inject5_largedt_120_n0_p1_gpu_f1':('0.12 μm 网格设置每周期 18 步，超过原生稳定上限','保留原失败。另按每周期 19 步预登记并核验，时间步低于上限','pw_v2_inject15_largedt_safe_120_n0_p1_gpu_f1'),
 'hook_beam_1797680591':('材料目录版本条目缺少元组分隔符，已保存的测量不受影响','修复目录并复核直导标识后重新汇总','hook_beam_1797680716'),
 'bfit_efm_refine_24':('局部变量 V 与档案根路径冲突，求解前停止','投影变量改为 Pmodal，原始哈希与复算输入在 07/modal_pose/grid_retry.json','bfit_efm_refine_v2_24'),
 'bfit_efm_refine_32':('局部变量 V 与档案根路径冲突，求解前停止','投影变量改为 Pmodal，原始哈希与复算输入在 07/modal_pose/grid_retry.json','bfit_efm_refine_v2_32'),
 'hook_beam_1797679816':('增量汇总的镜像配对未充分区分长坡比，唯一配对断言停止','补入 F_ratio 分组，缺臂项等齐再读。保留唯一配对断言与已完成项','hook_beam_1797679933'),
 'pn_120_1_0':('调度器首轮热重载时丢失进程终止码，保留旧输出','同输入复算','pn_120_1_0_r2'),
 'fem_pair27':('原并行配置耗时超过 4000 s，线程上限与进程配置冲突风险','旧工程在独立 HOME 线程配置复算','fem_p27_home'),
 'bfit_draw_terminal32':('vlines 绘图区参数名称不符','保留同一数据哈希，以正确参数另出图件','bfit_draw_terminal32_v2'),
 'cuop_same_Z2177_C_active':('CUDA 完成 76601 步后，校验器打开了只含采样序列的轻量归档','保留完整首轮尝试并按独立 raw_hash 访问 CPU 末态原场，签发单独校验回执','post_cuop_verified'),
 'board_loss_v3':('V450 在五路中出现九次，错误地要求每路只有一次','按路号去重，另核对正负次数','board_loss_v3b'),
 'board_overlay_01':('V450 读入的方向筛选项数不符合预期','按两种损耗口径键控并复核方向','board_overlay_02'),
 'sem_cmt_1':('镜像轴处对理论零项使用固定极小绝对公差','按耦合矩阵尺度验证对称余量，保留真实信号阈值','sem_cmt_2'),
 'board_spatial_fig_v1':('子图轴对象索引错误','修订绘图','board_spatial_fig_v2'),
 'board_vector_01':('向量处理语法错误','更正语法重算','board_vector_02'),
 'board_ctrl530_C_setup':('缺少 replace_ready 函数','补全输入准备函数重建','board_ctrl530_C_setup'),
 'board_projection530_C':('复数白化单位性检查少了共轭','用 UUᴴ 检查','board_projection530_C'),
 'post_quarter_prepare':('把不存在的 X 方向源当作四分之一域尺寸约束','使用实际源与最远 P3 探测面边界','post_quarter_prepare'),
 'post_occupancy1':('时间分摊校验把并发倒数积分与总占用时长混淆','以进程时间区间并集复核','post_occupancy1'),
 'bfit_vector_beat':('精确简并基模在有限窗不满足未经变换的标准正交假设','通量矩阵白化和子空间配准','bfit_vector_beat_v2'),
 'hook_angle_1797675063':('BeamPROP 七监视器文件的五行文本表头误作数值','强制核对头部各通道类型和路径再读取','hook_angle_1797675063')}
 for k in ['fem_single4_2','fem_single4_2_more','fem_single4_cut3']:
  fixes[k]=('4 μm 单芯在 ±32 μm 窗六模迭代达限，原精确配置未解','独立模数和相邻窗口控制，不能替代该失败解','fem_single4_cut0|fem_single4_cut1|fem_single4_cut2')
 out=[]
 for t in rows:
  if t['process']!='FAILED':continue
  k=t['id'];p=R/t['evidence'];s=k.split('__failed_')[0];line=''
  for name in ('console.log','log.txt'):
   q=p/name
   if q.is_file():
    with q.open('rb')as f:f.seek(max(0,q.stat().st_size-5200));buf=f.read().decode('utf8','replace')
    values=[x.strip()for x in buf.splitlines() if x.strip()]
    if values:line=values[-1][-230:];break
  if s in ('hook_parallel_1797676279','hook_parallel_1797676611'):fixes[s]=('SQLite LIKE 的下划线匹配了 cplf 电磁场，BeamPROP 读数器误索取 out.fld','限定 cp_run_ 和 cp_index_，全量重读并核对 57 份哈希','hook_parallel_1797676947')
  if s=='pnx_odd':fixes[s]=('FullWAVE 3D WGMODE 是解析圆纤模式。7 μm 对应 V=2.34673，低于 LP11 截止值，日志报 mode does not exist','方芯实际奇模改用六分量 FILE，保持几何不变并另改解析源直径作阳性对照','pnx_vector2_g120|pnx_vector3_g120|pnx_vector4_g120|pnx_vector5_g120|pnx_fiberLP_x_800|pnx_fiberLP_y_800|pnx_fiberLP_x_725')
  if s=='skew_pilot':fixes[s]=('200 μm 远距基模的周期副本相对残差达到 1.39e-7','按三维欧氏距离控制副本间隔并保留 53 个衰减长度，原门限复核','skew_pilot')
  if s.startswith('pw_normal_'):fixes[s]=('launch_power_unit 只接受全局声明，局部块解析失败','将单位键移至全局，重建 3 个周期边界参考',s.replace('pw_','pw_v2_'))
  if s in fixes:cause,action,ids=fixes[s]
  else:
   ids=s if s!=k and s in states else k.split('__lost_')[0]if '__lost_' in k else ''
   cause=t.get('exit_diagnostic') or line or '待结合输出检查'
   action='已保留原尝试并另发重试' if ids else '需诊断'
  rr=[states.get(x,{})for x in ids.split('|') if x]
  done=bool(rr)and all(r.get('process')=='COMPLETED'for r in rr)
  same=bool(done and t.get('input_sha256') and all(r.get('input_sha256')==t['input_sha256']for r in rr))
  out.append(dict(t,diagnosis=cause,action=action,followup_ids=ids,followup_state='|'.join(r.get('process','unregistered')for r in rr),followup_output_present=done,
     same_deck_sha256=same if t.get('input_sha256')and done else '',terminal_log_line=line,original_success=False))
 return out



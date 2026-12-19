"""Generate the linked result tables from the fresh local ledger. Keep observed and admitted columns disjoint."""
from pathlib import Path
import sys,datetime,collections,statistics as st
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
d={i:next(p for p in R.glob(f'{i:02d}_*') if p.is_dir()) for i in range(18)}
def fmt(z,n=3,sgn=False):
 if z is None or z=='':return '—'
 q=float(z)
 if not math.isfinite(q):return '—'
 return format(q,('+'if sgn else '')+'.'+str(n)+'f')
def md(cols,rows):
 v=[list(cols),['---']*len(cols)]+[list(r)for r in rows]
 assert all(len(row)==len(cols)for row in v)
 return '\n'.join('| '+' | '.join(str(x).replace('|','∣').replace('\n',' ')for x in row)+' |' for row in v)
def optional(file):return read(file) if file.is_file()else []
def literal(s,loc):
 assert (R/loc).is_file(),loc
 return f'[{s}]({loc})'
def at(i,f,label):return literal(label,d[i].name+'/'+f)
def contrast(r0,r1,k):return float(r1[k])-float(r0[k])
def main():
 paused=(A/'PAUSE').is_file()
 held='PAUSED' if paused else 'RUNNING'
 activity='已暂停' if paused else '运行中'
 now=datetime.datetime.now().astimezone().isoformat(timespec='seconds')
 e=read(R/'EXPERIMENT_STATUS.csv');l=[row for row in e if row['solver'] in ('FullWAVE','BeamPROP','FemSIM','FullWAVE MPI')];fail=read(R/'FAILED_CASES.csv')
 all0=collections.Counter(q['process']for q in e)
 n0=collections.Counter(q['status']for q in l)
 if paused:now=datetime.datetime.fromtimestamp(load(R/'16_RAW_EVIDENCE/user_pause/held.json')['finished']).astimezone().isoformat(timespec='seconds')
 complete=[q for q in l if q['process']=='COMPLETED']
 counts=collections.Counter(q['solver']for q in complete)
 assert sum(counts.values())==len(complete)
 runs=sum(r['compute']=='GPU confirmed'for r in complete)
 audits=load(d[0]/'CURRENT_947.json')
 effort=load(A/'eta.json');w=effort['queues']
 b=read(R/'BOARD_COMPARISON.csv');bm={r['board']:r for r in b}
 pq=read(d[11]/'jobs/sem_press_compare/SEM_PRESSURE.csv');pm={r['board']:r for r in pq}
 assert len(b)==len(pq)==11 and set(pm)==set(bm)
 coverage=read(R/'CROSSTALK_COVERAGE.csv')
 csum=lambda x:sum(int(t[x])for t in coverage)
 assert csum('ordered_off_diagonal')==11*1024*1023
 p5=load(d[6]/'P5_PROGRESS.json');p6=load(d[7]/'P6_PROGRESS.json')
 p8=load(d[9]/'SUMMARY.json')
 dbp=d[10]/'RSoft_7um_1310nm_OpticalDB_v4.0'
 release=load(dbp/'release.json')
 openp=read(d[5]/'open_pair_results.csv');hist=read(d[5]/'branch_2020_all.csv')
 assert len(openp)==10
 fxt=read(d[4]/'fdtd_pairs.csv')
 sc=read(d[2]/'calibration_gates.csv')
 a3=read(d[3]/'directional_gates.csv')
 gscore=read(d[1]/'speedup.csv')
 registered=read(d[4]/'sem_scan/thresholds.csv')
 metrics=[dict(solver=sl,completed=counts[sl],**{q:sum(v['solver']==sl and v['status']==q for v in l) for q in [held,'NOT_STARTED','CONVERGED','PARTIALLY_VALIDATED','UNRESOLVED','UNCONVERGED','FAILED','BLOCKED']})for sl in ['FullWAVE','BeamPROP','FemSIM']]
 table(d[14]/'native_by_solver.csv',metrics)
 summary=md(['求解器','完成',activity,'未启动','收敛','部分验证','未分辨','未收敛','失败','受阻/替代'],[r.values()for r in metrics])
 status=(f"本机快照 {now}。登记 {len(e):,} 个过程，完成 {all0['COMPLETED']:,} 个，{activity} {all0[held]} 个，未启动 {all0['NOT_STARTED']:,} 个，失败 {all0['FAILED']} 个，受阻或已替代 {all0['BLOCKED']} 个。"
 f"其中原生程序完成 {len(complete):,} 次，含基准、折射率导出、直导、空白、设备和重复对照。{runs:,} 次有 GPU 设备日志。原生记录中 {n0['CONVERGED']} 项仅在限定观测量上通过收敛，{n0['PARTIALLY_VALIDATED']} 项为部分验证。")
 timing=(f"在本次负载下，当前启用队列的剩余时间中位估计为 GPU {fmt(w['gpu']['median'],1)} 小时、CPU {fmt(w['cpu']['median'],1)} 小时、独立数值 {fmt(w['num']['median'],1)} 小时。三者并行，不能相加。GPU 约有 {w['gpu'].get('extrapolated','—')} 个待算任务需要跨尺度估计。尚未释放的 1024 路扩展、后续加密以及失败重算不在此估计中。")
 if paused:timing="暂停期间没有正在执行的任务。已挂起作业的计时截止到各自的暂停时刻，恢复前不预计完成时间。原始场、求解器日志与进程状态保留在本机。"
 ot=['# 研究结果表与验收范围',status,summary,'完成数是进程状态。科学列取已读回项目，尚待配对或分析的完成项只计入完成。一次求解可提供多个观测量，直导的收敛不能传递给交叉结构。',timing,
 '## 1　历史恢复',
 f"原冻结计划的 {audits['all']} 条未开跑记录已关联到 {audits['unique_ids']} 个执行标识。下表分开统计历史键和本轮实际任务，同一执行结果复用时不会增加原生完成数。",
 md(['口径','未启动',activity,'完成','历史别名复用','失败'],[[caption]+[a.get(k,0)for k in ['NOT_STARTED',held,'COMPLETED','REUSED_HISTORICAL','FAILED']]for caption,a in [('历史键',audits['state_by_key']),('执行标识',audits['states_by_job'])]]),
 at(0,'current_mapping_947.csv','947 项映射')+' · '+at(0,'inflight_15_reconciled.csv','冻结时在途核对')+' · '+literal('失败及后继任务','FAILED_CASES.csv'),
 '## 2　同一物理输入的 FullWAVE 吞吐',
 '下表使用共址直导端面和同一物理输入的受控波次。GPU 并发大于一时，最后两列描述整波吞吐。其他 CPU 和独立任务在后台同时运行。']
 accepted=[r for r in gscore if r['test']=='controlled' and 'aligned_' in r['cpu'] and float(r.get('cpu_pass_h') or 0)>0 and float(r.get('gpu_pass_h') or 0)>0]
 ot+=[md(['h (μm)','CPU 线程×进程','GPU 进程','CPU 整波 s','GPU 整波中位 s','GPU 初筛通过/小时','吞吐比'],[[r['grid'],r['threads']+'×'+r['cpu_width'],r['gpu_width'],fmt(r['cpu_wall'],1),fmt(r['gpu_wall'],1),fmt(r['gpu_pass_h'],2),fmt(r['ratio'],2)]for r in accepted]),at(1,'speedup.csv','原始分组及全部对照')+' · '+literal('时序资源数据','RESOURCE_USAGE.csv'),
 '## 3　直波导与绝对归一化','本表的收敛只针对本行量。判据为最大绝对值、取值范围或指定比值。六面闭合与幅度单位换算是无量纲量，损耗与功率比偏差用 dB。',
 md(['测试组','观测量','判据','已测/计划','偏差','限值','结果'],[[r['group'],r['metric'],r['criterion'],r['n']+'/'+r['expected'],f"{float(r['value']):.6g}" if r['value']else '—',r['threshold'],r['status']]for r in sc if r['group'] in ('7um_relative_lossless','7um_absolute_reference','7um_reverse_power_screen','V2_vs_W_p2','V2_vs_W_p0.5','DFT_vs_half_native','unit_power_modes')]),
 at(2,'calibration_gates.csv','完整功率筛查')+' · '+at(2,'power_calibration.csv','各原生输入的标定证据'),
 '## 4　四端口的原始读数和相邻网格',
 '下表取 P1 激励、三面中的中心面、全导模口径。P2 为与匹配直导比较的附加损耗，P3、P4 为各自接收导模功率与实测入射导模功率之比。全部数值单位为 dB。余量和网格差取三个面中最不利值。未过线项仍列出原始读数，不能当绝对串扰。']
 angle_rows=[]
 for r in sorted(a3,key=lambda z:(float(z['angle']),z['series'],-float(z['h']),z['port'])):
  if r['series']not in ('far','lin','outer','quarter','mini','long')or r['source']!='P1' or r['mode']!='all' or r['role']=='return':continue
  angle_rows.append([r['series'],fmt(r['angle'],1),r['h'],r['port'],fmt(r['center_db'],5),fmt(r['plane_span_db'],4),fmt(r['margin_min_db'],2),fmt(r['coarser_delta_max_db'],4),r['status']])
 ot+=[md(['试件','角度 °','h (μm)','端口','中心读数','三面极差','最低余量','相邻最大差','当前状态'],angle_rows),
 at(3,'directional_gates.csv','方向及模态逐项检查')+' · '+at(3,'S_reciprocity.csv','实激励复振幅互易对照')+' · '+at(3,'balances.csv','功率余项'),
 '## 5　真几何分离试验',
 '分离出口是在局部结构定义的终点。功率比分母为原局部传播所用输入，未另计标称传播项。5.75 mm 后的背景和出口末 50 μm 背景分别计算。',
 md(['板','方向','网格','2020.03 BP 出口','独立开边界出口','BP−独立','5.75 mm 余量','出口余量'],[[r['board'],r['source']+'→'+r['victim'],r['tier'],fmt(a.get('end_db')),fmt(r['output_db']),fmt(float(a['end_db'])-float(r['output_db']))if a.get('end_db')else '—',fmt(r['sample_575_margin_db']),fmt(r['last_50um_margin_db'])]for r in openp for a in [next((a for a in hist if a['board']==r['board']and a['tier']==r['tier']),{})]]),
 at(5,'branch_2020_all.csv','历史原生读回')+' · '+at(5,'open_pair_results.csv','开边界配对')+' · '+at(5,'branch_method_delta.csv','同入口复场的边界干预'),
 '## 6　间距情景与短段全矢量读数',
 '下表为零失配的标量弱耦合情景。奇模功率占比固定为 1%，扫过相对方位，取至给定最大平行长度的包络。单位为 μm。小于 50 μm 的数值只用于机理对照，不能更改设计规则。']
 scenarios=[]
 for length in [.1,.25,.5,1,2,5,10,20,30,50,75,100]:
  a={int(float(r['target_dB'])):r for r in registered if float(r['max_length_mm'])==length and abs(float(r['odd_fraction'])-.01)<1e-9}
  if len(a)>=4:scenarios.append([length]+[fmt(a[t]['spacing_model_um'],2)for t in [-30,-40,-50,-60]]+[fmt(a[-40]['scenario_50um_db'],2)])
 ot+=[md(['最长共行 mm','−30 dB','−40 dB','−50 dB','−60 dB','50 μm 时 dB'],scenarios),
 md(['短段 d (μm)','输入','h (μm)','距发射面 μm','双芯 dB','空白 dB','余量 dB','状态'],[[r['d_um'],r['mode'],r['h'],r['from_launch'],fmt(r['all_raw_dB']),fmt(r['all_blank_dB']),fmt(r['all_margin_dB']),r['status']] for r in fxt if r['tag']=='base'and float(r['z_um'])==18]),
 at(4,'sem_scan/thresholds.csv','全部模态与长度情景')+' · '+at(4,'fdtd_pairs.csv','FullWAVE 短段联合投影')+' · '+at(4,'cross_model.csv','长距离跨方法对照'),
 '## 7　弯曲、升降和连续传播',
 md(['档位','计划','含追加的既有样本','新配对','当前可对照','仍缺'],[[r[k] for k in ['tier','planned','original','new_paired','retained','remaining']]for r in p5['registered']]),
 f"方向及偏振 {p5['axes_observed']}/132，反向升降 {p5['vertical_observed']}/30，模型对照 {p5['score_cells']}/120，局部工艺整板情景 {p5['scenarios_recomputed']}/200。整路 Z2177 与 Z2188 的 M 档 {p6['matched_M']}/11，F 档 {p6['matched_F']}/5。",
 md(['E/F 同位姿档位','损耗口径','已读臂','已有整对','计划','两臂几何可行'],[[v.get(k,'—')for k in ['tier','scope','n_arms','pairs_complete','pairs_planned','n_local_dual_ok']]for v in p6['equal_pose']]),
 '第 610 路的附加损耗对同版直导归一。传播按各版实际路径长另计，每毫米 0.005 dB。三模是标量模式组，不能替代六个全矢量模态。',
 md(['板','档','长度 mm','传播 dB','基模附加 dB','基模总 dB','三模总 dB','出口奇模/输入 %'],[[r['board'],r['tier'],fmt(r['length_mm'],4),fmt(r['propagation_db'],6),fmt(r['excess_db'],6),fmt(r['total_db'],6),fmt(r['guided_total_db'],6),fmt(float(r['end_odd'])*100,4)]for r in read(d[7]/'direct_610.csv')]),
 at(6,'P5_PROGRESS.md','空间弯与升降')+' · '+at(7,'P6_PROGRESS.md','整路与 E/F')+' · '+at(7,'direct_610_attribution.csv','610 路分解'),
 '## 8　11 块板的损耗预算和固定 1% 奇模压力',
 '损耗为同口径 v3 工程预算。压力采用固定 1% 高阶份额的 SEM 情景，按线性功率非相干求和后再转 dB。交叉对等未覆盖项保持缺失。最大单对和最大累计接收端可以出现在不同位置。所有列均不代表整板实测串扰。']
 btab=[]
 for r in b:
  a=pm[r['board']]
  btab.append([r['board'],r['same_plane_crossings'],r['lifts'],fmt(r['v3_fund_mean_db'],5),fmt(r['v3_fund_max_db'],5),a['sem_source']+'→'+a['sem_receiver'],fmt(a['sem_pair_max_db']),a['sem_peak_rx'],*[fmt(a['sem_inbound_'+x+'_db'])for x in ['max','mean','p95','p99']]])
 ot+=[md(['板','同层交叉','升降','损耗均值','最坏损耗','最高单对','单对压力','峰值接收端','累计峰值','均值','P95','P99'],btab),
 literal('整板损耗数据','BOARD_COMPARISON.csv')+' · '+literal('覆盖和矩阵定位','CROSSTALK_COVERAGE.csv')+' · '+at(11,'jobs/sem_press_compare/SEM_PRESSURE.csv','固定 1% SEM 压力')+' · '+at(11,'BOARD_REPORT.md','详细边界及相位研究')]
 atomic(R/'FINAL_RESULTS_TABLE.md',lambda f:f.write_text('\n\n'.join(ot)+'\n',encoding='utf8'))
 summary0=dict(at=now,status=status,timing=timing,counts=dict(counts),active=len(e),native=len(complete),unresolved=n0['UNRESOLVED'],verified=n0['CONVERGED'],db_tables=release['n_tables'],db_rows=release['n_rows'],coverage=csum('ordered_off_diagonal'),near=csum('geometric_near'),partial=csum('partial_co_theory'),absolute=csum('native_absolute_valid'),board_full=csum('full_board_valid') if all(r['full_board_valid'].isdigit()for r in coverage)else sum(r['full_board_valid']=='True'for r in coverage),recovery=audits['states_by_job'],p5=p5['native_reduced'],ef=p6['equal_pose'][0],p8=p8,failures=len(fail),paired=len(a3),p7=load(d[8]/'roles_checks.json'))
 save(d[15]/'status_snapshot.json',summary0)
 print('summary',len(ot),'sections, native',len(complete),len(a3),'angular rows')
 if (d[15]/'report_text.py').exists():
  sys.path.insert(0,str(d[15]));from report_text import deliver;deliver(summary0)
if __name__=='__main__':main()


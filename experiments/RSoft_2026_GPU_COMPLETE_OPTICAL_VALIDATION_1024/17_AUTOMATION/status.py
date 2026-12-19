"""Metrics from the durable scheduler and per-domain science records. No simulation is launched here."""
from pathlib import Path
import csv,statistics as st,math,json,datetime,time,sqlite3,os,sys,re,collections
A=Path(__file__).resolve().parent;R=A.parent
def when(x):
 if not x:return ''
 return datetime.datetime.fromtimestamp(x).astimezone().isoformat(timespec='seconds')
def table(p,rows,cols=None):
 p=R/p;tmp=p.with_suffix('.csv.tmp')
 with tmp.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=cols or list(rows[0]),extrasaction='ignore')
  w.writeheader();w.writerows(rows)
 tmp.replace(p)
def fmt(x):return f'{x:.2f}'
def status():
 paused_at={}
 now=time.time()
 if (A/'PAUSE').exists() and (R/'16_RAW_EVIDENCE/user_pause/held.json').exists():
  hold=json.loads((R/'16_RAW_EVIDENCE/user_pause/held.json').read_text(encoding='utf-8-sig'))
  paused_at={i['id']:i['time'] for i in hold['jobs']}
  now=hold['finished']
 db=sqlite3.connect(A/'jobs.sqlite',timeout=3)
 rows=[];stats=collections.Counter(); jobs=collections.defaultdict(list);science={}
 for file in sorted(R.glob('*/*.science.csv')):
  with file.open(encoding='utf-8-sig') as f:
   for x in csv.DictReader(f):
    if x.get('id'):science[x['id']]=x
 for k,state,s,pid,t,end,rc,det,lane,prio in db.execute('select id,state,spec,pid,start,end,rc,details,lane,priority from jobs order by priority,rowid'):
  spec=json.loads(s)
  j=json.loads(det or '{}'); d=R/spec['cwd']; cmd=spec['cmd']; typ=Path(cmd[0]).stem.lower()
  sol={'fullwave':'FullWAVE','femsim':'FemSIM','bsimw32':'BeamPROP','fwmpirun':'FullWAVE MPI'}.get(typ,'Independent' if lane!='post' else 'Post')
  wall=round((end or paused_at.get(k,now))-t-j.get("paused_seconds",0),2) if t else None
  version='';native=sol not in ['Independent','Post'];init='';gpu='';err=''
  if native and t:
   for log in [d/'log.txt',d/'out_log.txt']:
    if not log.is_file():continue
    with log.open(errors='replace') as lf:text=lf.read(20480)
    mm=re.search(r'Version:\s*([^\n]+)',text); version=mm[1] if mm else ''
    gpu='GPU confirmed' if 'Using GPU Enabled Code' in text and 'GPU Device=0' in text else ('CPU log' if 'SimTool' in text else '')
    mm=re.search(r'GPU Initialization Time.*WALL = ([.\d]+)',text);init=round(60*float(mm[1]),4) if mm else ''
    err=' | '.join(l.strip() for l in text.splitlines() if 'error:' in l.lower())[:512];break
  phase=d.relative_to(R).parts[0]
  decision=science.get(k,{});v=decision.get('status',state) if state=='COMPLETED' else state
  info=dict(id=k,section=phase,queue=lane,solver=sol,process=state,status=v,priority=prio,started=when(t),ended=when(end),wall_s=wall,return_code=rc,pid=pid,version=version,compute=gpu,gpu_init_s=init,precision_requested=spec.get('precision_requested','default' if native else ''),cpu_s=j.get('cpu_seconds',''),peak_mib=j.get('max_rss_mib',''),input_sha256=j.get('inputs',{}).get('design.ind',''),tmn_sha256=j.get('outputs',{}).get('out.tmn',''),mon_sha256=j.get('outputs',{}).get('out.mon',''),exit_diagnostic=j.get('exception',err or ('missing '+str(j['missing']) if j.get('missing') else '')),evidence=spec['cwd'],science_evidence=decision.get('evidence',''),notes=decision.get('reason',''),retry_for=spec.get('retry_for',''),dependencies='|'.join(spec.get('deps',[])))
  rows.append(info);jobs[lane].append(info);stats[v]+=1
 db.close()
 if not rows:return
 col=list(rows[0]);run=[r for r in rows if r['process']=='RUNNING'];left=[r for r in rows if r['process']!='COMPLETED']
 native=[r for r in rows if r['solver'] in ('FullWAVE','FemSIM','BeamPROP','FullWAVE MPI') and r['started']]
 table('EXPERIMENT_STATUS.csv',rows,col);failures=__import__('runpy').run_path(str(A/'remediation.py'))['enrich'](rows,R)
 table('FAILED_CASES.csv',failures,list(failures[0]) if failures else col)
 table('NATIVE_SIMULATION_LEDGER.csv',native,col);table('REMAINING_TASKS.csv',[r for r in rows if r['process']!='COMPLETED' or r['status'] in ('UNRESOLVED','UNCONVERGED','BLOCKED')],col)
 with (R/'RESOURCE_USAGE.csv').open() as f:tail=collections.deque(csv.DictReader(f),maxlen=185)
 h=[r for r in tail if now-float(r['epoch'])<901 and r.get('gpu_pct')];n=len(h)
 def metric(field):
  a=[float(r[field]) for r in h if str(r[field]).replace('.','').isdigit()]
  if field=='watts':a=[v for v in a if 0<=v<=140]
  if not a:return '缺样'
  return f'{st.mean(a):.1f} / {max(a):.1f}'
 def recent(it):
  return [r for r in it if r['process']=='COMPLETED' and datetime.datetime.fromisoformat(r['ended']).timestamp()>now-3600]
 ok=lambda r:r['status']=='CONVERGED'
 done=recent(native);valid=[r for r in done if ok(r)]
 early=len([r for r in done if r['status']=='PARTIALLY_VALIDATED'])
 counts_native=collections.Counter(r['status'] for r in native)
 completed_native=sum(r['process']=='COMPLETED' for r in native)
 table('CONVERGENCE_RESULTS.csv',[r for r in rows if r['process']=='COMPLETED' and r['status']!='COMPLETED'],col)
 if paused_at:
  assert set(paused_at)=={r['id'] for r in rows if r['process']=='PAUSED'} and not run
  lines=['# 暂停快照','',f"截至 {when(now)}，调度器已停止。此页固定于暂停时刻。",'',
  f"共登记 {len(rows):,} 项。完成 {len(rows)-len(left):,} 项，暂停 {len(paused_at)} 项，未启动 {stats['NOT_STARTED']:,} 项，失败 {stats['FAILED']} 项，受阻或被替代 {stats['BLOCKED']} 项。没有运行中的任务。",'',
  f"原生求解完成 {completed_native:,} 项。全体任务中 {stats['CONVERGED']} 项通过各自的收敛判据，{stats['PARTIALLY_VALIDATED']:,} 项标为部分验证。完成数包含基准、导出、对照和后处理，不能用作研究完成率。",'',
  '|队列|完成|暂停|未启动|失败|受阻或替代|总数|','|---|---:|---:|---:|---:|---:|---:|']
  for lane in ('gpu','cpu','num','post'):
   t=collections.Counter(r['process'] for r in jobs[lane])
   lines+=['|'+lane+'|'+'|'.join(str(t[k]) for k in ('COMPLETED','PAUSED','NOT_STARTED','FAILED','BLOCKED'))+f'|{sum(t.values())}|']
  lines+=['','## 暂停中的任务','', '原始任务日志保留挂起前最后一次写入的状态。此表与 [总台账](EXPERIMENT_STATUS.csv) 已扣除暂停期间的计时。暂停的任务不计为完成。','', '|任务|队列|求解器|暂停前墙钟时间 (s)|','|---|---|---|---:|']
  lines +=[f"|{a['id']}|{a['queue']}|{a['solver']}|{a['wall_s']}|" for a in rows if a['process']=='PAUSED']
  lines+=['','[研究报告](FINAL_REPORT.md) · [原生台账](NATIVE_SIMULATION_LEDGER.csv) · [失败记录](FAILED_CASES.csv) · [余项](REMAINING_TASKS.csv)','']
  (R/'LIVE_STATUS.md').write_text('\n'.join(lines),encoding='utf8')
  return
 cfg=json.loads((A/'capacity.json').read_text(encoding='utf-8-sig'))
 pol= A/'throughput_policy.json'
 if pol.is_file():
  proposal=json.loads(pol.read_text())
  if proposal.get('qualified') and cfg.get('adaptive_gpu',True):cfg['gpu']=proposal['gpu']
 stime=when(now)
 lines=['# RSoft 2026 运行记录','',f'本机时间 {stime}。从 SQLite 任务库与原始日志生成。每 45 秒刷新，15 分钟快照单独保存。','',f"已登记 {len(rows)} 个过程，完成 {len(rows)-len(left)}，运行中 {len(run)}，未启动 {stats['NOT_STARTED']}，受阻或已被替代 {stats['BLOCKED']}，失败 {stats['FAILED']}。原生求解完成 {sum(r['process']=='COMPLETED' for r in native)}。严格收敛 {stats['CONVERGED']}，部分验证 {stats['PARTIALLY_VALIDATED']}。", '', '完成统计只要求退出与预期文件通过。科学状态需另读分项复核，局部收敛不推及整板。未载入的历史计划另见 00_HISTORICAL_AUDIT。','',f'过去 60 分钟有 {len(done)} 个原生完成，{len(valid)} 个获严格收敛标记，{early} 个为部分验证。累计原生严格收敛 {counts_native["CONVERGED"]}，部分验证 {counts_native["PARTIALLY_VALIDATED"]}，未分辨 {counts_native["UNRESOLVED"]}，未收敛 {counts_native["UNCONVERGED"]}。启动不足一小时按实计数，不外推。', '',f'最近 15 分钟 {n} 个资源样本，均值 / 峰值如下。仅功耗按 nvidia-smi 设备最大 140 W 排除越界读值，原始样本全部保留。','', '|GPU %|显存 MiB|GPU W|GPU °C|CPU %|系统可用 MiB|磁盘剩余 GiB|','|---:|---:|---:|---:|---:|---:|---:|','|'+'|'.join(metric(k) for k in ('gpu_pct','used_mib','watts','temp_C','cpu_pct','ram_available_mib','disk_free_gib'))+'|','', '|队列|运行 / 上限|已完成|未启动|有模型 / 已启用待算|估计剩余 h（中位）|速率四分位对应 h|','|---|---:|---:|---:|---:|---:|---:|']
 estimate=json.loads((A/'eta.json').read_text()) if (A/'eta.json').exists() else {}
 gpu_est=estimate.get('queues',{}).get('gpu',{})
 for lane in ('gpu','cpu','num','post'):
  a=jobs[lane]; b=recent(a); nwait=sum(r['process']=='NOT_STARTED' for r in a)
  pred=estimate.get('queues',{}).get(lane,{})
  amt=f"{pred['nmodel']} / {pred['wait']}" if pred else '待测'
  mean=fmt(pred['median']) if pred.get('nmodel') else '—'
  band=f"{fmt(pred['p25'])} – {fmt(pred['p75'])}" if pred.get('nmodel') else '—'
  lines.append(f"|{lane}|{sum(x['process']=='RUNNING' for x in a)} / {cfg[lane]}|{sum(x['process']=='COMPLETED' for x in a)}|{nwait}|{amt}|{mean}|{band}|")
 incomplete=sum(r['process']=='BLOCKED'for r in rows)
 lines+=['',f"当前 BLOCKED {incomplete} 项，含发现物理不兼容并登记后继的原始输入。模型更新于 {when(estimate.get('generated'))}。计入运行中未算的工作量，扣除已用时间。按每类实际速率折算，详见 17_AUTOMATION/time_models.csv。", '',
 f"GPU 按每个任务占用单卡的时间估算。并发时按实际重叠任务数分摊，避免用固定 4 并发推断大域。已完成对照 {gpu_est.get('calibration','—')} 项，累计至少一个 GPU 进程在场 {gpu_est.get('busy_h',0):.2f} 小时（包括准备和收尾），近邻样本不足需要外推 {gpu_est.get('extrapolated','—')} 项。详见 17_AUTOMATION/gpu_service_bands.csv。", '',
 'BeamPROP 按横截面积与纵向步数折算，FFT 另计对数项，FullWAVE 参考三维网格、时步与观测类型。未释放储备、失败重算和下轮加密另列。四分位范围描述历史速率波动，不能作为完工保证，四个队列可同时运行。','', '## 运行中','', '|任务|队列|进程|用时 s|', '|---|---|---:|---:|']
 lines +=[f"|{a['id']}|{a['queue']}|{a['pid']}|{a['wall_s']}|" for a in run]
 lines+=['','## 瓶颈与调整','', (A/'notes.md').read_text(encoding='utf8') if (A/'notes.md').exists() else '单卡 WDDM，CPU FullWAVE 多进程争用。已限制并行基准的进程数和工作线程，并保留显存与系统内存余量。CPU 传播、独立数值、GPU 和后处理分别补位。','']
 txt='\n'.join(lines)
 tmp=R/'LIVE_STATUS.tmp';tmp.write_text(txt,encoding='utf8');tmp.replace(R/'LIVE_STATUS.md')
 history=A/'snapshots';history.mkdir(exist_ok=True)
 file=history/(str(int(now//900)*900)+'.md')
 if not file.exists():file.write_text(txt,encoding='utf8')
if __name__=='__main__':status()


import runpy
if __name__=='__main__' and not (A/'PAUSE').exists():runpy.run_path(str(A/'hooks.py'),run_name='__main__')


"""CPU/GPU comparisons and evidence-based choice of concurrent work."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from metrics import *
def main():
 raw,ctx,matching=compute()
 pairs=[]
 for k,a in matching.items():
  if not k.endswith('_gpu'):continue
  b=matching.get(k[:-3]+'cpu')
  if not b:continue
  pairs.append(dict(test='initial',geometry=k[6:-4],cpu=b['id'],gpu=a['id'],cpu_wall=b['wall_seconds'],gpu_wall=a['wall_seconds'],ratio=b['wall_seconds']/a['wall_seconds'],flux_delta_db=float(a['IL_flux_db'])-float(b['IL_flux_db']),context='mixed load, application default threads, background contention; not an isolated speedup'))
 for u in ctx:
  if u['backend']!='cpu' or not u['cohort_eligible']:continue
  matches=[x for x in ctx if x['backend']=='gpu' and x['physics_sha']==u['physics_sha'] and x['cohort_eligible']]
  for w in sorted(set(t['n']for t in matches)):
   subsetc=[x for x in matches if x['n']==w];times=[v['wall_s'] for v in subsetc]
   pair=dict(test='controlled',geometry=u['physics_sha'],grid=u['grid'],precision=u['precision'],threads=u['t'],cpu_width=u['n'],gpu_width=w,cpu=u['cohort'],gpu='|'.join(x['cohort'] for x in subsetc),cpu_wall=u['wall_s'],gpu_wall=st.median(times),ratio=(u['wall_s']/u['n'])/(st.median(times)/w),cpu_equiv_h=u['equivalent_per_hour'],gpu_equiv_h=st.median(x['equivalent_per_hour'] for x in subsetc),cpu_pass_h=u['lossless_screen_per_hour'],gpu_pass_h=st.median(x['lossless_screen_per_hour'] for x in subsetc),context='FullWAVE cohort wall clock, concurrent independent queues; verification of identical monitor responses, not absolute physical accuracy')
   pairs.append(pair)
 table(D/'speedup.csv',pairs)
 # Preserve the strict isolated-cohort screen. Profiles material-only work compete
 # for host resources even if they never advance an FDTD time step.
 with sqlite3.connect(A/'jobs.sqlite',timeout=20) as conn:
  idx={k for k,s in conn.execute("select id,spec from jobs where lane='cpu' and start is not null") if 'index_profile=1'in json.loads(s)['cmd']}
 shadow=[]
 for u in ctx:
  if u['backend']!='cpu' or '_xbench_' not in u['cohort']:continue
  extra=set(filter(None,u['other_jobs'].split('|')))
  for a in ctx:
   if a['backend']!='gpu' or not a['cohort_eligible'] or a['physics_sha']!=u['physics_sha']:continue
   shadow.append(dict(cpu=u['cohort'],gpu=a['cohort'],physics_sha=u['physics_sha'],grid=u['grid'],cpu_width=u['n'],gpu_width=a['n'],cpu_threads=u['t'],
      cpu_s=u['wall_s'],gpu_s=a['wall_s'],throughput_quotient=(u['wall_s']/u['n'])/(a['wall_s']/a['n']),
      validated_cpu=u['lossless_screen']==u['actual'],validated_gpu=a['lossless_screen']==a['actual'],cpu_isolated=u['cohort_eligible'],
      n_concurrent_cpu_material=len(extra&idx),n_concurrent_cpu_time_domain=len(extra-idx),cpu_other=u['other_jobs'],
      scope='same physics wall-time description only; all material-only overlap retained and excluded from isolated throughput comparisons'))
 table(D/'size_overlap.csv',shadow)

 from ext_summary import update
 update(raw,ctx,pairs)
 scores=[]
 for aligned in (True,False):
  for h in [.24,.18,.12]:
   sel=[v for v in ctx if '_xbench_'not in v['cohort'] and v['backend']=='gpu' and v['precision']=='single' and v['cohort_eligible'] and v['grid']==h and v['aligned']==aligned]
   for width in (1,2,4):
    q=[r for r in sel if r['n']==width]
    if not q:continue
    scores.append(dict(h=h,aligned=aligned,width=width,waves=len(q),cpu_verified=all(v['cpu_reference'] for v in q),equiv_h=st.median(v['equivalent_per_hour'] for v in q),diagnostic_h=st.median(v['lossless_screen_per_hour'] for v in q),actual_n=sum(v['actual'] for v in q)))
 table(D/'scaling.csv',scores)
 # Never use an uncalibrated lossless demonstration as a physical acceptance result.
 # A throughput setting requires comparison for each width using the same workload.
 eligible=[]
 for h in (.12,.18,.24):
  subsetc=[x for x in scores if x['h']==h and x['aligned']]
  if len(subsetc)!=3:continue
  field='diagnostic_h' if all(x['diagnostic_h']>0 for x in subsetc) else 'equiv_h'
  best=max(subsetc,key=lambda x:x[field])
  eligible.append(dict(h=h,criterion=field,winner=best['width'],best_per_hour=best[field],cpu_checked=best['cpu_verified'],spread=best[field]/min(x[field] for x in subsetc),replicates=min(x['waves'] for x in subsetc)))
 # A small workload alone cannot dictate production settings for larger matrices.
 selection=[e for e in eligible if e['h']==.12 and e['criterion']=='diagnostic_h' and e['cpu_checked'] and e['replicates']>=2]
 rec=dict(at=time.time(),qualified=bool(selection),gpu=selection[0]['winner'] if selection else 2,criteria=eligible,limits='individual host, VRAM and per-job caps remain in force, separate precision; revisit when workload changes')
 save(A/'throughput_policy.json',rec)
 stats=[]
 for a in raw:
  if not a['cohort'] or 'numerically_repeatable' not in a:continue
  status=('PARTIALLY_VALIDATED' if a['numerically_repeatable'] else 'UNCONVERGED')
  stats.append(dict(id=a['id'],status=status,evidence='GPU_BENCHMARK.csv',reason='同一物理输入的吞吐及监视器一致性。仅作性能试验。'+('已含 CPU 对照。' if a['cpu_cross_checked'] else 'CPU 对照待补。')))
 table(D/'speed.science.csv',stats)
 print(len(raw),len(ctx),rec)
if __name__=='__main__':main()


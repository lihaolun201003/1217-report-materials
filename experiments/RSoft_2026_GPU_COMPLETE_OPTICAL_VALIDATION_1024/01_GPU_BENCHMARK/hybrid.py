"""Compare elapsed time for the same (FullWAVE, independent CUDA) pair.
Keep the production operator, grid, source, output, CPU check and precision. Serial reference
uses certified FullWAVE width-one cohorts already in the plan, then a CUDA-only cohort.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent;O=R/'05_REAL_3D_PROXIMITY'
def build():
 here=D/'hybrid';here.mkdir(exist_ok=True)
 specs=[];plan=[]
 with sqlite3.connect(A/'jobs.sqlite',timeout=20)as c:
  def find(key):return json.loads(c.execute("select spec from jobs where id=?",(key,)).fetchone()[0])
  for idx,(tag,tier) in enumerate([('M','C'),('L','MW')]):
   source='cuop_same_Z2177_'+tier+'_active';cu=find(source);cfg=load(R/cu['cwd']/'parameters.json')
   assert cfg['variant']=='same' and cfg['graph']
   for rep in [1,2]:
    # Reverse order in replicate two. Other GPU batches must be quiescent.
    solo='speed_gpu_xbench_'+tag+'_f1_t1_w1_r'+str(rep)+'_0'
    native=find(solo);reference=R/native['cwd']
    for mixed in [False,True]:
     w=int(mixed)+1
     group='hymix_'+tag+'_r'+str(rep)+('_dual'if mixed else '_iso')
     pr=10.82+idx*.59+(rep-1)*.778+(.003 if (mixed==(rep==1)) else 0)
     kw=dict(lane='gpu',cohort=group,cohort_width=w,gpu_limit=w,hybrid=True,perf_size=tag,rep=rep,group=group,limit=w)
     k=group+'_fft';d=here/k;d.mkdir(exist_ok=True)
     para=d/'parameters.json'
     if para.exists():assert load(para)==dict(cfg,id=k)
     else:save(para,dict(cfg,id=k))
     runner=O/'gpu_open.py'
     a={**cu,**kw,'cmd':['python',os.path.relpath(runner,d),'run'],'id':k,'cwd':d.relative_to(R).as_posix(),'priority':pr+.0001,'ram':1150,'vram':950}
     specs.append(a)
     rec=dict(key=group,level=tag,rep=rep,simultaneous=mixed,cuda=k,cpu_data=source,cfg_sha=sha(para),script_sha=sha(runner),native_control=solo,control_sha=sha(reference/'design.ind'))
     if mixed:
      k=group+'_fw';p=here/k;p.mkdir(exist_ok=True)
      ind=p/'design.ind'
      if not ind.exists():ind.write_bytes((reference/'design.ind').read_bytes())
      assert sha(ind)==rec['control_sha']
      meta=load(reference/'case.json');save(p/'case.json',dict(meta,cohort=group,hybrid=True))
      specs.append({**native,**kw,'id':k,'cwd':p.relative_to(R).as_posix(),'priority':pr})
      rec['native']=k
     plan.append(rec)
 table(D/'hybrid_plan.csv',plan)
 save(D/'hybrid_lock.json',dict(at=time.time(),digest=sha(D/'hybrid_plan.csv'),limits='unchanged same-grid numerical and lossless checks for each solver; need 2 complete pairs of same sign, median speedup >1.05 before policy use',sizing='M+C and L+MW; do not extrapolate to >30M or different precision',overlap='earlier solver completes after later starts by >=0.5 x minimum duration, no third GPU process in task ledger'))
 atomic(D/'hybrid.queue.jsonl',lambda tmp:tmp.write_text(''.join(json.dumps(j)+'\n'for j in specs)))
 print('registered',len(specs))
if __name__=='__main__':build()

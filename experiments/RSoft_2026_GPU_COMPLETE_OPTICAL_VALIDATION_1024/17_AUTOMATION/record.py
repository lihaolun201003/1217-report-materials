"""Safe, atomic, deterministic diagnostic file exports."""
import sys,os,hashlib,sqlite3,csv,json,time,math,re
from pathlib import Path
A=Path(__file__).resolve().parent;R=A.parent
H=R.parent/'1217-report-materials/experiments'
V=Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
def db(x):return 10*math.log10(x) if x is not None and x>0 and math.isfinite(x) else None
def atomic(p,f):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 tmp=p.with_suffix('.tmp'+str(os.getpid()))
 f(tmp)
 for i in range(12):
  try:tmp.replace(p);return
  except PermissionError:time.sleep(.05)
 tmp.replace(p)
def table(p,data,cols=None):
 rows=list(data)
 if not rows and not cols:return
 if not cols:cols=list(dict.fromkeys(k for r in rows for k in r))
 def write(tmp):
  with tmp.open('w',encoding='utf-8-sig',newline='') as f:
   w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore')
   w.writeheader();w.writerows(rows)
 atomic(p,write)
def read(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def save(p,a):atomic(p,lambda tmp:tmp.write_text(json.dumps(a,ensure_ascii=False,allow_nan=False,indent=2,default=lambda x:x.tolist()),encoding='utf8'))
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def jobs(like='%',ok=True):
 with sqlite3.connect(A/'jobs.sqlite',timeout=30) as conn:
  for k,state,s,det in conn.execute("select id,state,spec,details from jobs where id like ? and state in ('FAILED','COMPLETED')",(like,)).fetchall():
   if ok and state!='COMPLETED':continue
   j=json.loads(det or '{}')
   yield k,R/json.loads(s)['cwd'],j
def post(script,label,priority=1,ram=210,params=None,deps=None,group=None):
 script=Path(script);d=R/'17_AUTOMATION'/'post'/label;d.mkdir(exist_ok=True,parents=True)
 j=dict(id='post_'+label,lane='post',cmd=['python',os.path.relpath(script,d)]+(params or []),cwd=d.relative_to(R).as_posix(),expects=[],priority=priority,ram=ram,threads=1,timeout=7200,deps=deps or [],group=group or script.stem,limit=1)
 atomic(A/(label+'.queue.jsonl'),lambda tmp:tmp.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':post(R/sys.argv[1],sys.argv[2],params=sys.argv[3:])


"""Resolve global default vs launch_field ambiguity before the first run. Never change a started deck."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from standards import *
def bind():
 rows=[];extra=[]
 with sqlite3.connect(A/'jobs.sqlite',timeout=20) as db:
  db.execute('begin immediate')
  for k,state,s in db.execute("select id,state,spec from jobs where id glob 'pnx_*'").fetchall():
   j=json.loads(s);d=R/j['cwd'];name=d.name
   txt=(d/'design.ind').read_text()
   if 'launch_type' in txt.split('segment 1')[0]:continue
   launches=re.findall(r'(?m)^\t(launch_\w+ = .+)$',txt)
   header='\n'.join(launches)+'\n'
   src=d;old=sha(d/'design.ind')
   if state!='NOT_STARTED' or (d/'task.json').exists():
    d=d.with_name('global_'+d.name);d.mkdir(exist_ok=True)
    j=dict(j,id='pnx_'+d.name,cwd=d.relative_to(R).as_posix(),priority=3.3+.001*len(extra))
    for f in src.glob('mode_*'):shutil.copyfile(f,d/f.name)
    extra.append(j)
   else:
    if not (src/'before_launch.txt').exists():shutil.copyfile(src/'design.ind',src/'before_launch.txt')
   (d/'design.ind').write_text(header+txt,encoding='ascii')
   save(d/'meta.json',dict(load(src/'meta.json'),global_explicit=True))
   rows.append(dict(id=j['id'],state_at_check=state,initial_sha=old,explicit_sha=sha(d/'design.ind'),added_keys='|'.join(l.split()[0] for l in launches)))
 if extra:atomic(D/'explicit.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in extra)))
 table(D/'explicit_both.csv',rows)
 print(len(rows),len(extra))
if __name__=='__main__':bind()


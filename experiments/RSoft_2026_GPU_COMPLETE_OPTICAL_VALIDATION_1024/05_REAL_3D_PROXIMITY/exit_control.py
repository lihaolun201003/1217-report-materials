from resume_open import R,HQ,V
import sys,shutil,json,gzip,hashlib
sys.path.insert(0,str(V/'scripts'))
from common import sha, BASIS, S
q=[]
for l in gzip.open(R/'00_HISTORICAL_AUDIT/legacy_specs_1577.jsonl.gz','rt',encoding='utf-8-sig'):
 j=json.loads(l)
 if j['series']!='exit_control':continue
 d=HQ/'exit_control'/j['name'];d.mkdir(exist_ok=True,parents=True)
 (d/'design.ind').write_bytes(j['design'].encode())
 assert sha(d/'design.ind')==j['design_sha256']
 for f,h in j['auxiliary_sha256'].items():
  p=S/j['auxiliary_under_history_raw'][f]
  assert sha(p)==h
  shutil.copyfile(p,d/f)
 for f,h in j['basis_sha256'].items():
  assert sha(BASIS/f)==h
  shutil.copyfile(BASIS/f,d/f)
 (d/'original.json').write_text(json.dumps(j,indent=1))
 q.append(dict(id='exit_'+j['name'],lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+j['args'],cwd=d.relative_to(R).as_posix(),expects=j['expected'],priority=14,ram=120,threads=1,timeout=9000,origin=j['job_key']))
print(len(q))
(HQ/'exit.queue.jsonl').write_text(''.join(json.dumps(j)+'\n' for j in q))


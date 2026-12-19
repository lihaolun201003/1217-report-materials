"""Recover the interrupted independent controls. Never call the 2020 launcher."""
import os,sys,json,hashlib,time
from pathlib import Path
R=Path(__file__).resolve().parents[1]; HQ=Path(__file__).resolve().parent
V=Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
sys.path.insert(0,str(V/'scripts'))
def enqueue():
 q=[]
 for b,t,a in [('Z1778','F',0),('Z2177','MW',1),('Z2177','MW',0),('Z1778','MW',1),('Z1778','MW',0)]:
  key=f'{b}_{t}_'+('active' if a else 'blank')
  d=HQ/'open_boundary'/key;d.mkdir(exist_ok=True,parents=True)
  q.append(dict(id='open_'+key,lane='num',cmd=['python','../../resume_open.py',b,t,str(a)],cwd=d.relative_to(R).as_posix(),expects=['evidence.json','output.npz'],priority=12,ram=230,threads=1,timeout=28000))
 (HQ/'open.queue.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in q))
def main():
 import open_pair as op
 import numpy as np
 b,t,a=sys.argv[1:]; key=f'{b}_{t}_'+('active' if int(a) else 'blank')
 def tick(z,L):
  op.jwrite(Path('progress.json'),dict(um=z,L_um=L,utc=op.utc()))
 for p in op.FOLDER.glob(b+'*active.json'):
  rec=op.jread(p)
  assert rec['code']==op.sha(Path(op.__file__)),(p,'code drift')
  assert rec['projection_def']==op.sha(op.D/op.BOARDS[b]/'C/projection.json')
  assert rec['launch_sha']==op.sha(op.BASIS/op.BFILES[0])
 r,payload=op.solve(b,t,bool(int(a)),record_tick=tick)
 np.savez_compressed('output.npz',**payload)
 r.update(key=key,code=op.sha(Path(op.__file__)),archive='output.npz',raw_hash=op.sha(Path('output.npz')),utc=op.utc(),wrapper=op.sha(Path(__file__)))
 op.jwrite(Path('evidence.json'),r);print(r)
if __name__=='__main__':
 if len(sys.argv)==1:enqueue()
 else:main()


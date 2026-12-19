from pathlib import Path
import json,shutil
R=Path(__file__).resolve().parents[1];HQ=Path(__file__).resolve().parent
def enqueue():
 jobs=[]
 for k,(c,kind,prec,n) in enumerate([('straight_g024','gpu',0,1),('straight_g024','gpu',1,1),('straight_g024_half','cpu',1,1),('straight_g024_half','cpu',1,4),('straight_g024','cpu',0,2),('straight_g024','cpu',1,4),('straight_g024','cpu',1,1),('cross90_g024','gpu',0,1),('straight_g018','gpu',1,2),('straight_g018','gpu',0,2),('straight_g018','cpu',1,4),('straight_g018','cpu',1,1)]):
  src=HQ/f'bench_{c}_{kind}'
  h=f'fp_{c}_{kind}_{prec}_t{n}'
  d=HQ/h;d.mkdir(exist_ok=True)
  (d/'design.ind').write_text('fdtd_float = '+str(prec)+'\n'+(src/'design.ind').read_text(),encoding='ascii')
  shutil.copyfile(src/'case.json',d/'history.json')
  j=dict(id=h,lane=kind,cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0',f'num_threads={n}'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt'],priority=2+.04*k,threads=n,ram=470+230*('018' in c),vram=800+300*('018' in c),timeout=4000,deps=[],group=kind+'_fp',limit=1,gpu_limit=1,precision_requested=('single' if prec else 'double'),origin=str(src/'design.ind'))
  if kind=='cpu':
   j['affinity']=list(range(0,n*2,2))
  jobs.append(j)
 src=R/'02_POWER_NORMALIZATION/pn_120_1_0'
 j=json.loads((src/'task.json').read_text())
 d=src.with_name(src.name+'_r2');d.mkdir(exist_ok=True)
 for f in ['design.ind','meta.json']:shutil.copyfile(src/f,d/f)
 jobs.append(dict(id=d.name,lane='gpu',cmd=j['cmd'],cwd=d.relative_to(R).as_posix(),expects=j['expects'],priority=1.95,threads=1,ram=j['ram'],vram=j['vram'],timeout=3600,retry_for=j['id']))
 (HQ/'precision.queue.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in jobs))
if __name__=='__main__':enqueue()


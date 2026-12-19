"""Exact historical migration and centred full-vector experiment generation."""
import json,os,sys
from pathlib import Path
R=Path(__file__).resolve().parents[1]; HQ=Path(__file__).resolve().parent
V=Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
sys.path.insert(0,str(V/'scripts'))
from xt_native import fullvector,attrs,sha
def write():
 jobs=[]
 for case,dx,dy,h,pad,m in [('ref',0,0,.35,21,6),('pair27',0,27,.35,21,12),('pair50',0,50,.35,21,12),('pair50m',0,50,.25,24,12),('pair50mw',0,50,.25,28,12),('pair178m',-4.36514560865,50,.25,24,12),('positive',0,15,.35,21,12)]:
  d=HQ/'fem'/case;d.mkdir(exist_ok=True,parents=True)
  a=fullvector(dx,dy,h,pad,1 if not dx and not dy else 2).decode().replace('fem_nev = 8',f'fem_nev = {m}').replace('fem_nev_output = 8',f'fem_nev_output = {m}')
  text=(attrs(dict(fem_float=0,neff_tol=1e-11))+'\n'+a).encode()
  (d/'design.ind').write_bytes(text)
  (d/'meta.json').write_text(json.dumps(dict(dx=dx,dy=dy,h=h,pad=pad,order=1,method='FemSIM',precision='double requested',n=m)))
  hist=Path.home()/'sp3d_1212/fem_precision'/dict(ref='double_tight',pair27='positive_C',pair50='axial_C').get(case,'skip')
  if hist.exists():print(case,sha(text)==sha(next(hist.rglob('design.ind'))))
  job=dict(id='fem_'+case,lane='cpu',cmd=['femsim.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=d.relative_to(R).as_posix(),expects=['out.nef']+[f'out_{c}.m{i:02d}' for c in ['ex','ey'] for i in range(m)],priority=5 if case=='ref' else 11,ram=500 if m==6 else (810 if h==.35 else 1550),threads=1,timeout=4000,deps=[] if not jobs else [jobs[-1]['id']])
  jobs.append(job)
 (HQ/'fem.queue.jsonl').write_text(''.join(json.dumps(j)+'\n' for j in jobs))
if __name__=='__main__':write()


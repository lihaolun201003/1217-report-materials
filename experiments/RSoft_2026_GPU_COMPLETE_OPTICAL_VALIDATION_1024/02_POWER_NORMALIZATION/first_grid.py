from pathlib import Path
import json,sys
R=Path(__file__).resolve().parents[1]
G=R.parent/'1217-report-materials/experiments/RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'
sys.path.insert(0,str(G))
from queue_g import straight
dest=Path(__file__).resolve().parent
jobs=[]
for a,h in enumerate([.16,.14,.12,.10,.08]):
 for half in [True,False]:
  for pol in ([1,0] if h>=.12 else [1]):
   did='pn_%03d_%d_%d'%(round(h*1000),half,pol)
   d=dest/did; d.mkdir(exist_ok=True)
   text,meta=straight(h,half=half,stop=155)
   text=text.replace('polarization = 1','polarization = '+str(pol))
   if pol==0 and half:text=text.replace('FDTD_BC_SYMMETRIC','FDTD_BC_ANTISYMMETRIC')
   (d/'design.ind').write_text('fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\n'+text,encoding='ascii')
   (d/'meta.json').write_text(json.dumps(dict(**meta,pol=pol)))
   mem=int(200+(.24/h)**3*144*(.54 if half else 1))
   jobs.append(dict(id=did,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out_m*_f1_ey.dat'],priority=6+a*1.8+(.1 if not pol else 0),threads=1,ram=int(mem*.68+170),vram=mem+100,timeout=5400,deps=[]))
(dest/'pn_grid.queue.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in jobs))


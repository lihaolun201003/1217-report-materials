"""Single propagation, many sub-cell positions. No signal-dependent alignment or calibration factors."""
from pathlib import Path
import json,sys,hashlib
R=Path(__file__).resolve().parents[1]; HQ=Path(__file__).resolve().parent
G=R.parent/'1217-report-materials/experiments/RSoft_OPTICAL_VALIDATION_PHASE5'
sys.path.insert(0,str(G/'G_fullwave_power_normalization'))
from queue_g import straight,monitor
def put(case,text,meta,priority,prec=1):
 d=HQ/case;d.mkdir(exist_ok=True)
 text=f'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_float = {prec}\nfdtd_mpi_enable = 0\n'+text
 if (d/'design.ind').exists():assert (d/'design.ind').read_text()==text
 else:(d/'design.ind').write_text(text,encoding='ascii')
 (d/'meta.json').write_text(json.dumps(meta,indent=2))
 h=meta['grid'];mult=(.24/h)**3*(.55 if meta['half'] else 1)*(1 if prec else 1.8)
 return dict(id=case,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','out.txt','log.txt'],priority=priority,threads=1,ram=int(220+100*mult),vram=int(280+132*mult),timeout=5400,deps=[],precision_requested='single' if prec else 'double')
def main():
 out=[]
 for n,h in enumerate([.16,.14,.12,.10]):
  s,m=straight(h,half=True,stop=155)
  s=s.replace('polarization = 1','polarization = 0');m['pol']=0
  out.append(put('pn_te_sym_%03d'%round(h*1000),s,m,7.5+.01*n))
 for n,(h,half,pol,prec,stop,pml,shift) in enumerate([(.12,True,1,1,155,2,0),(.14,True,1,1,155,2,0),(.10,True,1,1,155,2,0),(.12,False,1,1,155,2,0),(.12,True,0,1,155,2,0),(.12,True,1,1,155,2,.25),(.12,True,1,1,200,3,0),(.12,True,1,0,155,2,0),(.16,True,1,1,155,2,0),(.08,True,1,1,155,2,0)]):
  s,m=straight(h,half=half,stop=stop)
  s=s.split('time_monitor ')[0].replace('polarization = 1','polarization = '+str(pol))
  s=s.replace('domain_min = -13','domain_min = '+str(-13+h*shift)).replace('domain_max = 13','domain_max = '+str(13+h*shift))
  for a in 'xyz':s=s.replace(f'fdtd_pml_width_{a} = 2',f'fdtd_pml_width_{a} = {pml}')
  planes=[]
  for ref in [-6.,2.,6.]:
   for frac in [0.,.125,.25,.375,.50,.625,.75,.875,1.]:
    z=round(ref+frac*h,10);idx=2+len(planes)
    s+=monitor(idx,(0.,0.,z),16,16,flux=128)
    planes.append(dict(id=idx,ref=ref,z=z,frac=frac))
  m.update(pol=pol,planes=planes,shift=shift,precision=prec,pml_um=pml)
  for k in ['monitors','expected_monitors','field_monitors']:m.pop(k,None)
  out.append(put(f'offset_{n:02d}',s,m,5.2+n*.22,prec))
 (HQ/'offset.queue.jsonl').write_text(''.join(json.dumps(j)+'\n' for j in out))
if __name__=='__main__':main()


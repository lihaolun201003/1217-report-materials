"""Continuous straight coupling validation. Source guides never reset across z.
Use the same odd-Y file for a parallel and transverse offset to avoid an artificial rephasing."""
from pathlib import Path
import sys,shutil
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
import xt_turns as tt
from xt_history import OPTIONS
from common import S,BASIS
from beam import BFILES,block
D=Path(__file__).resolve().parent;Q=D/'bpm'
def deck(dx,dy,t,mode,L,live,third=False):
 h,dz,pad=OPTIONS[t]
 spec=dict(L=L,active_kx_um_inv=0.,active_ky_um_inv=0.,points=[[dx,dy,0.,0.,1.],[dx,dy,L,L*.001,1.]])
 raw=tt.deck(spec,h,dz,pad,0,live).decode()
 if mode=='Y':
  assert raw.count('launch_file = basis0.dat')==1
  raw=raw.replace('launch_file = basis0.dat','launch_file = incident.dat')
 if third:
  # mirror guide at -d. Same physical domain in the blank.
  assert dx==0
  edge=math.ceil((dy+pad)/h)*h
  raw=re.sub(r'(?m)^boundary_min_y = .+$','boundary_min_y = '+str(-edge),raw)
  args={'begin.x':0.,'end.x':0.,'begin.y':-dy,'end.y':-dy,'begin.z':0.,'end.z':float(L),'begin.width':7,'end.width':7,'begin.height':7,'end.height':7}
  if not live:args['profile_type']='PROF_INACTIVE'
  raw+='\n'+block('segment 3',args)+'pathway 3\n\t3\nend pathway\n'
  for i in range(3):raw+=block(f'monitor {i+11}',dict(pathway=3,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[i],monitor_tilt=1))
 # Extra receiver modal phases support comparisons in one transported frame. Do not use a phase below the noise floor.
 for i in range(3):
  raw+=block(f'monitor {i+(14 if third else 11)}',dict(pathway=2,monitor_type='MONITOR_FILE_PHASE',monitor_file=BFILES[i],monitor_tilt=1))
 return raw.encode('ascii'),h,dz,pad
def main():
 rows=[];entries=[];allkeys=set()
 def add(dx,dy,t,mode,L=10000.,pr=15.,third=False,domain='axial'):
  for live in (False,True):
   name=f'{domain}_{dx:g}_{dy:g}_{t}_{mode}_{L:g}_'+('on' if live else 'off')
   if name in allkeys:continue
   allkeys.add(name)
   raw,h,dz,pad=deck(dx,dy,t,mode,L,live,third)
   dep=[]
   for kind in ['index','run']:
    key=f'cp_{kind}_'+name;d=Q/(kind+'_'+name);d.mkdir(exist_ok=True,parents=True)
    ind=d/'design.ind'
    if ind.exists():assert ind.read_bytes()==raw
    else:ind.write_bytes(raw)
    for m in BFILES:shutil.copyfile(BASIS/m,d/m)
    if mode=='Y':shutil.copyfile(S/'extended_modes'/t/'incident.dat',d/'incident.dat')
    cfg=dict(key=name,input=mode,live=live,tier=t,dx=dx,dy=dy,h=h,dz=dz,pad=pad,L=L,third=third,orientation='vertical' if dx==0 else 'horizontal' if dy==0 else 'offset',group=domain,design_sha=sha(ind),source_sha=sha(d/('incident.dat'if mode=='Y' else BFILES[0])))
    save(d/'meta.json',cfg)
    args=['index_profile=1',f'domain_min={L/2}',f'domain_max={L/2}','slice_display_mode=DISPLAY_CONTOURMAPXY'] if kind=='index' else [f'monitor_step_size={dz}']
    expect=['out.ipf'] if kind=='index' else ['out.mon','out.fld']
    j=dict(id=key,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+args,cwd=d.relative_to(R).as_posix(),expects=expect,priority=pr+.0001*len(rows),ram=130,threads=1,timeout=18000,deps=list(dep),group='cp_idx' if kind=='index' else 'cp_bpm',limit=2 if kind=='index' else 3)
    entries.append(dict(id=key,**cfg));rows.append(j);dep.append(key)
 # Pair group for fastest direct comparison to 6.75 mm and 10 mm studies.
 for d in [50,27,15]:
  add(0,d,'M','Y',pr=8.5 if d==50 else 11)
  add(0,d,'M','0',pr=11.1)
 for d in [15,27,35,50]:
  for t in ['C','F','pad']:
   add(0,d,t,'Y',pr=14 if d in [27,50] else 23)
  add(d,0,'M','Y',pr=15)
  if d in [15,50]:add(0,d,'F','0',pr=21)
 for d in [20,25,30,35,40,45,55,60,75]:
  add(0,d,'M','Y',pr=18 if 40<=d<=60 else 24)
 add(0,50,'M','Y',10000.,14.1,True,'triple')
 add(0,50,'C','Y',10000.,18.1,True,'triple')
 add(-4.365145608652,50,'M','Y',6750.,13.,False,'pair178')
 add(0,50,'M','Y',50000.,25.,False,'long')
 add(0,50,'C','Y',100000.,29.,False,'long')
 table(D/'native_parallel_index.csv',entries)
 atomic(D/'parallel.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n'for j in rows)))
 print('index and propagation',len(rows))
if __name__=='__main__':main()


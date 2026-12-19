"""Migrate historical physical inputs, without guessing unrecorded switches. SHA-indexed and paired."""
from pathlib import Path
import sys,os,re
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent;X=D/'reconstructed';J=D/'roles'
def plan():
 global S
 S=read(X/'P3_roles.csv')+read(X/'P4_roles.csv')
 role={(u['source'],u['case_id'],u['role']):u for u in S}
 def ident(u):
  hits=json.loads(u['already_registered_exact_physical_deck'])
  if hits:return hits[0]
  return ('angf_' if u['engine']=='fullwave' else 'angb_')+u['physical_input_key'][:15]
 tableall=[];out={};huge=[];todo=[];early=[]
 for count,u in enumerate(S):
  p3=u['source']=='P3';old=p3 and u['pending_at_freeze']!='True'
  code=ident(u)
  cfg=dict(source=u['source'],case_id=u['case_id'],role=u['role'],angle=float(u['angle_deg']),h=float(u['dx_um'])if u['dx_um']else None,task=code,physical_key=u['physical_input_key'],design_sha=u['sha256'],legacy=u.get('legacy_disposition',''),engine=u['engine'])
  trig=u.get('readiness','')=='waiting_case_trigger'
  if not code.startswith('ang'):
   tableall.append(dict(**cfg,action='registered_P0',linked=True));continue
  if old and u.get('signal')!='baseline':
   tableall.append(dict(**cfg,action='historical_raw_retained',linked=False));continue
  if code in out:
   assert cfg['physical_key']==out[code]['physical_input_key']
   tableall.append(dict(**cfg,action='physical_duplicate',linked=True));continue
  src=X/u['relative_ind']
  assert u['pin_match']=='True' and sha(src)==u['sha256']
  is_f=u['engine']=='fullwave'
  base=src.read_bytes()
  if is_f:
   assert not re.search(rb'(?m)^\s*fdtd_(gpu|float)\s*=',base)
   base=b'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = 1\n'+base
  ram=int(float(u['ram_mib']));vram=int(float(u['vram_mib']))
  if is_f:
   n=int(u['cells'])
   ram=max(ram,round(125+n*72/2**20))
   vram=max(vram,round(215+n*86/2**20))
   expected=['log.txt','out.txt','out.tmn']
  else:
   n=0
   expected=['log.txt','out.mon','out.fld']
  a=cfg['angle'];h=cfg['h']
  srcpool=u['source']+'_'+u.get('signal',u.get('condition_scope',''))
  if p3:
   name=u.get('signal')
   pr=24 if name=='baseline' else 27 if name in ('pml_um','stop_multiplier','monitor_distance_um','y_boundary') else 29 if name in ('monitor_aperture_um','domain_multiplier') else 32
   if n>8e6:pr+=.55
   if u.get('clear_modal_apertures')=='False':pr+=7
  else:
   pr=18.1 if (a in [40,30,20,15,10,5] and h==.24) else 23.5 if a in [40,30,45,60] else 35 if a in [10,15,20,25,35,50,55,7.5,12.5] else 43.
   if not is_f:pr=18.8
   if ram>=2650:pr+=1.5
  deps=[]
  if trig:
   for obj in json.loads(u['dependencies']):
    if obj['require']=='verified_control_with_fine_followup_trigger':
     for rr in ['control','pair']:
      other=role.get(('P3',obj['case_id'],rr))
      if other is not None and other['pending_at_freeze']=='True':deps.append(ident(other))
  heavy=bool(is_f and (vram>7100 or ram>5700))
  folder=J/code;folder.mkdir(exist_ok=True,parents=True)
  f=folder/'design.ind'
  if not f.exists():f.write_bytes(base)
  assert f.read_bytes()==base
  m=dict(**u,job=code,physical_source=src.relative_to(R).as_posix(),archive_designed=True,changed_controls='explicit GPU 0 single; MPI 0' if is_f else 'none',registered_2026_sha=sha(f),warning='original source and apertures retained for numerical controls; absolute claims excluded')
  save(folder/'meta.json',m)
  j=dict(id=code,lane='gpu' if is_f else 'cpu',cmd=['fullwave.exe' if is_f else 'bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+([] if is_f else ['monitor_step_size=1']),cwd=folder.relative_to(R).as_posix(),expects=expected,priority=pr+count*.0002,threads=1,ram=ram,vram=vram,timeout=50000,deps=deps,physical_input_key=u['physical_input_key'],precision_requested='single' if is_f else 'default',group='long_phase7' if is_f else 'wide_bp',limit=4 if is_f else 2)
  if is_f:j['gpu_limit']=1 if n>17.e6 else (2 if n>7.8e6 else 4)
  out[code]=j
  if heavy:
   huge.append(j)
   tableall.append(dict(**cfg,action='preserved_original_exceeds_single_card_plan',linked=False,ram=ram,vram=vram));continue
  # Hard-link only the current experiment's immutable basis files.
  files=list(src.parent.glob('mode_*.m??' if is_f else 'basis*.dat'))
  assert len(files)==(36 if is_f else 3),(code,len(files))
  for f in files:
   dest=folder/f.name
   if not dest.exists():os.link(f,dest)
  action='conditional_followup' if trig else 'cross_version_baseline' if old else 'registered_native'
  tableall.append(dict(**cfg,action=action,linked=True,ram=ram,vram=vram))
  if trig:early.append(j)
  else:todo.append(j)
 table(D/'migration_ledger.csv',tableall)
 for name,items in [('historical.queue',todo),('conditional.pending',early),('oversize.pending',huge)]:
  atomic(D/(name+'.jsonl'),lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j in items)))
 print(len(tableall),len(todo),len(early),len(huge))
if __name__=='__main__':plan()


"""Matched measured-field interventions. Originals and failed decks are immutable. No historical executor is used."""
from pathlib import Path
import sys,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
import exit_boundary as xb
import branch_audit as ba
from postbeam import read_field
from beam import BFILES,BASIS,block
D=Path(__file__).resolve().parent;U=D/'branches'
boards=('Z2177','Z1778')
def once(path,data):
 if path.is_file():assert path.read_bytes()==data
 else:atomic(path,lambda x:x.write_bytes(data))
def alter(source,path,selector,rad):
 x,y,w,z=read_field(source);h=x[1]-x[0]
 rr=np.hypot(x[None,:],y[:,None])
 mask=.5+.5*np.cos(np.pi*np.clip((rr-rad+6.)/12.,0.,1.))
 near=mask*w;far=(1.-mask)*w
 assert np.linalg.norm(w-(near+far))<3e-15*np.linalg.norm(w)
 if selector=='total':
  once(path,source.read_bytes())
 else:
  with source.open() as src:heads=[src.readline()for _ in range(4)]
  assert 'OUTPUT_AMP_PHASE_3D' in heads[2]
  u=near if selector=='source' else far
  pair=np.stack([abs(u).T,np.angle(u.T,deg=True)],axis=-1)
  def serialize(q):
   with q.open('w') as fp:fp.writelines(heads);np.savetxt(fp,pair.reshape(len(x),-1),fmt='%.13E')
  if not path.exists():atomic(path,serialize)
  xx,yy,reload,j=read_field(path)
  assert np.linalg.norm(reload-u)<1.e-10*np.linalg.norm(u)
 _,_,a,z=read_field(path)
 norm=lambda v:float(h**2*np.vdot(v,v).real)
 return dict(incident_selected_sha=sha(path),original_norm=norm(w),near_norm=norm(near),far_norm=norm(far),coherence_cross=2*h**2*np.vdot(near,far).real,selected_norm=norm(a),mask_radius=rad,mask_transition=12,selection=selector)
def plan():
 collection=[];matrix=[]
 def register(d,meta,args,prio,group,limit,mem=182):
  for name in BFILES:once(d/name,(BASIS/name).read_bytes())
  r=dict(id=d.name,**meta,design_sha=sha(d/'design.ind'),args=args)
  save(d/'branch.json',r)
  matrix.append({k:v for k,v in r.items()if not isinstance(v,dict)})
  collection.append(dict(id=d.name,lane='cpu',cmd=['bsimw32.exe',*args],cwd=d.relative_to(R).as_posix(),expects=['out.fld','out.mon','log.txt'],priority=prio+.00001*len(collection),ram=mem,threads=1,deps=[],timeout=64800,group=group,limit=limit))
 for board in boards:
  root=ba.D/ba.BOARDS[board]
  for m in read(root/'continuous_checks.csv'):
   if m['location']!='output':continue
   t=m['tier'];proj=root/t/'projection.json';q=load(proj)
   for active,code in ((True,'on'),(False,'off')):
    folder=ba.S/m[code+'_path'];previous=load(folder/'execution.json')
    assert previous['success'] and sha(folder/'out.mon')==previous['outputs']['out.mon']==m[code+'_monitor_sha']
    assert sha(folder/'design.ind')==previous['design_sha256']
    for f in BFILES:assert sha(folder/f)==sha(BASIS/f)
    d=U/f'brx_replay_{board}_{t}_{code}';d.mkdir(exist_ok=True,parents=True)
    once(d/'design.ind',(folder/'design.ind').read_bytes())
    meta=dict(board=board,tier=t,receiver=active,dx=q['dx'],dy=q['dy'],mesh=float(m['h']),dz=float(m['dz']),pad=float(m['pad']),bc='BC_STBC',start_um=0,peel_um=q['peel_um'],terminal_um=q['length_um'],end_um=q['length_um'],length_um=q['length_um'],selection='intact',kind='replay',original_execution=str(folder/'execution.json'),archive_sha=sha(folder/'execution.json'),archive_mon_sha=m[code+'_monitor_sha'],geometry_sha=sha(proj))
    register(d,meta,previous['args'],12.2 if board=='Z2177' and t=='C' else 14.4 if t=='C' else 16.1 if t=='F' else 30.1,'br_full',2)
  tests=[('C',bc,None,6000,'total',18)for bc in ('BC_STBC','BC_FTBC','edgePML40','edgePML80')]
  tests+=[('C','BC_STBC',pad,6000,'total',18) for pad in [31.5,42.]]
  tests+=[('M',bc,None,6000,'total',18)for bc in ['BC_STBC','BC_FTBC','edgePML40']]
  tests+=[('C','BC_STBC',None,6000,sel,18) for sel in ['source','other']]
  if board=='Z2177':
   tests+=[('C','BC_STBC',None,None,sel,18)for sel in ['total','source','other']]
   tests+=[('C','BC_FTBC',None,None,'total',18),('C','BC_STBC',42.,None,'total',18)]
   tests+=[('M','BC_STBC',None,None,'total',18)]
   tests+=[('C','BC_STBC',None,6000,sel,rad)for rad in [14,22]for sel in ('source','other')]
  else:
   tests+=[('C','BC_STBC',None,None,'total',18)]
  for t,bc,pad,L,selection,rad in tests:
   for active,name in [(True,'on'),(False,'off')]:
    raw,meta=xb.case(board,t,active,bc,pad)
    # Same geometry for the complementary initial fields, including the departing-core geometry.
    args=['-hide','design.ind','prefix=out','wait=0','num_threads=1',f"monitor_step_size={meta['dz']}",f"domain_min={meta['start_um']:.10f}"]
    end=meta['terminal_um'] if L is None else meta['start_um']+L
    args+=[f'domain_max={end:.10f}']
    key=f"brx_{board}_{t}_{bc}_{meta['pad']:g}_{L or 'end'}_{selection}{rad}_{name}"
    d=U/key;d.mkdir(exist_ok=True,parents=True)
    # Preserve the native three-power block. Phase diagnostics for the three receiver modes are appended.
    for n in range(3):
     raw+=block('monitor '+str(11+n),dict(pathway=2,monitor_type='MONITOR_FILE_PHASE',monitor_file=BFILES[n],monitor_tilt=1)).encode()
    once(d/'design.ind',raw)
    source=ba.S/meta['incident_path'];assert sha(source)==meta['incident_sha']
    info=alter(source,d/'incident.fld',selection,rad)
    meta.update(**info,end_um=end,length_um=end-meta['start_um'],kind='restart',archived_source=str(source),scope='causal diagnostic, never report masked or blank-subtracted power as device transfer')
    short=bool(L)
    pr=(11.13 if board=='Z2177' else 12.01) if short and t=='C' and pad is None and rad==18 else 13.9 if short else 14.98
    register(d,meta,args,pr,'br_short' if short else 'br_terminal',2 if short else 1,215)
 table(D/'branch_plan.csv',matrix)
 assert len(collection)==len({j['id'] for j in collection})
 atomic(D/'branch.queue.jsonl',lambda x:x.write_text(''.join(json.dumps(j)+'\n' for j in collection)))
 print('submitted',len(collection))
if __name__=='__main__':plan()

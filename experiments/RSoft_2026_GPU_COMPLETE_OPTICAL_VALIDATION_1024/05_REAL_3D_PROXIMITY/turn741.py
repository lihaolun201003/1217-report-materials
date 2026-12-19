"""True 741->713 projected crossing. Construct separately from each board; only 2026 execution by dispatch.
Arc intersections solved in the moving transverse plane of 741. Receiver 713 bends in the XY plane.
"""
from pathlib import Path
import sys,os,json,math,hashlib
D=Path(__file__).resolve().parent;ROOT=D.parent
sys.path.insert(0,str(ROOT/'11_BOARD_EVALUATION'))
import board_base as b
from angular_geometry import Piece
from sections import clip
from xt_turns import deck
from beam import make,exact_source,BFILES,BASIS,block
from scipy.optimize import brentq
import numpy as np
sys.path.insert(0,str(ROOT/'17_AUTOMATION'))
from record import *
T=R/'11_BOARD_EVALUATION/jobs/targets';U=D/'arc741'
def create_geometry(tag,L,step):
 v=next(t for t in read(T/'directed_14.csv') if t['source']=='741' and t['receiver']=='713' and t['board']==tag)
 table0=load(T/'routes_analytic.json')[tag];a=table0['741'];d=table0['713']
 original=b.load(tag)
 hashes=[]
 for idx,k,key in [(741,a,'source_hash'),(713,d,'receiver_hash')]:
  assert b.archive_id(tag,original[idx-1])==k['route_sha256']==v[key]
  hashes.append(k['route_sha256'])
 src=Piece(a['analytic'][int(v['piece_i'])]);rx=Piece(d['analytic'][int(v['piece_j'])])
 assert src.k==0 and abs(rx.r-15000)<1e-5
 center=float(v['source_s0_mm'])*1e3;rec=float(v['receiver_s_at_source0_mm'])*1e3
 assert src.s0<center-L/2 and src.s1>center+L/2
 def intersect(u):
  p,x,y,t,*_=src.at(np.array([center+u]))
  s=brentq(lambda q:(rx.at(np.array([q]))[0][0]-p[0])@t[0],rec-2*L,rec+2*L,xtol=1e-10)
  pr,xr,yr,tr,*_=rx.at(np.array([s]));disp=pr[0]-p[0]
  assert abs(t[0]@disp)<1e-7 and rx.s0<s<rx.s1
  return [disp@x[0],disp@y[0],u+L/2,s,1.,math.degrees(math.acos(t[0]@tr[0])),math.degrees(math.atan2(x[0]@yr[0],x[0]@xr[0]))]
 M=2*math.ceil(L/2/step)
 z=np.linspace(-L/2,L/2,M+1);points=np.array([intersect(x) for x in z])
 assert np.all(np.diff(points[:,3])>0)
 mid=np.array([intersect(x)for x in (z[1:]+z[:-1])/2])
 diff=float(np.max(np.linalg.norm(mid[:,:2]-(points[1:,:2]+points[:-1,:2])/2,axis=1)))
 assert diff<.004
 gap=float(np.linalg.norm(points[M//2,:2]))
 assert abs(gap-float(v['gap_um']))<.0003 and abs(points[M//2,5]-float(v['angle_deg']))<1e-4
 lead=[[100.,0.,0.]]+clip(a,0.,(center-L/2.)*.001)
 assert abs(sum(k[0] for k in lead)-100-center+L/2.)<1e-6
 meta=dict(case=f'{tag}_741_713_L{L}',tag=tag,source=741,receiver=713,L=L,points=points.tolist(),
  mid_plane_deviation_um=diff,source_s_um=center,receiver_s_um=rec,source_kind=v['source_kind'],passive_kind=v['receiver_primitive'],
  nominal_gap_um=float(v['gap_um']),projected_gap_um=gap,angle_deg=points[M//2,5],active_kx_um_inv=0.,active_ky_um_inv=0.,
  passive_reversed=False,step_um=L/M,route_sha256s=hashes,original_sha=sha(b.BOARDS[tag]),pre=lead,
  remaining_passive_mm=d['stats']['length_mm']-points[-1,3]*.001,active_ends_mm=(center+L/2)*.001,full_board_xt=False,
  model='forward scalar transported BPM, widths corrected per chord, tilt monitors, no twist or shear')
 return meta
def w(p,z):
 if p.is_file():assert p.read_bytes()==z
 else:atomic(p,lambda x:x.write_bytes(z))
def submit():
 js=[];index=[]
 basecmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
 variants=[('C',.35,.5,21,0,160,8),('M',.25,.25,24,0,160,8),('WA',.25,.25,24,2,160,8),
  ('pad',.25,.25,30,2,160,8),('zfine',.25,.125,24,2,160,4),('U',.20,.25,24,2,160,8),('long',.25,.25,24,2,240,8)]
 def put(key,path,cmd,expects,priority,ram,deps=None,lane='cpu',grp='short',size=2):
  j=dict(id='turn741_'+key,cwd=path.relative_to(R).as_posix(),lane=lane,cmd=cmd,expects=expects,priority=priority+.0001*len(js),ram=ram,threads=1,timeout=38000,deps=deps or [],group='turn741_'+grp,limit=size)
  js.append(j);return j['id']
 for tag in ('O2','Z1778'):
  for tier,h,dz,pad,order,L,step in variants:
   c=create_geometry(tag,L,step)
   sources=['fund']
   if tier in ('M','WA','U'):sources+=['oddY']
   if tier in ('C','WA','U'):sources+=['prefix']
   group=tag+'_'+tier
   for source in sources:
    key=group+'_'+source
    m=dict(**c,tier=tier,h=h,dz=dz,pad=pad,pade=order,launch=source)
    q=U/key;q.mkdir(parents=True,exist_ok=True);save(q/'case.json',m)
    record=dict(key=key,board=tag,tier=tier,launch=source,L_um=L,step=step,h=h,dz=dz,pad=pad,pade=order,gap_um=c['projected_gap_um'],angle_deg=c['angle_deg'],chord_error_um=c['mid_plane_deviation_um'],remaining_passive_mm=c['remaining_passive_mm'])
    priority=13.44 if tier in ('M','WA','C') else 16.5
    if source!='fund':priority+=.4
    deps=[]
    if source=='prefix':
     lead=c['pre'];plen=sum(u[0] for u in lead);ds=plen/round(plen/(1 if tier=='C' else .5))
     raw=exact_source(make(lead,dx=h,dz=ds,pad=28. if tier!='C' else 24.5,lead=0.,order=0))
     raw=raw.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
     sub=q/'pre';sub.mkdir(exist_ok=True);w(sub/'design.ind',raw)
     for f in BFILES:w(sub/f,(BASIS/f).read_bytes())
     prior=put(key+'_pre',sub,basecmd+[f'monitor_step_size={ds}'],['out.fld','out.mon'],12.65 if tier=='C' else 14.1 if tier=='WA' else 23,170,None,'cpu','prefix',2)
     sub=q/'join';sub.mkdir(exist_ok=True)
     deps=[put(key+'_join',sub,['python','../../../turn741.py','join'],['entry.json'],2.1,250,[prior],'post','join')]
     record['prefix']=prior
    for live in [True,False]:
     side='pair' if live else 'blank'
     raw=deck(c,h,dz,pad,order,live)
     if source=='prefix':raw=raw.replace(b'launch_file = basis0.dat',b'launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
     if source=='oddY':raw=raw.replace(b'launch_file = basis0.dat',b'launch_file = basis2.dat')
     for n in range(3):
      raw+=block('monitor '+str(11+n),dict(pathway=2,monitor_type='MONITOR_FILE_PHASE',monitor_file=BFILES[n],monitor_tilt=1)).encode()
     for stage in ['idx','run']:
      part=stage+'_'+side;work=q/part;work.mkdir(exist_ok=True)
      w(work/'design.ind',raw)
      for f in BFILES:w(work/f,(BASIS/f).read_bytes())
      if stage=='idx':
       indexid=put(key+'_'+part,work,basecmd+['index_profile=1',f'domain_min={L/2}',f'domain_max={L/2}','slice_display_mode=DISPLAY_CONTOURMAPXY'],['out.ipf'],priority-.08,112,deps,'cpu','index')
      else:
       job=put(key+'_'+part,work,basecmd+[f'monitor_step_size={dz}'],['out.mon','out.fld'],priority,225,[indexid]+deps,'cpu','native',3)
       record[side]=job
    index.append(record)
 table(D/'arc741_index.csv',index)
 atomic(D/'turn741.queue.jsonl',lambda p:p.write_text(''.join(json.dumps(j)+'\n' for j in js)))
 print('registered',len(index),len(js))
def join():
 from postbeam import read_field,project
 q=Path.cwd().parent;case=load(q/'case.json');src=q/'pre'
 raw=np.loadtxt(src/'out.mon',skiprows=5)
 fld=src/'out.fld';x,y,wf,z=read_field(fld);L=sum(k[0] for k in case['pre'])
 assert abs(z-L)<.1 and abs(raw[-1,0]-L)<.1 and raw.shape[1]==8 and raw[0,1]>.98 and np.isfinite(wf).all()
 check=project(fld)
 end=raw[-1];guided=float(end[[1,3,4]].sum())
 assert abs(check['file_guided']-guided)<.005
 for t in ['idx_pair','idx_blank','run_pair','run_blank']:w(q/t/'incident.fld',fld.read_bytes())
 e=dict(guided=guided,fund=end[1],oddX=end[3],oddY=end[4],input_guided=raw[0,[1,3,4]].sum(),odd_fraction=(end[3]+end[4])/guided,
 x_phase_rel_deg=end[6]-end[5],y_phase_rel_deg=end[7]-end[5],total=end[2],sha=sha(fld),entry_s_um=L-100,projection=check)
 save(Path('entry.json'),e);print(e)
if __name__=='__main__':
 if len(sys.argv)==1:submit()
 else:join()

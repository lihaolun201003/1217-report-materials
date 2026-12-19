"""Continuous native two-/three-core controls with active, blank and discretization screens."""
from pathlib import Path
import sys,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
from postbeam import read_field
import numpy as np
D=Path(__file__).resolve().parent
C=D/'cp_cache';C.mkdir(exist_ok=True)
def validate(k,d,j):
 m=load(d/'meta.json');assert m['design_sha']==sha(d/'design.ind')
 ix=k.startswith('cp_index')
 xy=d/('out.ipf'if ix else 'out.fld')
 assert sha(xy)==j['outputs'][xy.name]
 x,y,a,z=read_field(xy)
 assert np.isfinite(a).all() and len(x)>8 and len(y)>8
 def sample(dx,dy):return float(np.real(a[np.argmin(abs(y-dy)),np.argmin(abs(x-dx))]))
 cm=dict(id=k,**m,NX=len(x),NY=len(y),x0=x[0],x1=x[-1],y0=y[0],y1=y[-1],raw_sha=sha(xy))
 assert abs((x[1]-x[0])-m['h'])<1e-6 and abs((y[1]-y[0])-m['h'])<1e-6
 if ix:
  assert abs(z-m['L']/2)<.01
  q=sample(0,0);r=sample(m['dx'],m['dy']);t=sample(-m['dx'],-m['dy']) if m['third'] else None
  assert abs(q-1.5065)<2e-5 and abs(r-(1.5065 if m['live'] else 1.5))<2e-5
  if t is not None:assert abs(t-r)<2.e-5
  return dict(**cm,source_n=q,receiver_n=r,receiver2_n=t)
 assert sha(d/'out.mon')==j['outputs']['out.mon']
 with (d/'out.mon').open() as f:
  header=[f.readline().strip()for _ in range(5)]
  arr=np.loadtxt(f)
 assert arr.shape[1]==(17 if m['third']else 14),arr.shape
 assert np.all(np.diff(arr[:,0])>0) and np.isfinite(arr).all() and abs(arr[-1,0]-m['L'])<.01 and abs(z-m['L'])<.01
 inp=arr[0,4 if m['input']=='Y' else 1]
 # Never replace a measured blank with zero. Save exact traces in the working tree.
 points=[]
 for length in [100,250,500,1000,2000,5000,5750,6250,6750,10000,20000,30000,50000,75000,100000]:
  if length>m['L']+.01:continue
  j0=np.argmin(abs(arr[:,0]-length));assert abs(arr[j0,0]-length)<.01
  win=(arr[:,0]>=length-25)&(arr[:,0]<=length)
  p=arr[:,8:11].sum(axis=1)/inp
  p3=arr[j0,11:14].sum()/inp if m['third']else None
  v=dict(L_um=length,p=p[j0],p3=p3,p0=arr[j0,8]/inp,px=arr[j0,9]/inp,py=arr[j0,10]/inp,p_peak=max(p[:j0+1]),p_span=np.ptp(p[win]),p_last_max=max(p[win]),source_fund=arr[j0,1]/inp,source_X=arr[j0,3]/inp,source_Y=arr[j0,4]/inp,window=arr[j0,2],receiver_phase_deg=arr[j0,-3:].tolist(),source_phase_deg=arr[j0,5:8].tolist())
  if p3 is not None:v['mirror_power_diff_db']=db(p[j0]/p3) if p3>0 else None
  points.append(v)
 return dict(**cm,launch_measured=inp,launch_window=arr[0,2],incident_pass=bool(.98<inp/arr[0,2]<1.02),delivered=j['elapsed'],trace=points,mon_sha=sha(d/'out.mon'),phi_declared=header[2].count('FILE_PHASE'))
def main():
 idx=[];runs=[];bad=[];observations=[];status=[];bank={}
 targets=[item for item in jobs('cp_%') if item[0].startswith(('cp_run_','cp_index_'))]
 for k,d,j in targets:
  try:
   f=C/(k+'.json')
   if not f.exists() or f.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(f,validate(k,d,j))
   a=load(f)
   if k.startswith('cp_index'):
    idx.append(a);status.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=D.name+'/index_checks.csv',reason='中心、接收点、空白和网格核验。'));continue
   runs.append({q:v for q,v in a.items()if q!='trace'});bank.setdefault(k.rsplit('_',1)[0],{})[a['live']]=a
  except Exception as error:traceback.print_exc();bad.append([k,repr(error)])
 for code,w in bank.items():
  if len(w)!=2:continue
  a,b=w[True],w[False]
  assert all(a[key]==b[key]for key in ['NX','NY','source_sha','L','tier','h','x0','x1','y0','y1','dx','dy','input','third'])
  valid=True
  for i,j in zip(a['trace'],b['trace']):
   assert i['L_um']==j['L_um']
   noise=max(i['p_span'],j['p_last_max']);gap=db(i['p']/noise) if noise>0 else None
   good=bool(gap is not None and gap>=10. and a['incident_pass'] and b['incident_pass'])
   if i['L_um']==a['L']:valid=good
   observations.append(dict(id=code,tier=a['tier'],input=a['input'],dx=a['dx'],dy=a['dy'],distance=math.hypot(a['dx'],a['dy']),L_total=a['L'],third=a['third'],launch=a['launch_measured'],**i,active_db=db(i['p']),blank_db=db(j['p']),noise_db=db(noise),margin_db=gap,whole_blank_db=db(j['p_peak']),whole_path_margin=db(i['p']/j['p_peak']) if j['p_peak']>0 else None,screened_local_db=db(i['p']) if good else None,status='PARTIALLY_VALIDATED' if good else 'UNRESOLVED',accepted_absolute=False,active_hash=a['mon_sha'],blank_hash=b['mon_sha']))
  for key in [a['id'],b['id']]:
   status.append(dict(id=key,status='PARTIALLY_VALIDATED' if valid else 'UNRESOLVED',evidence=D.name+'/parallel_native.csv',reason='原生双芯或三芯标量连续传播，末 25 μm 的控制背景与变化取大，末端判定。'))
 table(D/'parallel_native.csv',observations);table(D/'parallel_individual.csv',runs);table(D/'index_checks.csv',idx);table(D/'cp.science.csv',status)
 save(D/'cp_checks.json',dict(n=len(targets),index=len(idx),propagated=len(runs),observations=len(observations),bad=bad))
 print(len(targets),len(idx),len(runs),len(observations),bad)
 assert not bad
if __name__=='__main__':main()


"""741→713 measurements. Original z profiles and complex receiving projections are never reset."""
from pathlib import Path
import sys,traceback,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
from postbeam import read_field,BFILES,BASIS
from scipy.interpolate import RegularGridInterpolator
import numpy as np
D=Path(__file__).resolve().parent;U=D/'arc741';C=D/'arc741_cache';C.mkdir(exist_ok=True)
def project(fld,c):
 x,y,u,z=read_field(fld);p=np.array(c['points'])
 assert abs(z-c['L'])<.05
 dx,dy=p[-1,:2];s=(p[-1,:2]-p[-2,:2])/(p[-1,2]-p[-2,2])
 cos=1/math.sqrt(1+np.dot(s,s));q=s/np.linalg.norm(s)
 XX,YY=np.meshgrid(x-dx,y-dy)
 a=(XX*q[0]+YY*q[1])*(1-cos)
 X,Y=XX-a*q[0],YY-a*q[1];area=(x[1]-x[0])*(y[1]-y[0])
 basis=[]
 for file in BFILES:
  xx,yy,w,_=read_field(BASIS/file)
  basis.append(RegularGridInterpolator((yy,xx),w,bounds_error=False,fill_value=0)((Y,X)).ravel())
 w=np.array(basis)*math.sqrt(cos)
 G=w.conj()@w.T*area;lam,M=np.linalg.eigh(G)
 assert min(lam)>.70
 Q=(M/np.sqrt(lam))@M.conj().T@w
 assert np.linalg.norm(Q.conj()@Q.T*area-np.eye(3))<1.e-8
 res=dict(gram_dev=np.max(abs(G-np.eye(3))),field_integral=float(np.vdot(u,u).real*area),end_tilt_deg=math.degrees(math.acos(cos)))
 for sig,key in [(1,'along'),(-1,'against'),(0,'no_phase')]:
  v=u*np.exp(-1j*sig*(2*np.pi*1.503/1.31)*cos*(s[0]*XX+s[1]*YY))
  c0=Q.conj()@v.ravel()*area
  res[key+'_guide']=float(np.vdot(c0,c0).real)
  res[key+'_fund']=float(abs(c0[0])**2)
 return res
def one(k,d,j):
 c=load(d.parent/'case.json');pair=d.name.endswith('_pair')
 if c['launch']=='prefix':
  entry=load(d.parent/'join/entry.json')
  assert entry['sha']==sha(d/'incident.fld')
 m=dict(id=k,device=c['tag'],launch=c['launch'],tier=c['tier'],gap_um=c['projected_gap_um'],angle_deg=c['angle_deg'],pair=pair,pade=c['pade'],h=c['h'],dz=c['dz'],L=c['L'],pad=c['pad'],pitch=c['step_um'],sha_ind=sha(d/'design.ind'))
 if d.name.startswith('idx'):
  x,y,v,z=read_field(d/'out.ipf')
  assert sha(d/'out.ipf')==j['outputs']['out.ipf']
  offset=c['points'][len(c['points'])//2]
  def at(a,b):return float(np.real(v[np.argmin(abs(y-b)),np.argmin(abs(x-a))]))
  n0=at(0.,0.);n1=at(offset[0],offset[1]);ok=abs(n0-1.5065)<2e-5 and abs(n1-(1.5065 if pair else 1.5))<2e-5
  assert abs(z-c['L']/2)<.002 and ok
  return dict(**m,sha_slice=j['outputs']['out.ipf'],source_n=n0,target_n=n1,xy_plane_z_um=z)
 r=np.loadtxt(d/'out.mon',skiprows=5)
 assert sha(d/'out.mon')==j['outputs']['out.mon'] and sha(d/'out.fld')==j['outputs']['out.fld']
 assert r.shape[1]==14 and np.isfinite(r).all() and np.all(np.diff(r[:,0])>0) and abs(r[-1,0]-c['L'])<.01
 guided=r[0,[1,3,4]].sum();scale=1/guided
 good=r[0,(1 if c['launch']=='fund' else 4)]>.98
 if c['launch']=='prefix':
  scale=entry['total']/r[0,2]/entry['input_guided']
  loss_db=abs(db(guided*entry['total']/r[0,2]/entry['guided']))
  src=np.loadtxt(d.parent/'pre/out.mon',skiprows=5)[-1]
  def rel(v):
   return (np.sqrt(v[[1,3,4]]/v[[1,3,4]].sum())*np.exp(1j*np.deg2rad(v[5:8]-v[5])))
  seam=float(np.linalg.norm(rel(src)-rel(r[0])))
  good=loss_db<=.005 and seam<.01
  m.update(input_seam_db=loss_db,modal_seam_L2=seam,pre_s_um=entry['entry_s_um'],incident_sha=entry['sha'])
 p=project(d/'out.fld',c);scaled=p['along_guide']*scale
 return dict(**m,sha_mon=sha(d/'out.mon'),sha_field=sha(d/'out.fld'),guide_in=guided,source_odd_fraction=r[0,[3,4]].sum()/guided,scale=scale,incident_pass=bool(good),
   through_fund=r[-1,1]*scale,through_three=r[-1,[1,3,4]].sum()*scale,receiver_fund=r[-1,8]*scale,receiver_three=r[-1,8:11].sum()*scale,
   independent_receiver=scaled,**p)
def frac(a,b):return db(a/b) if b>0 and a>0 else None
def main():
 slices=[];vals=[];pairs=[];status=[];bad=[];bank={}
 for k,d,j in jobs('turn741_%'):
  if not d.name.startswith(('run_','idx_')):continue
  try:
   out=C/(k+'.json')
   if not out.is_file() or out.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(out,one(k,d,j))
   m=load(out)
   if d.name.startswith('idx_'):
    slices.append(m);status.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=D.name+'/arc741_slices.csv',reason='原生中面芯层和空白对照折射率检查。'))
   else:
    vals.append(m);bank.setdefault(d.parent.name,{})[m['pair']]=(m,d)
  except Exception as ex:
   bad.append((k,repr(ex)));traceback.print_exc()
 for key,u in bank.items():
  if len(u)!=2:continue
  try:
   (m,d),(n,b)=u[True],u[False];v=np.loadtxt(d/'out.mon',skiprows=5);w=np.loadtxt(b/'out.mon',skiprows=5)
   assert np.array_equal(v[:,0],w[:,0])
   x=v[:,8:11].sum(axis=1)*m['scale'];y=w[:,8:11].sum(axis=1)*n['scale']
   tail=v[:,0]>=(m['L']-min(25.,m['L']*.1))
   peak=int(np.argmax(x))
   signal=x[-1];noise=max(y[tail].max(),np.ptp(x[tail]),np.ptp(y[tail]))
   gap=frac(signal,noise);disparity=frac(m['independent_receiver'],signal)
   ok=bool(m['incident_pass'] and n['incident_pass'] and gap is not None and gap>=10 and disparity is not None and abs(disparity)<=1)
   verdict='PARTIALLY_VALIDATED' if ok else 'UNRESOLVED'
   pairs.append(dict(key=key,board=m['device'],tier=m['tier'],launch=m['launch'],L_um=m['L'],angle=m['angle_deg'],gap=m['gap_um'],pade=m['pade'],
     source_odd=m['source_odd_fraction'],input_ok=bool(m['incident_pass'] and n['incident_pass']),through_loss_diff=-frac(m['through_three'],n['through_three']) if min(m['through_three'],n['through_three'])>0 else None,
     raw_db=db(signal),blank_db=db(y[-1]),observed_floor_db=db(noise),margin_db=gap,projection_delta_db=disparity,
     peak_db=db(x[peak]),peak_z_um=v[peak,0],blank_at_peak_db=db(y[peak]),path_max_blank_db=db(y.max()),peak_vs_max_blank_db=frac(x[peak],y.max()),terminal_candidate_db=db(signal) if ok else None,
     status=verdict,relative_only=True,absolute_board_db=None,active_id=m['id'],blank_id=n['id']))
   for t in (m,n):status.append(dict(id=t['id'],status=verdict,evidence=D.name+'/arc741_pairs.csv',reason='前向标量短段。接收端匹配空白、幅相和独立投影，不代表整路串扰。'))
  except Exception as ex:bad.append([key,repr(ex)]);traceback.print_exc()
 table(D/'arc741_slices.csv',slices);table(D/'arc741_native.csv',vals);table(D/'arc741_pairs.csv',pairs);table(D/'arc741.science.csv',status)
 save(D/'arc741_checks.json',dict(slices=len(slices),runs=len(vals),paired=len(pairs),errors=bad))
 print(len(vals),len(pairs),bad);assert not bad
if __name__=='__main__':main()

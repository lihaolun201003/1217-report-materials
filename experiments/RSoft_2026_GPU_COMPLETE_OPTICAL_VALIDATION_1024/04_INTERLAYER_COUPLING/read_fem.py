"""Full-vector localization by axial flux, degenerate subspaces and quantization limits.
Differentiate polarization, localization and supermode splitting; do not subtract sorted eigenvalues."""
from pathlib import Path
import sys,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
from numpy.linalg import norm,svd,eigh
sys.path.insert(0,str(V/'scripts'))
from fem_power import fields,K
from fem_incident import gauges,polar
D=Path(__file__).resolve().parent; C=D/'fem_derived';C.mkdir(exist_ok=True)
lengths=[.1,.25,.5,1,2,5,5.75,6.75,10,20,22.61,30,50,75,100,108.75]
def basis(E,H,x,y,m,n,odd):
 N=len(E);k=N//2
 a=E.reshape(N,-1);b=H.reshape(N,-1)
 def metric(w):
  g=(E*w).reshape(N,-1)@b.T;return .5*(g+g.T)
 G=metric(1);g,U=eigh(G)
 assert g.min()>1e-5
 T=(U*g**-.5)@U.T;IT=(U*g**.5)@U.T
 dx,dy=m['dx'],m['dy'];y=y-m.get('offset',0.)
 rr=math.hypot(dx,dy)
 dist=(dx*x[None,:]+dy*y[:,None])/rr
 score=dist<-1.e-8;lev,Vv=eigh(T@metric(score+.5*(abs(dist)<=1.e-8))@T)
 P=Vv[:,k:];Q=Vv[:,:k]
 def reference(A,sgn):
  tx=x[None,:]-sgn*dx*.5;ty=y[:,None]-sgn*dy*.5
  root=[p((ty,tx)).ravel() for p in gauges()] if odd else [np.exp(-(tx**2+ty**2)/17.).ravel()]
  refs=np.kron(np.eye(2),np.stack([v/norm(v) for v in root]))
  r=A.T@T@a
  rot,s=polar((r/norm(r,axis=1)[:,None])@refs.T)
  return A@rot,s
 P,L1=reference(P,-1);Q,L2=reference(Q,1)
 delta=K*(n-n.mean())
 sv=svd(Q.T@(delta[:,None]*P),compute_uv=False)
 stats=dict(gram_defect=max(abs(g-1)),site_leak=max(lev[k-1],1-lev[k]),reference_overlap=min(min(L1),min(L2)),same_family_norm=norm(Q.T@P),n_modes=N,largest_k=sv[0],smallest_k=sv[-1])
 widths=svd(Q.T@(delta[:,None]*P),compute_uv=False)
 def calc(L):
  phase=np.exp(1j*L*delta)
  kernel=Q.T@(phase[:,None]*P)
  measured=Q.T@IT@(phase[:,None]*(T@P))
  refl=P.T@(phase[:,None]*Q)
  retain=P.T@(phase[:,None]*P)
  diag=np.sum(abs(kernel)**2,axis=0)
  err=norm(kernel.T-refl)
  close=norm(kernel.conj().T@kernel+retain.conj().T@retain-np.eye(k))
  assert close<1e-10 and err<1e-10
  sigma=svd(kernel,compute_uv=False)
  floor=.5e-9*L*K
  choice=norm(kernel-measured,ord=2)
  noise=max(floor,choice,err,1e-15)
  resolved=sigma[0]>=math.sqrt(10)*noise
  ok=bool(stats['site_leak']<.01 and stats['gram_defect']<.01 and stats['reference_overlap']>.9)
  q=dict(length_mm=L/1e3,transfer_linear_candidate=sigma[0]**2,quantization_dB=db(floor**2),diagnostic_floor_dB=db(noise**2),candidate_margin_dB=db((sigma[0]/noise)**2),basis_diff_amp=choice,unitary_defect=close,reciprocity_defect=err,localization_pass=ok,display_pass=bool(resolved),conditional_odd_or_fund_max_dB=db(sigma[0]**2) if resolved and ok else None,status='PARTIALLY_VALIDATED' if resolved and ok else 'UNRESOLVED',accepted_absolute=False)
  labels=['Ex_X','Ex_Y','Ey_X','Ey_Y'] if odd else ['Ex','Ey']
  for name,p in zip(labels,diag):q[name+'_db']=db(p) if ok and p>=noise**2*10 else None
  return kernel,q
 return stats,calc,dict(P=P,Q=Q,G=G,neff=n,delta=delta,T=T,singular=widths)
def one(k,d,j):
 m=load(d/'meta.json');a=np.loadtxt(d/'out.nef')
 assert np.isfinite(a).all() and a.ndim==2 and a.shape[1]==3 and np.all(a[:,0]==np.arange(len(a)))
 assert j['outputs']['out.nef']==sha(d/'out.nef')
 text=(d/'log.txt').read_text(errors='replace')
 n=a[:,1];pair=bool(m['dx'] or m['dy'])
 common=dict(id=k,dx=m['dx'],dy=m['dy'],distance=math.hypot(m['dx'],m['dy']),width=m.get('width',7),h=m['h'],pad=m['pad'],order=m['order'],precision=m['precision'],guided_count=int(np.sum(n>1.5)),mode_request=m['n'],returned=len(a),neff_max=n[0],neff_min=n[-1],elapsed=j['elapsed'],peak_mib=j.get('max_rss_mib'),sha_nef=j['outputs']['out.nef'],sha_ind=j['inputs']['design.ind'])
 rows=[];modes=[];segments=[];model={};issues=[]
 for q,ni in enumerate(n):
  modes.append(dict(id=k,mode=q,neff=ni,imag=a[q,2],above_clad=bool(ni>1.5),vector_6files=all((d/f'out_{tag}.m{q:02d}').is_file() for tag in ('ex','ey','ez','hx','hy','hz'))))
 if pair:
  for band,ids in [('fundamental',np.arange(4)),('higher',np.arange(4,12))]:
   if len(n)<=ids[-1] or min(n[ids])<=1.5 or max(abs(a[ids,2]))>1e-8:
    issues.append(band+' truncated or leaky family');continue
   try:
    x,y,E,H,dx=fields(d,n,ids)
    stat,calc,state=basis(E,H,x,y,m,n[ids],band=='higher')
    for key,val in state.items():model[band+'_'+key]=val
    for L in lengths:
     T,w=calc(L*1e3)
     rows.append(dict(**common,band=band,**stat,**dx,**w))
    segments.append(dict(**common,band=band,**stat,**dx))
   except Exception as exc:
    traceback.print_exc();issues.append(band+' '+type(exc).__name__+' '+str(exc))
 if model:np.savez_compressed(C/(k+'.npz'),**model)
 return dict(key=k,summary=dict(**common,issues='|'.join(issues)),modes=modes,table=rows,manifold=segments)
def run():
 items=[];status=[];bad=[]
 targets=list(jobs('fem_%'))
 for k,d,j in targets:
  try:
   dest=C/(k+'.json')
   if not dest.exists() or dest.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(dest,one(k,d,j))
   a=load(dest)
   assert a['summary']['sha_nef']==j['outputs']['out.nef']
   items.append(a)
   s=a['summary']
   if s['issues']:bad.append([k,s['issues']])
   status.append(dict(id=k,status='PARTIALLY_VALIDATED' if not s['issues'] else 'UNRESOLVED',evidence='04_INTERLAYER_COUPLING/manifolds.csv' if s['distance'] else '04_INTERLAYER_COUPLING/neff.csv',reason=s['issues'] or '按简并模组局域化。显示精度、网格、窗口、实际激励须另检。'))
  except Exception as ex:traceback.print_exc();bad.append([k,repr(ex)])
 for name,tag in [('manifolds','manifold'),('fem_sections','table'),('neff','modes')]:
  table(D/(name+'.csv'),[row for a in items for row in a[tag]])
 table(D/'fem_cases.csv',[a['summary'] for a in items]);table(D/'fem.science.csv',status)
 save(D/'fem_checks.json',dict(n=len(items),issues=bad));print(len(items),bad)
 assert len(items)==len(targets),bad
if __name__=='__main__':run()


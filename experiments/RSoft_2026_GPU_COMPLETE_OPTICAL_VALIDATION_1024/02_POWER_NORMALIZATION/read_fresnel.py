"""Analytic tests of the power and direction estimators on a flat, normally incident interface.
Continuum r=(n1-n2)/(n1+n2). A dielectric step with E on a centered mixed cell instead yields
r0=(sin(theta1)-sin(theta2))/(sin(theta1)+sin(theta2)) from the discrete three-point equation.
A between-cell step has r1/2=sin((theta1-theta2)/2)/sin((theta1+theta2)/2).
Neither diagnostic replaces the physical continuum target. No measured curve is fitted to r.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from yee import *
def delta(a,b):return a-b if a is not None and b is not None else None
def test(k,d,j):
 m=load(d/'meta.json');dt=timestep(d);h=m['h'];src=m['source_z']
 assert sha(d/'design.ind')==m['design_sha'] and sha(d/'out.tmn')==j['outputs']['out.tmn']
 if m['backend']=='gpu':assert 'Using GPU Enabled Code'in (d/'log.txt').read_text()
 t,w0=twindows(d,m['ct'],m['window']);q=[];eps=1.e-16
 i=m['pol'];g1=theta(h,dt,m['n1']);g2=theta(h,dt,m['n2'])
 r0=(np.sin(g1)-np.sin(g2))/(np.sin(g1)+np.sin(g2))
 rh=np.sin((g1-g2)/2)/np.sin((g1+g2)/2)
 r=(m['n1']-m['n2'])/(m['n1']+m['n2'])
 incident=[];trans=[]
 for p in m['probes']:
  z=p['z'];m1=z<m['face'];n=m['n1'] if m1 else m['n2']
  x,y,V,_=tangent(d,p['field'],0,False,i);E=V[i];H=V[3-i]*(1 if i==0 else -1)
  tt=g1 if m1 else g2;offset=(z-m['zmin'])/h;fe=w(offset,tt);fh=temporal(dt)*w(offset-.5,tt)
  obs=np.array([[fe,fe.conj()],[fh,-fh.conj()]])
  ev=np.mean(E);hv=np.mean(H)/n;zz=(z-m['face'])*tt/h
  f,b=np.linalg.solve(obs,[ev,hv])*np.array([np.exp(-1j*zz),np.exp(1j*zz)])
  rawf,rawb=(ev+hv)/2,(ev-hv)/2
  scalar=.5*w0[0][p['net']];dft=g.integrate(g.flux(V),x,y)
  tail=[win[p['net']]for win in w0]
  assert abs(ev)>eps and np.isfinite(V).all()
  (incident if m1 else trans).append((zz,fe,fh,ev,hv,f,b))
  q.append(dict(id=k,z=z,n=n,field=p['field'],flux=p['net'],phase_offset=offset%1,h=h,dt=dt,plane_uniform_rms=float(norm(E-ev)/norm(E)),cross_pol_L2=norm(V[1-i])/norm(E),native_mean=scalar,flux_DFT=dft,raw_ratio=scalar/dft if dft else None,
    pow_range_db=10*np.ptp(np.log10(tail))if min(tail)>0 else None,raw_R_dB=db(abs(rawb/rawf)**2),corrected_R_dB=db(abs(b/f)**2),F0_re=f.real,F0_im=f.imag,B0_re=b.real,B0_im=b.imag,eta_cond=np.linalg.cond(obs)))
 def fits(data):
  z,e,b0,E,H,F,B=(np.asarray(a) for a in zip(*data))
  p0=e*np.exp(1j*z);p1=b0*np.exp(1j*z)
  def solve(p,y,z):
   A=np.column_stack([p,z*p.conj()]);c=np.linalg.lstsq(A,y,rcond=None)[0]
   return c,float(norm(A@c-y)/norm(y))
  ce,re=solve(p0,E,1);ch,rh=solve(p1,H,-1)
  return np.mean(F),np.mean(B),ce,ch,re,rh,np.std(F),np.std(B)
 a,b,ce,ch,eerr,herr,sf,sb=fits(incident)
 f,t0,*_=fits(trans)
 R0=abs(b/a)**2;T0=m['n2']/m['n1']*abs(f/a)**2
 z0=[row for row in q if row['z']<m['face']];dB=db(R0)
 s=dict(id=k,tag=m['tag'],requested_precision=m['fp'],backend=m['backend'],pol=i,ct=m['ct'],pml=m['pml'],phase_face=m['face']/h,delta=m['delta'],h=h,dt=dt,n1=m['n1'],n2=m['n2'],incident_magnitude=abs(a),
   backward_external_fraction=abs(w0[0][m['rear']]/w0[0][m['probes'][0]['net']]),F_spread=sf,R_amplitude_spread=sb,analytic_R=r*r,analytic_db=db(r*r),centered_E_db=db(r0*r0),between_E_db=db(rh*rh),
   R_complex_re=(b/a).real,R_complex_im=(b/a).imag,R_ratio=R0,corrected_R_db=dB,raw_R_median_db=np.median([row['raw_R_dB'] for row in z0 if row['raw_R_dB']is not None]),Eonly_R_db=db(abs(ce[1]/ce[0])**2),Honly_R_db=db(abs(ch[1]/ch[0])**2),Eonly_residual=eerr,Honly_residual=herr,
   T_ratio=T0,continuum_balance_defect=T0+R0-1,discrete_balance_defect=T0*np.cos(g2/2)/np.cos(g1/2)+R0-1,post_backward_db=db(abs(t0/f)**2),analytic_delta_db=delta(dB,db(r*r)),center_delta_db=delta(dB,db(r0*r0)),between_delta_db=delta(dB,db(rh*rh)),
   field_uniformity=max(row['plane_uniform_rms']for row in q),cross_L2=max(row['cross_pol_L2']for row in q),flux_ratio_median=float(np.median([row['raw_ratio']for row in q])),port_max_dev_db=max([abs(row['corrected_R_dB']-dB)for row in z0 if row['corrected_R_dB']is not None and dB is not None],default=None),scope='instrument check only, planar media and normal incidence')
 assert all(math.isfinite(u) for u in s.values()if isinstance(u,float))
 return s,q
def run():
 z=[];signals=[];judgements=[]
 for k,d,j in jobs('pw_v2_%'):
  f=P/'fresnel_fit'/(k+'.json')
  if not f.exists()or f.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(f,test(k,d,j))
  row,vals=load(f);z.append(row);signals+=vals
 blanks={(t['tag'],t['h'],t['backend'],t['pol'],t['requested_precision']):t for t in z if t['delta']==0}
 for t in z:
  b=blanks.get((t['tag'],t['h'],t['backend'],t['pol'],t['requested_precision']));r=t['corrected_R_db']
  t['null_floor_db']=b['corrected_R_db'] if b else None;t['margin_db']=delta(r,t['null_floor_db']) if t['delta']>0 else None
  method=max([abs(t[k]-r)for k in ['Eonly_R_db','Honly_R_db'] if r is not None and t[k]is not None],default=None)
  t['isolated_fit_delta_db']=method
  stable=t['field_uniformity']<1e-3 and abs(t['incident_magnitude']-1)<.1
  measurable=t['margin_db'] is not None and t['margin_db']>=10 and method is not None and method<=1 and t['port_max_dev_db'] is not None and t['port_max_dev_db']<=1
  t['verdict']='UNCONVERGED' if not stable else 'PARTIALLY_VALIDATED' if t['delta']==0 else 'UNRESOLVED' if not measurable else 'PARTIALLY_VALIDATED' if abs(t['analytic_delta_db'])<=1 else 'UNCONVERGED'
  judgements.append(dict(id=t['id'],status=t['verdict'],reason='法向平面介质的测量链对照，独立电场/磁场拟合，无导模外推',evidence='02_POWER_NORMALIZATION/fresnel_summary.csv'))
 table(P/'fresnel_summary.csv',z);table(P/'fresnel_phasors.csv',signals);table(P/'fresnel.science.csv',judgements)
 pilots=[t for t in z if t['h']==.12 and t['tag']=='normal' and t['delta'] in (0.,.0065,.15)]
 ok=bool(len(pilots)==3 and all(t['field_uniformity']<1.e-3 and abs(t['incident_magnitude']-1)<.1 and t['backward_external_fraction']<.1 for t in pilots) and all(t['corrected_R_db'] is not None and (t['corrected_R_db']<-45 if t['delta']==0 else abs(t['analytic_delta_db'])<6 if t['delta']==.15 else t['margin_db']>=5)for t in pilots))
 g=P/'fresnel_expanded.queue.jsonl'
 if ok and not g.is_file():
  data=(P/'fresnel_v2.reserve.jsonl').read_text()
  for line in data.splitlines():
   d=R/json.loads(line)['cwd'];assert sha(d/'design.ind')==load(d/'meta.json')['design_sha']
  atomic(g,lambda a:a.write_text(data))
 save(P/'fresnel_gate.json',dict(n=len(z),pilot=ok,released=g.is_file()))
 print('normal incidence',len(z),ok)
if __name__=='__main__':run()


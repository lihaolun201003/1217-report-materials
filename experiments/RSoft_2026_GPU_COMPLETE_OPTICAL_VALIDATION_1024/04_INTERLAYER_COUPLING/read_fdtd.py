"""A finite-aperture joint two-site, two-direction 2026 FullWAVE analysis.
Blank arms retain exactly the same test templates. Never difference intensities.
Power of each isolated site is reported separately from cross terms and raw total flux.
"""
from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'02_POWER_NORMALIZATION'))
from yee import *
U=D/'fdtd'
@lru_cache(maxsize=2)
def templates():
 v,h=ref(7,'native2026')
 for f in v:f.bounds_error=False;f.fill_value=0.
 return v,h
def calc(a,M):return float((a.conj()@M@a).real)
class Joint:
 def __init__(self,x,y,d):
  self.w=g.weights(x,y);self.x=x;self.y=y
  xx,yy=np.meshgrid(x,y);a=[]
  v,h=templates()
  for xc in [-d/2,d/2]:
   grid=np.column_stack((yy.ravel(),xx.ravel()-xc))
   a+=[f(grid).T for f in v]
  self.pos=np.stack(a);self.F=g.form(self.pos,self.pos,self.w)
  self.eig=np.linalg.eigvalsh(self.F)
  assert self.eig.min()>0.01
  self.fwd=np.concatenate((self.pos,self.pos.conj()*np.array([1,1,-1,-1])[None,:,None]))
  self.G=g.form(self.fwd,self.fwd,self.w)
  self.coupling=np.linalg.norm(self.F[:6,6:],2)
  self.wt=(np.sqrt(self.w)*np.array([1,1,1/1.5,1/1.5])[:,None]).ravel()
 def observable(self,h,dt,offset):
  t=theta(h,dt,np.tile(neffs(7),2));e=w(offset,t);m=temporal(dt)*w(offset-.5,t)
  co=np.column_stack([e,e,m,m])
  return self.fwd*np.concatenate((co,co.conj()))[:,:,None]
 def coeffs(self,c):
  values={}
  for j,name in enumerate(['a','b','ar','br']):
   sl=slice(6*j,6*j+6);Q=self.G[sl,sl]*(1 if j<2 else -1)
   v=c[sl];p=calc(v,Q);r=np.linalg.solve(Q[:2,:2],Q[:2]@v)
   values[name]=p;values[name+'_fund']=calc(r,Q[:2,:2])
   values[name+'_odd']=p-values[name+'_fund']
  values['positive']=calc(c[:12],self.F)
  values['cross_AB']=values['positive']-values['a']-values['b']
  values['net_guided']=calc(c,self.G)
  return values
 def fit(self,V,obs):
  m=V.reshape(1,4,-1)
  W=self.w;gram=g.form(obs,obs,W);p=g.form(obs,m,W).ravel()
  c=np.linalg.solve(gram,p);v=self.coeffs(c)
  M=obs.reshape(24,-1)*self.wt;Y=V.ravel()*self.wt
  q=np.linalg.solve(M.conj()@M.T,M.conj()@Y)
  alt=self.coeffs(q)
  res=m-(c@obs.reshape(24,-1)).reshape(1,4,-1)
  unmodelled=g.form(res,res,W).item().real
  native=g.form(m,m,W).item().real
  check=native-calc(c,gram)-unmodelled
  assert abs(check)<max(1.e-10,abs(native)*1.e-8)
  # Deliberately omit arm A in a single-arm diagnostic for overlap bias.
  ix=[*range(6,12),*range(18,24)]
  b0=np.linalg.solve(gram[np.ix_(ix,ix)],p[ix])
  naive=calc(b0[:6],self.F[6:,6:])
  return dict(v,**{f'{k}_ls':s for k,s in alt.items()},isolated_B_only=naive,
   observed_net=native,observed_residual=unmodelled,observed_check=check,
   cond=float(np.linalg.cond(gram)),min_eig=self.eig.min(),max_eig=self.eig.max(),site_overlap=self.coupling,
   residual_l2=norm(res.ravel()*self.wt)/norm(Y),residual_l2_ls=norm(Y-q@M)/norm(Y),
   coeff=ri(c),coeff_ls=ri(q))
def case(k,d,j):
 m=load(d/'meta.json');h=m['h'];dt=timestep(d);res=[];B=None
 assert m['design_sha']==sha(d/'design.ind')
 timepoints,win=twindows(d,m['ct'])
 for row in m['planes']:
  x,y,V,par=tangent(d,row['field'],0,m['half'],m['pol'])
  if B is None:B=Joint(x,y,m['d'])
  else:assert np.array_equal(x,B.x) and np.array_equal(y,B.y)
  assert max(abs(x[0]+m['d']/2+m['aperture']),abs(y[0]+m['aperture']))<h*1.5,(x[0],y[0])
  u=(row['z']-m['domain_min'])/h
  a=B.fit(V,B.observable(h,dt,u))
  native=[q[row['flux']]for q in win]
  res.append(dict(id=k,tag=m['tag'],h=h,dt=dt,d_um=m['d'],mode=m['incident'],half=m['half'],active=m['active'],
   z_um=row['z'],from_launch=row['z']-m['source_z'],nx=len(x),ny=len(y),xmin=x[0],xmax=x[-1],ymin=y[0],ymax=y[-1],parity=par,
   native_power=native[0],window_span_dB=10*np.ptp(np.log10(native)) if min(native)>0 else None,
   rear_native=win[0][m['rear']],**a))
 for v in res:
  for k0 in ['b','b_fund','b_odd','b_ls','isolated_B_only']:
   v[k0+'_over_in_dB']=db(ratio(v[k0],res[0]['a_ls' if k0=='b_ls' else 'a']))
  v['source_odd_fraction']=res[0]['a_odd']/res[0]['a']
  v['source_odd_LS']=res[0]['a_odd_ls']/res[0]['a_ls']
  v['A_IL_dB']=il(v['a'],res[0]['a'])
 return res
def compare(active,blank):
 out=[]
 assert len(active)==len(blank)
 for b,a in zip(blank,active):
  assert all(b[k]==a[k]for k in ['nx','ny','xmin','ymin','z_um','mode','tag','d_um','h','half'])
  d={k:a[k]for k in ['tag','d_um','h','mode','half','z_um','from_launch','site_overlap','cross_AB','source_odd_fraction','cond','A_IL_dB','window_span_dB']}
  d.update(on=a['id'],off=b['id'])
  for p,k in [('all','b'),('fund','b_fund'),('higher','b_odd'),('LS','b_ls'),('naive','isolated_B_only')]:
   l=a[k+'_over_in_dB'];r=b[k+'_over_in_dB']
   d[p+'_raw_dB']=l;d[p+'_blank_dB']=r
   d[p+'_margin_dB']=l-r if l is not None and r is not None else None
  d['projection_delta_dB']=abs(d['all_raw_dB']-d['LS_raw_dB']) if d['all_raw_dB'] is not None and d['LS_raw_dB'] is not None else None
  d['signal_screen']=bool(all(d[k] is not None and d[k]>=10 for k in ['all_margin_dB','LS_margin_dB']) and d['projection_delta_dB']<=1)
  d['status']='PARTIALLY_VALIDATED' if d['signal_screen'] else 'UNRESOLVED'
  d['absolute_XT_dB']=None
  out.append(d)
 return out
def run():
 F=D/'fdtd_fit';F.mkdir(exist_ok=True)
 data={};p=[];ev={}
 for k,d,j in jobs('cplf_%'):
  a=F/(k+'.json')
  if not a.exists() or a.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(a,case(k,d,j))
  data[k]=load(a);p+=data[k]
  ev[k]=dict(id=k,status='COMPLETED',reason='paired DFT pending',evidence=a.relative_to(R).as_posix())
 pairs=[]
 for k,a in data.items():
  if not k.endswith('_on'):continue
  bk=k[:-2]+'off'
  if bk not in data:continue
  v=compare(a,data[bk]);pairs+=v
  for key in [k,bk]:
   ev[key].update(status=v[-1]['status'],reason='joint 24 component terminal fit and matched blank, finite local power only',evidence='04_INTERLAYER_COUPLING/fdtd_pairs.csv')
 table(D/'fdtd_fields.csv',p);table(D/'fdtd_pairs.csv',pairs);table(D/'fdtd.science.csv',ev.values())
 print('cases',len(data),'planes',len(p),'pairs',len(pairs))
def selfcheck():
 r=np.random.default_rng(321);rows=[]
 for d in [10,15,27,50]:
  for phase in [0.,.25,.5]:
   B=Joint(np.linspace(-d/2-9,d/2+9,int((d+18)/.18)+1),np.linspace(-9,9,101),d)
   obs=B.observable(.18,.09,phase)
   v=(r.normal(size=24)+1j*r.normal(size=24))/9
   v[6:12]*=1.e-5
   u=B.fit((v@obs.reshape(24,-1)).reshape(4,-1),obs)
   r1=norm(unpack(u['coeff'])-v);r2=norm(unpack(u['coeff_ls'])-v)
   assert max(r1,r2)<1.e-10
   rows.append(dict(d=d,phase=phase,relative=norm(v[6:12])/norm(v[:6]),coeff_err=r1,coeff_err_ls=r2,overlap=u['site_overlap'],cond=u['cond'],diagnostic='synthetic superposition for inverse test only'))
 table(D/'fdtd_projection_tests.csv',rows)
if __name__=='__main__':
 if '--test' in sys.argv:selfcheck()
 run()


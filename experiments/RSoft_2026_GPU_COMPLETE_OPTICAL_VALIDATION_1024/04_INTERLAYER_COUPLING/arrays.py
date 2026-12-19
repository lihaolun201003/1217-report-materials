"""Hermitian same-family array propagation and detuned directional couplers.

Amplitudes normalized to the launched power of one core. Couplings are per um.
Each of the three orthonormal channels carries its own transverse parity.
Use the signed Kxx,Kxy,Kyy of the common Cartesian frame. Idealized parallel model only.
"""
from sem_probes import *
from scipy.linalg import expm
from itertools import combinations
from functools import lru_cache
W=D/'array_model'
def layouts():
 return {
 'pair':[(0,0),(0,1)],
 'triple':[(0,0),(0,1),(0,-1)],
 'corner':[(0,0),(0,1),(1,0)],
 'line5':[(0,0),(0,1),(0,-1),(0,2),(0,-2)],
 'plus5':[(0,0),(0,1),(0,-1),(1,0),(-1,0)],
 'square9':[(0,0),(0,1),(0,-1),(1,0),(-1,0),(-1,-1),(1,1),(-1,1),(1,-1)],
 'ring7':[(0,0)]+[(math.sin(math.pi*j/3),math.cos(math.pi*j/3))for j in range(6)]}
def wave(H,L):
 # Blockwise exponential avoids loss by subtracting an almost-unit diagonal.
 # No eigenvalue rounding and no incoherent equivalent coupling coefficient.
 return expm(1j*H*L)
def P(a):return float(np.vdot(a,a).real)
def op(A):return float(np.linalg.svd(A,compute_uv=False)[0]**2)
def gram(A):return A.conj().T@A
def gram_power(A):return np.sum(abs(A)**2,axis=0)
def detuned(k,dn,s):
 # Site effective-index offset, NOT an assumption about physical core index variation.
 a=.5*K*dn
 om=np.hypot(k,a)
 return (k*s*np.sinc(om*s/np.pi))**2
def directional(c):
 rows=[];checks=[]
 for d in spacings:
  f,p,t,q=c.evaluate(0,d,n=96);assert abs(t)<abs(q)*1.e-12
  for dn in [0.,1e-9,1e-8,1e-7,3e-7,1.e-6,3.e-6,1.e-5,3.e-5,1.e-4]:
   for mm in lengths:
    z=mm*1000.;v=detuned(np.array([f,p,q]),dn,z);mix=.99*v[0]+.01*max(v[1:])
    avg=.99*v[0]+.005*(v[1]+v[2])
    def upper(k):
     o=np.hypot(k,.5*K*dn)
     return (k/o)**2*math.sin(min(np.pi/2,o*z))**2
    cap=.99*upper(f)+.01*max(upper(p),upper(q))
    v0=detuned(np.array([f,p,q]),0,z)
    rows.append(dict(d_um=d,L_mm=mm,delta_neff=dn,beta_offset=K*dn,phase_advance_deg=np.degrees(K*dn*z),
      fund_db=db(v[0]),x_db=db(v[1]),y_db=db(v[2]),worse_odd_db=db(max(v[1:])),one_percent_worse_db=db(mix),one_percent_unpolarized_xy_db=db(avg),
      one_percent_zero_detuning_db=db(.99*v0[0]+.01*max(v0[1:])),one_percent_envelope_db=db(cap),weak_region=d>=25,legal_spacing=d>=50,absolute_xt=False))
    if d in [25,35,50,60,80,100,150,200] and mm in [.1,10,100] and dn in [0.,1e-7,1e-5,1e-4]:
     for tag,k,b in zip(['F','X','Y'],[f,p,q],v):
      A=wave(np.array([[0.,k],[k,dn*K]]),z)
      checks.append(dict(d_um=d,L_mm=mm,dn=dn,parity=tag,analytic_db=db(b),expm_db=db(abs(A[1,0])**2),
       absolute_error=abs(b-abs(A[1,0])**2),relative_error=abs(abs(A[1,0])**2/b-1) if b else None,identity_residual=np.linalg.norm(gram(A)-np.eye(2))))
 table('detuning.csv',rows);table('two_site_checks.csv',checks)
 assert max(t['absolute_error']for t in checks)<1.e-11 and max(t['identity_residual']for t in checks)<1.e-10
def many(c):
 @lru_cache(maxsize=None)
 def coeff(dx,dy):
  f,xx,xy,yy=c.evaluate(dx,dy,n=80)
  if abs(dx)<1e-10 or abs(dy)<1e-10:xy=0
  return f,np.array([[xx,xy],[xy,yy]])
 def system(sites,d,cut=False):
  x=np.array(sites)*d;n=len(x);F=np.zeros((n,n));O=np.zeros((2*n,2*n));edges=[]
  for i,j in combinations(range(n),2):
   v=x[j]-x[i];r=np.linalg.norm(v);assert r>=d-1e-10
   if cut and r>d+1e-9:continue
   f,A=coeff(*[round(u,11) for u in v])
   F[i,j]=F[j,i]=f;O[2*i:2*i+2,2*j:2*j+2]=A;O[2*j:2*j+2,2*i:2*i+2]=A.T
   edges.append(dict(row=i,column=j,dx=v[0],dy=v[1],distance_um=r,kf=f,kxx=A[0,0],kxy=A[0,1],kyy=A[1,1]))
  return F,O,edges
 rows=[];edges=[];validation=[];scenarios=[];tail=[];data={};modes=[]
 for config,sites in layouts().items():
  n=len(sites)
  for d in [25,30,35,40,45,50,55,60,70,80]:
   F,O,links=system(sites,d);Fn,On,_=system(sites,d,True)
   for l in links:edges.append(dict(layout=config,spacing_um=d,**l))
   assert np.array_equal(O,O.T) and np.array_equal(F,F.T)
   for field,H in [('F',F),('odd',O)]:
    lam,U=np.linalg.eigh(H)
    for rank,value in enumerate(lam):
     modes.append(dict(layout=config,d_um=d,family=field,index=rank,delta_beta=value,delta_neff=value/K,
       participation=1/np.sum(abs(U[:,rank])**4),power_center=P(U[:1 if field=='F' else 2,rank])))
   for mm in lengths:
    L=1000.*mm;A=wave(F,L);B=wave(O,L);C=B[2:,:2];D0=A[1:,0]
    key=f'{config}_{d}_{round(L)}'
    if mm in [1.,10.,100.]:
     data[key+'_F']=A;data[key+'_odd']=B
    coh=.01;T=P(D0);Pmax=op(C);Y=P(C[:,1]);X=P(C[:,0]);worst=(1-coh)*T+coh*Pmax
    uf=np.linalg.norm(gram(A)-np.eye(n),ord=2);uo=np.linalg.norm(gram(B)-np.eye(2*n),ord=2)
    sym=np.linalg.norm(B-B.T,ord=2)
    assert max(uf,uo,sym)<1.e-10
    # Analytical cross-check for the nearest-neighbour symmetric three-core chain.
    if config=='triple':
     bn=wave(On,L)
     for k in [0,1]:
      sign=On[k,2+k]
      exact=.5*math.sin(math.sqrt(2)*sign*L)**2
      validation.append(dict(d_um=d,L_mm=mm,input='XY'[k],exact_linear=exact,matrix_linear=abs(bn[2+k,k])**2,
        absolute_error=abs(exact-abs(bn[2+k,k])**2),far_path_delta_db=db(abs(B[2+k,k])**2/exact)if exact>0 else None))
    indiv=[]
    for i in range(1,n):
     C0=B[2*i:2*i+2,:2];u=op(C0);f=abs(A[i,0])**2
     kx=O[2*i:2*i+2,:2];la=np.linalg.eigvalsh(kx)
     independent=.99*math.sin(F[i,0]*L)**2+.01*max(np.sin(la*L)**2)
     indiv.append((i,.99*f+.01*u,independent))
     tail.append(dict(layout=config,d_um=d,L_mm=mm,rx=i,rx_x_um=sites[i][0]*d,rx_y_um=sites[i][1]*d,
      fund_db=db(f),x_db=db(P(C0[:,0])),y_db=db(P(C0[:,1])),one_percent_maximum_db=db(.99*f+.01*u),isolated_pair_db=db(independent),matrix_max_odd_db=db(u),absolute_xt=False))
    isolated=sum(p for i,q,p in indiv)
    pair=max(indiv,key=lambda s:s[1])
    rows.append(dict(layout=config,count=n,d_um=d,L_mm=mm,legal_spacing=d>=50,weak_model=True,through_loss_fund_db=-db(abs(A[0,0])**2),
      total_tx_fund_db=db(T),total_tx_X_db=db(X),total_tx_Y_db=db(Y),total_tx_odd_max_db=db(Pmax),total_tx_mixed_max_db=db(worst),
      one_percent_Y_db=db(.99*T+.01*Y),strongest_pair_db=db(pair[1]),strongest_pair_rx=pair[0],
      pairwise_independent_max_sum_db=db(isolated),difference_to_independent_db=db(worst/isolated),
      total_odd_unitarity_residual=uo,fund_unitarity_residual=uf,reciprocity_residual=sym,absolute_xt=False))
    # Multiple simultaneous inputs, all Y mixtures, each at unit input power.
    amp=np.vstack([np.sqrt(.99)*A[0,1:],np.sqrt(.01)*B[:2,3::2]])
    assert amp.shape==(3,n-1)
    incoh=P(amp);same=P(amp.sum(axis=1))
    alt=P(amp@((-1.)**np.arange(n-1)))
    bound=(np.sum(np.linalg.norm(amp,axis=0)))**2
    assert incoh<=bound*(1+1e-9) and same<=bound*(1+1e-9)
    # Destructive exact symmetries can produce numerical cancellation at machine precision.
    noise=max(bound*1.e-25,1.e-100)
    scenarios.append(dict(layout=config,d_um=d,L_mm=mm,n_external=n-1,input_odd_fraction=coh,receiver=0,
      incoherent_db=db(incoh),equal_phase_db=db(same) if same>noise else None,equal_resolved=same>noise,
      alternating_phase_db=db(alt) if alt>noise else None,alternating_resolved=alt>noise,
      phase_triangle_scenario_db=db(bound),normed_by='one external channel, unit power',model='fixed 1 percent Y in each channel',absolute_xt=False))
 assert max(r['absolute_error']for r in validation)<1.e-11
 table('array_modes.csv',modes);table('array_edges.csv',edges);table('array_transfer.csv',rows)
 table('receivers.csv',tail);table('simultaneous.csv',scenarios);table('chain_checks.csv',validation)
 np.savez_compressed('operators.npz',**data)
 save('checks.json',dict(max_fundamental_unitarity=max(r['fund_unitarity_residual']for r in rows),max_odd_unitarity=max(r['total_odd_unitarity_residual']for r in rows),
   max_reciprocity=max(r['reciprocity_residual']for r in rows),max_chain_error=max(r['absolute_error']for r in validation),layouts=layouts(),kernel=c.meta,single_input=len(rows),
   multiple_inputs=len(scenarios),receivers=len(tail),hash=sha('operators.npz'),scope='same-family identical parallel scalar guides, common coordinate gauge, reduced unitary array only'))
def schedule():
 W.mkdir(parents=True,exist_ok=True)
 q=dict(id='array_expm_p16',lane='num',cmd=['python','../arrays.py','run'],priority=4.45,ram=185,threads=1,timeout=3600,
  cwd=W.relative_to(R).as_posix(),expects='checks.json array_transfer.csv array_edges.csv operators.npz receivers.csv simultaneous.csv detuning.csv chain_checks.csv two_site_checks.csv'.split())
 atomic(D/'array.queue.jsonl',lambda p:p.write_text(json.dumps(q)+'\n'))
if __name__=='__main__':
 if len(sys.argv)>1:
  c=Core(16,96.,True);directional(c);many(c)
 else:schedule()

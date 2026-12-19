"""Full six-by-six through operator in the positive Poynting metric on a finite aperture.
A measured input matrix is inverted once, without per-output gain correction.
Singular values yield the exact conditional loss range for arbitrary coherent inputs.
"""
from yee import *
def mat(z):return json.dumps(np.stack((z.real,z.imag),axis=-1).tolist(),separators=(',',':'))
def readmat(z):
 a=np.array(json.loads(z));return a[...,0]+1j*a[...,1]
def sn(a):return norm(a,ord=2)
def loss(A):
 u=np.linalg.svd(A,compute_uv=False);z=-20*np.log10(u)
 return min(z),max(z),max(abs(z))
def nb(M):return db(sn(M)**2)
def lis(k,d,main):
 # Independent positive least-squares metric from the actual sampled vector fields.
 dest=P/'six_qr'/(k+'.json')
 if dest.exists() and dest.stat().st_mtime_ns>max(Path(__file__).stat().st_mtime_ns,(P/'yee.py').stat().st_mtime_ns):
  data=load(dest)
  if data['key']==sha(P/'yee_fits'/(k+'.json')):return data['values']
 m=load(d/'meta.json');assert not m['half'] and m['width']==7 and m['dir']==1
 rows={}
 for r in main:
  label=r['plane'];phi=0
  x,y,V,par=tangent(d,m['monitors'][label+'_dft'],phi,m['half'],m['pol'])
  B=cached(tuple(x),tuple(y),7)
  t=theta(r['h'],r['dt'],neffs(7));ph=(r['z']-m['domain_z'][0])/r['h']
  ww=w(ph,t);hh=temporal(r['dt'])*w(ph-.5,t)
  obs=B.both.copy();coeff=np.column_stack([ww,ww,hh,hh])
  obs[:6]*=coeff[:,:,None];obs[6:]*=coeff.conj()[:,:,None]
  wt=(np.sqrt(B.w)*np.array([1,1,1/1.5,1/1.5])[:,None]).ravel()
  A=obs.reshape(len(obs),-1).T*wt[:,None];Y=V.ravel()*wt
  # SVD least squares rather than normal equations. The two polarizations are never normalized independently.
  val,res,rank,sig=np.linalg.lstsq(A,Y,rcond=1e-12)
  assert rank==12
  p=B.U@val[:6];v=B.M@val[6:]
  assert abs(norm(p)**2/r['fwd_ls']-1)<1e-7
  rows[label]=dict(qr=ri(p),qr_B=ri(v),condition=sig[0]/sig[-1],rank=int(rank),relative_residual=norm(A@val-Y)/norm(Y))
 save(dest,dict(key=sha(P/'yee_fits'/(k+'.json')),values=rows))
 return rows
def solve():
 raw={};matrices={};runs=[];spectra=[];eh=[];tests=[];phases=[];mix=[];nominal=[]
 for k,d,j in jobs('pnx_%'):
  if not re.fullmatch('pnx_(vector[0-5]_g[0-9]+|raw_s2_mode[0-5](?:_[0-9]+)?|raw_holdout_[A-Za-z0-9_]+)',k):continue
  f=P/'yee_fits'/(k+'.json')
  if not f.is_file():continue
  m=load(d/'meta.json');summary,plane=load(f)
  assert m['ported']=='FILE' and m['global_explicit'] and m['width']==7 and m['dir']==1
  assert sha(d/'out.tmn')==j['outputs']['out.tmn']
  nomen=m.get('p0_idx',1)==0
  data={r['plane']:r for r in plane}
  assert all(v in data for v in ('in','c0','out'))
  qr=lis(k,d,plane)
  for r in plane:
   q=qr[r['plane']]
   eh.append(dict(id=k,h=m['h'],raw=nomen,readout_mode=m['mode'],label=r['plane'],z=r['z'],guide_forward=r['fwd'],modal_vector=json.dumps(r['forward']),
    ls_forward=json.dumps(q['qr']),qr_condition=q['condition'],qr_residual=q['relative_residual'],positive_delta=norm(unpack(q['qr'])-unpack(r['forward']))/math.sqrt(r['fwd']),
    raw_guide_power_db=db(r['fwd']/(m['power']/2)) if nomen else None))
  if 'holdout' in k:
   mix.append((k,m,data,qr));continue
  if not summary['position_pass']:continue
  raw.setdefault((nomen,m['h']),{})[m['mode']]=(k,m,data,qr)
  runs.append(dict(id=k,h=m['h'],mode=m['mode'],raw=nomen,corrected_span_dB=summary['corrected_span_db'],input_fund_fraction=data['in']['fund']/data['in']['fwd'],
   input_ratio_dB=db(data['in']['fwd']/(m['power']/2))if nomen else None,output_ratio_dB=db(data['out']['fwd']/(m['power']/2))if nomen else None,
   through_dB=summary['IL_guide'],port_fit_delta=summary['IL_guide_LS']-summary['IL_guide'],R_dB=summary['corrected_R_input'],R_LS_db=summary['LS_R_input'],sha_tmn=j['outputs']['out.tmn']))
 for (nomen,h),bank in sorted(raw.items()):
  if set(bank)!=set(range(6)):continue
  keys=[bank[i][0]for i in range(6)]
  group='raw' if nomen else 'normalized'
  for key,src,main,qr in bank.values():
   assert all(abs(main[l]['phase_cell']-round(main[l]['phase_cell']))<1.e-8 for l in ['in','c0','out'])
  def arr(label,term='forward'):
   return np.column_stack([unpack(bank[i][2][label][term]) for i in range(6)])
  def alt(label,term='qr'):
   return np.column_stack([unpack(bank[i][3][label][term])for i in range(6)])
  Z=[bank[0][2][l]['z'] for l in ('in','c0','out')];assert Z[2]==-Z[0] and Z[1]==0
  mats={};sc=np.linalg.norm(arr('in'),axis=0);A=arr('in')/sc
  cond=np.linalg.cond(A);gram=A.conj().T@A
  for x1,x2 in [('in','out'),('in','c0'),('c0','out')]:
   coeff=arr(x2)@np.linalg.inv(arr(x1));B=arr(x1,'backward')@np.linalg.inv(arr(x1))
   independently=alt(x2)@np.linalg.inv(alt(x1))
   elo,ehi,dl=loss(coeff);dql=loss(independently)[2]
   d3=loss(independently@np.linalg.inv(coeff))[2]
   d=x1+'_'+x2;mats[d]=coeff
   z=bank[0][2][x2]['z']-bank[0][2][x1]['z']
   s=np.linalg.svd(coeff,compute_uv=False)
   fr=sn(coeff[2:,:2])**2;rf=sn(coeff[:2,2:])**2
   diag=dict(type=group,h=h,from_plane=x1,to_plane=x2,dz=z,source_condition=cond,input_nonorthogonality=sn(gram-np.eye(6)),min_IL_db=elo,max_IL_db=ehi,
    worst_abs_IL_db=dl,power_identity_spectral_residual=sn(coeff.conj().T@coeff-np.eye(6)),singular_values=json.dumps(s.tolist()),
    independent_worst_abs_IL_db=dql,method_worst_delta_db=d3,method_relative_field=sn(coeff-independently)/sn(coeff),
    fund_to_odd_max_raw_db=db(fr),odd_to_fund_max_raw_db=db(rf),raw_R_largest_db=nb(B),
    relative_operator_gate=bool(max(dl,dql,d3)<=.005 and cond<2),
    transfer=mat(coeff),ls_transfer=mat(independently),reverse_ratio=mat(B),launch_basis=mat(A),
    absolute_accepted=False,scope='finite-section input-output operator; no cross-device or absolute reflection inference',ids='|'.join(keys))
   spectra.append(diag)
   for q in range(6):
    ji=bank[q][2][x1];L=q
    phase=theta(h,ji['dt'],neffs(7)[L])*z/h
    phases.append(dict(type=group,h=h,input=q,from_plane=x1,to_plane=x2,phase_deg=np.degrees(np.angle(coeff[q,q])),
      residual_phase_deg=np.degrees(np.angle(coeff[q,q]*np.exp(-1j*phase))),column_power=norm(coeff[:,q])**2,
      residual_norm=norm(coeff[:,q]-np.eye(6)[:,q]*np.exp(1j*phase))))
  matrices[group,h]=mats
  tests.append(dict(test='half_segment_stationarity',type=group,h=h,full=sn(mats['in_out']-mats['in_c0']@mats['in_c0']),relative_field=sn(mats['in_c0']-mats['c0_out']),
    dB=loss(mats['in_c0']@np.linalg.inv(mats['c0_out']))[2],scope='independent endpoint perturbation, no repeated use for physical extrapolation'))
  if nomen:
   nominal.append(dict(type=group,h=h,measured_nominal_power_delta_max_db=max(abs(db(arr('in')[:,i].conj().dot(arr('in')[:,i]).real/(bank[i][1]['power']/2)))for i in range(6)),
    raw_source_amplitude=mat(arr('in')),source_power=np.sum(abs(arr('in'))**2,axis=0).tolist(),absolute_accepted=False))
 for grp,h in matrices:
  t=matrices[grp,h]['in_out']
  if grp=='raw'and ('normalized',h) in matrices:
   X=matrices['normalized',h]['in_out']
   tests.append(dict(test='source_power_convention',h=h,type=grp,relative_field=sn(t-X)/sn(X),dB=loss(t@np.linalg.inv(X))[2]))
  coarser=sorted(j for g0,j in matrices if g0==grp and j>h)
  if coarser:
   H=coarser[0];X=matrices[grp,H]['in_out']
   v=t@np.linalg.inv(X)
   common_phase=np.angle(np.vdot(X,t))
   tests.append(dict(test='matched_dz_mesh',h=h,coarser=H,type=grp,relative_field=sn(t-X)/sn(X),dB=loss(v)[2],common_phase_deg=np.degrees(common_phase),
     residual_after_common=sn(t-np.exp(1j*common_phase)*X)/sn(X),scope='same distance and aperture; independent discrete grids, no unwrapped phase claim'))
 for k,m,planes,qr in mix:
  for grp in ['normalized','raw']:
   if(grp,m['h'])not in matrices:continue
   X=matrices[grp,m['h']]['in_out']
   a,b=(unpack(planes[l]['forward'])for l in ('in','out'));forecast=X@a
   e=norm(b-forecast)/norm(b);pdelta=db(norm(b)**2/norm(forecast)**2)
   tests.append(dict(test='unseen_launch',id=k,type=grp,h=m['h'],relative_field=e,dB=pdelta,observed_through_db=il(norm(b)**2,norm(a)**2),
     input_odd=np.sum(abs(a[2:])**2)/norm(a)**2,expected_nominal_fraction=m['mix_fraction'],amplitude_criterion=.001,pass_unseen=bool(e<.001 and abs(pdelta)<=.005),scope='through prediction uses measured entrance only'))
 for name,rows in [('vector_runs',runs),('vector_independent',eh),('vector_operators',spectra),('vector_checks',tests),('vector_phases',phases),('vector_nominal',nominal)]:table(P/(name+'.csv'),rows)
 save(P/'vector_inventory.json',dict(keys=[str(q) for q in matrices],n_operators=len(spectra),n_runs=len(runs),heldout=len(mix)))
 print('operators',len(spectra),'launches',len(runs),'checks',len(tests))
if __name__=='__main__':solve()

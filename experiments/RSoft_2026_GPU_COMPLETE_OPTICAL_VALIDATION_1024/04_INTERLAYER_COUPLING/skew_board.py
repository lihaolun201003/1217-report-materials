"""Six observed O2 local straight-interval skew couplings, independent Fourier calculation.
Receivers and emitters use distinct core integrals. The difference diagnoses window dependence.
The two are not averaged, and bound neither the device nor radiation.
"""
from skew_survey import *
B11=R/'11_BOARD_EVALUATION/jobs'
TARGET=B11/'bare_angles/straight.csv'
GAUGE=B11/'signed_gauge/overlap.csv'
def value(s):
 a=np.array(json.loads(s));return a[...,0]+1j*a[...,1]
def coefs(r):
 assert abs(float(r['dx_um']))<1e-8 and abs(float(r['dlong_um']))<1e-8 and abs(float(r['receiver_ty']))<1e-8
 assert r['board']=='O2'
 q=[float(r[a+'_straight_'+b+'_um']) for a in ('source','receiver')for b in ('before','after')]
 assert min(q)>0
 return tuple(q)
def aperture(C,d,angle,lengths,density=1.,cut='both'):
 sa,sb,ra,rb=lengths;sig=1 if d>0 else -1;d=abs(d)
 t=math.radians(angle);s=math.sin(t);co=math.cos(t);ss=abs(s)
 assert co>.99 and d>C.w
 U=C.x
 if cut=='both':
  lo=np.maximum(-ra,(-sa+U*s)/co);hi=np.minimum(rb,(sb+U*s)/co)
 elif cut=='middle':
  lo=np.full_like(U,max(-ra,-sa/co));hi=np.full_like(U,min(rb,sb/co))
 elif cut=='receive':
  lo=np.full_like(U,-ra);hi=np.full_like(U,rb)
 else:raise ValueError(cut)
 L=hi-lo;center=(hi+lo)*.5
 assert np.min(L)>0
 result=np.zeros((3,3),complex)
 nodes=0
 for cols in ([0],[1,2]):
  mode=cols[0];gam=C.gamma[mode];bs=C.beta[mode];qmax=gam+(45+7*(density-1))/(d-C.w)
  kmax=math.sqrt(qmax*qmax-gam**2)
  alias=math.sqrt((d+53/gam)**2-(d-C.w)**2)
  span=ss*max(abs(lo).max(),abs(hi).max())+2*C.w+alias
  dk=2*math.pi/(span*density)
  nn=max(16,math.ceil(kmax/dk));ks=np.arange(-nn,nn+1)*dk;nodes+=len(ks)
  for part in range(0,len(ks),500):
   k=ks[part:part+500];q=np.hypot(gam,k)
   first=C.amp(-k,q,0,sig,cols)
   x=np.exp(1j*np.outer(k*co-bs*s,U))
   y=np.exp(np.outer(q,-sig*U-C.r))
   weight=dk/(2*math.pi)*np.exp(-(d-C.w)*q)/q
   for i in range(3):
    a=(k*s+(bs*co-C.beta[i]))[:,None]
    fd=np.sinc(.5/np.pi*a*L[None,:])*L[None,:]*np.exp(1j*a*center[None,:])
    g=np.sum((y@C.M[i])*x*fd,axis=1)
    result[i,cols]+=(g*weight)@first
 return 1j*C.n**2*result/(4*C.s0),nodes
def real(C,row,density=1):
 d=float(row['dy_um']);a=float(row['signed_receiver_in_source_deg'])
 lens=coefs(row);A0,B0,C0,D0=lens
 M={};N={}
 for name,test in [('limited','both'),('center','middle'),('full_receiver','receive')]:
  M[name],N[name]=aperture(C,d,a,lens,density,test)
  h,n=aperture(C,d,a,(D0,C0,B0,A0),density,test)
  M[name+'_dual']=J@h.T@J;N[name+'_dual']=n
 # Indefinitely extended straight guides are an independent asymptotic model.
 V,_=C.infinite(abs(d),abs(a))
 S=np.diag([1,np.sign(a),np.sign(d)])
 M['unlimited']=S@V@S;N['unlimited']=0
 aL=C0+D0
 T,tag,bt,n=C.finite(abs(d),abs(a),aL,density=density,force=True,center=(D0-C0)/2)
 assert op(S@T@S-M['full_receiver'])<2e-12
 return M,N
def study():
 ensure()
 rows=read(TARGET)
 assert len(rows)>=6
 p=Path.cwd()
 cfg=dict(source=sha(TARGET),gauge=sha(GAUGE),spectral_sha=sha(D/'spectral.py'),skew_sha=sha(D/'skew.py'),code_sha=sha(Path(__file__)),evidence='hybrid prefix and suffix projection, no radiation, no loss except explicit separate reporting')
 geom=[{k:v for k,v in r.items()}for r in rows]
 save_tbl(p,'geometry',geom)
 out=[];summary=[]
 for order,win,density in [(16,96.,1.),(20,128.,2.)]:
  t=Transfer(Core(order,win,refine=True))
  cfg['o'+str(order)]=t.c.meta
  for u in rows:
   M,N=real(t,u,density)
   f=value(u['incident_modals']);h=value(u['receiver_suffix'])
   assert f.shape==(3,) and h.shape==(3,3)
   for tag,A in M.items():
    mid=A@f;y=h@mid
    y0=h@(A[:,0]*f[0]);y1=h@(A[:,1:]@f[1:])
    yfull=h@A
    assert np.linalg.norm(y0+y1-y)<1.e-15
    total=np.vdot(y,y).real;unph=np.vdot(y0,y0).real+np.vdot(y1,y1).real
    s=dict(board='O2',source=u['source'],receiver=u['receiver'],yaw=float(u['signed_receiver_in_source_deg']),dy=float(u['dy_um']),
     window=tag,order=order,L_source_um=sum(coefs(u)[:2]),L_receiver_um=sum(coefs(u)[2:]),N_fourier=N[tag],density=density,operator=pack(A),op_max=op(A),
     incident=u['incident_modals'],suffix=u['receiver_suffix'],projected=pack(mid),final_pre_alpha=pack(y),Pin=np.vdot(f,f).real,
     prefix_odd_power=pwr(f[1:]).sum(),prefix_odd_fraction=pwr(f[1:]).sum()/pwr(f).sum(),local_db=dba(pwr(mid).sum()),
     nominal_pure_F_local_db=dba(pwr(A[:,0]).sum()),nominal_pure_Y_local_db=dba(pwr(A[:,2]).sum()),suffix_db=dba(total),
     suffix_F_db=dba(pwr(y[0])),suffix_without_odd_db=dba(pwr(y0).sum()),suffix_only_odd_db=dba(pwr(y1).sum()),
     suffix_mixed_incoherent_db=dba(unph),relative_phase_effect_db=dba(total/unph) if unph>0 else None,
     mode_aligned_input=True,model='scalar first Born with h28w modal states at the normals, pre-alpha, no curvature or free radiation',absolute_accepted=False)
    out.append(s)
   print(order,u['source'],u['receiver'],out[-7]['suffix_db'],out[-6]['suffix_db'],flush=True)
 for u in rows:
  def one(tag,order=20):return next(x for x in out if x['source']==u['source'] and x['receiver']==u['receiver'] and x['order']==order and x['window']==tag)
  a=one('limited');b=one('limited_dual');o=one('limited',16)
  v=a['suffix_db'];delta=abs(v-o['suffix_db']);face=a['suffix_db']-b['suffix_db']
  rs=dict(board=u['board'],source=u['source'],receiver=u['receiver'],dy=a['dy'],yaw=a['yaw'],prefix_odd_fraction=a['prefix_odd_fraction'],
     op=a['op_max'],p20_16_amplitude_difference=op(value(a['operator'])-value(o['operator'])),p20_minus_16=delta,
     limited_primary_db=v,limited_dual_db=b['suffix_db'],receiver_emitter_difference=face,local_db=a['local_db'],primary_fund_db=a['suffix_F_db'],without_odd_db=a['suffix_without_odd_db'],only_odd_db=a['suffix_only_odd_db'],interference_db=a['relative_phase_effect_db'],
     center_minus_slab=one('center')['suffix_db']-v,whole_receiver_minus_slab=one('full_receiver')['suffix_db']-v,extended_minus_slab=one('unlimited')['suffix_db']-v,
     numeric_screen=bool(delta<.05 and a['op_max']<.03),window_dual_screen=bool(abs(face)<1),absolute_xt_db=None,absolute_status='UNRESOLVED')
  summary.append(rs)
 save_tbl(p,'summary',summary);save_tbl(p,'operators',out);save(p/'receipt.json',cfg)
def register_case():
 folder=DIR/'bare_O2';folder.mkdir(exist_ok=True,parents=True)
 j=dict(id='skew_bare_O2',lane='num',cmd=['python','../../skew_board.py','run'],cwd=folder.relative_to(R).as_posix(),
  expects=['summary.csv','receipt.json','geometry.csv','operators.csv'],priority=3.39,threads=1,ram=355,timeout=2400,deps=['skew_pilot2'],group='skew_spot',limit=1)
 atomic(D/'skew_O2.queue.jsonl',lambda p:p.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':
 if sys.argv[1]=='plan':register_case()
 else:study()

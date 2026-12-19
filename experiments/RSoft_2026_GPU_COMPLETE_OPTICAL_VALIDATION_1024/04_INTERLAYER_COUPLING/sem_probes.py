"""Independent physical tests and transfer table. Signed displacements in the positive local frame."""
from spectral import *
import argparse
BO=R/'11_BOARD_EVALUATION/jobs'
spacings=[10,15,20,22,24,25,27,30,35,40,45,50,55,60,65,70,75,80,90,100,125,150,200]
lengths=[.1,.25,.5,1,2,5,10,20,30,50,75,100]
def board():
 c=Core(16,96.,True)
 ref=Core(10,96.,False)
 old=read(BO/'local_green/local_coefficients.csv')
 lookup={(s['board'],s['event']):s for s in old}
 rows=[]; cnt=[]
 @lru_cache(maxsize=None)
 def coeff(x,y):
  a=c.evaluate(x,y);b=ref.evaluate(x,y,n=96)
  if abs(x)<1e-9 or abs(y)<1e-9:a[2]=b[2]=0 # reflection symmetry, analytic parity
  return (*a,np.linalg.norm([[a[1],a[2]],[a[2],a[3]]],ord=2),max(abs(b[0]/a[0]-1),np.max(abs(a[1:]-b[1:]))/max(abs(a[1:]))))
 for name in ['events','outside_domain']:
  for ev in read(BO/f'sections/{name}.csv'):
   if ev['sense'] not in ['co','counter']:continue
   item={q:ev[q] for q in ['board','event','source','receiver','dx_um','dy_um','length_um']}
   x,y=float(ev['dx_um']),float(ev['dy_um'])
   k0,kx,kxy,ky,km,err=coeff(round(x,9),round(y,9))
   item.update(k0_um_inv=k0,kxx_um_inv=kx,kxy_um_inv=kxy,kyy_um_inv=ky,kmax_odd_um_inv=km,neff0=c.meta[0]['neff'],neff1=c.meta[1]['neff'],beta0_um_inv=c.meta[0]['beta'],beta1_um_inv=c.meta[1]['beta'],relative_refinement=err,theory_only=True,physical_fundamental_split_resolved=False,sense=ev['sense'],use='conditional co-directional' if ev['sense']=='co' else 'geometry only; output endpoint not represented')
   if ev['sense']=='co':
    rec=lookup[ev['board'],ev['event']]
    item.update(change_old_k0_db=20*math.log10(k0/float(rec['k0_um_inv'])),change_old_km_db=20*math.log10(km/float(rec['kmax_odd_um_inv'])))
    rows.append(item)
   else:cnt.append(item)
 assert len(rows)==len(old) and len(cnt)>=2
 table('local_coefficients.csv',rows);table('counter_kernel_only.csv',cnt)
 save('meta.json',dict(model=c.meta,sources=[{'path':str(p.relative_to(R)),'sha256':sha(p)} for p in [BO/'sections/events.csv', BO/'sections/outside_domain.csv',BO/'local_green/local_coefficients.csv',D/'spectral.py',Path(__file__)]],unique_displacements=coeff.cache_info().currsize,maximum_relative_refinement=max(r['relative_refinement'] for r in rows),native=False))
def two():
 rows=[];eig=[];singles=[]
 for p,L,fine in [(8,72.,False),(10,96.,False),(12,96.,True),(16,120.,True)]:
  c=Core(p,L,fine)
  singles.extend(c.meta)
  for d in spacings[:15]+[80]:
   s,raw=direct(p,d,L,fine)
   eig.extend(raw)
   pred=c.evaluate(0,d,n=96)[[0,1,3]]
   for m,k_est,k_direct in zip(('0','X','Y'),pred,s):
    rows.append(dict(order=p,refined=fine,half=L,mode=m,sep=d,model_k=k_est,direct_signed_k=k_direct,db_change=20*math.log10(abs(k_direct/k_est)) if k_direct else None,sign_agreement=k_direct is not None and k_direct*k_est>0,physically_resolved=False))
   print(p,L,d,s,pred,flush=True)
  table('direct.csv',rows);table('eigensystem.csv',eig);table('single.csv',singles)
 summary=[]
 for r in [r for r in rows if r['order']==16]:
  q=[a for a in rows if a['sep']==r['sep'] and a['mode']==r['mode'] and a['order'] in [10,12,16]]
  k=np.array([z['direct_signed_k'] if z['direct_signed_k'] is not None else np.nan for z in q])
  floor=max(max(abs(np.diff(k))),2e-15)
  numer=bool(np.all(np.isfinite(k)) and abs(k[-1])>10*floor)
  weak=numer and r['sign_agreement'] and abs(r['db_change'])<=1
  summary.append(dict(r,direct_spread_floor=floor,direct_numerically_resolved=numer,weak_model_within_1dB=weak,status='CONVERGED' if weak else 'UNCONVERGED' if numer else 'UNRESOLVED',scope='scalar transverse splitting only'))
 table('direct_summary.csv',summary)
def queue():
 rows=[]
 for key,fn,ex in [('board','board',['meta.json','local_coefficients.csv','counter_kernel_only.csv']),('direct','two',['eigensystem.csv','single.csv','direct.csv','direct_summary.csv'])]:
  d=D/('sem_'+key);d.mkdir(exist_ok=True)
  rows.append(dict(id='sem_probe_'+key,lane='num',cmd=['python','../sem_probes.py',fn],cwd=d.relative_to(R).as_posix(),expects=ex,priority=1.6,threads=1,ram=260,timeout=3600,deps=['sem_cmt_2']))
 atomic(D/'probes.queue.jsonl',lambda x:x.write_text(''.join(json.dumps(q)+'\n' for q in rows)))
if __name__=='__main__':
 if len(sys.argv)==1:queue()
 else:{'board':board,'two':two}[sys.argv[1]]()


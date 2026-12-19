"""Extract only P1, P2 and P3. No replicated P4 entries.
For TM, X-symmetric BC means Ex is odd and Ey is even (2026 FullWAVE, §6.C.3).
The x aperture at the +x port is a local z axis so is never mirrored.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import projection
from reduce_ports import *
base_tangent=projection.tangent
mirrors={}
def tangent_x(d,i,phi,half,pol):
 assert pol==1 and half
 x,y,v,p=base_tangent(d,i,phi,half,pol)
 if abs(math.sin(math.radians(phi)))>.5:
  mirrors[i]='direct_P3'
  return x,y,v,p+'|direct_P3'
 # These are local (Ex',Ey,Hx',Hy) vector components.
 sx=np.array([-1,1,1,-1])[:,None,None]
 neg=x<-1.e-7;pos=x>1.e-7
 if not np.any(neg):
  x=np.r_[-x[pos][::-1],x];v=np.concatenate((sx*v[:,:,pos][:,:,::-1],v),axis=2);how='positive_half'
 elif not np.any(pos):
  x=np.r_[x,-x[neg][::-1]];v=np.concatenate((v,sx*v[:,:,neg][:,:,::-1]),axis=2);how='negative_half'
 else:
  assert np.allclose(x,-x[::-1],atol=2e-6)
  if norm(v[:,:,neg])<1e-8*norm(v[:,:,pos]):
   v[:,:,neg]=(sx*v[:,:,::-1])[:,:,neg];how='negative_padded'
  elif norm(v[:,:,pos])<1e-8*norm(v[:,:,neg]):
   v[:,:,pos]=(sx*v[:,:,::-1])[:,:,pos];how='positive_padded'
  else:how='both_exported'
 mirrors[i]=how
 return x,y,v,p+'|'+how
def case(k,d,j):
 assert load(d/'meta.json')['quadrant']
 projection.tangent=tangent_x
 try:b=projection.one(k,d,j)
 finally:projection.tangent=base_tangent
 assert len(b['ports'])==9 and {r['port']for r in b['ports']}=={'P1','P2','P3'}
 assert all(r['nx']>=14/b['meta']['h']for r in b['ports'])
 return b
def compare(d,h):
 half={}
 for active,suffix in [(True,'on'),(False,'off')]:
  p=C/(f'port_far_90_{round(h*1000)}_P1_{suffix}.json')
  if not p.is_file():return []
  half[active]=load(p)
 hrows,_=combine(half);Q={(x['port'],x['ordinal']):x for x in hrows}
 out=[]
 for r in d:
  t=Q[r['port'],r['ordinal']]
  for k in ['angle','grid','distance','pml','aperture','ct']:assert r[k]==t[k]
  assert r['port']!='P4'
  il0=abs(r['IL_all']-t['IL_all']) if r['role']=='through' else None
  il1=abs(r['IL_fund']-t['IL_fund']) if r['role']=='through' else None
  xt=abs(r['raw_guided_db']-t['raw_guided_db'])if r['role']=='branch' else None
  zero=min(r['margin_db'],t['margin_db']) if r['role']=='branch' else None
  ok=bool(t['launch_pass'] and r['launch_pass'] and (il0 is None or max(il0,il1)<=.005) and (xt is None or xt<=1 and zero>=10))
  # Return port below sensitivity cannot be used for a quantitative match.
  out.append(dict(quarter=r['key'],half=t['key'],port=r['port'],grid=h,ordinal=r['ordinal'],delta_all_IL_dB=il0,delta_fund_IL_dB=il1,delta_branch_dB=xt,
    blank_test_min_db=zero,q_blank=r['blank_guided_db'],h_blank=t['blank_guided_db'],q_signal=r['raw_guided_db'],h_signal=t['raw_guided_db'],
    success=ok,scope='source and paired straight IL, P3 all modes with two blank margins; return magnitude not tested'))
 return out
def run():
 data=collections.defaultdict(dict);raw=[];sci={}
 for k,d,j in jobs('quad_%'):
  p=D/'quadrant_data'/(k+'.json')
  if not p.is_file()or p.stat().st_mtime_ns<max((D/f).stat().st_mtime_ns for f in ['read_quarter.py','projection.py']):save(p,case(k,d,j))
  b=load(p);m=b['meta'];assert b['digest']==j['outputs']['out.tmn']
  data[m['key']][m['active']]=b;raw+=b['ports']
  sci[k]=dict(id=k,status='COMPLETED',reason='Quarter domain control. No independent P4.',evidence=D.name+'/quarter_observations.csv')
 paired=[];comparison=[];pilot=None
 for key,v in data.items():
  if len(v)<2:continue
  det,_=combine(v);paired+=det
  if key.startswith('quarter_'):
   r=compare(det,v[True]['meta']['h'])
   comparison+=r
   if key=='quarter_90_180_P1' and r:pilot=len(r)==9 and all(t['success'] for t in r)
  for j in v.values():
   sci[j['id']]['status']='PARTIALLY_VALIDATED' if all(t['launch_pass']for t in det) else 'UNCONVERGED'
 table(D/'quarter_observations.csv',raw);table(D/'quarter_planes.csv',paired);table(D/'quarter_comparison.csv',comparison)
 table(D/'quarter_summary.csv',summarize(paired));table(D/'quarter.science.csv',sci.values())
 release=D/'quarter_next.queue.jsonl'
 if pilot and not release.exists():
  cases=[json.loads(x) for x in (D/'quarter.reserve.jsonl').read_text().splitlines() if x]
  book={r['id']:r for r in read(D/'quarter_plan.csv')}
  for j in cases:
   assert sha(R/j['cwd']/'design.ind')==book[j['id']]['design_sha']
   assert j['id'] not in sci
  atomic(release,lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j in cases)))
 save(D/'quarter_gate.json',dict(pilot_pass=pilot,rows=len(paired),gates=len(comparison),released=release.is_file(),mask='real P1/P2/P3 only. 90 degree aligned linear TM.'))
 print('rows',len(paired),'pilot',pilot)
if __name__=='__main__':run()


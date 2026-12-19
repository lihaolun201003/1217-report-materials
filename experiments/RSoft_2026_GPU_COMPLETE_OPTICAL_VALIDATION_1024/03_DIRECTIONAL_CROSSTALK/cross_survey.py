"""Continuum first-order angular transfer, grid-phase sensitivity, cutoffs and real-angle inventory.
All true angles are obtained from the two board geometries. The model uses their local tangent only.
"""
from cross_kernel import *
from collections import Counter,defaultdict
import gzip
DIR=Z/'crossborn'
ARC=next(R.glob('09_*/directed_events_5098.csv.gz'))
def events():
 with gzip.open(ARC,'rt',encoding='utf-8-sig')as f:rows=list(csv.DictReader(f))
 assert len(rows)==5098
 return rows
def folded(r):return round(abs(float(r['folded_deg'])),8)
def run():
 y=load(DIR/'pilot/tested.json')
 assert max(y['max_y_dual'],y['max_moment_error'])<1e-10 and y['max_change']<1e-5
 old=events();blocks=defaultdict(list)
 for r in old:blocks[folded(r)].append(r)
 assert len(blocks)==669
 counts=[]
 for i,(a,v)in enumerate(sorted(blocks.items(),key=lambda x:(-len(x[1]),x[0]))):
  cov=Counter(r['board']for r in v);obs=[float(r['old_fund_anchor_tangent_db']) for r in v if r['old_fund_anchor_tangent_db']]
  counts.append(dict(rank=i+1,angle=a,frequency=len(v),G4=cov['G4'],variable_radius=cov['variable_radius'],max_old_tangent_loss_db=max(obs) if obs else None,
    min_old_tangent_loss_db=min(obs)if obs else None,exemplar_board=v[0]['board'],exemplar_event=v[0]['event'],exemplar_source=v[0]['source'],exemplar_neighbor=v[0]['neighbor']))
 table('angle_counts.csv',counts)
 ctr=Crossing(p=16,ng=28)
 linear=list(np.arange(5.,90.0001,.25))
 pool=sorted(set(linear)|set(blocks))
 def evaluate(a,s):
  r=ctr.evaluate(a,s,allm=True)
  r.update(angle_required=a in A0,uniform_quarter_degree=a in linear,calendar_events=len(blocks.get(a,[])),test='initial' if a in pool else 'adaptive',
    approximate_status='UNCONVERGED' if r['op_norm']>.03 else 'UNRESOLVED' if r['op_norm']<1e-12 else 'PARTIALLY_VALIDATED',
    scope='same-height ideal square union at local tangent with incident isolated modes, normalized forward scalar model, no endpoint or curvature')
  return r
 table0=[];mesh=[];geo=[];candidates=set()
 for sign in [1,-1]:
  q={a:evaluate(a,sign)for a in pool};table0.extend(q.values())
  for a,b in zip(linear,linear[1:]):
   if any(abs(q[a][k]-q[b][k])>.9 for k in ['branch_all_db','branch_fund_db','branch_x_db']if q[a][k]is not None and q[b][k]is not None):
    candidates.update(float(round(a+.05*j,2)) for j in range(1,5))
  for a,items in sorted(blocks.items()):
   ref=q[a]
   for r in items:
    geo.append(dict(board=r['board'],event=r['event'],arm=r['arm'],source=r['source'],receiver=r['neighbor'],shape=r['shape'],folded_signed_deg=r['folded_deg'],alignment=r['alignment'],
      branch=ref['receive'],abs_angle_deg=a,first_order_guided_db=ref['branch_all_db'],first_order_fund_db=ref['branch_fund_db'],
      status=ref['approximate_status'],absolute_value_db=None,measured=False,orientation='P3/P4 are defined in tangent coordinates. No end-to-end receiver assignment.'))
  for a in sorted(set(A0)|{r['angle'] for r in counts[:15]}|{r['angle']for r in counts if r['angle']<6}):
   for h,dt in scales():mesh.append(ctr.evaluate(a,sign,h,dt,allm=False))
 for a in sorted(candidates):
  if a not in pool:
   table0.extend(evaluate(a,s)for s in[1,-1])
 assert all(t['subdomain_mismatch']<1e-10 for t in table0)
 table('angles.csv',table0);table('sensitivity.csv',mesh);table('event_tangents.csv',geo)
 widths=[]
 for w in [6.9,6.95,6.98,7.,7.02,7.05,7.1]:
  m=ctr if w==7 else Crossing(16,w,ng=28)
  for a in [45,60,75,90]:
   for s in [1,-1]:
    for h,dt in scales():widths.append(m.evaluate(a,s,h,dt))
 table('width_phase.csv',widths)
 save('summary.json',dict(n_uniform=len(linear),n_unique_events=len(blocks),directed=len(old),n_extra=len(candidates-set(pool)),n_angles=len(table0)//2,
  max_dual_abs=max(z['subdomain_mismatch'] for z in table0),n_sensitivity=len(mesh),width_phase=len(widths),parent_hash=sha(ARC),theory=sha(Z/'cross_kernel.py'),
  absolute_xt=False,numerics='p=16, n=28, GLL piecewise polynomial exact moments and split cusp convolution, no matching factor'))
def queue():
 W=DIR/'survey';W.mkdir(parents=True,exist_ok=True)
 j=dict(id='xborn_survey',lane='num',cmd=['python','../../cross_survey.py','run'],cwd=W.relative_to(R).as_posix(),ram=255,threads=1,priority=3.38,timeout=4200,deps=['xborn_pilot'],expects=['angles.csv','angle_counts.csv','event_tangents.csv','width_phase.csv','sensitivity.csv','summary.json'])
 atomic(Z/'xborn_survey.queue.jsonl',lambda p:p.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':
 if len(sys.argv)>1:run()
 else:queue()


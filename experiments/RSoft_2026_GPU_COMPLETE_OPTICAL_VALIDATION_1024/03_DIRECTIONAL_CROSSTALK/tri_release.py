"""No native wave is released until that exact four-specimen comparison passes material screens.
All non-selected candidates remain available as independent raster evidence.
"""
from tri_opt import *
from collections import defaultdict
def ids(s,h,k):
 return ['trmat_mergedV'+str(k)+'_'+s+'_'+str(round(1000*h))+'_'+'-'.join([s]+list(x)) for x in sets(s)]
def run():
 if not (G/'lock.json').exists():return
 data=defaultdict(list)
 for r in read(W/'material_checks.csv'):data[r['id']].append(r)
 def gate(k):
  if k not in data:return None
  return len(data[k])==len(data[k][0]['members'].split('|'))+1 and all(float(v['implied_avg_width_abs_um'])<.005 and float(v['interior_peak'])<.1 and v['status']=='PARTIALLY_VALIDATED' for v in data[k])
 status=[];cpu=[];wave=[]
 for ii,h in enumerate([.24,.18]):
  for i,s in enumerate(lines):
   selected=None
   for k in [0,1,2]:
    branch=ids(s,h,k)
    done=[gate(z) for z in branch]
    good=done[-1] and all(done)
    status.append(dict(s=s,h=h,k=k,cluster=branch[-1],all_members=done[-1],blank=done[0],pair_a=done[1],pair_b=done[2],material_eligible=good,
      selected=bool(good and selected is None),observables='mean absolute equivalent width all and each isolated arm <0.005 um; maximum interior cell filling difference <0.1'))
    if selected is not None:continue
    if done[-1] is None:
     if k==2:
      pkg='try2_'+s+'_'+str(round(h*1000))
      if not (D/('triangle_'+pkg+'.queue.jsonl')).exists():
       commit(pkg,[spec(s,h,k,sets(s)[-1],.99+i*.0004+ii*.002)])
     selected='waiting';continue
    if done[-1]==False or False in done:continue
    if not good:
     pkg='controls_'+s+'_'+str(round(h*1000))+'_'+str(k)
     if not (D/('triangle_'+pkg+'.queue.jsonl')).exists():
      pending=[spec(s,h,k,q,.91+i*.002+ii*.014+j*.0003) for j,q in enumerate(sets(s)[:-1])]
      assert [t['id']for t,_ in pending]==branch[:-1]
      commit(pkg,pending)
     selected='waiting';continue
    selected=k
    pkg='wave_'+s+'_'+str(round(h*1000))
    if (D/('triangle_'+pkg+'.queue.jsonl')).exists():continue
    order=[]
    for j,(q,index) in enumerate(zip(sets(s),branch)):
     priority=(11.412 if not ii else 12.921)+i*(.84 if not ii else 1.207)+.002*j
     r,b=spec(s,h,k,q,priority,index=False)
     assert r['id']==index.replace('trmat_','trwave_')
     assert b['hash']==data[index][0]['ind_sha']==sha(W/index/'design.ind')
     r.update(deps=[index],material_id=index)
     order.append((r,b))
    assert len(order)==4
    save(G/(pkg+'.json'),dict(source=s,h=h,criterion=k,created=time.time(),material_digest=sha(W/'material_checks.csv'),controls=[data[k]for k in branch],frozen=[q for _,q in order]))
    commit(pkg,order)
 table(G/'release.csv',status);print('selected',[(z['s'],z['h'],z['k'])for z in status if z['selected']])
if __name__=='__main__':run()

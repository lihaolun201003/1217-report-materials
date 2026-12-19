"""Quarter domain allowed only for the aligned Ey input of a symmetric 90 degree crossing.
The inferred P4 power is never a separate datum or reciprocity measurement.
"""
from controls import *
def queue():
 rows=[];stash=[];tab=[]
 def add(tag,h,prio,**kw):
  for j in build(tag,90,h,'P1',prio,quadrant=True,pml=2.4,**kw):
   j['id']='quad_'+j['id'][5:]
   relabel(j,'new');d=R/j['cwd'];m=load(d/'meta.json')
   assert j['ram']<5700 and j['vram']<7000 and m['domain'][0]==0
   p=tag=='quarter' and h==.18
   (rows if p else stash).append(j)
   tab.append(dict(id=j['id'],grid=h,role='pilot' if p else 'wait for agreement',plane=m['plane_radius'],pml=m['pml'],ct=m['ct'],nx_box=m['x'],z_box=m['z'],
                   ram=j['ram'],vram=j['vram'],design_sha=sha(d/'design.ind'),scope='P1 to P2,P3 only. P4 excluded.'))
 # Original unmodified x/y high side, same aperture, same planes as the half-domain probe.
 for h,prio in [(.18,8.11),(.15,10.41),(.12,10.51),(.10,12.40),(.08,13.99)]:
  add('quarter',h,prio,fixed=[21.6,23.4,25.2,30.6],box_size=(34.2,10.8,34.2))
 for h,prio in [(.12,12.46),(.10,12.49),(.08,13.86),(.06,14.29)]:
  add('mini',h,prio,fixed=[13.2,14.4,15.6,21.6],box_size=(19.2,10.8,25.2))
 table(D/'quarter_plan.csv',tab)
 atomic(D/'quarter.reserve.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in stash)))
 commit('quarter',rows)
if __name__=='__main__':queue()


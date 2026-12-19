"""Native matched controls drawn from the actual angle distribution.
Retain local tangent and original event separately. Do not equate a tangent to a curved structure.
"""
from controls import *
import gzip
from collections import Counter
def layout(theta):
 a=math.radians(theta)
 # Co-locate every ordinary measurement. For shallow crossings increase the port offset
 # until the aperture has at least 8 um physical clearance from the other core.
 if theta>=43:return dict(fixed=[21.6,23.4,25.2,30.6],box_size=(34.2,10.8,34.2),pml=2.4)
 coord=lambda u:round(3.6*math.ceil((u-1e-9)/3.6),9)
 near=coord((8*abs(math.cos(a))+3.5+8.)/math.sin(a))
 radius=round(near+10.8,9)
 x=coord(radius*math.sin(a)+8.*math.cos(a)+2.9)
 z=coord(max(radius,radius*math.cos(a)+8.*math.sin(a))+2.9)
 return dict(fixed=[near,round(near+3.6,9),round(near+7.2,9),radius],box_size=(x,10.8,z),pml=2.4)
def plan():
 src=next(R.glob('09_*/directed_events_5098.csv.gz'));assert src.is_file()
 with gzip.open(src,'rt',encoding='utf-8-sig') as g:items=list(csv.DictReader(g))
 assert len(items)==5098
 key=lambda r:round(abs(float(r['folded_deg'])),8)
 n=Counter(key(r)for r in items)
 assert len(n)==669
 sel={a:'frequency' for a,q in n.most_common(12) if a!=90}
 for board in ['G4','variable_radius']:
  obs=[r for r in items if r['board']==board]
  p=min(obs,key=key)
  sel[key(p)]='minimum_'+board
  b=max(obs,key=lambda r:float(r['old_fund_anchor_tangent_db']or -999))
  if key(b) in sel:sel[key(b)]+='_peak_tangent'
  else:sel[key(b)]='peak_tangent_'+board
 for board,i in [('G4','29'),('variable_radius','508')]:
  p=next(r for r in items if r['board']==board and r['event']==i)
  if key(p)not in sel and key(p)!=90:sel[key(p)]='named_'+board+'_'+i
 rows=[];dirs=set();trace=[];skip=[]
 for i,(theta,role)in enumerate(sel.items()):
  domain=layout(theta);links=[r for r in items if key(r)==theta]
  levels=[.18,.15]if theta>=43 else [.24,.20]
  if theta>=43 and i<3:levels+=[.12]
  for j,h in enumerate(levels):
   proj=make(theta,h,'P1',True,**domain)[1]
   cells=proj['estimated_cells'];host=round(170+cells*70/2**20);device=round(275+cells*85/2**20)
   if host>5090 or device>6610:
    skip.append(dict(angle_deg=theta,grid=h,why='estimated full host staging exceeds admission',host=host,vram=device,alternative=levels[0]));continue
   pilot=(i in [0,1,2] or role.startswith('minimum'))
   rank=(11.94+i*.019 if pilot and j==0 else 16.81+i*.014 if j==0 else 22.20+i*.017 if j==1 else 24.81+i*.017)
   for job in build('site',theta,h,'P1',rank,**domain):
    relabel(job,'new');path=R/job['cwd']
    assert path not in dirs and job['vram']==device and job['ram']==host
    dirs.add(path);m=load(path/'meta.json')
    rows.append(job);trace.append(dict(id=job['id'],angle_deg=theta,signed_example=links[0]['folded_deg'],grid=h,priority=job['priority'],why=role,
      n_directed=len(links),G4=sum(r['board']=='G4'for r in links),variable_radius=sum(r['board']=='variable_radius'for r in links),reference_events='|'.join(sorted({q['board']+'#'+q['event']for q in links})),
      r1=m['plane_radius'][0],r2=m['plane_radius'][1],r3=m['plane_radius'][2],source=m['source_radius'],host=host,vram=device,design=sha(path/'design.ind'),geometry_database=sha(src),
      applicability='ideal tangent, common 7um square, no bend or receiver continuation'))
 table(D/'site_angle_controls.csv',trace);table(D/'site_angle_resource_audit.csv',skip,['angle_deg','grid','why','host','vram','alternative'])
 print('selected',len(sel),'resource deferrals',len(skip),'tally',Counter(v['grid']for v in trace))
 commit('site_angles',rows)
if __name__=='__main__':plan()

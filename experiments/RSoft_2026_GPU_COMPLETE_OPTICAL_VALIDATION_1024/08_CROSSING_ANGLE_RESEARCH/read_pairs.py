"""Port, blank, mesh and domain gates for P0-compatible relative quantities. No absolute XT admission."""
from pathlib import Path
import sys,collections,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
from p0_2026 import HQ,H,p
def verify(d,m):
 t=(d/'log.txt').read_text(errors='replace')
 assert 'Using GPU Enabled Code' in t and 'Actual Computation Time' in t
 with (d/'out.tmn').open() as f:
  ids,kinds,cids=[[int(q) for q in f.readline().split(':')[1].split()] for _ in range(3)]
  a=np.loadtxt(f,ndmin=2)
 assert len(a)>100 and abs(a[-1,0]-m['stop'])<.7 and a.shape[1]==len(ids)+1 and np.isfinite(a).all() and np.all(np.diff(a[:,0])>0)
 return p.native_tmn(d)
def main():
 old=read(H/'04_mesh_convergence/p0_native_observables.csv')
 ref={(float(r['angle_deg']),float(r['grid_um']),r['port'],float(r['distance_um']),r['scope']):r for r in old}
 work=collections.defaultdict(dict)
 for k,d,j in jobs('fw_%'):
  if d.parent!=HQ/'jobs':continue
  m=load(d/'meta.json')
  if m.get('format','p0')!='p0':continue
  work[k.rsplit('_',1)[0]][bool(m['pair'])]=(d,m,j)
 rows=[];sc=[];failed=[];meta=[]
 for key,arms in work.items():
  if len(arms)!=2:continue
  try:
   (d,m,j),(ctrl,cm,cj)=arms[True],arms[False]
   assert all(m[k]==cm[k] for k in ('planes','angle_deg','h','pml','stop','x','y','z','half'))
   angle,h,planes=m['angle_deg'],m['h'],m['planes']
   assert len(planes)==3
   a=verify(d,m);b=verify(ctrl,cm)
   p.PORTS=tuple(planes)
   obs=p.optical_results(a,b)
   for r in obs:
    distance=r['distance_um']
    delta=math.radians(angle)
    # x-axis distance from nearest aperture endpoint to the second core in its normal direction
    cleared=distance*math.sin(delta)-8*abs(math.cos(delta))-3.5
    historic=ref.get((angle,h,r['port'],distance,r['scope']),{}) if m['series']=='same' else {}
    item=dict(id=key,series=m['series'],angle=angle,grid=h,stop=m['stop'],pml=m['pml'],half=m['half'],precision_requested=m['precision'],**r,aperture_to_core_um=cleared,aperture_clear=cleared>0,absolute_xt_db=None,absolute_status='UNRESOLVED',pair=d.relative_to(R).as_posix(),blank=ctrl.relative_to(R).as_posix())
    for col in ('excess_il_db','xt_candidate_db','native_input_overlap_min','pair_tail_ratio','control_tail_ratio'):
     if historic.get(col) and r.get(col) is not None:item['diff_2026_2020_'+col]=r[col]-float(historic[col])
    rows.append(item)
   these=rows[-len(obs):];q=[v for v in these if v['port']=='P2' and v['scope']=='fund']
   il=[v['excess_il_db'] for v in q if v.get('excess_il_db') is not None]
   ok=bool(len(il)==3 and min(x['aperture_to_core_um'] for x in q)>0 and np.ptp(il)<=.005 and max(x['tail_delta_db'] for x in q)<=.005)
   status='PARTIALLY_VALIDATED' if ok else 'UNCONVERGED'
   for k in (j['id'],cj['id']):
    sc.append(dict(id=k,status=status,evidence=HQ.name+'/matching_pairs.csv',reason='匹配参考和三面初筛，绝对方向串扰未准入。' if ok else '入射、孔径、端面或时间窗至少一项不合格。'))
   mrow=dict(id=key,angle_deg=angle,grid_um=h,series=m['series'],ct=m['stop'],pml=m['pml'],half=m['half'],precision=m['precision'],min_input=min(x['native_input_overlap_min'] for x in q),P2_fund_center_db=q[1].get('excess_il_db'),P2_plane_span_db=float(np.ptp(il)) if len(il)==3 else None,all_apertures_clear=all(x['aperture_clear'] for x in q),relative_joint_screen=ok,center_margin_um=q[1]['aperture_to_core_um'],historic_delta_db=q[1].get('diff_2026_2020_excess_il_db'),wall_s_pair=j['elapsed'],wall_s_blank=cj['elapsed'],exact_legacy_deck=m['previous_input_match'] and cm['previous_input_match'])
   for r in these:
    if r['distance_um']!=planes[1]:continue
    if r['port']=='P2' and r['scope']!='fund':mrow['P2_six_center_db']=r.get('excess_il_db')
    if r['port'] in ('P3','P4'):
     port=r['port'];mrow.update({port+'_local_overlap_db':r.get('xt_candidate_db') if r['aperture_clear'] else None,port+'_threshold_db':r.get('conditional_xt_threshold_db'),port+'_blank_db':db(r.get('control_tail_ratio')),port+'_status':r['status'] if r['aperture_clear'] else 'aperture_intersects_core'})
   meta.append(mrow)
  except Exception as exc:
   traceback.print_exc();failed.append(dict(key=key,detail=repr(exc)))
 table(HQ/'individual_ports.csv',rows);table(HQ/'matching_pairs.csv',meta);table(HQ/'fw.science.csv',sc)
 save(HQ/'extraction.json',dict(complete=len(meta),errors=failed))
 print('complete',len(meta),failed);assert not failed
if __name__=='__main__':main()


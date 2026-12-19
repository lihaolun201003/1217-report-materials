"""Long-domain convergence with physical port planes fixed, including the actual source.
One family per angle. Preserve DFT / launch parameters / continuous material and PML geometries.
"""
from timefront import *
def run():
 assert not (W/'mesh_lock.json').exists()
 plan=[];try0=[]
 cases=[(5,.24,.20,11.193),(10,.20,.18,11.700),(15,.18,.15,12.230),(20,.18,.15,12.364),(30,.18,.15,12.522),(5,.24,.18,13.267),(10,.2,.15,14.220),
   (15,.18,.12,16.041),(20,.18,.12,16.22),(30,.18,.12,15.787)]
 for a,b,h,p in cases:
  tag='smooth'if a==5 else 'finish';old=f'{tag}_{a}_{round(1000*b)}_P1_'
  base=load(D/'jobs'/(old+'off')/'meta.json')
  kw=dict(fixed=base['plane_radius']+[base['source_radius']],box_size=[base[v]for v in 'xyz'],extra='fdtd_ramp_time = 157.2\n')
  n=make(a,h,**kw)[1]
  extra=base['ct']-n['ct']
  assert extra>=0
  for j in build(tag,a,h,'P1',p,extra_ct=extra,**kw):
   relabel(j,'new');d=R/j['cwd'];m=load(d/'meta.json')
   suffix='on' if m['active']else 'off';f0=D/'jobs'/(old+suffix)/'design.ind'
   def ident(f):return re.sub('(?m)^(?:grid_size|grid_size_y|step_size) = .*\\n','',f.read_text())
   assert ident(f0)==ident(d/'design.ind'),(f0,d)
   assert m['plane_radius']==base['plane_radius'] and m['ct']==base['ct']
   dt={.2:.109167,.18:.081875,.15:.081875,.12:.0655}[h];delay=ng(h,dt)*(m['plane_radius'][-1]+m['source_radius'])
   reserve=m['ct']-delay-314.4-100*1.31
   assert reserve>86
   plan.append(dict(id=j['id'],ref='port_'+f0.parent.name,tag=tag,angle=a,h=h,old_h=b,active=m['active'],dt=dt,ct=m['ct'],ramp_ct=157.2,after_rise96=reserve,axial_delay=delay,
    n=m['estimated_cells'],ram=j['ram'],vram=j['vram'],old_sha=sha(f0),sha=sha(d/'design.ind'),match_all_except_spatial_step=True))
   try0.append(j)
 assert max(q['vram'] for q in try0)<7090 and max(q['ram']for q in try0)<5500
 table(W/'mesh_lock.csv',plan)
 save(W/'mesh_lock.json',dict(created=time.time(),sha=sha(W/'mesh_lock.csv'),claim='fixed same nominal design, wave file, DFT, Y symmetry, PML, stop time and physical sampling planes across h. Actual Yee timesteps differ by CFL. Verify input orientation, measured timing, delivery and separate signed front and modal powers, not a blanket XT certificate.'))
 commit('shallow_mesh',try0)
if __name__=='__main__':run()

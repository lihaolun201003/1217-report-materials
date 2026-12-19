"""First incident checks use identical geometry and independent one-factor changes."""
from ports import *
def relabel(j,flavor):
 d=R/j['cwd'];p=d/'design.ind'
 if (d/'task.json').exists():return
 data=p.read_text()
 if flavor in ['aligned','align_shift','aligned0']:
  data=data.replace('launch_align_file = 0','launch_align_file = 1')
 if flavor in ['new','old','align_shift']:
  q=D/'aligned'/('old' if flavor=='old' else 'new')
  for tag in COMPONENTS:
   nm=f'mode_{tag}.m01'
   dest=d/('lin_'+tag+'.m01')
   if not dest.exists():os.link(q/nm,dest)
   assert sha(q/nm)==sha(dest)
  data=data.replace('launch_file = mode_ey.m01','launch_file = lin_ey.m01')
 p.write_text(data,encoding='ascii')
 save(d/'meta.json',dict(load(d/'meta.json'),source_variant=flavor))
def trial():
 rows=[]
 for i,variant in enumerate(('wg','full','aligned')):
  q=build(variant,90,.18,'P1',prio=1.05+.01*i,half=variant!='full',method='wg' if variant=='wg' else 'file',mode=0 if variant=='wg' else 1)
  for j in q:relabel(j,variant)
  rows+=q
 commit('launch_pilot',rows)
def more():
 rows=[]
 for i,(tag,kind,half,a,src) in enumerate([('lin','new',True,90,'P1'),('linfull','new',False,90,'P1'),('linold','old',True,90,'P1'),('lin','new',True,45,'P1'),('lin','new',True,90,'P3'),('lin','new',True,45,'P3')]):
  q=build(tag,a,.18,src,prio=1.10+.01*i,half=half)
  for j in q:relabel(j,kind)
  rows+=q
 commit('linear_pilot',rows)
if __name__=='__main__':
 if len(sys.argv)>1:more()
 else:trial()


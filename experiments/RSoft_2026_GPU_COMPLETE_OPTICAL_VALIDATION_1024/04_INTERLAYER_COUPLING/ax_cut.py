from actual3d import *
def variant(key,h,idx,direction,prio,**kw):
 j,b=emit(key,h,True,idx=idx,**kw);cid=j['id'].replace('axmat_',f'axmat_c{direction}_')
 orig=R/j['cwd'];dest=orig.with_name(cid);dest.mkdir(exist_ok=True)
 for p in [orig/'design.ind',*orig.glob('*.m01')]:
  f=dest/p.name
  if not f.exists():os.link(p,f)
  assert sha(f)==sha(p)
 j.update(id=cid,cwd=dest.relative_to(R).as_posix(),priority=prio)
 j['cmd']+=[f'fdtd_cut_direction={direction}']
 if not (dest/'task.json').exists():save(dest/'meta.json',dict(load(orig/'meta.json'),id=cid,cut=direction))
 b.update(id=cid,direction=direction)
 return j,b
def do():
 q=[]
 for i,direction in enumerate([3,1]):
  q.append(variant('Z1778_396_393',.20,0.,direction,.840+.0004*i))
 commit('ax_cuts',q)
if __name__=='__main__':do()

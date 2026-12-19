from actual3d import *
import sqlite3
def probe(key,h,tag,prio,idx=0.,**opts):
 j,b=emit(key,h,True,idx=idx,**opts);cid=j['id'].replace('axmat_',f'axmat_{tag}_')
 orig=R/j['cwd'];dest=orig.with_name(cid);dest.mkdir(exist_ok=True)
 for p in [orig/'design.ind',*orig.glob('*.m01')]:
  f=dest/p.name
  if not f.exists():os.link(p,f)
  assert sha(f)==sha(p)
 m=load(orig/'meta.json');c=0;phys=None
 if tag=='single':
  c=3;j['cmd']+=['fdtd_gpu=0','fdtd_mpi_enable=0','fdtd_cut_direction=3']
 elif tag=='bp':
  j['cmd']=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1','sim_tool=ST_BEAMPROP','index_profile=1',f'domain_min={idx}',f'domain_max={idx}','slice_display_mode=DISPLAY_CONTOURMAPXY']
  j['ram']=145
 elif tag in ('ys','yr'):
  ypos=m['center_source' if tag=='ys' else 'center_receiver']['y'];phys=ypos;c=2
  j['cmd']=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1','index_profile=1','fdtd_index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXZ',f'slice_position_y={ypos:.10f}']
 else:raise ValueError(tag)
 j.update(id=cid,cwd=dest.relative_to(R).as_posix(),priority=prio)
 if not (dest/'task.json').exists():save(dest/'meta.json',dict(m,id=cid,cut=c,instrument=tag,height_probe=phys))
 b.update(id=cid,direction=c,method=tag,y=phys)
 return j,b
def do():
 q=[];ref=read(W/'ax_profile.csv')
 for i,t in enumerate(ref):
  key=t['layout'];h=float(t['h'])
  for a,tag in enumerate(['bp','ys','yr']):
   q.append(probe(key,h,tag,.808+i*.002+a*.0003))
  if not i:q.append(probe(key,h,'single',.8088))
 commit('ax_proof',q)
def obsolete():
 # The mid-height default is cladding for both guides and has no diagnostic value.
 with sqlite3.connect(A/'jobs.sqlite',timeout=30)as db:
  db.execute('begin immediate')
  links=[]
  for r in read(W/'ax_profile.csv'):
   old=r['id'];s=db.execute("select state from jobs where id=?",(old,)).fetchone()
   if s is None or s[0]!='NOT_STARTED':continue
   repl=[old.replace('axmat_',f'axmat_{t}_')for t in ['ys','yr','bp']]
   assert all(db.execute("select id from jobs where id=?",(x,)).fetchone()for x in repl)
   err=dict(exception='Uninformative mid-cladding slice superseded by height-specific XZ and CPU XY probes.',replacement=repl[0],siblings=repl,ts=time.time())
   assert db.execute("update jobs set state='BLOCKED',details=? where id=?and state='NOT_STARTED'",(json.dumps(err),old)).rowcount==1
   links.append(dict(prior=old,**err))
  table(W/'default_replacements.csv',links);db.commit();print(len(links))
if __name__=='__main__':
 if 'obsolete'in sys.argv:obsolete()
 else:do()

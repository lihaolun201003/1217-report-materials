"""Discriminate the built-in 3D fiber launch cutoff from square-core eigenmodes.
FullWAVE manual, Launch Type and Mode. The physical guide remains 7 x 7 in every case."""
from standards import *
def declare():
 vscale=math.pi*math.sqrt(1.5065**2-1.5**2)/1.31
 cutoff=2.404825557695773
 plans=[];catalog=[]
 src=D/'standards'/'odd'
 j0=json.loads(next(x for x in (D/'standards.queue.jsonl').read_text().splitlines() if json.loads(x)['id']=='pnx_odd'))
 text=(src/'design.ind').read_text()
 assert text.count('launch_mode = 1\n')==2
 for mode,width in [(1,7.0),(1,8.),(-1,8.),(1,7.25)]:
  if width==7.0:key='odd';d=src
  else:
   key='fiberLP_'+('x'if mode==1 else'y')+'_'+str(round(width*100))
   d=src.with_name(key);d.mkdir(exist_ok=True)
   new=text.replace('launch_mode = 1\n',f'launch_mode = {mode}\n')
   new=new.replace('\tlaunch_mode =',f'\tlaunch_width = {width}\n\tlaunch_height = {width}\n\tlaunch_mode =')
   new=new.replace('\nlaunch_mode =',f'\nlaunch_width = {width}\nlaunch_height = {width}\nlaunch_mode =')
   p=d/'design.ind'
   if not p.is_file():p.write_text(new,encoding='ascii')
   assert p.read_text()==new and new.count('launch_width =')==2
   save(d/'meta.json',dict(load(src/'meta.json'),mode=mode,lp_control=True,circular_launch_width=width,launch_note='analytic LP diagnostic, physical width 7 and height 7'))
   plans.append(dict(j0,id='pnx_'+key,cwd=d.relative_to(R).as_posix(),priority=10.57+.003*len(plans)))
  catalog.append(dict(id='pnx_'+key,mode=mode,launch_width=width,guide_width=7,guide_height=7,analytic_V=width*vscale,cutoff_V=cutoff,predicted_width=cutoff/vscale,lp11_exists_in_fiber=width*vscale>cutoff,sha=sha(d/'design.ind')))
 table(D/'analytic_fiber_control.csv',catalog)
 atomic(D/'fiber_control.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(p)+'\n'for p in plans)))
if __name__=='__main__':declare()

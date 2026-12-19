"""Freeze matched XZ profiles. No native propagation until the headers, height and area have been read back."""
from tri_volume import *
def height(src,h,priority):
 ref=W/(f'trmat_center8_{src}_{round(1000*h)}_'+'-'.join([src]+sets(src)[-1]))
 q=load(ref/'meta.json');assert q['profile_sha']==sha(ref/'union.cpf')
 out=[]
 j0=json.loads(next(x for x, in sqlite3.connect(A/'jobs.sqlite').execute("select spec from jobs where id=?",(ref.name,))))
 for i,b in enumerate([math.floor(3.5/h-.5),round(3.5/h),math.ceil(3.5/h+.5)]):
  y=round(b*h,8)
  name=ref.name.replace('trmat_','trheight_')+f'_j{b}'
  d=W/name;d.mkdir(exist_ok=True)
  for f in [ref/'design.ind',ref/'union.cpf',*ref.glob('lin_*.m01')]:
   if not (d/f.name).exists():os.link(f,d/f.name)
   assert sha(f)==sha(d/f.name)
  if not (d/'task.json').exists():save(d/'meta.json',dict(q,index_parent=ref.name,probe_y=y,expected_y_fill=max(0.,min(1.,(3.5-y)/h+.5))))
  cmd=[f'slice_position_y={y}'if a.startswith('slice_position_y=')else a for a in j0['cmd']]
  assert f'slice_position_y={y}'in cmd
  j=dict(j0,cmd=cmd,id=name,cwd=d.relative_to(R).as_posix(),priority=priority+i*.00013)
  out.append((j,dict(id=name,design_sha=q['design_sha'],parent=ref.name,h=h,y=y,nominal_height=7,index_parent=ref.name)))
 return out
def prepare(s,h):
 pkg=f'center8_{s}_{round(1000*h)}';arr=[]
 for i,q in enumerate(sets(s)):
  if (s,h,i)==('559',.24,3):continue
  j,b=publish(s,h,q,'center8',.864+i*.00025+(.004 if h==.18 else 0)+['559','744','980'].index(s)*.01,True,8)
  arr.append((j,b))
 commit(pkg,arr)
def schedule():
 specs=[]
 for i,(s,h,what)in enumerate([('559',.24,'elevation'),('559',.24,'prepare'),('559',.18,'prepare'),('744',.24,'prepare'),('980',.24,'prepare')]):
  ident=f'prep_v8_{s}_{round(h*1000)}_{what}';path=A/'post'/ident;path.mkdir(parents=True,exist_ok=True)
  if what=='elevation':
   after=['trmat_center8_559_240_559-744-980']
  elif i>2:after=['trmat_center8_559_240_559-744','trmat_center8_559_240_559-980']
  else:after=[]
  specs.append(dict(id=ident,cwd=path.relative_to(R).as_posix(),lane='post',cmd=['python',os.path.relpath(Path(__file__).resolve(),path),what,s,str(h)],
    expects=[],priority=.93+.001*i,threads=1,ram=168 if what=='elevation'else (590 if h==.18 else 356),group='volume_preparation',limit=1,timeout=3200,deps=after))
 atomic(D/'volume_prep.queue.jsonl',lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j in specs)))
 print(len(specs))
if __name__=='__main__':
 if len(sys.argv)<2:schedule()
 elif sys.argv[1]=='elevation':commit('elevation_'+sys.argv[2]+'_'+str(round(1000*float(sys.argv[3]))),height(sys.argv[2],float(sys.argv[3]),.827))
 elif sys.argv[1]=='prepare':prepare(sys.argv[2],float(sys.argv[3]))

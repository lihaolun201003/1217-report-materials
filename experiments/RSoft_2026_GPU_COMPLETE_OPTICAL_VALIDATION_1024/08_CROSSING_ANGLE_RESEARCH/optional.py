"""Actual auxiliary launch controls and explicitly requested 2026 native index diagnostic."""
from migrate import *
def make(d,src,j,domain,fields):
 d.mkdir(parents=True,exist_ok=True)
 assert sha(src)==j['sha256']
 base=src.read_bytes()
 if domain=='compact':
  base=b'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = 1\n'+base
 design=d/'design.ind'
 if not design.exists():design.write_bytes(base)
 assert design.read_bytes()==base
 for f in fields:
  t=d/f.name
  if not t.exists():os.link(f,t)
  assert sha(f)==sha(t)
 save(d/'meta.json',dict(**j,method_2026=domain,registered_2026_sha=sha(design)))
def prepare(index_all=False):
 queue=[]
 files=read(X/'compact_auxiliary_48.csv')
 assert all(sha(X/u['path'])==u['sha256'] for u in files)
 stem=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
 for j in read(X/'compact_optional_4.csv'):
  d=J/('compact_'+Path(j['relative_ind']).stem)
  make(d,X/j['relative_ind'],j,'compact',[X/u['path'] for u in files])
  queue.append(dict(id=d.name,lane='gpu',cmd=stem,cwd=d.relative_to(R).as_posix(),expects=['out.tmn','out.txt','log.txt'],priority=12.85+len(queue)*.01,threads=1,ram=1450,vram=1980,timeout=32000,deps=[],gpu_limit=1,precision_requested='single'))
 pending={v['baseline']:v['case_id'] for v in read(X/'P3_pending_342.csv') if v['signal']=='index_diagnostic'}
 for j in read(X/'P3_roles.csv'):
  base=j['case_id'].removesuffix('_baseline')
  if j['signal']!='baseline' or base not in pending or (not index_all and base!='a60_g0.24'):continue
  src=X/j['relative_ind']
  d=J/('idx7_'+base+'_'+j['role']);make(d,src,dict(**j,registered_request=pending[base]),'native XZ dielectric index data at y=0, no time stepping',list(src.parent.glob('mode_*.m??')))
  queue.append(dict(id=d.name,lane='cpu',cmd=stem+['index_profile=1','fdtd_index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXZ','slice_position_y=0'],cwd=d.relative_to(R).as_posix(),expects=['out.ipf'],priority=1.28,threads=1,ram=295,timeout=480,deps=[],group='index_phase7',limit=1))
 atomic(D/'optional.queue.jsonl',lambda t:t.write_text(''.join(json.dumps(j)+'\n' for j in queue)))
 print(len(queue))
if __name__=='__main__':prepare('--all' in sys.argv)

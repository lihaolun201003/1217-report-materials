"""Protect full measurement periods and propagation time before running real shallow-angle jobs.
The old schedule is retained. Source, position, layout, mesh and monitors are unchanged.
"""
from timefront import *
import sqlite3
def target(m,tr):
 dt={.24:.109167,.2:.109167,.18:.081875,.15:.081875}[m['h']]
 dist=m['plane_radius'][-1]+m['source_radius']
 # Empirical 2T rise support from two geometries plus >96 complete late periods.
 v=ng(m['h'],dt);ct=int(math.ceil(v*dist+2*tr+1.31*100+max(95,.095*v*dist)))
 return dict(dt=dt,expected=v*dist,ng=v,ct=ct,dist=dist)
def copy(d,m,tag,pri,ct,tr):
 root=D/'jobs'/d.name.replace(d.name.split('_')[0]+'_',tag+'_',1)
 root.mkdir(exist_ok=True)
 prior=load(d/'meta.json');q=load(d/'task.json') if (d/'task.json').exists() else None
 assert not (root/'task.json').exists()
 body=(d/'design.ind').read_text()
 txt=re.sub('(?m)^fdtd_ramp_time = .*\\n','',body)
 txt=re.sub('(?m)^fdtd_stop_time = .*$','fdtd_stop_time = '+str(ct),txt)
 txt=f'fdtd_ramp_time = {tr}\n'+txt
 assert txt.count('fdtd_ramp_time = ')==1
 for f in d.glob('*.m??'):
  a=root/f.name
  if not a.exists():os.link(f,a)
  assert sha(f)==sha(a)
 path=root/'design.ind'
 if not path.exists():path.write_text(txt,encoding='ascii')
 assert path.read_text()==txt
 save(root/'meta.json',dict(prior,series=tag,key=root.name.rsplit('_',1)[0],ct=ct,ramp_ct=tr,replaces='port_'+d.name))
 with sqlite3.connect(A/'jobs.sqlite',timeout=30) as con:
  orig=con.execute("select spec from jobs where id=?",('port_'+d.name,)).fetchone()
 j=json.loads(orig[0]);assert not j['deps'] and j['lane']=='gpu'
 j.update(id='port_'+root.name,cwd=root.relative_to(R).as_posix(),priority=pri)
 if prior['h']<=.20 and prior['angle']<7:j['timeout']=36000
 return j
def prepare():
 assert not (W/'finish_lock.json').exists()
 plan=[];jobs0=[];links=[]
 with sqlite3.connect(A/'jobs.sqlite',timeout=20)as con:
  choices=con.execute("select id,state,spec,priority from jobs where id glob 'port_site_*' or id glob 'port_smooth_*' order by priority").fetchall()
 for k,state,j,pr in choices:
  x=json.loads(j);d=R/x['cwd'];m=load(d/'meta.json')
  a=m['angle'];h=m['h'];tr=157.2;kind=m['series']
  if kind=='smooth' and a==5 or kind=='site' and a>12:continue
  timing=target(m,tr)
  if kind=='site':
   assert state=='NOT_STARTED';tag='siteCW';priority=pr
  else:
   tag='finish';priority={10:11.051,15:11.175,20:11.372,30:11.429}[a]+m['active']*.0001
  row=copy(d,m,tag,priority,timing['ct'],tr)
  new=R/row['cwd']/'design.ind';old=d/'design.ind'
  def original(path):return re.sub(r'(?m)^fdtd_(?:ramp|stop)_time = .*\n','',path.read_text())
  assert original(new)==original(old)
  base=dict(id=row['id'],ref=k,tag=tag,h=h,angle=a,active=m['active'],ramp_ct=tr,old_ct=m['ct'],new_ct=timing['ct'],dt=timing['dt'],ng=timing['ng'],nominal_delay=timing['expected'],
    old_after_group_ct=m['ct']-timing['expected'],new_after_group_ct=timing['ct']-timing['expected'],new_final96_clearance=timing['ct']-timing['expected']-2*tr-100*1.31,
    old_sha=sha(old),new_sha=sha(new),same_device=True,replaced=kind=='site',reason='Group delay & observed ramp support, 96 full periods plus margin. Original aperture, branch, launch wavefunction and plane positions fixed.')
  plan.append(base);jobs0.append(row)
  if kind=='site':links.append(base)
 assert len(links)==16 and len(plan)==24
 table(W/'finish_lock.csv',plan);table(D/'site_time_replacements.csv',links)
 save(W/'finish_lock.json',dict(created=time.time(),sha=sha(W/'finish_lock.csv'),calibration_sha=sha(W/'rise_summary.csv'),choice='T90-T10 timing of two blanks. Lock model B for new delays. Assess input shape residual under 1 cT separately from 96 period net flux and all mode gates.'))
 commit('finish',jobs0)
def retire():
 with sqlite3.connect(A/'jobs.sqlite',timeout=30)as db:
  db.execute('begin immediate');stamp=time.time()
  rows=read(D/'site_time_replacements.csv');assert len(rows)==16
  for v in rows:
   j=db.execute("select spec from jobs where id=?",(v['id'],)).fetchone()
   assert j and sha(R/json.loads(j[0])['cwd']/'design.ind')==v['new_sha']
   old=db.execute("select state,spec from jobs where id=?",(v['ref'],)).fetchone()
   assert old[0]=='NOT_STARTED'and sha(R/json.loads(old[1])['cwd']/'design.ind')==v['old_sha']
   assert not any(v['ref']in json.loads(s).get('deps',[])for s, in db.execute("select spec from jobs where spec like ? and id!=?",('%'+v['ref']+'%',v['ref'])))
   details=dict(exception='Time window superseded by '+v['id']+' after measuring axial group delay and rise. See 03_DIRECTIONAL_CROSSTALK/site_time_replacements.csv',replacement=v['id'],old_sha=v['old_sha'],new_sha=v['new_sha'],ts=stamp)
   assert db.execute("update jobs set state='BLOCKED',details=? where id=? and state='NOT_STARTED'",(json.dumps(details),v['ref'])).rowcount==1
  db.commit()
 print(len(rows))
if __name__=='__main__':
 if 'retire'in sys.argv:retire()
 else:prepare()

"""Scope the launch at global AND local level after the position intervention.
A task ID belongs to a plan item, not to a file hash. A revised spec carries both hashes.
Never change a launched task or a frozen historical file. Do not hold SQL while creating inputs.
"""
from pathlib import Path
import sys,shutil,collections
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent;X=D/'reconstructed';J=D/'declared'
sys.path.insert(0,str(X));from control_aliases import group,fields,HEADER
def records(name):
 return [json.loads(x) for x in (D/(name+'.jsonl')).read_text(encoding='utf-8-sig').splitlines() if x]
def digest(x):return hashlib.sha256(x).hexdigest()
def write_immutable(f,x):
 if not f.is_file():atomic(f,lambda w:w.write_bytes(x))
 assert f.read_bytes()==x
def launch_body(src):
 lines=[x.strip()for x in src.splitlines() if x.lstrip().startswith(b'launch_')and b'='in x]
 assert [x.split(b' =')[0] for x in lines]==[b'launch_pathway',b'launch_type',b'launch_position_z'],lines
 assert lines[0]==b'launch_pathway = 1' and lines[1]==b'launch_type = LAUNCH_WGMODE'
 return b'\n'.join(lines)+b'\n'+src
def main():
 d=sqlite3.connect(A/'jobs.sqlite',timeout=20)
 orig=read(D/'migration_ledger.csv')
 ledger={(u['source'],u['case_id'],u['role']):u for u in orig}
 assert len(ledger)==len(orig)
 roles=read(X/'P3_roles.csv')+read(X/'P4_roles.csv')
 assert len(roles)==len(orig)
 f=D/'historical.queue.jsonl'
 if not (J/'frozen').exists():(J/'frozen').mkdir(parents=True)
 names=['historical.queue','conditional.pending','oversize.pending']
 for nm in names:
  snap=J/'frozen'/(nm+'.jsonl')
  if not snap.exists():shutil.copy2(D/snap.name,snap)
 def before(nm):
  return [json.loads(x)for x in (J/'frozen'/(nm+'.jsonl')).read_text(encoding='utf-8-sig').splitlines() if x]
 parsed={nm:before(nm) for nm in names};byid={j['id']:j for group0 in parsed.values()for j in group0}
 actual={k:(state,json.loads(t),priority)for k,state,t,priority in d.execute("select id,state,spec,priority from jobs where id glob 'fw_*' or id glob 'angf_*' or id glob 'p1h_*'")}
 for k,(st,j,p)in actual.items():
  if k.startswith('fw_'):byid[k]=j
 cache={};ledger2=[];q={};add={};extra={};seen=collections.Counter()
 basis=J/'basis';basis.mkdir(exist_ok=True)
 for src in (X/'decks/fullwave').glob('mode_*.m??'):
  tgt=basis/src.name
  if not tgt.exists():shutil.copy2(src,tgt)
  assert sha(tgt)==sha(src)
 aux,n=fields(basis);assert n==36
 # A known physical hash can satisfy more than one P3 role. Include external negative controls by exact hash.
 for k,(st,j,p)in actual.items():
  if k.startswith('p1h_') and j['lane']=='gpu' and j.get('physical_input_key'):
   cache[j['physical_input_key']]=k
 for i,u in enumerate(roles):
  ref=ledger[u['source'],u['case_id'],u['role']];old=ref['task'];action=ref['action']
  if u['engine']!='fullwave' or action=='historical_raw_retained':continue
  assert aux==u['auxiliary_set_sha256']
  original=(X/u['relative_ind']).read_bytes()
  assert digest(original)==u['sha256']==ref['design_sha']
  body=launch_body(original);physical=group('fullwave',digest(body),aux,None)
  binary=HEADER+body
  assert physical!=u['physical_input_key']
  state,task,p=actual.get(old,('',None,None))
  revised=old.startswith('angf_') and (not state or state=='NOT_STARTED')
  if physical in cache:
   target=cache[physical]
   if target.startswith('p1h_'):
    source=R/actual[target][1]['cwd']
    assert sha(source/'design.ind')==digest(binary) and fields(source)==(aux,n)
    reason='identical GL launch, previously executed in P1 position study'
   else:reason='same source and identical auxiliary mode set as a second planned role'
   if revised:assert target==old
  else:
   target=old if revised else 'angz_'+physical[:15]
   reason='unlaunched spec revised, original deck preserved' if revised else 'new GL arm compared with original local-only replica'
   cache[physical]=target
   original_spec=byid[old]
   folder=J/target;folder.mkdir(exist_ok=True)
   design=folder/'design.ind';write_immutable(design,binary)
   if action!='preserved_original_exceeds_single_card_plan':
    for src in basis.glob('mode_*.m??'):
     tgt=folder/src.name
     if not tgt.exists():os.link(src,tgt)
    assert fields(folder)==(aux,n)
   meta=dict(**u,job=target,physical_source=(X/u['relative_ind']).relative_to(R).as_posix(),archive_designed=False,
      changed_controls='LAUNCH_WGMODE, launch_pathway and launch_position_z at global and local scope. Single requested GPU device 0.',
      registered_2026_sha=digest(binary),original_task=old,gl_physical_key=physical,launch_scope='global_and_local',warning='position intervention demonstrated for 60deg. Need per-case arrival, input, aperture, drift and mesh checks')
   save(folder/'meta.json',meta)
   j=dict(original_spec,id=target,cwd=folder.relative_to(R).as_posix(),physical_input_key=physical,
          source_plan_key=u['physical_input_key'],launch_scope='global_and_local')
   if revised:
    if state:
     assert task['physical_input_key'] in [physical,u['physical_input_key']]
     assert not (R/task['cwd']/'task.json').is_file()
     j['priority']=p
    if u['source']=='P4' and float(u['angle_deg']) in (40,30)and float(u['dx_um'])==.24 and j['vram']<7100:
     j['priority']=10.59+i*.00001
    q[target]=j
   else:
    j['timeout']=50000
    j['priority']={.18:10.42,.1:14.94,.08:16.48}[float(u['dx_um'])]+i*.0001
    add[target]=j
  seen[reason]+=1
  ledger2.append(dict(source=u['source'],case_id=u['case_id'],role=u['role'],old_task=old,task=target,legacy_action=action,previous_state=state if state else 'pending',angle=u['angle_deg'],h=u['dx_um'],position_um=u['launch_position_request_um'],
    old_key=u['physical_input_key'],physical_key=physical,original_sha=u['sha256'],gl_design_sha=digest(binary),why=reason,launch_scope='global_and_local'))
 print('revised',len(q),'new',len(add),'aliases',seen)
 table(J/'revision_plan.csv',ledger2)
 # Validate paired roles and explicitly keep the external or pre-intervention replicas.
 pairs=collections.defaultdict(set)
 for a in ledger2:pairs[a['source'],a['case_id']].add(a['role'])
 assert all(w=={'control','pair'}for w in pairs.values())
 if '--commit' not in sys.argv:return
 patch={k:j for k,j in q.items()if k in actual}
 d.execute('begin immediate')
 for k,j in patch.items():
  st,spec=d.execute('select state,spec from jobs where id=?',(k,)).fetchone()
  assert st=='NOT_STARTED' and json.loads(spec)==actual[k][1]
  d.execute('update jobs set priority=?, spec=? where id=?',(j['priority'],json.dumps(j),k))
 d.commit()
 for nm,group0 in parsed.items():
  atomic(D/(nm+'.jsonl'),lambda t:t.write_text(''.join(json.dumps(q.get(w['id'],w))+'\n' for w in group0)))
 atomic(D/'declared_match.queue.jsonl',lambda t:t.write_text(''.join(json.dumps(j)+'\n' for j in add.values())))
 table(D/'launch_revision.csv',ledger2)
 save(J/'commit.json',dict(timestamp=time.time(),unstarted_revised=len(patch),additional=len(add),arm_file_sha=sha(D/'launch_revision.csv'),source_receipt=sha(D/'p1h_launch_z_effect.csv'),script=sha(Path(__file__))))
if __name__=='__main__':main()

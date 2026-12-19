"""Retire unused mixed-polarization half-domain launches with full evidence; issue paired, linearly polarized designs."""
from controls import *
def release():
 arm='lin';rows=[];ref=[]
 with sqlite3.connect(A/'jobs.sqlite',timeout=30) as db:
  rows0=db.execute("select id,state,spec,priority from jobs where id glob 'port_main_*' order by priority").fetchall()
  previous={k for k, in db.execute("select id from jobs")}
  for k,state,s,pr in rows0:
   j=json.loads(s);d=R/j['cwd'];m=load(d/'meta.json')
   v='port_lin_'+k[len('port_main_'):]
   ref.append(dict(original=k,state_before=state,new_id=v,reason='0.18 um test P1: mixed Ex/Ey half-domain 63.89% fundamental; aligned file 63.89%, polarization projection and full domain >99.99%. Replace only the unsupported launch.',before_ind_sha=sha(d/'design.ind'),checks='directional_summary.csv',mode_map='aligned/new/projection.json'))
   if v in previous or m['active']:continue
   q=build(arm,m['angle'],m['h'],m['src'],prio=pr if pr<8 else (9.2 if m['src']!='P1' else pr))
   for u in q:relabel(u,'new')
   rows+=q
  table(D/'half_source_replacements.csv',ref)
  assert len({r['id'] for r in rows})==len(rows)
  assert all(r['new_id'] in previous.union(r['id'] for r in rows) for r in ref)
  commit('linear',rows)
  for k,st,s,pr in rows0:
   if st!='NOT_STARTED':continue
   detail=dict(exception='Incompatible source polarization under half-domain mirror. Superseded by port_lin with same geometry and projected input. See 03_DIRECTIONAL_CROSSTALK/half_source_replacements.csv')
   db.execute("update jobs set state='BLOCKED',details=? where id=? and state='NOT_STARTED'",(json.dumps(detail),k))
  db.commit()
 cfg=load(A/'capacity.json');cfg['block']=[u for u in cfg.get('block',[]) if u!='port_main_'];save(A/'capacity.json',cfg)
if __name__=='__main__':release()


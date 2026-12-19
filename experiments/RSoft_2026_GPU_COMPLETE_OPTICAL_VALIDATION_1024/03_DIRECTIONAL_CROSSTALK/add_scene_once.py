"""One-off extension, restricted to tasks without any launches, preserving the original inputs."""
from ports import *
con=sqlite3.connect(A/'jobs.sqlite',timeout=25)
con.execute('begin immediate')
rows=con.execute("select id,state,spec from jobs where id glob 'port_farFull_*' order by id").fetchall()
assert len(rows)==8 and all(st=='NOT_STARTED' for _,st,_ in rows)
src=D/'fixed.queue.jsonl';catalog=D/'fixed_designs.csv'
specs=[json.loads(x) for x in src.read_text(encoding='utf-8-sig').splitlines() if x]
q={j['id']:j for j in specs};check=read(catalog);alerts=[];changes=[]
for k,st,s in rows:
 j=json.loads(s);d=R/j['cwd'];p=d/'design.ind';mp=d/'meta.json';m=load(mp)
 assert q[k]==j and not (d/'task.json').exists() and m['closed'] and m['src']=='P1' and m['series']=='farFull'
 assert not m.get('scene') and not (d/'before_scene.txt').exists()
 z=m['closed']+1
 dft=monitor(z,(0,0,0),54.,54.,0,90,0,True)
 assert f'time_monitor {z}\n' not in p.read_text()
 m.update(scene=z,scene_axes='XZ',scene_um=[54.,54.])
 j['expects']+=[f"out_m{z}_f1_{c}.dat" for c in COMPONENTS]
 j['ram']+=48;j['vram']+=42
 if m['angle'] in (90,45):j['priority']={90:9.75,45:10.21}[m['angle']]+.0001*m['active']
 changes.append((k,p,mp,dft,m,j,sha(p)))
for f in (src,catalog):shutil.copy2(f,D/(f.name+'.pre_scene'))
for k,p,mp,dft,m,j,old in changes:
 shutil.copy2(p,p.with_name('before_scene.txt'));shutil.copy2(mp,mp.with_name('before_scene.json'))
 p.write_text(p.read_text()+dft,encoding='ascii');save(mp,m)
 alerts.append(dict(id=k,previous_sha=old,new_sha=sha(p),monitor=m['scene'],modification='add six DFT components y=0, no input or solver change',time_local=time.strftime('%Y-%m-%dT%H:%M:%S')))
 for a in check:
  if a['id']==k:a.update(sha=sha(p),rss_mib=j['ram'],vram_mib=j['vram'])
 q[k].update(j)
 con.execute("update jobs set spec=?,priority=? where id=? and state='NOT_STARTED'",(json.dumps(j),j['priority'],k))
table(D/'scene_changes.csv',alerts);table(catalog,check)
commit('fixed',specs)
con.commit();con.close()


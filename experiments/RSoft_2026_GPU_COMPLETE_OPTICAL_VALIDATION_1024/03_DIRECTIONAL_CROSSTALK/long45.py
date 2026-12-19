"""Increasing clearance in the 45 degree test following the short-plane and far-plane blank failures."""
from controls import *
def generate():
 q=[]
 for i,h in enumerate([.18,.15,.12]):
  group=build('outer',45,h,'P1',7.53 if i==0 else 12.22+i*.155,fixed=[32.4,34.2,36.,41.4],box_size=(37.8,10.8,45.),pml=2.4)
  for j in group:
   assert j['ram']<5700 and j['vram']<7100,(j['ram'],j['vram'])
   relabel(j,'new');q.append(j)
 commit('outer',q)
def reprioritize():
 memo=D/'response_priorities.csv'
 info=[]
 with sqlite3.connect(A/'jobs.sqlite',timeout=15) as con:
  for name,change in [('port_far_90_150_P1',7.93),('port_far_75_150_P1',8.01),('port_far_90_120_P1',8.1),('port_far_75_120_P1',8.18),('port_far_60_150_P1',8.25),('port_far_90_100_P1',10.45),('port_far_75_100_P1',10.48),('port_lin_5_240_P1',10.66),('port_lin_10_200_P1',10.68),('port_lin_15_180_P1',10.7),('port_lin_40_180_P1',10.71),('port_lin_30_180_P1',10.72),('port_lin_20_180_P1',10.73)]:
   for ident,priority in con.execute("select id,priority from jobs where id glob ? and state='NOT_STARTED'",(name+'_*',)).fetchall():
    pr=change+(.0002 if ident.endswith('_on') else 0)
    if priority<=pr:continue
    con.execute("update jobs set priority=? where id=? and state='NOT_STARTED'",(pr,ident))
    info.append(dict(id=ident,previous_priority=priority,revised=pr,at=time.time(),trigger='90/75 margin and plane improvement with remote ports; prioritize thin-grid verification and historical missing angles'))
  con.commit()
 if info:table(memo,(read(memo) if memo.exists() else [])+info)
 print('raised',len(info))
if __name__=='__main__':generate();reprioritize()

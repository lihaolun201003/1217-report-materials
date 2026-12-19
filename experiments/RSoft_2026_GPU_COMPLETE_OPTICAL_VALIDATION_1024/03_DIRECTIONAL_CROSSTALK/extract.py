from pathlib import Path
import sys,traceback
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
C=D/'derived';C.mkdir(exist_ok=True)
def extract():
 raw=[];bad=[];data={};status={}
 for k,d,j in jobs('port_%'):
  f=C/(k+'.json')
  try:
   if not f.exists() or f.stat().st_mtime_ns<max((D/'projection.py').stat().st_mtime_ns,(P/'yee.py').stat().st_mtime_ns,(P/'poynting.py').stat().st_mtime_ns):save(f,one(k,d,j))
   r=load(f)
   assert r['digest']==j['outputs']['out.tmn']
   raw+=r['ports'];m=r['meta'];data.setdefault(m['key'],{})[m['active']]=r
   status[k]=dict(id=k,status='COMPLETED',evidence=D.name+'/observations.csv',reason='等待匹配参考及跨网格验证。')
  except Exception as ex:
   traceback.print_exc();bad.append([k,repr(ex)])
 table(D/'observations.csv',raw)
 save(D/'parse_checks.json',dict(ports=len(raw),keys=len(data),bad=bad))
 print('ports',len(raw),bad)
 return data,status,bad
if __name__=='__main__':
 data,status,bad=extract();assert not bad


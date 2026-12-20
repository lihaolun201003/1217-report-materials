"""Public, portable views over the output SQLite. No simulator is needed."""
from paths_xt import *
import sqlite3,contextlib
from functools import lru_cache
import pandas as pd
class Data:
    def __init__(self,path=None):
        self.path=Path(path or DB).resolve()
        require(self.path.is_file(),'missing results '+str(self.path))
    @lru_cache(maxsize=128)
    def q(self,sql,args=()):
        with contextlib.closing(sqlite3.connect(self.path.as_uri()+'?mode=ro&immutable=1',uri=True)) as c:
            return pd.read_sql_query(sql,c,params=args)
    def t(self,table,where='',args=()):
        return self.q('SELECT * FROM '+table+(' WHERE '+where if where else ''),args)
    def one(self,table,where='',args=()):
        q=self.t(table,where,args)
        require(len(q)==1,f'{table} {where} {args}: {len(q)}')
        return q.iloc[0]
    def cross(self,key,port='P3',mode='all'):
        return self.one('cross_results','key=? and port=? and mode=?',(key,port,mode))
    def board(self,name,key='combined'):
        return self.one('board_summary','board=? AND method=?',(name,key))
    def change(self,key,first='Z1778',second='O2'):
        return self.one('board_comparison','first=? AND second=? AND method=?',(first,second,key))
    def native(self,label):return self.one('near_beam_pairs','label=?',(label,))
    def real(self,tag,i,j):
        return self.one('near_routes','board=? and source=? and receiver=?',(tag,i,j))
    def note(self,k):return self.one('check_board_notes','metric=?',(k,)).value
    def meta(self):return self.one('release_info')
def mode_name(m):return '全部导模' if m=='all' else '基模双偏振'
def case_name(k):return 'Z1778/O0' if k=='Z1778' else k
def txt(x):
    if x is None or pd.isna(x):return None
    return str(x)
def dbn(x,d=2,plus=False):
    if x is None or pd.isna(x):return '—'
    x=float(x)
    if abs(x)<.5*10**(-d):x=0.
    return (format(x,('+' if plus else '')+'.'+str(d)+'f')).replace('-','−')
def pct(x,d=2):return dbn(x*100,d)+'%'
def channel(x):
    return str(int(x)) if pd.notna(x) else '—'
def pairname(i,j):
    return f'{int(i)}→{int(j)}' if pd.notna(i) and pd.notna(j) else '—'
def arguments():
    preview='--preview' in sys.argv
    return Data(CACHE/'development.sqlite' if preview else DB),preview


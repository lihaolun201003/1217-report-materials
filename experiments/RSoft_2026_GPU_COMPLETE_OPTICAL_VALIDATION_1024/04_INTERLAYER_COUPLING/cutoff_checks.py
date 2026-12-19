from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent
def main():
 src=D/'fem/single4_2'
 old=load(src/'meta.json')
 with sqlite3.connect(A/'jobs.sqlite') as db:
  s=json.loads(db.execute("select spec from jobs where id='fem_single4_2'").fetchone()[0])
 rows=[]
 for i,(n,pad) in enumerate([(2,32.),(10,32.),(6,31.75),(4,32.)]):
  key=f'single4_cut{i}';d=src.with_name(key);d.mkdir(exist_ok=True)
  text=(src/'design.ind').read_text().replace('fem_nev = 6',f'fem_nev = {n}').replace('fem_nev_output = 6',f'fem_nev_output = {n}')
  if pad!=32:text=re.sub(r'(\bboundary_(?:min|max)(?:_y)? = -?)32(?:\.0)?',lambda m:m[1]+str(pad),text)
  (d/'design.ind').write_text('fem_max_iterations = 2500\n'+text,encoding='ascii')
  save(d/'meta.json',dict(old,n=n,pad=pad))
  rows.append(dict(s,id='fem_'+key,cwd=d.relative_to(R).as_posix(),priority=7+.01*i,expects=['out.nef']+[f'out_{u}.m{k:02d}'for u in ('ex','ey','hx','hy','sz')for k in range(n)],control_of='fem_single4_2_more'))
 atomic(D/'cutoff.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n'for j in rows)))
if __name__=='__main__':main()


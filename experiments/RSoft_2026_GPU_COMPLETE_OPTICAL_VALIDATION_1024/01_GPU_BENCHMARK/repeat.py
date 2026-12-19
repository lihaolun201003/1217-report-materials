"""Recheck .12 CPU cohort with simultaneous index exports excluded; keep all previous cohorts intact."""
from aligned_speed import *
q=[]
for g,n,w in [(12,4,1),(12,2,1),(12,1,1),(12,1,2),(18,4,1),(24,4,1)]:
 k=len(q)
 for i in range(w):
  j=aligned(g,'cpu',n,w,2,i,k)
  j['priority']=1.39+.008*k+.0001*i
  q.append(j)
atomic(D/'repeat.queue.jsonl',lambda t:t.write_text(''.join(json.dumps(j)+'\n'for j in q)))
print(len(q))

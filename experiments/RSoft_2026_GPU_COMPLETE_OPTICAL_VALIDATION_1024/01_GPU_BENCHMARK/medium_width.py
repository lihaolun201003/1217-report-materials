"""Counterbalance W3 and W4 after W2 pilot exceeded W1. Retain both timing series.
Only identical full domain, FP32, 104.8 um and identical driver setup are pooled.
"""
from extended import *
def schedule():
 data=read(D/'size_scaling.csv')
 p={int(r['width']):float(r['median_h']) for r in data if r['size']=='M' and r['precision']=='single'}
 assert p[2]>p[1]
 q=[]
 for rep,order in enumerate(([4,3],[3,4]),1):
  for j,w in enumerate(order):
   priority=11.15+.018*j+.30*(rep-1)
   q.extend(job('M','gpu',1,1,w,rep,i,priority) for i in range(w))
 mem=max(j['ram']*j['cohort_width'] for j in q);vram=max(j['vram']*j['cohort_width']for j in q)
 assert vram<7200 and mem<5300
 save(D/'medium_extension.json',dict(time=time.time(),reason='M W2 pilot throughput greater than W1; compare all four widths with reversed within-pair order',pilot=p,n=len(q),host=mem,device=vram,decision='compare at least two complete cohorts at fixed physics after CPU check'))
 atomic(D/'more_medium.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in q)))
 print(len(q),mem,vram)
if __name__=='__main__':schedule()

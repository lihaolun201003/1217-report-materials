"""Step-limited recovery, original calculation input remains invalid and preserved."""
from launch_sheet import *
old='pw_v2_inject5_largedt_120_n0_p1_gpu_f1'
p=F/old/'log.txt'
assert 'Time Step Exceeds Stability Limit' in p.read_text()
limit=.12/math.sqrt(3.)
n=math.ceil(1.31/limit)
assert n==19 and 1.31/n<limit
j,v=set_job(15,'largedt_safe',.12,1.5,n)
table(D/'sheet_addendum.csv',[v])
save(D/'sheet_stability.json',dict(old=old,requested=1.31/18,stability_exclusive=limit,diagnostic=sha(p),issued=time.time(),new=j['id'],new_dt=1.31/n,new_n=n,forecast_sha=sha(D/'sheet_addendum.csv'),scope='Independent replacement at the largest stable period subdivision. Original 18-step design failed, no output imputed.'))
atomic(D/'sheet_addendum.queue.jsonl',lambda p:p.write_text(json.dumps(j)+'\n'))
print(j['id'],1.31/n,limit)

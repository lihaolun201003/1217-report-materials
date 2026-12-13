"""Independent replay from repository data alone. Standard library and NumPy."""
from common import *
import gzip,argparse
from collections import defaultdict
D=ROOT/'06_physical_mechanism'/'phase_pressure'
SOURCE=D.parent/'coherent'
RATES=[-30.,-17.65,-3.,0.,3.,13.25,30.]
def data(p):
    with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def evaluate(z):
    L=np.array(z['lengths_um'])
    n=len(L)
    assert len(z['indices'])==n and z['indices']==sorted(set(z['indices'])) and np.all(L>=6000.)
    c=np.array(z['real']).T+1j*np.array(z['imag']).T
    assert c.shape==(1<<n,3)
    loss=np.empty((2,len(RATES)+1))
    # Contract successively, starting with the last plane. No construction
    # of the forward frequency vector, sample grid, or array of exponential terms.
    for i,rate in enumerate(RATES):
        v=c.copy()
        for size in L[::-1]:
            phi=math.radians(rate*size/10000.)
            left,right=np.split(v,2)
            v=left+complex(math.cos(phi),math.sin(phi))*right
        p=np.square(abs(v[0]))
        loss[:,i]=[p[0],sum(p)]
    p=(c.real**2+c.imag**2).sum(axis=0)
    loss[:,-1]=[p[0],sum(p)]
    return -10.*np.log10(loss/np.array(z['ref'])[:,None])
def verify(level,group):
    packet={}
    for k in ['history']+(['optimized'] if group=='optimized' else []):
        with gzip.open(D/(level+'_'+k+'.jsonl.gz'),'rt',encoding='utf8') as f:
            for line in f:
                r=json.loads(line);key=r['seq_key']
                assert key not in packet
                packet[key]=r
    solved={}
    tags=defaultdict(list)
    for r in cread(D/(group+'_routes.csv')):tags[r['board']].append(r)
    seen=defaultdict(dict)
    for r in data(D/(level+'_'+group+'_per_route.csv.gz')):
        key=(r['board'],r['scope'])
        i=int(r['route_id'])
        assert i not in seen[key]
        seen[key][i]=r
    section={}
    for row in data(D/(level+'_'+group+'_sweep.csv.gz')):
        k=(row['board'],row['scope'],float(row['rate_deg_per_cm']))
        if k[-1] in RATES:
            assert k not in section
            section[k]=row
    assert len(section)==len(tags)*2*len(RATES)
    projected=({r['route_hash']:r for r in data(SOURCE/(level+'_LIB.csv.gz'))} if group=='optimized' else {})
    diffs=[];branches=0
    for t,rows in tags.items():
        lookup=projected or {r['route_hash']:r for r in data(SOURCE/(level+'_'+t+'.csv.gz'))}
        ordered=sorted(rows,key=lambda r:int(r['route_id']))
        assert [int(r['route_id']) for r in ordered]==list(range(1,1025))
        values=[]
        for r in ordered:
            fake=lookup[r['route_hash']];s=r['seq_key'];z=packet[s]
            assert fake['seq_key']==s and fake['solution_sha']==z['solution_sha'] and z['baseline']==fake['identity']
            assert abs(float(r['length_mm'])-float(fake['length_mm']))<1.e-7
            assert int(fake['id'])==int(r['route_id'])
            if s not in solved:solved[s]=evaluate(z)
            y=solved[s]
            diffs.extend(abs(y[:,RATES.index(0.)]-[float(fake[k+'_db']) for k in ['fund','guided']]))
            totals=y+.005*float(r['length_mm'])
            for j,sc in enumerate(['fund','guided']):
                v=seen[t,sc][int(r['route_id'])]
                assert v['seq_key']==s and v['route_hash']==r['route_hash']
                diffs.extend(abs(totals[j,[RATES.index(0.),-1]]-[float(v[k]) for k in ['nominal_db','phase_averaged_power_db']]))
                assert min(totals[j])>=float(v['independent_outer_lo_db'])-1.e-9
                assert max(totals[j])<=float(v['independent_outer_hi_db'])+1.e-9
                eps=float(v['interpolation_db'])
                assert min(totals[j,:-1])>=float(v['d30_min_db'])-eps-1.e-10
                assert max(totals[j,:-1])<=float(v['d30_max_db'])+eps+1.e-10
            values.append(totals)
            branches+=len(z['lengths_um'])
        for i,d in enumerate(RATES):
            for j,sc in enumerate(['fund','guided']):
                x=section[t,sc,d];a=np.array(values)[:,j,i]
                q=sorted(a)
                assert len(q)==1024
                p=.95*1023;l=int(p);f=p-l
                diffs.extend([abs(v-float(x[k])) for k,v in zip(['mean_db','p95_db','max_db'],[math.fsum(a)/1024,(1-f)*q[l]+f*q[l+1],q[-1]])])
                assert int(x['worst_id'])==np.argmax(a)+1
    m=max(diffs)
    assert m<1.e-8
    return dict(level=level,group=group,unique_sequences=len(solved),routes=len(tags)*1024,planes=branches,
        board_metric_checks=len(section),dB_checks=len(diffs),max_abs_db=m,rates_deg_per_cm=RATES)
if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('--optimized',action='store_true')
    arg.add_argument('--level',nargs='+',default=['h28w','s28w'])
    a=arg.parse_args()
    for g in ['history']+(['optimized'] if a.optimized else []):
        rec=[verify(q,g) for q in a.level]
        print(rec,flush=True)
        if len(a.level)==2:jwrite(ROOT/'evidence/audit'/('phase_'+g+'.json'),rec)

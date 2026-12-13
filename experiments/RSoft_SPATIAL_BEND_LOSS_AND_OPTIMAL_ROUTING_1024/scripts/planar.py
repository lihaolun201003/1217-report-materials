"""Complete planar arc groups. Use a shared prefix only for identical radii.
In the even-y sector the full Fourier solution reduces exactly to an FFT along x
and a DCT-II along y. A transposed, reversed output lead projects all endpoints.
"""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
from field import *
from spatial import G
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import psutil,traceback,argparse
WORK=S/'planar'
def inputs():
    data=cread(G/'planar_domains.csv')
    return {r['group_id']:(json.loads(r['sequence']),r) for r in data}
class Even:
    def __init__(self,cfg):
        self.cfg=cfg
        x,n2,modes,kin,absorb,meta=basis(cfg)
        n=len(x)//2
        self.x=x;self.n2=n2[n:,:]; self.kin=kin[:n,:];self.absorb=absorb[n:,:]
        self.mode=modes[:2,n:,:]*math.sqrt(2.)
        self.k=2*math.pi/cfg.wave;self.B=self.k*cfg.no
        self.free=np.exp(1j*self.kin*cfg.ds)
        self.v0=self.potential(0)
        self.before=self.propagate(self.mode[0].astype(complex),cfg.lead,self.v0)
        self.tests=np.array([self.propagate(m.astype(complex),cfg.lead,self.v0,True) for m in self.mode]).reshape(2,-1)
    def potential(self,k):
        K=1.-k*self.x[None,:]
        return 1j*(self.k**2*(self.n2*K**2-self.cfg.no**2)+k*k/4)/(2*self.B)-self.absorb
    def advance(self,f,free):
        f=fft.dct(f,type=2,axis=0,norm='ortho',overwrite_x=True,workers=1)
        f=fft.fft(f,axis=1,overwrite_x=True,workers=1)
        f*=free
        f=fft.ifft(f,axis=1,overwrite_x=True,workers=1)
        return fft.idct(f,type=2,axis=0,norm='ortho',overwrite_x=True,workers=1)
    def propagate(self,f,L,V,reverse=False):
        d=self.cfg.ds
        n=int(L/d)
        partial=L-n*d
        blocks=[(d,n),(partial,1)]
        for step,cnt in (reversed(blocks) if reverse else blocks):
            if step<1.e-10 or cnt==0:continue
            half=np.exp(V*(step*.5))
            both=half**2
            free=self.free if step==d else np.exp(1j*self.kin*step)
            f*=half
            for m in range(cnt):
                f=self.advance(f,free)
                f*=both if m<cnt-1 else half
        return f
    def measure(self,f):
        c=self.tests@f.ravel()
        p=abs(c)**2
        if p[0]<=0 or p.sum()>1.+2.e-9:raise ArithmeticError(p)
        return [float(p[0]),float(p.sum())]
    def series(self,k,endpoints):
        cfg=self.cfg; V=self.potential(k)
        f=self.before.copy()
        out={}; n=0
        half=np.exp(V*(cfg.ds*.5)); both=half*half; inv=1/half
        f*=half
        for L,tag in sorted(endpoints):
            N=int(L/cfg.ds)
            while n<N:
                f=self.advance(f,self.free); f*=both;n+=1
            end=f*inv
            rem=L-N*cfg.ds
            if rem>1.e-10:end=self.propagate(end,rem,V)
            out[tag]=self.measure(end)
        return out
    def group(self,seq,straight=False):
        f=self.before.copy()
        for L,k in seq:
            f=self.propagate(f,L*1000.,self.v0 if straight else self.potential(k*.001))
        return self.measure(f)
@lru_cache(maxsize=1)
def engine(tier):return Even(LEVELS[tier])
def validate():
    checks=[]
    for tier in ['C','M']:
        e=engine(tier)
        for seq in [[[.84933,1/15]],[[.9323,1/17],[.4208,-1/15]],[[.1285,-1/25],[.851,-1/18],[.127,-1/20]]]:
            for s in [1.,-1.]:
                actual=[[L*1000,k*s/1000,0] for L,k in seq]
                r,_=run_pair(actual,e.cfg)
                for ref,side in [(True,'reference'),(False,'sample')]:
                    want=[r[side][q] for q in ('fund','guided')]
                    got=e.group(seq,ref)
                    if len(seq)==1:
                        x=e.series(0 if ref else seq[0][1]*.001,[(seq[0][0]*1000,0)])[0]
                        assert np.max(abs(np.subtract(x,got)))<1.e-9
                    err=max(abs(np.subtract(want,got)))
                    checks.append(dict(tier=tier,seq=seq,reflection=s,port=side,full=want,reduced=got,max_error=err))
                    assert err<1.e-9,(seq,want,got)
    cwrite(ROOT/'05_numerical_convergence/planar_parity.csv',checks)
    print('even-y full-domain parity',max(c['max_error'] for c in checks),flush=True)
def jobs(tiers):
    inp=inputs(); table=defaultdict(list)
    for key,(seq,r) in inp.items():
        if len(seq)==1:
            L,k=seq[0]
            table[k].append((L*1000.,key))
    tasks=[]
    for t in tiers:
        for k,ends in table.items():
            prio=0 if len(ends)>1000 else min(1 if inp[id][1].get('Z1778') else 2 if any(inp[id][1].get(key) for key in ['G4','variable_radius','Z2177','Z2188','Z2993','Z8204']) else 3 if not inp[id][1]['LIB'] else 4 for L,id in ends)
            if len(ends)==1:
                tasks.append((prio,t,'block',ends[0][1],inp[ends[0][1]][0]))
            else:
                for kind in ('arc','ref'):
                    tasks.append((prio,t,kind,'s'+uid([k,ends])[:16],[k,ends]))
        for key,(seq,r) in inp.items():
            if len(seq)>1:
                tasks.append((1 if r['Z1778'] or r['G4'] or r['variable_radius'] else 2,t,'block',key,seq))
    return sorted(tasks,key=lambda x:(x[0],tiers.index(x[1]),x[2],x[3]))
def outname(j):return WORK/j[1]/(j[3]+'_'+j[2]+'.json')
def compute(j):
    start=time.monotonic()
    _,tier,kind,tag,body=j
    e=engine(tier)
    if kind=='block':
        val=[e.group(body),e.group(body,True)]
    else:
        k,targets=body
        val=e.series(k*.001 if kind=='arc' else 0,targets)
    result=dict(tier=tier,kind=kind,key=uid(j),tag=tag,results=val,elapsed_s=round(time.monotonic()-start,3),utc=utc())
    jwrite(outname(j),result,None)
    return result['elapsed_s']
def init():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def dispatch(tiers,workers):
    W=S/'queues'/'planar';W.mkdir(exist_ok=True,parents=True)
    todo=jobs(tiers);total=len(todo)
    for a in todo:
        if outname(a).exists():assert jread(outname(a))['key']==uid(a)
    jwrite(W/'plan.json',todo,None)
    todo=[a for a in todo if not outname(a).exists()]
    done=total-len(todo);active={};cap=2;prev=0;psutil.cpu_percent()
    print('planar',total,done,flush=True)
    with ProcessPoolExecutor(max_workers=workers,initializer=init) as pool,(W/'resource.csv').open('a',newline='') as stream:
        while todo or active:
            cpu=psutil.cpu_percent();mem=psutil.virtual_memory().available/2**30; disk=shutil.disk_usage(S).free/2**30
            now=time.monotonic()
            if now-prev>15:
                if mem<1.25 or cpu>88:cap=max(cap-1,1)
                elif mem>1.6 and cpu<79:cap=min(workers,cap+1)
                prev=now
            if (W/'limit.txt').exists():cap=min(cap,int((W/'limit.txt').read_text(encoding='utf-8-sig')))
            if mem<1.05 or disk<10 or (W/'pause').exists():cap=0
            if (W/'stop').exists():todo.clear()
            while todo and len(active)<cap:
                j=todo.pop(0);active[pool.submit(compute,j)]=j
            def checkpoint():
                jwrite(W/'checkpoint.json',dict(pid=os.getpid(),utc=utc(),total=total,completed=done,pending=len(todo),active=[a[1:4] for a in active.values()]))
            checkpoint()
            csv.writer(stream).writerow([utc(),cpu,round(mem,2),round(disk,2),cap,len(active),done,len(todo)])
            stream.flush()
            if not active:
                if todo:time.sleep(5)
                continue
            for w in wait(active,timeout=5,return_when=FIRST_COMPLETED)[0]:
                j=active.pop(w); elapsed=w.result();done+=1
                if done<=5 or done%30==0:print(utc(),done,j[1:4],elapsed,flush=True)
            checkpoint()
def collect(tiers):
    inp=inputs()
    db=defaultdict(dict)
    for j in jobs(tiers):
        path=outname(j)
        if not path.exists():continue
        _,t,kind,tag,_=j;r=jread(path)
        assert r['key']==uid(j)
        if kind=='block':
            db[t,tag].update(arc=r['results'][0],ref=r['results'][1])
        else:
            for id,value in r['results'].items():db[t,id][kind]=value
    ret=[]
    for (t,id),v in db.items():
        if len(v)!=2:continue
        a,g=-10*np.log10(np.divide(v['arc'],v['ref']))
        ret.append(dict(group_id=id,tier=t,sample_fund=v['arc'][0],sample_guided=v['arc'][1],
                   ref_fund=v['ref'][0],ref_guided=v['ref'][1],fund_db=a,guided_db=g))
    return ret
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--tiers',default='M,F')
    parser.add_argument('--collect',action='store_true')
    args=parser.parse_args();tiers=args.tiers.split(',')
    if not args.collect:
        validate()
        dispatch(tiers,args.workers)
    cwrite(ROOT/'03_real_geometry_simulations/planar_blocks.csv',collect(tiers))

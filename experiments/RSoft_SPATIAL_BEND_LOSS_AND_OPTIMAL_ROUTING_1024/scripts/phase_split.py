"""Exact transfer coefficients for odd-mode phase diagnostics on full routes.
This is a conditional perturbation of the spectral-element engineering model.
No dimensions, termination, optical catalogue entries or board choices change.
"""
from sem_routes import load,output,encode,CONFIGS,Solver,CACHE,FRONT
from common import *
import argparse,gzip,io,psutil
from functools import lru_cache
ORIGIN=ROOT/'06_physical_mechanism'/'phase_pressure'
THRESHOLD=6000.
FAMILY='unitary-odd-at-internal-straight-end'
BASE=S/'phase_split'

def stations(r):
    return {j:L for j,(L,kx,ky) in enumerate(r) if 0<j<len(r)-1 and L>=THRESHOLD and kx==0 and ky==0}

def matrix(s,L,kx,ky,v):
    k,(a,b)=s.transform(kx,ky)
    w,V,W=s.get(k)
    return (V@(np.exp(1j*L*w)[:,None]*(W@v[a,:])))[b,:]

def expand(s,r):
    """Out[:,mask] multiplies product of exp(i*phase_j) for bits j."""
    trials=stations(r)
    assert len(trials)<=12
    P=s.modes[1:].conj().T
    assert P.shape==(len(s.start),2)
    h=s.c.lead
    y=s.apply(h,0.,0.,s.start)[0][:,None]
    for j,(L,u,v) in enumerate([*r,(h,0.,0.)]):
        y=matrix(s,L,u,v,y)
        if j in trials:
            w=P@(P.conj().T@y)
            y=np.hstack((y-w,w))
    ans=s.modes@y
    assert ans.shape==(3,2**len(trials))
    return ans

def direct(s,r,delta):
    """Separate propagation with physical-space phase kicks at selected planes."""
    q=stations(r)
    b=s.c.lead
    g=s.apply(b,0.,0.,s.start)[0]
    for j,(L,k1,k2) in enumerate([*r,(b,0.,0.)]):
        g=s.apply(L,k1,k2,g)[0]
        if j in q:
            c=s.modes@g
            a=complex(np.exp(1j*delta[j]))
            before=np.vdot(g,g).real
            for m in [1,2]:g=g+(a-1.)*c[m]*s.modes[m].conj()
            assert abs(np.vdot(g,g).real-before)<1.e-11
    return s.modes@g

def regroup(E,x):
    v=np.ones(1,complex)
    for f in x:v=np.r_[v,np.exp(1j*f)*v]
    return E@v

def config(level):
    c=CONFIGS[level]
    return dict(model=level,baseline=encode(c),version=uid([sha(__file__),FAMILY,THRESHOLD]))
def token(info,key):
    return BASE/info['model']/info['version'][:16]/(key+'.json')

def calculate(s,r,info,test=False):
    h=r['seq_key'];z=r['sequence']
    assert uid(z)==h
    p=output(info['model'],h)
    ref=jread(p)
    assert ref['identity']==info['baseline'] and ref['seq_key']==h
    u=ref['result']
    v=expand(s,z)
    first=np.sum(v,axis=1)
    f=abs(first[0])**2;g=np.vdot(first,first).real
    err=max(abs(f-u['fund']),abs(g-u['guided']))
    assert err<2.e-9,(h,err)
    q=stations(z)
    witness=None
    if test:
        q0={i:math.pi*((j+1)*.417-1.) for j,i in enumerate(q)}
        k=direct(s,z,q0)
        witness=float(np.linalg.norm(k-regroup(v,list(q0.values()))))
        assert witness<1.e-9
    power=[u['ref_fund'],u['ref_guided']]
    assert min(power)>.999
    return dict(**info,seq_key=h,solution_sha=sha(p),lengths_um=list(q.values()),indices=list(q),
            ref=power,real=v.real.tolist(),imag=v.imag.tolist(),zero_error=err,replay_err=witness)

def dump(path,rows):
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix('.part'+str(os.getpid()))
    with tmp.open('wb') as f,gzip.GzipFile(fileobj=f,mode='wb',filename='',mtime=0) as raw:
        for a in rows:
            raw.write((json.dumps(a,separators=(',',':'),allow_nan=False)+'\n').encode())
    replace_ready(tmp,path)

@lru_cache(maxsize=6)
def read(level,group='history'):
    path=ORIGIN/(level+'_'+group+'.jsonl.gz')
    d={}
    with gzip.open(path,'rt',encoding='utf8') as f:
        info=config(level)
        for line in f:
            a=json.loads(line)
            assert all(a[k]==v for k,v in info.items())
            assert a['seq_key'] not in d
            d[a['seq_key']]=a
    return d

def rows(tag):
    if tag in FRONT:return load(tag)
    # An already exported board is evaluated using its selected original
    # complete-route records. These records never feed a selection in this script.
    assert tag in ['O'+str(j) for j in range(8)]
    from recipes import routes,derive
    reg=routes(ROOT/'11_loss_aware_milp'/tag/'routes_ramp.json')
    result=[]
    for r in reg:
        g=derive(r['parts']);seq=g['sequence']
        result.append(dict(tag=tag,id=r['route_id'],route_hash=uid(r),length_mm=g['stats']['length_mm'],
                           seq_key=uid(seq),sequence=seq))
    return result
def queue(q,index,n,key):
    while True:
        cpu=psutil.cpu_percent(.32)
        mem=psutil.virtual_memory().available/2**30
        disk=shutil.disk_usage(S).free/2**30
        with (q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,index,n,key])
        if (q/'stop').exists():raise InterruptedError()
        if cpu<90. and mem>(1.75 if not index else 1.53) and disk>18 and not (q/'pause').exists():return
        time.sleep(15)
def calc(level,group,pilot,collect):
    info=config(level)
    q=S/'queues'/('phase_split_'+level+'_'+group)
    seen={}
    ordered=[]
    tags=FRONT if group=='history' else ['O'+str(j) for j in range(8)]
    if pilot:tags=['Z1778']
    for label in tags:
        paths=rows(label)
        assert len(paths)==1024
        for r in paths:
            rid=int(r['id'])
            if pilot and rid not in [610,117,741,897,1]:continue
            h=r['seq_key']
            if h not in seen:seen[h]=r
            ordered.append(dict(board=label,route_id=rid,length_mm=r['length_mm'],route_hash=r['route_hash'],seq_key=h))
    out=BASE/'tests' if pilot else ORIGIN
    out.mkdir(exist_ok=True,parents=True)
    paths=list(seen.values())
    path=q/'plan.json'
    q.mkdir(exist_ok=True,parents=True)
    spec=dict(info=info,threshold=THRESHOLD,tags=tags,jobs=list(seen))
    if not pilot:
        if path.exists():assert jread(path)==spec
        else:jwrite(path,spec,None)
    print(utc(),level,len(ordered),'paths',len(paths),'unique',flush=True)
    def test_case(i):
        r=paths[i]
        return i%113==0 or (r['tag']=='Z1778' and int(r['id']) in [610,117,741,897,1]) or len(stations(r['sequence']))>=10
    s=None;t=time.monotonic();start=t;nc=0
    for i,r in enumerate(paths):
        p=token(info,r['seq_key'])
        if not p.is_file() or (test_case(i) and jread(p)['replay_err'] is None):
            if collect:raise FileNotFoundError(p)
            if (not s or time.monotonic()-t>16) and not pilot:
                queue(q,i,len(paths),r['seq_key'])
                t=time.monotonic()
            if not s:
                c=CONFIGS[level];s=Solver(c,cache=True,save_min=1)
                assert np.max(abs(s.modes@s.modes.conj().T-np.eye(3)))<1.e-12
                assert jread(CACHE/'controls'/(level+'.json'))['identity']==info['baseline']
            a=calculate(s,r,info,pilot or test_case(i))
            jwrite(p,a,None);nc+=1
        else:
            if i%113==0:
                x=jread(p);assert x['seq_key']==r['seq_key'] and all(x[k]==v for k,v in info.items())
        if (i+1)%100==0 or i+1==len(paths):
            elapsed=round(time.monotonic()-start,1)
            print(utc(),level,i+1,'/',len(paths),nc,'new',elapsed,flush=True)
            if not pilot:
                jwrite(q/'checkpoint.json',dict(utc=utc(),last=i+1,total=len(paths),new=nc,active=r['seq_key'],elapsed_s=elapsed))
    if pilot:
        for r in paths:
            a=jread(token(info,r['seq_key']))
            print(r['id'],len(a['lengths_um']),a['zero_error'],a['replay_err'])
        return
    del s
    old=read(level) if group!='history' else {}
    def results():
        for i,h in enumerate(seen):
            if h in old:continue
            a=jread(token(info,h))
            assert a['seq_key']==h and all(a[k]==v for k,v in info.items())
            assert a['zero_error']<2.e-9 and (not test_case(i) or a['replay_err']<1.e-9)
            yield a
    dump(out/(level+'_'+group+'.jsonl.gz'),results())
    cwrite(out/(group+'_routes.csv'),ordered)
    print('packet',level,len(seen),group,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--level',nargs='+',choices=['h28w','s28w'],default=['h28w'])
    a.add_argument('--optimized',action='store_true')
    a.add_argument('--pilot',action='store_true')
    a.add_argument('--collect',action='store_true')
    opt=a.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for level in opt.level:calc(level,'optimized' if opt.optimized else 'history',opt.pilot,opt.collect)

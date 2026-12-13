"""Integer proofs of optimality. Floating LPs only suggest prices, cuts or branches.
Rounding and the final lower bound use integer arithmetic. The replay in
opt_replay.py uses no optimizer.
"""
from opt_solve import *
import gzip
D=10**6
LP_SCALE=10**5
CL=MILP/'cliques.json.gz'
def save_zip(path,x):
    raw=json.dumps(x,ensure_ascii=True,allow_nan=False,separators=(',',':')).encode()
    tmp=path.with_suffix('.part'+str(os.getpid()))
    tmp.write_bytes(gzip.compress(raw,compresslevel=7,mtime=0))
    replace_ready(tmp,path)
def read_zip(path):
    with gzip.open(path,'rt',encoding='utf-8') as f:return json.load(f)

def bits(w):
    while w:
        u=w&-w
        yield u.bit_length()-1
        w-=u

def separate_two(B,rhs,x,attempt=0,amount=15):
    """Find all-even combinations on the positive LP support with odd right side.

    A CG cut divides tight <= rows by two and floors both sides. Entries at
    integer-one columns are included. This also handles lift-cap rows.
    """
    active=np.flatnonzero((abs(B@x-rhs)<2.e-7)&(rhs<=5000))
    frac=(abs(x-np.rint(x))>1.e-7)
    # Singletons appearing in a candidate cut can be cancelled by adding
    # the row fixing their net's sum to 1. Keep these rows in the system.
    nz=np.flatnonzero(x>1.e-7)
    q=B[active][:,nz].tocsr()
    choose=np.flatnonzero(np.diff(q.indptr)>0)
    if attempt:
        np.random.default_rng(1329+attempt).shuffle(choose)
    pivot={}; candidates=[]
    for k in choose:
        a=int(active[k])
        pos=int(q.indptr[k]);end=int(q.indptr[k+1])
        m=sum(1<<int(i) for i,c in zip(q.indices[pos:end],q.data[pos:end]) if int(c)%2)
        subset=1<<a; r=int(rhs[a])%2
        while m:
            i=(m&-m).bit_length()-1
            if i not in pivot:break
            y,z,t=pivot[i]
            m^=y;subset^=z;r^=t
        if m:
            i=(m&-m).bit_length()-1
            pivot[i]=m,subset,r
        elif r:
            ind=list(bits(subset))
            assert int(sum(rhs[j] for j in ind))%2
            candidates.append(ind)
    candidates.sort(key=lambda p:(len(p),p))
    return [(2,[[j,1] for j in p]) for p in candidates[:amount]]
def cut_row(M,rhs,p,terms):
    keep=np.array([j for j,t in terms],dtype=int);w=np.array([t for j,t in terms],dtype=np.int64)
    assert len(w) and min(w)>0 and p>=2
    a=np.asarray(M[keep].T@w).ravel()//p
    return a,int((w@rhs[keep])//p)

def pricing(b,cost,keep,B,rhs,lamb):
    pi=np.maximum(0.,-lamb)
    if np.max(pi)>4.e6:raise ArithmeticError('price near int64 limit')
    price=np.rint(pi*(LP_SCALE*D)).astype(np.int64)
    # Check for overflow before the int64 sparse multiplication. Sum with arbitrary-precision ints.
    if np.max(np.asarray(B.T@price.astype(float)))>8.5e18:raise ArithmeticError('int64')
    delta=cost*D + B.T@price
    pay=sum(int(price[j])*int(rhs[j]) for j in np.flatnonzero(price))
    adjusted=np.full_like(cost,np.iinfo(np.int64).max)
    adjusted[keep]=delta[keep]
    best=np.minimum.reduceat(adjusted,b.lo)
    raw=sum(map(int,best))-pay
    lower=-(-raw//D)
    return dict(lower=lower,prices=[[int(i),int(price[i])] for i in np.flatnonzero(price)]),delta-best[b.row]

def prove(b,tag,rounds=20,branch_limit=200,basecuts=None,warm=False,implied=None,risk_groups=False,alternate=False,probe=0,cut_limit=1000000):
    folder=MILP/tag;q=jread(folder/'solution.json')
    if tag=='O6':
        cfg=q['spec']
        assert cfg['risk_sha256']==sha(folder/'pair_witnesses.csv') and cfg['weights_sha256']==sha(folder/'weights.csv')
        v=np.array([int(a['score_ndb']) for a in cread(folder/'weights.csv')],dtype=np.int64)
        mask=b.v<=cfg['threshold']
    else:
        cfg=restrictions(b,tag);assert cfg==q['spec']
        v,mask=setup(b,cfg)
    optimum=q['integer_sum'];j=b.sel(q['selected_indices'])
    assert int(v[j].sum())==optimum and mask[j].all()
    d=b.prune(mask)
    B=sparse.vstack([b.A,b.E],format='csr',dtype=np.int64)
    rhs=np.ones(B.shape[0],dtype=np.int64)
    if cfg['cap'] is not None:
        B=sparse.vstack([B,b.lift[None,:]],format='csr',dtype=np.int64)
        rhs=np.r_[rhs,cfg['cap']]
    risk_add=[]
    if tag=='O6':
        from opt_risk import opposing
        extra=opposing(cread(folder/'pair_witnesses.csv'),cfg['conditional_pair_limit'])
        B=sparse.vstack([B,matrix(extra,b.n)],format='csr',dtype=np.int64)
        rhs=np.r_[rhs,np.ones(len(extra),dtype=np.int64)]
        if risk_groups:
            ext=b.edges|{(*b.coords[i],*b.coords[j]) for i,j in extra}
            risk_add=sorted({tuple(b.cols[x] for x in c) for c in maximal_groups(b.dom,ext)}-set(b.cliques))
            print('conditional cliques',len(risk_add),flush=True)
            B=sparse.vstack([B,matrix(risk_add,b.n)],format='csr',dtype=np.int64)
            rhs=np.r_[rhs,np.ones(len(risk_add),dtype=np.int64)]
    nc=len(b.cliques)
    base=len(rhs)
    mins=np.minimum.reduceat(v,b.lo)
    cost=(v-mins[b.row])/LP_SCALE
    if warm:
        from opt_lp import Incremental
        solver=Incremental(cost,nc,N)
    new=[];visited=0;start=time.monotonic();n_lp=0
    def append(cuts,x=None):
        nonlocal B,rhs
        more=[];limits=[]
        for p,terms in cuts:
            if p==0:
                row=np.zeros(b.n,dtype=np.int64);row[terms]=1;t=1
            else:row,t=cut_row(B,rhs,p,terms)
            if x is not None:assert row@x>t+1.e-6
            assert row[j].sum()<=t
            more.append(sparse.csr_matrix(row[None,:]));limits.append(t)
        B=sparse.vstack([B]+more,format='csr',dtype=np.int64)
        rhs=np.r_[rhs,limits]
        new.extend(cuts)
    if basecuts:
        for edge in basecuts:append([edge])
    def node(dom,depth):
        nonlocal visited,n_lp
        if dom is None:return dict(infeasible='arc consistency')
        keep=b.keep(dom)
        visited+=1
        if visited>branch_limit:raise RuntimeError('node limit')
        for k in range(rounds+1):
            n_lp+=1
            ids=np.r_[0:nc,nc+N:len(rhs)]
            if warm:
                result=solver.solve(B,rhs,keep)
                if result is not None:x,lam=result
            else:
                g=B[ids][:,keep].tocsr()
                r=linprog(cost[keep],g,rhs[ids],b.E[:,keep],np.ones(N),method='highs')
                if r.status!=2 and not r.success:raise RuntimeError(r.message)
                result=None if r.status==2 else r
                if result is not None:
                    x=np.zeros(b.n);x[keep]=r.x
                    lam=np.zeros(len(rhs));lam[ids]=r.ineqlin.marginals
            if result is None:
                g=B[ids][:,keep].tocsr()
                # A separating certificate comes from allowing every inequality
                # a common slack while keeping all route equalities exact.
                gs=sparse.hstack([g,-np.ones((len(ids),1))],format='csr')
                es=sparse.hstack([b.E[:,keep],np.zeros((N,1))],format='csr')
                aux=linprog(np.r_[np.zeros(len(keep)),1.],gs,rhs[ids],es,np.ones(N),method='highs')
                assert aux.success and aux.fun>0.
                lam=np.zeros(len(rhs));lam[ids]=aux.ineqlin.marginals
                out,_=pricing(b,np.zeros(b.n,dtype=np.int64),keep,B,rhs,lam)
                assert out['lower']>0
                out['infeasible']='positive separation'
                return out
            out,rc=pricing(b,v,keep,B,rhs,lam)
            gap=optimum-out['lower']
            frac=np.flatnonzero(abs(x-np.rint(x))>1.e-7)
            if n_lp<=12 or n_lp%25==0:
                print(tag,'node',visited,'LP',n_lp,'cuts',len(new),'gap_ndb',gap,'frac',len(frac),
                      'depth',depth,'elapsed',round(time.monotonic()-start,2),flush=True)
            if gap<=0:return out
            if len(frac)==0:
                raise RuntimeError(('better solution or price tolerance',tag,gap,int(v[x>.5].sum())-optimum))
            if k==rounds or len(new)>=cut_limit:break
            cuts=[]
            if implied is not None:
                groups,M=implied
                violations=M@x-1.
                ids=np.where(violations>1.e-5)[0]
                for z in ids[np.argsort(-violations[ids])[:32]]:
                    cuts.append((0,groups[z]))
            if not cuts:cuts=separate_two(B,rhs,x,attempt=k%3)
            if not cuts:break
            append(cuts,x)
        # A binary split on one fractional option is exhaustive.
        div=max(frac,key=lambda j:min(x[j],1-x[j])*(.2+len(b.graph[b.row[j]])))
        if probe:
            # Strong branching only selects an exhaustive binary partition.
            # Probes are not certificates and never prune an option.
            assert warm
            mixed=set()
            for i in set(b.row[frac]):
                if len({int(b.lift[t]) for t in b.groups[i] if x[t]>1e-7})>1:mixed.add(i)
            def importance(j):
                i=b.row[j]
                return min(x[j],1-x[j])*(4+len(b.graph[i]))*(3 if i in mixed else 1)
            distinct=set();pool=[]
            for j0 in sorted(frac,key=importance,reverse=True):
                i,u=b.coords[j0]
                if i in distinct:continue
                pool.append(j0);distinct.add(i)
                if len(pool)>=probe:break
            quality=-1.
            for j0 in pool:
                i,u=b.coords[j0]
                part=narrow(dom,i,u);comp=list(dom);comp[i]&=~(1<<u)
                gains=[]
                for cell in (part,comp):
                    child=propagate(b.graph,cell,[i])
                    result=None if child is None else solver.solve(B,rhs,b.keep(child))
                    gain=1. if result is None else min(1.,max(0.,(float(v@result[0])-out['lower'])/max(1,gap)))
                    gains.append(gain)
                value=min(gains)*5+max(gains)+importance(j0)*1.e-9
                if value>quality:quality=value;div=j0
                if min(gains)>.999999:break
        i,u=b.coords[div]
        left=narrow(dom,i,u)
        right=list(dom);right[i]&=~(1<<u)
        return dict(split=int(div),yes=node(propagate(b.graph,left,[i]),depth+1),
                    no=node(propagate(b.graph,right,[i]),depth+1))
    print('prove',tag,utc(),len(b.cliques),'target',optimum,flush=True)
    tree=node(d,0)
    proof=dict(tag=tag,unit=1/SCALE,price_scale=D,base_rows=base,states=visited,LPs=n_lp,
              cliques_sha256=sha(CL),solution_sha256=sha(folder/'solution.json'),cg=new,tree=tree)
    if risk_add:proof['risk_cliques']=risk_add
    dest=folder/('alternate_bound.json.gz' if alternate else 'bound.json.gz')
    save_zip(dest,proof)
    print('certified',tag,utc(),'states',visited,'LPs',n_lp,'CG',len(new),'bytes',dest.stat().st_size,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('tags',nargs='+')
    parser.add_argument('--rounds',type=int,default=20);parser.add_argument('--limit',type=int,default=200)
    parser.add_argument('--skip',action='store_true')
    parser.add_argument('--warm',action='store_true')
    parser.add_argument('--implied',action='store_true')
    parser.add_argument('--risk-cliques',action='store_true')
    parser.add_argument('--alternate',action='store_true')
    parser.add_argument('--probe',type=int,default=0)
    parser.add_argument('--cut-limit',type=int,default=1000000)
    a=parser.parse_args()
    b=Problem()
    if not CL.exists():save_zip(CL,b.cliques)
    assert list(map(tuple,read_zip(CL)))==b.cliques
    implied=None
    if a.implied:
        records=read_zip(MILP/'implications.json.gz')
        assert not records['invalid']
        groups=records['extra']
        implied=(groups,matrix(groups,b.n))
    for name in a.tags:
        if a.skip and (MILP/name/'bound.json.gz').exists():continue
        prove(b,name,a.rounds,a.limit,warm=a.warm,implied=implied,risk_groups=a.risk_cliques,alternate=a.alternate,probe=a.probe,cut_limit=a.cut_limit)

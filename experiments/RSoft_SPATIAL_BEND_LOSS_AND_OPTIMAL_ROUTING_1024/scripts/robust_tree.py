"""R4 proof generator. The LP supplies nonnegative prices only. Its computed
objective, basis status and tolerances are never used to prune a branch.
"""
from robust_form import *
import numpy as np
from scipy import sparse
import scipy.optimize._highspy._core as core
import argparse,os
import hashlib
F=100000.
WEIGHT=100000000
PENALTY=2000000. if '--strong' in sys.argv else 5000.
class Search:
    def __init__(s,problem,limit=100000,heuristic='mix',phase=1):
        ids,groups,rows,rhs=problem
        s.ids=ids;s.n=len(ids);s.m=len(groups);s.limit=limit;s.heuristic=heuristic
        s.phase=phase;s.nodes=0;s.saved=[];s.prices={};s.start=time.perf_counter();s.counts=Counter()
        s.route=np.repeat(np.arange(s.m),[len(g) for g in groups])
        s.groups=[np.array(v,dtype=np.int32) for v in groups]
        s.lo=np.array([v[0] for v in groups])
        s.live=np.ones(s.n,bool);s.h=core._Highs()
        s.rhs=np.array(rhs,dtype=np.int64);s.rows=rows
        for key,val in [('output_flag',False),('threads',1),('solver','simplex'),('presolve','off'),
                        ('primal_feasibility_tolerance',1.e-8),('dual_feasibility_tolerance',1.e-8)]:
            assert s.h.setOptionValue(key,val)==core.HighsStatus.kOk
        a=np.zeros((len(rows),s.n),dtype=np.int64)
        for i,row in enumerate(rows):
            for j,z in row.items():a[i,j]=z
        s.C=a[:32].T.copy();s.Q=sparse.csr_matrix(a[32:].T)
        s.abspeak=np.abs(s.C).max(axis=0)
        s.caps=np.max(np.abs(a[32:]),axis=1)
        s.count=np.bincount(s.Q.tocoo().row,minlength=s.n)
        r=a.astype(float);r[:32]/=F
        h=s.rhs.astype(float);h[:32]/=F
        eq=sparse.csr_matrix((np.ones(s.n),(s.route,np.arange(s.n))),shape=(s.m,s.n))
        # Two epigraph variables: minimize the worst violation and penalize
        # any structural slack. This keeps LP proposals available off the face.
        costs=np.r_[np.zeros(s.n),1.,PENALTY]
        bounds=np.zeros(s.n+2);bounds[-2]=-core.kHighsInf
        s.slices=slice(s.m,s.m+len(rows))
        mat=sparse.bmat([[eq,None],[sparse.csr_matrix(r),sparse.csr_matrix(np.r_[
             np.tile(np.array([[-1.,0.]]),(32,1)),np.tile(np.array([[0.,-1.]]),(len(rows)-32,1))])]],format='csr')
        assert s.h.addCols(s.n+2,costs,bounds,np.full(s.n+2,core.kHighsInf),0,
                 np.zeros(s.n+3,np.int32),np.empty(0,np.int32),np.empty(0,float))==core.HighsStatus.kOk
        lower=np.r_[np.ones(s.m),np.full(len(rows),-core.kHighsInf)]
        upper=np.r_[np.ones(s.m),h]
        assert s.h.addRows(len(lower),lower,upper,mat.nnz,mat.indptr.astype(np.int32),mat.indices.astype(np.int32),
             mat.data)==core.HighsStatus.kOk
        s.pc=np.zeros((s.n,2));s.cc=np.zeros((s.n,2))
        print('reduced problem',s.n,s.m,len(rows),'nonzero',mat.nnz,flush=True)
    def lp(s,active):
        change=np.flatnonzero(active!=s.live).astype(np.int32)
        if len(change):
            low=np.zeros(len(change))
            assert s.h.changeColsBounds(len(change),change,low,np.where(active[change],core.kHighsInf,0.))==core.HighsStatus.kOk
            s.live=active.copy()
        s.h.run()
        if s.h.getModelStatus()!=core.HighsModelStatus.kOptimal:
            s.h.clearSolver()
            s.h.run()
        if s.h.getModelStatus()!=core.HighsModelStatus.kOptimal:raise RuntimeError(s.h.modelStatusToString(s.h.getModelStatus()))
        sol=s.h.getSolution()
        assert sol.value_valid and sol.dual_valid
        return np.asarray(sol.col_value)[:s.n],np.maximum(0.,-np.asarray(sol.row_dual)[s.slices])
    def bound(s,active,duals):
        scale=WEIGHT
        while True:
            p=np.rint(duals*scale)
            p[32:]=np.rint(duals[32:]*(F*scale))
            if np.dot(p[:32],s.abspeak)+np.dot(p[32:],s.caps)<8.e18:break
            scale//=10
            assert scale>0
        p=p.astype(np.int64)
        v=s.C@p[:32]+s.Q@p[32:]
        best=np.minimum.reduceat(np.where(active,v,np.iinfo(np.int64).max),s.lo)
        positive=np.flatnonzero(p)
        payment=sum(int(p[i])*int(s.rhs[i]) for i in positive)
        raw=np.sum(best,dtype=object)-payment
        return int(raw),v-best[s.route],p,scale
    def record(s,p):
        raw=hashlib.sha256(p.tobytes()).digest()
        if raw in s.prices:return s.prices[raw]
        index=len(s.saved);s.prices[raw]=index
        s.saved.append([[int(i),int(p[i])] for i in np.flatnonzero(p)])
        return index
    def choose(s,x,frac,duals):
        p=np.minimum(x[frac],1.-x[frac])
        impact=np.max(abs(s.C[frac][:,duals[:32]>1e-6]),axis=1) if max(duals[:32])>0 else 0.
        if s.heuristic=='fractional':score=p
        elif s.heuristic=='impact':score=p*(.2+np.log1p(impact/1e5))
        else:score=(p+.025)**.55*(.3+np.log1p(impact/1e6))*(1.+np.minimum(3,s.count[frac])*.15)
        return int(frac[np.argmax(score)])
    def node(s,active,depth):
        s.nodes+=1
        assert s.nodes<=s.limit
        x,duals=s.lp(active)
        bound,rc,p,factor=s.bound(active,duals)
        frac=np.flatnonzero(active & (abs(x-np.rint(x))>1.e-7))
        if s.nodes<=8 or s.nodes%2000==0:
            print('visited',s.nodes,'depth',depth,'gap',-bound/factor,'LP frac',len(frac),'active',int(active.sum()),'prices',len(s.saved),
                 'wall',round(time.perf_counter()-s.start,2),flush=True)
        if bound>0:
            s.counts['leaves']+=1
            return s.record(p)
        take=np.logical_and(active,rc<=-bound)
        removed=np.count_nonzero(active^take)
        if removed>=max(1,int(s.phase*(active.sum()-s.m)*.025)):
            s.counts['tightens']+=1
            entry=s.record(p)
            if not np.logical_or.reduceat(take,s.lo).all():raise ValueError('check excess')
            active=take
            frac=frac[active[frac]]
        else:entry=-1
        sizes=np.add.reduceat(active.astype(int),s.lo)
        frac=frac[sizes[s.route[frac]]>1]
        if len(frac):
            split=s.choose(x,frac,duals)
        else:
            # Arithmetical conditioning: try higher precision prices or
            # split another choice until the individual assignment is exposed.
            s.counts['integral']+=1
            enabled=np.flatnonzero(active)
            if len(enabled)==s.m:
                q=np.r_[s.C[enabled].sum(axis=0),np.asarray(s.Q[enabled].sum(axis=0)).ravel()]
                z=int(np.argmax(q-s.rhs))
                assert int(q[z])>int(s.rhs[z]),('better',enabled)
                p=np.zeros_like(p);p[z]=1
                s.counts['leaves']+=1
                j=s.record(p)
                return j if entry<0 else [entry,j]
            pool=np.flatnonzero((sizes[s.route]>1)&active)
            split=int(pool[np.argmax(x[pool])])
        group=s.groups[s.route[split]]
        assert active[split] and active[group].sum()>1
        yes=active.copy();yes[group]=False;yes[split]=True
        no=active.copy();no[split]=False
        left=s.node(yes,depth+1)
        right=s.node(no,depth+1)
        return [entry,split,left,right]
def execute(limit=200000,heuristic='mix',phase=1):
    t=time.perf_counter();data=setup(True);search=Search(data,limit,heuristic,phase)
    tree=search.node(np.ones(search.n,bool),0)
    body=dict(number=search.nodes,stats=dict(search.counts),solution_sha256=digest(D/'solution.json'),
          reduction_sha256=digest(D/'reduced.json'),root_sha256=digest(D/'root_relaxation.json'),prices=search.saved,tree=tree)
    raw=gzip.compress(json.dumps(body,separators=(',',':')).encode(),compresslevel=6,mtime=0)
    print('finished',time.perf_counter()-t,search.nodes,search.counts,'compressed bytes',len(raw),flush=True)
    (D/('strict_bound.json.gz' if PENALTY>5000 else 'minimax_bound.json.gz')).write_bytes(raw)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=200000)
    p.add_argument('--heuristic',default='mix')
    p.add_argument('--phase',type=float,default=1.)
    p.add_argument('--strong',action='store_true',help='alternate structural slack price and separate proof')
    a=p.parse_args()
    execute(a.limit,a.heuristic,a.phase)


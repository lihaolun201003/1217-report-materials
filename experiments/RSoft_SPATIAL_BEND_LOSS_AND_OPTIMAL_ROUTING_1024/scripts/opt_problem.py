"""Frozen 9,427-route optical master. No field solver or deck generation."""
from board import *
from scipy import sparse
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
import scipy
sys.path.insert(0,str(Z/'master'))
from fast import maximal_groups
from propagate import supports,propagate,narrow

FROZEN='2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'
PREV=Z/'result'/'proof.json'
SCALE=10**9  # n-dB rounding per route, before summation
N=1024
def cost_basis():
    gate=require_accepted()
    p=jread(PREV)
    assert sha(BOARDS['Z1778'])==p['board_sha256']==FROZEN==jread(DB/'release.json')['baseline_sha256']
    assert p['upper_bound']==p['lower_bound']==1778 and len(p['domains'])==1024
    assert sha(PREV)==jread(Z/'result/validation.json')['proof_sha256']
    return gate,p
def load_costs(write=False):
    gate,p=cost_basis()
    rec=list(read_recipes(['LIB']))
    assert len(rec)==9427
    coords=[(i,k) for i,a in enumerate(p['domains']) for k in range(len(a))]
    assert len(coords)==len(rec)
    out=[]
    for j,(r,(i,k)) in enumerate(zip(rec,coords)):
        a=p['domains'][i][k]
        assert (j,i+1,k,a['sha256'],a['lifts'])==(r['index'],r['route_id'],r['variant'],r['route_hash'],r['lifts'])
        q=budget(r,'fund');g=budget(r,'guided')
        planes=[datum(t,'fund')[1] for t in r['planar_ids']]
        parts=[datum(t,'fund')[1] for _,t in r['special']]
        result=dict(index=j,route_id=i+1,variant=k,route_hash=r['route_hash'],length_mm=r['length_mm'],lifts=r['lifts'],
          fund_db=q['total_db'],guided_db=g['total_db'],lo_db=q['lo_db'],hi_db=q['hi_db'],
          mean_cost_ndb=round(q['total_db']*SCALE),upper_cost_ndb=round(q['hi_db']*SCALE),
          guarded_blocks=sum(x['tier']=='scalar_M_guarded' for x in planes),
          spatial_M_only=sum(x['tier']=='M' for x in parts),special=len(parts),
          unconverged=q['n_unconverged'],unresolved=q['n_unresolved'],n_terms=q['n_charged'],unknown=q['unknown_terms'],
          same_M_db=q['same_M_total_db'],same_F_db=q['same_F_total_db'],
          **{c+'_db':q[c+'_db'] for c in SOURCES})
        assert result['unknown']==0 and q['crossing_events']==0
        out.append(result)
    if write:
        cwrite(MILP/'candidate_costs.csv',out)
        jwrite(MILP/'basis.json',dict(release=gate['release'],gate_utc=gate['utc'],after_gate_utc=utc(),
            baseline_sha256=FROZEN,proof_sha256=sha(PREV),recipe_sha256=sha(G/'route_recipes.csv.gz'),
            costs_sha256=sha(MILP/'candidate_costs.csv'),candidates=len(out),guarded=sum(a['guarded_blocks']>0 for a in out),
            spatial_M_only=sum(a['spatial_M_only']>0 for a in out),unit_db=1/SCALE,
            implementation=dict(python=sys.version.split()[0],scipy=scipy.__version__,numpy=np.__version__)))
    else:
        t=jread(MILP/'basis.json')
        assert t['release']==gate['release'] and t['costs_sha256']==sha(MILP/'candidate_costs.csv')
        assert [str(r['fund_db']) for r in out]==[r['fund_db'] for r in cread(MILP/'candidate_costs.csv')]
    return p,rec,out,coords

def matrix(groups,n):
    idx=[v for g in groups for v in g]
    starts=np.cumsum([0]+[len(g) for g in groups])
    return sparse.csr_matrix((np.ones(len(idx)),idx,starts),shape=(len(groups),n))

class Problem:
    def __init__(self,write=False):
        self.p,self.rec,self.data,self.coords=load_costs(write)
        self.n=len(self.coords)
        self.dom=self.p['domains']
        self.cols={v:i for i,v in enumerate(self.coords)}
        self.edges={tuple(w[:4]) for c in self.p['rounds'] for w in c['witnesses']}
        assert len(self.edges)==62871 and len(self.p['rounds'])==1
        self.graph=supports(self.dom,self.edges)
        self.groups=[[self.cols[i,k] for k in range(len(v))] for i,v in enumerate(self.dom)]
        self.lo=np.array([q[0] for q in self.groups])
        self.cliques=sorted(tuple(self.cols[x] for x in c) for c in maximal_groups(self.dom,self.edges))
        self.A=matrix(self.cliques,self.n)
        self.E=matrix(self.groups,self.n)
        self.v=self.column('mean_cost_ndb')
        self.hi=self.column('upper_cost_ndb')
        self.lift=self.column('lifts')
        self.loss=self.column('fund_db')
        self.base=self.sel(self.p['selected_indices'])
        self.row=np.array([i for i,k in self.coords])
        assert self.lift[self.base].sum()==1778 and len(self.base)==N
        self.complete=self.column('guarded_blocks')==0
        assert np.all(self.complete[self.base])
        self.validate(self.base)
        print('basis',self.n,'edges',len(self.edges),'cliques',len(self.cliques),'full F planar',int(self.complete.sum()),flush=True)

    def sel(self,variants):
        return np.array([self.cols[i,k] for i,k in enumerate(variants)],dtype=np.int32)
    def column(self,c):
        return np.array([q[c] for q in self.data])
    def validate(self,j):
        assert len(j)==N and np.array_equal(self.row[j],np.arange(N))
        on=np.zeros(self.n,dtype=int);on[j]=1
        assert np.all(self.E@on==1) and np.all(self.A@on<=1)
        assert not any(j[i]==self.cols[i,k] and j[m]==self.cols[m,l] for i,k,m,l in self.edges)
    def show(self,j):
        self.validate(j)
        return dict(lifts=int(self.lift[j].sum()),mean_db=mean(self.loss[j]),max_db=float(self.loss[j].max()),
           p95_db=float(np.quantile(self.loss[j],.95)),worst_route_id=int(np.argmax(self.loss[j]))+1,
           changed=int(sum(j!=self.base)),guarded_routes=int(sum(~self.complete[j])),
           sum_ndb=int(self.v[j].sum()),max_ndb=int(self.v[j].max()),mean_hi_db=mean(self.column('hi_db')[j]))
    def allowed(self,mask):
        return [sum(1<<k for k,a in enumerate(group) if mask[a]) for group in self.groups]
    def keep(self,d):
        return np.array([j for j,(i,k) in enumerate(self.coords) if d[i]>>k&1],dtype=np.int32)
    def prune(self,mask):
        d=self.allowed(mask)
        return propagate(self.graph,d,range(N)) if all(d) else None

def prep():
    b=Problem(True)
    print('O0',b.show(b.base))
    print('routewise max/min',np.min([len(q) for q in b.dom]),np.max([len(q) for q in b.dom]))
    mins=np.minimum.reduceat(b.v,b.lo)
    print('bottlenecks',[(int(i+1),mins[i]/SCALE,len(b.dom[i])) for i in mins.argsort()[-10:]])
    path=MILP/'O0/routes_ramp.json';path.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(BOARDS['Z1778'],path)
    assert sha(path)==FROZEN
    for cap in [1778,None]:
        v=b.v
        c=(v-mins[b.row])/100000.
        G=b.A if cap is None else sparse.vstack([b.A,b.lift.reshape(1,-1)],format='csr')
        B=np.ones(len(b.cliques)) if cap is None else np.r_[np.ones(len(b.cliques)),cap]
        res=linprog(c,G,B,b.E,np.ones(N),method='highs')
        print('LP',cap,res.message)
        if res.success:
            x=res.x
            print('LB',(res.fun*100000+mins.sum())/N/SCALE,'frac',sum(abs(x-np.rint(x))>1e-7),'lifts',b.lift@x,
                  'price',res.ineqlin.marginals[-1],flush=True)
if __name__=='__main__':prep()

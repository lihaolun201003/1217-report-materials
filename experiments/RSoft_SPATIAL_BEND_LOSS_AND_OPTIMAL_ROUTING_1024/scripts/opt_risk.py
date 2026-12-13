"""O6 conditional engineering optimization, not a physical crosstalk certificate.
All new computations are discrete geometry, tabulated risk scoring and MILP.
"""
from opt_solve import *
from neighbours import X,KAP,GUARD,bracket,range_upper,board_idx
from gaps import g,expand
from engineer import geometry,deformed
from itertools import product
from functools import lru_cache

D6=MILP/'O6'
BASEPAIR=float(jread(X/'Z1778_metrics.json')['stress_worst_pair_db'])
INITIAL=10**(BASEPAIR/10)/4
def geometric_score(b):
    planar,design=geometry()
    summary=[]
    for i,r in enumerate(b.rec):
        a=deformed(r,'xy_minus',planar,design)
        h=deformed(r,'pitch_plus',planar,design)
        v=round(r['length_mm']*.001*SCALE)
        risks=int(a['below_15mm'])+int(h['below_15mm'])
        add=v+50000000*r['lifts']+10000000*risks
        summary.append(dict(index=i,route_hash=r['route_hash'],mean_ndb=int(b.v[i]),length_weight_ndb=v,
                lift_weight_ndb=50000000*r['lifts'],xy_below_15=int(a['below_15mm']),pitch_below_15=int(h['below_15mm']),
                n_radius_shocks=risks,fabrication_weight_ndb=10000000*risks,score_ndb=int(b.v[i])+add))
    return summary

class Scan:
    def __init__(self,b):
        self.b=b
        self.routes=[r for row in lib() for r,src in row]
        assert len(self.routes)==b.n and all(uid(r)==b.data[i]['route_hash'] for i,r in enumerate(self.routes))
        self.length=np.array([sum(map(part_length,r['parts']))*1000 for r in self.routes])
        assert np.max(abs(self.length/1000-b.column('length_mm')))<1.e-6
        self.known={}
    @lru_cache(maxsize=1900)
    def spans(self,i):
        return tuple(expand(self.routes[i]))
    def score(self,idx,special=None):
        """All cross-net pairs or only cross products for named nets; no field solves."""
        b=self.b
        vals=[x for i in idx for x in self.spans(i)]
        owner=np.array([i for i in idx for _ in self.spans(i)],dtype=np.int32)
        tree=g.Index(vals)
        amp=defaultdict(float);R=.100
        for off in range(0,len(vals),256):
            box=tree.box[off:off+256]+[-R,-R,R,R]
            u,v=tree.tree.query(g.shapely.box(*box.T));u+=off
            keep=(tree.rid[u]<tree.rid[v]) & (np.maximum(tree.lo[u]-tree.hi[v],tree.lo[v]-tree.hi[u])<=200)
            for ix,jx in zip(u[keep].tolist(),v[keep].tolist()):
                i=int(owner[ix]);j=int(owner[jx])
                x,y=vals[ix],vals[jx]
                if special is not None and (x.tag[0]-1,y.tag[0]-1) not in special:continue
                pair=bracket(x.arc,y.arc,R+GUARD,.000025)
                if pair is None or pair[0]>R+GUARD:continue
                for a,t,m,n in [(i,j,x.arc,y.arc),(j,i,y.arc,x.arc)]:
                    l=range_upper(m,n,.1)
                    u75=range_upper(m,n,.075) if pair[0]<.075 else 0.
                    amp[a,t]+=(max(0.,l-u75)*KAP[75]+u75*KAP[50])*1000.
        if special is not None:
            for a,d in special:
                for i,j in product(b.groups[a],b.groups[d]):
                    amp[i,j]+=0.;amp[j,i]+=0.
        result={(i,j):float((w+self.length[i]*KAP[100])**2) for (i,j),w in amp.items()}
        assert (max(self.length)*KAP[100])**2<INITIAL/10
        return result

    def extend(self,nets):
        todo=sorted(set(nets).difference(self.known))
        if not todo:return
        ids=sorted({i for pair in todo for u in pair for i in self.b.groups[u]})
        z=self.score(ids,set(todo))
        for u,v in todo:
            self.known[u,v]={(i,j):(z[i,j],z[j,i]) for i in self.b.groups[u] for j in self.b.groups[v]}
        print('evaluated',len(todo),'new route pairs',len(z),'directed choice pairs',flush=True)

    def seed(self):
        b=self.b
        boards=['O0','O1','O2','O3','O4','O5','O7','E1','E2','E3','E4','E7']
        seeds=set()
        for tag in boards:
            with np.load(X/f'{tag}_crosstalk.npz') as a:
                P=a['engineering_stress_power'];assert np.isfinite(P).sum()==N*(N-1)
                ii,jj=np.where(np.triu((P>INITIAL)|(P.T>INITIAL),1))
                seeds.update(zip(map(int,ii),map(int,jj)))
        self.extend(seeds)
        for tag in boards:
            pick=b.sel(jread(MILP/tag/'solution.json')['selected_indices'])
            with np.load(X/f'{tag}_crosstalk.npz') as a:
                P=a['engineering_stress_power']
                for (u,v),pairs in self.known.items():
                    y=pairs[pick[u],pick[v]]
                    assert all(abs(v/w-1)<1.e-10 for v,w in zip(y,(P[u,v],P[v,u]))),(tag,u,v,y,P[u,v],P[v,u])
        print('seed matrix replay',len(boards),len(seeds),flush=True)
    def face(self,mask):
        b=self.b
        out=[];values=[]
        for (u,v),pairs in sorted(self.known.items()):
            taken=[]
            for (i,j),(a,h) in sorted(pairs.items()):
                e=(*b.coords[i],*b.coords[j])
                if e in b.edges or not (mask[i] and mask[j]):continue
                out.append(dict(net_A=u+1,net_B=v+1,col_A=i,col_B=j,A_to_B=a,B_to_A=h,max_power=max(a,h)))
                taken.append(max(a,h))
            if not taken:raise RuntimeError(('empty net pair',u,v))
            values.append(dict(net_A=u+1,net_B=v+1,eligible=len(taken),minimum=max(min(taken),0.),
                 minimum_db=10*math.log10(min(taken)),largest_db=10*math.log10(max(taken))))
        return out,sorted(values,key=lambda r:-r['minimum'])

def inspect():
    b=Problem();place=Scan(b)
    place.seed()
    a,mins=place.face(b.v<=int(np.minimum.reduceat(b.v,b.lo).max()))
    cwrite(D6/'seed_pairs.csv',a);cwrite(D6/'seed_minima.csv',mins)
    print('threshold',10*math.log10(INITIAL))
    print('worst relaxed minima',mins[:5],flush=True)
    cwrite(D6/'weights.csv',geometric_score(b))

def opposing(table,threshold):
    return [(int(r['col_A']),int(r['col_B'])) for r in table if float(r['max_power'])>threshold]
def run():
    b=Problem()
    score=geometric_score(b)
    cwrite(D6/'weights.csv',score)
    v=np.array([a['score_ndb'] for a in score],dtype=np.int64)
    m=np.minimum.reduceat(v,b.lo);c=(v-m[b.row])/100000
    floor=int(np.minimum.reduceat(b.v,b.lo).max())
    mask=b.v<=floor
    scan=Scan(b);scan.seed()
    trials=[]
    for multiplier in [1.,2.]:
        level=INITIAL*multiplier
        for r in range(1,65):
            table,mins=scan.face(mask)
            edges=opposing(table,level)
            extra=matrix(edges,b.n)
            print('start risk iteration',r,'threshold',level,'pairs',len(mins),'conflicts',len(edges),utc(),flush=True)
            trial=milp(c,integrality=1,bounds=Bounds(0,mask.astype(float)),
                  constraints=[LinearConstraint(b.E,1.,1.),LinearConstraint(b.A,-np.inf,1.),LinearConstraint(extra,-np.inf,1.)],
                  options=dict(disp=True,mip_rel_gap=0.,time_limit=900))
            log=dict(multiplier=multiplier,iteration=r,threshold=level,checked_net_pairs=len(mins),conflicts=len(edges),
                     status=int(trial.status),message=trial.message)
            trials.append(log)
            if trial.status==2:
                cwrite(D6/'iterations.csv',trials)
                break
            assert trial.success and max(abs(trial.x-np.rint(trial.x)))<1.e-5
            j=np.flatnonzero(trial.x>.5);b.validate(j)
            assert b.v[j].max()==floor and max(extra@(trial.x>.5).astype(float),default=0)<=1.
            brute=scan.score(j)
            top=max(brute,key=brute.get);worst=brute[top]
            print('provisional',b.show(j),'max stress',10*math.log10(worst),top,flush=True)
            failures={tuple(sorted([int(b.row[i]),int(b.row[k])])) for (i,k),u in brute.items() if u>level}
            log.update(upper_integer_score=int(v[j].sum()),dual_integer_score=trial.mip_dual_bound*100000+int(m.sum()),
                 active_worst_db=10*math.log10(worst),new_net_pairs=len(failures),worst_columns=top)
            cwrite(D6/'iterations.csv',trials)
            if failures:
                assert failures.isdisjoint(scan.known)
                scan.extend(failures)
                continue
            cwrite(D6/'pair_witnesses.csv',table)
            cwrite(D6/'pair_minima.csv',mins)
            cfg=dict(tag='O6',cap=None,threshold=floor,full_planar_F=False,cost='score_ndb',target='engineering_pressure_constrained',
                     conditional_pair_limit=level,baseline_power_fraction=multiplier/4,
                     risk_sha256=sha(D6/'pair_witnesses.csv'),weights_sha256=sha(D6/'weights.csv'))
            status=dict(method='scipy.optimize.milp/HiGHS with separation of conditional pair conflicts',status=int(trial.status),
                success=True,message=trial.message,nodes=int(trial.mip_node_count),relative_gap_offset_objective=trial.mip_gap,
                row_offset=int(m.sum()),cost_scale=100000,dual_sum_units=trial.mip_dual_bound*100000+int(m.sum()),
                stress_worst_db=10*math.log10(worst),stress_worst_pair=[int(b.row[i])+1 for i in top],risk_constraints=len(edges))
            record(b,'O6',j,cfg,status,v)
            return
    raise RuntimeError('No verified engineering solution')
def verify():
    b=Problem()
    q=jread(D6/'solution.json')
    cfg=q['spec'];assert cfg['risk_sha256']==sha(D6/'pair_witnesses.csv') and cfg['weights_sha256']==sha(D6/'weights.csv')
    summary=geometric_score(b)
    assert [{k:str(v) for k,v in a.items()} for a in summary]==cread(D6/'weights.csv')
    scan=Scan(b)
    loaded=cread(D6/'pair_witnesses.csv')
    scan.extend({(int(a['net_A'])-1,int(a['net_B'])-1) for a in loaded})
    a,mins=scan.face(b.v<=cfg['threshold'])
    assert len(a)==len(loaded)
    for x,y in zip(a,loaded):
        # Changing spatial-query order only changes roundoff in nonnegative sums.
        for k,v in x.items():assert math.isclose(float(y[k]),v,rel_tol=1.e-12,abs_tol=0.),(v,y[k])
        assert (float(y['max_power'])>cfg['conditional_pair_limit'])==(x['max_power']>cfg['conditional_pair_limit'])
    threshold=cfg['conditional_pair_limit']
    assert cfg['baseline_power_fraction'] in (.25,.5)
    assert threshold==INITIAL*4*cfg['baseline_power_fraction']
    j=b.sel(q['selected_indices'])
    values=scan.score(j)
    sel=set(j)
    forbidden=opposing(a,threshold)
    assert not any(i in sel and k in sel for i,k in forbidden)
    assert len(forbidden)==q['solver']['risk_constraints']
    assert max(values.values())<=threshold
    matrix_file=X/'O6_crosstalk.npz'
    with np.load(matrix_file) as z:
        p=z['engineering_stress_power']
        worst=0.
        for i,s in enumerate(j):
            for h,t in enumerate(j):
                if i==h:continue
                v=values.get((s,t),(scan.length[s]*KAP[100])**2)
                worst=max(worst,abs(v/p[i,h]-1))
        assert worst<1.e-10 and np.nanmax(p)<=threshold
    info=dict(catalogue_scores=len(summary),probe_pairs=len(mins),checked_variant_pairs=len(a),pair_constraints=len(forbidden),
              peak_power=max(values.values()),conditional_limit=threshold,all_directed_screen=N*(N-1),
              maximum_relative_difference=worst,source_sha256=sha(matrix_file),physical_crosstalk_verified=False)
    jwrite(D6/'pair_replay.json',info);print(info)
if __name__=='__main__':
    if '--solve' in sys.argv:run()
    elif '--verify' in sys.argv:verify()
    else:inspect()

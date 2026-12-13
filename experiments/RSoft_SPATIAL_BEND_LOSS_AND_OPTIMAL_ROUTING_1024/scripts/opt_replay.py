"""Standalone, integer-only replay of finite-library lower certificates.

No call to HiGHS, scipy, optical_model, opt_problem, or the optimizer.
The historical geometry audit must validate the proof witnesses separately.
"""
from pathlib import Path
import csv,hashlib,gzip,json,sys,math
from collections import defaultdict,Counter
from itertools import combinations

ROOT=Path(__file__).resolve().parents[1]
M=ROOT/'11_loss_aware_milp'
F=ROOT.parent/'ZERO_CROSSING_1024/result'
def read(p):
    return json.loads((gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes()).decode('utf-8-sig'))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvdata(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def nat(n):return type(n)==int and n>=0

class Checker:
    def __init__(self):
        p=read(F/'proof.json')
        m=read(M/'basis.json')
        assert m['proof_sha256']==digest(F/'proof.json')=='ba07754ba90c74519099e794993b133b79b7699eeff2ad7a3fe468f30234cc38'
        assert digest(F/'routes_ramp.json')==p['board_sha256']==m['baseline_sha256']=='2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'
        assert m['costs_sha256']==digest(M/'candidate_costs.csv')
        self.m=m
        data=csvdata(M/'candidate_costs.csv')
        by=[];which=[];n=0
        for i,group in enumerate(p['domains']):
            by.append([])
            for k,a in enumerate(group):
                r=data[n]
                assert r['route_hash']==a['sha256'] and int(r['lifts'])==a['lifts']
                assert (int(r['index']),int(r['route_id']),int(r['variant']))==(n,i+1,k)
                assert r['unknown']=='0'
                for field,cost in [('fund_db','mean_cost_ndb'),('hi_db','upper_cost_ndb')]:
                    assert round(float(r[field])*10**9)==int(r[cost])>0
                by[-1].append(n);which.append(i);n+=1
        assert len(data)==n==9427 and len(by)==1024
        self.n=n;self.which=which;self.by=by
        self.data=data
        self.mean=[int(r['mean_cost_ndb']) for r in data]
        self.lift=[int(r['lifts']) for r in data]
        self.hi=[int(r['upper_cost_ndb']) for r in data]
        self.avoid={j for j,r in enumerate(data) if int(r['guarded_blocks'])}
        assert len(self.avoid)==276
        self.bottleneck=max(min(self.mean[j] for j in g) for g in by)
        self.old=p['selected_indices']
        self.edges=set()
        self.bad=[defaultdict(set) for _ in range(n)]
        for i,k,h,l,u,v in p['rounds'][0]['witnesses']:
            a,b=by[i][k],by[h][l];assert a<b
            self.edges.add((a,b));self.bad[a][h].add(b);self.bad[b][i].add(a)
        assert len(self.edges)==62871
        self.cl=read(M/'cliques.json.gz')
        live=set()
        for group in self.cl:
            assert group==sorted(set(group)) and all(nat(j) and j<n for j in group)
            for a,b in combinations(group,2):
                if which[a]!=which[b]:
                    assert (a,b) in self.edges
                    live.add((a,b))
        assert live==self.edges and len(self.cl)==15438
        self.base=[(dict.fromkeys(q,1),1) for q in self.cl+by]
        self.implications={}
        self.incoming=[defaultdict(list) for g in by]
        for a,forbidden in enumerate(self.bad):
            for z,row in forbidden.items():self.incoming[z][self.which[a]].append((a,row))
        print('catalogue and cliques verified',len(self.edges),len(self.cl),self.bottleneck,flush=True)

    def selected(self,tag):
        folder=M/tag
        item=read(folder/'solution.json')
        assert item['proof_sha256']==self.m['proof_sha256'] and item['source_sha256']==self.m['costs_sha256']
        assert len(item['selected_indices'])==1024
        pick=[]
        for i,k in enumerate(item['selected_indices']):
            assert nat(k)
            pick.append(self.by[i][k])
        taken=set(pick)
        assert not any(a in taken and b in taken for a,b in self.edges)
        s=item['statistics']
        assert sum(self.lift[j] for j in pick)==s['lifts']>=1778
        assert sum(self.mean[j] for j in pick)==s['sum_ndb']
        assert max(self.mean[j] for j in pick)==s['max_ndb']
        assert len(self.avoid & taken)==s['guarded_routes']
        g=read(folder/'validation.json')
        assert g['solution_sha256']==digest(folder/'solution.json') and g['experimental_geometry_pass']
        assert g['lifts']==s['lifts'] and g['same_plane_crossings']==0 and g['routes']==1024
        assert g['min_3d_radius_mm']>=15-1.e-7 and g['port_poses']==2048 and g['distinct_levels']==20
        assert g['clearance']['pass_'] and g['clearance']['violations']==0
        if not tag.startswith(('P','Q','H')) or tag in ('H1778','Q1779') or (folder/'routes_ramp.json').exists():
            assert digest(folder/'routes_ramp.json')==g['board_sha256']
            routes=read(folder/'routes_ramp.json')['routes']
            assert len(routes)==1024
            for route,j in zip(routes,pick):
                r=hashlib.sha256(json.dumps(route,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
                assert self.data[j]['route_hash']==r
        if tag=='O0':
            assert item['selected_indices']==self.old and g['board_sha256']==self.m['baseline_sha256']
        return item,pick

    def reduce(self,dom):
        # Remove unsupported choices to a fixed point using only the original pair witnesses.
        while True:
            changes=[]
            for i,vals in enumerate(dom):
                if not vals:return None
                for a in vals:
                    if any(dom[h].issubset(block) for h,block in self.bad[a].items()):
                        changes.append((i,a))
            if not changes:return dom
            for i,a in changes:dom[i].remove(a)

    def impossible_with(self,a):
        if a in self.implications:return self.implications[a]
        u=self.which[a]
        left={u:{a}}; eliminated=set()
        frontier={u}
        while frontier:
            h=frontier.pop()
            for i,rules in self.incoming[h].items():
                for j,T in rules:
                    if left[h]<=T and j not in eliminated and i!=u:
                        if i not in left:left[i]=set(self.by[i])
                        left[i].remove(j)
                        eliminated.add(j)
                        frontier.add(i)
        self.implications[a]=eliminated
        return eliminated

    def ceilings(self,tag,cfg,pick):
        """Recompute the admissible set and route-wise lower bounds using integer scenarios."""
        root=M/'ceilings'
        spec=read(root/'spec.json')
        assert cfg==spec['groups'][tag]
        def costs(filename,keys,token):
            path=root/filename
            assert digest(path)==token
            with gzip.open(path,'rt',encoding='utf-8-sig') as f:t=list(csv.DictReader(f))
            assert len(t)==self.n and all(int(r['index'])==i and r['route_hash']==self.data[i]['route_hash'] for i,r in enumerate(t))
            return {k:[int(r[k]) if r[k] else None for r in t] for k in keys}
        base=[self.by[i][k] for i,k in enumerate(self.old)]
        keys=spec['profiles']
        assert len(keys)==len(set(keys))==22 and keys[0]=='v3'
        vals=costs('profile_costs.csv.gz',keys,spec['inputs_sha256'])
        assert vals['v3']==self.mean and all(all(isinstance(x,int) and x>0 for x in v) for v in vals.values())
        if tag=='R2':keys=[k for k in keys if k.startswith('h28w_') or k in ('v3','h28w','s28w','dynamic_U')]
        assert keys==cfg['cases'] and len(keys)==(11 if tag=='R2' else 22)
        tops=[max(vals[k][j] for j in base) for k in keys]
        assert tops==cfg['ceilings_ndb']
        worst=[max(vals[k][j]-t for k,t in zip(keys,tops)) for j in range(self.n)]
        if tag=='R1':
            # A lower bound for the smallest attainable worst uplift under the O2 ceiling.
            possible=[min(worst[j] for j in row if self.mean[j]<=self.bottleneck) for row in self.by]
            tol=max(possible)
            assert tol==max(worst[j] for j in pick)==22490048 and possible[609]==tol
        else:tol=0
        assert cfg['delta_ndb']==tol
        excluded={j for j,e in enumerate(worst) if e>tol or (tag=='R1' and self.mean[j]>self.bottleneck)}
        if tag=='R3':
            assert digest(root/'process_filter.json')==cfg['local_filter_sha256']
            a=read(root/'process_filter.json')
            q=costs('process_costs.csv.gz',a['scenarios'],a['values_sha256'])
            assert len(q)==10 and len(a['maxima_ndb'])==10
            excluded.update(self.avoid)
            for col,h in zip(q.values(),a['maxima_ndb']):
                assert max(col[j] for j in base)==h
                excluded.update(j for j,c in enumerate(col) if c is None or c>h)
        assert sorted(excluded)==cfg['dropped'] and not excluded.intersection(pick)
        lower=[min(self.mean[j] for j in g if j not in excluded) for g in self.by]
        assert max(lower)==cfg['routewise_lower_max_ndb']==lower[cfg['binding_net']-1]
        return excluded

    def verify(self,tag,proof=None,write=True):
        root=M/tag;item,pick=self.selected(tag);cfg=item['spec']
        assert cfg['tag']==tag
        if tag=='O0':
            return dict(tag='O0',lower=1778,upper=1778,source='archived lift certificate')
        ceiling=tag in ('R0','R1','R2','R3')
        restricted=tag[0]=='E' or tag=='R3'
        dropped=self.ceilings(tag,cfg,pick) if ceiling else self.avoid if restricted else set()
        cap=(1778 if ceiling or tag in ('O1','O2','E1','E2') else int(tag[1:]) if tag.startswith('P') else None)
        threshold=self.bottleneck if tag in ('O2','O4','E2','E4','O6','R1') else None
        constrained=tag.startswith(('Q','H')) and tag[1:].isdigit() and 1778<=int(tag[1:])<=1815
        if constrained:
            cap=int(tag[1:]);threshold=self.bottleneck if tag[0]=='Q' else min(x for x in self.mean if x>self.bottleneck)
            assert cfg['target']=='peak_constrained_mean'
        assert cfg['cap']==cap and cfg['threshold']==threshold and cfg['full_planar_F']==restricted
        assert constrained or ceiling or tag in ('O1','O2','O3','O4','O5','O6','O7','E1','E2','E3','E4','E7') or (tag[0]=='P' and 1778<int(tag[1:])<1815)
        v=self.hi if tag in ('E7','O7') else self.mean
        if tag=='O6':
            assert cfg['cost']=='score_ndb' and cfg['risk_sha256']==digest(root/'pair_witnesses.csv')
            assert cfg['weights_sha256']==digest(root/'weights.csv')
            assert cfg['baseline_power_fraction'] in (.25,.5)
            pairtest=read(root/'pair_replay.json')
            assert pairtest['peak_power']<=pairtest['conditional_limit']==cfg['conditional_pair_limit']
            assert not pairtest['physical_crosstalk_verified']
            v=[]
            for j,r in enumerate(csvdata(root/'weights.csv')):
                assert int(r['index'])==j and r['route_hash']==self.data[j]['route_hash']
                length_cost=round(float(self.data[j]['length_mm'])*.001*10**9)
                cases=int(r['xy_below_15'])+int(r['pitch_below_15'])
                assert cases in (0,1,2)
                score=self.mean[j]+length_cost+50000000*self.lift[j]+10000000*cases
                assert int(r['score_ndb'])==score
                v.append(score)
            assert len(v)==self.n
        else:assert cfg['cost']==('upper_cost_ndb' if v is self.hi else 'mean_cost_ndb')
        ub=sum(v[j] for j in pick)
        assert ub==item['integer_sum']
        if cap is not None:assert item['statistics']['lifts']<=cap
        if threshold is not None:assert max(self.mean[j] for j in pick)<=threshold
        if threshold==self.bottleneck:assert max(self.mean[j] for j in pick)==self.bottleneck
        if tag=='O5':
            ref=self.verify('O3',write=False)
            assert ub==ref['lower']==ref['upper'] and max(self.mean[j] for j in pick)==self.bottleneck
            assert cfg['max_weight']==.1
            score=10*ub+1024*self.bottleneck
            assert score==item['solver']['joint_times_10N_ndb']
            result=dict(tag=tag,lower=score,upper=score,denominator_ndb=10*1024,
                        mean_certificate=digest(M/'O3/bound.json.gz'),bottleneck_ndb=self.bottleneck,gap=0)
            if write:dump(root/'verified_bound.json',result)
            return result
        certfile=root/'bound.json.gz'
        if not certfile.exists():certfile=root/'alternate_bound.json.gz'
        if proof is None:proof=read(certfile)
        assert proof['tag']==tag and proof['solution_sha256']==digest(root/'solution.json')
        assert proof['cliques_sha256']==digest(M/'cliques.json.gz')
        scale=proof['price_scale'];assert nat(scale) and scale>0
        rows=self.base.copy()
        if cap is not None:rows.append((dict(enumerate(self.lift)),cap))
        if tag=='O6':
            for u in csvdata(root/'pair_witnesses.csv'):
                if float(u['max_power'])<=cfg['conditional_pair_limit']:continue
                a,h=int(u['col_A']),int(u['col_B'])
                assert 0<=a<h<self.n and self.which[a]!=self.which[h]
                rows.append(({a:1,h:1},1))
            assert len(rows)-len(self.base)==pairtest['pair_constraints']
            extra={tuple(a) for a,h in rows[len(self.base):]}
            for verts in proof.get('risk_cliques',[]):
                assert verts==sorted(set(verts)) and all(nat(z) and z<self.n for z in verts)
                for i,j in combinations(verts,2):
                    assert self.which[i]==self.which[j] or (i,j) in self.edges or (i,j) in extra
                rows.append((dict.fromkeys(verts,1),1))
        assert len(rows)==proof['base_rows']
        for divisor,parents in proof['cg']:
            if divisor==0:
                assert parents==sorted(set(parents)) and all(nat(j) and j<self.n for j in parents)
                for a,b in combinations(parents,2):
                    if self.which[a]==self.which[b] or (a,b) in self.edges:continue
                    assert b in self.impossible_with(a) or a in self.impossible_with(b),(a,b)
                rows.append((dict.fromkeys(parents,1),1))
                continue
            assert nat(divisor) and divisor>=2 and parents
            vec=Counter();bound=0
            for i,mult in parents:
                assert nat(i) and i<len(rows) and nat(mult) and mult>0
                coeff,rhs=rows[i]
                bound+=mult*rhs
                for j,t in coeff.items():vec[j]+=mult*t
            # Each variable is nonnegative and integer. Flooring cannot increase the LHS.
            a={j:v//divisor for j,v in vec.items() if v>=divisor}
            rows.append((a,bound//divisor))
        for a,h in rows[len(self.base):]:
            assert sum(a.get(j,0) for j in pick)<=h
        dom=[{j for j in r if j not in dropped and
              (threshold is None or self.mean[j]<=threshold)} for r in self.by]
        assert all(k in r for k,r in zip(pick,dom))
        count=Counter()
        def visit(d,t):
            d=self.reduce(d)
            if d is None:
                assert t==dict(infeasible='arc consistency')
                count['pruned']+=1
                return math.inf
            count['states']+=1
            if 'split' in t:
                a=t['split'];assert nat(a) and a<self.n
                i=self.which[a]
                assert a in d[i] and len(d[i])>1
                sub=[z.copy() for z in d]
                sub[i]={a}
                d[i].remove(a)
                return min(visit(sub,t['yes']),visit(d,t['no']))
            separating=t.get('infeasible')=='positive separation'
            adj=[0]*self.n if separating else [h*scale for h in v]
            payment=0
            for u,w in t['prices']:
                assert nat(u) and u<len(rows) and nat(w) and w>0
                a,b=rows[u]
                for j,h in a.items():adj[j]+=h*w
                payment+=b*w
            count['positive_prices']+=len(t['prices'])
            raw=sum(min(adj[j] for j in opts) for opts in d)-payment
            lb=(raw+scale-1)//scale
            assert type(t['lower'])==int and lb==t['lower']
            if separating:
                assert lb>0
                count['separated']+=1
                return math.inf
            assert 'infeasible' not in t
            count['priced']+=1
            return lb
        lower=visit(dom,proof['tree'])
        assert lower==ub and count['states']==proof['states'],(lower,ub,count)
        result=dict(tag=tag,objective=cfg['cost'],cap=cap,peak_ndb_constraint=threshold,
                admissible_count=sum(map(len,self.by))-len(dropped),
                lower=lower,upper=ub,denominator_ndb=1024,gap=0,bottleneck_ndb=self.bottleneck,
                cg_cuts=len(proof['cg']),**count,proof_sha256=digest(certfile),certificate=certfile.name)
        if write:dump(root/'verified_bound.json',result)
        return result
PEAK=[*['H'+str(i) for i in range(1778,1784)],*['Q'+str(i) for i in range(1779,1784)],*['Q'+str(i) for i in range(1794,1803)]]
def dump(p,r):
    p.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not disable assertions')
    checker=Checker()
    names=sys.argv[1:] or ['O0','O1','O2','O3','O4','O5','O6','O7','E1','E2','E3','E4','E7','R0','R1','R2','R3',*['P'+str(k) for k in range(1779,1815)]]
    if not sys.argv[1:]:names+=PEAK
    for name in names:
        out=checker.verify(name)
        alt=M/name/'alternate_bound.json.gz'
        if alt.is_file() and (M/name/'bound.json.gz').is_file():
            another=checker.verify(name,proof=read(alt),write=False)
            another.update(proof_sha256=digest(alt),certificate=alt.name)
            dump(alt.parent/'verified_alternate.json',another)
            assert another['lower']==out['lower'] and another['upper']==out['upper']
        print(name,'verified',out['lower'],out['upper'],'gap 0',out.get('states','derived'),flush=True)

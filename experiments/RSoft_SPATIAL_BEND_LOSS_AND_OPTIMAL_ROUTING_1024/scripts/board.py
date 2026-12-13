"""Loss accounting at the level of entire primitives. No geometry search here.
This script fails closed for any missing library entry. Costs are never imputed.
"""
from recipes import *
from postbeam import NR,ME
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import groupby
from statistics import NormalDist

MILP=ROOT/'11_loss_aware_milp'
SOURCES=['propagation','planar_bend','vertical_transition','skew_turn','through_ramp','long_ramp','crossing']
assert SOURCES==COMPS
SCENARIOS=['same_M','same_F','independent_F','lab_v1','v2_cross','v1_planar_only','prefix_R15','alpha004','alpha006']
def release():
    version=jread(DB/'release.json')
    assert version['name']==api.VERSION and uid(version['sha256'])==version['release_id']
    for name,v in version['sha256'].items():assert v==sha(DB/name),name
    return version['release_id']

def charges(row):
    assert row['lifts']==len(row['vertical_ids'])+len(row['special'])
    for k in row['planar_ids']:yield 'planar_bend',k
    for k in row['vertical_ids']:yield 'vertical_transition',k
    for kind,k in row['special']:
        assert kind in ('through_ramp','long_ramp','skew_turn')
        yield kind,k
@lru_cache(maxsize=None)
def datum(k,s):
    value=api.lookup(k,s)
    if value['value_db'] is None:raise ValueError(('unsupported',k,s))
    raw=api._catalog()[0][k]
    assert raw['kind']==value['kind']
    return value,raw

def budget(row,s):
    assert s in api.SCOPES
    tag=row['board'];rid=row['route_id'];L=row['length_mm']; prop=api.propagation_loss(L)
    value={k:0. for k in COMPS}
    value['propagation']=prop
    lo=hi=prop
    supports=Counter();num=0;eve=0
    deviations=Counter()
    for kind,k in charges(row):
        r,a=datum(k,s)
        typ={'planar_bend':'planar_block','vertical_transition':'transition'}.get(kind,kind)
        assert r['kind']==typ,(tag,rid,k,typ,r['kind'])
        v=r['value_db'];value[kind]+=v;lo+=r['lower_db'];hi+=r['upper_db']
        supports[r['status']]+=1;num+=1
        for label in ['same_M','same_F']:
            deviations[label]+=float(a[s+'_'+label+'_db'] or 'nan')-v
        if kind!='planar_bend':
            deviations['independent_F']+=float(a[s+'_fft_check_db'])-v
        if kind=='vertical_transition':
            deviations['lab_v1']+=float(a[s+'_v1_db'])-v
        if kind=='planar_bend' and a.get(s+'_BPM_exit_db'):
            deviations['prefix_R15']+=float(a[s+'_BPM_exit_db'])-v
    if tag in HIST:
        v=api.frozen_crossing_loss(tag,rid,s)
        r=api._frozen()[tag,rid]
        assert r['route_hash']==row['route_hash']
        if v['value_db'] is None:raise ValueError((tag,rid,'missing frozen crossing'))
        eve=int(r['events']);value['crossing']=v['value_db']
        lo+=v['lower_db'];hi+=v['upper_db']
        deviations['v2_cross']=float(r[s+'_v2_hybrid_db'])-v['value_db']
        if eve>0:supports['engineering_proxy']+=eve;num+=eve
        else:assert value['crossing']==0.
    elif tag not in BOARDS and tag!='LIB':
        raise ValueError('crossing state unknown for unverified board '+tag)
    total=math.fsum(value.values())
    assert 0<prop<=total and lo<=total+1e-12 and hi>=total-1e-12 and math.isfinite(hi)
    rad=row['planar_v1_envelope_db']
    deviations['v1_planar_only']=rad-value['planar_bend']
    deviations['alpha004']=-.2*prop
    deviations['alpha006']=.2*prop
    # All alternative columns change a single stated convention.
    out=dict(board=tag,route_id=rid,scope=s,route_hash=row['route_hash'],length_mm=L,lifts=row['lifts'],
         planar_blocks=row['n_planar_blocks'],vertical_transitions=len(row['vertical_ids']),spatial_parts=len(row['special']),
         crossing_events=eve,**{k+'_db':value[k] for k in COMPS},total_db=total,lo_db=lo,hi_db=hi,
         stress_lo_with_alpha_db=lo-.2*prop,stress_hi_with_alpha_db=hi+.2*prop,
         n_charged=num,unknown_terms=0,n_proxy=supports['engineering_proxy'],n_unresolved=supports['unresolved']+supports['unresolved_upper_charge'],
         n_unconverged=supports['unconverged'],n_converged=supports['converged_tested_grids'],n_candidate=supports['candidate'],
         **{k+'_total_db':total+deviations[k] if math.isfinite(deviations[k]) else None for k in SCENARIOS})
    assert sum(out[k] for k in ['n_proxy','n_unresolved','n_unconverged','n_converged','n_candidate'])==num,dict(supports)
    return out

def stats(rows):
    n=len(rows); assert n==1024
    tag=rows[0]['board']; s=rows[0]['scope']
    assert all(r['board']==tag and r['scope']==s for r in rows)
    assert [r['route_id'] for r in rows]==list(range(1,1025))
    x=lambda q:np.array([r[q] for r in rows],dtype=float)
    p=x('total_db');w=int(np.argmax(p));c=sum(r['crossing_events'] for r in rows)
    assert c%2==0
    f=int(x('n_charged').sum());uk=int(x('unknown_terms').sum())
    q=dict(board=tag,scope=s,channels=n,lifts=int(x('lifts').sum()),crossings=c//2,mean_length_mm=x('length_mm').mean(),
            mean_db=p.mean(),min_db=p.min(),median_db=np.median(p),p95_db=np.quantile(p,.95),p99_db=np.quantile(p,.99),max_db=p.max(),
            std_db=p.std(),range_db=p.max()-p.min(),worst_route_id=w+1,mean_through_power=np.mean(10**(-p/10)),
            mean_pressure_lo_db=x('lo_db').mean(),mean_pressure_hi_db=x('hi_db').mean(),
            p95_pressure_lo_db=np.quantile(x('lo_db'),.95),p95_pressure_hi_db=np.quantile(x('hi_db'),.95),
            max_pressure_lo_db=x('lo_db').max(),max_pressure_hi_db=x('hi_db').max(),
            mean_with_alpha_lo_db=x('stress_lo_with_alpha_db').mean(),mean_with_alpha_hi_db=x('stress_hi_with_alpha_db').mean(),
            worst_route_at_hi=int(np.argmax(x('hi_db'))+1),db_coverage=1.-uk/f,unknown_terms=uk,
            n_terms=f,n_spatial=int(x('spatial_parts').sum()),n_vertical=int(x('vertical_transitions').sum()),
            n_planar=int(x('planar_blocks').sum()),n_routes_unconverged=int(np.count_nonzero(x('n_unconverged'))),
            n_routes_unresolved=int(np.count_nonzero(x('n_unresolved'))))
    assert q['lifts']==q['n_vertical']+q['n_spatial']
    for k in COMPS:
        v=x(k+'_db');q[k+'_mean_db']=v.mean();q[k+'_share']=v.sum()/p.sum();q['worst_'+k+'_db']=v[w]
    assert abs(sum(q[k+'_share'] for k in COMPS)-1)<1.e-12
    for k in ['n_converged','n_candidate','n_unconverged','n_proxy','n_unresolved']:q[k]=int(x(k).sum())
    for k in SCENARIOS:
        v=x(k+'_total_db')
        if np.isfinite(v).all():
            q[k+'_mean_db']=v.mean();q[k+'_p95_db']=np.quantile(v,.95);q[k+'_max_db']=v.max()
        else:q[k+'_missing']=int((~np.isfinite(v)).sum())
    if tag=='Z1778':
        assert abs(q['propagation_mean_db']-.6155109229)<2.e-9 and q['n_spatial']==17 and q['lifts']==1778
    if tag.startswith('Z'):assert q['lifts']==int(tag[1:])
    if tag in ['G4','variable_radius']:assert q['crossings']==(1283 if tag=='G4' else 1266)
    return q

def expression(recipes):
    weights=Counter()
    for r in recipes:
        for k,v in charges(r):weights[v]+=1
        if r['board'] in HIST:weights[(r['board'],r['route_id'])]+=1
    return math.fsum(r['length_mm'] for r in recipes),weights
def shared_cost_difference(left,right,s):
    # Difference of sums under one common catalogue. Identical entries cancel.
    lt,a=left;rt,b=right
    nom=lo=hi=(lt-rt)*.005; count=0
    for k in sorted(a.keys()|b.keys(),key=str):
        d=a[k]-b[k]
        if not d:continue
        count+=1
        val=api.frozen_crossing_loss(*k,s) if isinstance(k,tuple) else datum(k,s)[0]
        nom+=val['value_db']*d
        q=[d*val[x] for x in ('lower_db','upper_db')];lo+=min(q);hi+=max(q)
    return dict(difference_sum_db=nom,shared_lo_sum_db=lo,shared_hi_sum_db=hi,net_keys=count)
def comparisons(items,summary):
    values={(r['board'],r['scope']):r for r in summary}; out=[]
    forms={n:expression(group) for n,group in items.items()}
    for s in api.SCOPES:
        for ref in ('Z1778','Z2177'):
            for n in items:
                if n==ref:continue
                a=values[n,s]; b=values[ref,s]
                g=shared_cost_difference(forms[n],forms[ref],s)
                dif=a['mean_db']-b['mean_db']
                assert abs(g['difference_sum_db']/1024-dif)<1.e-9
                q=dict(board=n,minus=ref,scope=s,baseline_minus_reference_db=dif,
                  shared_lo_db=g['shared_lo_sum_db']/1024,shared_hi_db=g['shared_hi_sum_db']/1024,net_keys=g['net_keys'],
                  extra_pressure_per_alpha_unit_db_cm=(a['mean_length_mm']-b['mean_length_mm'])/10,
                  delta_p95_db=a['p95_db']-b['p95_db'],delta_max_db=a['max_db']-b['max_db'],
                  received_power_ratio_reference_over_baseline=b['mean_through_power']/a['mean_through_power'],
                  **{k+'_difference_db':a[k+'_mean_db']-b[k+'_mean_db'] for k in COMPS})
                for k in SCENARIOS:
                    col=k+'_mean_db'
                    if col in a and col in b:q[k+'_difference_db']=a[col]-b[col]
                out.append(q)
    return out

def group_all(items,out_path,summary_path):
    rows=[];summary=[];tail=[];bins=[];scenarios=[]
    for tag,group in items.items():
        for s in api.SCOPES:
            costs=[dict(budget(r,s),board=tag) for r in group]
            rows.extend(costs)
            v=stats(costs);summary.append(v)
            for i,r in enumerate(sorted(costs,key=lambda r:-r['total_db'])[:20]):
                tail.append(dict(rank=i+1,**r))
            P=np.array([r['total_db'] for r in costs])
            count,bounds=np.histogram(P,bins=np.arange(math.floor(P.min()*20),math.ceil(P.max()*20)+2)*.05)
            assert count.sum()==1024
            for j,val in enumerate(count):
                bins.append(dict(board=tag,scope=s,lo=bounds[j],hi=bounds[j+1],n=int(val),cumulative=int(count[:j+1].sum())))
            for a in ['nominal',*SCENARIOS]:
                key='total_db' if a=='nominal' else a+'_total_db'
                y=[r[key] for r in costs if r[key] is not None]
                z=dict(board=tag,scope=s,convention=a,available=len(y),not_available=1024-len(y))
                if len(y)==1024:z.update(mean_db=mean(y),p95_db=np.quantile(y,.95),max_db=max(y),worst_id=int(np.argmax(y))+1)
                scenarios.append(z)
            print(tag,s,v['lifts'],v['crossings'],np.round([v['mean_db'],v['p95_db'],v['max_db'],v['mean_pressure_hi_db']],7),v['worst_route_id'],flush=True)
    cwrite(out_path,rows)
    cwrite(summary_path,summary)
    return rows,summary,tail,bins,scenarios
def evaluate():
    do=release()
    items={tag:[] for tag in [*HIST,*BOARDS]}
    for r in read_recipes(items):items[r['board']].append(r)
    assert len(items)==12 and sum(map(len,items.values()))==12288
    rows,summary,tail,bins,scenarios=group_all(items,ROOT/'per_route_loss.csv',ROOT/'board_comparison.csv')
    differences=comparisons(items,summary)
    cwrite(OUT/'mean_contrasts.csv',differences)
    cwrite(OUT/'top20.csv',tail);cwrite(OUT/'histograms.csv',bins)
    cwrite(OUT/'model_scenarios.csv',scenarios)
    verify=sum(1 for r in rows if r['board']=='Z1778' and r['unknown_terms']==0)
    assert verify==2048 and all(r['db_coverage']==1. for r in summary)
    jwrite(OUT/'optical_gate.json',dict(utc=utc(),release=do,boards=list(items),verified_channels_Z1778=1024,scopes=list(api.SCOPES),
         sha256={p.relative_to(ROOT).as_posix():sha(p) for p in [ROOT/'per_route_loss.csv',ROOT/'board_comparison.csv',G/'route_recipes.csv.gz',OUT/'mean_contrasts.csv']}))

def require_accepted():
    gate=jread(OUT/'optical_gate.json')
    assert gate['release']==release() and gate['verified_channels_Z1778']==1024 and len(gate['boards'])>=11
    assert all(sha(ROOT/p)==sig for p,sig in gate['sha256'].items())
    v=[r for r in cread(ROOT/'board_comparison.csv') if r['board']=='Z1778']
    assert len(v)==2 and all(int(r['lifts'])==1778 and abs(float(r['propagation_mean_db'])-.6155109229)<2.e-9 for r in v)
    return gate

if __name__=='__main__':evaluate()


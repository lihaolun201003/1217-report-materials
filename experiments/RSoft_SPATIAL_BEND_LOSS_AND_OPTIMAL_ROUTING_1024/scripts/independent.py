"""Pure readback audit. No production cost calculator, lookup API, classifier,
predictor or optimizer is imported. Can run on a checkout without the raw drive.
"""
from common import *
import argparse,bisect,gzip,zipfile,statistics
from collections import Counter,defaultdict
from functools import lru_cache
A=ROOT/'evidence/audit'
D=ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
G=ROOT/'01_geometry_extraction'
NR=ROOT/'03_real_geometry_simulations'
ME=ROOT/'06_physical_mechanism'
CONV=ROOT/'05_numerical_convergence'
XT=ROOT/'10_crosstalk_validation'
BO=ROOT/'09_board_evaluation'
PROP=.05/10
SCOPES=('fund','guided')
COMPS=('propagation','planar_bend','vertical_transition','skew_turn','long_ramp','through_ramp','crossing')
ZSET={'Z8204','Z2993','Z2188','Z2177','Z2170','Z2015','Z1778'}
XSET={'G4','G5','G6','G7','variable_radius'}
def gz(p):
    with gzip.open(p,'rt',encoding='utf-8-sig') as f:yield from csv.DictReader(f)
def near(v,w,eps=3.e-10):
    diff=abs(float(v)-float(w))
    if not diff<=eps:raise ValueError((v,w,diff))
    return diff
def checkhash(parent,records):
    for k,h in records.items():
        assert not Path(k).is_absolute() and '..' not in Path(k).parts
        assert sha(parent/k)==h,k
def unique(rows,key):
    ret={}
    for r in rows:
        k=key(r)
        if k in ret:raise ValueError(('ambiguous',k))
        ret[k]=r
    return ret

def check_crossing():
    """Independent bisection at all historical directed events."""
    nodes=cread(NR/'planar_crossing/file_mode/node_validation.csv')
    table={s:sorted((float(r['angle_deg']),float(r['through_db'])) for r in nodes if r['scope']==s) for s in SCOPES}
    block=defaultdict(list);n=0;vis=set();cases=Counter();angles={}
    channels=defaultdict(set)
    for r in gz(RC/'11_board_evaluation/event_model_overlay.csv.gz'):
        t,s,i,j=r['scheme'],r['scope'],int(r['source_route']),int(r['event_id'])
        z=float(r['angle_deg']);lst=table[s]
        assert t in XSET and lst[0][0]<=z<=lst[-1][0] and 0<i<=1024
        assert (t,s,i,j) not in vis
        vis.add((t,s,i,j));n+=1;channels[t,s,j].add(i)
        near(angles.setdefault((t,j),z),z,1e-8)
        k=bisect.bisect_left(lst,(z,-math.inf))
        if z==lst[k][0]:
            value=lst[k][1];cases['native_angle']+=1
        else:
            x,a=lst[k-1];y,b=lst[k]
            assert x<z<y
            value=((z-x)*b+(y-z)*a)/(y-x)
            cases['linear_angle']+=1
        assert value>0
        block[t,s,i].append(value)
    for (t,s,j),ids in channels.items():
        assert len(ids)==2 and channels[t,'fund',j]==channels[t,'guided',j]
    records=cread(D/'frozen_crossings.csv')
    assert len(records)==5120
    assert n==sum(int(r['events']) for r in records)*2
    maxdiff=0.
    for r in records:
        for s in SCOPES:
            segment=block[r['board'],s,int(r['route_id'])]
            assert len(segment)==int(r['events'])
            maxdiff=max(maxdiff,near(math.fsum(segment),r[s+'_db']))
            assert 0<=float(r[s+'_lo_db'])<=float(r[s+'_db'])<=float(r[s+'_hi_db'])
    return dict(n_knot_records=len(nodes),direction_and_scope_records=n,physical_crossings=len(channels)//2,
         resolution=dict(cases),max_aggregate_discrepancy_db=maxdiff)

def validate_masks():
    tests=[]
    def dbc(z):
        assert math.isfinite(z) and z>0
        return 10*math.log10(z)
    def check(P,V):
        assert P.shape==V.shape==(1024,1024) and V.dtype==np.bool_
        assert not V.diagonal().any() and np.array_equal(np.isfinite(P),V) and np.isnan(P[~V]).all()
        assert ((P[V]>0)&(P[V]<=1)).all()
    for r in cread(ROOT/'crosstalk_coverage.csv'):
        tag=r['board'];a=np.load(XT/(tag+'_crosstalk.npz'))
        assert np.array_equal(a['route_ids'],np.arange(1,1025))
        v=a['near_100um']
        assert v.sum()==int(r['within_screen']) and np.array_equal(v,v.T)
        assert not v.diagonal().any()
        assert np.array_equal(a['near_piece_counts']>0,v)
        for k in ['gap_lo_um','gap_hi_um']:
            d=a[k];assert np.array_equal(np.isfinite(d),v) and np.isnan(d[~v]).all() and np.allclose(d[v],d.T[v])
        assert np.all(a['gap_lo_um'][v]<=a['gap_hi_um'][v]+1.e-10)
        check(a['native_power'],a['native_valid'])
        assert a['native_valid'].sum()==int(r['direct_native_resolved'])
        p=a['parallel_coprop_power'];mask=a['parallel_coprop_partial_mask']
        check(p,mask);assert mask.sum()==int(r['parallel_partial_pairs'])
        z=a['engineering_stress_power'];check(z,a['engineering_scenario_mask'])
        assert a['engineering_scenario_mask'].sum()==1024*1023
        totals=lambda x:np.nansum(x,axis=0)
        e=[near(r['stress_max_inbound_db'],dbc(max(totals(z)))),near(r['stress_worst_pair_db'],dbc(np.nanmax(z)))]
        assert int(totals(z).argmax())+1==int(r['stress_worst_victim'])
        if mask.any():
            e.append(near(r['partial_peak_channel_db'],dbc(max(totals(p)))))
            e.append(near(r['partial_peak_db'],dbc(np.nanmax(p))))
        test=dict(board=tag,directed=(1024*1023),native=int(a['native_valid'].sum()),near=int(v.sum()),partial=int(mask.sum()))
        m=XT/'modal/incident'/(tag+'_h28w_power.npz')
        if m.exists():
            c=np.load(m)
            P=c['conditional_coherent_stress'];V=c['partial_valid'];check(P,V)
            check(c['conditional_incoherent'],V)
            q=V.any(axis=0);assert np.array_equal(q,np.isfinite(c['partial_inbound']))
            assert np.allclose(totals(P)[q],c['partial_inbound'][q],atol=0.,rtol=1.e-11)
            block=defaultdict(list);missing=set()
            for u in cread(m.with_name(tag+'_h28w_events.csv')):
                pair=int(u['source'])-1,int(u['victim'])-1
                if u['aligned']=='False':missing.add(pair);continue
                assert u['total_coupling_resolved']=='False'
                block[pair].append(float(u['path_power']))
            measured=0
            for pair,values in block.items():
                if pair in missing:assert not V[pair];continue
                measured+=1;value=math.fsum(math.sqrt(v) for v in values)**2
                e.append(near(dbc(value),dbc(P[pair])))
            assert measured==V.sum()
            test['conditional_directed']=measured
        test['max_db_diff']=max(e)
        tests.append(test)
    return tests

def emission():
    folder=ROOT/'02_native_rsoft_models/paired'
    info=jread(folder/'contents.json');checkhash(folder,info['sha256'])
    checkhash(BASIS,info['basis'])
    runs=unique(cread(folder/'runs.csv'),lambda q:q['path'])
    ledger=unique(cread(ROOT/'native_simulation_ledger.csv'),lambda q:q['attempt_dir'])
    for k,d in runs.items():
        q=ledger[k]
        assert int(q['rc'])==0 and int(q['error_count'])==0
        for key in ['solver_sha256','design_sha256','monitor_sha256']:assert d[key]==q[key],k
        if d['field']=='out.fld':assert d['field_sha256']==q['final_field_sha256']
        assert q['disposition'] not in ('failed_exit','port_rejected')
    with zipfile.ZipFile(folder/'decks.zip') as archive:
        assert archive.testzip() is None
        assert len(archive.namelist())==info['unique_decks']
        for k in archive.namelist():
            content=archive.read(k)
            assert sha(content)+'.ind'==k
            assert b'launch_type = LAUNCH_FILE' in content and b'launch_field 1' not in content
    samples=unique(cread(NR/'beam_pairs.csv'),lambda r:(r['id'],r['tier']))
    samples.update({(r['id'],'lab'):r for r in cread(NR/'vertical_laboratory.csv')})
    obs={};worst=0.;min_p=1.
    for r in gz(folder/'endpoints.csv.gz'):
        k=r['id'],r['tier'];pair=samples[k]
        assert k not in obs
        raw=[list(map(float,r[field].split())) for field in ['incident','exit','ref_incident','ref_observed']]
        a,b,c,d=raw
        assert all(len(line) in [5,8] and min(line[1:5])>=0 for line in raw)
        min_p=min(min_p,a[1],c[1]);assert min_p>.9999
        if k[1]!='lab':
            assert a[0]==c[0]==0 and b[0]==d[0] and max(abs(y-z) for y,z in zip(a[1:5],c[1:5]))<1e-6
            near(pair['z_end_um'],b[0])
            assert -1.11*float(pair['dz_um'])-.021<=float(pair['z_error_um'])<=.011
        v={}
        for s,index in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
            p=lambda line:math.fsum(line[u] for u in index)
            x=10*math.log10(p(d)/p(b))
            if k[1]=='lab':x+=10*math.log10(p(a)/p(c))
            v[s]=x;worst=max(worst,near(x,pair[s+'_db']))
        assert runs[r['source']]['monitor_sha256']==pair.get('monitor_sha256',pair.get('mon_sha256'))
        obs[k]=v
    assert set(samples)==set(obs)
    return obs,dict(deck_count=info['unique_decks'],paired_records=len(obs),sources=len(runs),min_launch=min_p,max_difference_db=worst)

def materials(obs):
    version=jread(D/'release.json');checkhash(D,version['sha256']);checkhash(ROOT,version['sources'])
    assert version['release_id']==uid(version['sha256']) and version['alpha_db_cm']==.05
    gate=jread(BO/'optical_gate.json')
    assert gate['release']==version['release_id'] and gate['verified_channels_Z1778']==1024
    checkhash(ROOT,gate['sha256'])
    by=unique(cread(D/'library.csv'),lambda q:q['id'])
    assert len(by)==13597
    meta=jread(G/'centerlines.json');dig=jread(G/'spatial_hashes.json')
    assert len(meta)==184 and len(dig)==173
    seq=unique(cread(G/'planar_domains.csv'),lambda q:q['group_id'])
    assert len(seq)==13414
    arc={q['group_id']:q for q in cread(NR/'planar_blocks.csv') if q['tier']=='F'}
    acm={q['group_id']:q for q in cread(NR/'planar_blocks.csv') if q['tier']=='M'}
    assert set(acm)==set(seq) and len(seq.keys()-arc.keys())==257
    paired={t:unique(gz(ME/'coherent'/(t+'_blocks.csv.gz')),lambda q:q['id']) for t in ('s28w','h28w')}
    for vals in paired.values():assert vals.keys()==by.keys()
    pcontrols=unique(cread(CONV/'planar_checks.csv'),lambda q:(q['group_id'],q['scope']))
    states=Counter();sources=Counter();worst=0.
    counts=Counter()
    for k,r in by.items():
        if k in dig:
            assert dig[k][:20]==k and dig[k]==r['geometry_sha256'] and meta[k]['kind']==r['kind']
            assert uid(meta[k]['sequence'])==r['sequence_sha256']
            assert not k.startswith('D') and r['tier'] in ('M','F','U','X','Z')
            s=math.fsum(v[0] for v in meta[k]['sequence'])/1000
            near(s,r['length_mm'])
            sources['actual_spatial']+=1
        elif k.startswith('V'):
            height=int(r['height_um']);assert k=='V'+str(height) and r['tier']=='lab'
            near(30*math.acos(1-height/30000.),r['length_mm'],1e-7)
            sources['vertical']+=1
        else:
            assert k in seq and r['kind']=='planar_block' and r['tier']==('scalar_F' if k in arc else 'scalar_M_guarded')
            se=json.loads(seq[k]['sequence'])
            near(math.fsum(block[0] for block in se),r['length_mm'],1e-7)
            assert se==json.loads(r['sequence_mm']) and uid(se)==r['sequence_sha256']
            sources['planar_group']+=1
        for sc in SCOPES:
            value,lo,hi=[float(r[sc+t]) for t in ('_db','_lo_db','_hi_db')]
            if not (0<=lo<=value<=hi and value>0 and math.isfinite(hi)):raise ValueError(k)
            state=r[sc+'_status'];states[sc+'/'+state]+=1
            extra=[float(a[k][sc+'_db']) for a in paired.values()]
            assert lo<=min(extra)+1e-12 and max(extra)<=hi+1e-12
            if k in seq and k not in arc:
                u=pcontrols[k,sc]
                assert u['family']=='var_R' and not u['scalar_F_db'] and not r[sc+'_same_F_db']
                ym=float(acm[k][sc+'_db'])
                near(ym,u['scalar_M_db'])
                guard=float(u['local_halfwidth_db'])
                assert guard>=float(u['family_control_max_db'])>0
                original=max(ym+guard,*extra)
                near(value,hi)
            elif k in seq:
                original=float(arc[k][sc+'_db'])
            else:
                original=obs[k,r['tier']][sc]
            if state=='unresolved_upper_charge':
                assert original<=0;near(original,r[sc+'_signed_unresolved_db']);near(value,hi)
            else:worst=max(worst,near(original,value))
            counts[sc]+=1
    assert sources==dict(actual_spatial=173,planar_group=13414,vertical=10)
    return by,dict(version=version['release_id'],sources=sources,states=states,charges=counts,max_record_delta=worst)


def bill(recipe,lib,frozen,sc):
    tag=recipe['board'];rid=int(recipe['route_id']);h=recipe['route_hash']
    entries={}
    x=float(recipe['length_mm'])*PROP
    assert x>0
    entries['propagation']=x
    groups={name:[] for name in COMPS[1:]}
    vert=json.loads(recipe['vertical_ids']);special=json.loads(recipe['special'])
    planar=json.loads(recipe['planar_ids'])
    assert len(vert)+len(special)==int(recipe['lifts'])
    assert len(planar)==int(recipe['n_planar_blocks'])
    for k in vert:
        v=lib[k];assert v['kind']=='transition'
        groups['vertical_transition'].append(v)
    for k in planar:
        v=lib[k];assert v['kind']=='planar_block'
        groups['planar_bend'].append(v)
    for kind,k in special:
        v=lib[k];assert kind==v['kind'] and kind in ['skew_turn','long_ramp','through_ramp']
        groups[kind].append(v)
    count=0
    if tag in XSET:
        q=frozen[tag,rid];assert q['route_hash']==h
        count=int(q['events']);groups['crossing'].append(q)
    else:assert tag in ZSET or tag=='LIB'
    bound=[x,x]
    for name,sup in groups.items():
        entries[name]=math.fsum(float(v[sc+'_db']) for v in sup)
        for i,term in enumerate(('_lo_db','_hi_db')):bound[i]+=math.fsum(float(v[sc+term]) for v in sup)
    v=math.fsum(entries.values())
    assert bound[0]<=v+1.e-12 and bound[1]>=v-1.e-12
    return entries,v,bound,count

def quant(seq,p):
    u=sorted(seq);z=(len(u)-1)*p;k=math.floor(z)
    return u[k]+(z-k)*(u[min(k+1,len(u)-1)]-u[k])
def historical(lib):
    values=unique(cread(ROOT/'per_route_loss.csv'),lambda q:(q['board'],int(q['route_id']),q['scope']))
    summaries=unique(cread(ROOT/'board_comparison.csv'),lambda r:(r['board'],r['scope']))
    assert len(values)==24576 and len(summaries)==24
    crosses=unique(cread(D/'frozen_crossings.csv'),lambda r:(r['board'],int(r['route_id'])))
    seen=set();stats=defaultdict(list);maxdiff=0.;library=0
    costs=cread(ROOT/'11_loss_aware_milp/candidate_costs.csv');assert len(costs)==9427
    for r in gz(G/'route_recipes.csv.gz'):
        tag=r['board'];rid=int(r['route_id'])
        if tag=='LIB':
            for s in SCOPES:
                _,v,bound,k=bill(r,lib,crosses,s)
                assert v>0 and k==0
                x=costs[int(r['index'])];assert x['route_hash']==r['route_hash']
                near(v,x[s+'_db'])
                if s=='fund':near(bound[0],x['lo_db']);near(bound[1],x['hi_db'])
            library+=1;continue
        assert tag in ZSET|XSET and (tag,rid) not in seen
        seen.add((tag,rid))
        for s in SCOPES:
            ref=values[tag,rid,s]
            assert int(ref['unknown_terms'])==0 and ref['route_hash']==r['route_hash']
            parts,total,(lo,hi),n=bill(r,lib,crosses,s)
            assert int(ref['crossing_events'])==n and ref['lifts']==r['lifts']
            for k,v in parts.items():maxdiff=max(maxdiff,near(ref[k+'_db'],v))
            for k,v in [('total_db',total),('lo_db',lo),('hi_db',hi)]:maxdiff=max(maxdiff,near(ref[k],v))
            if tag in ZSET:assert n==0 and float(ref['crossing_db'])==0
            stats[tag,s].append((rid,total,lo,hi,int(r['lifts']),n,parts))
    assert library==9427 and len(seen)==12288
    rows=[]
    for (tag,s),samples in stats.items():
        t=sorted(samples);ref=summaries[tag,s]
        assert [x[0] for x in t]==list(range(1,1025))
        r=[x[1] for x in t];lo=[x[2] for x in t];hi=[x[3] for x in t]
        events=sum(x[5] for x in t);lifts=sum(x[4] for x in t)
        assert events%2==0 and events==int(ref['crossings'])*2 and lifts==int(ref['lifts'])
        if tag in ZSET:assert lifts==int(tag[1:])
        rate=statistics.fmean(v[6]['propagation'] for v in t)
        if tag=='Z1778':near(.6155109229,rate,1.e-9)
        assert int(ref['worst_route_id'])-1==r.index(max(r))
        expr=dict(mean=statistics.fmean(r),std=statistics.pstdev(r),mean_pressure_lo=statistics.fmean(lo),mean_pressure_hi=statistics.fmean(hi),
            median=statistics.median(r),p95=quant(r,.95),p99=quant(r,.99),min=min(r),max=max(r),range=max(r)-min(r),
            p95_pressure_lo=quant(lo,.95),p95_pressure_hi=quant(hi,.95),max_pressure_lo=max(lo),max_pressure_hi=max(hi))
        delta=max(near(ref[k+'_db'],v) for k,v in expr.items())
        sumdb=math.fsum(r)
        for k in COMPS:
            z=math.fsum(v[6][k] for v in t)
            near(z/1024,ref[k+'_mean_db']);near(z/sumdb,ref[k+'_share'])
        near(ref['mean_through_power'],statistics.fmean(10**(-v/10) for v in r))
        assert float(ref['db_coverage'])==1 and int(ref['unknown_terms'])==0
        rows.append(dict(board=tag,scope=s,n=len(t),lifts=lifts,crossings=events//2,propagation_db=rate,
            mean_db=expr['mean'],p95_db=expr['p95'],max_db=expr['max'],worst=1+r.index(max(r)),max_stat_delta_db=delta))
    assert len(rows)==24
    cwrite(A/'historical_replay.csv',rows)
    return dict(historical_rows=len(values),boards=len(rows)//2,library_covered=library,max_route_component_delta_db=maxdiff,
                largest_statistic_delta_db=max(q['max_stat_delta_db'] for q in rows))

def check_raw_fields():
    # Only native planes embedded in the checkout are tested here.
    mats={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    names=[p for p in (ME/'beam').glob('*/*.npz') if p.parent.name in ['F','direct22']]
    assert sum(p.parent.name=='F' for p in names)>=39
    fields=0;planes=0;maxdiff=0.;length_err=0.
    db=jread(G/'centerlines.json')
    for p in names:
        k=p.stem;t=p.parent.name
        with np.load(p,allow_pickle=False) as a:
            f=a['monitor'];ref=a['ref_monitor'];u=a['sequence']
            assert f.shape==ref.shape and len(f)>1 and f.shape[1]==8
            assert np.array_equal(f[:,0],ref[:,0]) and np.all(np.diff(f[:,0])>0)
            assert [f[0,0],a['stride_indices'][0]]==[0,0]
            assert np.max(abs(u-np.asarray(db[k]['sequence'])))<1.e-9
            w=a['final'];assert np.iscomplexobj(w) and np.max(abs(w))>0 and np.isfinite(w).all()
            assert w.shape==(len(a['y_um']),len(a['x_um']))
            q=mats[k,t]
            near(f[-1,0],q['z_end_um']);near(len(u)+1,len(a['edge_um']))
            for sc,j in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
                y=10*math.log10(math.fsum(ref[-1,j])/math.fsum(f[-1,j]))
                maxdiff=max(maxdiff,near(y,q[sc+'_db']))
            length_err=max(length_err,abs(float(q['length_um'])-math.fsum(u[:,0])))
            fields+=1;planes+=len(f)
    hist=cread(ME/'whole/native_whole.csv')
    assert len(hist)==22 and len({(r['board'],r['route_id'],r['tier']) for r in hist})==11
    for rec in hist:
        path=ME/'whole'/rec['sample']
        assert rec['sample_sha256']==sha(path)
        with np.load(path,allow_pickle=False) as a:
            v=a['monitor'];w=a['straight']
            assert v.shape==w.shape and np.array_equal(v[:,0],w[:,0])
            idx=[1] if rec['scope']=='fund' else [1,3,4]
            delta=10*math.log10(math.fsum(w[-1,idx])/math.fsum(v[-1,idx]))
            maxdiff=max(maxdiff,near(delta,rec['native_isolated_full_route_db']))
            near(delta+PROP*float(rec['length_mm']),rec['native_with_propagation_db'])
    return dict(portable_complex_fields=fields,archived_monitor_rows=planes,full_route_measurements=len(hist)//2,
                 worst_excess_delta_db=maxdiff,maximum_length_difference_um=length_err)

def evaluate(early=False):
    A.mkdir(exist_ok=True,parents=True)
    results=dict(crossing=check_crossing(),crosstalk=validate_masks())
    if early:
        print(results)
        return results
    obs,results['native']=emission()
    lib,results['catalogue']=materials(obs)
    results['boards']=historical(lib)
    results['portable']=check_raw_fields()
    print({k:v for k,v in results.items() if k not in ('crosstalk','catalogue')})
    jwrite(A/'independent_budget.json',results)
    return results
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without Python -O so all checks execute.')
    evaluate('--early' in sys.argv)


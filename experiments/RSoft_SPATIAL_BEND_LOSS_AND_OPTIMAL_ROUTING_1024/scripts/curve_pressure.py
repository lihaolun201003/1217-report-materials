"""Augment engineering widths at frozen historical junctions. Never change the angular nominal.
Straight / straight on the whole window is the identity in the paired test,
not zero loss. Results from independent propagation are sensitivity estimates.
The nonadditive part of a common-window pair is split across its two incidences
ON THE SAME THROUGH arm. No split between source and destination.
"""
from event_trace import *
from event_positions import HERE,read_positions
import re
PANEL=D/'curvature_panel'
OUT=HERE/'shape_stress.csv.gz'
def key(r):return r['board'],int(r['event']),r['arm']
def ident(r):return r['board'],int(r['event']),int(r['source'])
def load_scalar():
    data=defaultdict(dict)
    for p in (PANEL/'quartets.csv',HERE/'local/quartets.csv'):
        with p.open(encoding='utf-8-sig',newline='') as f:
            for r in csv.DictReader(f):
                k=key(r);t=r['tier']
                q={}
                for s in SCOPES:
                    power=[float(r[s+'_'+z+'_power']) for z in ('arc','isolated','tangent','straight')]
                    assert min(power)>0 and max(power)<1+1.e-9
                    w=-10*math.log10(power[0]*power[3]/(power[1]*power[2]))
                    assert abs(w-float(r[s+'_delta_db']))<1e-11
                    q[s]=(w,float(r[s+'_arc_db']))
                assert t not in data[k]
                data[k][t]=q
    assert Counter(t for v in data.values() for t in v)=={'M':18106,'F':824,'W':157,'U':14}
    return data
def primary_controls():
    native=defaultdict(list)
    for r in cread(D/'curved/directional_check.csv'):
        if r['valid_tilt']=='True' and r['curve']=='True':
            native['G4',581,int(r['source']),r['scope']].append((float(r['through_db']),float(r['last_10_um_db'])))
    obs=cread(PANEL/'native/response.csv')
    assert len(obs)==12
    for r in obs:
        name,e,arm=re.fullmatch(r'j(.+)_(\d+)([ab])',r['tag']).groups()
        peers=[(name,int(e))]
        if peers==[('G4',29)]:peers.append(('variable_radius',508))
        for tag,i in peers:
            for s in SCOPES:
                native[tag,i,int(r['incident']),s].append((float(r[s+'_arc_db']),float(r[s+'_arc_span_db'])))
    assert len(native)==16
    return native
def archived_pairs():
    # Distinct launch history and detector placement. Preserve as a sensitivity
    # only even where the physical events and through direction can be matched.
    z=defaultdict(list)
    for r in cread(V/'K_multiple_crossing/joint_comparison.csv'):
        if not r['family'].startswith('pair') or r['traversal']!='1' or r['launch_mode']!='0':continue
        if r['evaluation']!='endpoint' or r['status']!='computed' or not r['delta_il_db']:continue
        s={'receiver_m0':'fund','tracked_sum_m0_m1_m2':'guided'}.get(r['metric'])
        if s is None:continue
        e,f=map(int,r['event_ids'].split(';'))
        q=(r['scheme'],int(r['main_route']),e,f,s)
        w=-10*math.log10(float(r['q_joint'])*float(r['q_r0'])/(float(r['q_a'])*float(r['q_b'])))
        assert abs(w-float(r['delta_il_db']))<1.e-10
        z[q].append(w)
    assert len(z)==10 and sum(map(len,z.values()))==22
    return z
def pair_controls(tail):
    paths=[HERE/'clusters/paired_controls.csv']
    if tail:paths.extend([HERE/'clusters/tail_controls.csv',HERE/'clusters/additional_controls.csv'])
    pairs=defaultdict(list)
    for path in paths:
        for r in cread(path):
            pairs[r['board'],int(r['source']),int(r['first']),int(r['second'])].append(r)
    assert len(pairs)>=10
    widths=defaultdict(list);checks=[];historic=archived_pairs();comparison=[]
    for (tag,rid,a,b),v in sorted(pairs.items()):
        by={}
        for x in v:
            k=x['tier'],float(x['extra_um'])
            if k in by:
                assert (tag,rid,a,b)==('G4',117,72,73)
                assert all(x[j]==v0 for j,v0 in by[k].items() if j!='selection')
            else:by[k]=x
        assert ('M',0.) in by
        t=next(k for k in ('U','F','M') if (k,0.) in by)
        q=v[0]
        for s in SCOPES:
            def diff(x):
                reference,a1,b1,p=[float(x[s+'_'+k+'_power']) for k in ('reference','a','b','joint')]
                u=-10*math.log10(p*reference/(a1*b1))
                assert abs(u-float(x[s+'_nonadditive_db']))<1e-10
                return u
            d={k:diff(x) for k,x in by.items()}
            observed=max(abs(y) for y in d.values())
            old=historic.get((tag,rid,a,b,s),[])
            bound=max([observed,*map(abs,old)])
            r=dict(board=tag,source=rid,first=a,second=b,scope=s,separation_um=q['separation_um'],
                   overlap_original_um=q['overlap_original_um'],finest=t,adopted_db=d[t,0.],abs_max_db=observed,
                   historical_controls=len(old),pressure_db=bound,
                   signed_min_db=min(d.values()),signed_max_db=max(d.values()),
                   **{k+str(int(x))+'_db':w for (k,x),w in d.items()})
            checks.append(r)
            for e in (a,b):widths[tag,e,rid,s].append((d[t,0.]*.5,bound*.5))
    for (tag,rid,a,b,s),old in historic.items():
        local=next((r for r in checks if (r['board'],r['source'],r['first'],r['second'],r['scope'])==(tag,rid,a,b,s)),None)
        bound=max(map(abs,old))
        comparison.append(dict(board=tag,source=rid,first=a,second=b,scope=s,n=len(old),archive_min_db=min(old),
            archive_max_db=max(old),new_scalar_db=local['adopted_db'] if local else None,
            basis='legacy_launch_changed_ports_only' if not local else 'both_models_different_ports',
            retained_stress_db=local['pressure_db'] if local else bound))
        if local is None:
            for e in (a,b):widths[tag,e,rid,s].append((None,.5*bound))
    if tail:assert len(pairs)==181 and sum(v['new_scalar_db'] is None for v in comparison)==2
    cwrite(HERE/'clusters/legacy_comparison.csv',comparison)
    cwrite(HERE/'clusters/summary.csv',checks)
    return widths
def charges():
    with gzip.open(D/'event_charges.csv.gz','rt',encoding='utf-8-sig') as f:
        return {ident(r):[int(r['neighbor']),float(r['charge_angle_deg']),*[float(r[s+'_db']) for s in SCOPES]] for r in csv.DictReader(f)}
def prepare(tail):
    lookup=charges();scalar=load_scalar();native=primary_controls();pair=pair_controls(tail)
    stats=defaultdict(list);seen=set()
    rows=[]
    for r in read_positions():
        k=key(r);q=ident(r)
        assert q not in seen;seen.add(q)
        nn,ang,*nom=lookup[q]
        assert nn==int(r['neighbor']) and abs(abs(float(r['folded_deg']))-ang)<1.01e-6
        line=r['status']=='straight'
        d=scalar.get(k,{})
        if line:assert not d and all(float(r[f'k{i}_{side}'])==0. for side in ('before','after') for i in (1,2))
        else:assert 'M' in d,k
        level=next((z for z in ['U','F','M'] if z in d),'identity')
        u={z:r[z] for z in ['board','event','arm','source','neighbor','status','bin','shape','close_pair_2L']}
        u.update(angle_deg=ang,tier=level,paired_neighbor_check=(*q,'fund') in pair)
        for s,v in zip(SCOPES,nom):
            a=(*q,s);delta={z:w[s][0] for z,w in d.items()}
            if not line:
                sens=delta[level];mx=max(map(abs,delta.values()))
                nominal_delta=d[level][s][1]-v
            else:sens=mx=0.;nominal_delta=None
            direct=max((abs(x-v)+h for x,h in native.get(a,())),default=None)
            coupled=pair.get(a,())
            joint=math.fsum(x[0] for x in coupled if x[0] is not None) if any(x[0] is not None for x in coupled) else None
            budget=math.fsum(x[1] for x in coupled) if coupled else None
            # Add the largest local scalar *difference* to the independent angular
            # width. At directly checked events also enclose the observed native
            # curve-vs-nominal difference plus its own terminal-plane span.
            u.update({s+'_nominal_db':v,s+'_signed_shape_db':sens,s+'_shape_stress_db':mx,
                s+'_arc_minus_nominal_db':nominal_delta,s+'_native_envelope_db':direct,
                s+'_pair_half_db':joint,s+'_allocated_pair_width_db':budget,
                s+'_MF_db':delta['F']-delta['M'] if 'F' in d else None,
                s+'_MW_db':delta['W']-delta['M'] if 'W' in d else None,
                s+'_FU_db':delta['U']-delta['F'] if 'U' in d else None})
            for b in ('all',r['bin']):stats[q[0],s,b].append(u)
        rows.append(u)
    assert set(lookup)==seen and len(seen)==31232
    assert set(native).union(pair)<={(b,e,i,s) for b,e,i in seen for s in SCOPES}
    assert sum(r['tier']!='identity' for r in rows)==len(scalar)
    with OUT.open('wb') as stream,gzip.GzipFile(filename='',fileobj=stream,mode='wb',mtime=0) as z,io.TextIOWrapper(z,encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    metrics=[]
    for b in BOARDS:
        for s in SCOPES:
            for band in ['all',*BUCKETS]:
                v=stats[b,s,band]
                if not v:continue
                def numbers(k):return np.array([r[s+'_'+k+'_db'] for r in v if r[s+'_'+k+'_db'] is not None])
                lo=numbers('nominal');mid=numbers('signed_shape');mx=numbers('shape_stress');joint=numbers('pair_half')
                a=dict(board=b,scope=s,bin=band,directed=len(v),scalar_directions=sum(r['tier']!='identity' for r in v),
                    exact_shape_identity=sum(r['tier']=='identity' for r in v),two_sided=sum(r['status']=='two_sided' for r in v),
                    nominal_db_per_route=lo.sum()/1024,shape_change_db_per_route=mid.sum()/1024,shape_pressure_db_per_route=mx.sum()/1024,
                    joint_assigned_directions=len(joint),joint_change_db_per_route=joint.sum()/1024 if len(joint) else None,
                    local_shape_abs_gt_005=sum(abs(mid)>.005),local_shape_abs_max_db=max(abs(mid)),
                    native_checked_directions=len(numbers('native_envelope')))
                for t in ['MF','MW','FU']:
                    x=abs(numbers(t))
                    a[t+'_n']=len(x)
                    if len(x):a[t+'_max_db']=x.max();a[t+'_mean_db']=x.mean()
                if band=='all':print(b,s,len(v),np.round([lo.sum()/1024,mid.sum()/1024,mx.sum()/1024,joint.sum()/1024],7))
                metrics.append(a)
    cwrite(HERE/'shape_summary.csv',metrics)
    jwrite(HERE/'stress_index.json',dict(archive_pair_sha256=sha(V/'K_multiple_crossing/joint_comparison.csv'),sha256=sha(OUT),direction_count=len(rows),scalar=len(scalar),paired_extension=tail,
        upstream_sha256={p.relative_to(D).as_posix():sha(p) for p in [D/'event_charges.csv.gz',HERE/'directed.csv.gz',
         HERE/'local/quartets.csv',PANEL/'quartets.csv',PANEL/'native/response.csv',D/'curved/directional_check.csv',HERE/'clusters/summary.csv']}))
def pressures():
    meta=jread(HERE/'stress_index.json')
    assert sha(OUT)==meta['sha256'] and all(sha(D/k)==v for k,v in meta['upstream_sha256'].items())
    data={}
    with gzip.open(OUT,'rt',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            for s in SCOPES:
                k=(*ident(r),s)
                assert k not in data
                width=float(r[s+'_shape_stress_db'])
                ref=r[s+'_native_envelope_db'];adjacent=r[s+'_allocated_pair_width_db']
                data[k]=(float(r[s+'_nominal_db']),width,float(ref) if ref else None,float(adjacent) if adjacent else None)
    assert len(data)==62464
    return data
if __name__=='__main__':
    prepare('--tail' in sys.argv)
    print('pressure records',len(pressures()))


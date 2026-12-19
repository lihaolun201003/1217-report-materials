"""Reconstruct v3 charges independently from 11 original boards + original fixed ports."""
from board_base import *
from itertools import groupby
from collections import Counter,defaultdict
from spatial import part_length
import numpy as np
sys.path.insert(0,str(DB))
import optical_model as m

CATEGORIES=['propagation','planar_bend','vertical_transition','skew_turn','through_ramp','long_ramp','crossing']
SCOPES=['fund','guided']
CSVARCH=[V/'per_route_loss.csv',MILP/'per_route_loss.csv',MILP/'robust32/R4/per_route_loss.csv']
CONNECT=PROJ/'OpticalWaveguideRouter2D/outputs/manual_c4_new_connectivity/NEW_MANUAL_CSV_1024_FULL_CAMPAIGN/inputs/connectivity_1024.csv'
PORTS=PROJ/'LOSS_AWARE_NATIVE_3D_ROUTING_1024/00_baseline_audit/port_inputs/resolved_ports.json'
CHARGES=V/'03_real_geometry_simulations/planar_crossing/event_charges.csv.gz'
TABLE=V/'03_real_geometry_simulations/planar_crossing/file_mode/node_validation.csv'
HISTAG={'G4','variable_radius'}

def stream(f):
    with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig',newline='') as fh:
        yield from csv.DictReader(fh)
def _key(x,k):
    return ':'.join(x[k+'_'+u] for u in ('connector','row','column'))
def _port(p,side):
    f=p['parts'][0 if side==0 else -1]
    assert f['kind']=='flat'
    u=f['primitives'][0 if side==0 else -1]
    q=[*u['p0' if side==0 else 'p1'],f['z_mm']]
    if u['kind']=='arc':
        a=u['start_angle']+side*u['sweep']
        v=np.sign(u['sweep'])*np.array([-np.sin(a),np.cos(a)])
    else:
        v=np.subtract(u['p1'],u['p0']);v=v/np.linalg.norm(v)
    return q,v*(-1 if side else 1)
def entities(r):
    for k,q in enumerate(r['parts']):
        kind=q['kind']
        if kind=='flat':
            seq=enumerate(q['primitives'])
            for isarc,group in groupby(seq,key=lambda x:x[1]['kind']=='arc'):
                if not isarc:continue
                group=list(group)
                plan=[(abs(w['sweep'])*w['radius'],math.copysign(1.,w['sweep'])/w['radius']) for _,w in group]
                assert min(w['radius'] for _,w in group)>=15-1e-7
                item=m.planar_loss(plan)
                yield k,group[0][0],group[-1][0],'planar_bend',item['id']
        elif kind=='transition':
            v=(q['z1']-q['z0'])*1000.
            item=m.vertical_loss(v,q['radius_mm'])
            yield k,0,1,'vertical_transition',item['id']
        else:
            assert kind in ('through_ramp','skew_turn','long_ramp')
            item=m.spatial_loss(q)
            assert item['id']==uid(q)[:20]
            yield k,0,len(q['pieces'])-1,kind,item['id']
def archive(path,tags):
    rows={}
    read=['total_db','route_hash','length_mm','lifts','crossing_events','n_charged','n_unconverged','n_unresolved','n_converged','n_proxy','n_candidate']+[a+'_db' for a in CATEGORIES]
    for a in stream(path):
        if a['board'] not in tags:continue
        key=a['board'],int(a['route_id']),a['scope']
        assert key not in rows
        rows[key]={k:a[k] for k in read}
    assert len(rows)==len(tags)*2*1024,(path,tags,len(rows))
    return rows
def write_gz(path,arr):
    import io
    with Path(path).open('wb') as fh:
        with gzip.GzipFile(fileobj=fh,mode='wb',filename='',mtime=0) as raw,io.TextIOWrapper(raw,encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(arr[0]),lineterminator='\n')
            w.writeheader();w.writerows(arr)
def summarize(tag,s,selected):
    vals=lambda k:np.array([float(r[k]) for r in selected])
    x=vals('total_db');L=vals('length_mm')
    w=np.argmax(x)
    cp=vals('crossing_events')
    n=vals('n_charged')
    assert len(x)==1024 and cp.sum()%2==0
    return dict(board=tag,scope=s,model='v3_recomputed',routes=len(x),lifts=int(vals('lifts').sum()),crossings=int(cp.sum()/2),mean_length_mm=L.mean(),
        mean_db=x.mean(),p50_db=np.median(x),p95_db=np.quantile(x,.95),p99_db=np.quantile(x,.99),max_db=x[w],worst_route_id=int(w+1),
        mean_linear_through=np.mean(10**(-x/10)),mean_lower_pressure_db=vals('lo_db').mean(),mean_upper_pressure_db=vals('hi_db').mean(),
        max_lower_pressure_db=vals('lo_db').max(),max_upper_pressure_db=vals('hi_db').max(),
        n_terms=int(n.sum()),n_routes_unconverged=int((vals('n_unconverged')>0).sum()),
        n_routes_unresolved=int((vals('n_unresolved')>0).sum()),n_routes_proxy=int((vals('n_proxy')>0).sum()),
        n_terms_converged=int(vals('n_converged').sum()),
        **{c+'_mean_db':vals(c+'_db').mean() for c in CATEGORIES},scope_limit='engineering_additive_isolated_components')
def main():
    checks=[];sources=[*BOARDS.values(),ALIAS,CONNECT,PORTS,CHARGES,*CSVARCH,
        DB/'library.csv',DB/'optical_model.py',DB/'frozen_crossings.csv',DB/'release.json',
        V/'scripts/spatial.py',HERE/'board_base.py',Path(__file__)]
    release=m.verify_release()
    assert release==jread(MILP/'basis.json')['release']
    sources.append(MILP/'basis.json')
    rulepath,rules=read_rules();sources.append(rulepath)
    conn={int(z['route_id']):tuple(_key(z,k) for k in ('source','target')) for z in stream(CONNECT)}
    ports=jread(PORTS)
    assert len(conn)==1024 and len(ports)==2048 and {y for p in conn.values() for y in p}==set(ports)
    cross=defaultdict(list)
    for t in stream(CHARGES):
        if t['board'] in HISTAG:cross[t['board'],int(t['source'])].append(t)
    n=Counter()
    for (b,r),q in cross.items():n[b]+=len(q)
    assert n=={'G4':2566,'variable_radius':2532}
    parts,lookup=m._catalog();frozen=m._frozen()
    refs={}
    for fn,tags in zip(CSVARCH,[list(BOARDS)[:6],['O0','O1','O2','O3','O6'],['R4']]):refs.update(archive(fn,tags))
    rows=[];names=[];usage=defaultdict(Counter);overview=[];summary=[];targets=[];by_tag={}
    for tag,f in BOARDS.items():
        data=load(tag);bhash=sha(f)
        if tag in ('O1','O2','O3','O6','R4'):sources.append(f.parent/'validation.json')
        poserr=0.;terr=0.;budgeterr=0.;lengtherr=0.;chargeerr=0.
        heights=set();starts=len(rows)
        for r in data:
            rid=r['route_id']
            routehash=uid(r);v3key=archive_id(tag,r)
            assert (r['source_endpoint'],r['target_endpoint'])==conn[rid]
            for side,nm in enumerate(conn[rid]):
                p,v=_port(r,side)
                q=ports[nm]
                poserr=max(poserr,math.dist(p,[*q['routing_xy'],q['z_mm']]))
                terr=max(terr,math.dist(v,q['inward']))
            heights.update(round(p['z_mm']*1000) for p in r['parts'] if p['kind']=='flat')
            L=math.fsum(part_length(q) for q in r['parts'])
            charges=list(entities(r))
            lifts=sum(k!='planar_bend' for _,_,_,k,_ in charges)
            assert lifts==sum(z['kind']!='flat' for z in r['parts'])
            for k,u,v,category,key in charges:
                delta=round(1000*(r['parts'][k]['z1']-r['parts'][k]['z0'])) if category=='vertical_transition' else None
                names.append(dict(board=tag,route_id=rid,part=k,first=u,last=v,category=category,id=key,dz_um=delta))
                usage[key][tag]+=1
                if tag=='O2' and key in ('V450','128d3afc96369b0500a8','6ea50494bf4209ca7a7e'):
                    targets.append(dict(board=tag,route_id=rid,part=k,id=key,dz_um=delta,route_hash=routehash,
                        category=category,original_fund_db=parts[key]['fund_db'],original_guided_db=parts[key]['guided_db'],
                        fund_status=parts[key]['fund_status'],guided_status=parts[key]['guided_status']))
            for s in SCOPES:
                ref=refs[tag,rid,s]
                assert ref['route_hash']==v3key,(tag,rid,ref['route_hash'],v3key)
                lengtherr=max(lengtherr,abs(float(ref['length_mm'])-L))
                vals={c:0. for c in CATEGORIES}
                vals['propagation']=.005*L
                lo=hi=vals['propagation']
                st=Counter()
                for _,_,_,category,key in charges:
                    p=parts[key];v=float(p[s+'_db']);a=float(p[s+'_lo_db']);z=float(p[s+'_hi_db'])
                    assert a<=v<=z and math.isfinite(v)
                    vals[category]+=v;lo+=a;hi+=z
                    st[p[s+'_status']]+=1
                cx=0
                if tag in HISTAG:
                    e=cross[tag,rid];cx=len(e)
                    fz=frozen[tag,rid]
                    assert int(fz['events'])==cx and fz['route_hash']==v3key
                    charge=math.fsum(float(c[s+'_db']) for c in e)
                    chargeerr=max(chargeerr,abs(charge-float(fz[s+'_db'])))
                    vals['crossing']=charge
                    lo+=float(fz[s+'_lo_db']);hi+=float(fz[s+'_hi_db'])
                    st['engineering_proxy']+=cx
                total=math.fsum(vals.values())
                result=dict(board=tag,route_id=rid,scope=s,route_hash=routehash,v3_route_hash=v3key,
                    length_mm=L,lifts=lifts,crossing_events=cx,**{k+'_db':v for k,v in vals.items()},total_db=total,
                    lo_db=lo,hi_db=hi,n_charged=len(charges)+cx,n_converged=st['converged_tested_grids'],
                    n_unconverged=st['unconverged'],n_candidate=st['candidate'],n_proxy=st['engineering_proxy'],
                    n_unresolved=st['unresolved']+st['unresolved_upper_charge'])
                assert abs(total-float(ref['total_db']))<1e-10,(tag,rid,s,total,ref['total_db'])
                for k,v in ref.items():
                    if k in ('route_hash','length_mm'):continue
                    delta=abs(result[k]-float(v))
                    budgeterr=max(budgeterr,delta)
                    assert delta<1e-10,(tag,rid,s,k,result[k],v)
                if tag=='Z1778':
                    alias=refs['O0',rid,s]
                    assert alias==ref
                rows.append(result)
        assert poserr<1e-6 and terr<1e-6 and lengtherr<1e-7 and chargeerr<1e-10
        assert heights==set(round(v*1000) for v in rules['plane_heights_mm'].values())
        for s in SCOPES:
            selected=[q for q in rows[starts:] if q['scope']==s]
            assert [q['route_id'] for q in selected]==list(range(1,1025))
            summary.append(summarize(tag,s,selected))
        d=dict(board=tag,source=source_name(f),sha256=bhash,ports=2048,levels=len(heights),
               max_port_error_mm=poserr,max_direction_error=terr,max_length_diff_mm=lengtherr,
               max_cross_charge_error_db=chargeerr,max_budget_or_count_delta=budgeterr,checked_routes=1024,checked_scopes=2)
        checks.append(d);print(d,flush=True)
    assert len(rows)==22528 and len(checks)==11
    assert sorted(set(r['route_id'] for r in targets if r['id']=='V450'))==[833,837,841,845,974]
    assert Counter(r['dz_um'] for r in targets if r['id']=='V450')=={-450:5,450:4}
    assert sorted([r['route_id'] for r in targets if r['id']!='V450'])==[209,421]
    for key in sorted(usage):
        a=parts[key]
        overview.append(dict(id=key,kind=a['kind'],tier=a['tier'],fund_db=a['fund_db'],guided_db=a['guided_db'],
            fund_status=a['fund_status'],guided_status=a['guided_status'],method=a['method'],source=a['source'],n=sum(usage[key].values()),
            **{b:usage[key][b] for b in BOARDS}))
    cwrite('board_identity.csv',checks);cwrite('source_manifest.csv',manifest(sources))
    cwrite('v3_recomputed.csv',summary);cwrite('component_usage.csv',overview);cwrite('O2_priority.csv',targets)
    write_gz('v3_per_route.csv.gz',rows);write_gz('component_map.csv.gz',names)
    jwrite('checks.json',dict(status='COMPLETED',boards=len(checks),original_ports=2048,checked_directed_routes=11264,
        channels_per_board=1024,scopes=SCOPES,n_rows=len(rows),components=len(overview),n_replacements=0,release=release,
        max_archived_budget_delta_db=max(t['max_budget_or_count_delta'] for t in checks),O0_identical_Z1778=True,
        absolute_native=False,evidence='same-input v3 arithmetic replay and geometry check'))
if __name__=='__main__':main()

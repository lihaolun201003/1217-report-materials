"""Strict revision overlay. The submitted input is a snapshot in its job directory."""
from board_base import *
from reprice import stream,write_gz
from history_loss import scores
from collections import defaultdict,Counter
import numpy as np
import re
BASE=JOB/'loss_v3b'
CANDIDATE=NEW/'06_SPATIAL_BEND_CONVERGENCE/v4_candidates.csv'
DUAL=V/'05_numerical_convergence/symmetry/vertical_with_late_350.csv'
def publish(stub,paths=None):
    assert re.fullmatch('[a-zA-Z0-9_]+',stub)
    path=JOB/stub
    path.mkdir(parents=True,exist_ok=True)
    paths=paths or [CANDIDATE]
    frozen=[]
    for k,p in enumerate(paths):
        q=path/f'input{k}.csv'
        data=p.read_bytes()
        if q.exists():assert q.read_bytes()==data
        else:q.write_bytes(data)
        frozen.append(dict(name=q.name,sha256=sha(data),original=source_name(p)))
    snap=path/'frozen.json'
    if snap.exists():assert jread(snap)==frozen
    else:jwrite(snap,frozen)
    return feed(stub,[(
        stub,'overlay.py',[],['checks.json','candidate_gate.csv','v4_per_route.csv.gz','v4_budget.csv','usage.csv','sources.csv'],
        dict(priority=9.3,lane='post',ram=565,deps=['board_loss_v3b']))])
def gate(row,part):
    """Supplement the owner's eligibility flag with an independent compatibility test."""
    if not part:return 'not_used_in_11'
    category=part['kind']
    if row['scope'] not in ('fund','guided'):return 'unsupported_scope'
    if row['direction'] not in ('positive','negative','symmetric'):return 'unsupported_direction'
    if category=='transition':
        if 'cartesian' not in row['model'].lower() or row['direction']=='symmetric':return 'cartesian_signed_evidence_required'
    if category in ('skew_turn','through_ramp','long_ramp') and 'transported' not in row['model'].lower():
        return 'wrong_spatial_reference'
    if row['eligible_for_replacement'].lower()!='true':return 'producer_held'
    if row['status']!='CONVERGED':return 'unpassed'
    if not all(row[k] for k in ('tier','value_db','evidence_path')):return 'missing_record'
    if not all(math.isfinite(float(row[k])) for k in ('value_db',)):return 'nonfinite'
    if not Path(row['evidence_path']).is_file():return 'missing_evidence'
    if row.get('old_db') and abs(float(row['old_db'])-float(part[row['scope']+'_db']))>1.e-7:return 'incompatible_baseline'
    if row.get('max_adjacent_post_C_db') and abs(float(row['max_adjacent_post_C_db']))>.00500001:return 'grid_spread'
    if row.get('max_same_grid_control_db') and abs(float(row['max_same_grid_control_db']))>.00500001:return 'control_spread'
    return 'applied_if_used'
def run():
    files=[Path(__file__),HERE/'board_base.py',HERE/'reprice.py',HERE/'history_loss.py',BASE/'v3_per_route.csv.gz',
       BASE/'v3_recomputed.csv',BASE/'component_usage.csv',BASE/'component_map.csv.gz',DUAL,'frozen.json']
    parts={r['id']:r for r in cread(BASE/'component_usage.csv')}
    old={(r['board'],r['scope']):r for r in cread(BASE/'v3_recomputed.csv')}
    sign_test={(r['id'],r['scope']):r for r in cread(DUAL) if r['id']=='V450' and r['scope'] in ('fund','guided')}
    assert len(sign_test)==2
    for (_,sc),r in sign_test.items():
        assert abs(float(r['positive_db'])-float(parts['V450'][sc+'_db']))<1e-10
    eligible={};gates=[];usage=Counter();assessed=set()
    freeze=jread('frozen.json')
    for rec in freeze:
        file=rec['name']
        assert sha(file)==rec['sha256']
        files.append(file)
        for r in cread(file):
            key=r['id'],r['scope'],r['direction']
            guard=gate(r,parts.get(r['id']))
            row=dict(component=r['id'],scope=r['scope'],direction=r['direction'],candidate_db=r['value_db'],
                producer_eligible=r['eligible_for_replacement'],producer_status=r['status'],producer_decision=r['decision'],
                old_db=parts.get(r['id'],{}).get(r['scope']+'_db'),tier=r['tier'],version=r['version'],model=r['model'],
                consumer_gate=guard,evidence_path=r['evidence_path'],source=file)
            if guard=='applied_if_used':
                assert key not in eligible,key
                eligible[key]=row
                evidence=Path(r['evidence_path'])
                files.append(evidence)
                row['evidence_sha256']=sha(evidence)
            gates.append(row)
            if guard not in ('not_used_in_11','unsupported_scope','unsupported_direction','cartesian_signed_evidence_required','wrong_spatial_reference'):
                assessed.add(key)
    routes=defaultdict(list)
    for p in stream(BASE/'component_map.csv.gz'):
        routes[p['board'],int(p['route_id'])].append(p)
    summary=[];rows=[];replacements=[];hist=defaultdict(list);actual=Counter()
    for base in stream(BASE/'v3_per_route.csv.gz'):
        tag=base['board'];i=int(base['route_id']);sc=base['scope']
        ref=float(base['total_db'])
        terms=[];dx=[];old_direction=[];positive=0;negative=0;ntested=0
        for p in routes[tag,i]:
            name=p['id'];part=parts[name]
            original=float(part[sc+'_db']);terms.append(original)
            if p['dz_um']:
                z=int(p['dz_um']);assert z!=0
                sign='positive' if z>0 else 'negative'
            else:sign='symmetric'
            if name=='V450':
                if sign=='positive':positive+=1
                if sign=='negative':negative+=1
                control=sign_test[name,sc]
                old_direction.append(float(control[sign+'_db'])-original)
            key=(name,sc,sign)
            fallback=(name,sc,'symmetric')
            if key in assessed or fallback in assessed:ntested+=1
            if key not in eligible:key=fallback
            if key not in eligible:continue
            x=eligible[key];d=float(x['candidate_db'])-original
            actual[key]+=1;dx.append(d)
            replacements.append(dict(board=tag,route_id=i,scope=sc,component=name,part=p['part'],direction=sign,
                bill_delta_db=d,old_db=original,new_db=x['candidate_db'],evidence_path=x['evidence_path']))
        assert abs(float(base['propagation_db'])+float(base['crossing_db'])+math.fsum(terms)-ref)<1.e-8
        value=ref+math.fsum(dx)
        item=dict(board=tag,scope=sc,route_id=i,route_hash=base['route_hash'],v3_db=ref,v4_engineering_db=value,
          v4_minus_v3_db=math.fsum(dx),tested_terms=ntested,replaced_terms=len(dx),kept_terms=len(terms)-len(dx),
          V450_rising=positive,V450_falling=negative,v3_direction_stress_delta_db=math.fsum(old_direction),
          v3_direction_stress_db=ref+math.fsum(old_direction),baseline_unconverged=base['n_unconverged'],
          baseline_proxy=base['n_proxy'],baseline_unresolved=base['n_unresolved'],
          baseline_candidate=base['n_candidate'],crossing_kept_db=base['crossing_db'],absolute_native=False)
        rows.append(item);hist[tag,sc].append(item)
    assert len(rows)==22528
    for tag in BOARDS:
        for sc in ('fund','guided'):
            src=sorted(hist[tag,sc],key=lambda t:t['route_id']);assert [x['route_id'] for x in src]==list(range(1,1025))
            v=lambda col:np.array([a[col] for a in src])
            x=v('v4_engineering_db');y=v('v3_db');st=v('v3_direction_stress_db')
            assert abs(y.mean()-float(old[tag,sc]['mean_db']))<1.e-10
            summary.append(dict(board=tag,scope=sc,model='v4_guarded_engineering',**scores(x),v3_mean_db=y.mean(),v3_max_db=y.max(),
              mean_change_db=np.mean(x-y),max_change_db=x.max()-y.max(),max_abs_route_change_db=max(abs(x-y)),
              tested_terms=int(v('tested_terms').sum()),kept_terms=int(v('kept_terms').sum()),replaced_terms=int(v('replaced_terms').sum()),
              replacement_routes=int((v('replaced_terms')>0).sum()),
              V450_rises=int(v('V450_rising').sum()),V450_falls=int(v('V450_falling').sum()),
              v3_sign_stress_mean_change_db=np.mean(st-y),v3_sign_stress_max_change_db=st.max()-y.max(),
              v3_sign_stress_max_abs_route_change_db=max(abs(st-y)),
              v3_sign_stress_affected_routes=int((v('V450_falling')>0).sum()),absolute_native=False))
    for r in gates:r['applied_terms']=actual[r['component'],r['scope'],r['direction']] if r['consumer_gate']=='applied_if_used' else 0
    assert sum(r['applied_terms'] for r in gates)==sum(r['replaced_terms'] for r in summary)
    cwrite('candidate_gate.csv',gates)
    cwrite('usage.csv',replacements,['board','route_id','scope','component','part','direction','bill_delta_db','old_db','new_db','evidence_path'])
    cwrite('v4_budget.csv',summary);write_gz('v4_per_route.csv.gz',rows)
    cwrite('sources.csv',manifest([Path(x) for x in files]))
    jwrite('checks.json',dict(boards=11,channels=11264,channel_scopes=len(rows),candidates=len(gates),
       producer_eligible=sum(x['producer_eligible'].lower()=='true' for x in gates),eligible_in_use=len(eligible),
       replaced_terms=len(replacements),gates=Counter(r['consumer_gate'] for r in gates),snapshot=freeze,
       label='v3 plus only eligible same-definition costs; all unverified legacy entries retain original status',
       V450_direction='historical signed sensitivity only, no override without new eligible Cartesian records',
       absolute_native=False))
if __name__=='__main__':run()

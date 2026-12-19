"""One traceable all-board comparison with explicit support for each statistic."""
from board_base import *
from reprice import stream,write_gz
from collections import Counter,defaultdict
import numpy as np
from scipy.stats import spearmanr
from itertools import combinations
B=JOB/'loss_v3b'
C=JOB/'continuous'
S=JOB/'sem_kernel'
KEYS=['board','scope']
def key(rows,keys):
    x={tuple(r[k] for k in keys):r for r in rows}
    assert len(rows)==len(x)
    return x
def matrix(tag):return JOB/('matrix_'+tag)
def take(o,r,cols,prefix=''):
    for v in cols:o[prefix+v]=r[v]
def ratio(x):return 10**(np.asarray(x,dtype=float)/10.)
def read(folder,files):
    files.extend([B/'v3_recomputed.csv',C/'continuous_board.csv',C/'model_deltas.csv',S/'summary.csv',
       S/'sensitivity_by_board.csv',folder/'v4_budget.csv',folder/'checks.json',folder/'v4_per_route.csv.gz'])
    bill=key(cread(B/'v3_recomputed.csv'),KEYS)
    current=key(cread(folder/'v4_budget.csv'),KEYS)
    continuous=key([r for r in cread(C/'continuous_board.csv') if r['level']=='h28w'],KEYS)
    sem={x['board']:x for x in cread(S/'summary.csv') if x['level']=='h28w'}
    comparison={x['board']:x for x in cread(S/'sensitivity_by_board.csv') if x['level']=='h28w'}
    v4={(r['board'],int(r['route_id'])):r for r in stream(folder/'v4_per_route.csv.gz') if r['scope']=='fund'}
    return bill,current,continuous,sem,comparison,v4
def compile_tag(tag,pre,files,stack,receivers,items):
    bill,current,continuous,sem,comparison,v4=pre
    d=matrix(tag);cl=JOB/('class_'+tag)
    specs={'coverage':'coverage.csv','pressure':'pressure.csv','co_statistics':'partial_stats.csv','layer_groups':'contributions.csv',
       'co_sensitivity':'theory_sensitivity.csv','odd_thresholds':'odd_thresholds.csv','local_native':'local_native.csv',
       'hybrid_sites':'hybrid_sites.csv','simultaneous':'simultaneous.csv','parallel_clusters':'parallel_clusters.csv','class_counts':'class_counts.csv'}
    now={}
    for k,v in specs.items():
        p=(cl if k in ('simultaneous','parallel_clusters','class_counts') else d)/v
        files.append(p);rows=cread(p)
        assert all(r['board']==tag for r in rows)
        stack[k].extend(rows);now[k]=rows
    cov,=now['coverage'];assert int(cov['ordered_off_diagonal'])==1047552
    assert int(cov['native_unresolved'])==1047552
    p=HERE/cov['matrix']
    files.extend([p,d/'receivers.csv',cl/'checks.json'])
    assert sha(p)==cov['matrix_sha256'] and sha(BOARDS[tag])==cov['layout_sha256']
    assert int(cov['geometric_near'])+int(cov['geometric_far'])==1047552
    recs=cread(d/'receivers.csv')
    assert len(recs)==1024 and [int(x['receiver']) for x in recs]==list(range(1,1025))
    for x in recs:
        v=v4[tag,int(x['receiver'])]
        assert v['route_hash']==x['route_hash']
        x.update(v4_fund_engineering_db=v['v4_engineering_db'],v4_replacements=v['replaced_terms'])
    receivers[tag]=recs
    press={float(x['odd_fraction']):x for x in now['pressure']};r=press[.01]
    assert all(float(y['step_um'])==.5 for y in press.values())
    a=bill[tag,'fund'];out=dict(board=tag,alias='O0' if tag=='Z1778' else 'V' if tag=='variable_radius' else '',
       routes=1024,lifts=a['lifts'],same_plane_crossings=a['crossings'],mean_length_mm=a['mean_length_mm'])
    for sc in ('fund','guided'):
        item=bill[tag,sc]
        take(out,item,['mean_db','p95_db','p99_db','max_db','worst_route_id','crossing_mean_db','n_routes_unconverged',
                 'n_routes_unresolved','n_routes_proxy'],'v3_'+sc+'_')
        take(out,current[tag,sc],['mean_db','p95_db','p99_db','max_db','worst_route_id','replaced_terms','replacement_routes'],'v4_engineering_'+sc+'_')
        take(out,continuous[tag,sc],['mean_db','p95_db','p99_db','max_db','worst_route_id','mean_minus_v3_db'],'continuous_h28w_'+sc+'_')
    take(out,cov,['geometric_near','crossing_pairs','parallel_co_pairs','parallel_counter_pairs','partial_co_theory','co_receivers',
                 'co_within_1db_sensitivity','hybrid_local_odd_pairs','native_absolute_valid','native_unresolved','stress_missing_pairs'])
    take(out,sem[tag],['source','receiver','pair_max_db','fund_pair_max_db','victim','strongest_at_victim','partial_max_inbound_db',
             'partial_inbound_mean_db','partial_p95_inbound_db','partial_p99_inbound_db','equal_phase_assumption_max_db','unknown_phase_stress_max_db'],'co_sem_h28w_')
    take(out,comparison[tag],['green_peak_db','peak_delta_db','equal_peak_pair','n_exceed_1db'],'co_kernel_')
    for lbl in ('fund','guided'):
        z,=[w for w in now['co_statistics'] if w['kind']==lbl and w['kernel']=='sem']
        take(out,z,['pair_mean_db','pair_p95_db','pair_p99_db','rx_max_db','rx_mean_db','rx_p95_db','rx_p99_db'],'co_sem_'+lbl+'_')
    take(out,r,['source','receiver','pair_max_db','pair_mean_db','pair_p95_db','pair_p99_db','victim','main_source','main_share',
           'inbound_max_db','inbound_mean_db','inbound_p95_db','inbound_p99_db','aligned_magnitude_max_db',
           'inbound_ge_minus70','inbound_ge_minus60','inbound_max_numerical_width_db','inbound_widest_numerical_width_db'],'stress_1pct_')
    for f,k in [(0.,'fund'),(1.,'all_odd')]:
        take(out,press[f],['pair_max_db','inbound_max_db','inbound_mean_db','inbound_p95_db','inbound_p99_db'],'stress_'+k+'_')
    clstat=jread(cl/'checks.json')
    take(out,clstat,['longest_three_parallel_mm','longest_three_co_mm','same_layer_near_non_cross','adjacent_layer_near'])
    for v in now['simultaneous']:out['witness_max_neighbours_'+v['screen_um']+'um']=v['observed_max_neighbours']
    out.update(absolute_xt_status='UNRESOLVED',native_peak_pair_db=None,native_max_cumulative_rx_db=None,
       native_mean_inbound_db=None,native_p95_inbound_db=None,native_p99_inbound_db=None,all_nominal_endpoints_verified=False)
    x=np.array([float(w['v4_fund_engineering_db']) for w in recs])
    y=np.array([float(w['stress_1pct_rx_db']) for w in recs])
    src=np.array([float(w['stress_1pct_main_db']) for w in recs])
    assert abs(x.mean()-float(out['v4_engineering_fund_mean_db']))<1e-8
    assert abs(y.max()-float(out['stress_1pct_inbound_max_db']))<1e-8
    assert abs(db(np.mean(ratio(y)))-float(out['stress_1pct_inbound_mean_db']))<1e-8
    assert abs(src.max()-float(out['stress_1pct_pair_max_db']))<1e-8
    out['route_loss_stress_spearman_descriptive']=float(spearmanr(x,y).statistic)
    items.append(out)
def compare(items,rec):
    out=[];roles=[];pairs=key(items,['board'])
    zero=[t for t in BOARDS if int(pairs[t,]['same_plane_crossings'])==0]
    for a,b in combinations(BOARDS,2):
        x=pairs[a,];y=pairs[b,]
        both=a in zero and b in zero
        data=dict(board_A=a,board_B=b,complete_stress_mask_for_both=both,
              identical_co_support=False,physical_difference_resolved=False)
        for c in ('v4_engineering_fund_mean_db','v4_engineering_fund_max_db','continuous_h28w_fund_mean_db','continuous_h28w_fund_max_db',
            'stress_1pct_pair_max_db','stress_1pct_inbound_max_db','stress_1pct_inbound_mean_db','stress_1pct_inbound_p95_db',
            'stress_1pct_inbound_p99_db','stress_1pct_inbound_ge_minus70','co_sem_h28w_pair_max_db','co_sem_h28w_partial_max_inbound_db'):
            data['B_minus_A_'+c]=float(y[c])-float(x[c])
        with np.load(matrix(a)/f'{a}_directed.npz') as A,np.load(matrix(b)/f'{b}_directed.npz') as B:
            m=A['co_theory_mask'];n=B['co_theory_mask'];joint=m&n
            data['identical_co_support']=bool(np.array_equal(m,n))
            data['co_joint_pairs']=int(joint.sum())
            data['co_only_in_A']=int((m&~n).sum());data['co_only_in_B']=int((n&~m).sum())
            d=A['co_sem_guided_power'][joint];e=B['co_sem_guided_power'][joint]
            data['B_minus_A_co_joint_peak_db']=db(e.max()/d.max()) if len(e) else None
            u=A['stress_1pct_power'];v=B['stress_1pct_power'];ms=np.isfinite(u)&np.isfinite(v)
            data['stress_joint_pairs']=int(ms.sum())
            su=np.nansum(np.where(ms,u,np.nan),axis=0);sv=np.nansum(np.where(ms,v,np.nan),axis=0)
            data['B_minus_A_stress_joint_peak_rx_db']=db(sv.max()/su.max())
            data['B_minus_A_stress_joint_mean_rx_db']=db(sv.mean()/su.mean())
            data['B_minus_A_stress_joint_peak_pair_db']=db(v[ms].max()/u[ms].max())
        p=np.array([float(u['v4_fund_engineering_db']) for u in rec[b]])-np.array([float(u['v4_fund_engineering_db']) for u in rec[a]])
        q=10*np.log10(sv/su)
        for m,name in [(p,'loss'),(q,'stress_joint')]:
            data[name+'_higher']=int((m>1e-7).sum());data[name+'_lower']=int((m<-1e-7).sum())
            data[name+'_equal']=int((abs(m)<=1e-7).sum())
        data.update(loss_lower_stress_higher=int(((p<-1e-7)&(q>1e-7)).sum()),loss_higher_stress_lower=int(((p>1e-7)&(q<-1e-7)).sum()),
             both_lower=int(((p<-1e-7)&(q<-1e-7)).sum()),both_higher=int(((p>1e-7)&(q>1e-7)).sum()))
        if (a,b) in [('Z1778','O2'),('Z1778','O6'),('Z2177','Z1778'),('O2','O6')]:
            for i in range(1024):
                roles.append(dict(reference=a,alternative=b,route_id=i+1,loss_delta_db=p[i],stress_joint_delta_db=q[i],
                    geometry_changed=rec[a][i]['route_hash']!=rec[b][i]['route_hash'],
                    reference_stress_rx_db=db(su[i]),alternative_stress_rx_db=db(sv[i]),physical_delta_valid=False))
        out.append(data)
    fronts=[]
    for x in items:
        t=x['board']
        if t not in zero:continue
        for criterion in ('inbound_max_db','inbound_mean_db','inbound_p99_db','inbound_p95_db'):
            fields=['v4_engineering_fund_mean_db','stress_1pct_'+criterion]
            v=np.array([float(x[k]) for k in fields])
            dominated=[]
            for z in zero:
                w=np.array([float(pairs[z,][k]) for k in fields])
                if np.all(w<=v+1.e-10) and np.any(w<v-1.e-10):dominated.append(z)
            fronts.append(dict(board=t,loss_db=v[0],criterion=criterion,stress_db=v[1],nondominated=not dominated,
                dominated_by=dominated,scope='only 9 crossing-free layouts and fixed 1% stress, nominal costs',physical_rank_proven=False))
    cwrite('BOARD_DELTAS.csv',out);cwrite('TRADEOFF.csv',fronts);write_gz('pairwise_receivers.csv.gz',roles)
def priority(files):
    f=JOB/'targets/directed_14.csv';incident=JOB/'states28/incident.csv';e=S/'events.csv';k=JOB/'counter_sem/wrong_terminal.csv'
    files.extend([f,incident,e,k])
    info=key([r for r in cread(incident) if r['level']=='h28w' and r['priority_pair']=='True'],['board','source','receiver'])
    known=key([r for r in cread(e) if r['level']=='h28w' and r['priority_pair']=='True'],['board','source','receiver'])
    opposing=key([r for r in cread(k) if r['level']=='h28w'],['board','source','other'])
    out=[]
    for x in cread(f):
        t,i,j=x['board'],x['source'],x['receiver'];ix=int(i)-1;jx=int(j)-1
        assert x['source_hash'] and x['receiver_hash']
        row={k:x[k] for k in ('board','source','receiver','sense','angle_deg','length_mm','gap_um','dx_um','dy_um',
             'nearest_anywhere_um','source_kind','receiver_kind','source_s0_mm','receiver_s_at_source0_mm','source_hash','receiver_hash')}
        r=info[t,i,j];a=known.get((t,i,j),{});b=opposing.get((t,i,j),{})
        with np.load(matrix(t)/f'{t}_directed.npz') as z:
            assert z['near_100um'][ix,jx]
            row.update(stress_fund_db=db(z['stress_fund_upper_power'][ix,jx]),stress_1pct_db=db(z['stress_1pct_power'][ix,jx]),
                stress_allodd_db=db(z['stress_odd_upper_power'][ix,jx]),stress_class=z['class_names'][z['nearest_witness_class'][ix,jx]],
                old_native_F_local_only_db=db(z['local_native_F_output_power'][ix,jx]),
                old_native_F_local_floor_db=db(z['local_native_F_floor_power'][ix,jx]),
                matched_hybrid_odd_site_db=db(z['hybrid_odd_peak_site_power'][ix,jx]))
        row.update(odd_incident_fraction=float(r['odd_fraction']),odd_phase_rad=r['x_minus_y_phase_rad'],
            co_section_fund_db=a.get('pure_0_section_db'),co_section_strong_odd_db=a.get('pure_odd_axis_section_db'),
            co_mixed_local_db=a.get('local_db'),co_partial_sem_db=a.get('rx_guided_db'),co_partial_green_db=a.get('old_rx_db'),
            counter_model_IN_to_IN_only_db=b.get('back_to_input_guided_db'),native_absolute_db=None,
            native_absolute_valid=False,can_use_forward_local_section_for_intended_output=x['sense']=='co')
        out.append(row)
    assert len(out)==14 and len(info)==14 and len(known)==7 and len(opposing)==2
    cwrite('PRIORITY_14.csv',out)
def run(overlay):
    files=[Path(__file__),HERE/'board_base.py',HERE/'reprice.py',HERE/'board_matrix.py']
    pre=read(JOB/overlay,files);stack=defaultdict(list);items=[];rx={}
    for tag in BOARDS:
        compile_tag(tag,pre,files,stack,rx,items)
        print(tag,'matrix, support and distributions verified',flush=True)
    cwrite('BOARD_COMPARISON.csv',items)
    for k,v in stack.items():
        if k=='coverage':cwrite('CROSSTALK_COVERAGE.csv',v)
        else:cwrite(k.upper()+'.csv',v)
    write_gz('RECEIVERS.csv.gz',[r for rows in rx.values() for r in rows])
    compare(items,rx);priority(files)
    cwrite('sources.csv',manifest(files))
    cov=stack['coverage']
    total=lambda col:sum(int(r[col]) for r in cov)
    assert total('native_absolute_valid')==0 and total('partial_co_theory')==2264 and total('ordered_off_diagonal')==11523072
    assert total('stress_only_pairs')+total('stress_missing_pairs')==total('ordered_off_diagonal')
    jwrite('checks.json',dict(boards=len(items),nominal_channels=11264,all_directed=total('ordered_off_diagonal'),
       geometrically_near=total('geometric_near'),co_theory=total('partial_co_theory'),
       co_1db_sensitivity=total('co_within_1db_sensitivity'),hybrid=total('hybrid_local_odd_pairs'),
       stress_only=total('stress_only_pairs'),stress_excluded=total('stress_missing_pairs'),native_absolute_valid=0,
       native_unresolved=total('native_unresolved'),accepted_loss_replacements=jread(JOB/overlay/'checks.json')['replaced_terms'],
       loss_snapshot=overlay,matrix_count=len(cov),reference='one-based row source to column receiver, X is linear power, missing is NaN',
       labels='co SEM directed straight contribution only; stress metric at 1% high mode fraction and clamped 100um tail'))
if __name__=='__main__':run(sys.argv[1])

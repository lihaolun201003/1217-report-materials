"""Reconstruct isolated continuous-path losses from raw historical coherent powers."""
from board_base import *
from reprice import stream,write_gz
from collections import defaultdict
import numpy as np
HIST=V/'06_physical_mechanism/coherent'
BILL=JOB/'loss_v3b/v3_per_route.csv.gz'
REF=MILP/'continuous_per_route.csv.gz'
SCOPES=('fund','guided')
LEVELS=('h28w','h24w','s28w','s24w')
def scores(x):
    return dict(mean_db=np.mean(x),median_db=np.median(x),p95_db=np.quantile(x,.95),p99_db=np.quantile(x,.99),
        max_db=x.max(),worst_route_id=int(np.argmax(x))+1,mean_linear_through=np.mean(10**(-x/10)))
def run():
    inputs=[Path(__file__),HERE/'reprice.py',HERE/'board_base.py',BILL,REF]
    lookup={};errors=[];source={}
    for r in stream(REF):
        tag='Z1778' if r['board']=='O0' else r['board']
        if tag not in BOARDS or r['model'] not in LEVELS:continue
        k=tag,r['scope'],int(r['route_id']),r['model']
        assert k not in lookup
        lookup[k]=(r['route_hash'],float(r['model_db']))
    bills=defaultdict(dict)
    for r in stream(BILL):
        key=r['board'],r['scope']
        bills[key][int(r['route_id'])]=r
    assert len(bills)==22 and all(len(v)==1024 for v in bills.values())
    summary=[];delta=[];checks=[];full={};archive={};index={};imp=[]
    hierr=0.;checked=0;referr=0.
    for lvl in LEVELS:
        prior=None
        for tag in BOARDS:
            src=tag if tag in ('G4','variable_radius','Z1778','Z2177','Z2188','Z8204') else 'LIB'
            raw=HIST/f'{lvl}_{src}.csv.gz'
            inputs.append(raw)
            if src!=prior:
                records={}
                for r in stream(raw):
                    assert r['level']==lvl and r['kind']=='complete_route' and r['tag']==src
                    key=int(r['id']),r['route_hash']
                    if key in records:
                        assert records[key]['seq_key']==r['seq_key']
                    records[key]=r
                prior=src
            for scope in SCOPES:
                key=tag,scope
                x=[];v=[];cross=[];odd=[];win=[]
                for i in range(1,1025):
                    bill=bills[key][i]
                    r=records[i,bill['v3_route_hash']]
                    path_length=float(r['length_mm'])
                    assert abs(path_length-float(bill['length_mm']))<1e-6
                    assert abs(path_length*1000.-float(r['length_um']))<1e-3
                    assert 0<float(r['fund'])<=float(r['guided'])+1e-9<=float(r['window'])+1e-8<=1.000001
                    assert abs(float(r['guided'])-float(r['fund'])-float(r['end_x'])-float(r['end_y']))<1e-8
                    loss=-db(float(r[scope])/float(r['ref_'+scope]))
                    hierr=max(hierr,abs(loss-float(r[scope+'_db'])))
                    value=loss+.005*path_length
                    c=float(bill['crossing_db']);sumval=value+c
                    k=tag,scope,i,lvl
                    if k in lookup:
                        h,ref=lookup[k]
                        assert h==bill['v3_route_hash']
                        checked+=1
                        referr=max(referr,abs(value-ref))
                    x.append(value);v.append(float(bill['total_db']));cross.append(c)
                    odd.append((float(r['end_x'])+float(r['end_y']))/float(r['guided']))
                    win.append(1.-float(r['guided'])/float(r['window']))
                    item=archive.setdefault((tag,scope,i),dict(board=tag,scope=scope,route_id=i,
                      route_hash=bill['route_hash'],v3_route_hash=bill['v3_route_hash'],length_mm=path_length,
                      sequence=r['seq_key'],v3_additive_db=v[-1],crossing_surcharge_db=c))
                    assert item['sequence']==r['seq_key']
                    item.update({lvl+'_isolated_db':value,lvl+'_with_surcharge_db':sumval,
                        lvl+'_odd_guided_fraction':odd[-1],lvl+'_nonguided_window_fraction':win[-1],lvl+'_source_identity':r['identity']})
                x=np.array(x);v=np.array(v);cross=np.array(cross);odd=np.array(odd)
                X=x+cross;E=X-v
                full[tag,scope,lvl]=X
                summary.append(dict(board=tag,scope=scope,level=lvl,reference=src,n=1024,
                    regime='archived_scalar_continuous_plus_fixed_crossing_cost',**scores(X),
                    isolated_mean_db=x.mean(),isolated_max_db=x.max(),isolated_worst_id=int(np.argmax(x))+1,
                    crossing_mean_db=cross.mean(),v3_mean_db=v.mean(),mean_minus_v3_db=E.mean(),
                    mae_minus_v3_db=np.mean(abs(E)),p95_abs_minus_v3_db=np.quantile(abs(E),.95),
                    max_abs_minus_v3_db=np.max(abs(E)),min_minus_v3_db=E.min(),max_minus_v3_db=E.max(),
                    p50_odd_share=np.median(odd),p95_odd_share=np.quantile(odd,.95),max_odd_share=odd.max(),
                    largest_odd_id=int(np.argmax(odd))+1,absolute_native=False))
                cost=full[tag,scope,lvl];base=full.get(('Z1778',scope,lvl))
        print(lvl,'reduced',len(archive),'rows, archive error',hierr,'prior',referr,flush=True)
    assert hierr<1e-8 and referr<1e-8 and checked==5*1024*2*4,(hierr,referr,checked)
    for tag in BOARDS:
        for scope in SCOPES:
            for lvl in (*LEVELS,'v3'):
                if lvl=='v3':
                    X,Z=[np.array([float(bills[k,scope][i]['total_db']) for i in range(1,1025)]) for k in (tag,'Z1778')]
                else:X,Z=full[tag,scope,lvl],full['Z1778',scope,lvl]
                d=X-Z
                delta.append(dict(board=tag,scope=scope,model=lvl,reference='Z1778_equals_O0',mean_delta_db=d.mean(),
                   max_delta_of_peaks_db=X.max()-Z.max(),p95_delta_db=np.quantile(X,.95)-np.quantile(Z,.95),
                   p99_delta_db=np.quantile(X,.99)-np.quantile(Z,.99),routes_better=int(np.sum(d<-1.e-9)),
                   routes_worse=int(np.sum(d>1.e-9)),routes_equal=int(np.sum(abs(d)<=1.e-9)),
                   largest_penalty_db=d.max(),largest_penalty_route=int(np.argmax(d))+1,
                   largest_gain_db=-d.min(),largest_gain_route=int(np.argmin(d))+1))
            for a,b,label in [('h28w','h24w','basis_refinement_sqrt'),('s28w','s24w','basis_refinement_paraxial'),
                             ('h28w','s28w','longitudinal_law')]:
                x=full[tag,scope,a];y=full[tag,scope,b];d=x-y
                local=np.abs(d)
                checks.append(dict(board=tag,scope=scope,test=label,level_a=a,level_b=b,
                  mean_a_minus_b_db=d.mean(),peak_a_minus_b_db=x.max()-y.max(),mae_db=local.mean(),p95_abs_db=np.quantile(local,.95),
                  max_abs_db=local.max(),max_abs_route=int(np.argmax(local))+1,n_gt_001db=int((local>.01).sum()),
                  n_gt_002db=int((local>.02).sum()),absolute_convergence_established=False))
    assert len(archive)==len(BOARDS)*2048
    write_gz('continuous_routes.csv.gz',list(archive.values()))
    cwrite('continuous_board.csv',summary);cwrite('model_deltas.csv',delta);cwrite('model_sensitivity.csv',checks)
    cwrite('sources.csv',manifest(inputs))
    jwrite('checks.json',dict(routes=11264,scopes=2,levels=list(LEVELS),source_rows=11264*2*4,
          matched_to_opt_compare=checked,max_recomputed_raw_error_db=hierr,max_matched_difference_db=referr,
          full_native=False,crossing='frozen additive crossing charges only, isolated continuous guide omits all neighbours',
          grade='scalar sensitivity to propagation history, not an independent native validation'))
if __name__=='__main__':run()

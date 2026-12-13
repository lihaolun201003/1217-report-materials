"""Compare independent continuous material sensitivities without refitting."""
from common import *
import argparse,gzip
from wave_stress import CASES,SCALES,LEVELS,W
from ledger import compressed
from postbeam import ME
from engineer import selected
from collections import defaultdict
SC=['fund','guided']
def bank(level):
    with gzip.open(ME/'coherent'/(level+'_LIB.csv.gz'),'rt') as f:r=list(csv.DictReader(f))
    assert len(r)==9427 and [int(v['index']) for v in r]==list(range(9427))
    return r
def base_values(entries):
    v=np.array([[float(q[s+'_db'])+.005*float(q['length_mm']) for q in entries] for s in SC])
    assert v.shape==(2,9427) and np.isfinite(v).all() and np.min(v)>0
    return v

def case_values(level,case,entries):
    filename=level+'_'+case
    p=W/(filename+'.csv.gz')
    rec,=[r for r in cread(W/'results.csv') if r['case']==case and r['level']==level]
    assert sha(p)==rec['sha256']
    data=[]
    scale=SCALES.get(case,1.)
    with gzip.open(p,'rt',encoding='utf-8-sig') as f:
        for i,r in enumerate(csv.DictReader(f)):
            e=entries[i]
            assert r['route_hash']==e['route_hash'] and r['seq_key']==e['seq_key'] and int(r['index'])==i
            assert abs(float(r['length_mm'])-scale*float(e['length_mm']))<1.e-7 and e['id']==r['route_id']
            assert float(r['ref_fund'])>.997 and float(r['maximum_step_gain'])<1.e-7
            data.append([float(r[s+'_total_db']) for s in SC])
    v=np.array(data).T
    assert v.shape==(2,9427) and np.isfinite(v).all() and np.min(v)>0
    return v

def summary(tags,strict=False):
    if any(t!='Z1778' for t in tags):
        from board import require_accepted
        require_accepted()
    rows=cread(W/'results.csv')
    done={(r['level'],r['case']) for r in rows}
    cases=[u for u in CASES if all((l,u) in done for l in LEVELS)]
    if strict:assert cases==CASES
    pool,boards=selected(tags);index={};ids={}
    base={l:bank(l) for l in LEVELS}
    ref=base[LEVELS[-1]]
    for l in LEVELS:
        assert [(k['route_hash'],k['seq_key']) for k in base[l]]==[(k['route_hash'],k['seq_key']) for k in ref]
    hashes={r['route_hash']:i for i,r in enumerate(ref)}
    assert set(hashes)==pool.keys() and len(hashes)==9427
    for t in tags:
        index[t]=np.array([hashes[r['route_hash']] for r in boards[t]])
        ids[t]=np.array([int(ref[i]['id']) for i in index[t]])
        assert np.array_equal(ids[t],np.arange(1,1025))
    index['all_entries']=np.arange(9427)
    ids['all_entries']=np.array([int(r['id']) for r in ref])
    base_y={l:base_values(base[l]) for l in LEVELS}
    out=[];stats=[];checks=[];guide=[]
    for name in ['nominal',*cases]:
        y=base_y if name=='nominal' else {l:case_values(l,name,ref) for l in LEVELS}
        if name!='nominal':
            for l in LEVELS:
                info=jread(W/(l+'_'+name+'_control.json'))
                sym=cread(W/(l+'_'+name+'_symmetry.csv'))
                assert len(sym)==7
                guide.append(dict(scenario=name,level=l,**info['guide'],straight230_fund_db=info['straight230']['fund_db'],
                         max_full_matrix_error=max(float(r['action_L2']) for r in sym),
                         worst_composition=max(float(r['composition_L2']) for r in sym)))
        for t,ix in index.items():
            for j,s in enumerate(SC):
                gen=lambda x:x[LEVELS[-1]][j,ix]
                nominal=gen(base_y);v=gen(y);delta=v-nominal
                d24=y[LEVELS[0]][j,ix]-base_y[LEVELS[0]][j,ix]
                err=v-y[LEVELS[0]][j,ix]
                h=int(np.argmax(v));r=int(np.argmax(abs(delta)))
                checks.append(dict(board=t,scope=s,scenario=name,n=len(v),h28_minus_h24_mean_db=mean(err),
                         discrepancy_mae_db=mean(abs(err)),discrepancy_max_abs_db=max(abs(err)),
                         response_change_mae_db=mean(abs(delta-d24)),response_change_max_abs_db=max(abs(delta-d24)),
                         n_abs_over_005=int(np.count_nonzero(abs(err)>.005))))
                if t=='all_entries':continue
                refZ=y[LEVELS[-1]][j,index['Z1778']]
                p=lambda a:np.quantile(a,.95)
                stats.append(dict(board=t,scope=s,scenario=name,n=len(v),level=LEVELS[-1],
                    mean_db=v.mean(),p95_db=p(v),max_db=max(v),worst_route=int(ids[t][h]),mean_shift_db=mean(delta),
                    p95_shift_db=p(v)-p(nominal),max_shift_db=max(v)-max(nominal),max_route_change_db=delta[r],
                    largest_change_route=int(ids[t][r]) if abs(delta[r])>0 else None,mean_abs_change_db=mean(abs(delta)),p95_abs_change_db=p(abs(delta)),
                    improvement_mean_vs_Z1778_db=mean(refZ)-mean(v),improvement_p95_vs_Z1778_db=p(refZ)-p(v),
                    improvement_worst_vs_Z1778_db=max(refZ)-max(v)))
                for u in sorted(({int(jj) for jj in np.argsort(-abs(delta))[:5] if delta[jj]!=0.})|{h}):
                    i=ix[u]
                    out.append(dict(board=t,scope=s,scenario=name,route_id=int(ids[t][u]),route_hash=ref[i]['route_hash'],
                        nominal=nominal[u],changed=v[u],shift=delta[u],change_h24=d24[u],index=i,worst=(h==u)))
    for k,r in [('scenario_summary',stats),('resolution',checks),('tails',out),('guide',guide)]:
        if r:cwrite(W/(k+'.csv'),r)
    for r in stats:
        if r['board']=='Z1778' and r['scope']=='fund':
            print(r['scenario'],np.round([r[k] for k in ('mean_db','p95_db','max_db','mean_shift_db','max_route_change_db')],6),r['largest_change_route'])
    return stats
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='*',default=['Z1778'])
    p.add_argument('--final',action='store_true')
    a=p.parse_args();assert a.tags[0]=='Z1778'
    summary(a.tags,a.final)


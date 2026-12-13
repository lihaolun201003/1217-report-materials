"""R4 budget and matched scenario evidence drawn from previously frozen tables."""
from board import *
from robust_reduce import Checker,input_values
from ledger import compressed
M=ROOT/'11_loss_aware_milp'
D=M/'robust32'
H=D/'R4'
def materialize():
    require_accepted()
    b=Checker()
    d,fields,j,ref,allcosts=input_values(b)
    r3=[b.by[i][k] for i,k in enumerate(jread(M/'R3/solution.json')['selected_indices'])]
    by={'O0':ref,'R3':r3,'R4':j}
    unrounded={};sel={}
    library=list(read_recipes(['LIB']))
    for t,pick in by.items():
        seq=[library[x] for x in pick]
        assert [r['route_id'] for r in seq]==list(range(1,1025))
        sel[t]=seq
        assert all(b.data[x]['route_hash']==r['route_hash'] for r,x in zip(seq,pick))
    out=[];stats0=[]
    for s in api.SCOPES:
        for t,seq in sel.items():
            rows=[dict(budget(r,s),board=t) for r in seq]
            for r,x in zip(rows,by[t]):
                assert r['unknown_terms']==0 and float(b.data[x][s+'_db'])==r['total_db']
            if t=='R4':
                out.extend(rows)
                for r,x in zip(rows,j):r.update(index=x,variant=int(b.data[x]['variant']))
            stat=stats(rows)
            assert stat['lifts']==1778 and all(int(b.data[x]['guarded_blocks'])==0 for x in by[t])
            stats0.append(stat)
            unrounded[t,s]=np.array([r['total_db'] for r in rows])
    cwrite(H/'per_route_loss.csv',out);cwrite(D/'comparison.csv',stats0)
    pressure=[]
    for s in api.SCOPES:
        for t,u in [('R4','O0'),('R4','R3'),('R3','O0')]:
            delta=unrounded[t,s]-unrounded[u,s]
            st=shared_cost_difference(expression(sel[t]),expression(sel[u]),s)
            assert abs(delta.sum()-st['difference_sum_db'])<1.e-9
            pressure.append(dict(left=t,right=u,scope=s,mean_change_db=delta.mean(),
                different_hashes=sum(i!=j for i,j in zip(by[t],by[u])),
                better=int(sum(delta< -1.e-9)),worse=int(sum(delta>1.e-9)),
                lo_mean_change_db=st['shared_lo_sum_db']/1024,hi_mean_change_db=st['shared_hi_sum_db']/1024))
    cwrite(D/'shared.csv',pressure)
    print(pressure[:3],flush=True)
    scenarios=[];all0=[]
    matrices={t:np.array([allcosts[x] for x in by[t]]) for t in sel}
    for n,key in enumerate(fields):
        z=dict(idx=n,scenario=key,type='nominal' if n==0 else 'history' if n<8 else 'continuous' if n<22 else 'local')
        ref=matrices['O0'][:,n]
        for t in by:
            values=matrices[t][:,n]
            better=int(np.count_nonzero(values<ref));worse=int(np.count_nonzero(values>ref))
            metrics=dict(mean_db=values.mean()/1.e9,p95_db=np.quantile(values,.95)/1.e9,max_db=values.max()/1.e9,
                   worst_net=int(np.argmax(values))+1,mean_gain_db=(ref-values).mean()/1.e9,
                   peak_gain_db=(ref.max()-values.max())/1.e9,better=better,worse=worse,
                   ties=1024-better-worse,max_individual_penalty_db=(values-ref).max()/1.e9)
            assert metrics['peak_gain_db']>=0
            if t!='O0':assert metrics['mean_gain_db']>0
            z.update({t+'_'+k:v for k,v in metrics.items()})
        scenarios.append(z)
        for idx,vals in enumerate(zip(*(v[:,n] for v in matrices.values()))):
            all0.append([key,idx+1,*(int(x) for x in vals)])
    cwrite(D/'scenarios.csv',scenarios)
    compressed(D/'scenario_routes.csv.gz',['scenario','route_id','O0_ndb','R3_ndb','R4_ndb'],all0)
    for t in ['R3','R4']:
        gain=lambda r:r[t+'_mean_gain_db']
        worst=min(scenarios,key=gain);best=max(scenarios,key=gain)
        print(t,worst['scenario'],gain(worst),best['scenario'],gain(best),sum(r[t+'_peak_gain_db']>0 for r in scenarios))
    change=matrices['R4']-matrices['O0']
    assert np.max(change.sum(axis=0))==jread(H/'solution.json')['max_delta_ndb']
    details=[]
    for i,x in enumerate(j):
        u=int(np.argmax(change[i]));w=int(np.argmin(change[i]))
        details.append(dict(route_id=i+1,index=x,baseline_index=by['O0'][i],route_hash=b.data[x]['route_hash'],
             changed=x!=by['O0'][i],no_worse_profiles=int(sum(change[i]<=0)),better_profiles=int(sum(change[i]<0)),
             worst_profile=fields[u],worst_change_db=change[i,u]/1.e9,best_profile=fields[w],
             best_change_db=change[i,w]/1.e9,v3_change_db=change[i,0]/1.e9))
    cwrite(H/'route_risk.csv',details)
    print('worst penalty',max(details,key=lambda t:t['worst_change_db']))
if __name__=='__main__':materialize()


"""Cross-check a prespecified subset among previously reported U-grid passes.
This deliberately includes both prior cross-method agreements and disagreements.
The selection is frozen by historical ID. It is not an unbiased population estimate.
"""
from bpm_plan import *
CHECKS=[('5ff31f46ea1068fe8d97','Z2177',928),
        ('d3694afeb0e3829c3567','Z2177',476),
        ('cf3915f410ad4a4bdd97','Z2177',675),
        ('4ce657e8e71b57277b6e','Z2177',786),
        ('1913629e9e5bb68f7d1e','Z1778',118),
        ('94c07193a455bed30018','Z1778',974)]
TIERS=['C','M','F','U','R','wide','pml5','pml75','ftbc','ports','lead50','shift']
def prepare():
    meta=jread(G/'centerlines.json')
    ix=cread(P/'dispatcher_costs.csv')
    have={r['id'] for r in ix}
    previous={(q['id'],q['scope']):q for q in cread(V/'numerical_convergence.csv')}
    archive={(q['id'],q['tier']):q for q in cread(NR/'beam_pairs.csv')+cread(NR/'supplement/monitor_pairs.csv')}
    other={r['design_sha256']:r['id'] for root in (P,B) for f in root.glob('*_index.csv') if f.name!='66_cross_checks_index.csv'
        for r in cread(f) if 'design_sha256' in r and r.get('category') not in ('threads','ruler') and r.get('is_reference')!='True'}
    occurrence={(r['id'],r['board'],int(r['route_id'])) for r in cread(G/'occurrences.csv')}
    jobs=[];plan=[]
    for order,(h,board,rid) in enumerate(CHECKS):
        prior=previous[h,'fund']
        assert (h,board,rid) in occurrence and prior['priority']=='True' and prior['status']=='converged_tested_grids'
        assert prior['adopted_tier']=='U'
        seq=meta[h]['sequence'];L=meta[h]['stats']['length_mm']
        agreement=abs(float(prior['value_db'])-float(prior['scalar_F_db']))<=.005
        assert agreement==(order%2==1)
        for i,t in enumerate(TIERS):
            a=frame(h,seq,t);length=a['settings']['length_um']
            options=[r for r in ix if r['category']=='ruler' and r['tier']==t and float(r['z_length_um'])+1e-8>=length]
            ruler=min(options,key=lambda r:float(r['z_length_um']))
            ref=ruler['id'];assert ref in have
            old=archive.get((h,t))
            assert bool(old)==(t in 'CMFU')
            deck=digest(a['design'])
            assert deck not in other,(h,t,other.get(deck))
            if old:
                f=S/old['path']/'design.ind'
                assert f.is_file() and sha(f)==deck
            pri=[43.71,43.72,47.52,47.53,58.72,58.73][order]+.001*i
            d=dict(archived_reference=bool(old),scope='registered_U_retest',route=rid,board_source=board,
               archived_monitor_sha256=old['monitor_sha256'] if old else None,
               selection='three previous agreements and three disagreements',
               archived_FFT_F_agreement=agreement)
            job=normal_case(P,'device',h,t,seq,pri,refid=ref,details=d,raw=a)
            other[deck]=job['id'];jobs.append(job)
            plan.append(dict(id=job['id'],structure=h,board=board,route=rid,T=t,length_mm=L,original_CMFU=t in 'CMFU',
              agreement_with_independent_F_at_registration=agreement,source_2020=old['path'] if old else None,
              reference=ref,original_sha256=d['archived_monitor_sha256'],design_sha256=deck))
    assert len(jobs)==72
    cwrite(P/'strict_retests.csv',plan)
    archive_panel(P,'66_cross_checks',jobs)
    f=P/'66_cross_checks.pending.jsonl'
    if f.exists() and '--activate' in sys.argv:f.replace(P/'66_cross_checks.queue.jsonl')
if __name__=='__main__':prepare()

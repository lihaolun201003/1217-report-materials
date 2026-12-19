"""Worst-receiver and chart comparison for scalar cutoff flux using two independent levels of conservatism."""
from board_base import *
from shell_rank import stats,measure
from history_xt import table
from collections import defaultdict
from itertools import combinations
import numpy as np
from numpy.linalg import norm
def submit(name,cohort,tags=('O2',),k='C'):
    dep=[f'board_{cohort}','board_flux_cap_24','board_flux_cap_6','board_curve_review_03','board_local_axes']
    return feed(name,[(name,'flux_shell_results.py',[cohort,','.join(tags),k],
      ['checks.json','cases.csv','summary.csv','receivers.csv','peaks.csv','contrasts.csv','catalog_items.json','sources.csv'],
      dict(lane='post',ram=386,priority=8.95,deps=dep))])
def identity(r):return r['board'],int(r['source']),int(r['receiver'])
def main(cohort,tags,k):
    base=JOB/cohort;ref=JOB/'curve_review_03'
    files=[Path(__file__),HERE/'board_base.py',HERE/'face_flux_cap.py',HERE/'face_bound.py',HERE/'shell_rank.py',
        HERE/'modal_phase_v2.py',JOB/'local_axes/axes.csv',*(base/f for f in ['checks.json','phase_ports.csv','board.csv','task.json']),
        *(ref/f for f in ['summary.csv','checks.json','task.json'])]
    chosen={identity(r)for r in cread(JOB/'local_axes/axes.csv')}
    prior={(r['board'],r['chart'],r['case']):r for r in cread(base/'board.csv')}
    phase={(r['board'],r['chart'],int(r['receiver'])):r for r in cread(base/'phase_ports.csv')}
    levels=('unit','quadrature')
    budgets={}
    for h in (6,24):
        p=JOB/f'flux_cap_{h}';files.extend(p/f for f in ['pairs.csv','checks.json','proof.csv','task.json'])
        for r in cread(p/'pairs.csv'):
            if float(r['cap_um'])!=180.:continue
            for mode in levels:
                pair=[float(r[name+'_allowance' if mode=='quadrature' else 'continuous_'+name])for name in ('source','receiver')]
                budgets[identity(r),h,mode]=pair
    cases=[];group=defaultdict(list);rows=[];peaks=[];cohorts=defaultdict(list)
    def evaluate(kind,id0,mesh,a,b):
        t,i,j=id0;ampl=abs(10.**(.05*a)-10.**(.05*b))
        for label in levels:
            fine=sum(budgets[id0,6,label]);coarse=sum(budgets[id0,24,label])
            ratio=ampl/fine;both=ampl/max(fine,coarse)
            r=dict(board=t,source=i,receiver=j,scope=kind,mesh=mesh,level=28,allowance=label,cap_um=180.,
              priority_plus_two=id0 in chosen,source_db=a,receiver_db=b,role_delta_db=a-b,minimum_amplitude_discrepancy=ampl,
              minimum_discrepancy_db=db(ampl**2),fine_flux_db=db(fine**2),coarse_flux_db=db(coarse**2),
              margin_db=db(ratio**2),margin_across_both_db=db(both**2),role_gt_1db=abs(a-b)>1.,
              exceeds_fine=ratio>1.,exceeds_both=both>1.,exceeds_both_by_10db=both>np.sqrt(10.),absolute_valid=False)
            cases.append(r)
            for x in (t,'ALL'):group[kind,x,label].append(r)
    refs={(identity(r),r['core']):r for r in cread(ref/'summary.csv')}
    for (id0,chart),r in refs.items():
        if chart=='source':evaluate('direct32',id0,r['quadrature'],float(r['evolving_db']),float(refs[id0,'receiver']['evolving_db']))
    for tag in tags:
        src=JOB/f'nodes_{tag}_{k}_28';files.extend(src/f for f in ['powers.npz','summary.csv','task.json'])
        q=table(src/'powers.npz');a=q['source'];d=q['receiver'];S=q['source_all'];R=q['receiver_all']
        edges=[(tag,i,j)for i,j in zip(a,d)]
        for z,u,v in zip(edges,S,R):evaluate('node',z,k,db(norm(u)**2),db(norm(v)**2))
        for idx,chart in enumerate(('source','receiver')):
            for bound in levels:
                for h in (6,24):
                    offset=np.array([budgets[z,h,bound][idx]for z in edges])
                    Y=q[chart+'_all'];states=defaultdict(list)
                    params=dict(board=tag,chart=chart,mesh=k,level=28,allowance=bound,cap_um=180.,panel_max_um=h)
                    for j in np.unique(d):
                        ii=np.flatnonzero(d==j);w=Y[ii];b=offset[ii]
                        c=norm(w,axis=1);p=sum(c**2);gain=sum(b)
                        pp=phase[tag,chart,int(j)]
                        assert abs(p-float(pp['incoherent_power']))<1.e-8*p
                        common=dict(**params,receiver=j,n=len(ii),leading_source=a[ii[np.argmax(c)]])
                        def add(key,zz,lo,hi):
                            v=dict(**common,aggregation=key,**measure(zz,lo,hi))
                            states[key].append(v);rows.append(v)
                        add('incoherent',p,sum(np.maximum(0.,c-b)**2),sum((c+b)**2))
                        x=abs(w[:,0])
                        add('incoherent_port0',sum(x*x),sum(np.maximum(0.,x-b)**2),sum((x+b)**2))
                        y=norm(w.sum(axis=0));add('phase_zero',y*y,max(0.,y-gain)**2,(y+gain)**2)
                        g=np.sqrt(float(pp['coherent_feasible_power']));u=np.sqrt(float(pp['coherent_majorant_power']))
                        add('phase_optimized',g*g,max(0.,g-gain)**2,(u+gain)**2)
                    for agg,rr in states.items():
                        top=stats(rr,'receiver',dict(**params,aggregation=agg))
                        if agg=='incoherent':
                            assert int(top['winner'])==int(prior[tag,chart,'all']['victim'])
                            assert abs(top['peak_db']-float(prior[tag,chart,'all']['rx_peak_db']))<1.e-7
                        peaks.append(top);cohorts[chart,bound,h,agg].append(top)
    summary=[]
    for (scope,tag,label),rr in group.items():
        off=[r for r in rr if r['role_gt_1db']];unresolved=[r for r in off if not r['exceeds_fine']]
        top=max(rr,key=lambda r:abs(r['role_delta_db']))
        r=dict(scope=scope,board=tag,allowance=label,directions=len(rr),role_gt_1db=len(off),above_fine=sum(v['exceeds_fine']for v in off),
           above_both=sum(v['exceeds_both']for v in off),above_both_by_10db=sum(v['exceeds_both_by_10db']for v in off),
           median_allowance_db=np.median([v['fine_flux_db']for v in rr]),largest_allowance_db=max(v['fine_flux_db']for v in rr),
           greatest_role_board=top['board'],greatest_role_source=top['source'],greatest_role_receiver=top['receiver'],
           greatest_role_gap_db=abs(top['role_delta_db']),greatest_role_margin_db=top['margin_db'],unresolved=len(unresolved),absolute_valid=False)
        summary.append(r)
        if tag=='ALL':print(r,flush=True)
    comparisons=[]
    for (chart,bound,h,agg),rr in cohorts.items():
        for p,r in combinations(rr,2):
            l=db(r['lower_peak_power']/p['upper_peak_power'])
            u=db(r['upper_peak_power']/p['lower_peak_power'])if p['lower_peak_power']else None
            comparisons.append(dict(first=p['board'],second=r['board'],chart=chart,allowance=bound,panel_max_um=h,aggregation=agg,
                second_minus_first_db=r['peak_db']-p['peak_db'],lower_delta_db=l,upper_delta_db=u,
                ordering_fixed=bool((l is not None and l>0.)or (u is not None and u<0.)),absolute_valid=False))
    if not comparisons:comparisons.append(dict(status='Single board only.'))
    cwrite('cases.csv',cases);cwrite('summary.csv',summary);cwrite('peaks.csv',peaks);cwrite('receivers.csv',rows);cwrite('contrasts.csv',comparisons)
    cwrite('sources.csv',manifest(files))
    primary=[r for r in peaks if r['panel_max_um']==6 and r['allowance']=='unit'and r['aggregation']=='incoherent']
    jwrite('checks.json',dict(cohort=cohort,mesh=k,boards=len(tags),direct=32,primary=len(primary),primary_kept=sum(r['winner_fixed']for r in primary),
      terms='Isolated scalar normal flux integrated against the 160 to 180 um gate derivative, including the transverse derivative. Direct32 is a separate overlapping sample.',
      limits='Unit envelope applies continuous square-core parity and unit norm. Quadrature envelope uses the actual positive frozen core data. Neither controls curvature, backscatter, radiation or differences in omitted paths.',
      power='Incoherent sums are in linear power. For coherent phases use summed magnitudes of per-source perturbations. Per-receiver optimum uses feasible and majorant amplitudes separately.',
      absolute_valid=False))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='normal_aperture_'+p.split('.')[0],name=p,
      units='um, dB, normalized power and amplitude',scope='Normal end-flux sensitivity on the existing nodal supports.',
      tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Separate projection from numerical mesh, port acceptance, full scattering and physical uncertainties.')
      for p in ['cases.csv','summary.csv','peaks.csv','receivers.csv','contrasts.csv']])
if __name__=='__main__':main(sys.argv[1],sys.argv[2].split(','),sys.argv[3])

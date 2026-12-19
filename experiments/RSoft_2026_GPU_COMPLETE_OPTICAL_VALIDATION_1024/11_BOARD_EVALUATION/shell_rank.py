"""Do finite frozen-mode cutoff projections on their own permit a new worst receiver?"""
from board_base import *
from collections import defaultdict
from itertools import combinations
from history_xt import table
import numpy as np
from numpy.linalg import norm
def submit(name,cohort,tags=('O2',),k='C'):
    jobs=[(name,'shell_rank.py',[cohort,','.join(tags),k],['ports.csv','peaks.csv','pairs.csv','contrasts.csv','sources.csv','checks.json','catalog_items.json'],
       dict(lane='post',priority=8.88,ram=317,deps=[f'board_{cohort}','board_face_shell_6','board_face_shell_24']))]
    return feed(name,jobs)
def stats(rows,index,group):
    middle=np.array([r['nominal_power'] for r in rows]);lower=np.array([r['lower_power'] for r in rows]);upper=np.array([r['upper_power'] for r in rows])
    assert np.all(middle>=lower*(1.-1.e-10))and np.all(middle<=upper*(1.+1.e-10))
    j=np.argmax(middle);k=np.argmax(np.where(np.arange(len(upper))==j,-1.,upper))
    eligible=np.flatnonzero(upper>=max(lower))
    return dict(**group,plausible_winners=len(eligible),eligible_ids=','.join(str(rows[n][index])for n in eligible),winner=rows[j][index],
        peak_db=db(middle[j]),peak_lower_db=db(max(lower)),peak_upper_db=db(max(upper)),
        lower_peak_power=max(lower),upper_peak_power=max(upper),winner_lower_db=db(lower[j]),best_other=rows[k][index],
        best_other_upper_db=db(upper[k]),winner_margin_db=db(lower[j]/upper[k])if upper[k]>0.else None,
        winner_fixed=bool(lower[j]>upper[k]),absolute_valid=False)
def measure(p,lo,hi):
    return dict(nominal_power=float(p),lower_power=float(lo),upper_power=float(hi),
        nominal_db=db(p),lower_db=db(lo),upper_db=db(hi),lower_reaches_zero=lo<=0.,absolute_valid=False)
def work(cohort,tags,k):
    src=JOB/cohort;files=[Path(__file__),HERE/'board_base.py',HERE/'face_bound.py',HERE/'node_screen_v2.py',HERE/'modal_phase_v2.py',
       *(src/f for f in ('board.csv','phase_ports.csv','ports.csv','task.json','checks.json'))]
    phase={(r['board'],r['chart'],int(r['receiver'])):r for r in cread(src/'phase_ports.csv')}
    board={(r['board'],r['chart'],r['case']):r for r in cread(src/'board.csv')}
    bounds={}
    for h in (24,6):
        d=JOB/f'face_shell_{h}';files.extend(d/n for n in ('pairs.csv','checks.json','task.json'))
        for r in cread(d/'pairs.csv'):
            z=(r['board'],int(r['source']),int(r['receiver']),int(float(r['cap_um'])))
            for kind in ('source','receiver'):bounds[z,kind,h]=float(r[kind+'_allowance'])
    ports=[];peaks=[];pairs=[];contrasts=[];cohorts=defaultdict(list)
    for tag in tags:
        root=JOB/f'nodes_{tag}_{k}_28';files.extend(root/q for q in ('powers.npz','task.json','checks.json'))
        q=table(root/'powers.npz');a=q['source'];d=q['receiver'];groups={i:np.flatnonzero(d==i)for i in np.unique(d)}
        for chart in ('source','receiver'):
            for cap in (180,140):
                W=q[chart+('_all' if cap==180 else '_window_140')]
                for h in (6,24):
                    b=np.array([bounds[(tag,i,j,cap),chart,h]for i,j in zip(a,d)])
                    for mode in ('all','port0'):
                        Y=W if mode=='all'else W[:,:1];v=norm(Y,axis=1)
                        common=dict(board=tag,chart=chart,case=mode,cap_um=cap,panel_max_um=h,grid=k,level=28)
                        rsets=defaultdict(list);single=[]
                        for j,i in groups.items():
                            amplitude=v[i];delta=b[i]
                            base=dict(**common,receiver=j,sources=len(i),leading_source=int(a[i[np.argmax(amplitude)]]),
                               coherent_allowance=sum(delta),incoherent_allowance=norm(delta))
                            score=sum(amplitude**2);lo=sum(np.maximum(0.,amplitude-delta)**2);hi=sum((amplitude+delta)**2)
                            rsets['incoherent'].append(dict(**base,aggregation='incoherent',**measure(score,lo,hi)))
                            c=norm(Y[i].sum(axis=0));t=sum(delta)
                            rsets['equal_phase'].append(dict(**base,aggregation='equal_phase',**measure(c*c,max(0.,c-t)**2,(c+t)**2)))
                            ll=hh=0.
                            if mode=='all'and cap==180:
                                p=phase[tag,chart,int(j)]
                                assert abs(score-float(p['incoherent_power']))<1.e-10*score
                                assert abs(c*c-float(p['phase_zero_power']))<1.e-9*max(score,c*c)
                                ll=np.sqrt(float(p['coherent_feasible_power']));hh=np.sqrt(float(p['coherent_majorant_power']))
                                assert hh>=ll*(1.-1.e-7)
                            elif mode=='port0':ll=hh=sum(amplitude)
                            if hh>0.:
                                rsets['optimized_phase'].append(dict(**base,aggregation='optimized_phase',
                                  **measure(ll*ll,max(0.,ll-t)**2,(hh+t)**2)))
                        for agg,rr in rsets.items():
                            peak=stats(rr,'receiver',dict(**common,aggregation=agg))
                            if agg=='incoherent'and cap==180:
                                ref=board[tag,chart,mode]
                                assert int(peak['winner'])==int(ref['victim'])and abs(peak['peak_db']-float(ref['rx_peak_db']))<1.e-7
                            peaks.append(peak);ports.extend(rr);cohorts[chart,mode,cap,h,agg].append(peak)
                        for l,(i,j)in enumerate(zip(a,d)):
                            single.append(dict(id=f'{i}>{j}',**measure(v[l]**2,max(0.,v[l]-b[l])**2,(v[l]+b[l])**2)))
                        pairs.append(stats(single,'id',dict(**common,aggregation='single_pair')))
    for (chart,mode,cap,h,agg),rr in cohorts.items():
        for x,y in combinations(rr,2):
            low=db(y['lower_peak_power']/x['upper_peak_power'])
            high=db(y['upper_peak_power']/x['lower_peak_power'])if x['lower_peak_power']else None
            contrasts.append(dict(first=x['board'],second=y['board'],chart=chart,case=mode,cap_um=cap,panel_max_um=h,aggregation=agg,
                grid=k,level=28,second_minus_first_db=y['peak_db']-x['peak_db'],lowest_delta_db=low,highest_delta_db=high,
                ordering_fixed=bool((low is not None and low>0.)or (high is not None and high<0.)),absolute_valid=False))
    if not contrasts:contrasts=[dict(status='Only one board in the pilot.')]
    cwrite('ports.csv',ports);cwrite('pairs.csv',pairs);cwrite('peaks.csv',peaks);cwrite('contrasts.csv',contrasts);cwrite('sources.csv',manifest(files))
    sample=[r for r in peaks if r['cap_um']==180 and r['panel_max_um']==6 and r['case']=='all']
    print([(r['board'],r['chart'],r['aggregation'],r['winner'],r['winner_fixed'],r['winner_margin_db'])for r in sample],flush=True)
    jwrite('checks.json',dict(cohort=cohort,boards=len(tags),mesh=k,level=28,rows=len(ports),primary_tests=len(sample),
      primary_fixed=sum(r['winner_fixed']for r in sample),absolute_valid=False,
      comparison='Each observed modeled amplitude may change by its full face allowance with arbitrary phase. Incoherent powers use a separate triangle inequality per source. Equal phases and maximum over common source phases use the sum of per-source allowances.',
      optimized_phase='The feasible power is the nominal value. Its attainable lower witness and a diagonal majorant bracket the receiver optimum. Maximizing over receiver and phases commutes. No simultaneous attainment of every receiver optimum is assumed.',
      limitations='Only coordinates inside the pre-existing mask are included. The intervals describe the frozen scalar face term in isolation. They do not constrain actual crosstalk or other model errors.'))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='shell_rank_'+p.split('.')[0],name=p,
       units='receiver indices, normalized power and dB',scope='Sensitivity of the worst receiver or pair to the scalar endpoint projection alone.',
       tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='The receiver support is incomplete. A fixed winner concerns this diagnostic only.')
       for p in ['ports.csv','peaks.csv','pairs.csv','contrasts.csv']])
if __name__=='__main__':work(sys.argv[1],sys.argv[2].split(','),sys.argv[3])

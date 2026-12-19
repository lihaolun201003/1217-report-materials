"""Honest subset refinement. Every >1 dB pair and each leading contact are kept, no board-wide extrapolation."""
from board_base import *
from witness_joint import casepath
from sections import clip
from spatial import derive
from states import Engine
from collections import Counter,defaultdict
import numpy as np
from numpy.linalg import norm
NEAR=JOB/'near_all_complete'
ORIGIN=JOB/'spot_basis_select'
MODELS={'fixed':'fixed_one_percent_near','fraction':'frozen_odd_fraction','energy':'frozen_launch_power','tail':'frozen_launch_plus_tail'}
def select():
    files=[Path(__file__),HERE/'board_base.py',HERE/'witness_states.py',HERE/'near_compare.py',HERE/'sections.py',HERE/'witness_joint.py',
            NEAR/'checks.json',NEAR/'sources.csv',NEAR/'basis_sensitivity.csv',SCRIPTS/'spatial.py']
    prior={(r['board'],r['scenario']):r for r in cread(NEAR/'basis_sensitivity.csv')}
    archive={r['path']:r['sha256']for r in cread(NEAR/'sources.csv')}
    profiles={};raw=[];totals=[];keys=Counter();unique=set();out=[]
    for tag in BOARDS:
        paths=[casepath(tag,k)/'complex_states.npz'for k in (24,28)]
        tables=[]
        for path in paths:
            assert sha(path)==archive[source_name(path)]
            with np.load(path,allow_pickle=False)as z:tables.append({k:z[k]for k in z.files})
        a,b=tables
        for key in ('source','receiver','route_signatures','stress_mask','reverse_index0','station_um','gap_um','angle_deg'):
            assert np.array_equal(a[key],b[key]),(tag,key)
        i=b['source'];j=b['receiver'];k=b['reverse_index0'];ok=b['stress_mask'];tag_counts=Counter()
        ids=np.flatnonzero(ok);reason=defaultdict(set)
        for model,s in MODELS.items():
            P=a[s];Q=b[s]
            delta=10.*np.log10(Q[ids]/P[ids])
            fail=ids[abs(delta)>1.]
            assert len(fail)==int(prior[tag,s]['pair_change_gt_1db'])
            for x in fail:reason[x].add('failed_'+model)
            for level,R in zip((24,28),[P,Q]):
                order=ids[np.argsort(-R[ids])];lead=order[:5]
                for x in lead:reason[x].add('top5_'+model+str(level))
                for maskname,sample in [('all',ids),('acute',np.flatnonzero(b['acute_mask']&ok))]:
                    col=np.bincount(j[sample]-1,weights=R[sample],minlength=1024)
                    peak=np.argmax(col)+1;located=sample[j[sample]==peak]
                    y=located[np.argmax(R[located])];reason[y].add(maskname+'_peak_main_'+model+str(level))
                    selected=np.intersect1d(fail,sample)
                    errsum=np.bincount(j[selected]-1,weights=R[selected],minlength=1024)
                    fr=errsum/np.where(col>0,col,np.inf)
                    out.append(dict(board=tag,model=model,scope=maskname,level=level,valid=len(sample),hits=len(selected),
                        peak_receiver=peak,main=i[y],power_at_peak_db=db(col[peak-1]),aggregate_fraction_from_sensitive=errsum.sum()/col.sum(),
                        peak_rx_fraction_from_sensitive=fr[peak-1],largest_rx_fraction_from_sensitive=fr.max(),
                        largest_sensitive_fraction_rx=int(np.argmax(fr)+1)if len(selected)else None,
                        strongest_sensitive_db=db(max(R[selected]))if len(selected)else None,
                        strongest_sensitive_minus_peak_pair_db=db(max(R[selected])/max(R[sample]))if len(selected)else None,
                        absolute_valid=False))
        for src,rec in PRIORITY.get(tag,[])+([(329,185),(406,201),(413,410)]if tag=='O2'else[]):
            index=np.flatnonzero((i==src)&(j==rec)).item()
            assert ok[index]
            reason[index].add('priority')
        path=JOB/f'sem_press_{tag}/stress.npz';files.extend([*paths,BOARDS[tag],path])
        routes=load(tag);cache={}
        with np.load(path,allow_pickle=False)as z:
            F=z['fund_upper'];O=z['odd_upper']
        def attach(channel):
            if channel not in cache:
                r=routes[channel-1]
                assert archive_id(tag,r)==b['route_signatures'][channel-1]
                cache[channel]=derive(r['parts'])
            return cache[channel]
        for x,choices in sorted(reason.items()):
            si=int(i[x]);rj=int(j[x]);rx=k[x]
            station=b['station_um'][x];dst=b['station_um'][rx]
            head=[[100.,0.,0.]]+clip(attach(si),0.,station*.001)
            total=attach(rj)['stats']['length_mm']
            end=clip(attach(rj),dst*.001,total)+[[100.,0.,0.]]
            h=uid(head);q=uid(end)
            profiles[h]=head;profiles[q]=end
            for L,xk,yk in head+end:
                keys[tuple(sorted([abs(xk),abs(yk)]))]+=1
            unique.add(('P',h));unique.add(('S',q))
            row=dict(board=tag,source=si,receiver=rj,row0=len(raw),station_index0=int(x),tail_index0=int(rx),source_s_um=station,
                receiver_t_um=dst,distance_mm=b['path_mm'][x],gap_um=b['gap_um'][x],angle_deg=b['angle_deg'][x],
                prefix_id=h,suffix_id=q,source_route=b['route_signatures'][si-1],receiver_route=b['route_signatures'][rj-1],
                reasons=sorted(choices),any_failure=any(y.startswith('failed_')for y in choices),
                is_main=any('_peak_main_'in y for y in choices),priority='priority'in choices,
                fund=F[si-1,rj-1],odd=O[si-1,rj-1],absolute_valid=False)
            for model,s in MODELS.items():
                row['fail_'+model]='failed_'+model in choices
                row[f'delta28_24_{model}_db']=db(b[s][x]/a[s][x])
                row[f'p28_{model}_db']=db(b[s][x]);row[f'p24_{model}_db']=db(a[s][x])
            tag_counts['fail']+=row['any_failure'];tag_counts['peak']+=row['is_main'];tag_counts['priority']+=row['priority']
            raw.append(row)
        totals.append(dict(board=tag,screened=len(ids),selected=len(reason),failed_distinct=tag_counts['fail'],main_contacts=tag_counts['peak'],
           priority=tag_counts['priority'],routes=len(cache)))
        print(totals[-1],flush=True)
    cwrite('selection.csv',raw);cwrite('boards.csv',totals);cwrite('sensitive_power.csv',out);jwrite('profiles.json',profiles)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(samples=len(raw),distinct_failed=sum(t['failed_distinct']for t in totals),
        pressure_pairs=sum(t['screened']for t in totals),profiles=len(profiles),tasks=len(unique),curvature_keys=len(keys),
        active_pairs=sum(r['is_main']for r in raw),priority=sum(r['priority']for r in raw),
        selection='all >1 dB pair drifts in three history models. Also per board top 5 pairs, leading receivers and priority controls.',
        scope='nearest noncrossing samples only. No physical ranking or missing transfer fill.'))
def apply(model,launch,R,r):
    f0=abs(launch[0])**2;o=norm(launch[1:])**2
    F=float(r['fund']);O=float(r['odd'])
    if model=='fixed':return .99*F+.01*O
    if model=='fraction':return (f0*F+o*O)/(f0+o)
    if model=='energy':return f0*F+o*O
    assert model=='tail'
    return 10**(-.005*float(r['distance_mm'])/10)*(norm(R[:,0])**2*f0*F+norm(R[:,1:],2)**2*o*O)
def execute(n):
    rows=cread(ORIGIN/'selection.csv');profiles=jread(ORIGIN/'profiles.json')
    files=[Path(__file__),HERE/'board_base.py',HERE/'states.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',ORIGIN/'selection.csv',
        ORIGIN/'profiles.json',ORIGIN/'checks.json',ORIGIN/'sensitive_power.csv']
    tasks=set([('P',r['prefix_id'])for r in rows]+[('S',r['suffix_id'])for r in rows])
    assert all(uid(v)==k for k,v in profiles.items())
    e=Engine(n)
    data,nodes=e.execute(profiles,tasks)
    p=np.stack([data['P',r['prefix_id']][1]@e.z.modes.T for r in rows])
    Q=np.stack([data['S',r['suffix_id']][1] for r in rows])
    assert p.shape==(len(rows),3)and Q.shape==(len(rows),3,3)
    err=[]
    if n in (24,28):
        for tag in BOARDS:
            f=casepath(tag,n)/'complex_states.npz';files.append(f)
            set0=[r for r in rows if r['board']==tag]
            with np.load(f,allow_pickle=False)as z:
                I=np.array([int(r['row0'])for r in set0]);A=np.array([int(r['station_index0'])for r in set0]);B=np.array([int(r['tail_index0'])for r in set0])
                err.extend(norm(p[I]-z['launch'][A],axis=-1))
                err.extend(norm(Q[I]-z['own_tail'][B],axis=(-2,-1)))
    if err:assert max(err)<1.e-7
    events=[];drift=[]
    for i,r in enumerate(rows):
        assert int(r['row0'])==i
        for model in ('fraction','energy','tail'):
            solution=apply(model,p[i],Q[i],r);m0=float(r['p24_'+model+'_db']);m1=float(r['p28_'+model+'_db']);m2=db(solution)
            if n==28:drift.append(abs(m2-m1))
            if n==24:drift.append(abs(m2-m0))
            events.append(dict(board=r['board'],source=r['source'],receiver=r['receiver'],row0=i,model=model,level=n,
               sensitivity_flag=r['fail_'+model],any_failure=r['any_failure'],is_main=r['is_main'],priority=r['priority'],
               value_db=m2,p28_db=m1,p24_db=m0,difference_to_28_db=m2-m1,previous_28_minus_24_db=m1-m0,
               prior_maximum_abs_db=max(abs(m2-m1),abs(m1-m0)),step_after_28_pass=abs(m2-m1)<=1. if n>28 else None,
               both_adjacent_steps_pass=max(abs(m2-m1),abs(m1-m0))<=1. if n>28 else None,
               input_guided=norm(p[i])**2,input_odd_fraction=norm(p[i,1:])**2/norm(p[i])**2,
               receiver_odd_max=norm(Q[i,:,1:],2)**2,absolute_valid=False))
    cwrite('contacts.csv',events);cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    np.savez_compressed('complex.npz',incident=p,readout=Q,level=f'h{n}w')
    jwrite('checks.json',dict(n=n,profiles=len(profiles),tasks=len(tasks),nodes=nodes,operators=len(e.log),worst_gain=e.max_gain,
        replay_error=max(err)if err else None,replay_db=max(drift)if drift else None,selected=len(rows),observations=len(events),
        step_above_1db=sum(abs(v['difference_to_28_db'])>1. for v in events)if n>28 else None,absolute_valid=False,
        scope='selected samples, no drift inference beyond this set. Receiver rank not recomputed.'))
if __name__=='__main__':
    if sys.argv[1]=='select':select()
    else:execute(int(sys.argv[1]))

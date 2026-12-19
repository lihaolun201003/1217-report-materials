"""Keep the support fixed while changing source history, aperture and volume integration. Also record the original radial population."""
from board_base import *
from role_bridge import ROOT,FIRST
from itertools import combinations
from collections import defaultdict
from history_xt import table
from numpy.linalg import norm
import numpy as np
def submit(name,cohort,tags,k):
    deps=['board_role_map','board_'+cohort]+[f'board_role_{tag}_{k}'for tag in tags]
    return feed(name,[(name,'role_ladder.py',[cohort,','.join(tags),k],['checks.json','board.csv','ports.csv','pairs.csv','contrasts.csv','roles.csv',
           'sources.csv','catalog_items.json'],dict(lane='post',ram=523,priority=9.052,deps=deps))])
def summarize(tag,label,scope,i,j,y):
    assert len(i)==len(j)==len(y) and min(y)>0 and np.all(np.isfinite(y))
    pk=np.argmax(y);P=np.bincount(j,weights=y,minlength=1025);n=np.bincount(j,minlength=1025);active=np.unique(j)
    order=np.argsort(j,kind='stable');offset=np.cumsum(n)-n
    top=np.argmax(P);arr=P[active]
    head=int(np.argmax(y*(j==top)))
    row=dict(board=tag,model=label,mask=scope,directions=len(i),active_receivers=len(active),
        highest_pair_source=i[pk],highest_pair_receiver=j[pk],highest_pair_db=db(y[pk]),receiver=top,
        leading_source=i[head],leading_fraction=y[head]/P[top],receiver_peak_db=db(P[top]),
        receiver_mean_db=db(np.mean(arr)),receiver_p95_db=db(np.quantile(arr,.95)),receiver_p99_db=db(np.quantile(arr,.99)),
        linear_sum=float(sum(arr)),absolute_valid=False)
    ports=[]
    for victim in active:
        keep=order[offset[victim]:offset[victim]+n[victim]];winner=keep[np.argmax(y[keep])]
        ports.append(dict(board=tag,model=label,mask=scope,receiver=victim,sources=n[victim],linear_power=P[victim],
            pressure_db=db(P[victim]),leading_source=i[winner],leading_fraction=y[winner]/P[victim],absolute_valid=False))
    return row,ports
def main(cohort,tags,k):
    files=[Path(__file__),HERE/'board_base.py',HERE/'role_bridge.py',HERE/'node_history.py',HERE/'signed_response.py',HERE/'sem_pressure.py',
        ROOT/'witness.npz',ROOT/'checks.json',ROOT/'directions.csv',ROOT/'task.json',JOB/cohort/'task.json',JOB/cohort/'board.csv']
    board=[];ports=[];pairs=[];maps={};checks=[];contrasts=[]
    baseline={(r['board'],r['chart']):r for r in cread(JOB/cohort/'board.csv')if r['case']=='all'}
    ref=table(ROOT/'witness.npz');models=ref['model_names'].tolist()
    for tag in tags:
        def view(f):return ref[tag+'_'+f]
        i=view('source');j=view('receiver');ids=view('global_row0');z=JOB/f'nodes_{tag}_{k}_28';r=JOB/f'role_{tag}_{k}';m=JOB/f'sem_press_{tag}'
        n=JOB/f'geo_{tag}';s=JOB/f'sresp_{tag}'
        files.extend([z/'powers.npz',z/'task.json',r/'checks.json',r/'readout.npz',r/'projections.csv',r/'task.json',m/'stress.npz',m/'summary.csv',
           n/'geometry.npz',s/'powers.npz',s/'task.json',m/'task.json'])
        q=table(z/'powers.npz')
        assert np.array_equal(q['source'],i)and np.array_equal(q['receiver'],j)
        def add(label,scope,a,b,p):
            out,aux=summarize(tag,label,scope,a,b,p);board.append(out);ports.extend(aux)
            return out
        with np.load(m/'stress.npz')as stress,np.load(n/'geometry.npz')as allnear,np.load(s/'powers.npz')as frames:
            y=.99*stress['fund_upper']+.01*stress['odd_upper'];allok=stress['stress_mask']
            masks=[('all_radial',allok),('near',allok&allnear['near_100um']),('broad',frames['broad_mask'])]
            for scope,mask in masks:
                a,b=np.where(mask)
                result=add('radial_1pct',scope,a+1,b+1,y[a,b])
                if scope=='all_radial':
                    main0,=[v for v in cread(m/'summary.csv')if float(v['odd_fraction'])==.01]
                    assert abs(result['receiver_peak_db']-float(main0['inbound_max_db']))<1.e-7
                    assert result['receiver']==int(main0['victim'])
            del y,masks
        P=view('anchor_power');entry={}
        for label,f in [('radial_1pct','scalar_1pct'),('actual_fraction_power','scalar_frozen_launch'),('best_odd_suffix','scalar_best_readout'),
                        ('oriented_section','oriented_local'),('oriented_anchor','signed_3mode'),('oriented_independent','independent_modes')]:
            entry[label]=P[:,models.index(f)]
        for chart in ('source','receiver'):
            for label,term in [('fixed','frozen'),('launch','launch_only'),('readout','suffix_only'),('dynamic','all')]:
                entry[chart+'_'+label]=norm(q[chart+'_'+term],axis=1)**2
        for label,v in entry.items():
            r0=add(label,'strict',i,j,v)
            if label.endswith('_dynamic'):
                base=baseline[tag,label.split('_')[0]]
                assert int(base['victim'])==r0['receiver']and abs(float(base['rx_peak_db'])-r0['receiver_peak_db'])<1.e-7
        maps[tag]=dict(source=i,receiver=j,edge=i*1025+j,values=entry)
        for a,(src,dst)in enumerate(zip(i,j)):
            row=dict(board=tag,source=src,receiver=dst,global_row0=ids[a],mesh=k,level=28,absolute_valid=False)
            row.update({label+'_db':db(v[a])for label,v in entry.items()})
            for chart in ('source','receiver'):
                row[chart+'_history_shift_db']=db(entry[chart+'_dynamic'][a]/entry[chart+'_fixed'][a])
            pairs.append(row)
        check=jread(r/'checks.json');assert check['directions']==len(i)
        checks.append({name:check[name]for name in ('board','mesh','level','directions','charts','node_count','projections','max_absolute_field_error',
            'anchor_launch_replay','anchor_receiver_replay','peak_relative_error','absolute_valid')})
    for left,right in combinations(tags,2):
        a=maps[left];b=maps[right]
        common,ix,iy=np.intersect1d(a['edge'],b['edge'],assume_unique=True,return_indices=True)
        if not len(common):continue
        for label in a['values']:
            l,bl=summarize(left,label,'common',a['source'][ix],a['receiver'][ix],a['values'][label][ix])
            r,br=summarize(right,label,'common',b['source'][iy],b['receiver'][iy],b['values'][label][iy])
            own1,=[v for v in board if v['board']==left and v['model']==label and v['mask']=='strict']
            own2,=[v for v in board if v['board']==right and v['model']==label and v['mask']=='strict']
            row=dict(first=left,second=right,model=label,mesh=k,common_directions=len(common),common_receivers=len(br),absolute_valid=False)
            for kind,u,v in [('common',l,r),('own',own1,own2)]:
                row[kind+'_first_victim']=u['receiver'];row[kind+'_second_victim']=v['receiver']
                for key in ('highest_pair_db','receiver_peak_db','receiver_mean_db','receiver_p95_db','receiver_p99_db'):
                    row[kind+'_'+key]=v[key]-u[key]
            contrasts.append(row)
    cwrite('board.csv',board);cwrite('ports.csv',ports);cwrite('pairs.csv',pairs);cwrite('roles.csv',checks);cwrite('contrasts.csv',contrasts)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(mesh=k,level=28,boards=len(tags),directions=len(pairs),cases=len(board),role_rows=sum(v['projections']for v in checks),
        maximum_role_error=max(v['max_absolute_field_error']for v in checks),absolute_valid=False,
        populations='All radial, geometric near, broad nearest and strict common-normal. Comparisons among all 14 responses use the same strict edges and their actual receiver population.',
        labels='Radial 1 percent uses a fixed assumed odd power. Actual fraction and best odd suffix are altered scalar weights. Oriented aperture freezes signs and histories at one station. The two volume views use first fixed and then variable projections.',
        limits='Controls change geometrical and modal assumptions. They do not form an additive decomposition of physical losses. Every included source is accumulated in linear power.'))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='support_and_roles_'+f.split('.')[0],name=f,
        units='dB, power, route and row indices',scope='Matched-support differences between the 1 percent radial screen, isolated signed projection, and two dynamic nodal views.',
        tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Roles checked by independent phase contraction. Partial geometry cannot certify a complete-board ranking.')
        for f in ('board.csv','ports.csv','pairs.csv','roles.csv','contrasts.csv')])
    print(len(tags),len(pairs),max(v['max_absolute_field_error']for v in checks),flush=True)
if __name__=='__main__':main(sys.argv[1],sys.argv[2].split(','),sys.argv[3])

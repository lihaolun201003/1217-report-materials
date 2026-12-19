"""Screen source and receiver chart results separately, with explicit supports and conditioned collection models."""
from board_base import *
from history_xt import table
from node_history import parent,FIRST
from modal_phase_v2 import evaluate,DRAWS,SEED
from node_diagnostics import quantify,COVERAGE
import numpy as np
from numpy.linalg import norm
import itertools,time
SOURCES=('source','receiver')
SIGNALS=('all','port0','family','fund_input','odd_input','frozen','launch_only','suffix_only')
def submit(name,tags=None,grids='CMF',levels=(28,)):
    tags=tuple(BOARDS)if tags is None else tuple(tags)
    deps=[f'board_nodes_{t}_{k}_{n}'for t in tags for k,n in [(g,28)for g in grids]+[(grids[-1],h)for h in levels if h!=28]]
    return feed(name,[(name,'node_screen_v2.py',[','.join(tags),grids,','.join(map(str,levels))],
      ['checks.json','charts.csv','panels.csv','board.csv','ports.csv','contrasts.csv','observables.csv','phase_ports.csv',
       'phase_board.csv','phase.npz','powers.npz','numerical.csv','sources.csv','catalog_items.json','priority.csv',
       'coverage.csv','differences.csv','examples.csv','diagnostics.csv','coverage.json'],
       dict(lane='post',priority=9.26,ram=620,timeout=3600,deps=deps))])
def decode(tag,k,level,files):
    folder=JOB/f'nodes_{tag}_{k}_{level}'
    raw=table(folder/'powers.npz');meta=jread(folder/'checks.json')
    files.extend(folder/name for name in ('checks.json','powers.npz','summary.csv','task.json','controls.csv','operators.csv'))
    assert meta['board']==tag and meta['level']==level and meta['mesh']==k
    return raw,meta
def energy(V):return np.sum(abs(V)**2,axis=-1)
def response(q,chart,tag):
    if tag=='port0':return q[chart+'_all'][:,:1]
    return q[chart+'_'+tag]
def diff(N,V):
    a=norm(N,axis=1);b=norm(V,axis=1);num=norm(V-N,axis=1)
    ok=(a>0)&(b>0)
    out=np.full(len(ok),np.nan);out[ok]=20.*np.log10(b[ok]/a[ok])
    ratio=np.divide(num,a,out=np.full_like(a,np.inf),where=a>0.)
    return out,ratio
def finite(x):return float(x)if np.isfinite(x)else None
def summary(a,d,p):
    assert len(p)and len(np.unique(a*1025+d))==len(a) and np.isfinite(p).all()
    h=np.argmax(p)
    receiver,indices,counts=np.unique(d,return_inverse=True,return_counts=True)
    s=np.bincount(indices,weights=p);j=np.argmax(s);g=np.argmax(np.where(indices==j,p,-1.))
    return dict(covered_pairs=len(a),active_ports=len(receiver),source=a[h],receiver=d[h],pair_peak_db=db(p[h]),
        victim=receiver[j],primary_source=a[g],primary_share=float(p[g]/s[j])if s[j]else None,rx_peak_db=db(s[j]),
        rx_mean_db=db(s.mean()),rx_p95_db=db(np.quantile(s,.95)),rx_p99_db=db(np.quantile(s,.99)),total_db=db(s.sum()))
def receiver_rows(tag,chart,case,a,d,p):
    out=[]
    for j in np.unique(d):
        i=np.flatnonzero(d==j);s=p[i].sum();win=i[np.argmax(p[i])]
        out.append(dict(board=tag,chart=chart,case=case,receiver=j,arrivals=len(i),sum_power=s,sum_db=db(s),leading_source=a[win],
          share=p[win]/s if s else None,absolute_valid=False))
    return out
def differences(first,second):
    out={}
    for name in ('pair_peak','rx_peak','rx_mean','rx_p95','rx_p99','total'):
        x=first[name+'_db'];y=second[name+'_db']
        out[name+'_db']=y-x if x is not None and y is not None else None
    return out
def comparisons(tags,values,columns):
    result=[]
    for left,right in itertools.combinations(tags,2):
        x=values[left];y=values[right]
        a=x['source'];d=x['receiver'];b=y['source'];e=y['receiver']
        same,ia,ib=np.intersect1d(a*1025+d,b*1025+e,assume_unique=True,return_indices=True)
        assert np.array_equal(a[ia],b[ib])and np.array_equal(d[ia],e[ib])
        for chart in SOURCES:
            for case in SIGNALS:
                key=chart+'_'+case
                fields1=x[key];fields2=y[key]
                p1=energy(fields1);p2=energy(fields2)
                metric1=columns[left,chart,case];metric2=columns[right,chart,case]
                if not len(same):continue
                m1=summary(a[ia],d[ia],p1[ia]);m2=summary(b[ib],e[ib],p2[ib])
                row=dict(first=left,second=right,chart=chart,case=case,shared_directed=len(same),shared_receivers=m1['active_ports'],
                    first_common_fraction=p1[ia].sum()/p1.sum()if p1.sum() else None,
                    second_common_fraction=p2[ib].sum()/p2.sum()if p2.sum()else None,
                    first_shared_primary=m1['primary_source'],first_shared_victim=m1['victim'],second_shared_primary=m2['primary_source'],
                    second_shared_victim=m2['victim'],absolute_valid=False)
                for prefix,x0,y0 in [('own',metric1,metric2),('shared',m1,m2)]:
                    row.update({prefix+'_'+k:v for k,v in differences(x0,y0).items()})
                result.append(row)
    return result
def run(tags,grids,levels):
    files=[Path(__file__),HERE/'node_history.py',HERE/'modal_phase_v2.py',HERE/'board_base.py']
    charts=[];panels=[];rows=[];boards=[];ports=[];phase_ports=[];phase_board=[];numeric=[];phases={};powers={};values={};columns={}
    tick=time.perf_counter()
    for tag in tags:
        controls={}
        gridset=[(g,28)for g in grids]+[(grids[-1],h)for h in levels if h!=28]
        for k,level in gridset:
            q,c=decode(tag,k,level,files);controls[k,level]=q
            numeric.append(dict(board=tag,mesh=k,level=level,nodes=c['nodes'],directed=c['directed'],operators=c['operators'],
               launch_replay=c.get('max_anchor_replay'),endpoint_replay=c['forward_suffix_error'],frozen_operator_replay=c['frozen_operator_replay'],
               frozen_field_replay=c['frozen_field_replay'],checked_terms=c['all_checked_terms'],checked_directions=c['direct_checks'],
               largest_independent_replay_shift_db=c['max_direct_shift_db'],worst_absolute_field_change=c['max_replay_amplitude'],
               worst_relative_field_change=c['max_relative_field_error'],absolute_valid=False))
        k=grids[-1];q=controls[k,28];a=q['source'];d=q['receiver'];n=len(a)
        assert np.all((a>=1)&(a<=1024)&(d>=1)&(d<=1024)&(a!=d))
        assert len(np.unique(a*1025+d))==n
        for prior in controls.values():
            assert all(np.array_equal(prior[x],q[x])for x in ('source','receiver','source_anchor_um','receiver_anchor_um'))
        geom=JOB/parent(tag,k);g=table(geom/'operators.npz')
        files.extend([geom/'operators.npz',geom/'task.json'])
        assert np.array_equal(g['source'],a) and np.array_equal(g['receiver'],d)
        values[tag]=dict(source=a,receiver=d)
        mask=np.zeros((1024,1024),bool);mask[a-1,d-1]=True
        powers[tag+'_covered']=mask;powers[tag+'_source']=a;powers[tag+'_receiver']=d
        phase_power={};concord={}
        for chart,opposite in zip(SOURCES,SOURCES[::-1]):
            own=q[chart+'_all'];alt=q[opposite+'_all'];y=energy(own)
            tests=[('role',alt),('window140',q[chart+'_window_140']),('window220',q[chart+'_window_220'])]
            if len(grids)>1:tests+=[('mesh',controls[grids[-2],28][chart+'_all'])]
            if len(grids)>2:tests+=[('coarse',controls[grids[0],28][chart+'_all'])]
            tests+=[('h'+str(h),controls[k,h][chart+'_all'])for h in levels if h!=28]
            data={name:diff(own,v)for name,v in tests}
            critical=[name for name,v in tests if name not in ('coarse','role')]
            passed={name:np.isfinite(delta)&(abs(delta)<=1.)&(signal<=10**(-.5))for name,(delta,signal)in data.items()}
            nominal=np.logical_and.reduce([passed[name]for name in critical])
            sensitive=np.maximum.reduce([data[name][1]for name in critical])
            role=passed['role']
            sufficient=('mesh'in passed and len(levels)>=2)
            adequate=(nominal&role)if sufficient else np.zeros(n,bool)
            concord[chart]=adequate
            scope=np.zeros_like(mask);scope[a-1,d-1]=adequate
            powers[tag+'_'+chart+'_internal']=scope
            for case in SIGNALS:
                F=response(q,chart,case);p=energy(F)
                values[tag][chart+'_'+case]=F
                stats=summary(a,d,p);columns[tag,chart,case]=stats
                boards.append(dict(board=tag,chart=chart,case=case,**stats,absolute_valid=False))
                ports+=receiver_rows(tag,chart,case,a,d,p)
                powers[tag+'_'+chart+'_'+case]=F
            x,y1,z=evaluate(tag,chart,a,d,own)
            assert abs(y1['incoherent_peak_db']-columns[tag,chart,'all']['rx_peak_db'])<1.e-8
            phase_ports+=x;phase_board.append(y1)
            phases.update({tag+'_'+chart+'_'+name:value for name,value in z.items()})
            for i in range(n):
                signal=norm(own[i]);l2=q[chart+'_sum_norm'][i]
                shifts={name+'_db':db(energy(response(q,chart,name)[i]))for name in SIGNALS}
                row=dict(board=tag,chart=chart,source=a[i],receiver=d[i],trace_row0=q['trace_row0'][i],level=28,mesh=k,
                    is_priority=(int(a[i]),int(d[i]))in PRIORITY.get(tag,[]),exact_co=g['exact_co'][i],nearest_um=g['nearest_um'][i],
                    angle_deg=g['angle_deg'][i],source_anchor_um=q['source_anchor_um'][i],receiver_anchor_um=q['receiver_anchor_um'][i],
                    path_mm=q['path_mm'][i],**shifts,cancellation_ratio=signal/l2 if l2 else None,
                    numeric_margin_db=-db(sensitive[i]**2)if 0.<sensitive[i]<np.inf else None,
                    numeric_1db_and_10db=nominal[i],projection_agreement=role[i],complete_internal_controls=sufficient,
                    internal_pass=adequate[i],physical_floor_known=False,absolute_valid=False)
                for name,(delta,sig)in data.items():
                    row[name+'_minus_nominal_db']=finite(delta[i]);row[name+'_field_fraction']=finite(sig[i])
                rows.append(row)
            charts.append(dict(board=tag,chart=chart,directed=n,grids=grids,history_levels=','.join(map(str,levels)),
               mesh_change_gt1=int(np.sum((abs(data['mesh'][0])>1.)|(~np.isfinite(data['mesh'][0]))))if'mesh'in data else None,
               h24_change_gt1=int(np.sum(abs(data['h24'][0])>1.))if'h24'in data else None,
               h32_change_gt1=int(np.sum(abs(data['h32'][0])>1.))if'h32'in data else None,
               window_change_gt1=int(np.sum(np.maximum(abs(data['window140'][0]),abs(data['window220'][0]))>1.)),
               role_change_gt1=int(np.sum(abs(data['role'][0])>1.)),role_field_fraction_gt_10db=int(np.sum(data['role'][1]>10**(-.5))),
               low_numerical_margin=int(np.sum(sensitive>10**(-.5))),
               internal_pass=int(adequate.sum()),internal_power_fraction=y[adequate].sum()/y.sum()if y.sum()and sufficient else None,
               background_tested=False,absolute_valid=False))
        two=concord['source']&concord['receiver']
        scope=np.zeros_like(mask);scope[a-1,d-1]=two;powers[tag+'_both_internal']=scope
        for r in rows[-2*n:]:
            i=int(r['trace_row0']);assert a[i]==r['source']and d[i]==r['receiver']
            r['both_internal']=two[i]
            r['conditional_status']='PARTIALLY_VALIDATED'if two[i]else ('UNCONVERGED'if not r['numeric_1db_and_10db']else'UNRESOLVED')
            r['physical_status']='UNRESOLVED'
        panels.append(dict(board=tag,directed=n,receivers=len(np.unique(d)),both_internal=int(two.sum()),same_support=True,
           source_power_fraction=energy(q['source_all'][two]).sum()/energy(q['source_all']).sum()if sufficient else None,
           receiver_power_fraction=energy(q['receiver_all'][two]).sum()/energy(q['receiver_all']).sum()if sufficient else None,
           absolute_valid=False))
        print(tag,n,round(time.perf_counter()-tick,3),flush=True)
    pairs=comparisons(tags,values,columns)
    diagnostics,coverage=quantify(tags,grids,levels,rows,values,columns)
    files.extend([COVERAGE,HERE/'node_diagnostics.py'])
    jwrite('coverage.json',coverage)
    narrow=[r for r in rows if r['is_priority']]
    if not narrow:narrow=[dict(status='None of the designated nearest normals occurred in this selection.',absolute_valid=False)]
    if not pairs:pairs=[dict(status='Single board pilot.',absolute_valid=False)]
    tables=[('board',boards),('ports',ports),('contrasts',pairs),('observables',rows),('priority',narrow),
      ('phase_board',phase_board),('phase_ports',phase_ports),('charts',charts),('panels',panels),('numerical',numeric),*diagnostics]
    for name,f in tables:cwrite(name+'.csv',f)
    np.savez_compressed('powers.npz',**powers);np.savez_compressed('phase.npz',**phases)
    cwrite('sources.csv',manifest(files));ledger=[]
    for name in [n+'.csv'for n,f in tables]+['powers.npz','phase.npz','coverage.json']:
        ledger.append(dict(board='all',section='real_structure',kind='true_node_'+name.split('.')[0],name=name,
          units='um, radians, complex fields, linear power and dB',scope='nearest qualifying connected interval only, both projection charts independent',
          tier='full_nodal_scalar_3mode',status='PARTIALLY_VALIDATED'if len(levels)>1 else'UNRESOLVED',
          notes='Conditional isolated-source and isolated-suffix propagation. Phase extrema apply only to supplied retained complex vectors. No absolute physical endpoint acceptance.'))
    jwrite('catalog_items.json',ledger)
    jwrite('checks.json',dict(boards=tags,grids=grids,bases=levels,nominal=f'{grids[-1]} h28w, 180 um window',directed=len(rows)//2,
       numerical_rows=len(numeric),two_chart_internal=sum(t['both_internal']for t in panels),draws=DRAWS,seed=SEED,
       screening='Latest grid, listed modal bases, both 140/220 tapers and opposite integration chart within 1 dB. Each complex difference below sqrt(0.1) times nominal norm. Requires at least two meshes and two bases.',
       status='No numerical proxy is counted as a measured background. Conditional internal screens only.',
       scope='Means and quantiles over receivers with at least one qualifying source, power sums and quantiles evaluated before converting to dB. Contrasts are second minus first.',
       phases='One random phase per source, jointly assigned across the covered receiver ports and both integration charts. Optimized phases are receiver-specific.',
       missing='phase calibration across devices, nonoverlapping neighborhoods, nonorthogonal cuts, all omitted pairs, depletion, radiation, reflection, polarization and measured background',
       elapsed_seconds=time.perf_counter()-tick,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1].split(','),sys.argv[2],tuple(map(int,sys.argv[3].split(','))))

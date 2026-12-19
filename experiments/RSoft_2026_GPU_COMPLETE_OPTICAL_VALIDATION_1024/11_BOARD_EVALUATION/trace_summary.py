"""Aggregate signed longitudinal integrals on nearest connected tubes. Alternate charts stay separate."""
from board_base import *
from signed_summary import calculate
from trace_operator import T
from history_xt import table
import numpy as np
from numpy.linalg import norm
from itertools import combinations
SPECIAL=('O2','Z1778','Z2177')
def submit(tag,deep=False):
    deps=['board_trace_'+t+'_'+k for t in BOARDS for k in 'CMF']+['board_signed_summary_01']
    if deep:deps.extend(['board_trace_'+t+'_U'for t in SPECIAL]+['board_traj_geom2_'+t for t in SPECIAL])
    return feed(tag,[(tag,'trace_summary.py',['deep'if deep else'base'],
       ['checks.json','board.csv','observations.csv','stations.csv','grid.csv','support.csv','contrasts.csv','priority.csv',
        'operators.npz','powers.npz','sources.csv','catalog_items.json'],dict(lane='post',priority=9.28,ram=467,deps=deps))])
def getall(p,files,names):
    r=jread(p/'task.json');assert r['state']=='COMPLETED'
    files.append(p/'task.json')
    for name in names:
        f=p/name;assert sha(f)==r['outputs'][name]
        files.append(f)
def dbs(v):
    assert np.all(np.isfinite(v)) and min(v)>0.
    return 10.*np.log10(v)
def energy(x):return np.sum(abs(x)**2,axis=-1)
def sides(z,core,key):
    if core=='source':return z[key]
    return -T(z[key][z['reverse_row0']]).conj()
def mul(R,f):return np.einsum('kij,kj->ki',R,f)
def channels(tag,q,p,core,key):
    valid=np.ones(len(p),bool)
    base=calculate(q,p,valid);out=[]
    pre=dict(board=tag,chart=core,case=key)
    for j in np.unique(q['receiver']):
        index=np.flatnonzero(q['receiver']==j);k=index[np.argmax(p[index])]
        active=p[index].sum()
        out.append(dict(**pre,receiver=j,arrivals=len(index),sum_power=active,sum_db=db(active),
             leading_source=q['source'][k],share=p[k]/active,absolute_valid=False))
    assert abs(db(sum(v['sum_power']for v in out))-base['total'])<1.e-8
    return dict(**pre,covered_pairs=base['pairs'],active_ports=base['active'],source=base['strongest_source'],receiver=base['strongest_target'],
       pair_peak_db=base['pair'],victim=base['destination'],primary_source=base['primary'],primary_share=base['share'],
       rx_peak_db=base['peak'],rx_mean_db=base['mean'],rx_p95_db=base['p95'],rx_p99_db=base['p99'],total_db=base['total'],
       absolute_valid=False),out
def intervals(tag,files,deep):
    P=JOB/f'traj_geom_{tag}';getall(P,files,['curve.npz','intervals.csv','checks.json'])
    rows=cread(P/'intervals.csv')
    record=dict(board=tag,directed=len(rows),original_step_um=16.,probe_step_um=None,maximum_boundary_shift_um=None,
          coverage_changed=None,maximum_angle_deg=jread(P/'checks.json')['widest_angle_edge_deg'],absolute_valid=False)
    if deep and tag in SPECIAL:
        Q=JOB/f'traj_geom2_{tag}';getall(Q,files,['curve.npz','intervals.csv','checks.json'])
        other=cread(Q/'intervals.csv');assert len(rows)==len(other)
        deviations=[];changed=[]
        for a,b in zip(rows,other):
            assert all(a[k]==b[k]for k in ['source','receiver','trace_row0'])
            d=max(abs(float(a[k])-float(b[k]))for k in ('source_begin_um','source_end_um','receiver_begin_um','receiver_end_um'))
            deviations.append(d)
            changed.append(bool(d>.0001 or any(a[k]!=b[k]for k in ('start_type','stop_type'))))
        record.update(probe_step_um=5.,maximum_boundary_shift_um=max(deviations),coverage_changed=sum(changed))
    return record
def run(deep):
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_operator.py',HERE/'trace_geometry.py',HERE/'signed_response.py',
           HERE/'signed_summary.py',JOB/'signed_summary_01/checks.json']
    rows=[];board=[];rx=[];support=[];grid=[];pairings=[];store={};archive={};shared={}
    for tag in BOARDS:
        rec=intervals(tag,files,deep)
        geom=JOB/f'traj_geom_{tag}'
        tier='CMFU'if deep and tag in SPECIAL else'CMF'
        terms={}
        for k in tier:
            d=JOB/f'trace_{tag}_{k}';getall(d,files,['checks.json','operators.npz','channels.csv','starts.csv'])
            terms[k]=table(d/'operators.npz')
        geo=cread(geom/'intervals.csv');q=terms['F'];n=len(geo)
        assert len(q['source'])==n
        obs=cread(JOB/f'trace_{tag}_F/channels.csv')
        state=JOB/f'sresp_{tag}';getall(state,files,['powers.npz','samples.csv'])
        history=table(state/'powers.npz');idx=q['broad_row0']
        assert all(np.array_equal(q[k],history[k][idx])for k in ('source','receiver','gap_um','angle_deg'))
        assert np.all(history['strict'][idx])
        f=history['h28w_incident'][idx];R=history['h28w_receiver_suffix'][idx]
        f0=history['h24w_incident'][idx];R0=history['h24w_receiver_suffix'][idx]
        nominal=history['h28w_pressure'][idx,list(history['models']).index('signed_3mode')]
        path=q['path_mm'];att=10.**(-.005*path/20.)
        keyprefix=tag+'_';i=q['source'];j=q['receiver']
        store[keyprefix+'mask']=history['strict_mask']
        for label in ('source','receiver','broad_row0','gap_um','angle_deg','exact_co','path_mm','reverse_row0','station_um'):
            store[keyprefix+label]=q[label]
        for m in tier:
            for a in ('signed_140','signed_180','signed_220','no_longitudinal','straight_only','carrier_only','abs_integral'):
                archive[keyprefix+m+'_'+a]=terms[m][a]
        values={};order=[];clips=[];status=[]
        for core in ('source','receiver'):
            def op(m='F',a='signed_180'):return sides(terms[m],core,a)
            scale=att[:,None]
            def readout(M,launch=f,receiver=R):return mul(receiver,mul(M,launch))*scale
            grids={m:readout(op(m))for m in tier};z=grids['F'];v=energy(z)
            Q=op();opp=readout(sides(q,'receiver'if core=='source'else'source','signed_180'))
            phase=readout(op(a='no_longitudinal'));low=readout(op(a='signed_140'));high=readout(op(a='signed_220'))
            old=readout(Q,f0,R0);local=mul(Q,f)
            output=(R@Q)*f[:,None,:]*att[:,None,None]
            incoherent=np.sum(abs(output)**2,axis=(1,2))
            assert np.max(abs(dbs(energy(output.sum(axis=2)))-dbs(v)))<1.e-5
            data={'nearest_frozen':nominal,'without_axial_phase':energy(phase),'full_local':energy(local),'three_mode':v,
                 'fundamental_port':abs(z[:,0])**2,'phase_at_carrier':energy(readout(op(a='carrier_only'))),
                 'modal_incoherent':incoherent,'reverse_chart':energy(opp),'h24w':energy(old),'cut140':energy(low),'cut220':energy(high)}
            C=grids['C'];M=grids['M']
            shots=[dbs(energy(grids[m]))for m in tier]
            margin=np.maximum(norm(z-M,axis=1),np.maximum(norm(high-z,axis=1),norm(z-low,axis=1)))
            ref=norm(z,axis=1)
            floor_check=ref>=np.sqrt(10.)*margin
            no_phase=dbs(v)-dbs(energy(phase))
            delta=dbs(v)-dbs(nominal)
            drifts=np.abs(np.diff(shots,axis=0))
            max_shift=np.max(drifts[-2:],axis=0)
            tolerance=np.maximum(abs(dbs(v)-dbs(energy(low))),abs(dbs(v)-dbs(energy(high))))
            domain=dbs(v)-dbs(energy(opp));change=dbs(v)-dbs(energy(old))
            tested=(max_shift<=1.)&(tolerance<=1.)&(abs(domain)<=1.)&(abs(change)<=1.)&floor_check
            status.append(tested)
            checks=dict(board=tag,chart=core,rows=n,tiers=tier,same_chart_1db_count=int(np.sum(max_shift<=1.)),
                 projection_change_gt1=int(np.sum(abs(domain)>1.)),aperture_change_gt1=int(np.sum(tolerance>1.)),
                 history_change_gt1=int(np.sum(abs(change)>1.)),numerical_field_margin_below10=int(np.sum(~floor_check)),
                 passed_internal_count=int(tested.sum()),largest_latest_step_db=max(drifts[-1]),worst_recent_db=max(max_shift),
                 physical_floor_known=False,absolute_valid=False)
            grid.append(checks)
            for k,p in data.items():
                row,visits=channels(tag,q,p,core,k);board.append(row)
                if k in ('three_mode','fundamental_port','without_axial_phase'):rx.extend(visits)
                store[keyprefix+core+'_'+k]=p
            s0=np.array([float(t['port_db'])for t in obs if t['chart']==core])
            assert max(abs(s0-dbs(v)))<1.e-6
            for h in range(n):
                item=dict(board=tag,source=i[h],receiver=j[h],trace_row0=h,chart=core,exact_co=q['exact_co'][h],angle_deg=q['angle_deg'][h],
                   gap_um=q['gap_um'][h],path_mm=path[h],priority=(i[h],j[h])in PRIORITY.get(tag,[]),level='h28w',
                   **{case+'_db':db(val[h])for case,val in data.items()},phase_change_db=no_phase[h],delta_nearest_db=delta[h],
                   modal_interference_db=db(v[h]/incoherent[h]),chart_minus_other_db=domain[h],h28_minus_h24_db=change[h],
                   maximum_aperture_drift_db=tolerance[h],C_db=shots[0][h],M_db=shots[1][h],F_db=shots[2][h],
                   U_db=shots[3][h]if len(tier)==4 else None,max_two_recent_db=max_shift[h],
                   relative_field_change=margin[h]/ref[h],numerical_field_10db=floor_check[h],internal_pass=tested[h],
                   measured_floor=False,absolute_valid=False)
                rows.append(item)
            values[core]=data;store[keyprefix+core+'_screen']=tested
        ids=i*2048+j;shared[tag]=(ids,values,q)
        rec.update(two_chart_screen=int((status[0]&status[1]).sum()),same_family_only=True)
        support.append(rec)
    for a,b in combinations(BOARDS,2):
        ai,am,aq=shared[a];bi,bm,bq=shared[b]
        common=np.intersect1d(ai,bi,assume_unique=True)
        if not len(common):continue
        ax=np.isin(ai,common);bx=np.isin(bi,common)
        for core in ('source','receiver'):
            for key in ('nearest_frozen','without_axial_phase','three_mode','fundamental_port'):
                x=am[core][key];y=bm[core][key]
                X=calculate(aq,x,ax);Y=calculate(bq,y,bx)
                A=calculate(aq,x,np.ones_like(ax));B=calculate(bq,y,np.ones_like(bx))
                record=dict(first=a,second=b,chart=core,case=key,shared_pairs=len(common),shared_receivers=X['active'],
                  first_common_share=x[ax].sum()/x.sum(),second_common_share=y[bx].sum()/y.sum(),
                  primary_first=X['primary'],victim_first=X['destination'],primary_second=Y['primary'],victim_second=Y['destination'],absolute_valid=False)
                for key1 in ('peak','mean','p95','p99','total'):
                    record['shared_'+key1+'_db']=Y[key1]-X[key1];record['own_'+key1+'_db']=B[key1]-A[key1]
                pairings.append(record)
    assert len(rows)==2*sum(t['directed']for t in support)
    ledger=[]
    groups=[('board',board,'statistics over covered receiver ports'),('observations',rows,'directed pairs on two arc charts, CMF numerical tests'),
      ('stations',rx,'linear sums at covered ports'),('grid',grid,'chart, aperture, history and quadrature changes'),
      ('support',support,'connected tube boundaries and 16/5 um search controls'),('contrasts',pairings,'second minus first on matched directed supports and separate support'),
      ('priority',[r for r in rows if r['priority']],'designated pairs with qualifying nearest normals only')]
    def entry(name,text):
        return dict(board='all',section='stress',kind='trajectory_'+name.split('.')[0],name=name,units='ratios, complex amplitude, um, dB',
          scope=text,tier='signed_axial_phase_diagnostic',status='PARTIALLY_VALIDATED',
          notes='Conditional nearest tube. Same-family scalar, tangent-speed phase retained. Nominal physical-background and complete-endpoint validity absent.')
    for name,data,scope in groups:
        cwrite(name+'.csv',data);ledger.append(entry(name+'.csv',scope))
    np.savez_compressed('operators.npz',**archive);np.savez_compressed('powers.npz',**store)
    ledger.extend([entry('operators.npz','phase-aware complex local matrices, source chart and its role-transposed counterpart'),
                   entry('powers.npz','sparse conditional powers and explicit 1024 by 1024 support masks')])
    cwrite('sources.csv',manifest(files));jwrite('catalog_items.json',ledger)
    jwrite('checks.json',dict(boards=len(BOARDS),directed=len(rows)//2,diagnostic_rows=len(rows),nominal='h28w, F, radius 180 um, 20 um taper',
        deep_control=deep,pass_both_charts=sum(t['two_chart_screen']for t in support),numerical_control='largest of F-M and 140/180/220 field differences at least 10 dB below F signal',
        scope='Strict nearest common normal subset, power sums at active ports only. Not full-board averages. Directed source and receiver charts remain distinct.',
        missing='scalar cross-family, true intra-core tilt, modal evolution across each local interval, radiation and all excluded pairs',
        physical_floor_known=False,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1]=='deep')

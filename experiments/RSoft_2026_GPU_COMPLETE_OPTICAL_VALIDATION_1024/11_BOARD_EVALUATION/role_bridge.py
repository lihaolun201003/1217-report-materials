"""Explicit board-specific row mapping, comparison on identical denominators, and independent replay of both oriented contractions."""
from board_base import *
from signed_frame import sel
from node_history import parent,FIRST
from history_xt import table
from numpy.linalg import norm
import numpy as np,time
ROOT=JOB/'role_map'
def ids(tag):return 'traj_geom_'+tag
def register():
    dep=['board_near_all_complete','board_node_first_C']+[f'board_{f}_{tag}'for f in ('sresp','traj_geom','sem_press','geo')for tag in BOARDS]
    return feed('role_map',[('role_map','role_bridge.py',['map'],['checks.json','directions.csv','counts.csv','witness.npz','sources.csv','catalog_items.json'],
         dict(lane='num',group='board_true_core',limit=3,ram=531,priority=12.04,deps=dep))])
def receipts(tag,k):
    return (f'role_{tag}_{k}','role_bridge.py',[tag,k],['checks.json','projections.csv','readout.npz','sources.csv'],
      dict(lane='num',group='board_true_core',limit=3,ram=643 if k=='C'else 1034,priority=12.4 if tag in FIRST else 19.69,
         deps=['board_role_map',f'board_nodes_{tag}_{k}_28'],timeout=7200))
def same(a,b):
    if not np.array_equal(a,b):raise AssertionError((np.shape(a),np.shape(b),np.max(abs(a-b))))
def mapping():
    files=[Path(__file__),HERE/'board_base.py',HERE/'signed_frame.py',HERE/'node_history.py',HERE/'trace_geometry.py',HERE/'signed_response.py',
       HERE/'sem_pressure.py',JOB/'node_first_C/coverage.json',JOB/'near_all_complete/checks_by_board.csv']
    rows=[];counts=[];data={};global_index=0
    for tag in BOARDS:
        p=JOB/ids(tag);near=sel(tag);station=JOB/f'sresp_{tag}/powers.npz';stress=JOB/f'sem_press_{tag}/stress.npz';geom=JOB/f'geo_{tag}/geometry.npz'
        near_job=near.parent if (near.parent/'task.json').is_file()else near.parent.parent
        assert jread(near_job/'task.json')['state']=='COMPLETED'
        files.extend([p/'curve.npz',p/'intervals.csv',p/'task.json',near,near_job/'task.json',station,station.parent/'task.json',stress,
             stress.parent/'task.json',geom,geom.parent/'task.json',BOARDS[tag]])
        z=table(p/'curve.npz');r=table(station)
        i=z['source'];j=z['receiver'];n=len(i);rev=z['reverse_row0'];v=z['broad_row0'];u=r['station_row0'][v]
        assert len(set(zip(i,j)))==n
        same(r['source'][v],i);same(r['receiver'][v],j);same(rev[rev],np.arange(n));same(i[rev],j)
        same(r['station_um'][v],z['station_um']);same(r['strict'].nonzero()[0],v)
        same(r['reverse_row0'][v],v[rev]);same(z['exact_co'],r['exact_co'][v])
        a=i-1;b=j-1;accepted=np.zeros((1024,1024),bool);accepted[a,b]=True
        same(accepted,r['strict_mask'])
        with np.load(near)as t:
            count=len(t['source']);same(t['source'][u],i);same(t['receiver'][u],j)
            same(t['reverse_index0'][u],u[rev]);same(t['station_um'][u],z['station_um']);same(t['anchor_index0'][u],z['anchor_index0'])
            f=t['launch'][u];R=t['own_tail'][u[rev]];path=t['path_mm'][u];sigs=t['route_signatures']
            L=t['route_length_um'];fixed=t['fixed_one_percent_near'][u]
            c=t['source']-1;d=t['receiver']-1
            same(f,r['h28w_incident'][v]);same(R,r['h28w_receiver_suffix'][v])
            assert np.max(abs(path-.001*(z['station_um']+L[b]-z['station_um'][rev])))<1.e-7
        with np.load(geom)as g:
            mask=g['near_100um'];assert mask.sum()==count and mask[c,d].all() and mask[a,b].all()
        with np.load(stress)as e:
            active=e['stress_mask'];assert active[a,b].all()
            qfixed=.99*e['fund_upper'][a,b]+.01*e['odd_upper'][a,b]
            error=max(abs(qfixed/fixed-1.))
            assert error<5.e-8,(tag,error)
        models=r['models'].tolist();P=r['h28w_pressure'][v]
        same(fixed,P[:,models.index('scalar_1pct')])
        base=global_index;offset=np.arange(n)+base
        for label,x in [('source',i),('receiver',j),('incident',f),('suffix',R),('station_um',z['station_um']),('global_row0',offset),
             ('reverse_row0',rev),('broad_row0',v),('near_row0',u),('strict_mask',accepted),('path_mm',path),('anchor_power',P)]:
            data[tag+'_'+label]=x
        data['model_names']=r['models']
        for l,(s,t)in enumerate(zip(i,j)):
            row=dict(global_row0=int(offset[l]),global_reverse_row0=int(offset[rev[l]]),board=tag,first_three=tag in FIRST,
               source=s,receiver=t,source_signature=sigs[s-1],receiver_signature=sigs[t-1],trace_row0=l,trace_reverse_row0=rev[l],
               source_chart_matrix_row0=l,receiver_chart_matrix_row0=rev[l],broad_row0=v[l],broad_reverse_row0=v[rev[l]],
               near_row0=u[l],near_reverse_row0=u[rev[l]],source_history_anchor_row0=u[l],receiver_history_anchor_row0=u[rev[l]],
               geometry_event_row0=z['anchor_index0'][l],matrix_row0=s-1,matrix_column0=t-1,
               gap_um=z['gap_um'][l],max_axial_um=z['max_axial_um'][l],angle_deg=z['angle_deg'][l],exact_co=z['exact_co'][l],
               source_um=z['station_um'][l],receiver_um=z['station_um'][rev[l]],path_mm=path[l],
               prefix_power=norm(f[l])**2,prefix_odd_fraction=norm(f[l,1:])**2/norm(f[l])**2,suffix_norm=norm(R[l],2),
               fixed_1pct_db=db(fixed[l]),scalar_actual_launch_db=db(P[l,models.index('scalar_frozen_launch')]),
               oriented_nearest_db=db(P[l,models.index('signed_3mode')]),absolute_valid=False)
            rows.append(row)
        global_index+=n
        counts.append(dict(board=tag,first_three=tag in FIRST,global_begin_inclusive=base,global_end_exclusive=global_index,
          off_diagonal=1024*1023,radial_stress_support=int(active.sum()),geometric_near=count,oriented_broad=len(r['source']),
          directed=n,exact_co=int(z['exact_co'].sum()),skew=n-int(z['exact_co'].sum()),receivers=len(set(j)),
          off_diagonal_coverage=n/(1024*1023),near_coverage=n/count,power_replay_ratio_error=error,absolute_valid=False))
        print(counts[-1],flush=True)
    assert global_index==3978
    for x,row in enumerate(rows):
        b=rows[row['global_reverse_row0']]
        assert x==b['global_reverse_row0'] and row['board']==b['board']and row['source_signature']==b['receiver_signature']
    def view(terms):
        q={k:sum(r[k]for r in terms)for k in ('off_diagonal','radial_stress_support','geometric_near','oriented_broad','directed','exact_co','skew','receivers')}
        return dict(**q,fraction_off_diagonal=q['directed']/q['off_diagonal'],fraction_near=q['directed']/q['geometric_near'],fraction_of_3978=q['directed']/3978.)
    first=view([r for r in counts if r['first_three']]);total=view(counts)
    assert first['directed']==1298 and first['geometric_near']==245706 and total['geometric_near']==961808
    cwrite('directions.csv',rows);cwrite('counts.csv',counts);np.savez_compressed('witness.npz',**data);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(first_three=first,all_boards=total,first_names=list(FIRST),absolute_valid=False,
       reference='Each physical direction appears once. Two integration charts do not double the sample. Row indices end in 0 and are zero based. Route labels start at one.',
       roles='Both charts launch the actual source and collect the actual receiver suffix. The receiver-chart operator comes from the reverse stored geometry, with a negative conjugate transpose and exchanged station references.',
       support='Candidates pass the radial screen and have a 49.95–100.0001 um nearest station, forward angle at most 5 degrees, and maximum longitudinal projection at most 0.001 um.'))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='directed_map_'+f.split('.')[0],name=f,units='row indices, um, dB',
       scope='Strict 3978-direction support and the initial three-board subset.',tier='geometry_and_isolated_history_audit',
       status='PARTIALLY_VALIDATED',notes='Board-specific route signatures and directional roles are preserved. No global physical validity is inferred.')
       for f in ('directions.csv','counts.csv','witness.npz')])
def replay(tag,k):
    t=time.monotonic();geom=JOB/parent(tag,k);oper=JOB/f'nodes_{tag}_{k}_28'
    files=[Path(__file__),HERE/'node_history.py',HERE/'board_base.py',ROOT/'directions.csv',ROOT/'witness.npz',ROOT/'task.json',geom/'nodes.npy',geom/'task.json',
          *(oper/f for f in ('task.json','checks.json','powers.npz','history.npz'))]
    node=np.load(geom/'nodes.npy',mmap_mode='r');m=table(oper/'powers.npz');h=table(oper/'history.npz')
    with np.load(ROOT/'witness.npz')as z:
        q={a:z[tag+'_'+a]for a in ['source','receiver','incident','suffix','station_um','reverse_row0','broad_row0','near_row0','path_mm','global_row0']}
    n=len(q['source']);rev=q['reverse_row0'];head=m['head_row0'];f=h['incident'];R=h['receiver_suffix'];B=float(h['common_carrier'])
    delta=h['beta']-B
    for label in ('source','receiver','reverse_row0','broad_row0'):same(m[label],q[label])
    same(m['source_anchor_um'],q['station_um']);same(m['receiver_anchor_um'],q['station_um'][rev])
    assert max(abs(m['path_mm']-q['path_mm']))<1.e-7
    base=h['anchor_row0'];src=h['source_node_row0'];dst=h['receiver_node_row0']
    replay_f=max(abs(f[base]-q['incident']).ravel());replay_R=max(abs(R[base[rev]]-q['suffix']).ravel())
    assert max(replay_f,replay_R)<1.e-7
    rows=[];waves={};errors=[]
    for chart in ('source','receiver'):
        read=[]
        for l in range(n):
            opposite=chart=='receiver';v=rev[l]if opposite else l
            p=slice(head[v],head[v+1]);r=node[p];assert np.all(r['local_row0']==v)
            a,b=(dst[p],src[p])if opposite else(src[p],dst[p]);F=f[a];H=R[b]
            x,y=(r['t_um'],r['s_um'])if opposite else(r['s_um'],r['t_um'])
            s=x-q['station_um'][l];d=y-q['station_um'][rev[l]]
            # New direct contraction of every phase term. Active labels stay fixed in both chart orientations.
            mat=r['response_per_um']
            if opposite:mat=-mat.conj().swapaxes(1,2)
            phase=np.exp(1j*(d[:,None,None]*delta[None,:,None]-s[:,None,None]*delta[None,None,:]))
            propagation=q['path_mm'][l]+.001*(s-d)
            taper=.5-.5*np.cos(np.pi*np.clip((180.-r['gap_um'])/20.,0.,1.))
            w=r['weight_um']*taper*10**(-.00025*propagation)
            y0=np.einsum('n,nji,ni,nkj->k',w,mat*phase,F,H,optimize=True)
            amp=y0*np.exp(1j*B*(q['path_mm'][l]*1000.+200.))
            observed=m[chart+'_all'][l];error=norm(amp-observed)
            errors.append(error);read.append(amp)
            rows.append(dict(board=tag,source=q['source'][l],receiver=q['receiver'][l],global_row0=q['global_row0'][l],
              chart=chart,trial_mesh=k,level=28,geometry_row0=v,source_lookup='receiver_node_row0'if opposite else'source_node_row0',
              receiver_lookup='source_node_row0'if opposite else'receiver_node_row0',nodes=len(r),head_inclusive=head[v],end_exclusive=head[v+1],
              source_station_min_um=min(x),source_station_max_um=max(x),receiver_station_min_um=min(y),receiver_station_max_um=max(y),
              actual_prefix_peak_power=max(np.sum(abs(F)**2,axis=1)),absolute_error=error,
              relative_error=error/max(1.e-40,norm(observed)),replay_db=db(norm(amp)**2),saved_db=db(norm(observed)**2),
              absolute_valid=False))
        waves[chart]=np.stack(read);print(tag,k,chart,n,max(errors),round(time.monotonic()-t,2),flush=True)
    assert max(errors)<1.e-10
    cwrite('projections.csv',rows);np.savez_compressed('readout.npz',source=q['source'],receiver=q['receiver'],global_row0=q['global_row0'],**waves)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,mesh=k,level=28,directions=n,charts=2,node_count=len(node),projections=2*len(node),
      max_absolute_field_error=max(errors),anchor_launch_replay=replay_f,anchor_receiver_replay=replay_R,
      peak_relative_error=max(r['relative_error']for r in rows),absolute_valid=False,
      test='Independent combined phase and tensor contraction with both chart lookups, using stored isolated fields. This tests roles and algebra, not the scalar approximation.'))
if __name__=='__main__':
    if sys.argv[1]=='map':mapping()
    else:replay(sys.argv[1],sys.argv[2])

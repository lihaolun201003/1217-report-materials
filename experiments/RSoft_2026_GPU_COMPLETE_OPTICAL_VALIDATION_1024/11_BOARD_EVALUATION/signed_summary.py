"""Board diagnostics with common receiver and directed-pair supports. No extrapolation to missing values."""
from board_base import *
from signed_response import MODEL,BASE,REF
from itertools import combinations
import numpy as np
def submit(tag):
    deps=['board_sresp_'+t for t in BOARDS]+['board_loss_v3b','board_bare_angles']
    return feed(tag,[(tag,'signed_summary.py',[],
      ['checks.json','board.csv','common.csv','geometry.csv','samples.csv','controls.csv','priority.csv','stations.csv',
       'masks.npz','fields.npz','straight.csv','coordinates.csv','sources.csv','catalog_items.json'],
      dict(lane='post',priority=9.25,ram=390,deps=deps))])
def fetch(directory,files,names):
    rec=jread(directory/'task.json')
    assert rec['state']=='COMPLETED'
    files.append(directory/'task.json')
    for name in names:
        p=directory/name
        assert p.is_file()and sha(p)==rec['outputs'][name]
        files.append(p)
def catalog(name,section,units,scope):
    return dict(board='all',section=section,kind='orientation_'+name.split('.')[0],name=name,units=units,scope=scope,
        tier='signed_nearest_orientation_diagnostic',status='PARTIALLY_VALIDATED',
        notes='Closest eligible subset only. Conditional pressure retains radial magnitude and varies signed modal orientation. No angular mismatch in this diagnostic.')
def calculate(q,p,mask):
    i=q['source']-1;j=q['receiver']-1;use=np.flatnonzero(mask)
    assert len(use)and np.min(p[use])>0.
    counts=np.bincount(j[use],minlength=1024);v=np.bincount(j[use],weights=p[use],minlength=1024)
    hit=counts>0
    k=int(np.argmax(v));pk=int(use[np.argmax(p[use])]);at=use[j[use]==k];m=at[np.argmax(p[at])]
    return dict(pairs=len(use),active=int(hit.sum()),strongest_source=i[pk]+1,strongest_target=j[pk]+1,pair=db(p[pk]),primary=i[m]+1,
       destination=k+1,share=p[m]/v[k],peak=db(v[k]),mean=db(np.mean(v[hit])),p95=db(np.quantile(v[hit],.95)),
       p99=db(np.quantile(v[hit],.99)),total=db(v.sum()))
def compare(groups):
    results=[]
    for a,b in combinations(BOARDS,2):
        X=groups[a];Y=groups[b]
        def ids(q):return q['source']*2048+q['receiver']
        ix=ids(X);iy=ids(Y)
        for gate in ('strict','broad','exact_co'):
            x=X[gate];y=Y[gate]
            common=np.intersect1d(ix[x],iy[y],assume_unique=True)
            if not len(common):continue
            ax=np.isin(ix,common);ay=np.isin(iy,common)
            assert ax.sum()==ay.sum()==len(common)
            for lvl in ('h24w','h28w'):
                for k in ('scalar_1pct','scalar_frozen_launch','oriented_local','scalar_best_readout',BASE,'signed_port0'):
                    r=MODEL.index(k);s=lvl+'_pressure'
                    px=X[s][:,r];py=Y[s][:,r]
                    d1=calculate(X,px,ax);d2=calculate(Y,py,ay);e1=calculate(X,px,x);e2=calculate(Y,py,y)
                    assert d1['active']==d2['active']
                    row=dict(first=a,second=b,level=lvl,model=k,scope=gate,
                      pairs_first=int(x.sum()),pairs_second=int(y.sum()),pairs_shared=d1['pairs'],rx_shared=d1['active'],
                      shared_first_primary=d1['primary'],shared_first_victim=d1['destination'],
                      shared_second_primary=d2['primary'],shared_second_victim=d2['destination'],
                      full_first_primary=e1['primary'],full_first_victim=e1['destination'],
                      full_second_primary=e2['primary'],full_second_victim=e2['destination'],
                      shared_fraction_of_first=(px[ax].sum()/px[x].sum()),shared_fraction_of_second=(py[ay].sum()/py[y].sum()))
                    for name in ('pair','peak','mean','p95','p99','total'):
                        row['shared_first_'+name+'_db']=d1[name];row['shared_second_'+name+'_db']=d2[name]
                        row['shared_change_'+name+'_db']=d2[name]-d1[name];row['full_change_'+name+'_db']=e2[name]-e1[name]
                    row['absolute_valid']=False;results.append(row)
    return results
def run():
    files=[Path(__file__),HERE/'board_base.py',HERE/'signed_frame.py',HERE/'signed_response.py',JOB/'loss_v3b/checks.json',REF]
    checks=[];samples=[];summary=[];controls=[];rx=[];priority=[];groups={};fields={};masks={};items=[]
    for tag in BOARDS:
        d=JOB/f'sresp_{tag}';e=JOB/f'orient_{tag}'
        fetch(d,files,['checks.json','powers.npz','summary.csv','stations.csv','samples.csv','anchors.csv'])
        fetch(e,files,['checks.json','samples.npz','anchors.csv'])
        q=jread(e/'checks.json');r=jread(d/'checks.json');assert q['board']==r['board']==tag
        checks.append(dict(board=tag,geometry_near=q['directed_near'],range_gate_non_crossing=q['noncrossing'],
            broad=q['eligible_with_axial_slack'],strict=q['strict_common_normal'],co_nearest=q['nearest_exact_co'],
            comparable_co=q['same_midpoint_co_controls'],other_strict=q['strict_common_normal']-q['nearest_exact_co'],
            pose_error_um=q['max_pose_error_um'],frame_defect=q['max_frame_defect'],rotation_defect=q['orthogonality_defect'],
            reciprocity_defect=q['symmetrized_operator_duality'],angular_locality_defect=q['max_local_view_difference'],
            co_replay_max_db=r['max_co_post_change_db'],h24_h28_gt1=r['h24_h28_gt_1db'],h24_h28_max_db=r['largest_h24_h28_db'],
            absolute_valid=False))
        records=cread(d/'samples.csv')
        samples.extend(records);summary.extend(cread(d/'summary.csv'));controls.extend(cread(d/'anchors.csv'));rx.extend(cread(d/'stations.csv'))
        with np.load(d/'powers.npz',allow_pickle=False)as f:
            a={key:f[key]for key in f.files}
        assert tuple(a['models'])==MODEL
        groups[tag]={k:a[k]for k in ('source','receiver','h28w_pressure','h24w_pressure','strict','exact_co')}
        groups[tag]['broad']=np.ones(len(a['source']),bool)
        for i,j in PRIORITY.get(tag,[]):
            take=next((p for p in records if p['level']=='h28w'and int(p['source'])==i and int(p['receiver'])==j),None)
            key=['nearest_um','angle_deg','source_s_um','receiver_s_um','orientation_change_db','signed_3mode_db','signed_port0_db','Y_span_db']
            priority.append(dict(board=tag,source=i,receiver=j,broad=take is not None,strict=bool(take and take['stress_strict']=='True'),
                **{k:(take[k]if take else None)for k in key},absolute_valid=False))
        with np.load(e/'samples.npz',allow_pickle=False)as f:
            for key in f.files:
                val=f[key]
                if key in a:assert np.array_equal(a[key],val)
                else:a[key]=val
        for key,v in a.items():
            if key.endswith('_mask'):masks[tag+'_'+key]=v
            else:fields[tag+'_'+key]=v
    assert len(priority)==14
    common=compare(groups)
    for name,data,unit,scope in [
      ('board',summary,'dB, source and receiver IDs','moments over covered receivers only'),
      ('geometry',checks,'counts, relative defect','all nearest noncrossing co-directed supports and independent controls'),
      ('samples',samples,'dB, angle, fraction, um','signed histories individually'),
      ('stations',rx,'linear power and dB','conditional power sums at covered receivers'),
      ('priority',priority,'dB, degrees, um','nearest gate for each user-designated pair, h28w'),
      ('common',common,'dB, counts, fraction','intersecting directed masks per two boards, second minus first, same port ID does not imply same geometry'),
      ('controls',controls,'dB, um','nearest identical co-propagating midpoints only, compared to entry and exit operators')]:
        cwrite(name+'.csv',data);items.append(catalog(name+'.csv','stress',unit,scope))
    np.savez_compressed('fields.npz',**fields);np.savez_compressed('masks.npz',**masks)
    items.extend([catalog('fields.npz','mode_conversion','complex amplitudes and linear power','frozen signed source and suffix, nearest eligible pair subset'),
             catalog('masks.npz','stress','Boolean','one strict and broad directed mask per board')])
    d=JOB/'bare_angles';fetch(d,files,['straight.csv','coordinates.csv','checks.json'])
    for name in ('straight.csv','coordinates.csv'):
        (Path.cwd()/name).write_bytes((d/name).read_bytes());items.append(catalog(name,'real_geometry','um, degree','O2 straight segments, actual extent around common normal'))
    cwrite('sources.csv',manifest(files));jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(boards=len(checks),strict=sum(v['strict']for v in checks),broad=sum(v['broad']for v in checks),
        co_nearest=sum(v['co_nearest']for v in checks),co_matched=sum(v['comparable_co']for v in checks),
        largest_midpoint_shift_db=max(v['co_replay_max_db']for v in checks),h24h28_gt1=sum(v['h24_h28_gt1']for v in checks),
        worst_h24_h28_db=max(v['h24_h28_max_db']for v in checks),matched_pairs_table=len(common),user_pairs=len(priority),
        common_mask='Same ordered source and receiver IDs restricted to independently qualified stations on two boards. Same IDs do not imply repeated geometry.',
        statistics='Linear source sums at covered receiver ports. Uncovered pairs and receivers remain missing. No physical endpoint claim.',
        caveat='Applies only nearest contact orientation to a radial stress integral. Angle, radiation and phase mismatch are not solved.',absolute_valid=False))
if __name__=='__main__':run()

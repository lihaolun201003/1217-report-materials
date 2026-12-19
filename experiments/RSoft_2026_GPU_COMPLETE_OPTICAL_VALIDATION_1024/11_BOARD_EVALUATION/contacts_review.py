"""Compare coherent same-source sums to a deliberately phase-erased decomposition of the identical local interval."""
from board_base import *
from numpy.linalg import norm
import numpy as np
from collections import Counter
CHARTS=('source','receiver')
def submit(name,tags=None,grids='CMF'):
    tt=tuple(tags)if tags is not None else tuple(BOARDS)
    return feed(name,[(name,'contacts_review.py',[','.join(tt),grids],
        ['checks.json','summary.csv','directions.csv','readouts.csv','coherent.csv','stations.csv','apertures.csv',
          'controls.csv','fields.npz','sources.csv','catalog_items.json'],
        dict(lane='post',priority=9.32,ram=380,deps=[f'board_contacts2_{t}_{k}'for t in tt for k in grids]))])
def index(r):return int(r['source']),int(r['receiver'])
def decode(tag,k,files):
    p=JOB/f'contacts2_{tag}_{k}'
    keys=['checks.json','task.json','cuts.csv','extrema.csv','summary.csv','interference.csv','branches.csv','groups.csv','fields.npz']
    files.extend(p/name for name in keys)
    meta=jread(p/'checks.json')
    w=cread(p/'groups.csv');g={index(r):r for r in w}
    assert len(g)==meta['directed']
    info={(index(r),r['chart']):r for r in cread(p/'summary.csv')}
    assert len(info)==2*len(g)
    geometry=[r for r in cread(p/'cuts.csv')if 'source'in r]
    cuts={(index(r),int(r['cut_index'])):r for r in geometry if r['case']=='0'}
    direct={(index(r),r['chart'],int(r['case'])):r for r in cread(p/'interference.csv')if 'source'in r}
    with np.load(p/'fields.npz',allow_pickle=False)as h:fields=h['branches']
    branch_error=0.
    for line in cread(p/'branches.csv'):
        if 'source'not in line:continue
        v=fields[int(line['field_row0'])];p0=float(line['power'])
        branch_error=max(branch_error,abs(norm(v)**2-p0)/max(p0,1.e-35))
    assert branch_error<1.e-9
    return g,info,cuts,direct,fields,meta
def main(tags,grids):
    files=[Path(__file__),HERE/'board_base.py',HERE/'node_contacts_v2.py']
    overview=[];directions=[];readouts=[];paths=[];stations=[];controls=[];apertures=[];store=[];err=[];total=0;split=0
    for tag in tags:
        data={k:decode(tag,k,files)for k in grids}
        g,info,cuts,direct,fields,meta=data[grids[-1]]
        total+=len(g);keys=sorted(g)
        selected=[p for p in keys if info[p,'source']['split_used']=='True' and info[p,'receiver']['split_used']=='True']
        split+=len(selected)
        peak=0.
        for k,(gg,Y,D,I,W,diag)in data.items():
            assert gg.keys()==g.keys()
            difference=sum(gg[p]['valleys_used']!=g[p]['valleys_used']for p in keys)
            d0=max((abs(float(D[i]['canonical_um'])-float(cuts[i]['canonical_um']))for i in cuts.keys()&D.keys()),default=None)
            controls.append(dict(board=tag,grid=k,directed=len(gg),multi_detected=diag['multi_detected'],split_both=diag['split_both'],
               unmatched=diag['unmatched'],plateau_count=sum(int(r['plateau_count'])for r in gg.values()),
               changed_count_vs_final=difference,max_cut_move_vs_final_um=d0,
               coordinate_replay_um=diag['largest_common_cut_mismatch_um'],full_field_error=diag['worst_replay_absolute'],absolute_valid=False))
        for p in selected:
            stamp=dict(board=tag,grid=grids[-1],source=p[0],receiver=p[1],groups=int(g[p]['valleys_used']),priority=p in PRIORITY.get(tag,[]))
            L=stamp['groups'];row=dict(**stamp,absolute_valid=False)
            for h in range(L-1):
                r=cuts[p,h]
                apertures.append(dict(**stamp,split_index=h,canonical_um=r['canonical_um'],saddle_gap_um=r['saddle_um'],
                  gap_left_um=r['left_gap_um'],gap_right_um=r['right_gap_um'],left_um=r['left_zeta_um'],right_um=r['right_zeta_um'],
                  saddle_prominence_um=r['prominence_um'],plateau_um=r['plateau_span_um'],step_um=r['standard_step_um'],
                  extreme_step_um=.45*float(r['plateau_span_um'])if float(r['plateau_span_um'])else 2.*float(r['standard_step_um']),
                  absolute_valid=False))
            for core in CHARTS:
                u=direct[p,core,0];i=int(u['first_field_row0'])
                B=fields[i:i+L];Z=B.sum(axis=0);coh=norm(Z)**2;mix=np.sum(abs(B)**2)
                assert abs(coh-float(u['coherent_power']))<1.e-13
                assert abs(mix-float(u['incoherent_same_source']))<1.e-13
                phase_adjusted=float(u['coherent_db'])-float(u['incoherent_db'])
                assert abs(phase_adjusted-float(u['interference_shift_db']))<1.e-7
                first=len(store);store.extend(B)
                step_shift=max(abs(float(direct[p,core,m]['incoherent_db'])-float(u['incoherent_db']))for m in (-1,1))
                total_span=np.ptp([float(direct[p,core,m]['incoherent_db'])for m in (-2,-1,0,1,2)])
                comparable=all((p,core,0)in item[3]and int(item[3][p,core,0]['groups'])==L for item in data.values())
                contrast=[];projection=[];denom=[];absolute=[]
                if comparable:
                    for k in grids:
                        Q=data[k][3][p,core,0];j=int(Q['first_field_row0']);A=data[k][4][j:j+L]
                        contrast.append(float(Q['interference_shift_db']));projection.append(float(Q['coherent_db']))
                        absolute.append(norm(A-B));denom.append(norm(B))
                span=max(abs(np.diff(contrast)))if len(contrast)>1 else None
                stable=max(abs(np.diff(projection)))if len(projection)>1 else None
                rel=max(absolute)/max(denom)if len(absolute)>1 and max(denom)>0. else None
                result=dict(**stamp,chart=core,group_field_row0=first,coherent_power=coh,incoherent_same_source=mix,interference_linear=coh-mix,
                    coherent_db=db(coh),incoherent_db=db(mix),interference_shift_db=phase_adjusted,relative_phase_deg=u['phase_between_deg'],
                    alignment=u['alignment'],shift_under_short_cut_db=step_shift,span_over_all_cuts_db=total_span,
                    all_grids_same_number_of_groups=comparable,grid_interference_change_db=span,grid_coherent_change_db=stable,branch_field_error=rel,
                    absolute_valid=False)
                readouts.append(result)
                for key in ('coherent_db','incoherent_db','interference_shift_db','relative_phase_deg','alignment','span_over_all_cuts_db','grid_interference_change_db','branch_field_error'):
                    row[core+'_'+key]=result[key]
            row['gap_coherent_db']=row['source_coherent_db']-row['receiver_coherent_db']
            row['gap_incoherent_db']=row['source_incoherent_db']-row['receiver_incoherent_db']
            row['differential_interference_db']=row['source_interference_shift_db']-row['receiver_interference_shift_db']
            error=abs(row['gap_coherent_db']-row['gap_incoherent_db']-row['differential_interference_db']);err.append(error)
            assert error<1.e-5
            directions.append(row)
        for core in CHARTS:
            a=np.array([p[0]for p in keys]);d=np.array([p[1]for p in keys])
            original=np.array([float(info[p,core]['amplitude_norm'])**2 for p in keys])
            affected=np.array([p in selected for p in keys])
            reset=np.array([float(direct[p,core,0]['incoherent_same_source'])if p in selected else original[j]for j,p in enumerate(keys)])
            primary=original[affected];loss=reset[affected]
            accepted=[r for r in readouts if r['board']==tag and r['chart']==core]
            drift=np.array([abs(r['interference_shift_db'])for r in accepted])
            base=dict(board=tag,chart=core,grid=grids[-1],directed=len(g),active_receivers=len(set(d)),split=int(affected.sum()),
               split_receivers=len(set(d[affected])),split_power_fraction=primary.sum()/original.sum(),
               split_reweighting_fraction=loss.sum()/reset.sum(),above_1db=int((drift>1.).sum()),
               above_10db=int((drift>10.).sum()),median_abs_interference_db=float(np.median(drift))if len(drift)else None,
               max_abs_interference_db=max(drift)if len(drift)else None,absolute_valid=False)
            for method,Q in [('coherent',original),('counterfactual',reset)]:
                receivers,mask=np.unique(d,return_inverse=True)
                y=np.bincount(mask,weights=Q);j=int(np.argmax(y));idx=int(np.argmax(np.where(mask==j,Q,-1.)))
                base.update({method+'_primary':a[idx],method+'_receiver':d[idx],method+'_peak_db':db(y[j]),
                    method+'_mean_db':db(y.mean()),method+'_p95_db':db(np.quantile(y,.95)),method+'_p99_db':db(np.quantile(y,.99))})
                for n,r in enumerate(receivers):
                    block=mask==n;h=int(np.argmax(np.where(block,Q,-1.)))
                    stations.append(dict(board=tag,chart=core,case=method,receiver=r,primary=a[h],sum_power=y[n],sum_db=db(y[n]),
                        arrivals=int(block.sum()),split_incoming=int(affected[block].sum()),absolute_valid=False))
            for measure in ('peak','mean','p95','p99'):
                base['coherent_minus_reset_'+measure+'_db']=base['coherent_'+measure+'_db']-base['counterfactual_'+measure+'_db']
            overview.append(base)
            for j,p in enumerate(keys):
                paths.append(dict(board=tag,chart=core,source=p[0],receiver=p[1],split=affected[j],
                  coherent_linear=original[j],counterfactual_linear=reset[j],absolute_valid=False))
    sets=[('summary',overview),('directions',directions),('readouts',readouts),('coherent',paths),('stations',stations),
         ('apertures',apertures),('controls',controls)]
    for name,rows in sets:cwrite(name+'.csv',rows or [dict(status='No common cuts for this selection.',absolute_valid=False)])
    np.savez_compressed('fields.npz',branches=np.array(store))
    cwrite('sources.csv',manifest(files))
    items=[]
    for name in [key+'.csv'for key,d in sets]+['fields.npz']:
        items.append(dict(board='all',section='real_structure',kind='same_source_contacts_'+name.split('.')[0],name=name,
             units='um, complex amplitude, relative phase degrees, linear power and dB',scope='same-source subinterval interference within the connected nearest approach',
             tier='scalar_grouped_nodal',status='PARTIALLY_VALIDATED'if len(grids)>1 else'UNRESOLVED',
             notes='The coherent sum is unchanged. Erasing inter-group coherence is a sensitivity test. Missing or unmatched splits retain the model field and are not phase-randomized.'))
    jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(boards=tags,grids=grids,directed=total,matched_directions=split,split_fraction=split/total,
       maximum_db_decomposition_residual=max(err)if err else None,
       rule='The coherent sum has one complex three-mode vector per source and receiver. The phase-erased comparison sums group powers only where common cuts were matched.',
       cut_rule='Use the largest inter-valley distance, or exact midpoint of the common equal-gap straight. Recompute the split at four perturbed positions without changing the total.',
       physical_status='UNRESOLVED',absolute_valid=False))
if __name__=='__main__':main(sys.argv[1].split(','),sys.argv[2])

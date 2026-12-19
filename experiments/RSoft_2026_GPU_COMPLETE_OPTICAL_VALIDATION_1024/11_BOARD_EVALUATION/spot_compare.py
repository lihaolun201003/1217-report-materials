"""Aggregate the pressure sensitivity of explicitly selected nearest-contact histories."""
from board_base import *
from collections import defaultdict,Counter
import numpy as np
from numpy.linalg import norm
SEL=JOB/'spot_basis_select'
LEV=(24,28,32)
def submit(tag,variants=()):
    dd=[f'board_spot_basis_{n}'for n in LEV]+['board_spot_variant_'+x for x in variants]
    return feed(tag,[(tag,'spot_compare.py',list(variants),
       ['selection.csv','sensitive_power.csv','selected_fields.npz','summary.csv','contacts.csv','priority.csv','worst.csv','checks.json','catalog_items.json'],
       dict(priority=9.35,lane='post',ram=260,deps=dd))])
def boolean(v):return v=='True' or v is True
def verify(d,names,files):
    task=jread(d/'task.json');assert task['state']=='COMPLETED'
    for name in names:
        p=d/name;assert p.exists()and sha(p)==task['outputs'][name]
        files.append(p)
    files.append(d/'task.json')
def identity(x):
    return (x['board'],int(x['source']),int(x['receiver']),x['model'])
def table(d,files):
    verify(d,['complex.npz','checks.json','operators.csv','contacts.csv'],files)
    with np.load(d/'complex.npz',allow_pickle=False)as z:p=z['incident'];R=z['readout']
    return {identity(x):x for x in cread(d/'contacts.csv')},p,R,jread(d/'checks.json')
def main(variants):
    files=[Path(__file__),HERE/'board_base.py',HERE/'near_refine.py',HERE/'near_variant.py']
    verify(SEL,['checks.json','selection.csv','boards.csv','sensitive_power.csv','profiles.json'],files)
    info=jread(SEL/'checks.json');selected=cread(SEL/'selection.csv');flow=cread(SEL/'sensitive_power.csv')
    rows=[];measures=[];profiles={};catalog=[];worst=[]
    source={};launch={};post={};extras={};all_model_checks=[]
    for n in LEV:
        d=JOB/f'spot_basis_{n}'
        data,f,R,q=table(d,files)
        if n<32:assert q['replay_error']<1.e-7 and q['replay_db']<1.e-6
        source[n]=data;launch[n]=f;post[n]=R
        profiles[f'h{n}_incident']=f;profiles[f'h{n}_readout']=R
    for key in variants:
        d=JOB/f'spot_variant_{key}';data,f,R,q=table(d,files)
        extras[key]=data;profiles[key+'_incident']=f;profiles[key+'_readout']=R
        all_model_checks.append(q)
    dimension_keys=[q for q in ('d36','d40')if q in variants]
    controls=[q for q in variants if q not in dimension_keys]
    expected=len(selected)*3
    assert len(source[32])==expected==len(source[28])==len(source[24])
    for key,r in source[32].items():
        board,i,j,label=key;k=int(r['row0']);g=selected[k]
        assert (g['board'],int(g['source']),int(g['receiver']))==key[:3]
        f0=launch[28][k];f1=launch[32][k];a,b=post[28][k],post[32][k]
        v0,v1,v2=[float(source[n][key]['value_db'])for n in LEV]
        assert max(abs(v1-float(r['p28_db'])),abs(v0-float(r['p24_db'])))<1.e-6
        higher=norm(f1[1:])**2
        dp=db(higher/norm(f0[1:])**2)
        dg=db(norm(f1)**2/norm(f0)**2)
        dr=db(norm(b[:,1:],2)**2/norm(a[:,1:],2)**2)
        residual=(v2-v1)-(dp-dg if label=='fraction'else dp if label=='energy'else dp+dr)
        at=dict(board=board,source=i,receiver=j,model=label,selected_row0=k,
            source_station_um=g['source_s_um'],receiver_station_um=g['receiver_t_um'],
            gap_um=g['gap_um'],heading_deg=g['angle_deg'],priority=boolean(r['priority']),
            flagged_at_24_28=boolean(r['sensitivity_flag']),appears_as_peak_main=boolean(r['is_main']),
            h24_db=v0,h28_db=v1,h32_db=v2,h28_minus_h24_db=v1-v0,h32_minus_h28_db=v2-v1,
            launch_odd_change_db=dp,launch_guided_change_db=dg,readout_peak_odd_change_db=dr,
            remaining_due_to_fundamental_db=residual,
            launch_normalized_inner=abs(np.vdot(f0,f1))/norm(f0)/norm(f1),
            odd_normalized_inner=abs(np.vdot(f0[1:],f1[1:]))/norm(f0[1:])/norm(f1[1:]),
            odd_fraction_h32=higher/(norm(f1)**2),post_best_odd_h32=norm(b[:,1:],2)**2,
            port_db=None,absolute_valid=False)
        for other in variants:
            comp=extras[other][key]
            assert abs(float(comp['h32_db'])-v2)<1.e-8
            at[other+'_db']=float(comp['h_variant_db'])
            at[other+'_minus_h32_db']=float(comp['h_variant_minus_h32_db'])
            at[other+'_paraxial_minus_sqrt_db']=float(comp['s_minus_h_variant_db'])
        steps=[v1-v0,v2-v1];last=v2
        for q in dimension_keys:
            alt=at[q+'_db'];delta=alt-last;at[q+'_last_step_db']=delta
            steps.append(delta);last=alt
        at['latest_dimension']=dimension_keys[-1]if dimension_keys else 'd32'
        at['last_step_db']=steps[-1];at['largest_last_two_step_db']=max(map(abs,steps[-2:]))
        at['two_latest_steps_pass']=at['largest_last_two_step_db']<=1.
        at['all_retained_dimensions_pass']=max(map(abs,steps))<=1.
        at['largest_absorber_or_width_shift_db']=max([abs(at[q+'_minus_h32_db'])for q in controls]or[None])
        at['all_absorber_or_width_pass']=(at['largest_absorber_or_width_shift_db']<=1.)if controls else None
        at['largest_longitudinal_model_shift_db']=max([abs(at[q+'_paraxial_minus_sqrt_db'])for q in variants]or[None])
        at['longitudinal_model_sensitive']=at['largest_longitudinal_model_shift_db']>1. if variants else None
        at['scope']='isolated near-contact pressure change only'
        at['status']='UNCONVERGED'if not at['two_latest_steps_pass']or at['all_absorber_or_width_pass']is False else 'PARTIALLY_VALIDATED'
        rows.append(at)
    benchmarks=['h28_minus_h24_db','h32_minus_h28_db']+[q+'_minus_h32_db'for q in variants]+[q+'_paraxial_minus_sqrt_db'for q in variants]
    for name in ('fraction','energy','tail'):
        for board in ('all',*BOARDS):
            t=[r for r in rows if r['model']==name and (board=='all'or r['board']==board)]
            selection=dict(board=board,model=name,selected=len(t),priority=sum(r['priority']for r in t),
              flagged=sum(r['flagged_at_24_28']for r in t),main_sources=sum(r['appears_as_peak_main']for r in t),
              over_1db_last_step=sum(abs(r['last_step_db'])>1. for r in t),
              over_1db_last_two_steps=sum(not r['two_latest_steps_pass']for r in t),
              over_1db_any_step=sum(not r['all_retained_dimensions_pass']for r in t),
              over_1db_absorber_or_width=sum(not r['all_absorber_or_width_pass']for r in t)if controls else None,
              over_1db_longitudinal=sum(r['longitudinal_model_sensitive']for r in t)if variants else None,
              worst_32_28_db=max(abs(r['h32_minus_h28_db'])for r in t),
              worst_last_step_db=max(abs(r['last_step_db'])for r in t),physical_valid=False)
            measures.append(selection)
            if board=='all':
                for key in benchmarks:
                    z=max(t,key=lambda r:abs(r[key]))
                    worst.append(dict(model=name,control=key,board=z['board'],source=z['source'],receiver=z['receiver'],
                        shift_db=z[key],baseline_h32_db=z['h32_db'],priority=z['priority'],peak_main=z['appears_as_peak_main'],
                        exceeds_1db=sum(abs(v[key])>1. for v in t),source_row0=z['selected_row0'],absolute_valid=False))
    np.savez_compressed('selected_fields.npz',**profiles)
    for n,table0 in [('selection',selected),('sensitive_power',flow),('contacts',rows),('summary',measures),
                     ('priority',[x for x in rows if x['priority']]),('worst',worst)]:
        cwrite(n+'.csv',table0)
        catalog.append(dict(board='all',section='stress',kind='near_spot_'+n,name=n+'.csv',units='dB, um, normalized fraction',
          scope='selected subset including all h24/h28 changes exceeding one dB on three frozen-history scenarios',
          tier='isolated_history_sensitivity',status='PARTIALLY_VALIDATED',notes='Inspect row-level checks. No absolute endpoints or global extrapolation.'))
    catalog.append(dict(board='all',section='mode_conversion',kind='near_spot_complex',name='selected_fields.npz',units='complex amplitude',
       scope='selected rows and associated receiver maps',tier='isolated_history_sensitivity',status='PARTIALLY_VALIDATED',
       notes='Additional variants keep paraxial and square-root modes on axis 1 in that order.'))
    cwrite('sources.csv',manifest(files));jwrite('catalog_items.json',catalog)
    jwrite('checks.json',dict(selection=info,rows=len(rows),dimensions=[24,28,32]+[int(k[1:])for k in dimension_keys],
      window_and_absorption=controls,variants=all_model_checks,max_32_28_db=max(abs(r['h32_minus_h28_db'])for r in rows),
      latest_max_abs_db=max(abs(r['last_step_db'])for r in rows),absolute_valid=False,
      caution='Post-mode sensitivity is the norm of the best odd input, not actual coupling. No extrapolation to unsampled receivers.'))
if __name__=='__main__':main(sys.argv[1:])

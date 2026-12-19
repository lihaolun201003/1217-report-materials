"""Keep numerical, geometric, history and carrier controls separate for real curved contacts."""
from board_base import *
from trace_fields import CHOICES
from history_xt import table
from collections import defaultdict
from numpy.linalg import norm
import numpy as np
def submit(tag,boards=('O2',),meshes='M',deep=False):
    deps=['board_slab_summary_01','board_signed_summary_01','board_witness_compare_v1']
    for t in boards:
        deps+=[f'board_curve_{t}_{k}'for k in 'CMFU'[:1+('CMFU'.index(meshes[-1]))]]
        deps+=[f'board_evolve_{t}_{k}_28'for k in meshes]
        if deep:deps+=[f'board_evolve_{t}_{k}_{n}'for k in 'FU'for n in (24,32)]
    return feed(tag,[(tag,'curve_review.py',[','.join(boards),meshes,str(int(deep))],
       ['checks.json','summary.csv','geometry.csv','history.csv','pivots.csv','station_log.csv','amplitudes.npz','sources.csv','catalog_items.json'],
       dict(lane='post',priority=9.29,ram=495,deps=deps))])
def verify(d,files,names):
    task=jread(d/'task.json');assert task['state']=='COMPLETED'
    files.append(d/'task.json')
    for name in names:
        p=d/name;assert sha(p)==task['outputs'][name];files.append(p)
def recordkey(r):return r['board'],int(r['source']),int(r['receiver']),r['core']
def powers(v):return np.sum(abs(v)**2,axis=-1)
def run(tags,meshes,deep):
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_fields.py',HERE/'trace_history.py',HERE/'trace_geometry.py',HERE/'trace_operator.py',
           JOB/'slab_summary_01/summary.csv',JOB/'witness_compare_v1/selected.csv',JOB/'signed_summary_01/samples.csv']
    witness={recordkey(r):float(r['reference_db'])for r in cread(JOB/'witness_compare_v1/selected.csv')if r['observable']=='readout'and r['model']=='h28w'}
    slabs={(r['board'],int(r['source']),int(r['receiver'])):r for r in cread(JOB/'slab_summary_01/summary.csv')}
    closest={(r['board'],int(r['source']),int(r['receiver'])):r for r in cread(JOB/'signed_summary_01/samples.csv')if r['level']=='h28w'and r['stress_strict']=='True'}
    frozen={};angles=[];raw=[];stored={};obs={};full=[];pivot=[];mon=[];diag=[]
    for tag in tags:
        required=[(k,28)for k in meshes]+([(k,n)for k in 'FU'for n in (24,32)]if deep else[])
        for k in 'CMFU'[:1+('CMFU'.index(meshes[-1]))]:
            d=JOB/f'curve_{tag}_{k}'
            verify(d,files,['channels.csv','selected.csv','checks.json','observables.npz'])
            channels=cread(d/'channels.csv')
            for r in channels:
                assert r['level']==k
                frozen[recordkey(r),k]=r
            if k==meshes[-1]:angles.extend(cread(d/'selected.csv'))
        for k,n in required:
            d=JOB/f'evolve_{tag}_{k}_{n}';verify(d,files,['checks.json','summary.csv','fields.npz','trajectory.npz','monitor.csv'])
            wave=table(d/'fields.npz');fit=jread(d/'checks.json')
            mon.extend(cread(d/'monitor.csv'));diag.append(fit)
            for r in cread(d/'summary.csv'):
                id0=recordkey(r);rid=(id0,k,n,r['family'],r['evolution'],int(float(r['end_um'])))
                assert rid not in obs and r['mesh']==k and r['level']==f'h{n}w'
                key=tag+'_'+k+'_'+str(n)+'_'+r['key']
                z=wave[r['key']];stored[key]=z
                assert abs(db(powers(z))-float(r['post_db']))<1.e-6
                if n==28 and r['family']=='all'and r['evolution']=='frozen':
                    t=float(frozen[id0,k]['port_pre_alpha_db']);v=float(r['post_pre_alpha_db'])
                    assert abs(t-v)<1.e-5,(id0,t,v,k)
                obs[rid]=(r,z)
                raw.append(dict(**r,global_key=key))
            print('checked',tag,k,n,len(wave),flush=True)
    def optional(delta):return None if delta is None else float(delta)
    for row in angles:
        board=row['board'];i=int(row['source']);j=int(row['receiver']);pair=(board,i,j);m=meshes[-1]
        for core in ('receiver','source'):
            id0=(*pair,core);other='source'if core=='receiver'else'receiver'
            def get(k=m,n=28,f='all',v='both',cut=180,c=core):
                return obs[((*pair,c),k,n,f,v,cut)]
            def val(*args,field='post_db',**opts):return float(get(*args,**opts)[0][field])
            ref,z=get();p=val();pre=val(field='post_pre_alpha_db')
            history_keys=[(m,n)for n in (24,32)]if deep else[]
            trials=[get(k)[1]for k in meshes[:-1]]
            domain=[get(cut=x)[1]for x in (140,220)]
            maxdev=max(norm(z-u)for u in trials+domain)
            maxgrid=max(abs(np.diff([val(k)for k in meshes])))if len(meshes)>1 else None
            tail=max(abs(p-val(cut=x))for x in (140,220))
            rel_field=maxdev/norm(z)
            side=p-val(c=other);pressure=float(closest[pair]['signed_3mode_db'])
            changes=[abs(p-val(k,n))for k,n in history_keys]
            # History comparisons use a fixed h28w reference and both neighboring basis dimensions.
            hshift=max(changes)if deep else None
            passed=(deep and meshes=='MFU'and rel_field<=10.**(-.5) and maxgrid<=1. and tail<=1. and abs(side)<=1. and hshift<=1.)
            base=frozen[id0,m]
            record=dict(board=board,source=i,receiver=j,core=core,yaw_deg=row['nearest_yaw_deg'],gap_um=row['nearest_gap_um'],
               quadrature=m,support=meshes,modal_levels='24/28/32'if deep else'28',pressure_db=pressure,
               frozen_local_db=base['local_db'],frozen_pre_alpha_db=base['port_pre_alpha_db'],frozen_db=val(v='frozen'),
               evolving_pre_alpha_db=pre,evolving_db=p,evolving_fund_db=val(field='fund_db'),evolving_minus_pressure_db=p-pressure,
               axial_history_effect_db=p-val(v='frozen'),launch_only_effect_db=val(v='source')-val(v='frozen'),
               tail_only_effect_db=val(v='receiver')-val(v='frozen'),all_minus_same_family_db=p-val(f='family'),
               all_minus_odd_input_db=p-val(f='odd'),all_minus_fund_input_db=p-val(f='fund_input'),
               opposite_chart_db=val(c=other),own_minus_opposite_db=side,modal_sensitivity_db=hshift,
               M_db=val('M'),F_db=val('F')if 'F'in meshes else None,U_db=val('U')if 'U'in meshes else None,
               h24w_db=val(n=24)if deep else None,h32w_db=val(n=32)if deep else None,
               max_quadrature_change_db=maxgrid,max_window_change_db=tail,field_change_over_signal=rel_field,
               cancellation_ratio=ref['cancellation_ratio'],computed_10db_screen=(rel_field<=10.**(-.5)),
               all_internal_screens=passed,conditional_status=('PARTIALLY_VALIDATED'if passed else'UNCONVERGED'if deep else'UNRESOLVED'),
               physical_background_known=False,absolute_status='UNRESOLVED',absolute_valid=False)
            if pair in slabs:
                s=slabs[pair];v=float(s[('receiver'if core=='receiver'else'emitter')+'_pre_alpha_db'])
                record.update(bare_pre_alpha_db=v,curve_minus_bare_pre_alpha_db=pre-v,geometric_shift_pre_alpha_db=float(base['port_pre_alpha_db'])-v)
            if id0 in witness:
                record.update(earlier_panel_model_db=witness[id0],different_sampling_shift_db=p-witness[id0])
            full.append(record)
        A,B=full[-2:];assert A['core']=='receiver'and B['core']=='source'
        pivot.append(dict(board=board,source=i,receiver=j,priority=(i,j)in PRIORITY.get(board,[]),
            nominal_yaw_deg=row['nearest_yaw_deg'],widest_yaw_deg=row['peak_yaw_deg'],
            receiver_pre_alpha_db=A['evolving_pre_alpha_db'],source_pre_alpha_db=B['evolving_pre_alpha_db'],
            receiver_post_db=A['evolving_db'],source_post_db=B['evolving_db'],side_gap_db=abs(A['own_minus_opposite_db']),
            basis_max_db=max(A['modal_sensitivity_db'],B['modal_sensitivity_db'])if deep else None,
            both_charts_pass=A['all_internal_screens']and B['all_internal_screens'],absolute_valid=False))
    cwrite('geometry.csv',angles);cwrite('summary.csv',full);cwrite('history.csv',raw);cwrite('pivots.csv',pivot);cwrite('station_log.csv',mon)
    np.savez_compressed('amplitudes.npz',**stored)
    cwrite('sources.csv',manifest(files))
    items=[]
    for name in ('geometry.csv','summary.csv','history.csv','pivots.csv','station_log.csv','amplitudes.npz'):
        items.append(dict(board='all',section='real_structure',kind='evolving_curve_'+name.split('.')[0],name=name,
          units='complex amplitude, um, degrees, dB',scope='all nine scalar source and received mode combinations, explicit quadrature nodes',
          tier='evolving_guided_local_scalar',status='PARTIALLY_VALIDATED'if deep else'UNRESOLVED',
          notes='Local finite curved contacts, roles separate, signed axes, independent isolated propagation. No native absolute port transfer.'))
    jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(boards=tags,meshes=meshes,history_controls=deep,directed=len(pivot),chart_rows=len(full),
       raw_history_rows=len(raw),side_gap_gt_1db=sum(r['side_gap_db']>1.0 for r in pivot),
       passed_both_charts=sum(x['both_charts_pass']for x in pivot),max_gauge_check=max(r['maximum_demodulation_check']for r in diag),
       max_anchor_replay=max(r['max_anchor_error']or 0. for r in diag),
       frozen_agreement_tolerance_db=1.e-5,
       nominal_reference='h28w, radius taper ending 180 um, finest listed quadrature. Both surface integration roles stay separate.',
       caveat='The single connected nearest tube excludes radiation and additional disjoint neighborhoods. No physical noise floor or accepted absolute values.',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1].split(','),sys.argv[2],bool(int(sys.argv[3])))

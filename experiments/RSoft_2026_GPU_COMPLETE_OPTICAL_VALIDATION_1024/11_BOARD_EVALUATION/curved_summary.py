"""Independent finite curved-slab closure and omission tests, using prescribed isolated-mode continuations."""
from board_base import *
from history_xt import table
from numpy.linalg import norm
import numpy as np
def submit(name,levels='CMF'):
    return feed(name,[(name,'curved_summary.py',[levels],['checks.json','history.csv','controls.csv','convergence.csv','summary.csv',
         'operators.npz','sources.csv','catalog_items.json'],dict(lane='post',ram=285,priority=9.14,deps=['board_curved_faces_'+k for k in levels]))])
def key(r):
    return f"o{r['source']}_{r['receiver']}"+(''if r['piece']=='all'else'_p'+r['piece'])
def run(levels):
    files=[Path(__file__),HERE/'board_base.py',HERE/'curved_faces.py',HERE/'flux_fields.py']
    checks=[];history=[];convergence=[];summary=[];arrays={};prev=None
    controls=('begin','end','lateral','curvature','jump','bulk_source','bulk_receiver','balanced_source','balanced_receiver')
    for k in levels:
        d=JOB/f'curved_faces_{k}'
        c=jread(d/'checks.json');assert c['level']==k and c['min_receiver_margin_um']>0.
        data=table(d/'operators.npz');fields=cread(d/'balance.csv')
        refs={key(r):r for r in fields}
        unit=('checks.json','task.json','balance.csv','operators.npz','stations.csv','surfaces.csv','modes.csv')
        files.extend(d/f for f in unit)
        q,n,pad,order=c['config']
        info=dict(mesh=k,quadrature=q,longitudinal=n,outer_pad_um=pad,exterior_order=order,full_rows=c['cases'],subintervals=c['segments'],
             stations=c['nodes'],samples=c['sample_count'],join_match=c['max_jump_audit_relative'],operator_balance=c['max_balance_error'],
             modal_balance=c['max_readout_error'],straight_margin_um=c['min_receiver_margin_um'],absolute_valid=False)
        checks.append(info)
        for r in fields:
            prefix=key(r)
            M={name:data[prefix+'_'+name]for name in controls}
            E=M['end']-M['begin']+M['lateral']-M['bulk_source']+M['bulk_receiver']-M['curvature']-M['jump']
            den=max(norm(M[h],2)for h in controls[:-2])
            assert abs(norm(E,2)/den-float(r['relative_error']))<1.e-12
            header={name:r[name]for name in ('board','level','source','receiver','piece','begin_offset_um','end_offset_um')}
            omission=dict(without_face_terms=norm(M['bulk_source']-M['bulk_receiver']+M['curvature']+M['jump'],2)/den,
                without_bulk_curvature=norm(E+M['curvature'],2)/den,
                without_join_jump=norm(E+M['jump'],2)/den,
                without_lateral=norm(E-M['lateral'],2)/den)
            entry=dict(**r,**omission,scale=den)
            history.append(entry)
            if prev is not None:
                changes=[]
                for name,A in M.items():
                    B=prev[prefix+'_'+name];abs_err=norm(A-B,2)
                    rec=dict(**header,term=name,prior_tier=previous,absolute_shift=abs_err,normalized_by_peak_term=abs_err/den,
                        normalized_by_term=abs_err/norm(A,2)if norm(A,2)else None,absolute_valid=False)
                    left=r[name+'_pre_alpha_db'];right=old[prefix][name+'_pre_alpha_db']
                    rec['readout_delta_db']=float(left)-float(right)if left and right else None
                    convergence.append(rec);changes.append(abs_err/den)
                entry['largest_term_shift_normalized']=max(changes)
            else:entry['largest_term_shift_normalized']=None
            if k==levels[-1]and r['piece']=='all':
                summary.append(entry)
                for h,A in M.items():arrays[prefix+'_'+h]=A
        prev=data;previous=k;old=refs
    sets=[('controls.csv',checks),('history.csv',history),('summary.csv',summary),('convergence.csv',convergence)]
    for name,records in sets:cwrite(name,records)
    np.savez_compressed('operators.npz',**arrays);cwrite('sources.csv',manifest(files))
    evidence=[]
    for name in [v[0]for v in sets]+['operators.npz']:
        evidence.append(dict(board='O2',section='real_structure',kind='curved_faces_'+name.split('.')[0],name=name,
          units='complex amplitude, um and dB',scope='three finite true bends with a wholly straight partner, eight smooth subintervals',
          tier='finite_curved_scalar_identity',status='PARTIALLY_VALIDATED',
          notes='Prescribed isolated transported modes. Mathematical flux closure only. Distributed curvature residual and one-sided joins are not a physical transfer correction.'))
    jwrite('catalog_items.json',evidence)
    jwrite('checks.json',dict(cases=len(summary),levels=levels,final_level=levels[-1],
       max_operator_relative=checks[-1]['operator_balance'],max_readout_relative=checks[-1]['modal_balance'],
       max_final_join_match=checks[-1]['join_match'],maximum_term_change=max(r['largest_term_shift_normalized']for r in summary),
       least_straight_margin_um=min(x['straight_margin_um']for x in checks),
       normalization='Largest spectral norm among two end faces, two core terms, side flux, curvature residual and derivative jump. Terms remain separate.',
       omitted_case='No measured physical noise floor or full guided propagation. Pattern residual is a check on a mathematical ansatz.',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])

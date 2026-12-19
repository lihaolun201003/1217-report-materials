"""Compare frozen and evolving three-mode histories along selected nonparallel regions."""
from board_base import *
from collections import defaultdict
import numpy as np
from numpy.linalg import norm
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'angle_history.py',JOB/'angle_audit/summary.csv',JOB/'angular_geometry/sites.json']
    sites={x['site']:x for x in jread(files[-1])}
    allrows=[];cross=defaultdict(dict);changes=[];samples=[];waves={};error=0.
    for n in (24,28,32):
        d=JOB/f'angle_history{n}'
        assert jread(d/'task.json')['state']=='COMPLETED'
        files.extend(d/name for name in ('history.csv','samples.csv','fields.npz','checks.json'))
        rows=cread(d/'history.csv');samples.extend(cread(d/'samples.csv'))
        with np.load(d/'fields.npz') as z:
            for r in rows:
                x=sites[r['site']];y=z[r['key']];p=norm(y)**2
                assert p>0 and abs(db(p)-float(r['raw_db']))<1e-7
                if r['key']+'_increments' in z:
                    err=norm(z[r['key']+'_increments'].sum(axis=0)-y)
                    assert err<1.e-12;error=max(err,error)
                key=(x['board'],r['source'],r['receiver'],r['destination'],r['level'],r['mesh'],r['integration_core'],r['block'],
                     'L' if r['propagating_launch']=='True' else 'l','T' if r['propagating_tail']=='True' else 't')
                assert r['site'] not in cross[key]
                cross[key][r['site']]=y
                allrows.append(dict(**r,board=x['board'],angle_deg=x['angle_deg'],source_s_um=x['source_s_um'],receiver_s_um=x['receiver_s_um']))
    values={};out=[]
    for sign,parts in cross.items():
        board,src,dst,where,level,mesh,core,block,a,b=sign
        assert len(parts)==(1 if src=='530' else 2)
        v=np.array(list(parts.values()))
        y=v.sum(axis=0);p=norm(y)**2;q=norm(v)**2;phase=2*abs(np.vdot(v[0],v[1])) if len(v)==2 else 0.
        assert q-phase-1.e-18<=p<=q+phase+1e-18
        code='_'.join(sign);waves[code]=v
        rec=dict(board=board,source=src,receiver=dst,terminal='IN_to_OUT' if where=='out' else 'IN_to_IN',
           level=level,mesh=mesh,core=core,block=block,propagating_source=a=='L',propagating_receiver=b=='T',
           sites=list(parts),field_key=code,incoherent_db=db(q),coherent_db=db(p),site_interference_db=db(p/q),
           two_site_phase_min_db=db(max(0.,q-phase)),two_site_phase_max_db=db(q+phase),fund_db=db(abs(y[0])**2),
           nominal_port_valid=False,physical_status='UNRESOLVED')
        values[sign]=rec;out.append(rec)
    report=[]
    for sign,r in values.items():
        board,src,dst,where,level,mesh,core,block,a,b=sign
        if mesh!='U' or core!='receiver' or block!='all' or a+b!='LT' or level!='h28w':continue
        for anchor in ('receiver','source'):
            def v(model='h28w',resolution='U',band='all',profile='LT',side=anchor):
                return values[(board,src,dst,where,model,resolution,side,band,*tuple(profile))]['coherent_db']
            # Expanding both keys in a tuple supports Python 3.10.
            ref=v();m=v(resolution='M');f=v(resolution='F');frozen=v(profile='lt')
            width=abs(ref-v(side='source' if anchor=='receiver' else 'receiver'))
            drift=max(abs(ref-v(model=u)) for u in ('h24w','h32w'))
            edge=max(abs(ref-f),abs(f-m))
            rec=dict(board=board,source=src,receiver=dst,terminal=r['terminal'],core=anchor,nominal_model_db=ref,
               frozen_model_db=frozen,evolving_minus_frozen_db=ref-frozen,launch_only_shift_db=v(profile='Lt')-frozen,
               tail_only_shift_db=v(profile='lT')-frozen,all_minus_same_family_db=ref-v(band='same_family'),
               all_minus_odd_db=ref-v(band='odd_only'),M_db=m,F_db=f,U_db=ref,abs_core_difference_db=width,
               history_variation_db=drift,integration_variation_db=edge,
               local_status='UNCONVERGED' if max(width,drift,edge)>1. else 'PARTIALLY_VALIDATED',
               measured_background=False,nominal_port_status='UNRESOLVED')
            report.append(rec)
    cwrite('panel_record.csv',allrows);cwrite('samples.csv',samples);cwrite('coherent_sites.csv',out);cwrite('summary.csv',report)
    np.savez_compressed('site_fields.npz',**waves)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(regions=len(set(x['site']for x in allrows)),pairs=len(report)//2,panel_sets=len(allrows),
       pair_scenarios=len(out),coherent_replay_error=error,reference='frozen center vs staggered evaluation on each longitudinal panel',
       unmodeled='non-guided incident radiation in overlap, vector polarization, reflection, data-derived blank floor',
       caveat='530 angular region includes the preceding bend and windowed projection, not the exact same 6 mm as the native control',
       nominal_valid=False))
    jwrite('catalog_items.json',[dict(section='real_structure',kind='skew_'+n.split('.')[0],name=n,board='Z1778',
       units='dB, complex field, um',scope='530-to-666 OUT and 396-to-393 IN',tier='varying_history_first_order',
       notes='Angular overlap and evolving modal history. Distinct source-core and receiver-core projections. Diagnostics only.',
       status='UNCONVERGED')for n in ('summary.csv','coherent_sites.csv','site_fields.npz','samples.csv')])
if __name__=='__main__':main()

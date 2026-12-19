"""Numerical floor separates unstable cancellations from usable local-model tests."""
from board_base import *
from history_xt import table,mag
from collections import defaultdict
import numpy as np
from itertools import product
from angular_geometry import FRAME
from angular_operator import LEVELS,WINDOW
def ratio(x,y):
    return 10.*math.log10(x/y) if min(x,y)>0 else None
def check():
    files=[Path(__file__),HERE/'board_base.py',HERE/'angular_operator.py',HERE/'angular_geometry.py',FRAME/'sites.json']
    fields={};raw={};op={};norms={};calcs=[]
    levelset=('h28w','s28w','h24w','s24w','h32w','s32w')
    for lev,mode in product(LEVELS,('fast','slow')):
        p=JOB/f'angle_{lev}_{mode}'
        files.extend([p/'operators.npz',p/'response.csv',p/'diagnostic.csv',p/'checks.json'])
        z=table(p/'operators.npz')
        for r in cread(p/'response.csv'):
            key=r['site'],r['projection'],r['integration_core'],r['history'],lev,int(float(r['radial_cut_um']))
            assert key not in fields
            fields[key]=z[r['raw_field_key']];raw[key]=r
            assert abs(mag(fields[key])-float(r['raw_tail_power']))<1.e-40+1.e-8*mag(fields[key])
        for r in cread(p/'diagnostic.csv'):
            k=r['site'],r['projection'],r['integration_core'],lev,int(float(r['radial_cut_um']))
            op[k]=z[r['operator_key']]
            norms[k]=float(r['cancellation_ratio'])
    assert len(fields)==6*2*2*6*4*3
    primary=[];groups=defaultdict(list);combined=[]
    events=jread(FRAME/'sites.json')
    for e in events:
        name=e['site'];groups[e['board'],e['source'],e['receiver']].append(name)
        for dest,core,hist in product(('out','back'),('receiver','source'),levelset):
            k=name,dest,core,hist
            y={t:fields[(*k,t,180)] for t in LEVELS}
            p={t:mag(v) for t,v in y.items()};v=y['U'];value=p['U']
            m=raw[(*k,'U',180)]
            R=10**(float(m['absolute_integrand_stress_db'])/10.)
            d=[mag(v-fields[(*k,'U',z)]) for z in (140,220)]
            errors=[mag(v-y['F']),mag(y['F']-y['M']),*d,R*1.e-24]
            floor=max(errors)
            margin=ratio(value,floor)
            adj=[ratio(p[b],p[a]) for a,b in [('C','M'),('M','F'),('F','U')]]
            ok=margin is not None and margin>=10. and all(t is not None and abs(t)<=1 for t in adj[-2:])
            alt='source' if core=='receiver' else 'receiver'
            other=fields[name,dest,alt,hist,'U',180]
            change=ratio(value,mag(other))
            root=name,dest,core,'U',180
            tip=op[root];mirror=op[name,dest,alt,'U',180]
            num=dict(site=name,board=e['board'],source=e['source'],receiver=e['receiver'],destination=dest,integration_core=core,history=hist,
               angle_deg=e['angle_deg'],gap_um=e['nearest_um'],raw_C_db=db(p['C']),raw_M_db=db(p['M']),raw_F_db=db(p['F']),raw_U_db=db(value),
               M_minus_C_db=adj[0],F_minus_M_db=adj[1],U_minus_F_db=adj[2],sensitivity_floor_db=db(floor),
               raw_floor_margin_db=margin,numerically_screened=ok,
               conditional_db=db(value) if ok else None,integrating_core_change_db=change,
               op_relative_receiver_vs_source=np.linalg.norm(tip-mirror,2)/max(np.linalg.norm(tip,2),np.linalg.norm(mirror,2)),
               raw_operator_peak_db=db(np.linalg.norm(tip,2)**2),operator_cancellation_ratio=norms[root],
               reference_length_mm=m['path_reference_mm'],incident_odd_fraction=m['odd_fraction'],
               same_family_raw_tail_db=m['same_family_raw_tail_db'],cross_family_raw_tail_db=m['cross_family_raw_tail_db'],
               geometric_phase_ignored_tail_db=m['geometric_phase_ignored_tail_db'],absolute_integrand_stress_db=m['absolute_integrand_stress_db'],
               physical_status='UNRESOLVED',native_valid=False,phase_background_test=False)
            calcs.append(num)
    cwrite('per_site_sensitivity.csv',calcs)
    stats=[]
    for key,sites in groups.items():
        for dest,core,hist in product(('out','back'),('receiver','source'),levelset):
            data=[r for r in calcs if r['site'] in sites and r['integration_core']==core and r['history']==hist and r['destination']==dest]
            assert len(data)==len(sites)
            waves=lambda t,rad:np.array([fields[name,dest,core,hist,t,rad] for name in sites])
            u=waves('U',180);Y=u.sum(axis=0);p=mag(Y);unc=mag(u);stress=np.linalg.norm(u,axis=1).sum()**2
            err=max(mag(Y-waves(t,r).sum(axis=0)) for t,r in (('F',180),('M',180),('U',140),('U',220)))
            err=max(err,sum(10**(float(r['sensitivity_floor_db'])/20.) for r in data)**2)
            ok=all(r['numerically_screened'] for r in data) and p>=10*err
            assert p<=stress*(1.+1.e-7)
            combined.append(dict(board=key[0],source=key[1],receiver=key[2],sites=len(sites),destination=dest,
                   integration_core=core,history=hist,numerically_screened=ok,conditional_db=db(p) if ok else None,
                   raw_coherent_db=db(p),raw_incoherent_db=db(unc),raw_aligned_envelope_db=db(stress),
                   raw_control_error_db=db(err),raw_control_margin_db=ratio(p,err),physical_valid=False))
        for dest in ('out','back'):
            subset=[a for a in combined if (a['board'],a['source'],a['receiver'])==key and a['destination']==dest]
            vals={(a['integration_core'],a['history']):a for a in subset}
            a=vals['receiver','h28w'];b=vals['source','h28w']
            change=a['raw_coherent_db']-b['raw_coherent_db']
            diff=max(abs(vals[t,'h28w']['raw_coherent_db']-vals[t,l]['raw_coherent_db']) for t in ('receiver','source') for l in levelset)
            numerical=a['numerically_screened'] and b['numerically_screened']
            criterion='UNRESOLVED' if not numerical else ('PARTIALLY_VALIDATED' if abs(change)<=1 and diff<=1 else 'UNCONVERGED')
            stats.append(dict(board=key[0],source=key[1],receiver=key[2],sites=len(sites),destination=dest,
              receiver_core_screen_db=a['conditional_db'],source_core_screen_db=b['conditional_db'],
              receiver_minus_source_core_db=change if numerical else None,
              max_history_change_db=diff if numerical else None,numerical_status=criterion,
              receiver_core_margin_db=a['raw_control_margin_db'],source_core_margin_db=b['raw_control_margin_db'],
              raw_local_integral_has_carrier=True,unresolved_nominal_port_db=None,nominal_status='UNRESOLVED'))
    cwrite('conditional_pairs.csv',combined);cwrite('summary.csv',stats);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(events=6,directed_targets=5,raw_cases=len(fields),cases=len(stats),
       screened_history_count=sum(int(r['numerically_screened']) for r in combined),
       absolute_native=False,numerical_qualification='last two refinements within 1 dB, power exceeds phase/truncation stress by 10 dB',
       exclusions='independent input/exit sensitivity, complete open-boundary scattering, bend radiation and physical background remain untested'))
if __name__=='__main__':check()

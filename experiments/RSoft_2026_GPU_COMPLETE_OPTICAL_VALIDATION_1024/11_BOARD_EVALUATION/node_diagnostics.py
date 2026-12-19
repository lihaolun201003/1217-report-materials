"""Summarize support limits, separate internal error sources, and preserve strong, extreme and central examples."""
from board_base import *
import numpy as np
from numpy.linalg import norm
COVERAGE=JOB/'release_01/CROSSTALK_COVERAGE.csv'
def quantify(tags,grids,levels,rows,values,columns):
    meta={r['board']:r for r in cread(COVERAGE)}
    coverage=[];examples=[];hist=[];qual=[];sufficient=len(grids)>1 and len(levels)>1
    for tag in tags:
        v=values[tag];s=v['source'];d=v['receiver'];n=len(s)
        src=[r for r in rows if r['board']==tag and r['chart']=='source']
        dst=[r for r in rows if r['board']==tag and r['chart']=='receiver']
        assert n==len(src)==len(dst)
        assert all(a['source']==b['source']and a['receiver']==b['receiver']for a,b in zip(src,dst))
        keys=['window140','window220','role']
        if len(grids)>1:keys.append('mesh')
        if len(grids)>2:keys.append('coarse')
        keys+=['h'+str(h)for h in levels if h!=28]
        def collect(name):
            return np.array([[r[name]if r[name]is not None else np.inf for r in items]for items in (src,dst)],float)
        shift={key:np.max(abs(collect(key+'_minus_nominal_db')),axis=0)for key in keys}
        ratio={key:np.max(collect(key+'_field_fraction'),axis=0)for key in keys}
        critical=[key for key in keys if key not in ('coarse','role')]
        num=np.maximum.reduce([shift[key]for key in critical])
        numratio=np.maximum.reduce([ratio[key]for key in critical])
        amp={t:norm(v[t+'_all'],axis=1)for t in ('source','receiver')}
        absolute=norm(v['source_all']-v['receiver_all'],axis=1)
        strongest=np.maximum(amp['source'],amp['receiver'])
        relative=absolute/np.maximum(strongest,1.e-300)
        both=np.array([r['both_internal']for r in src])
        role=shift['role'];role_unresolved=(role>1.)|(ratio['role']>10.**(-.5))
        numerically_unresolved=(num>1.)|(numratio>10.**(-.5))
        if sufficient:assert np.array_equal(both,~(role_unresolved|numerically_unresolved))
        near=int(meta[tag]['geometric_near']);all_count=int(meta[tag]['ordered_off_diagonal'])
        cases=dict(all=np.ones(n,bool),co=np.array([r['exact_co']for r in src],bool))
        cases['other_nearest']=~cases['co']
        for case,mask in cases.items():
            if not mask.any():continue
            m=int(mask.sum())
            def count(b):return int(np.sum(b&mask))
            summary=dict(board=tag,subset=case,directed=m,active_receivers=len(set(d[mask])),all_off_diagonal=all_count,all_geometric_near=near,
                 fraction_off_diagonal=m/all_count,fraction_geometric_near=m/near,
                 role_gt1=count(role>1.),role_gt1_fraction=count(role>1.)/m,role_complex_difference_gt_sqrt01=count(ratio['role']>10.**(-.5)),
                 numerical_gt1=count(num>1.),numerical_gt1_fraction=count(num>1.)/m,
                 numerics_below_10db=count(numratio>10.**(-.5)),numerics_below_10db_fraction=count(numratio>10.**(-.5))/m,
                 numerics_or_aperture_failed=count(numerically_unresolved),role_only_failed=count(role_unresolved&~numerically_unresolved),
                 numerical_only_failed=count(numerically_unresolved&~role_unresolved),both_failed=count(numerically_unresolved&role_unresolved),
                 both_internal_pass=count(both)if sufficient else None,both_internal_fraction=count(both)/m if sufficient else None,
                 complete_internal_controls=sufficient,physical_background_measured=False,absolute_valid=False)
            for key in keys:
                x=shift[key][mask];f=x[np.isfinite(x)];g=ratio[key][mask]
                summary[key+'_gt1']=count(shift[key]>1.)
                hist.append(dict(board=tag,subset=case,condition=key,directed=m,finite_db=len(f),
                   over_one_db=int((x>1.).sum()),over_one_db_fraction=float(np.mean(x>1.)),
                   complex_difference_gt_sqrt01=int((g>10.**(-.5)).sum()),
                   median_abs_db=float(np.median(f))if len(f)else None,p95_abs_db=float(np.quantile(f,.95))if len(f)else None,
                   p99_abs_db=float(np.quantile(f,.99))if len(f)else None,largest_finite_abs_db=float(max(f))if len(f)else None,
                   absolute_valid=False))
            for chart in ('source','receiver'):
                p=amp[chart]**2;den=p[mask].sum()
                for group,sub in [('role_gt1',role>1.),('numerical_gt1',num>1.),('both_internal',both)]:
                    summary[chart+'_'+group+'_power_fraction']=float(p[mask&sub].sum()/den)if den and (group!='both_internal'or sufficient)else None
            coverage.append(summary)
        select={}
        def pick(label,x,allowed=None,median=False):
            f=np.isfinite(x);f=f if allowed is None else f&allowed
            ind=np.flatnonzero(f)
            if len(ind):
                where=np.argmin(abs(x[f]-np.median(x[f])))if median else np.argmax(x[f])
                select.setdefault(int(ind[where]),[]).append(label)
        pick('largest_role_db',role);pick('largest_role_amplitude',absolute);pick('median_role_db',role,median=True)
        byside=np.maximum.reduce([collect(name+'_field_fraction')for name in critical])
        absnum=np.max(byside*np.stack([amp['source'],amp['receiver']]),axis=0)
        pick('largest_numerical_db',num);pick('largest_numerical_amplitude',absnum);pick('median_numerical_db',num,median=True)
        pick('largest_passing',strongest,both)
        for name in critical:pick('largest_'+name+'_db',shift[name])
        for label,sig in cases.items():
            if label=='all':continue
            pick(label+'_largest_role_db',role,sig);pick(label+'_median_role_db',role,sig,True)
        for chart in ('source','receiver'):
            top=columns[tag,chart,'all']
            for suffix,kx,ky in [('pair_peak','source','receiver'),('port_peak','primary_source','victim')]:
                i=np.flatnonzero((s==top[kx])&(d==top[ky]));assert len(i)==1
                select.setdefault(int(i[0]),[]).append(chart+'_'+suffix)
        for i,r in enumerate(src):
            if r['is_priority']:select.setdefault(i,[]).append('designated')
        for j,why in sorted(select.items()):
            main=dict(board=tag,source=s[j],receiver=d[j],why='|'.join(why),co=bool(src[j]['exact_co']),
                angle_deg=src[j]['angle_deg'],gap_um=src[j]['nearest_um'],role_amplitude_change=absolute[j],max_numerical_amplitude_change=absnum[j],
                role_change_over_louder=relative[j],role_gap_db=role[j]if np.isfinite(role[j])else None,
                both_internal=bool(both[j]),absolute_valid=False)
            for role_name,source in [('source',src[j]),('receiver',dst[j])]:
                for field in ('all_db','port0_db','frozen_db','family_db','fund_input_db','odd_input_db','launch_only_db','suffix_only_db',
                        'numeric_margin_db','cancellation_ratio',*(name+'_minus_nominal_db'for name in critical)):
                    main[role_name+'_'+field]=source[field]
                V=v[role_name+'_all'][j];F=v[role_name+'_fund_input'][j];O=v[role_name+'_odd_input'][j]
                delta=norm(V-F-O);assert delta<1.e-13
                interference=2.*np.real(np.vdot(F,O))
                den=norm(F)**2+norm(O)**2
                main[role_name+'_incoherent_input_db']=db(den)
                main[role_name+'_interference_linear']=interference
                main[role_name+'_interference_shift_db']=db(norm(V)**2/den)if den else None
                for case in ('frozen','family','launch_only','suffix_only'):
                    num0=norm(v[role_name+'_'+case][j])
                    main[role_name+'_all_minus_'+case+'_db']=db((norm(V)/num0)**2)if num0 else None
            examples.append(main)
        for i,r in enumerate(src):
            qual.append(dict(board=tag,source=s[i],receiver=d[i],co=bool(cases['co'][i]),
                  role_delta_norm=absolute[i],role_relative_to_stronger=relative[i],source_norm=amp['source'][i],receiver_norm=amp['receiver'][i],
                  role_gap_db=role[i]if np.isfinite(role[i])else None,max_numerical_db=num[i]if np.isfinite(num[i])else None,
                  max_numerical_fraction=numratio[i]if np.isfinite(numratio[i])else None,
                  role_failed=bool(role_unresolved[i]),numerical_failed=bool(numerically_unresolved[i]),
                  both_internal=bool(both[i])if sufficient else None,absolute_valid=False))
    active=[r for r in coverage if r['subset']=='all'];n=sum(r['directed']for r in active)
    result=dict(directed=n,all_off_diagonal=sum(r['all_off_diagonal']for r in active),all_near=sum(r['all_geometric_near']for r in active))
    result['coverage_off_diagonal']=n/result['all_off_diagonal'];result['coverage_near']=n/result['all_near']
    for key in ('role_gt1','role_complex_difference_gt_sqrt01','numerical_gt1','numerics_below_10db',
                 'numerics_or_aperture_failed','role_only_failed','numerical_only_failed','both_failed','both_internal_pass'):
        count=sum(r[key]for r in active)if active[0][key]is not None else None
        result[key]=count;result[key+'_fraction']=count/n if count is not None else None
    result['qualification']='All omitted directions remain unresolved. Off-diagonal denominator is 1,047,552 per board. Pairwise maxima taken over both projection charts. Failure fractions can overlap.'
    return [('coverage',coverage),('differences',hist),('examples',examples),('diagnostics',qual)],result

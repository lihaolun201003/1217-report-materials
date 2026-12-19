"""Audit projected full-vector odd blocks and scalar incident/receiver histories on the measured sites."""
from board_base import *
import numpy as np
from numpy.linalg import norm
from collections import Counter,defaultdict
OLD=OLDXT/'modal/femsim/sections/conditional.csv'
CO=JOB/'sem_kernel/events.csv'
REVERSE=JOB/'counter_sem/wrong_terminal.csv'
SITES=JOB/'sections/events.csv'
SPECIAL=JOB/'sections/outside_domain.csv'
D=np.diag([1.,-1.,-1.,1.])
# This order fixes the nominal reporting mesh even when more probes are available.
TAGS={'axial':('pair50mw','pair50m','pair50'),'178':('co178MW','pair178m'),
      '312':('co312MW','co312M'),'323':('co323MW','co323M'),'367':('co367MW','co367M'),'counter':('oh_MW','oh_M')}
CONTRAST=[
 ('pair50','coAXW','window'),('coAXW','pair50mw','grid'),
 ('co312M','co312MW','window'),('co312W','co312MW','grid'),('pair50','pair50m','grid_and_window'),('pair50m','pair50mw','window'),('pair50m','a50_fine','grid'),
 ('a50_ord2','a50_ord2M','grid'),('pair50','a50_ord2','order_and_grid'),
 ('pair178m','co178MW','window'),('co178W','co178MW','grid'),
 ('co323C','co323M','grid'),('co323C','co323W','window'),('co323W','co323MW','grid'),('co323M','co323MW','window'),
 ('co367C','co367M','grid'),('co367C','co367W','window'),('co367W','co367MW','grid'),('co367M','co367MW','window'),
 ('oh_C','oh_CM','reflection'),('oh_C','oh_M','grid'),('oh_C','oh_W','window'),('oh_W','oh_MW','grid'),
 ('oh_M','oh_MW','window'),('oh_MW','oh_ML','window'),('oh_MW','oh_FW','grid'),('oh_ML','oh_FL','grid'),
 ('oh_FW','oh_FL','window')]
def typ(r):
    if r['reference']=='IN_to_IN':return 'counter'
    if abs(float(r['dx_um']))<1.e-6:return 'axial'
    routes={int(r['source']),int(r['other'])}
    for x in (178,312,323,367):
        if x in routes:return str(x)
    raise ValueError(routes)
def maybe(r,key):
    return None if r.get(key) in ('',None) else float(r[key])
def diff(a,b,key):
    v=maybe(a,key);w=maybe(b,key)
    return v-w if v is not None and w is not None else None
def jkey(r):return r['board'],r['event'],r['level']
def replay(d,files,co,counter,geo):
    required=['checks.json','diagnostics.csv','hybrid.csv','sections.csv','operators.npz','task.json','modes.csv']
    assert jread(d/'task.json')['state']=='COMPLETED'
    files.extend(d/k for k in required)
    diag={(r['case'],r['family']):r for r in cread(d/'diagnostics.csv')}
    nc={(r['case'],*jkey(r),r['family']):r for r in cread(d/'sections.csv')}
    inp=cread(d/'hybrid.csv');out=[]
    with np.load(d/'operators.npz')as z:
        cache={}
        for name in set(r['case'] for r in inp):
            p=name+'_odd_'
            cache[name]=tuple(z[p+k]for k in ('P','Q','delta'))
        for r in inp:
            code=r['case'];key=r['operator_key'];L=float(r['length_um']);s=int(r['source']);v=int(r['other'])
            idx=jkey(r);g=geo[idx[:2]]
            assert (g['source'],g['receiver'])==(str(s),str(v))
            assert all(abs(float(r[t])-float(g[t]))<1e-7 for t in ['length_um','dx_um','dy_um'])
            P,Q,delta=cache[code]
            V=np.column_stack([P,Q]);U=V.T@(np.exp(1j*L*delta)[:,None]*V)
            unit=norm(U.conj().T@U-np.eye(8),2);reciprocity=norm(U-U.T,2)
            A=U[4:,:4]
            if r['orientation']=='reciprocal':A=A.T
            if r['orientation']=='reflected':A=D@A.T@D
            f=z[key+'_incident'];suffix=z[key+'_suffix']
            local=A@np.kron(np.eye(2),f[1:,None])
            R=np.kron(np.eye(2),suffix[:,1:])*10.**(-.005*float(r['path_mm'])/20.)
            M=R@local
            eA=norm(A-z[key+'_C']);eM=norm(M-z[key+'_output'])
            sec=nc[(code,*idx,'odd')];ff=nc[(code,*idx,'fund')];q=diag[code,'odd']
            assert max(unit,reciprocity,eA,eM)<1.e-9
            assert float(q['sz_relative_l2'])<1.e-3 and float(q['gram_defect'])<.01 and float(q['min_spatial_overlap'])>.9
            if sec['best_section_db']:assert abs(float(sec['best_section_db'])-db(norm(A,2)**2))<1.e-5
            if r['rx_max_db']:assert abs(float(r['rx_max_db'])-db(norm(M,2)**2))<1.e-5
            if r['reference']=='IN_to_IN':
                h=counter[r['source'],r['level']];sv=float(h['section_odd_db']);hv=float(h['back_to_input_odd_only_db'])
                assert h['other']==r['other'] and h['nominal_output_valid']=='False'
            else:
                h=co[idx];sv=float(h['pure_odd_axis_section_db']);hv=float(h['rx_from_incident_odd_db'])
                assert h['receiver']==r['other']
            a=maybe(sec,'best_section_db');b=maybe(r,'rx_max_db')
            out.append(dict(**r,group=typ(r),source_hash=g.get('source_hash'),receiver_hash=g.get('receiver_hash'),
               native_operator=(d/'operators.npz').relative_to(NEW).as_posix(),site_best_odd_db=a,site_odd_print_floor_db=sec['print_floor_db'],
               site_odd_print_margin_db=sec['print_margin_db'],site_odd_print_pass=sec['above_display_by_10dB']=='True',
               site_fund_db=maybe(ff,'best_section_db'),site_fund_print_floor_db=ff['print_floor_db'],
               site_fund_display_resolved=ff['display_resolved']=='True',site_fund_status='UNRESOLVED',
               sem_site_best_odd_db=sv,sem_rx_odd_db=hv,site_minus_sem_db=a-sv if a is not None else None,
               rx_minus_sem_db=b-hv if b is not None else None,unitary_residual=unit,reciprocity_residual=reciprocity,
               direct_operator_error=eA,rx_replay_error=eM,metric_sensitivity_db=diff(r,dict(rx_max_db=r['rx_metric_variant_max_db']),'rx_max_db'),
               sz_relative_l2=q['sz_relative_l2'],power_gram_defect=q['gram_defect'],min_overlap=q['min_spatial_overlap'],
               background_tested=False,endpoint_status='UNRESOLVED'))
    return out
def historical(rows,files):
    history=cread(OLD);files.append(OLD)
    for r in history:
        d=RAWOLD/r['raw']
        assert sha(d/'execution.json')==r['run_sha'] and sha(d/'out.nef')==r['nef_sha']
        files.extend([d/'execution.json',d/'out.nef'])
    rows0={(r['case'],*jkey(r)):r for r in rows if r['source_version']=='V3_native_archive'}
    checks=[]
    for x in rows:
        if x['source_version']!='2026_native_run' or x['level']!='h28w':continue
        if x['case'] in ('pair50','pair50m'):
            p='axial_C' if x['case']=='pair50' else 'axial_M'
            y=rows0[(p,*jkey(x))]
            assert all(abs(float(y[k])-float(x[k]))<1.e-6 for k in ('dx_um','dy_um','length_um','grid_um','pad_um'))
            candidates=[(p,y['site_best_odd_db'],y['site_max_db'],y['rx_max_db'],y['nef_sha256'],y['record_sha256'])]
        elif x['group'] in ('178','323','367'):
            candidates=[]
            for h in history:
                if (h['board'],h['source'],h['victim'])!=(x['board'],x['source'],x['other']):continue
                if any(abs(float(h[a])-float(x[b]))>1.e-6 for a,b in [('h_um','grid_um'),('pad_um','pad_um'),('dx_um','dx_um'),('dy_um','dy_um'),('length_um','length_um')]):continue
                candidates.append((h['case'],h['best_db'],h['local_max_db'],h['after_max_db'],h['nef_sha'],h['run_sha']))
        else:continue
        for p,a,b,c,nef,log in candidates:
            checks.append(dict(board=x['board'],event=x['event'],source=x['source'],receiver=x['other'],case=x['case'],prior=p,
                 grid_um=x['grid_um'],pad_um=x['pad_um'],L_um=x['length_um'],dx_um=x['dx_um'],dy_um=x['dy_um'],
                 old_nef_sha=nef,old_log_sha=log,current_nef_sha=x['nef_sha256'],current_log_sha=x['record_sha256'],
                 same_nef_file=nef==x['nef_sha256'],old_best_db=a,current_best_db=x['site_best_odd_db'],
                 delta_pure_odd_db=float(x['site_best_odd_db'])-float(a),delta_mixed_site_db=float(x['site_max_db'])-float(b),
                 delta_mixed_rx_db=float(x['rx_max_db'])-float(c),validated_absolute=False))
    cwrite('same_condition_v3.csv',checks)
    return checks
def analyze(rows):
    grouped=defaultdict(dict);q=[]
    for x in rows:grouped[x['case']][jkey(x)]=x
    for first,second,test in CONTRAST:
        if first not in grouped or second not in grouped:continue
        x=grouped[first];y=grouped[second]
        assert set(x)==set(y)
        for key,a in x.items():
            b=y[key]
            if test=='grid':assert a['pad_um']==b['pad_um'] and a['grid_um']!=b['grid_um']
            if test=='window':assert a['grid_um']==b['grid_um']and a['pad_um']!=b['pad_um']
            rec=dict(board=a['board'],event=a['event'],level=a['level'],source=a['source'],receiver=a['other'],reference=a['reference'],
                 first=first,second=second,test=test,first_h_um=a['grid_um'],second_h_um=b['grid_um'],first_pad_um=a['pad_um'],second_pad_um=b['pad_um'])
            for col in ('site_best_odd_db','site_max_db','rx_max_db','rx_min_db','rx_x_db','rx_y_db','rx_incoherent_xy_db','rx_guided_fundamental_port_db'):
                v=diff(b,a,col);rec['delta_'+col]=v;rec['within_1_'+col]=abs(v)<=1. if v is not None else False
            rec['measured_background_pass']=False;rec['full_convergence_certified']=False
            q.append(rec)
    cwrite('mesh_and_domain.csv',q)
    h=[]
    for group,cs in TAGS.items():
        if group=='312' and not any(c in grouped for c in cs):continue
        target=next(v for v in cs if v in grouped)
        for key,r in grouped[target].items():
            if r['level']!='h28w':continue
            related=[u for u in q if (u['board'],u['event'],u['level'])==key and target in (u['first'],u['second'])]
            meta=dict(group=group,selected_case=target,common_MW=target==cs[0],board=r['board'],event=r['event'],source=r['source'],
               receiver=r['other'],reference=r['reference'],length_um=r['length_um'],h_um=r['grid_um'],pad_um=r['pad_um'],
               section_best_odd_db=r['site_best_odd_db'],mixed_local_max_db=r['site_max_db'],mixed_max_db=r['rx_max_db'],
               mixed_min_db=r['rx_min_db'],mixed_unpol_db=r['rx_incoherent_xy_db'],mixed_fund_db=r['rx_guided_fundamental_port_db'],
               sem_odd_db=r['sem_rx_odd_db'],mixed_minus_sem_db=r['rx_minus_sem_db'],site_minus_sem_db=r['site_minus_sem_db'],
               site_fund_status=r['site_fund_status'],display_margin_db=r['rx_best_print_margin_db'],
               display_margin_ge10=r['rx_above_display_by_10dB']=='True',measured_background_pass=False)
            for field in ('site_best_odd_db','site_max_db','rx_max_db','rx_min_db','rx_incoherent_xy_db'):
                ok=True
                for test in ('grid','window'):
                    alt=[abs(u['delta_'+field]) for u in related if u['test']==test and u['delta_'+field] is not None]
                    peak=max(alt) if alt else None
                    meta['max_'+test+'_'+field]=peak
                    ok=ok and peak is not None and peak<=1.
                meta['grid_window_pass_'+field]=ok
            meta['physical_status']='UNRESOLVED';meta['absolute_valid']=False
            h.append(meta)
    cwrite('selected_sites.csv',h)
    summaries=[]
    for case,v in sorted(grouped.items()):
        r=next(iter(v.values()))
        one=[x for x in v.values() if x['level']=='h28w']
        summaries.append(dict(case=case,version=r['source_version'],group=r['group'],reference=r['reference'],grid_um=r['grid_um'],
           pad_um=r['pad_um'],dx_um=r['native_dx_um'],dy_um=r['native_dy_um'],directed_sites=len(one),all_levels=len(v),
           display_fund_resolved=sum(x['site_fund_display_resolved']for x in one),display_odd_ge10=sum(x['site_odd_print_pass']for x in one),
           max_metric_delta_db=max(abs(x['metric_sensitivity_db'])for x in one if x['metric_sensitivity_db']is not None),
           max_replay_error=max(x['rx_replay_error']for x in one),max_gram_defect=max(float(x['power_gram_defect'])for x in one),
           max_site_minus_sem_abs_db=max(abs(x['site_minus_sem_db'])for x in one if x['site_minus_sem_db']is not None),
           max_rx_minus_sem_abs_db=max(abs(x['rx_minus_sem_db'])for x in one if x['rx_minus_sem_db']is not None),
           absolute_valid=False))
    cwrite('case_summary.csv',summaries)
    return h,q
def matrices(sites):
    summary=[];items=[]
    for tag in BOARDS:
        data={}; subset=[x for x in sites if x['board']==tag]
        for side in ['IN_to_OUT','IN_to_IN']:
            rows=[x for x in subset if x['reference']==side];valid=np.zeros((1024,1024),bool);indices=np.zeros((1024,1024),np.int32)
            pure=np.full((1024,1024),np.nan);hi=pure.copy();un=pure.copy();lo=pure.copy();good=valid.copy();disp=good.copy()
            for r in rows:
                i,j=int(r['source'])-1,int(r['receiver'])-1
                assert i!=j and not valid[i,j]
                valid[i,j]=True;indices[i,j]=int(r['event'])
                for key,dst in [('section_best_odd_db',pure),('mixed_max_db',hi),('mixed_unpol_db',un),('mixed_min_db',lo)]:
                    if maybe(r,key)is not None:dst[i,j]=10.**(float(r[key])/10.)
                good[i,j]=r['grid_window_pass_rx_max_db'];disp[i,j]=r['display_margin_ge10']
            assert np.all(np.isnan(hi[~valid]))
            corr=np.isfinite(hi)&np.isfinite(un)&np.isfinite(lo)
            assert np.all((hi[corr]>=un[corr]*(1.-1.e-10)) & (un[corr]>=lo[corr]*(1.-1.e-10)))
            for k,v in [('eligible',valid),('event_1based',indices),('odd_section_peak',pure),('hybrid_pol_max',hi),
                ('hybrid_pol_min',lo),('hybrid_equal_incoherent',un),('pol_max_grid_window_1db',good),('pol_max_display_margin_10db',disp)]:
                data[side+'_'+k]=v
            item=dict(board=tag,reference=side,sites=int(valid.sum()),numerical_1db_both=int(good.sum()),
               above_display_10db=int(disp.sum()),both=int((good&disp).sum()),absolute_valid=False)
            if np.any(corr):
                i,j=np.unravel_index(np.nanargmax(hi),hi.shape)
                item.update(source=int(i+1),other=int(j+1),conditional_max_db=db(hi[i,j]),conditional_max_equal_pol_db=db(np.nanmax(un)),
                   conditional_mean_equal_pol_db=db(np.nanmean(un)),maximum_pure_section_db=db(np.nanmax(pure)))
            summary.append(item)
        data.update(route_ids=np.arange(1,1025),absolute_valid=np.zeros((1024,1024),bool),absolute_power=np.full((1024,1024),np.nan))
        name=tag+'_vector.npz'
        np.savez_compressed(name,**data)
        items.append(dict(section='mode_conversion',kind='vector_site_matrix',name=name,board=tag,
           units='linear power, bool, event id',scope='conditional h28w projected odd section',tier='native_vector_cross_section_scalar_history',
           notes='IN_to_IN is the opposite end. No vector bend propagation. A display margin is not a blank control.',status='PARTIALLY_VALIDATED'))
    cwrite('boards.csv',summary)
    return items
def main(cases):
    files=[Path(__file__),HERE/'fem_sections.py',HERE/'board_base.py',CO,REVERSE,SITES,SPECIAL]
    co={jkey(r):r for r in cread(CO)}
    counter={(r['source'],r['level']):r for r in cread(REVERSE)}
    geo={(r['board'],r['event']):r for r in (cread(SITES)+cread(SPECIAL))}
    rows=[]
    for d in ['axial_arch']+['apply_'+c for c in cases]:
        print(d,flush=True);rows.extend(replay(JOB/d,files,co,counter,geo))
    cwrite('projected_sites.csv',rows)
    old=historical(rows,files)
    chosen,checks=analyze(rows)
    assert len(chosen)==168+2*int('co312M' in cases or 'co312MW' in cases) and len(set((x['board'],x['source'],x['receiver'],x['reference']) for x in chosen))==len(chosen)
    items=matrices(chosen)
    for name in ('projected_sites','same_condition_v3','selected_sites','case_summary','mesh_and_domain','boards'):
        items.append(dict(section='mode_conversion',kind='vector_'+name,name=name+'.csv',board='all',
           units='dB, um, linear power',scope='measured sections with true scalar histories',tier='native_vector_cross_section_scalar_history',
           notes='0.25 um, 28 um pad preferred. See common_MW for matched coverage. Nominal IN-to-IN is distinct from IN-to-OUT.',status='PARTIALLY_VALIDATED'))
    jwrite('catalog_items.json',items)
    cwrite('sources.csv',manifest(files))
    report=dict(native_2026_cases=len(cases),projected_sites_levels=len(rows),unique_sites=len(chosen),
        co_sites=sum(x['reference']=='IN_to_OUT' for x in chosen),counter_sites=sum(x['reference']=='IN_to_IN' for x in chosen),
        historical_matches=len(old),max_legacy_site_delta_db=max(abs(r['delta_pure_odd_db']) for r in old),
        max_legacy_rx_delta_db=max(abs(r['delta_mixed_rx_db'])for r in old),parameter_contrasts=len(checks),one_factor_checks=sum(r['test'] in ('grid','window')for r in checks),
        common_MW=sum(x['common_MW']for x in chosen),grid_window_screen_mixed=sum(x['grid_window_pass_rx_max_db']for x in chosen),
        grid_window_screen_odd=sum(x['grid_window_pass_site_best_odd_db']for x in chosen),
        max_rx_replay_error=max(x['rx_replay_error']for x in rows),max_unitarity_residual=max(x['unitary_residual']for x in rows),
        max_reciprocity_residual=max(x['reciprocity_residual'] for x in rows),
        background_measured=False,full_vector_bends=False,physical_endpoints=0,absolute_valid=False,
        selection='nearest matched .25/28 cross section, or named fallback, with h28w history. Never selected by magnitude.')
    jwrite('checks.json',report);print(report)
if __name__=='__main__':main(sys.argv[1:])

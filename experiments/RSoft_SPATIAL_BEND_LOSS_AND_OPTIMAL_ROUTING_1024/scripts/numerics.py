"""Evaluate convergence and numerical envelopes before any board optimization."""
from recipes import *
from postbeam import NR,CV,ME
from sweep import SW,devices
from itertools import chain
import argparse

GRID=['C','M','F','U','X','Z']
TESTS=['wide','tbc','pml','pml5','pml75','pmlWide','ftbc','ports','shift','dz025','R','adi','direct22','repeat','law149','law151','lead50','tight','semiX','semiY']
FIELDS=['C','M','F','U','dx','ds','box','cap','lead','nref','linear']
EPS=.005
def table(path):
    if not path.exists():return {}
    rows=cread(path)
    by={(a['id'],a['tier']):a for a in rows}
    assert len(by)==len(rows)
    return by

def interval(center,values,radius):
    assert values and np.isfinite(values).all()
    lo=min([center-radius,*values]);hi=max([center+radius,*values])
    # A lower physical bound on a known passive term. Never a fill for a missing term.
    return max(0.,lo) if center>=0 else lo,hi

def classify(f,h,t,label):
    q=f.get((h,t))
    return float(q[label]) if q and q.get(label) else None
def compare_all(require=True):
    items=jread(G/'centerlines.json')
    beam=table(NR/'beam_pairs.csv');fft=table(NR/'scalar_pairs.csv');old=table(NR/'legacy_launch_pairs.csv')
    gradient=CV/'gradient_law/loss_check.csv'
    curves={v['id']:v for v in cread(gradient)} if gradient.exists() else {}
    if require:assert len(curves)==6
    pri={r['id'] for r in cread(G/'occurrences.csv') if r['board'] in ('Z1778','Z2177')}|{h for h in items if h.startswith('D')}
    assert len(pri)==49
    scopes=api.SCOPES
    out=[]; controls=[]
    if require:
        p=CV/'catalogue'
        spec=jread(p/'protocol.json')
        assert sha(p/'selection.csv')==spec['selection_sha256']
        selection={r['id']:r['expanded_plan'] for r in cread(p/'selection.csv')}
        assert items.keys()==selection.keys()
        for a in spec['spec']['jobs']:
            if not a['ref']:assert (a['id'],a['tier']) in beam,(a['id'],a['tier'])
    names={k:v['kind'] for k,v in items.items()}
    names.update({f'V{h}':'vertical_anchor' for h in [*range(50,451,50),700]})
    names.update({f'P{a}':'planar_anchor' for a in [2,5,15,45,90]})
    for h,kind in names.items():
        h0=h in pri
        for scope in scopes:
            col=scope+'_db'; val=lambda t:classify(beam,h,t,col); alt=lambda t:classify(fft,h,t,col)
            primary=[t for t in GRID if val(t) is not None]
            if require:
                assert val('M') is not None and val('F') is not None,(h,primary)
                assert alt('F') is not None
                need=selection.get(h,'CMFU')
                assert set(primary)>=set(need),(h,need,primary)
            if not primary:continue
            fine=primary[-1];center=val(fine)
            def gap(fn,a,b):
                return abs(fn(a)-fn(b)) if fn(a) is not None and fn(b) is not None else None
            last=gap(val,primary[-2],fine) if len(primary)>=2 else None
            dmf=gap(val,'M','F')
            projection=max(abs(float(beam[h,t]['normalized_shape_'+scope+'_db'])) for t in primary)
            plane=max(float(beam[h,t]['monitor_shift_'+scope+'_db']) for t in primary)
            violation=max(max(float(beam[h,t]['max_power_excess']),float(beam[h,t]['peak_window'])-1) for t in primary)
            assert all(float(beam[h,t]['input_fund'])>.9999 for t in primary)
            # Single-factor checks vs the same nominal source. A worst observed
            # excursion is a stress width, not a confidence interval.
            nearby={t:val(t) for t in TESTS if val(t) is not None}
            if h in curves:
                g=curves[h]
                assert abs(float(g['constant_'+col])-val('M'))<1.e-10
                nearby['law_product']=float(g['product_'+col])
            for t,v in nearby.items():
                ref='wide' if t=='pmlWide' else 'U' if t=='R' and val('U') is not None else 'F' if t=='dz025' and val('F') is not None else 'M'
                if val(ref) is None:continue
                controls.append(dict(id=h,scope=scope,comparison=t,reference=ref,observed_db=v,baseline_db=val(ref),difference_db=v-val(ref)))
            metering=max(projection,plane)
            cross=abs(center-alt('F')) if alt('F') is not None else None
            # Common C is a coarse diagnostic, not used as an upper bound.
            compare=[val(t) for t in primary if t!='C']+list(nearby.values())+[alt(t) for t in ['F','U'] if alt(t) is not None]
            if not compare:compare=[center]
            adjacent=max(dmf or 0.,gap(val,'F','U') or 0.,gap(val,'U','X') or 0.,last or 0.)
            width=max(metering,adjacent,.0005)
            lo,hi=interval(center,compare,width)
            matched_tests=max([abs(val(t)-val('wide' if t=='pmlWide' else 'M')) for t in ('wide','tbc','pml','pml5','pml75','pmlWide','ftbc','ports','shift','repeat') if t in nearby and val('wide' if t=='pmlWide' else 'M') is not None]+[metering])
            comparable=all(t in primary for t in ['C','M','F','U'])
            if center<=0 or center<=metering:state='unresolved'
            elif violation>5.e-4:state='unconverged'
            elif adjacent>EPS or matched_tests>EPS:state='unconverged'
            elif comparable and dmf<=EPS and last<=EPS:state='converged_tested_grids'
            else:state='candidate'
            out.append(dict(id=h,kind=kind,scope=scope,priority=h0,adopted_tier=fine,value_db=center,lower_db=lo,upper_db=hi,
                 status=state,abs_last_step_db=last,max_adjacent_post_C_db=(adjacent if dmf is not None else None),MF_abs_db=dmf,FU_abs_db=gap(val,'F','U'),UX_abs_db=gap(val,'U','X'),XZ_abs_db=gap(val,'X','Z'),
                 max_projection_shape_db=projection,max_output_plane_span_db=plane,max_power_excess=violation,
                 n_extra_controls=len(nearby),max_same_grid_control_db=matched_tests,
                 bpm_law_product_db=nearby.get('law_product'),
                 fft_cross_difference_db=cross,fft_MF_abs_db=gap(alt,'M','F'),fft_FU_abs_db=gap(alt,'F','U'),
                 flag_cross_solver=bool(cross is not None and cross>EPS),
                 old_launch_M_db=classify(old,h,'M',col),**{'bpm_'+t+'_db':val(t) for t in GRID+TESTS},
                 **{'scalar_'+t+'_db':alt(t) for t in FIELDS}))
    cwrite(ROOT/'numerical_convergence.csv',out)
    cwrite(CV/'single_factor_checks.csv',controls)
    summary=[]
    for group,ids in [('Z1778',{r['id'] for r in cread(G/'occurrences.csv') if r['board']=='Z1778'}),
                      ('paired_D',set(k for k in items if k.startswith('D'))),
                      ('priority',pri),('real',set(k for k in items if not k.startswith('D'))),('including_controls',set(items))]:
        for scope in scopes:
            rows=[r for r in out if r['id'] in ids and r['scope']==scope]
            if not rows:continue
            q=dict(group=group,scope=scope,count=len(rows),expected=len(ids),states=dict(Counter(r['status'] for r in rows)))
            for key in ['MF_abs_db','FU_abs_db','UX_abs_db','XZ_abs_db','max_projection_shape_db','max_output_plane_span_db','fft_cross_difference_db']:
                ys=[r[key] for r in rows if r[key] is not None]
                if ys:q.update({key+'_n':len(ys),key+'_within_target':int(sum(y<=EPS for y in ys)),key+'_max':max(ys),key+'_median':np.median(ys)})
            summary.append(q)
    cwrite(CV/'coverage_by_group.csv',summary)
    print('rows',len(out),'priority',Counter(a['status'] for a in out if a['priority'] and a['scope']=='fund'))
    if out:pair_report(out,beam,items,require)
    return out

def pair_report(out,beam,geometry,require):
    group=cread(G/'matched_endpoints.csv');by={(q['id'],q['scope']):q for q in out}
    cases=[];mechanism=[]
    for r in group:
        a=r['control_id'];b=r['new_id']
        for sc in api.SCOPES:
            if (a,sc) not in by or (b,sc) not in by:continue
            u=by[a,sc];v=by[b,sc]
            both=[t for t in GRID if u['bpm_'+t+'_db'] is not None and v['bpm_'+t+'_db'] is not None]
            if not both:continue
            t=both[-1];col='bpm_'+t+'_db'
            excess=v[col]-u[col]
            prop=(float(r['new_length_mm'])-float(r['control_length_mm']))*.005
            common=[v['bpm_'+tt+'_db']-u['bpm_'+tt+'_db'] for tt in both if tt!='C']
            band=[v['lower_db']-u['upper_db'],v['upper_db']-u['lower_db']]
            cases.append(dict(route_id=int(r['route_id']),scope=sc,kind=geometry[b]['kind'],new_id=b,control_id=a,
                tier=t,control_db=u[col],new_db=v[col],delta_db=excess,control_length_mm=r['control_length_mm'],
                new_length_mm=r['new_length_mm'],delta_propagation_db=prop,delta_total_db=excess+prop,
                control_state=u['status'],new_state=v['status'],min_same_tier_delta=min(common,default=None),max_same_tier_delta=max(common,default=None),
                independent_box_min_db=band[0],independent_box_max_db=band[1],box_sign='lower' if band[1]<0 else 'higher' if band[0]>0 else 'overlap',
                **{tt+'_delta_db':v['bpm_'+tt+'_db']-u['bpm_'+tt+'_db'] for tt in both}))
    for h,part in geometry.items():
        if (h,'fund') not in by:continue
        f=by[h,'fund'];g=by[h,'guided']
        assert f['adopted_tier']==g['adopted_tier']
        tier=f['adopted_tier'];s=beam[h,tier]
        mechanism.append(dict(id=h,kind=part['kind'],tier=tier,length_mm=part['stats']['length_mm'],propagation_db=s['propagation_db'],
                    fund_db=f['value_db'],guided_db=g['value_db'],modal_redistribution_db=f['value_db']-g['value_db'],
                    loss_window_db=s['window_db'],guided_minus_window_db=g['value_db']-float(s['window_db']),
                    peak_odd=s['peak_odd'],peak_s_um=s['peak_s_um'],end_oddx=s['end_oddX'],end_oddy=s['end_oddY'],
                    end_guided=s['end_guided'],end_window=s['end_window'],end_nonbasis=s['end_nonbasis'],
                    measured_mode_balance_excess=s['max_power_excess']))
    if require:assert len(cases)==22 and len(mechanism)==184
    if cases:cwrite(NR/'paired_replacements.csv',cases)
    if mechanism:cwrite(ME/'energy_partition.csv',mechanism)
def sweep_table():
    beam=table(NR/'beam_pairs.csv');db=devices()
    rows=[];pair=[]
    for i,r in db.items():
        nominal='sweep' if (i,'sweep') in beam else 'adaptive'
        b=beam[i,nominal];check=beam.get((i,'sweepF'))
        assert float(b['input_fund'])>.9999
        rows.append(dict(id=i,pair=r['pair'],family=r['family'],dataset=nominal,
              theta_deg=r['theta'],height_um=r['height'],radius_mm=r['R'],slope_max=r['stats']['max_abs_slope'],
              ratio=r['peak_to_through_angle_ratio'],run_mm=r['run_mm'],stub_mm=r['stub_mm'],endpoint_gap_mm=r['endpoint_gap_mm'],
              length_mm=r['stats']['length_mm'],propagation_db=float(b['propagation_db']),fund_db=float(b['fund_db']),
              guided_db=float(b['guided_db']),window_db=float(b['window_db']),peak_odd=float(b['peak_odd']),
              verification_F_fund_db=check['fund_db'] if check else None,verification_F_guided_db=check['guided_db'] if check else None,
              control='canonical' if r['pair']==uid([r['theta'],r['height'],r['R'],{}])[:12] else 'slope_control',
              monitor_sha256=b['monitor_sha256']))
    for k in sorted({x['pair'] for x in rows}):
        a,b=sorted((q for q in rows if q['pair']==k),key=lambda q:q['family'])
        assert (a['family'],b['family'])==('E','F') and a['endpoint_gap_mm']<1e-8
        pair.append(dict(pair=k,theta_deg=a['theta_deg'],height_um=a['height_um'],radius_mm=a['radius_mm'],dataset=a['dataset'],
                   group=a['control'],E_id=a['id'],F_id=b['id'],ratio=b['ratio'],run_mm=b['run_mm'],
                   E_fund_db=a['fund_db'],F_fund_db=b['fund_db'],E_guided_db=a['guided_db'],F_guided_db=b['guided_db'],
                   F_minus_E_fund_db=b['fund_db']-a['fund_db'],F_minus_E_guided_db=b['guided_db']-a['guided_db'],
                   F_minus_E_total_fund_db=b['fund_db']-a['fund_db']+b['propagation_db']-a['propagation_db']))
    cwrite(SW/'native_sweep.csv',rows);cwrite(SW/'paired_sweep.csv',pair)
    print('controlled sweep',len(rows),'cases',len(pair),'matched pairs')
if __name__=='__main__':
    if '--sweep' in sys.argv:sweep_table()
    else:compare_all('--partial' not in sys.argv)


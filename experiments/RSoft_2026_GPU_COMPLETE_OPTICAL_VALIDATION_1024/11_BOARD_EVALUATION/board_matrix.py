"""Generate one board's masks, evidence-separated directed matrices and risk decompositions."""
from board_base import *
from history_xt import table
from collections import defaultdict,Counter
from reprice import write_gz,stream
import numpy as np
N=1024
NPAIRS=N*(N-1)
S=JOB/'sem_kernel'
LEG=OLDXT/'modal/local_margins.csv'
PROBES=OLDXT/'native_local_probes.csv'
H=JOB/'transfer28'
A=JOB/'axial_arch'
PRIMARY='h28w'
def power(x):return 10**(float(x)/10.)
def blank():return np.full((N,N),np.nan)
def add(x):return int(x)+1
def assert_db(a,b):
    assert abs(db(a)-float(b))<1.e-7,(db(a),b)
def get(c,k):return c[k]
def inputs(tag):
    P=JOB/('pressure_'+tag)
    f=P/'scenario.npz';summary=P/'summary.csv'
    if tag in ('Z1778','Z2177'):
        f=OLDXT/f'modal/exposure/{tag}_integrated.npz';summary=P/'legacy_reused.csv'
    return P,f,summary
def pressure(tag,G,files):
    P,f,summary=inputs(tag)
    files.extend([P/'status.json',P/'checks.csv',f,summary])
    stat=jread(P/'status.json')
    assert stat['numerical_panel_overlap'] and stat['n_physical_accepted']==0
    raw=table(f)
    assert float(raw['step_um'])==.5
    ok=raw['mask' if 'mask' in raw else 'scenario_mask'].astype(bool)
    assert not ok.diagonal().any()
    assert np.array_equal(ok,~(np.eye(N,dtype=bool)|(G['crossing_count']>0)))
    ref=[r for r in cread(summary) if float(r['step_um'])==.5]
    assert len(ref)==5
    tab={float(r['odd_fraction']):r for r in ref}
    mats={}
    for fam in ('fund','odd'):
        for scope in ('lower','upper'):
            k=fam+'_'+scope
            x=raw[k]
            assert x.shape==(N,N) and np.array_equal(np.isfinite(x),ok) and np.all(x[ok]>0.)
            mats['stress_'+k+'_power']=x
    F=mats['stress_fund_upper_power'];O=mats['stress_odd_upper_power']
    P1=.99*F+.01*O
    mats.update(stress_mask=ok,stress_1pct_power=P1)
    assert np.all(F[ok]<=O[ok])
    receiver=np.nansum(P1,axis=0)
    assert_db(receiver.max(),tab[.01]['inbound_max_db'])
    assert_db(np.nanmax(P1),tab[.01]['pair_max_db'])
    # Linear interpolation is between pure-family powers in one assumed population.
    # Crossing pairs are removed before summation. Empty subsets remain NaN.
    U=np.nansum(F,axis=0);V=np.nansum(O,axis=0);front=[]
    for target in (-30,-40,-50,-60,-70,-80):
        lim=power(target)
        frac=np.maximum((lim-U)/(V-U),0.)
        i=int(np.argmin(frac))
        feasible=bool(frac[i]<=1.)
        front.append(dict(board=tag,target_db=target,stress_only=True,subset_missing_cross_pairs=NPAIRS-int(ok.sum()),
            threshold_reachable=feasible,first_rx=i+1 if feasible else None,
            min_odd_fraction_at_any_rx=frac[i] if feasible else None,
            n_hits_at_0=int((U>=lim).sum()),n_hits_at_1pct=int((receiver>=lim).sum()),
            n_hits_at_100pct=int((V>=lim).sum()),physical_bound=False))
    cwrite('odd_thresholds.csv',front);cwrite('pressure.csv',ref)
    return mats,tab
def native_local(tag,files):
    files.extend([LEG,PROBES])
    output=blank();floor=blank();screen=np.zeros((N,N),bool);measure=[]
    for r in cread(LEG):
        if r['board']!=tag:continue
        assert r['full_pair_valid']=='False'
        i=int(r['source'])-1;j=int(r['receiver'])-1
        if r['location']=='output' and r['tier']=='F':
            output[i,j]=power(r['active_db']);floor[i,j]=power(r['floor_db']);screen[i,j]=r['local_pass']=='True'
        measure.append(dict(board=tag,source=i+1,receiver=j+1,source_table='local_margins.csv',tier=r['tier'],
            station=r['location'],active_db=r['active_db'],blank_db=r['blank_db'],floor_db=r['floor_db'],
            margin_db=r['contrast_db'],local_pass=r['local_pass'],full_pair_valid=False))
    for r in cread(PROBES):
        if r['board']!=tag:continue
        assert r['route_absolute_xt_db']==''
        measure.append(dict(board=tag,source=r['source'],receiver=r['other'],source_table='native_local_probes.csv',
           tier=r['normalization'],station=r['port_scope'],active_db=r['projected_active_db'],blank_db=r['projected_blank_db'],
           floor_db=r['floor_db'],margin_db=r['contrast_to_floor_db'],local_pass=r['local_pass'],full_pair_valid=False))
    cwrite('local_native.csv',measure,['board','source','receiver','source_table','tier','station','active_db','blank_db',
         'floor_db','margin_db','local_pass','full_pair_valid'])
    return dict(local_native_F_output_power=output,local_native_F_floor_power=floor,local_native_observed=np.isfinite(output),
       local_native_output_screen=screen),measure
def hybrid(tag,files):
    # One reported entry per ordered pair: largest one-section response at matching .25 µm section deck.
    # Nominally opposite guides are excluded regardless of the projected modal splitting.
    files.extend([A/'hybrid.csv',H/'hybrid_polarization.csv'])
    eligible=[];out=blank();which=np.zeros((N,N),np.uint16)
    for p in [A/'hybrid.csv',H/'hybrid_polarization.csv']:
        for r in cread(p):
            if r['board']!=tag or r['level']!=PRIMARY or float(r['grid_um'])!=.25:continue
            if p.parent==A:
                if r['rx_best_print_resolved']!='True':continue
                j=int(r['other'])-1;val=r['rx_max_db']
            else:
                if r['case'].endswith('_MW'):continue
                j=int(r['receiver'])-1;val=r['after_max_db']
            i=int(r['source'])-1
            if not val:continue
            eligible.append(dict(board=tag,source=i+1,receiver=j+1,event=r['event'],section=r['case'],
                       grid_um=r['grid_um'],pad_um=r['pad_um'],power_db=val,
                       basis='archived_native_odd_modes_plus_scalar_h28w_history',nominal_absolute=False))
            if np.isnan(out[i,j]) or power(val)>out[i,j]:
                out[i,j]=power(val);which[i,j]=int(r['event'])
    cwrite('hybrid_sites.csv',eligible,['board','source','receiver','event','section','grid_um','pad_um','power_db','basis','nominal_absolute'])
    return dict(hybrid_odd_peak_site_power=out,hybrid_odd_mask=np.isfinite(out),hybrid_odd_event=which)
def partial(tag,G,files):
    data={};stats=[]
    for folder,name in ((S,'sem'),(H,'green')):
        p=folder/f'{tag}_partial.npz'
        files.extend([p,folder/'summary.csv',folder/'receivers.csv',folder/'pairs.csv'])
        q=table(p);mask=q['partial_mask']
        assert np.all(mask==mask.T) and not mask.diagonal().any() and np.all(~mask|G['near_100um'])
        if 'co_theory_mask' in data:assert np.array_equal(mask,data['co_theory_mask'])
        data['co_theory_mask']=mask
        for col,kind in [('co_guided_complex_sum_power','guided'),('co_fund_complex_sum_power','fund'),
                     ('co_incoherent_sections_power','independent_sections'),('co_unknown_section_phase_stress','aligned_sections')]:
            x=q[col]
            assert np.array_equal(np.isfinite(x),mask) and np.min(x[mask])>0.
            data['co_'+name+'_'+kind+'_power']=x
            s=np.nansum(x,axis=0);g=mask.any(axis=0);v=x[mask];w=s[g]
            i,j=np.unravel_index(np.nanargmax(x),x.shape)
            u=int(np.argmax(s));main=int(np.nanargmax(x[:,u]))
            stats.append(dict(board=tag,kernel=name,level=PRIMARY,kind=kind,co_theory_only=True,physical_pair_valid=False,
                 directed_pairs=len(v),receivers=len(w),pair_max_db=db(v.max()),pair_mean_db=db(v.mean()),
                 pair_p95_db=db(np.quantile(v,.95)),pair_p99_db=db(np.quantile(v,.99)),source=add(i),receiver=add(j),
                 rx_max_db=db(w.max()),rx_mean_db=db(w.mean()),rx_p95_db=db(np.quantile(w,.95)),rx_p99_db=db(np.quantile(w,.99)),
                 peak_rx=add(u),strongest_at_peak_rx=add(main),dominant_share=x[main,u]/s[u]))
    cwrite('partial_stats.csv',stats)
    refs={}
    for p in ('receivers.csv','summary.csv'):
        src=[r for r in cread(S/p) if r['board']==tag and r['level']==PRIMARY]
        refs[p]=src
    assert len(refs['summary.csv'])==1
    r=refs['summary.csv'][0]
    assert abs(stats[0]['rx_max_db']-float(r['partial_max_inbound_db']))<1.e-8
    assert abs(stats[0]['pair_max_db']-float(r['pair_max_db']))<1.e-8
    return data,{int(x['receiver']):x for x in refs['receivers.csv']},r
def co_convergence(tag,files):
    src=[S/'pairs.csv',S/'sensitivity_by_pair.csv'];files.extend(src)
    levels=defaultdict(dict);difference={}
    for r in cread(src[0]):
        if r['board']!=tag:continue
        levels[int(r['source']),int(r['receiver'])][r['level']]=float(r['guided_db'])
    for r in cread(src[1]):
        if r['board']==tag and r['level']=='h28w':
            difference[int(r['source']),int(r['receiver'])]=float(r['sem_minus_green_db'])
    rows=[];screen=np.zeros((N,N),bool)
    for (s,v),ds in levels.items():
        a=abs(ds['h28w']-ds['h24w']);b=abs(ds['s28w']-ds['s24w']);c=abs(ds['h28w']-ds['s28w'])
        d=abs(difference[s,v])
        extras=([abs(ds['h32w']-ds['h28w']),abs(ds['s32w']-ds['s28w']),abs(ds['h32w']-ds['s32w'])] if 'h32w' in ds else [])
        val=max([a,b,c,d]+extras)
        screen[s-1,v-1]=val<=1.
        rows.append(dict(board=tag,source=s,receiver=v,**{k:ds.get(k) for k in ['h24w','h28w','h32w','s24w','s28w','s32w']},
               h_basis_abs_db=a,s_basis_abs_db=b,longitudinal_abs_db=c,other_kernel_abs_db=d,
               n32_abs_db=max(extras) if extras else None,largest_abs_change_db=val,within_1db=val<=1.,
               background_10db_test=None,absolute_validation=False))
    cwrite('theory_sensitivity.csv',rows)
    return screen
def grouped(tag,X,C):
    """Partition by the nearest geometric witness. No decomposition of the optical mechanism."""
    stress=X['stress_1pct_power'];near=X['near_100um'];classes=C['principal_class'];label=C['class_names']
    co=X['co_sem_guided_power'];planes=C['plane_heights_mm']
    layer=C['source_layer_rank'];adj=np.abs(layer.astype(int)-layer.T)
    ii,jj=np.nonzero(near)
    groupings={'nearest_class':classes[ii,jj].astype(int),
          'layer_delta':np.where((layer[ii,jj]==0)|(layer[jj,ii]==0),-1,adj[ii,jj]),
          'layer_pair':layer[ii,jj].astype(int)*32+layer[jj,ii]}
    footprint=[]
    for category,codes in groupings.items():
        sort=np.argsort(codes,kind='stable');typ,ind,counts=np.unique(codes[sort],return_index=True,return_counts=True)
        for c,first,n in zip(typ,ind,counts):
            pos=sort[first:first+n];i=ii[pos];j=jj[pos]
            if category=='nearest_class':cl=str(label[c])
            elif category=='layer_delta':cl='continuous_height' if c<0 else str(c)
            else:cl=f'{c//32}->{c%32}'
            data=dict(board=tag,attribution=category,group=cl,near_pairs=int(n),
              crossing_pairs=int(np.count_nonzero(X['crossing_count'][i,j])),
              stress_count=0,stress_sum_linear=None,stress_pair_peak_db=None,stress_rx_peak_db=None,
              stress_source=None,stress_receiver=None,co_count=0,co_sum_linear=None,co_pair_peak_db=None,
              co_rx_peak_db=None,co_source=None,co_receiver=None)
            for prefix,y in [('stress',stress),('co',co)]:
                p=y[i,j];valid=np.isfinite(p);t=int(valid.sum())
                if t:
                    pk=int(np.nanargmax(p));s=np.bincount(j[valid],weights=p[valid],minlength=N)
                    data.update({prefix+'_count':t,prefix+'_sum_linear':s.sum(),prefix+'_pair_peak_db':db(p[pk]),
                         prefix+'_rx_peak_db':db(s.max()),prefix+'_source':add(i[pk]),prefix+'_receiver':add(j[pk])})
            footprint.append(data)
    for key in groupings:
        vals=[r for r in footprint if r['attribution']==key]
        for p,x in [('stress',stress),('co',co)]:
            assert sum(r[p+'_count'] for r in vals)==int(np.isfinite(x[near]).sum())
            assert abs(sum(r[p+'_sum_linear'] or 0 for r in vals)/np.nansum(x[near])-1)<1e-8
    cwrite('contributions.csv',footprint)
def receiver_stats(tag,X,C,rx,files):
    P=X['stress_1pct_power'];pm=X['stress_mask'];m=X['near_100um'];co=X['co_sem_guided_power'];cm=X['co_theory_mask']
    bills=JOB/'loss_v3b/v3_per_route.csv.gz';files.append(bills)
    cost={int(r['route_id']):r for r in stream(bills) if r['board']==tag and r['scope']=='fund'}
    names=C['class_names']
    rows=[];links=[]
    for j in range(N):
        i=int(np.nanargmax(P[:,j]));which=rx.get(j+1,{})
        a=pm[:,j];p=P[:,j];s=p[a].sum();near=m[:,j]&a
        assert np.isfinite(s) and s>0
        r=cost[j+1]
        if which:assert_db(np.nansum(co[:,j]),which['incoherent_inputs_db'])
        else:assert not np.isfinite(co[:,j]).any()
        rows.append(dict(board=tag,receiver=j+1,absolute_valid=False,absolute_rx_db=None,
            near_sources=int(m[:,j].sum()),crossing_sources=int((X['crossing_count'][:,j]>0).sum()),
            v3_fund_loss_db=r['total_db'],route_hash=r['route_hash'],crossing_cost_db=r['crossing_db'],length_mm=r['length_mm'],
            stress_sources=int(a.sum()),stress_1pct_rx_db=db(s),stress_1pct_main_source=add(i),
            stress_1pct_main_db=db(P[i,j]),stress_1pct_main_fraction=P[i,j]/s,
            stress_1pct_main_class=names[C['principal_class'][i,j]],stress_1pct_near_rx_db=db(p[near].sum()),
            stress_1pct_far_rx_db=db(p[a&~near].sum()),stress_aligned_magnitude_db=db(np.sqrt(p[a]).sum()**2),
            stress_fund_rx_db=db(np.nansum(X['stress_fund_upper_power'][:,j])),
            stress_allodd_rx_db=db(np.nansum(X['stress_odd_upper_power'][:,j])),
            co_partial_sources=int(cm[:,j].sum()),co_missing_sources=int(N-1-cm[:,j].sum()),
            co_rx_db=which.get('incoherent_inputs_db'),co_fund_rx_db=which.get('incoherent_fund_db'),
            co_top_source=which.get('strongest'),co_same_source_equal_phase_db=which.get('common_phase_inputs_db'),
            co_phase_pressure_db=which.get('aligned_section_and_input_magnitudes_db'),
            co_independent_sites_db=which.get('incoherent_sections_and_inputs_db')))
        for g,k in [('stress_1pct',P),('co_sem_guided',co)]:
            selected=np.flatnonzero(np.isfinite(k[:,j]))
            if not len(selected):continue
            strongest=selected[np.argsort(-k[selected,j],kind='stable')[:3]]
            for rank,sr in enumerate(strongest,1):
                links.append(dict(board=tag,subset=g,receiver=j+1,rank=rank,source=add(sr),power=k[sr,j],db=db(k[sr,j]),
                     geometry=names[C['principal_class'][sr,j]],relative_share=k[sr,j]/np.nansum(k[:,j]),
                     nearest_witness_index=C['nearest_witness_index'][sr,j],source_layer_rank=C['source_layer_rank'][sr,j],
                     receiver_layer_rank=C['source_layer_rank'][j,sr],gap_hi_um=X['gap_hi_um'][sr,j],physical_valid=False))
    cwrite('receivers.csv',rows);write_gz('dominant_sources.csv.gz',links)
def main(tag):
    geo=JOB/f'geo_{tag}';cl=JOB/f'class_{tag}'
    files=[Path(__file__),HERE/'board_base.py',HERE/'history_xt.py',HERE/'reprice.py',BOARDS[tag],
        geo/'geometry.npz',geo/'summary.json',cl/'classes.npz',cl/'checks.json',cl/'layers.csv']
    G=table(geo/'geometry.npz');C=table(cl/'classes.npz');identity=sha(BOARDS[tag])
    assert jread(geo/'summary.json')['geometry_sha256']==identity
    assert np.array_equal(G['route_ids'],np.arange(1,N+1))
    primary,rx,co=partial(tag,G,files);stress,tab=pressure(tag,G,files)
    local,observations=native_local(tag,files);hyb=hybrid(tag,files)
    comparison=co_convergence(tag,files)
    absolute=np.zeros((N,N),bool)
    U=~np.eye(N,dtype=bool)
    X={**G,'absolute_native_guided_power':blank(),'absolute_native_fund_power':blank(),
       'absolute_native_valid':absolute,'unresolved_native_mask':U,
       'physical_engineering_estimate_power':blank(),'physical_engineering_valid':absolute,
       **local,**primary,**hyb,**stress,'co_theory_1db_sensitivity_screen':comparison,
       'nearest_witness_class':C['principal_class'],'all_class_bits':C['all_class_bits'],
       'source_layer_rank':C['source_layer_rank'],'class_names':C['class_names'],
       'plane_heights_mm':C['plane_heights_mm'],'geometry_sha256':np.array(identity)}
    assert np.all(~comparison|X['co_theory_mask'])
    assert np.all(~X['hybrid_odd_mask']|X['co_theory_mask'])
    assert np.all(~X['local_native_observed']|G['near_100um'])
    assert np.array_equal(X['near_100um'],X['nearest_witness_class']>0)
    assert not np.isfinite(X['absolute_native_guided_power']).any()
    for name,value in X.items():
        if name.endswith('_power'):assert not np.isfinite(value.diagonal()).any()
    grouped(tag,X,C);receiver_stats(tag,X,C,rx,files)
    tablefile=f'{tag}_directed.npz'
    np.savez_compressed(tablefile,**X)
    with np.load(tablefile,allow_pickle=False) as verify:
        assert set(verify.files)==set(X)
        for name,data in X.items():
            restored=verify[name]
            assert np.array_equal(data,restored,equal_nan=True) if data.dtype.kind in 'fc' else np.array_equal(data,restored)
    n=lambda v:int(np.count_nonzero(X[v]))
    cwrite('coverage.csv',[dict(board=tag,routes=N,ordered_off_diagonal=NPAIRS,
       geometric_near=n('near_100um'),geometric_far=NPAIRS-n('near_100um'),crossing_pairs=n('crossing_count'),
       parallel_co_pairs=n('coprop_count'),parallel_counter_pairs=n('counter_count'),
       native_local_observations=len(observations),native_local_pairs=len({(r['source'],r['receiver']) for r in observations}),
       native_local_F_output_pairs=n('local_native_observed'),native_local_F_screen_pairs=n('local_native_output_screen'),
       partial_co_theory=n('co_theory_mask'),co_within_1db_sensitivity=n('co_theory_1db_sensitivity_screen'),
       unmodeled_by_co=NPAIRS-n('co_theory_mask'),co_directed_events=co['total_shared_sites'],
       co_receivers=co['rx_count'],hybrid_local_odd_pairs=n('hybrid_odd_mask'),
       stress_only_pairs=n('stress_mask'),stress_missing_pairs=NPAIRS-n('stress_mask'),
       engineering_absolute_estimates=0,native_absolute_valid=0,native_unresolved=NPAIRS,
       full_board_valid=False,layout_sha256=identity,matrix=f'jobs/matrix_{tag}/{tablefile}',matrix_sha256=sha(tablefile))])
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(tag=tag,matrix=tablefile,columns=len(X),compressed_bytes=Path(tablefile).stat().st_size,
      linear_power=True,directed_source_row=True,one_based_route_ids=True,distinct_reference_planes=True,
      signed_phase_outputs='../sem_kernel/operators.npz',counter_port_separate='../../jobs/counter_sem/wrong_terminal.csv',
      absolute_valid=False,legacy_exposure_reused=tag in ('Z1778','Z2177')))
if __name__=='__main__':main(sys.argv[1])

"""Local and directional evidence for 3D neighbours. Unit = µm for geometry,
mm for tabulated lengths, dimensionless power, 10log10(P) for transfer."""
from sources import *
from scipy.optimize import brentq
import cpu_read
from hotspots import choose
import board as bd
def nativeread(complete=True):
    a,b=cpu_read.collect(complete)
    a.extend(cpu_read.beam_pair('G4_%d_F'%ev) for ev,_,_ in choose())
    book={}
    for q in a+b:book.update(q['files'])
    pairs=pd.DataFrame([v['pair'] for v in a])
    singles=pd.DataFrame([r for v in a for r in v['individual']])
    fem=pd.DataFrame([r for v in b for r in v['rows']])
    require(not pairs.duplicated(['label']).any() and len(pairs)*2==len(singles),'matched uniqueness')
    for row in pairs.itertuples():
        sub=singles[singles.label==row.label]
        require(set(sub.live)=={True,False} and len(sub)==2,'match')
        require(bool(row.local_screen)==bool(row.launch_valid and row.margin_db>=10 and abs(row.delta_qr_db)<=1 and row.tail_span_db<=1),'BeamPROP gate')
    return pairs,singles,fem,book
def spacing():
    r=src('radial','abs(d-50)<.00001').iloc[0]
    k0=r.max_k0*1000.;k1=r.max_kodd*1000.
    # Separate worst orientations for the two incoherent families.
    def powers(L):return np.sin(k0*L)**2,np.sin(k1*L)**2
    def calc(L,f):
        a,b=powers(L)
        return (1-f)*a+f*b
    check=src('threshold')
    check['power_recalc_db']=dba(calc(check.max_length_mm,check.odd_fraction))
    check['error_db']=abs(check.power_recalc_db-check.scenario_50um_db)
    require(check.error_db.max()<1e-7,'independent 50 um envelope replay')
    Lmax=check.max_length_mm.max()
    require(max(k0,k1)*Lmax<np.pi/2,'first lobe')
    lim=[]
    for x in check.itertuples():
        L=x.max_length_mm;f=x.odd_fraction;threshold=lin(x.target_dB)
        a,b=powers(L);bound=(threshold-a)/(b-a)
        llim=brentq(lambda z:calc(z,f)-threshold,0,Lmax) if calc(Lmax,f)>=threshold else None
        lim.append(dict(distance_um=50.,length_mm=L,odd_fraction=f,target_db=x.target_dB,pred_db=x.power_recalc_db,
             max_odd_at_length=min(bound,1.) if bound>=0 else None,all_fractions_meet=bound>=1,no_fraction_meets=bound<0,
             max_length_mm_in_range=llim,length_limit_exceeds_range=llim is None,range_mm=Lmax,model_pass=x.power_recalc_db<=x.target_dB,
             minimum_spacing_um=x.spacing_model_um,spacing_status=x.classification,formula_check_db=x.error_db))
    return pd.DataFrame(lim)
def same_and_parallel(book):
    proc=json.loads(tracked(PROJ/'experiments/zero_crossing_1024/result/process_rules.json',book))
    rules={k:proc[k] for k in ['schema','mode','min_layer_pitch_mm','min_3d_clearance_mm','same_layer_2d_clearance_mm','different_physical_planes','same_layer_2d_rules']}
    co=src('local_section')
    x=co.kxx_um_inv.to_numpy();y=co.kyy_um_inv.to_numpy();b=co.kxy_um_inv.to_numpy()
    k=.5*(abs(x+y)+np.hypot(x-y,2*b))
    require(np.allclose(k,co.kmax_odd_um_inv,rtol=1e-7,atol=1e-20),'odd-block singular values')
    a=np.sin(co.k0_um_inv*co.length_um)**2;o=np.sin(k*co.length_um)**2
    co['is_same_height']=abs(co.dy_um)<.001
    co['gap_um']=np.hypot(co.dx_um,co.dy_um)
    co['fund_ind_db']=dba(a);co['strong_odd_ind_db']=dba(o)
    co['f1_ind_db']=dba(.99*a+.01*o)
    co['terminals']=np.where(co.sense=='co','SECTION_FORWARD','SECTION_TO_INPUT')
    # Same-layer 2-D centre separations of the actual directed straight sections.
    stats=[]
    for k in FOCUS:
        M=src('parallel_'+k)
        for level in ('same','different'):
            L=M[(abs(M.dy_um)<.001)==(level=='same')]
            for v in [1,-1]:
                a=L[L.sense==v]
                if not len(a):continue
                z=a.loc[a.gap_um.idxmin()];w=a.loc[a.length_mm.idxmax()]
                stats.append(dict(board=k,layer=level,sense='co' if v==1 else 'counter',n=len(a),min_gap_um=z.gap_um,
                   min_i=z.i,min_j=z.j,min_length_mm=z.length_mm,max_length_mm=w.length_mm,long_i=w.i,long_j=w.j,long_gap_um=w.gap_um))
    return co,pd.DataFrame(stats),[rules]
def pairs_real():
    p=src('priority_release')
    h=src('priority')
    keys=['board','source','receiver']
    fields=keys+['piece_i','piece_j','nearest_angle_deg','source_primitive','receiver_primitive','source_xyz_mm','receiver_xyz_mm','source_tangent','receiver_tangent']
    z=p.merge(h[fields],on=keys,validate='1:1')
    require(len(z)==len(p),'all priority geometry')
    keep=[c for c in z.columns if not c.startswith(('stress_','native_absolute'))]
    z=z[keep].copy()
    # The old report used the Green kernel for stress. Query SEM and its separate mask afresh.
    V=[]
    for k,g in z.groupby('board'):
        with np.load(DBDIR/(k+'.npz'),allow_pickle=False) as Q:
            sub=bd.pair_indices(g);vv={}
            for name,key in [('trace_s','trace_s_power'),('trace_r','trace_r_power'),('co','co_sem_guided_power'),
                             ('stress_fund','sem_fund_power'),('stress_1pct','sem_1pct_power'),('stress_odd','sem_odd_power'),
                             ('absolute_native','native_absolute_power'),('absolute_model','model_absolute_power')]:
                vv[name+'_db']=dba(Q[key][sub])
            for key in ['trace_joint_mask','co_checked_mask','sem_mask','native_absolute_valid','model_absolute_valid']:
                vv[key]=Q[key][sub]
            require(np.allclose(vv['co_db'],g.co_partial_sem_db.astype(float),equal_nan=True,atol=1e-7),'co input')
            V.append(g.assign(**vv))
    z=pd.concat(V).sort_index()
    z['in_focus']=[(a,b) in [(178,391),(323,197),(367,196),(196,367),(387,396),(396,387),(741,713)] for a,b in zip(z.source,z.receiver)]
    z['counter_terminal']=np.where(z.sense=='counter','IN_TO_IN',None)
    return z
def tails():
    bp=src('native_2020')
    independent=src('beam_open')
    out=[]
    for (tag,s,r),t in bp.groupby(['board','source','victim']):
        d=independent[(independent.board==tag)&(independent.source==s)&(independent.victim==r)]
        z=t[t.tier=='F'].iloc[0];y=d[d.tier=='F'].iloc[0];mw=d[d.tier=='MW'].iloc[0]
        spread=np.ptp(t.end_db);ff=np.ptp(d.output_db)
        grid=max(abs(z.end_db-t[t.tier=='M'].iloc[0].end_db),abs(y.output_db-d[d.tier=='M'].iloc[0].output_db))
        diff=z.end_db-y.output_db
        out.append(dict(board=tag,source=s,receiver=r,terminal='SECTION_TO_OUTPUT',native_f_common_db=z.common_db,ind_f_common_db=y.local_db,
           native_f_terminal_db=z.end_db,ind_f_terminal_db=y.output_db,fft_mw_db=mw.output_db,
           blank_f_db=z.end_off_db,margin_f_db=z.terminal_margin_db,margin_5750_db=z.sample_575_margin_db,ind_max_blank_after_5mm_db=y.max_blank_after_5mm_db,
           native_span_db=spread,ind_span_db=ff,cross_solver_delta_db=diff,last_step_abs_db=grid,
           stable_both=bool(max(grid,spread,ff,abs(diff))<=1 and min(z.terminal_margin_db,z.sample_575_margin_db)>=10)))
    return pd.DataFrame(out)
def slice_catalog(beams,fem,parallel,tails0):
    """Observations and model screens for the five requested real pairs plus controls.
    Local gates are intentionally specific. SVD display tests are flags, not mesh tests."""
    out=[]
    def add(board,source,receiver,solver,tag,stage,launch,signal,floor,margin,screen,details,**kw):
        out.append(dict(board=board,source=source,receiver=receiver,solver=solver,case_key=tag,stage=stage,launch=launch,
                   raw_db=signal,background_db=floor,margin_db=margin,local_screen=screen,screened_local_db=signal if screen else None,
                   interpretation=details,**kw))
    for a in beams.itertuples():
        z='交叉局部' if a.kind=='curved_crossing' else '升降邻近弧段' if a.kind=='ramp_curve' else '平行段'
        gap=50. if a.kind=='same_layer' else 50.19018 if a.kind=='offset_parallel' else None
        if a.kind in ('ramp_curve','offset_parallel'):
            d=src('priority',"board=? and source=? and receiver=?",(a.board,int(a.source),int(a.receiver)))
            gap=d.iloc[0].gap_um
        add(a.board,a.source,a.receiver,'BeamPROP',a.label,z,a.launch,a.active_db,a.observed_floor_db,a.margin_db,bool(a.local_screen),
            '末端空白、沿程末段波动和复场投影检验，单档局部值',length_mm=a.L_um*.001,blank_db=a.blank_db,gap_um=gap,
            h_um=a.h,step_um=a.dz,tier=a.tier)
    for a in fem.itertuples():
        add(a.board,a.source,a.receiver,'FemSIM',a.case_name+'_'+a.band,'超模分裂',a.band,a.nominal_db,a.display_floor_db,a.margin_db,bool(a.display_gate),
            '局部子空间最大奇异值，只检验有效折射率输出位数',gap_um=np.hypot(a.dx,a.dy),length_mm=a.L_um*.001,h_um=a.h)
    for a in src('bpm_near',"distance=50 and L_um=10000").itertuples():
        add('coupon',None,None,'BeamPROP',a.id,'层间三波导' if a.third else '层间平行段',str(a.input),a.active_db,a.noise_db,a.margin_db,
          bool(pd.notna(a.screened_local_db) and a.margin_db>=10),'原始端面与末段噪声检验，受端单臂',gap_um=a.distance,length_mm=a.L_um*.001,
          blank_db=a.blank_db,tier=a.tier)
    for a in src('fdtd_near','d_um=50').itertuples():
        add('coupon',None,None,'FullWAVE',a.tag+'_'+str(a.from_launch),'短段',a.mode,a.all_raw_dB,a.all_blank_dB,a.all_margin_dB,
            bool(a.all_margin_dB>=10),'仅为相对空白检验',gap_um=a.d_um,length_mm=a.from_launch*.001,h_um=a.h,blank_db=a.all_blank_dB)
    for a in src('arc741').itertuples():
        add(a.board,741,713,'BeamPROP',a.key,'升降邻近弧段',a.launch,a.raw_db,a.observed_floor_db,a.margin_db,
           bool(a.margin_db>=10 and a.input_ok and abs(a.projection_delta_db)<=1),'局部，基模入射',gap_um=a.gap,length_mm=a.L_um*.001,blank_db=a.blank_db,tier=a.tier)
    for a in src('short_exposure').itertuples():
        add('Z1778',a.source,a.receiver,'BeamPROP','short_%s_%s'%(a.source,a.tier),'平行或偏斜局部','Y',a.active_db,a.tail_noise_db,a.margin_db,
            bool(a.margin_db>=10 and a.passed_10dB),'分段试件，角度为所选窗口定义',length_mm=a.length*.001,blank_db=a.blank_db,tier=a.tier)
    for a in tails0.itertuples():
        add(a.board,a.source,a.receiver,'BeamPROP','tail_F_'+str(a.source),'开窗分段至输出','prefix',a.native_f_terminal_db,a.blank_f_db,a.margin_f_db,
           bool(a.margin_f_db>=10),'仅末端信噪，另核对 5.75 mm 和方法差，不能据此验收',blank_db=a.blank_f_db,tier='F')
    return pd.DataFrame(out)
def hot_comparison(beam):
    actual=bd.readstage('g4_projected')
    h=beam[beam.board=='G4'].copy()
    h['event']=h.label.str.split('_').str[1].astype(int)
    m=h.merge(actual,on=['source','receiver','event'],suffixes=('','_model'),validate='m:1')
    require(len(m)==len(h),'event corroboration')
    m['bpm_model_delta_db']=m.active_db-dba(m.power)
    m['n_native_levels']=m.groupby(['source','receiver','event']).active_db.transform('size')
    m['native_range_db']=m.groupby(['source','receiver','event']).active_db.transform(lambda v:np.ptp(v) if len(v)>1 else np.nan)
    return m
def build(complete=True):
    bp,individual,fem,book=nativeread(complete)
    par,stats,rules=same_and_parallel(book)
    real=pairs_real();end=tails()
    obs=slice_catalog(bp,fem,par,end)
    return dict(near_beam_pairs=bp,near_native_fields=individual,near_fem_replay=fem,near_spacing=spacing(),
        near_parallel_sections=par,near_geometry_stats=stats,near_process_rule=rules,near_routes=real,near_tail_checks=end,
        near_observations=obs,near_g4_agreement=hot_comparison(bp),near_files=source_rows(book))
if __name__=='__main__':
    t=build('--partial' not in sys.argv)
    for n,q in t.items():print(n,len(q))
    print(t['near_g4_agreement'][['label','source','receiver','active_db','bpm_model_delta_db']].to_string(index=False))


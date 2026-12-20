"""Power-normalized branch quantities from measured inward/outward flux.
Compare only identical geometries, physical planes and polarization. New controls
are perturbations, never pooled as independent statistical replicates."""
from sources import *
from gates import directional,num
import native
OLD_REPLAY=['far_75_100_P1','far_75_120_P1','far_90_100_P1','far_90_120_P1','outer_45_180_P1','smooth_5_240_P1']
PRIORITY={5:'smooth_5_240_P1',10:'smooth_10_200_P1',15:'front_15_180_P1',20:'front_20_180_P1',
          30:'front_30_180_P1',40:'front_40_180_P1',45:'remote_45_120_P1',60:'far_60_150_P1',
          75:'far_75_100_P1',90:'far_90_100_P1'}
THRU={'P1':'P2','P2':'P1','P3':'P4','P4':'P3'}
def archive():
    cols='pair_key ordinal source active port bwd bwd_ls flux bfund behind_source launch_verified fwd fund pin_guided distance_um aperture fwd_ls fund_ls series angle grid clearance_um weighted_residual flux_span net_dft ct pml dt half precision pol id closed'.split()
    signals=pd.concat([src(t)[cols].astype({'closed':float}) for t in ['observed','quad_obs']],ignore_index=True)
    planes=pd.concat([src('planes'),src('quarter')],ignore_index=True)
    require(not signals.duplicated(['pair_key','active','port','ordinal']).any(),'unique measurements')
    rows=[]
    for (key,i),grp in signals.groupby(['pair_key','ordinal']):
        src0=grp.source.iloc[0];p2=THRU[src0]
        z={(r.active,r.port):r for r in grp.itertuples()}
        inp,ref=z[True,src0],z[False,src0]
        through=z[False,p2];qref=ref.bwd
        launch=all(v.bwd>1e-12 and v.flux<0 and v.bfund/v.bwd>.98 and abs(v.behind_source/v.flux)<.1 for v in [inp,ref])
        require(launch==bool(inp.launch_verified and ref.launch_verified),'launch convention')
        delivery=max(abs(db(u/qref)) for u in [through.fwd,through.fund])
        for p in set(grp.port)-{src0,p2}:
            a,b=z[True,p],z[False,p]
            require(abs(a.pin_guided-inp.bwd)<1.e-11 and a.distance_um==b.distance_um and a.aperture==b.aperture,'matched incident')
            for mode in ('all','fund'):
                field='fwd' if mode=='all' else 'fund'
                obs=getattr(a,field);P=obs/inp.bwd;Q=getattr(a,field+'_ls')/inp.bwd_ls
                B=getattr(b,field)/qref;floor=max(B,(np.sqrt(P)-np.sqrt(Q))**2,1e-30)
                rows.append(dict(key=key,series=a.series,angle=a.angle,h=a.grid,src=src0,port=p,mode=mode,ordinal=i,
                    radius=a.distance_um,aperture=a.aperture,clearance=a.clearance_um,launch=launch,
                    delivery_error_db=delivery,incident=inp.bwd,incident_qr=inp.bwd_ls,incident_blank=ref.bwd,
                    incident_fund_fraction=inp.bfund/inp.bwd,nominal_error_db=db(inp.bwd),input_net=-inp.flux,
                    in_residual=inp.weighted_residual,out_residual=a.weighted_residual,output=obs,power=P,xt_db=db(P),
                    blank_db=db(B),qr_db=db(Q),fit_diff_db=abs(db(P/Q)),floor_db=db(floor),margin_db=db(P/floor),
                    net_flux=a.flux,flux_span=a.flux_span,net_dft=a.net_dft,inward_db=db(a.bwd/inp.bwd),
                    ct=a.ct,pml=a.pml,dt=a.dt,quadrant=a.series=='quarter',half=bool(a.half),precision=a.precision,pol=a.pol,
                    box_active=inp.closed,box_blank=ref.closed,
                    origin='measured_powers',active_id=a.id,blank_id=b.id))
    A=pd.DataFrame(rows)
    check=A.pivot(index=['key','port','ordinal'],columns='mode',values='xt_db').reset_index().merge(
            planes[planes.role=='branch'],on=['key','port','ordinal'],validate='1:1')
    require(len(check)*2==len(A) and len(check)==(planes.role=='branch').sum(),'complete measured replay')
    require(max(abs(check['all']-check.raw_guided_db).max(),abs(check.fund-check.raw_fund_db).max())<1e-7,'raw ratio replay')
    return A
def fetch(book,complete):
    from fields import pair,CODEHASH
    planned=[(v,None,[6.,7.,8.]) for v in OLD_REPLAY]+[(p[0],NATIVE,p[-1]) for p in native.PLAN]
    jobs=[];out=[];details=[]
    for key,folder,ap in planned:
        file=CACHE/(key+'.pair.json')
        if not file.exists():
            if folder and (not all((folder/(key+'_'+s)/'task.json').is_file() and obj(folder/(key+'_'+s)/'task.json')['state']=='COMPLETED' for s in ('on','off'))):
                require(not complete,'missing native pair '+key);continue
            pair(key,folder,tuple(ap))
        q=json.loads(tracked(file,book))
        require(q['code']==CODEHASH,'replay source revision')
        for hand in ('on','off'):
            x=json.loads(tracked(CACHE/(key+'_'+hand+'.fields.json'),book))
            require(x['code']==CODEHASH and x['crops']==ap and quick_check(x['files']),'field fingerprint '+key)
            book.update(x['files'])
            z=x['meta'];require(z['key']==key,'case key')
            for d in x['rows']:
                details.append({k:json.dumps(v,separators=(',',':')) if isinstance(v,(list,dict)) else v for k,v in d.items()})
            jobs.append(dict(key=key,role=hand,origin='new' if folder else 'legacy',sha=z['launch_sha'],angle=z['angle'],h=z['h'],
                 half=z['half'],quarter=bool(z.get('quadrant')),precision=z['precision'],aperture=z['aperture'],pml=z['pml'],ct=z['ct'],
                 estimated_cells=z['estimated_cells'],source_radius=z['source_radius'],ports=' '.join(sorted(set(r['port'] for r in x['rows']))),
                 ref=rel((folder or CROSS/'jobs')/(key+'_'+hand))))
        for r in q['rows']:
            out.append(dict(**r,origin='new_field' if folder else 'replayed_field',half=z['half'],precision=z['precision'],
                       pol=z['pol'],active_id=key+'_on',blank_id=key+'_off'))
    return pd.DataFrame(out),pd.DataFrame(jobs),pd.DataFrame(details)
def measurements(complete=True):
    book={};H=archive();F,jobs,det=fetch(book,complete)
    # Numeric archive is retained. Every field-replayed ratio at half-width 8 is reconciled.
    a=H[H.key.isin(OLD_REPLAY)];b=F[(F.aperture==8)&F.key.isin(OLD_REPLAY)]
    m=a.merge(b,on=['key','port','mode','ordinal'],suffixes=('_old','_now'),validate='1:1')
    require(len(m)==len(a)==len(b),'replayed coverage')
    audit=[]
    for f in ['xt_db','qr_db','blank_db','incident','delivery_error_db']:
        u=abs(m[f+'_old']-m[f+'_now'])
        audit.append(dict(field=f,n=len(u),max_abs=u.max(),median_abs=u.median()))
    A=pd.concat([H[~H.key.isin(OLD_REPLAY)],F],ignore_index=True)
    return A.sort_values(['key','port','mode','aperture','ordinal']),pd.DataFrame(audit),jobs,det,book
def protocol(a):
    return {'q90':'quarter','remote':'outer','fine':'far','bridge':'smooth'}.get(a.series,a.series)
def sequence(frame):
    return [float(q) for q in frame.sort_values('ordinal').xt_db]
def summarize(a,extra=None):
    extra=extra or {}
    cal=src('calib',"[group]='7um_absolute_reference'")
    iscal=len(cal)>=3 and cal.value.notna().all() and (abs(cal.value)<=cal.threshold).all()
    raw_groups={k:d.sort_values('ordinal') for k,d in a.groupby(['key','port','mode','aperture'])}
    candidates={};apertures=[]
    for (name,p,mode,hap),d in raw_groups.items():
        require(d.ordinal.tolist()==[0,1,2] and (d.power>0).all(),'three ports '+name)
        m=d.iloc[1]
        row=dict(key=name,series=m.series,family=protocol(m),angle=int(m.angle),port=p,mode=mode,src=m.src,h=m.h,
              aperture=hap,ct=m.ct,pml=m.pml,quadrant=bool(m.quadrant),half=bool(m.half),pol=int(m.pol),precision=int(m.precision),origin=m.origin,
              n_planes=len(d),launch_ok=bool(d.launch.all()),delivery_err_db=d.delivery_error_db.max(),
              input_max_db=max(abs(d.nominal_error_db).max(),abs(dba(d.incident_blank)).max()),clearance_min=d.clearance.min(),
              min_margin_db=d.margin_db.min(),span_db=np.ptp(d.xt_db),max_fit_db=d.fit_diff_db.max(),center_db=m.xt_db,min_db=d.xt_db.min(),
              max_db=d.xt_db.max(),center_blank_db=m.blank_db,center_floor_db=m.floor_db,center_qr_db=m.qr_db,
              center_signal=m.power,center_pin=m.incident,center_out=m.output,center_net=m.net_flux,
              center_residual=m.out_residual,radius=m.radius,calibrated=bool(iscal),
              center_mismatch_db=db(m.incident/m.incident_blank),far_phase_defect=d.phase_defect.max())
        row['plane_pass']=directional(row)['plane_pass']
        row['local_reasons']=directional(row)['local_reasons']
        apertures.append(row.copy())
        if hap==8:
            candidates[name,p,mode]=row
    def match(x,y):
        return all(x[k]==y[k] for k in ['angle','family','port','mode','src','pol','precision','half','quadrant','ct','pml','aperture']) and abs(x['radius']-y['radius'])<1.e-5
    def triple(n,p,m,ap=8):
        return raw_groups.get((n,p,m,ap))
    def dist(c,d):
        if c is None or d is None:return None
        if not np.allclose(c.radius,d.radius,atol=1e-5,rtol=0):return None
        return float(np.max(abs(c.xt_db.to_numpy()-d.xt_db.to_numpy())))
    out=[];controls=[]
    reciprocal=src('native_control')
    def variation(c,d,key):
        z=dist(c,d)
        if z is None:return None
        controls.append(dict(key=c.key.iloc[0],compared_to=d.key.iloc[0],port=c.port.iloc[0],mode=c['mode'].iloc[0],kind=key,
                 h=c.h.iloc[0],grid2=d.h.iloc[0],ap1=c.aperture.iloc[0],ap2=d.aperture.iloc[0],max_abs_db=z,delta_center_db=d.xt_db.iloc[1]-c.xt_db.iloc[1]))
        return z
    for (name,p,mode),r in candidates.items():
        c=triple(name,p,mode)
        options=[v for v in candidates.values() if v['h']>r['h']+1e-8 and match(r,v)]
        prior=min(options,key=lambda v:v['h'],default=None)
        other=prior['key'] if prior else ''
        d=triple(other,p,mode)
        diff=variation(c,d,'grid')
        r.update(coarse_key=other or None,coarse_local=bool(prior['plane_pass']) if prior else None,mesh_max_db=diff,
                 mesh_center_db=abs(prior['center_db']-r['center_db']) if prior else None)
        reps=[(name,k) for k in (6.,7.,8.,9.,10.) if triple(name,p,mode,k) is not None]
        if name=='far_75_100_P1':reps.extend([('late_75_100_P1',k) for k in [9.,10.] if triple('late_75_100_P1',p,mode,k) is not None])
        spans=[]
        for a0,(u,ap) in enumerate(reps):
            for v,bp in reps[a0+1:]:
                spans.append(variation(triple(u,p,mode,ap),triple(v,p,mode,bp),'aperture'))
        spread=max(spans) if spans else None
        r.update(aperture_change_db=spread,apertures='|'.join(str(int(y)) for _,y in reps),late_max_db=None,pml_max_db=None,origin_max_db=None)
        if name in ['far_75_100_P1','far_75_120_P1']:
            for field,test,ctrl in [('late','far_75_100_P1','late_75_100_P1'),('pml','far_75_120_P1','pml_75_120_P1'),('origin','far_75_120_P1','origin_75_120_P1')]:
                if test!=name:continue
                comp=candidates.get((ctrl,p,mode))
                measured=variation(triple(test,p,mode),triple(ctrl,p,mode),field)
                if comp and comp['plane_pass']:r[field+'_max_db']=measured
            if name=='far_75_100_P1' and prior:
                a0=[triple(other,p,mode,k) for k in [6,7,8]]
                if all(a is not None for a in a0):
                    r['aperture_change_db']=max([spread]+[dist(a,b) for a in a0 for b in a0])
        if r['family']=='quarter' and r['src']=='P1':
            r['vs_half_db']=variation(c,triple('far_90_%d_P1'%round(r['h']*1000),p,mode),'quarter_to_half')
        # Precision needs repeated estimates in a second arithmetic mode at
        # exactly the same physical planes. The archived arithmetic mode alone
        # is not a check. A closed monitor, if present, must also resolve the
        # smallest branch signal by 10 dB relative to the launch.
        twins=[v for v in candidates.values() if v['h']==r['h'] and v['precision']!=r['precision']
               and match(r,dict(v,precision=r['precision'])) and v['plane_pass']]
        pdiffs=[variation(c,triple(t['key'],p,mode),'precision') for t in twins]
        r['precision_max_db']=max([x for x in pdiffs if x is not None],default=None)
        if c[['box_active','box_blank']].notna().all().all():
            residue=max((abs(c.box_active)/c.incident).max(),(abs(c.box_blank)/c.incident_blank).max())
            r['box_residual_ratio']=residue
            r['energy_closed']=bool(residue<=c.power.min()*.1)
        # S_ji and S_ij are only the matched fundamental co-polar component.
        # This test cannot replace the absolute multi-mode projection check.
        q=reciprocal[(reciprocal.series==r['series'])&(reciprocal.angle==r['angle'])&(abs(reciprocal.grid-r['h'])<1e-9)
            &(((reciprocal.i==r['src'])&(reciprocal.j==p))|((reciprocal.j==r['src'])&(reciprocal.i==p)))]
        if len(q)==3 and set(q.ordinal)=={0,1,2} and q.launch_all.all() and q.dimension_complete.all() and (q.n_sources>=4).all():
            xy=q.s_ji_re**2+q.s_ji_im**2;yx=q.s_ij_re**2+q.s_ij_im**2
            r['copol_reciprocity_db']=float(np.max(abs(dba(xy/yx))))
            require(abs(r['copol_reciprocity_db']-q.power_delta_db.abs().max())<1.e-6,'reciprocal power')
            r['copol_phase_max_deg']=q.phase_delta_deg.abs().max()
            if mode=='fund':r['reciprocity_max_db']=r['copol_reciprocity_db']
        # The projection gate needs an externally calibrated multi-mode reference.
        # Missing controls are evaluated on demand, never inferred from another grid.
        supplied=extra.get('|'.join([name,p,mode]),{})
        require(not(set(supplied)-{'precision_max_db','reciprocity_max_db','energy_closed','absolute_projection_evidence'}),'controls only')
        for label,v in supplied.items():
            require(r.get(label) is None,'a supplemental control cannot overwrite a computed one')
            r[label]=v
        r.update(directional(r))
        r['selected']=bool((PRIORITY.get(r['angle'])==name) or (r['angle']==90 and name=='q90_90_80_P1') or name in ('fine_75_94737_P1','bridge_5_160_P1'))
        out.append(r)
    results=pd.DataFrame(out)
    for field in ['precision_max_db','reciprocity_max_db','energy_closed','absolute_projection_evidence']:
        if field not in results:results[field]=pd.Series(index=results.index,dtype='float64')
    return results,pd.DataFrame(apertures),pd.DataFrame(controls).drop_duplicates()
def build(complete=True):
    a,checks,jobs,det,book=measurements(complete)
    from attachments import controls
    c,d,t=summarize(a,controls(book))
    if complete:
        require((c[c.selected&(c['mode']=='all')].groupby('angle').size().reindex(PRIORITY).fillna(0)>=2).all(),'angle coverage')
        require((checks.set_index('field').loc[['xt_db','qr_db','incident','delivery_error_db']].max_abs <1.e-5).all(),'historical projection')
    return dict(cross_observations=a,cross_audit=checks,cross_experiments=jobs,cross_field_cuts=det,cross_results=c,
                cross_apertures=d,cross_sensitivity=t,cross_files=source_rows(book))
if __name__=='__main__':
    t=build('--partial' not in sys.argv)
    print(t['cross_audit'].to_string(index=False))
    w=t['cross_results'];v=w[w.selected&(w['mode']=='all')]
    print(v[['key','port','center_db','min_margin_db','span_db','max_fit_db','mesh_max_db','aperture_change_db','plane_pass','grid_pass']].round(4).to_string(index=False))

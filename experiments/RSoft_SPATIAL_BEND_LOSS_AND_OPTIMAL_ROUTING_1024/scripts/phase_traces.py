"""Where does the frozen straight-beat propagator depart from a real route?
Diagnostics after prediction lock. Long straight phase slopes are estimated
only on existing native monitors. Slopes never update the optical catalogue.
"""
from common import *
from postbeam import BFILES,read_field,read_monitor,powers,db,RegularGridInterpolator
from prospective import WORK,LEVEL,BASE,calibrate,compiled
import argparse,psutil,gc
O=BASE/'trajectory'
def modal_gauge(s):
    # Fix the arbitrary eigenvector signs before inspecting native trajectories.
    X,Y=np.meshgrid(s.x,s.x)
    w=np.sqrt(np.outer(s.weights,s.weights))
    u=[]
    for k in BFILES:
        x,y,b,_=read_field(BASIS/k)
        p=RegularGridInterpolator((y,x),b,bounds_error=False,fill_value=0.)((Y,X))*w
        u.append(p.ravel()/np.linalg.norm(p))
    v=np.array([(s.U@a.reshape(s.n,s.n)@s.U.T).ravel() for a in s.modes])
    A=v@np.array(u).T
    assert np.min(abs(np.diag(A)))>.99 and np.max(abs(A-np.diag(A.diagonal())))<.015,A
    return np.sign(A.diagonal()),A
def samples(s,phase,m,seq,z):
    ends=np.cumsum([w[0] for w in seq])
    assert z.min()>=0 and z.max()<=ends[-1]+1e-7
    st=np.r_[0.,ends[:-1]]
    f=s.start.copy()
    Q=np.full((3,len(z)),np.nan+1j*np.nan)
    for (l,x,y),a,b in zip(seq,st,ends):
        k,(u,v)=s.transform(x,y)
        w,U,W=s.get(k)
        w=phase(w)
        c=W@f[u]
        i=np.searchsorted(z,a,side='left')
        j=np.searchsorted(z,b,side='left' if b<ends[-1] else 'right')
        if i<j:
            P=(m@U[v])*c[None,:]
            for o in range(i,j,256):
                q=slice(o,min(j,o+256))
                Q[:,q]=P@np.exp(1j*w[:,None]*(z[q]-a))
        prev=np.linalg.norm(f)
        f=(U@(c*np.exp(1j*w*l)))[v]
        assert np.linalg.norm(f)<prev+1.e-7
    assert np.isfinite(Q).all()
    return Q.T,abs(m@f)**2
def through(q):
    u=abs(q)**2
    return np.array([u[...,0],np.sum(u,axis=-1)]).T
def analysis(s,phase,sign,ent,a,m,ref):
    seq=a['sequence']
    lead=s.c.lead
    full=[[lead,0.,0.],*seq,[lead,0.,0.]]
    z=m[:,0]
    t=np.r_[0.,np.cumsum(np.array(full)[:,0])]
    def nearest(t):
        j=np.searchsorted(z,t).clip(0,len(z)-1)
        k=(j-1).clip(0)
        return np.where(abs(z[j]-t)>abs(z[k]-t),k,j)
    # Keep the actual z (no resampling of any native quantity). Evaluate
    # the independent analytic exponential at those same coordinates.
    j=nearest(t)
    assert max(abs(z[j]-t))<=float(a['settings']['dz'])*1.1+.02
    ix=np.unique(np.r_[j,nearest(np.arange(0,z[-1],20.))])
    x=z[ix];ptr=np.searchsorted(x,z[j])
    assert np.array_equal(x[ptr],z[j])
    rix=np.searchsorted(ref[:,0],x)
    assert np.array_equal(x,ref[rix,0])
    q=m[ix]
    fund=q[:,[1,3,4]]
    v=np.sqrt(fund)*np.exp(1j*np.deg2rad(q[:,5:8]))
    b=db(powers(q)[:,:2],powers(ref[rix])[:,:2])
    small=s.modes*sign[:,None]
    y,end=samples(s,phase,small,full,x)
    w,endref=samples(s,phase,small,[[t[-1],0.,0.]],x)
    verify=db([end[0],end.sum()],[endref[0],endref.sum()])
    assert max(abs(verify-[float(ent[k+'_db']) for k in ('fund','guided')]))<1.e-9
    model=db(through(y),through(w))
    err=model-b
    dph=np.angle(y[:,1:]*y[:,0,None].conj()*v[:,1:].conj()*v[:,0,None],deg=True)
    visible=(fund[:,1:]>1.e-5)&(abs(y[:,1:])**2>1.e-5)
    dph[~visible]=np.nan
    code=ent['requested_native']
    key=dict(board=ent['board'],route_id=int(ent['route_id']),tier=code)
    obs=[];flats=[]
    for i,p in enumerate(ptr):
        L,ax,ay=full[i-1] if i else (0.,0.,0.)
        u=ptr[max(0,i-1)]
        act=err[p]-err[u]
        cat='entrance' if not i else 'lead' if i in (1,len(full)) else 'arc' if math.hypot(ax,ay)>1.e-12 else 'flat'
        entry=dict(**key,primitive=i-2,kind=cat,nominal_um=t[i],native_um=x[p],length_um=L,kx=ax,ky=ay,
                   native_power0=fund[p,0],native_powerX=fund[p,1],native_powerY=fund[p,2],
                   model_power0=abs(y[p,0])**2,model_powerX=abs(y[p,1])**2,model_powerY=abs(y[p,2])**2,
                   native_fund_db=b[p,0],model_fund_db=model[p,0],native_guided_db=b[p,1],model_guided_db=model[p,1],
                   fund_diff_db=err[p,0],guided_diff_db=err[p,1],step_fund_diff_db=act[0],step_guided_diff_db=act[1],
                   phaseX_deg=dph[p,0],phaseY_deg=dph[p,1])
        obs.append(entry)
        if cat!='flat' or L<6000:continue
        k=np.searchsorted(z,t[i-1]+1000.)
        g=np.searchsorted(z,t[i]-1000.)
        mask=(x>=z[k])&(x<z[g])
        for h in (1,2):
            if np.min(m[k:g,h+2])<1.e-5 or not np.all(visible[mask,h-1]):continue
            def slope(pos,phase):
                dx=pos-np.mean(pos)
                r,c=np.polyfit(dx,np.unwrap(phase),1)
                e=np.unwrap(phase)-c-dx*r
                return r,np.std(e),np.max(abs(e))
            bv,scatter,maxerr=slope(z[k:g],np.deg2rad(m[k:g,h+5]-m[k:g,5]))
            mv,sm,em=slope(x[mask],np.angle(y[mask,h]*y[mask,0].conj()))
            assert -.019<bv<-.013 and -.019<mv<-.013
            cal=calibrate([ent['tier']])[ent['tier']]['beat_um']
            flats.append(dict(**key,primitive=i-2,L_um=L,axis='XY'[h-1],n=g-k,n_model=int(sum(mask)),z1=z[k],z2=z[g-1],
                 native_beat_um=-2*np.pi/bv,model_beat_um=-2*np.pi/mv,calibration_um=cal,
                 phase_drift_deg=math.degrees(L*(mv-bv)),native_vs_cal_drift_deg=math.degrees(L*(bv+2*np.pi/cal)),
                 fit_sigma_deg=math.degrees(scatter),fit_peak_deg=math.degrees(maxerr),model_fit_sigma_deg=math.degrees(sm),
                 start_odd_power=m[k,h+2],end_odd_power=m[g-1,h+2],model_start_odd=abs(y[mask,h][0])**2,model_end_odd=abs(y[mask,h][-1])**2))
    u=max(obs,key=lambda c:abs(c['step_fund_diff_db']))
    ff=O/('_'.join(str(t) for t in key.values())+'.npz')
    np.savez_compressed(ff,z_um=x,native=m[ix],native_reference=ref[rix],model_modes=y,model_reference=w,
              native_db=b,model_db=model,errors_db=err,phase_residual_deg=dph,nearest_rows=ptr)
    maxima=dict(**key,total_length_um=t[-1],n_probes=len(ix),n_nodes=len(ptr),n_beats=len(flats),peak_primitive=u['primitive'],
                peak_signed_step_db=u['step_fund_diff_db'],peak_kind=u['kind'],terminal_native_db=b[-1,0],terminal_model_db=model[-1,0],
                delta_db=err[-1,0],max_abs_probe_db=max(abs(err[:,0])),guided_max_abs_db=max(abs(err[:,1])),
                endpoint_vs_locked_db=model[-1,0]-verify[0],data_sha256=sha(ff),file=ff.name)
    return obs,flats,maxima
def path(name,t):
    d=next((S/'beam_mode'/name/t).glob('*/success.json'),None)
    if d:return d.parent/jread(d)['attempt']
def run(ids,strict):
    O.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    hold=jread(BASE/'declaration.json')
    assert sha(WORK)==hold['predictions']
    entries=[x for x in cread(WORK) if x['requested_native'] and (not ids or int(x['route_id']) in ids)]
    s,fns=compiled(calibrate(['M','F']),LEVEL)
    sign,A=modal_gauge(s)
    print('basis overlap',np.round(A,6),flush=True)
    jwrite(O/'signs.json',dict(overlap=A,multiplier=sign,source=[sha(BASIS/k) for k in BFILES],level=LEVEL))
    nodes=[];slopes=[];total=[]
    for q in entries:
        t=q['requested_native'];name='L'+q['board']+'_'+q['route_id']
        p=path(name,t)
        a=path('A',t)
        if not p or not a:
            if strict:raise ValueError((name,t))
            continue
        for d in [p,a]:assert sha(d/'out.mon')==jread(d/'execution.json')['outputs']['out.mon']
        obs,flat,meta=analysis(s,fns[q['tier']],sign,q,jread(p.parent/'input.json'),read_monitor(p),read_monitor(a))
        meta.update(monitor_sha256=sha(p/'out.mon'),reference_sha256=sha(a/'out.mon'))
        print(utc(),q['route_id'],t,meta['peak_primitive'],np.round([meta['peak_signed_step_db'],meta['delta_db']],6),len(flat),flush=True)
        nodes.extend(obs);slopes.extend(flat);total.append(meta)
        read_monitor.cache_clear()
        gc.collect()
    if strict:assert len(total)==26 and len(slopes)>0
    if not ids:
        for file,items in [('native_localization',nodes),('long_straights',slopes),('route_summary',total)]:
            if items:cwrite(O/(file+'.csv'),items)
    else:
        for r in nodes:print(r['primitive'],r['kind'],np.round([r['length_um'],r['fund_diff_db'],r['step_guided_diff_db'],r['phaseX_deg'],r['phaseY_deg']],5))
        for r in slopes:print(r['axis'],r['L_um'],r['native_beat_um'],r['model_beat_um'],r['phase_drift_deg'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--ids',nargs='+',type=int);p.add_argument('--final',action='store_true')
    a=p.parse_args();run(a.ids,a.final)

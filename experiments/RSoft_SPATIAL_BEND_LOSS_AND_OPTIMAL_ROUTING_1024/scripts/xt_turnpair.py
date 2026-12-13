"""One continuous 3D BeamPROP solve, from launch 367 to receive facet 196.

Origin follows the source to the common section. It then peels away on
a concentric arc whose offset companion is the exact receiver. There is
no port, file handoff, modal filter, crop, or restart at the tangent points.
Only two guides in the transported window. Not a complete scattering model.
"""
from xt_follow import settings,load_routes,match,cut,assemble,DEST
from xt_native import execute_aux
from xt_calibrated import dB
from xyz_check import polynomial
from beam import make,block,seg,exact_source,BFILES
from postbeam import *
import re,argparse
OUT=DEST/'bent_neighbour'
LEVELS=dict(C=(.35,1.,24.5),M=(.25,1.,24.),W=(.25,1.,30.),F=(.25,.5,24.))
@lru_cache(maxsize=1)
def specimen():
    tag='Z2177';hit,arm,L=settings(tag)
    assert int(hit['source'])==367 and int(hit['victim'])==196
    ref=cread(DEST/(tag+'_sections.csv'))[int(hit['section'])]
    a=load_routes(tag);g,h=[assemble(a[int(ref[w])-1]) for w in ['i','j']]
    q=match(g,h,ref)
    assert q['frame_error']<1.e-8 and ref['i']=='196'
    _,rx=cut(g,q,'i')
    _,tx=cut(h,q,'j')
    dx,dy=float(hit['dx_um']),float(hit['dy_um'])
    before=sum(r[0] for r in arm[:-1]);after=before+L
    assert len(rx)==2 and len(tx)>1 and max(map(abs,tx[0][1:]))<1.e-10
    assert max(map(abs,rx[1][1:]))<1.e-10 and dx>0 and dy<0
    Ri,Ro=1./arm[-2][1],1./rx[0][1]
    assert abs(arm[-2][2])+abs(rx[0][2])<1.e-12 and Ri>1.e4 and Ro>1.e4
    r=Ro+dx
    angle=rx[0][0]/Ro
    assert abs(angle-np.pi/2)<1.e-9
    seq=arm+[[r*angle,1./r,0.],rx[1]]
    # Global closure using actual nonparametric endpoints (um).
    p=h['analytic'][q['piece_j']];b=g['analytic'][q['piece_i']]
    t=np.asarray(p['t']);ex=np.asarray(p['frame_x']);ey=np.asarray(p['frame_y'])
    anchor=np.array(p['p'])*1000.
    assert abs(q['sj']-p['s0_mm'])<1.e-8
    foot=anchor+t*L
    actual=1000.*np.asarray(b['q'])
    gap1=np.linalg.norm(foot+ex*dx+ey*dy-actual)
    end=foot+r*(t+ex)-dx*t+dy*ey+ex*rx[1][0]
    gap2=np.linalg.norm(end-1000.*np.asarray(g['stats']['end_mm']))
    assert max(gap1,gap2)<1.e-5 and math.dist(ex,g['stats']['t_out'])<1.e-8
    return dict(source=367,victim=196,board=tag,dx=dx,dy=dy,prefix_um=before,overlap_um=L,peel_um=after,exit_radius_um=r,entrance_radius_um=Ri,
             physical_exit_um=Ro,exit_direction_deg=math.degrees(angle),receiver_s_um=sum(a[0] for a in rx),
             length_um=sum(a[0] for a in seq),seq=seq,entrance_available_um=1000*(q['si']-b['s0_mm']),
             exit_available_um=tx[0][0],endpoint_error_um=gap2,receiver_arc_entry_error_um=gap1)
def build(tier,on,definition=specimen):
    a=definition();h,dz,pad=LEVELS[tier];dx,dy=a['dx'],a['dy']
    pre,end,tot=[a[k] for k in ['prefix_um','peel_um','length_um']]
    def limits(v):
        return [round(math.floor(min(0.,v)/h)*h-pad,10),round(math.ceil(max(0.,v)/h)*h+pad,10)]
    xmin,xmax=limits(dx);ymin,ymax=limits(dy)
    opt=dict(dx=h,dz=dz,pad=math.ceil(max(abs(e) for e in (xmin,xmax,ymin,ymax)))+3.,lead=0.)
    design=exact_source(make(a['seq'],**opt)).decode().replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    head,t=design.split('segment 1\n',1);text=t.split('end pathway\n',1)[1]
    for k,v in dict(boundary_min=xmin,boundary_max=xmax,boundary_min_y=ymin,boundary_max_y=ymax).items():
        head,n=re.subn('^'+k+r' = .+$',k+' = '+str(v),head,flags=re.M)
        assert n==1
    # Move all gradient profiles after the primary and receiver waveguides.
    grads=re.findall(r'(?ms)^segment \d+\n.*?^end segment\n',design)
    assert len(grads)==5 and all('COMBINE_ADD' in g for g in grads[1:])
    grads=[re.sub(r'^segment \d+',f'segment {i+5}',g) for i,g in enumerate(grads[1:])]
    turn=[];checks=[];traces=[];defs=[];maxerr=0.
    def transition(n,entry):
        nonlocal maxerr
        R=a['entrance_radius_um'] if entry else a['exit_radius_um']
        x0=dx if entry else 0.;y0=dy if entry else 0.;z0=pre if entry else end
        if not entry and a.get('departing_arc_um'):
            # Z1778. The observation frame stays straight as the source bends.
            # Exact intersections of the two circular walls with z = constant.
            R=a['departing_arc_um']
            nmax=math.acos(1.-(xmax+10.)/R)
            assert nmax<.14 and R*nmax<a['exit_available_um']
            angles=-np.linspace(0,nmax,801)
            z=z0-R*np.sin(angles)
            xl=R-np.sqrt((R+3.5)**2-(z-z0)**2)
            xr=R-np.sqrt((R-3.5)**2-(z-z0)**2)
            x=(xl+xr)/2.
            width=xr-xl
            station=-angles*R
            assert max(abs(np.hypot(R-xl,z-z0)-R-3.5))<1.e-8
            assert max(abs(np.hypot(R-xr,z-z0)-R+3.5))<1.e-8
        else:
            ext=xmin-10
            nmax=math.acos((R-x0)/(R-ext))
            assert nmax<.14
            # Wall distance to the tangency along the adjacent *straight*.
            tangent_span=(R-x0)*math.tan(nmax)
            assert tangent_span<a['entrance_available_um' if entry else 'exit_available_um']
            angles=np.linspace(-nmax,0,801) if entry else np.linspace(0,nmax,801)
            z=z0+angles*R
            x=R-(R-x0)/np.cos(angles)
            width=7/np.cos(angles)
            assert np.max(abs((R-x)*np.cos(angles)-(R-x0)))<1.e-8
            station=(R-x0)*np.tan(angles)
        y=np.full_like(x,y0)
        info={'begin.y':y0,'end.y':y0}
        if entry and not on:info['profile_type']='PROF_INACTIVE'
        for tag,name,w in [('position_taper','x',x),('width_taper','width',width)]:
            exp,err=polynomial(z,w);maxerr=max(maxerr,err)
            info[tag]=f'TAPER_USER_{len(defs)+1}';info['begin.'+name]=w[0];info['end.'+name]=w[-1]
            defs.append(block(f'user_taper {len(defs)+1}',dict(type='UF_EXPRESSION',expression=exp,xpoints=4097)))
        for j in ([200,500,770] if entry else [30,300,600]):
            checks.append(dict(stage='entry' if entry else 'peel',z=z[j],
                 source_x=0. if entry else x[j],receiver_x=x[j] if entry else dx,
                 source_w=7. if entry else width[j],receiver_w=width[j] if entry else 7.))
        for k in range(0,len(z),20):
            traces.append(dict(tier=tier,segment=n,z_um=z[k],x_um=x[k],y_um=y[k],width_um=width[k],
                direction_deg=math.degrees(-angles[k]),straight_station_um=station[k]))
        return seg(n,z[0],z[-1],**info)
    tx1=seg(1,0,end)
    tx2=transition(2,False)
    rx1=transition(3,True)
    # BeamPROP 2020.03 rejects TAPER_USER on the PROF_INACTIVE entrance
    # ("Invalid user taper 3"). Retain its z span, but use a uniform,
    # inactive phantom at the monitor anchor. Verify n=clad at every cut.
    if not on:
        defs=defs[:2]
        z0,z1=[float(v) for v in re.findall(r'(?:begin|end)\.z = ([^\n]+)',rx1)]
        rx1=seg(3,z0,z1,profile_type='PROF_INACTIVE',**{'begin.x':dx,'end.x':dx,'begin.y':dy,'end.y':dy})
    rc={'begin.x':dx,'end.x':dx,'begin.y':dy,'end.y':dy}
    if not on:rc['profile_type']='PROF_INACTIVE'
    rx2=seg(4,pre,tot,**rc)
    for z in [pre+.5*a['overlap_um'],end+.5*(tot-end),tot-5,*a.get('extra_cuts',[])]:
        checks.append(dict(stage='shared' if z<end else 'receiver',z=z,source_x=0. if z<end else None,
                           source_w=7. if z<end else None,receiver_x=dx,receiver_w=7.))
    body=head+'\n'.join(defs+[tx1,tx2,rx1,rx2]+grads)
    # Straight-axis source monitors remain centered on the frame through the
    # common segment. Omit the departed source branch from the monitor path.
    body+='\npathway 1\n\t1\nend pathway\npathway 2\n\t4\nend pathway\n'+text
    for i in range(3):
        body+=block(f'monitor {8+i}',dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[i],monitor_tilt=1))
    return body.encode(),dict(tier=tier,active=on,h=h,dz=dz,pad=pad,max_profile_error_um=maxerr,**a),checks,traces
def getcase(raw,desc,stage,j,run,extra=()):
    label='xt_1778' if desc.get('board')=='Z1778' else 'xt_turnpair'
    name='continuous_'+stage+'_'+desc['tier']+'_'+('live' if desc['active'] else 'blank')+'_'+str(j)
    args=list(extra)
    files=['out.ipf'] if stage=='index' else ['out.mon','out.fld']
    if run:
        p,m=execute_aux(name,raw,desc,args=args,expected=files,label=label)
        assert m['success'],(p,m['errors'])
    else:
        cases=[p.parent for p in (S/label/name).glob('*/attempt-*/execution.json') if (q:=jread(p))['design_sha256']==sha(raw)
            and q['success'] and q['args'][-len(args):]==args]
        if not cases:return None
        p=cases[-1];m=jread(p/'execution.json')
    assert all(sha(p/k)==m['outputs'][k] for k in ['design.ind',*files])
    return p
def index(tier,on,run,pilot=False,factory=build,definition=specimen,destination=OUT):
    raw,m,cuts,traces=factory(tier,on)
    root=destination/tier;root.mkdir(parents=True,exist_ok=True)
    (root/('live.ind' if on else 'blank.ind')).write_bytes(raw)
    cwrite(root/'tapers.csv',traces);jwrite(root/'projection.json',definition())
    rows=[];h=m['h']
    for j,o in enumerate(cuts):
        z=o['z']
        args=['index_profile=1',f'domain_min={z:.10f}',f'domain_max={z:.10f}','slice_display_mode=DISPLAY_CONTOURMAPXY']
        p=getcase(raw,m,'index',j,run,args)
        if p is None:continue
        x,y,n,s=read_field(p/'out.ipf')
        zpos=np.cumsum([r[0] for r in m['seq']])
        kx,ky=m['seq'][np.searchsorted(zpos,z)][1:]
        xx,yy=np.meshgrid(x,y)
        n0=n+1.503*(kx*xx+ky*yy)
        w=(n0-1.5)/.0065
        # Separate by y. Use local first moments after removing the small
        # finite-precision residual of the continuous index gradient.
        for label,yt in [('source',0.),('receiver',m['dy'])]:
            X=o[label+'_x'];expected=X is not None and (label=='source' or on)
            if not expected:
                assert np.max(np.abs(w[np.abs(yy-yt)<7]))<.001,(z,label)
                continue
            b=np.where((abs(yy-yt)<5.1)&(abs(xx-X)<5.1),w,0.)
            xx0=(b*xx).sum()/b.sum();yy0=(b*yy).sum()/b.sum();A=b.sum()*h*h
            err=math.hypot(xx0-X,yy0-yt)
            rows.append(dict(tier=tier,active=on,stage=o['stage'],label=label,z_um=z,z_read_um=s,expected_x=X,expected_y=yt,
                 measured_x=xx0,measured_y=yy0,center_error_um=err,width_target_um=o[label+'_w'],
                 measured_area=A,area_error_um2=A-7*o[label+'_w'],max_deviation=max(n0.max()-1.5065,1.5-n0.min()),sha=sha(p/'out.ipf')))
            cwrite(root/('index_live.csv' if on else 'index_blank.csv'),rows)
            assert abs(A-7*o[label+'_w'])<.16 and err<.012 and abs(s-z)<.1 and rows[-1]['max_deviation']<1.e-5,rows[-1]
        if pilot:break
    return rows

def solve(tier,run=False,factory=build,definition=specimen,destination=OUT):
    obs=[];meta=[]
    root=destination/tier
    for on in (True,False):
        raw,m,cuts,traces=factory(tier,on)
        # C/M use different transverse sampling, M and F share transverse
        # geometry, with independent decks and index verification.
        indices=index(tier,on,run,factory=factory,definition=definition,destination=destination)
        expected=sum(int(r['source_x'] is not None)+int(on) for r in cuts)
        assert len(indices)==expected and expected>=7,(tier,on,len(indices))
        args=[f"monitor_step_size={m['dz']}",f"domain_max={m['length_um']:.10f}"]
        p=getcase(raw,m,'propagate',0,run,args)
        if p is None:return None
        z=np.loadtxt(p/'out.mon',skiprows=5)
        assert np.isfinite(z).all() and z.shape[1]==11 and z[0,1]>.9999
        assert abs(z[-1,0]-m['length_um'])<m['dz']+.1 and np.all(np.diff(z[:,0])>0.)
        K=project(p/'out.fld',m['dx'],m['dy'])
        denom=z[0,1]
        sel=z[-1,8:11]
        guided=sel.sum()/denom
        q0=K['file_fund'];q3=K['file_guided']
        power=z[:,8:11].sum(1)/denom
        i=np.searchsorted(z[:,0],m['peel_um']);j=np.searchsorted(z[:,0],m['prefix_um'])
        print(utc(),tier,on,'entry shared output dB',*[dB(power[u]) for u in [j,i,-1]],
               'file dB',dB(q3),'window',z[-1,2],flush=True)
        meta.append(dict(active=on,length_um=m['length_um'],z_end_um=z[-1,0],input_fund=z[0,1],
               pre_odd_fraction=(z[j,3]+z[j,4])/z[j,[1,3,4]].sum(),shared_power=power[i],shared_db=dB(power[i]),
               shared_z_um=z[i,0],out_power=guided,out_db=dB(guided),fund_db=dB(sel[0]/denom),oddx_db=dB(sel[1]/denom),
               oddy_db=dB(sel[2]/denom),window=z[-1,2],window_max=z[:,2].max(),reprojected_fund_db=dB(q0),
               reprojected_guided_db=dB(q3),reprojection_error_db=dB(q3/guided) if guided>0 else None,
               monitor_sha=sha(p/'out.mon'),field_sha=sha(p/'out.fld'),path=p.relative_to(S).as_posix()))
        obs.append(z)
        jwrite(root/('active.json' if on else 'blank.json'),meta[-1])
    a,b=obs;u,v=meta
    assert np.array_equal(a[:,0],b[:,0])
    z=a[:,0];x=a[:,8:11].sum(1)/a[0,1];blank=b[:,8:11].sum(1)/b[0,1]
    sel=np.unique(np.r_[np.arange(0,len(a),max(1,round(25/m['dz']))),j,i,len(a)-1])
    np.savez_compressed(root/'monitor.npz',active=a[sel],blank=b[sel],row=sel)
    checks=[]
    stations=[('common',m['peel_um'])]+list(m.get('extra_stations',[]))+[('output',z[-1])]
    for label,s in stations:
        ii=np.searchsorted(z,s);w=(z>=s-25)&(z<=z[ii])
        cf=max(np.max(blank[w]),np.ptp(x[w]))
        margin=dB(x[ii]/cf) if cf>0 else None
        checks.append(dict(board=m['board'],source=m['source'],victim=m['victim'],tier=tier,location=label,z_um=z[ii],h=m['h'],dz=m['dz'],pad=m['pad'],
                   active_power=x[ii],blank_power=blank[ii],active_db=dB(x[ii]),blank_db=dB(blank[ii]),floor_db=dB(cf),margin_db=margin,
                   local_contrast_pass=bool(margin is not None and margin>10),full_pair_valid=False,
                   **{('on_' if q['active'] else 'off_')+k:val for q in meta for k,val in q.items() if k!='active'}))
    return checks
def main(a):
    results=[]
    for tier in a.tiers:
        if a.indices:
            for on in (True,False):print(tier,on,len(index(tier,on,True)))
            continue
        row=solve(tier,a.run)
        if row:
            results+=row
            cwrite(OUT/'continuous_checks.csv',results)
        elif a.final:raise ValueError(tier)
    if a.final:assert len(results)==len(a.tiers)*2
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tiers',nargs='+',default=['C','M','W','F'])
    for k in ('run','indices','final'):p.add_argument('--'+k,action='store_true')
    main(p.parse_args())

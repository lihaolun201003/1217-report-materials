"""Local native probes with a known nearest point on each analytic primitive.
The source ray follows its own constant-curvature arc. Solve intersections
of the original passive guide and the transported normal planes. Inactive
controls keep the same receiver and guide tilt. These are never full-path XT.
"""
from close_points import *
from postbeam import read_field
from spatial import derive
from xt_calibrated import dB
import gzip
OUT=X/'actual_arcs'
@lru_cache(maxsize=16)
def history(tag,r):
    route=board(tag)[r-1];f=derive(route['parts'])
    data={}
    for p,part in enumerate(route['parts']):
        for k,v in enumerate(unpack(part)):
            a=f['analytic'][len(data)]
            assert np.linalg.norm(np.subtract(v['start'],a['p']))<1.e-8
            data[p,k]=a
    return data
def point(a,d):
    t=np.array(a['t']);x=np.array(a['frame_x']);y=np.array(a['frame_y']);p=np.array(a['p'])
    L=a['s1_mm']-a['s0_mm'];r=a['radius_mm']
    assert -.0000001<=d<=L+.0000001
    if r is None:return p+t*d,t,x,y
    rot=Rotation.from_rotvec(np.array(a['normal'])*d/r);c=np.array(a['center'])
    return c+rot.apply(p-c),rot.apply(t),rot.apply(x),rot.apply(y)
def geometry(tag,i,j,k,L,step=8):
    lo,hi=sorted([i,j])
    q=[r for r in cread(X/(tag+'_primitive_contact.csv')) if int(r['i'])==lo and int(r['j'])==hi][k]
    active='a' if i==lo else 'b';other='b' if active=='a' else 'a'
    def idx(letter):
        side='i' if letter=='a' else 'j'
        a=history(tag,int(q[side]))[int(q['p'+side]),int(q[letter+'_id'])]
        return a,float(q[letter+'_left_um'])/1000.
    a,sa=idx(active);b,sb=idx(other)
    X0,t0,e0,f0=point(a,sa)
    Y0,t1,e1,f1=point(b,sb)
    assert abs(math.dist(X0,Y0)*1000.-float(q['high_um']))<.00002
    assert abs(t0@t1)>.65
    c0,c1=a['kx_mm_inv'],a['ky_mm_inv']
    def mapped(s):
        p,t,x,y=point(a,sa+s/1000.)
        # Search locally to avoid intersections with the remote end of a long turn.
        cut=max(.1,1.8*L/2000.)
        dist=brentq(lambda u:t@(point(b,u)[0]-p),max(0.,sb-cut),min(b['s1_mm']-b['s0_mm'],sb+cut),xtol=1.e-13)
        q1,v,u0,u1=point(b,dist)
        vec=q1-p
        assert abs(t@vec)<1.e-9
        h=1.-(x@vec*c0+y@vec*c1)
        assert .99<h<1.01
        tw=math.degrees(math.atan2(x@u1,x@u0))
        return np.array([x@vec*1000.,y@vec*1000.,s+L/2.,dist*1000.,h,angle(t,v),tw])
    M=2*math.ceil(L/(2*step))
    samples=np.linspace(-L/2,L/2,M+1)
    v=np.array([mapped(s) for s in samples])
    mid=np.array([mapped(s) for s in (samples[:-1]+samples[1:])/2])
    assert np.all(np.diff(v[:,3])*(t0@t1)>0)
    delta=np.linalg.norm(mid[:,:2]-.5*(v[:-1,:2]+v[1:,:2]),axis=1)
    assert delta.max()<.004
    name=f'{tag}_{i}_{j}_{k}_{L}'
    return dict(case=name,tag=tag,source=i,receiver=j,rank=k,L=L,path=v[:,:3],points=v.tolist(),
             mid_plane_deviation_um=max(delta),active_kind=a['kind'],passive_kind=b['kind'],nominal_gap_um=float(q['high_um']),
             projected_gap_um=np.linalg.norm(v[M//2,:2]),angle_deg=float(q['angle_deg']),source_station_mm=sa,
             active_kx_um_inv=c0*.001,active_ky_um_inv=c1*.001,original_index=q['pi']+','+q['pj'],
             passive_reversed=bool(t0@t1<0.),step_um=L/M,source_slope=t0[2]/np.linalg.norm(t0[:2]),
             passive_slope=t1[2]/np.linalg.norm(t1[:2]),full_board_xt=False)
def panel():
    return [('Z1778',612,632,0,240),('Z2177',637,76,0,120),('Z1778',593,897,0,120),('Z1778',897,593,0,120),
            ('Z1778',741,701,0,300),('Z1778',708,644,0,300),('Z1778',612,620,0,200),
            ('Z1778',637,708,0,72),('Z2177',637,452,0,80),('Z2177',637,980,0,80)]
def deck(c,h,dz,pad,order,active):
    P=np.asarray(c['points']);x,y=P[:,0],P[:,1]
    a,b=c['active_kx_um_inv'],c['active_ky_um_inv']
    pad0=math.ceil(max(abs(np.r_[x,y]))+pad+3)
    src=exact_source(make([[c['L'],a,b]],dx=h,dz=dz,pad=pad0,lead=0.,order=order))
    src=src.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE').decode()
    for v,tag in [(x,''),(y,'_y')]:
        for side,val in [('min',math.floor((min(0.,min(v))-pad)/h)*h),('max',math.ceil((max(0.,max(v))+pad)/h)*h)]:
            key='boundary_'+side+tag
            src,n=re.subn('^'+key+r' = .+$',key+' = '+str(val),src,flags=re.MULTILINE)
            assert n==1
    # Adjacent step-index chords overlap at common end planes in RSoft.
    # Combine by normal overlay. Put the *one* graded perturbation last.
    grad=re.search(r'(?ms)^segment 2\n.*?^end segment\n',src)
    if grad:
        assert 'COMBINE_ADD' in grad.group(0) and 'PROF_USER_1' in grad.group(0)
        src=src[:grad.start()]+src[grad.end():]
    else:assert math.hypot(a,b)<=1.e-13
    first=2
    for no,(p,q) in enumerate(zip(P,P[1:]),first):
        args={end+'.'+key:round(float(z),11) for end,f in [('begin',p),('end',q)] for key,z in zip('xyz',f)}
        if not active:args['profile_type']='PROF_INACTIVE'
        slope=(q[:2]-p[:2])/(q[2]-p[2])/(.5*(p[4]+q[4]))
        for name,s in zip(['width','height'],slope):
            args['begin.'+name]=args['end.'+name]=7.*math.sqrt(1.+s*s)
        src+='\n'+block('segment '+str(no),args)
    if grad:src+='\n'+grad.group(0).replace('segment 2\n',f'segment {no+1}\n',1)
    src+='pathway 2\n'+''.join('\t'+str(j)+'\n' for j in range(first,no+1))+'end pathway\n'
    for j in range(3):
        src+=block('monitor '+str(j+8),dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[j],monitor_tilt=1))
    return src.encode()
def settings(c):
    s=[('C',.35,.5,21.,0),('M',.25,.25,24.,0),('WA',.25,.25,24.,2)]
    if c['source'] in (593,741) or c['tag']=='Z2177' and c['source']==637 and c['receiver']==76:
        s.append(('W',.25,.25,28.,0))
    return s

def solve(c,tag,h,dz,pad,order,run=False):
    info={k:v for k,v in c.items() if k not in ('path','points')}
    paths=[];mats=[];slices=[]
    for active in (True,False):
        raw=deck(c,h,dz,pad,order,active)
        meta=dict(case=c['case'],dx=h,dz=dz,pad=pad,pade=order,active=active,tier=tag,length_um=c['L'])
        def launch_probe(index):
            q=('index_' if index else 'probe_')+c['case']
            args=['index_profile=1',f"domain_min={c['L']/2}",f"domain_max={c['L']/2}",'slice_display_mode=DISPLAY_CONTOURMAPXY'] if index else [f'monitor_step_size={dz}']
            out=['out.ipf'] if index else ['out.mon','out.fld']
            if run:
                d,r=execute_aux(q,raw,meta,args=args,expected=out,label='xt_arc')
                assert r['success']
            else:
                runs=[p.parent for p in (S/'xt_arc'/q).glob('*/attempt-*/execution.json') if (m:=jread(p))['design_sha256']==sha(raw) and m['success']]
                if not runs:return
                d=runs[-1];r=jread(d/'execution.json')
            assert all(sha(d/k)==r['outputs'][k] for k in ['design.ind',*out])
            return d
        p=launch_probe(True)
        if p is None:return
        x,y,n,z=read_field(p/'out.ipf')
        mid=np.array(c['points'])[len(c['points'])//2]
        check=[]
        for u,v,f in [(0.,0.,True),(mid[0],mid[1],active)]:
            ix=np.argmin(abs(x-u));iy=np.argmin(abs(y-v))
            val=n[iy,ix]+1.503*(x[ix]*c['active_kx_um_inv']+y[iy]*c['active_ky_um_inv'])
            assert abs(val-(1.5065 if f else 1.5))<.00002,(meta,u,v,val,n[iy,ix])
            check.append(float(val))
        err=n+1.503*(x[None,:]*c['active_kx_um_inv']+y[:,None]*c['active_ky_um_inv'])
        assert err.max()<1.50652 and err.min()>1.49998,(meta,err.max(),err.min())
        assert abs(z-c['L']/2)<.01
        slices.append(dict(sha=sha(p/'out.ipf'),core=check[0],neighbour=check[1]))
        d=launch_probe(False)
        if d is None:return
        a=np.loadtxt(d/'out.mon',skiprows=5)
        assert a.shape[1]==11 and a[0,1]>.9999 and abs(a[-1,0]-c['L'])<.01 and np.isfinite(a).all()
        paths.append(d);mats.append(a)
    a,b=mats
    assert np.array_equal(a[:,0],b[:,0])
    near=a[:,8:11].sum(1)/a[0,1];blank=b[:,8:11].sum(1)/b[0,1]
    tail=a[:,0]>=a[-1,0]-min(25.,c['L']*.10)
    floor=max(np.max(blank[tail]),np.ptp(near[tail]))
    xy=dB(near[-1]/floor) if floor>0 else None
    delta=-dB(a[-1,[1,3,4]].sum()/b[-1,[1,3,4]].sum())
    np.savez_compressed(OUT/(c['case']+'_'+tag+'.npz'),active=a,blank=b)
    return dict(**info,tier=tag,dx_um=h,dz_um=dz,pad_um=pad,pade=order,launch0=a[0,1],active_norm=near[-1],blank_norm=blank[-1],
        active_local_db=dB(near[-1]),blank_local_db=dB(blank[-1]),floor_db=dB(floor),margin_db=xy,
        active_fund_local_db=dB(a[-1,8]/a[0,1]),through_guided_delta_db=delta,active_core_check=slices[0]['core'],
        active_neighbour_check=slices[0]['neighbour'],blank_neighbour_check=slices[1]['neighbour'],
        direct_forward=not c['passive_reversed'],guide_orientation='projected axis-aligned; shear and twist not modeled',
        active_path=paths[0].relative_to(S).as_posix(),blank_path=paths[1].relative_to(S).as_posix(),
        active_sha=sha(paths[0]/'out.mon'),blank_sha=sha(paths[1]/'out.mon'),active_index_sha=slices[0]['sha'],blank_index_sha=slices[1]['sha'])
def main(opts):
    cases=[geometry(*r) for r in panel()]
    OUT.mkdir(exist_ok=True,parents=True)
    if not (OUT/'windows.json').exists():jwrite(OUT/'windows.json',cases)
    else:assert jread(OUT/'windows.json')==json.loads(json.dumps(cases,default=lambda a:a.tolist()))
    rows=[];summary=[]
    for c in cases:
        print('geometry',c['case'],c['active_kind'],c['passive_kind'],round(c['mid_plane_deviation_um'],6),flush=True)
        if opts.geometry:continue
        each=[]
        for settings_ in settings(c):
            r=solve(c,*settings_,run=opts.run)
            if not r:continue
            each.append(r);rows.append(r)
            cwrite(OUT/'arc_signals.csv',rows)
            print(c['case'],settings_[0],r['active_local_db'],r['margin_db'],flush=True)
        if each:
            span=float(np.ptp([v['active_local_db'] for v in each]))
            margin=min(v['margin_db'] for v in each if v['margin_db'] is not None)
            ok=len(each)==len(settings(c)) and margin>=10 and span<=3 and not c['passive_reversed']
            summary.append(dict(case=c['case'],source=c['source'],receiver=c['receiver'],number=len(each),
                      min_contrast_db=margin,spread_db=span,qualified_local=ok,reversed_passive=c['passive_reversed'],
                      complete_route_valid=False,absolute_pair_db=None))
            cwrite(OUT/'arc_coverage.csv',summary)
    if opts.final:assert len(rows)==sum(len(settings(c)) for c in cases)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['geometry','run','final']:p.add_argument('--'+k,action='store_true')
    main(p.parse_args())


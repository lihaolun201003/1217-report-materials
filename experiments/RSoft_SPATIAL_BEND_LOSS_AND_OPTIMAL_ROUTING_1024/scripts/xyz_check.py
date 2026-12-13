"""Cartesian control with a truly noncoplanar analytic E followed by a rotated E.
The initial and final tangent is +Z_CAD, so no tilted port is needed. The ends
are flush with z, in between the square is approximated in the XY cut. This is
a direct low-angle comparison, not an exact Maxwell reference or a board part.
"""
from xt_native import execute_aux
from beam import make,seg,block,exact_source
from sweep import design
from spatial import measure
from postbeam import *
import re
from scipy.spatial.transform import Rotation

DEST=CV/'xyz'
JOBS={'C':(.35,1.,24.5),'M':(.25,1.,24.),'F':(.25,.5,24.),'U':(.20,.5,24.),
      'square':(.25,1.,24.),'pad':(.25,1.,30.),'direct':(.25,1.,24.)}
def specimen():
    d=design(5,50,15,'E')
    pieces=[];M=np.diag([1.,-1.,-1.])
    for r in [np.eye(3),M]:
        origin=np.array(d['stats']['end_mm']) if r[1,1]<0 else np.zeros(3)
        for a in d['analytic']:
            pieces.append(dict(kind='inclined_arc',start=origin+r@a['p'],end=origin+r@a['q'],
                             center=origin+r@a['center'],radius_mm=15.,sweep_rad=a['angle_rad'],axis=r@a['normal']))
    d=measure(pieces);A=d['analytic'][0];R=np.array([A['frame_x'],A['frame_y'],A['t']])
    assert np.linalg.norm(R@d['stats']['t_out']-[0,0,1])<1.e-10
    return d,R
def sample(a,R):
    center=R@a['center']*1000.;rad=R@(np.subtract(a['p'],a['center']))*1000.
    b=R@a['normal']
    ang=np.linspace(0,a['angle_rad'],401)
    turn=Rotation.from_rotvec(ang[:,None]*b)
    xyz=center+turn.apply(rad)
    direction=turn.apply(R@a['t'])
    assert min(direction[:,2])>.995
    spans=7.*np.sqrt(1+(direction[:,:2]/direction[:,2:])**2)
    return xyz,spans
def polynomial(z,w):
    z=(z-z[0])/(z[-1]-z[0])
    span=w[-1]-w[0]
    if abs(span)<1.e-8:
        assert np.ptp(w)<1.e-6
        return None,0.
    v=(w-w[0])/span
    # Exact endpoints and a polynomial interior representation of each conic.
    P=np.column_stack([z**(j+1)*(1-z) for j in range(5)])
    c,*_=np.linalg.lstsq(P,v-z,rcond=None)
    err=max(abs((z+P@c-v)*span));assert err<2.e-6,err
    expr=f'{c[-1]:.15g}'
    for t in c[-2::-1]:expr=f'({t:.15g}+z*({expr}))'
    return 'z+z*(1-z)*'+expr,err
def build(t,what):
    d,R=specimen(); dx,dz,pad=JOBS[t]
    seq=d['sequence']
    opts=dict(dx=dx,dz=dz,pad=pad)
    if t=='direct':opts.update(order=2,pade_form='PADE_DIRECT')
    raw=exact_source(make(seq,ref=what!='frame',**opts)).decode().replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    if what!='lab':return raw.encode(),dict(length_um=200.+sum(v[0] for v in seq))
    begin,rest=raw.split('segment 1\n',1)
    end=rest.split('end pathway\n',1)[1]
    defs=[];segments=[seg(1,0,100)]; cuts=[];fitmax=0.;track=[]
    for k,a in enumerate(d['analytic']):
        P,B=sample(a,R);P[:,2]+=100.
        track.append(P)
        if t=='square':B[:]=7.
        data={}
        for j,(tag,x) in enumerate(zip(['position_taper','position_y_taper','width_taper','height_taper'],np.column_stack([P[:,:2],B]).T)):
            name=['x','y','width','height'][j]
            data['begin.'+name]=round(x[0],11);data['end.'+name]=round(x[-1],11)
            expr,e=polynomial(P[:,2],x);fitmax=max(fitmax,e)
            if expr is None:continue
            n=len(defs)+1
            data[tag]=f'TAPER_USER_{n}'
            defs.append(block(f'user_taper {n}',dict(type='UF_EXPRESSION',expression=expr,xpoints=4097)))
        segments.append(seg(k+2,P[0,2],P[-1,2],**data))
        for j in [40,200,360]:
            cuts.append(dict(arc=k,xyz=P[j],wh=B[j]))
    x,y,z=P[-1]; z+=100.; p=np.concatenate(track)
    segments.append(seg(len(segments)+1,z-100.,z,**{'begin.x':x,'end.x':x,'begin.y':y,'end.y':y}))
    for key,v in dict(boundary_min=math.floor(p[:,0].min()/dx+1.e-6)*dx-pad,boundary_max=math.ceil(p[:,0].max()/dx-1.e-6)*dx+pad,
                  boundary_min_y=math.floor(p[:,1].min()/dx+1.e-6)*dx-pad,boundary_max_y=math.ceil(p[:,1].max()/dx-1.e-6)*dx+pad).items():
        begin=re.sub('^'+key+r' = .+$',key+' = '+str(round(v,10)),begin,flags=re.MULTILINE)
    raw=begin+'\n'.join(defs+segments)+block_path(len(segments))+end
    return raw.encode('ascii'),dict(cuts=cuts,output_xy=[x,y],max_polynomial_error_um=fitmax,length_um=z)
def block_path(n):
    return '\npathway 1\n'+''.join(f'\t{i}\n' for i in range(1,n+1))+'end pathway\n'
def check(t,pilot=False):
    raw,meta=build(t,'lab')
    dx=JOBS[t][0]
    out=[]
    for j,q in enumerate(meta['cuts']):
        x,y,z=q['xyz']
        arg=['index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXY',f'domain_min={z:.10f}',f'domain_max={z:.10f}']
        d,r=execute_aux(f'index_{t}_{j}',raw,dict(tier=t,station=j),args=arg,expected=['out.ipf'],label='xyz')
        assert r['success'],r['errors'][:2]
        u,v,n,s=read_field(d/'out.ipf');w=(n-1.5)/.0065
        m=w.sum();assert m>0
        x0=(w@u).sum()/m;y0=(v@w).sum()/m
        a,b=w.sum(1).max()*dx,w.sum(0).max()*dx
        area=m*dx**2
        err=np.hypot(x0-x,y0-y);dw=max(abs(np.subtract([a,b],q['wh'])))
        passed=bool(err<.01 and abs(s-z)<.02 and dw<.015 and abs(area-np.prod(q['wh']))<.16)
        out.append(dict(tier=t,arc=q['arc'],z_um=z,actual_z_um=s,x_um=x,y_um=y,native_x_um=x0,native_y_um=y0,
                  err_um=err,width_um=a,height_um=b,expected_width_um=q['wh'][0],expected_height_um=q['wh'][1],
                  area_um2=area,err_w_um=dw,passed=passed,index_sha256=sha(d/'out.ipf')))
        print('index',t,j,'err',err,dw,'pass',passed,flush=True)
        if not passed or pilot:break
    cwrite(DEST/f'index_{t}.csv',out)
    return out
def solve(t):
    raw,info=build(t,'lab')
    dx,dz,pad=JOBS[t]
    checks=check('M' if t in ('F','direct') else t)
    assert all(r['passed'] for r in checks) and len(checks)==12
    dct={}
    for label in ['straight','frame','lab']:
        raw,meta=build(t,label)
        ident='M' if t=='square' and label!='lab' else t
        d,v=execute_aux(ident+'_'+label,raw,dict(tier=ident,kind=label),args=[f'monitor_step_size={dz}'],label='xyz')
        assert v['success']
        m=read_monitor(d)
        assert abs(m[-1,0]-meta['length_um'])<dz+.01 and m[0,1]>.9999 and not np.any(~np.isfinite(m))
        data=project(d/'out.fld',*meta.get('output_xy',[0,0]))
        end=powers(m)[-1]
        file=np.array([data[k] for k in ['file_fund','file_guided','file_window']])
        assert abs(data['z_file_um']-m[-1,0])<.02
        delta=db(file,end)
        assert max(abs(delta[:2]-delta[2]))<.002
        dct[label]=dict(power=end,tail=powers(m)[-int(70/dz):],file=file,dir=d.relative_to(S).as_posix(),
                        z_um=m[-1,0],launch=m[0,1],monitor_sha256=v['outputs']['out.mon'],field_sha256=v['outputs']['out.fld'])
        (DEST/(ident+'_'+label+'.ind')).write_bytes(raw)
    out=[]
    for i,scope in enumerate(['fund','guided','window']):
        a,b,c=[dct[k] for k in ['straight','frame','lab']]
        losses=lambda key:db(dct[key]['power'][i],a['power'][i])
        replay=lambda key:db(dct[key]['file'][i],a['file'][i])
        span=lambda key:np.ptp(db(dct[key]['tail'][:,i],a['tail'][:,i]))
        out.append(dict(tier=t,scope=scope,dx_um=dx,dz_um=dz,pad_um=pad,max_refit_um=info['max_polynomial_error_um'],
                 index_error_um=max(r['err_um'] for r in checks),lab_db=losses('lab'),frame_db=losses('frame'),
                 delta_db=losses('lab')-losses('frame'),lab_file_db=replay('lab'),frame_file_db=replay('frame'),
                 lab_tail_span_db=span('lab'),frame_tail_span_db=span('frame'),n0=a['launch'],
                 **{k+'_raw':v['dir'] for k,v in dct.items()},**{k+'_monitor_sha256':v['monitor_sha256'] for k,v in dct.items()}))
    return out
if __name__=='__main__':
    DEST.mkdir(exist_ok=True,parents=True)
    d,R=specimen();jwrite(DEST/'analytic.json',dict(**d,basis=R.tolist()))
    if '--pilot' in sys.argv:print(check('M',True))
    elif '--run' in sys.argv:
        results=[]
        for t in ['C','M','F','U','square','pad','direct']:
            results.extend(solve(t));cwrite(DEST/'comparison.csv',results)
            print(t,results[-3]['lab_db'],results[-3]['frame_db'],flush=True)
    else:
        for tier in JOBS:
            b,m=build(tier,'lab')
            print(tier,len(b),m['max_polynomial_error_um'],m['length_um'],m['output_xy'])


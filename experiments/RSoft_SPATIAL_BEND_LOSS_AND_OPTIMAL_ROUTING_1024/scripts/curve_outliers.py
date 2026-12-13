"""Native response at curvature-sensitive real crossings revealed by the
independent shape study. Data-selected stress tests, not blind predictions.
Coordinates and arcs come from the original geometry, not a surrogate fit.
"""
from curve581 import archive,angle,exact_source,read_monitor,read_field,execute_aux
from common import *
from event_trace import D,J,SCOPES
from cross_curves import restore
import re,argparse
O=D/'curvature_panel/native'
LABEL='junction_native'
GROUPS=[('G4',29,'a'),('G4',29,'b'),('variable_radius',406,'b'),('variable_radius',406,'a')]
def inputs():
    geo=cread(D/'curvature_panel/applicability.csv')
    return {(r['board'],int(r['event']),r['arm']):r for r in geo}
def coords(t,k,z):
    phi=math.asin(math.sin(t)+k*z) if k else t
    x=z*math.tan(t) if not k else (math.cos(t)-math.cos(phi))/k
    return x,phi
def conditions(v,curved):
    t=math.radians(float(v['theta_deg']))
    a,b=[float(v[k]) if curved else 0. for k in ('k1_um_inv','k2_aligned_um_inv')]
    assert abs(t)<.28 and v['status']=='in_domain'
    return [(0.,a),(t,b)]
def model(v,curved,live,h=.25,dz=.35,span=26.):
    t=math.radians(float(v['theta_deg']));L=span/math.tan(abs(t))
    # Use only the global physical settings, file inputs and monitors.
    src=exact_source(archive(False,live).read_text().encode()).decode()
    src=src.replace('pade_form = PADE_DIRECT\n','')
    assert 'pade_form' not in src
    st='launch_align_file = 1\nlaunch_tilt = 1\n'
    for i,(t,k) in enumerate(conditions(v,curved),1):
        x0,u=coords(t,k,-L);x1,w=coords(t,k,L)
        assert max(abs(x0),abs(x1))<40
        assert max(abs((y-t)/k) for y in (u,w))<float(v[f'available{i}_um']) if k else L/math.cos(t)<float(v[f'available{i}_um'])
        lines=[f'segment {i}',f'\tbegin.x = {x0:.12f}','\tbegin.y = 0','\tbegin.z = 0',
            f'\tend.x = {x1:.12f}','\tend.y = 0',f'\tend.z = {2*L:.12f}']
        if k:
            lines+=['\tposition_taper = TAPER_ARC','\tarc_type = ARC_FREE',f'\tarc_radius = {abs(1/k):.12f}',
                    f'\tarc_iangle = {math.degrees(u):.12f}',f'\tarc_fangle = {math.degrees(w):.12f}']
        else:
            wx=7./math.cos(t)
            lines+=[f'\tbegin.width = {wx:.12f}',f'\tend.width = {wx:.12f}']
        if not live and i==2:lines+=['\tprofile_type = PROF_INACTIVE']
        lines+=['end segment']
        s=re.search(rf'(?ms)^segment {i}\n.*?^end segment',src)[0]
        src=src.replace(s,'\n'.join(lines))
    for var,val in [('grid_size',h),('grid_size_y',h),('step_size',dz),('slice_output_format','OUTPUT_NONE')]:
        src,n=re.subn(rf'(?m)^{var} = .*$',var+' = '+str(val),src);assert n==1
    return (st+src).encode(),L
def lookup(name,raw,info,cmd,expected,run):
    if run:d,m=execute_aux(name,raw,info,args=cmd,label=LABEL,expected=expected)
    else:
        found=[p for p in (S/LABEL/name).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(raw)
                and jread(p)['success'] and jread(p)['args'][-len(cmd):]==cmd]
        if not found:return None
        d=found[-1].parent;m=jread(found[-1])
    assert m['success'] and m['design_sha256']==sha(raw) and all(sha(d/k)==m['outputs'][k] for k in expected)
    (O/(name+'_'+sha(raw)[:10]+'.ind')).write_bytes(raw)
    return d
def tag(v):return 'j'+v['board']+'_'+v['event']+v['arm']
def inspect(v,run):
    h=.05;n=0
    for curved in [True,False]:
        raw,L=model(v,curved,True)
        for f in [-.68,.68]:
            z=L*(1.+f)
            g=conditions(v,curved);p=[coords(t,k,z-L) for t,k in g]
            assert abs(p[0][0]-p[1][0])>12
            args=['index_profile=1',f'domain_min={z:.11f}',f'domain_max={z:.11f}','slice_display_mode=DISPLAY_CONTOURMAPXY',
                 f'grid_size={h}',f'grid_size_y={h}','boundary_min=-32','boundary_max=32','boundary_min_y=-7','boundary_max_y=7']
            d=lookup(tag(v)+'_idx_'+str(n),raw,dict(key=tag(v),curved=curved,f=f),args,['out.ipf'],run)
            n+=1
            if d is None:continue
            x,y,b,plane=read_field(d/'out.ipf');u=(b-1.5)/.0065
            assert abs(plane-z)<.05
            for j,(x0,ang) in enumerate(p):
                sel=abs(x-x0)<5.
                a=u[:,sel]
                cx=np.sum(a*x[sel][None,:])/a.sum()
                w=np.median(a[abs(y)<2].sum(1))*h*math.cos(ang)
                height=np.median(u[:,abs(x-x0)<2].sum(0))*h
                r=dict(tag=tag(v),source=v['source'],curved=curved,z=plane,z_expected=z,arm=j+1,x_expected=x0,x_actual=cx,
                   normal_width_um=w,height_um=height,pass_geometry=bool(abs(cx-x0)<.01 and abs(w-7)<.003 and abs(height-7)<.003),
                   ipf_sha256=sha(d/'out.ipf'),folder=d.relative_to(S).as_posix())
                yield r
def quartet(v,h,dz,span,run):
    effects={};rows=[]
    for curved in (True,False):
        obs={}
        for live in (False,True):
            raw,L=model(v,curved,live,h,dz,span)
            k=conditions(v,curved)[0][1]
            name=tag(v)+('_arc' if curved else '_line')+('_pair' if live else '_single')
            p=dict(tag=tag(v),incident=int(v['source']),neighbor=int(v['neighbor']),curved=curved,pair=live,dx=h,dz=dz,span=span)
            cmd=[f'monitor_step_size={dz}']
            d=lookup(name,raw,p,cmd,['out.fld','out.mon'],run)
            if d is None:return
            a=read_monitor(d);obs[live]=a
            assert len(a)>100 and a[0,1]>.9995 and abs(a[-1,0]-2*L)<dz+.02
            rec=restore(d,k,L,1.50325)
            rows.append(dict(**p,**rec,z_um=a[-1,0],fund_in=a[0,1],fund_end=a[-1,1],oddx_end=a[-1,3],
                      oddy_end=a[-1,4],total_end=a[-1,2],monitor_sha=sha(d/'out.mon'),field_sha=sha(d/'out.fld'),
                      path=d.relative_to(S).as_posix()))
        a,b=obs[True],obs[False]
        assert np.array_equal(a[:,0],b[:,0])
        for sc,cols in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
            on=a[:,cols].sum(axis=1);off=b[:,cols].sum(axis=1)
            s=-10*np.log10((on/on[0])/(off/off[0]))
            label=sc+('_arc' if curved else '_tangent')
            effects[label+'_db']=s[-1]
            effects[label+'_span_db']=np.ptp(s[a[:,0]>a[-1,0]-10])
    for sc in [*SCOPES,'window']:effects[sc+'_delta_db']=effects[sc+'_arc_db']-effects[sc+'_tangent_db']
    out=dict(tag=tag(v),incident=int(v['source']),neighbor=int(v['neighbor']),angle_deg=v['theta_deg'],
           dx=h,dz=dz,span=span,**effects)
    print(utc(),tag(v),h,dz,span,np.round([out[k+'_delta_db'] for k in SCOPES],6),flush=True)
    return rows,out
def main(run,final,index_only):
    O.mkdir(parents=True,exist_ok=True);records=inputs()
    # Event 29 in G4 is geometrically the same as 508 in variable_radius.
    for side in 'ab':
        q=records['G4',29,side];p=records['variable_radius',508,side]
        assert q['source']==p['source'] and q['neighbor']==p['neighbor'] and conditions(q,True)==conditions(p,True)
    rows=[];pairs=[];indices=[]
    for g in GROUPS:
        v=records[g]
        indices.extend(inspect(v,run))
        if indices:cwrite(O/'index.csv',indices)
        assert all(r['pass_geometry'] for r in indices)
    if final:assert len(indices)==32
    if index_only:return
    for h,dz,span in [(.25,.35,26),(.175,.175,26),(.25,.35,34)]:
        for g in GROUPS:
            r=quartet(records[g],h,dz,span,run)
            if r:
                rows.extend(r[0]);pairs.append(r[1])
                cwrite(O/'ports.csv',rows);cwrite(O/'response.csv',pairs)
    if final:assert len(rows)==48 and len(pairs)==12
if __name__=='__main__':
    main('--run' in sys.argv,'--final' in sys.argv,'--index-only' in sys.argv)

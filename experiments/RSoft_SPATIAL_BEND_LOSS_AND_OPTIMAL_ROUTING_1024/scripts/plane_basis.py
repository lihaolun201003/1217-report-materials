"""Odd-mode orientation at real bends measured from native *complex* monitors.

The odd x,y signs are fixed by a first moment, not chosen to fit the data.
Rotate only the measurement basis; the 2-vector power must not change.
"""
from postbeam import *
from spatial import G
from collections import Counter
BASE=ME/'bend_planes'
def sign_choice():
    modes=[]
    for key in BFILES:
        x,y,f,z=read_field(BASIS/key)
        assert np.max(abs(f.imag))<1.e-10
        modes.append(f.real)
    w=np.array(modes)
    coords=np.stack(np.meshgrid(x,y))
    area=(x[1]-x[0])*(y[1]-y[0])
    M=np.einsum('iab,jab,ab->ij',w[1:],coords,w[0])*area
    assert min(abs(np.diag(M)))>1. and max(abs(M[1,0]),abs(M[0,1]))<1.e-8
    signs=np.sign(M.diagonal())
    jwrite(BASE/'signs.json',dict(test='first moment of even times odd real scalar file',moment_um=M,signs=signs,
        basis=[sha(BASIS/f) for f in BFILES]))
    return signs
def select(geo):
    for h,r in geo.items():
        if r['kind']=='skew_turn':
            a,b=[i for i,p in enumerate(r['analytic']) if p['kind']=='inclined_arc']
            assert a+1==b
            yield h,'E',b
        if r['kind']=='through_ramp' and r['stats']['n_inclined_arcs']==1:
            k,=[i for i,p in enumerate(r['analytic']) if p['kind']=='tilted_arc']
            yield h,'F',k
def angles(seq,index):
    pre=next(a for a in reversed(seq[:index]) if abs(a[1])+abs(a[2])>1.e-10)
    def deg(v):return np.degrees(np.arctan2(v[2],v[1]))
    a=deg(pre);b=deg(seq[index])
    return a,b,(b-a+180)%360-180
def measure(mon,station,step,phi,sign):
    i=np.argmin(abs(mon[:,0]-station))
    m=mon[i]
    assert abs(m[0]-station)<step*.505+.01
    A=sign*np.sqrt(m[3:5])*np.exp(1j*np.deg2rad(m[6:8]-m[5]))
    c=math.cos(math.radians(phi));s=math.sin(math.radians(phi))
    z=np.array([[c,s],[-s,c]])@A
    par,trans=abs(z)**2
    odd=m[3]+m[4]
    assert abs(par+trans-odd)<1e-12
    return dict(z_um=m[0],offset_um=m[0]-station,line_number=int(i)+6,window=m[2],fund=m[1],oddX=m[3],oddY=m[4],
           phiX_deg=m[6]-m[5],phiY_deg=m[7]-m[5],total_odd=odd,parallel=par,transverse=trans,
           transverse_share=trans/odd if odd>1.e-8 else None)
def collect(final):
    BASE.mkdir(exist_ok=True,parents=True)
    signs=sign_choice()
    data=jread(G/'centerlines.json')
    sources={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    models={z:{r['id']:r for r in cread(ME/'turn_modes'/(z+'.csv')) if r['source']=='real'} for z in ['s28w','h28w']}
    stations=[];out=[]
    for h,group,j in select(data):
        r=data[h];a=r['analytic'][j];seq=r['sequence']
        last,angle,difference=angles(seq,j)
        meta=dict(id=h,family=group,index=j,pre_angle_deg=last,turn_angle_deg=angle,rotation_deg=difference,
            plane_gap_deg=min(abs(difference),180-abs(difference)),length_um=seq[j][0])
        for tier in ['C','M','F','U','X','Z']:
            if (h,tier) not in sources:continue
            u=sources[h,tier];d=S/u['path']
            assert sha(d/'out.mon')==u['monitor_sha256']
            m=read_monitor(d);lead=float(u['lead_um']);dz=float(u['dz_um'])
            enter=lead+a['s0_mm']*1000;exit=lead+a['s1_mm']*1000
            prior=measure(m,enter,dz,last,signs)
            before=measure(m,enter,dz,angle,signs)
            after=measure(m,exit,dz,angle,signs)
            assert abs(prior['total_odd']-before['parallel']-before['transverse'])<1.e-12
            for name,state in [('entry',before),('exit',after)]:
                stations.append(dict(id=h,grid=tier,station=name,**state,monitor_sha256=u['monitor_sha256']))
            obs=dict(**meta,grid=tier,old_basis_parallel=prior['parallel'],old_basis_transverse=prior['transverse'],
                entry_odd=before['total_odd'],turn_basis_parallel=before['parallel'],turn_basis_transverse=before['transverse'],
                entry_transverse_share=before['transverse_share'],projection_only_change=before['transverse']-prior['transverse'],
                exit_odd=after['total_odd'],exit_parallel=after['parallel'],exit_transverse=after['transverse'],
                observed_change=after['total_odd']-before['total_odd'],
                guided_power_change=after['fund']+after['total_odd']-before['fund']-before['total_odd'],
                entry_um=enter,exit_um=exit,entry_offset_um=before['offset_um'],exit_offset_um=after['offset_um'])
            if group=='F':
                for label,bank in models.items():
                    v=bank[h]
                    assert abs(float(v['central_arc_um'])-seq[j][0])<.00001
                    for role in ['parallel','transverse']:
                        t=float(v['entry_test_'+role])
                        obs[label+'_'+role]=t
                        obs[label+'_'+role+'_diff']=t-before[role]
            out.append(obs)
        read_monitor.cache_clear()
    cwrite(BASE/'monitor_samples.csv',stations)
    cwrite(BASE/'rotated_measurements.csv',out)
    summary=[]
    for name in ['E','F']:
        for tier in ['C','M','F','U','X','Z']:
            sel=[u for u in out if u['family']==name and u['grid']==tier]
            if final and tier in 'CMFU':assert len(sel)==(29 if name=='E' else 84)
            if not sel:continue
            def vector(k):return np.array([r[k] for r in sel if r[k] is not None])
            o=dict(family=name,grid=tier,n=len(sel))
            for k in ['plane_gap_deg','entry_odd','entry_transverse_share','turn_basis_transverse','old_basis_transverse',
                      'turn_basis_parallel','observed_change','guided_power_change','exit_odd']:
                x=vector(k);o[k+'_n']=len(x)
                if len(x):o.update({k+'_'+i:f(x) for i,f in [('min',min),('median',np.median),('max',max)]})
            if name=='F':
                for level in models:
                    err=abs(vector(level+'_transverse_diff'))
                    o[level+'_mean_abs_error']=np.mean(err);o[level+'_max_abs_error']=max(err)
            print(name,tier,len(sel),np.round([o.get(k+'_median') for k in ('plane_gap_deg','entry_odd','entry_transverse_share','exit_odd')],6))
            summary.append(o)
    cwrite(BASE/'native_summary.csv',summary)
if __name__=='__main__':collect('--final' in sys.argv)


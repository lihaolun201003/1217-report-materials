"""Stress-priority 393/396 arcs. Counter-directional XT is not a BPM output.
A source-following effective index probe checks local forward leakage only.
"""
from xt_native import *
from postbeam import read_field

def arc_window(L=1600,step=10):
    tag='Z1778'; rr=board(tag)
    def arc(i,idx):
        return measure(unpack(rr[i-1]['parts'][2]))['analytic'][idx]
    a=arc(396,3);b=arc(393,1)
    ca=np.array(a['center']);cb=np.array(b['center']); r=a['radius_mm']
    assert r==b['radius_mm']==15
    dxy=cb[:2]-ca[:2]
    offset=np.array([-dxy[1],dxy[0]])/np.linalg.norm(dxy)*math.sqrt(r*r-np.dot(dxy,dxy)/4)
    mid=(ca[:2]+cb[:2])/2
    point=min([mid+offset,mid-offset],key=lambda p:math.dist(p,[12.191454,90.782822]))
    p=np.r_[point,ca[2]];q=np.r_[point,cb[2]]
    assert math.dist(point,[12.191454,90.782822])<1.e-3
    na=np.array(a['normal']);nb=np.array(b['normal'])
    assert abs(na[2])==1 and abs(nb[2])==1
    t=unit(np.cross(na,p-ca));t2=unit(np.cross(nb,q-cb))
    assert angle(t,t2)>175
    pts=[]
    for s in np.linspace(-L/2,L/2,round(L/step)+1):
        r0=Rotation.from_rotvec(na*s/(1000*r))
        p1=ca+r0.apply(p-ca)
        t1=r0.apply(t);ex=np.cross([0.,0.,1.],t1)
        def passive(x):return cb+Rotation.from_rotvec(nb*x/r).apply(q-cb)
        x=brentq(lambda u:t1@(passive(u)-p1),-2.,2.)
        y=passive(x)
        for e,point1,c in [(a,p1,ca),(b,y,cb)]:
            v=math.radians(angle(np.subtract(e['p'],c),point1-c))+math.radians(angle(np.subtract(e['q'],c),point1-c))
            assert abs(v-e['angle_rad'])<1.e-7
        pts.append([float(ex@(y-p1)*1000),float((y[2]-p1[2])*1000),s+L/2])
    return dict(tag=tag,source=396,other=393,ipart=2,jpart=2,iprim=3,jprim=1,center=p,armcenter=q,L=L,path=pts,
        local_gap_um=math.dist(p,q)*1000,physical_directed_angle_deg=angle(t,t2),active_axis_angle_deg=180-angle(t,t2),
        passive_path_reversed=True,source_kx_um_inv=na[2]/(r*1000.),piece_step_um=step)

def counter_design(c,h,dz,pad,active):
    x,y,z=np.array(c['path']).T
    w=math.ceil(max(abs(np.r_[x,y]))+pad+8)
    deck=make([[c['L'],c['source_kx_um_inv'],0]],dx=h,dz=dz,pad=w-8,lead=0)
    deck=deck.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE').decode()
    for k,v in dict(boundary_min=math.floor((min(x)-pad)/h)*h,boundary_max=math.ceil((max(x)+pad)/h)*h,
                boundary_min_y=-math.ceil(pad/h)*h,boundary_max_y=math.ceil((max(y)+pad)/h)*h).items():
        deck=re.sub('^'+k+r' = .+$',k+' = '+str(v),deck,flags=re.MULTILINE)
    for j,(p,q) in enumerate(zip(c['path'],c['path'][1:]),3):
        props={end+'.'+coord:round(float(v),11) for end,pt in [('begin',p),('end',q)] for coord,v in zip('xyz',pt)}
        props['combine_mode']='COMBINE_ADD'
        slope=(q[0]-p[0])/(q[2]-p[2])
        props['begin.width']=props['end.width']=7*math.sqrt(1+slope*slope)
        if not active:props['profile_type']='PROF_INACTIVE'
        deck+='\n'+block(f'segment {j}',props)
    deck+='pathway 2\n'+''.join(f'\t{i}\n' for i in range(3,len(x)+2))+'end pathway\n'
    for i in range(3):deck+=block(f'monitor {8+i}',dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[i],monitor_tilt=1))
    return exact_source(deck.encode('ascii'))
def run_counter():
    c=arc_window()
    jwrite(X/'counter_probe.json',c)
    for h,dz,pad in [(.35,.5,21.),(.25,.5,24.)]:
        for active in [True,False]:
            deck=counter_design(c,h,dz,pad,active)
            info=dict(case='396_393',dx=h,dz=dz,pad=pad,pade=0,active=active)
            plane=c['L']/2
            d0,r=execute_aux('index_396_393',deck,info,args=['index_profile=1',f'domain_min={plane}',f'domain_max={plane}','slice_display_mode=DISPLAY_CONTOURMAPXY'],expected=['out.ipf'],label='xt_counter')
            assert r['success']
            xx,yy,n,_=read_field(d0/'out.ipf')
            for q,n0 in [(0,1.5065),(50,1.5065 if active else 1.5)]:
                assert abs(n[np.argmin(abs(yy-q)),np.argmin(abs(xx))]-n0)<1.e-5
            d,m=execute_aux('bp_396_393',deck,info,args=[f'monitor_step_size={dz}'],label='xt_counter')
            if not m['success']:break
            f=np.loadtxt(d/'out.mon',skiprows=5)
            assert f.shape[1]==11 and np.isfinite(f).all() and abs(f[-1,0]-c['L'])<.01
if __name__=='__main__':
    if '--run' in sys.argv:run_counter()
    else:
        c=arc_window();print(c['source_kx_um_inv'],c['local_gap_um'],c['physical_directed_angle_deg'],c['path'][0],c['path'][-1])


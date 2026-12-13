"""Width-corrected local forward probes. Preserve the uncorrected angled
windows as a geometry sensitivity; a forward probe cannot resolve backward XT."""
from xt_native import *
from postbeam import read_field
from xt_counter import arc_window

def normalized(c,h,dz,pad,order=0):
    p=np.array(c['path'])
    slope=np.diff(p[:,:2],axis=0)/np.diff(p[:,2:],axis=0)
    widths=7*np.sqrt(1+slope**2)
    return widths

def corrected(c,h,dz,pad,active,order):
    raw=exact_source(design(c,h,dz,pad,active,order)).decode()
    widths=normalized(c,h,dz,pad,order)
    for i,(w,t) in enumerate(widths,2):
        spec=f'segment {i}\n'
        add=''.join(f'\t{a}.{b} = {v:.12f}\n' for a in ('begin','end') for b,v in [('width',w),('height',t)])
        assert raw.count(spec)==1
        raw=raw.replace(spec,spec+add)
    if order==2:raw=raw.replace('pade_order = 2','pade_order = 2\npade_form = PADE_DIRECT')
    return raw.encode('ascii')

def run():
    for h,dz,pad,order in [(.35,.5,21,0),(.25,.25,24,0),(.25,.25,24,2),(.25,.5,24,0),(.25,.5,28,0)]:
        for name,c in cases().items():
            if c['active_axis_angle_deg']<1.e-6:
                if dz!=.5 or (pad==28 and name!='178_391'):continue
            elif dz==.5 and h==.25:continue
            for active in [True,False]:
                mat=corrected(c,h,dz,pad,active,order)
                data=dict(case=name,dx=h,dz=dz,pad=pad,pade=order,active=active,normal_correction=True)
                if order==0:
                    plane=c['L']/2
                    d0,r=execute_aux('index_'+name,mat,data,args=['index_profile=1',f'domain_min={plane}',f'domain_max={plane}','slice_display_mode=DISPLAY_CONTOURMAPXY'],
                        expected=['out.ipf'],label='xt_normal')
                    assert r['success']
                    x,y,v,z=read_field(d0/'out.ipf')
                    q=np.array(c['path']);centre=np.interp(plane,q[:,2],q[:,0]),np.interp(plane,q[:,2],q[:,1])
                    w=np.argmin(abs(y-centre[1]));e=np.argmin(abs(x-centre[0]))
                    assert abs(v[w,e]-(1.5065 if active else 1.5))<.00002
                    cols=np.sum(v[w]>1.50325)*h
                    if active:
                        target=normalized(c,h,dz,pad)[:,0].mean()
                        assert abs(cols-target)<2*h,(cols,target)
                d,m=execute_aux('bp_'+name,mat,data,args=[f'monitor_step_size={dz}'],label='xt_normal')
                assert m['success']
                f=np.loadtxt(d/'out.mon',skiprows=5)
                assert f.shape[1]==11 and np.isfinite(f).all() and abs(f[-1,0]-c['L'])<.01

def dB(x):return 10*math.log10(x) if x>0 else None
def reduce():
    from collections import defaultdict
    by=defaultdict(dict)
    for tag in ['xt_native','xt_normal','xt_counter']:
        for f in (S/tag).glob('bp_*/*/attempt-*/execution.json'):
            r=jread(f);d=f.parent; a=r['data']
            if not r['success']:continue
            assert all(r['outputs'][p]==sha(d/p) for p in ['out.mon','out.fld','design.ind'])
            n=a['case']
            status=('legacy_launch_lab_width' if n in ['637_75','741_713'] else 'legacy_launch') if tag=='xt_native' else 'normal_width'
            by[n,status,a['dx'],a['dz'],a['pad'],a['pade']][a['active']]=d
    data=cases();data['396_393']=arc_window()
    rows=[]
    for (n,status,dx,dz,pad,order),q in sorted(by.items()):
        if len(q)!=2:continue
        p,z=[np.loadtxt(q[k]/'out.mon',skiprows=5) for k in [True,False]]
        assert np.array_equal(p[:,0],z[:,0]) and p.shape[1]==11 and np.isfinite([p,z]).all()
        assert abs(p[0,1]-z[0,1])<1.e-6 and min(p[0,1],z[0,1])>.98
        den=z[-1,[1,3,4]].sum()
        hit=p[:,8:11].sum(1)/den;blank=z[:,8:11].sum(1)/den
        tail=p[:,0]>=p[-1,0]-min(25.,p[-1,0]*.10)
        floor=max(np.max(blank[tail]),np.ptp(hit[tail]))
        margin=dB(hit[-1]/floor) if floor>0 else None
        if margin is not None and margin>=10:level='candidate_above_control'
        else:level='unresolved'
        c=data[n]; rev=c['passive_path_reversed']
        direct='counterdirectional_not_observed' if rev else 'local_forward_only'
        through=p[-1,[1,3,4]].sum()/den
        rows.append(dict(board=c['tag'],case=n,source=c['source'],other=c['other'],normalization=status,
            length_um=c['L'],directed_angle_deg=c['physical_directed_angle_deg'],center_gap_um=c['local_gap_um'],
            dx_um=dx,dz_um=dz,pad_um=pad,pade_order=order,active_power3=hit[-1],blank_power3=blank[-1],
            through_ratio=through,excess_through_db=-dB(through),through_0_ratio=p[-1,1]/z[-1,1],
            projected_active_db=dB(hit[-1]),projected_blank_db=dB(blank[-1]),projected_active0_db=dB(p[-1,8]/z[-1,1]),
            projected_blank0_db=dB(z[-1,8]/z[-1,1]),tail_span=np.ptp(hit[tail]),floor_power=floor,floor_db=dB(floor),
            contrast_to_floor_db=margin,signal_screen=level,port_scope=direct,route_absolute_xt_db=None,
            active_path=q[True].relative_to(S).as_posix(),control_path=q[False].relative_to(S).as_posix(),
            active_hash=sha(q[True]/'out.mon'),blank_hash=sha(q[False]/'out.mon')))
    for r in rows:
        other=[a for a in rows if a['case']==r['case'] and a['normalization']=='normal_width' and a['pade_order']==r['pade_order']]
        spread=np.ptp([a['projected_active_db'] for a in other]) if len(other)>1 else None
        r['spread_db']=spread
        r['local_pass']=bool(r['normalization']=='normal_width' and r['port_scope']=='local_forward_only'
            and len(set(a['dx_um'] for a in other))>1 and spread is not None and spread<=3 and
            all(a['signal_screen']=='candidate_above_control' for a in other))
    cwrite(X/'native_local_probes.csv',rows)
    print('cases',len(rows),'local pass',sum(a['local_pass'] for a in rows))
if __name__=='__main__':
    if '--run' in sys.argv:run()
    reduce()


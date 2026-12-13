"""New 3-D through-port scalar controls for 40--90 degree planar crossings.
The oblique arm is a material region, NOT an extractable off-axis BPM port.
Its projected width is corrected. At 90 degrees use an exact transverse slab.
Independent of the v2 FullWAVE principal and six-mode reference series.
"""
from xt_native import execute_aux
from beam import *
from postbeam import read_field,compare,read_monitor,powers,db
from collections import defaultdict
import argparse

DEST=ROOT/'03_real_geometry_simulations'/'planar_crossing'
TIERS={'M':(.25,.25,24.,160.,2),'F':(.2,.125,24.,160.,2),
       'U':(.175,.0875,24.5,161.,2),'box':(.25,.25,30.,200.,2),
       'forward':(.25,.25,24.,160.,0),'dz':(.25,.125,24.,160.,2)}
TIERS.update(D0=(.25,.35,24.,52/math.tan(math.radians(40)),2),
             D=(.25,.35,24.,91.,2),DF=(.20,.25,24.,100.,2),
             DU=(.175,.175,24.5,98.,2),DL=(.25,.35,24.,161.,2),DW=(.25,.35,30.,91.,2))
def design(a,tier):
    dx,dz,pad,L,order=TIERS[tier]
    raw=make([[L,0,0]],dx=dx,dz=dz,pad=pad,lead=0,order=order)
    raw=raw.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    if tier.startswith('D'):
        raw=raw.replace(b'pade_order = 2',b'pade_order = 2\npade_form = PADE_DIRECT')
    if tier=='D0':
        raw=raw.replace(b'boundary_min = -24.0',b'boundary_min = -50').replace(b'boundary_max = 24.0',b'boundary_max = 50')
    if a is not None:
        assert 40<=a<=90
        t=math.radians(a)
        if a==90:
            z0=3.5
            x=0.;w=2*pad+4.
        else:
            z0=((pad+2)*math.cos(t)+3.5)/math.sin(t)+1.e-5
            x=z0*math.tan(t);w=7/math.cos(t)
        if tier=='D0':z0=L/2;x=26.
        else:assert 0<z0<L/2 and (a==90 or x-w/2>pad)
        # The same index in the overlap, with no added index increment.
        raw+=b'\n'+seg(2,L/2-z0,L/2+z0,**{'begin.x':-x,'end.x':x,'begin.width':w,'end.width':w}).encode()
    return raw

def simulate(a,tier,probe=False):
    dx,dz,pad,L,order=TIERS[tier]
    raw=design(a,tier)
    name='straight' if a is None else f'a{a:g}'
    desc=dict(angle=a,tier=tier,dx=dx,dz=dz,pad=pad,L=L,pade=order,probe=probe)
    if probe:
        z=L/2
        d,m=execute_aux('section_'+name,raw,desc,args=['index_profile=1',f'domain_min={z}',f'domain_max={z}','slice_display_mode=DISPLAY_CONTOURMAPXY'],
                        expected=['out.ipf'],label='bpm_cross')
        assert m['success'],(d,m['errors'])
        x,y,n,z0=read_field(d/'out.ipf')
        expected=7. if a is None else (7./math.cos(math.radians(a)) if a!=90 else 2*pad+4.)
        at0=n[len(y)//2,:]
        a1=x[at0>1.50325-1.e-6]
        width=abs(a1[-1]-a1[0])
        in_core=n[len(y)//2,len(x)//2]
        check=dict(**desc,center=in_core,max_n=n.max(),min_n=n.min(),width_of_nodes_over_half=width,target_clipped=min(2*pad,expected),ipf=sha(d/'out.ipf'))
        assert abs(in_core-1.5065)<.00001 and n.max()<=1.50651 and abs(width-check['target_clipped'])<2*dx+.01,check
        jwrite(d/'readback.json',check)
        return
    d,m=execute_aux(name,raw,desc,args=[f'monitor_step_size={dz}'],label='bpm_cross')
    assert m['success'],(d,m['errors'])
    f=read_monitor(d)
    assert abs(f[-1,0]-L)<dz+.01 and np.max(f[:,1]+f[:,3]+f[:,4]-f[:,2])<.002
    if np.min(f[:,1])<.8:raise ValueError(f[-1])
    return d

def load_runs():
    index=[]
    runs=defaultdict(dict)
    for p in sorted((S/'bpm_cross').glob('*/*/attempt-*/execution.json')):
        m=jread(p)
        if not m['success']:continue
        d=p.parent;a=m['data']
        if a['probe']:
            if (d/'readback.json').is_file():index.append(jread(d/'readback.json'))
            continue
        assert m['design_sha256']==sha(design(a['angle'],a['tier']))
        assert all(sha(d/f)==m['outputs'][f] for f in ['out.fld','out.mon','design.ind'])
        runs[a['tier']][a['angle']]=d
    if index:cwrite(DEST/'sections.csv',index)
    return runs

def reduce():
    fw=cread(RC/'03_fullwave_angle_sweep/p1_same_grid_center_observables.csv')
    raw=[r for r in fw if r['grid_um']=='0.18' and r['port']=='P2']
    ref={(float(r['angle_deg']),r['scope']):float(r['excess_il_db']) for r in raw if r['excess_il_db']}
    rows=[]
    for tier,runs in load_runs().items():
        if None not in runs:continue
        dx,dz,pad,L,order=TIERS[tier]
        for a,d in sorted(((a,d) for a,d in runs.items() if a is not None)):
            r=compare(d,runs[None],L*.15,L,dz)
            f=read_monitor(d);mon=read_monitor(runs[None])
            p=powers(f);q=powers(mon)
            assert max(abs(p[0]-q[0]))<1.e-6
            loss=db(p/q,p[0]/q[0])
            k=np.argmin(abs(f[:,0]-L/2-10.))
            fw0=ref.get((a,'fund'));fw3=ref.get((a,'guided_relative_only'))
            rows.append(dict(tier=tier,angle_deg=a,dx_um=dx,dz_um=dz,pad_um=pad,length_um=L,
                             pade_order=order,fw018_fund=fw0,fw018_six_relative=fw3,
                             monitor_fund_center_plus_10_um_db=loss[k,0],monitor_guided_center_plus_10_um_db=loss[k,1],
                             fund_minus_fw_db=loss[-1,0]-fw0 if fw0 is not None else None,
                             guided_minus_fw6_db=loss[-1,1]-fw3 if fw3 is not None else None,
                             **r,monitor_sha256=sha(d/'out.mon'),reference_sha256=sha(runs[None]/'out.mon'),
                             local_dir=d.relative_to(S).as_posix()))
    if rows:
        cwrite(DEST/'bpm_native.csv',rows)
        print([(r['angle_deg'],r['tier'],round(r['fund_db'],6),round(r['guided_db'],6),r['fw018_fund']) for r in rows[-5:]])
    return rows

def run(test=False):
    for a in [None,40.,60.,80.,87.5,90.]:simulate(a,'M',True)
    for tier,nodes in [('M',[None,40.,60.,90.]),('D0',[None,40.]),('D',[None,40.,60.,90.])]:
        for a in nodes:simulate(a,tier)
        reduce()
    if test:return
    for tier in ['D','DF','M','forward','DL','DW','DU']:
        simulate(None,tier)
        aa=[float(v) for v in np.arange(40.,90.1,2.5)] if tier in ['D','DF','M'] else [40.,45.,60.,75.,85.,90.]
        for a in aa:simulate(a,tier)
        reduce()
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['run','test','reduce'])
    a=p.parse_args()
    if a.mode=='reduce':reduce()
    else:run(a.mode=='test')


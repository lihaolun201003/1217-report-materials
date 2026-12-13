"""Directed G4 event 581. Test angle-only bias and tilted launch.
Project exactly the two original radius-15-mm arcs around their common
intersection. Matched reference = same primary arc, passive guide inactive.
A launch without the tilt is a negative control, not an optical budget entry.
"""
from xt_native import execute_aux
from postbeam import *
from beam import exact_source
import re
P4=EX/'RSoft_OPTICAL_VALIDATION_PHASE4'
P3=EX/'RSoft_OPTICAL_VALIDATION_PHASE3'
OUT=NR/'planar_crossing/curved'
EVENT=next(t for t in cread(P3/'06_real_geometry_crossing/local_frames.csv') if t['event_id']=='581')
assert EVENT['bpm_secondary_reversed']=='False'
D='e581_g0.175_'
def archive(curved,pair):
    tag=D+('arc_' if curved else 'linear_')+('pair' if pair else 'control')
    f,=(P4/'02_crossing_crosstalk'/tag).glob('*/attempt-*/design.ind')
    return f
def angle(theta,k,half):
    vals=[]
    for z in (-half,half):
        b=math.asin(math.sin(theta)+k*z) if k else theta
        x=(math.cos(theta)-math.cos(b))/k if k else z*math.tan(theta)
        vals.append((x,math.degrees(b)))
    return vals
def design(source,curved,pair,dx,dz,tilt,span):
    f=archive(curved,pair)
    src=exact_source(f.read_text().encode()).decode()
    theta=math.radians(float(EVENT['theta_b_deg']))*(1 if source=='a' else -1)
    half=span/math.tan(abs(theta))
    assert abs(float(EVENT['kappa_a_um_inv'])-float(EVENT['kappa_b_um_inv']))<1.e-15
    k=float(EVENT['kappa_a_um_inv']) if curved else 0.
    for n,t in enumerate((0.,theta),1):
        g0,g1=angle(t,k,half)
        assert max(abs(g0[0]),abs(g1[0]))<45.
        assert (abs(math.radians(g1[1]-g0[1])/k) if k else 2*half/math.cos(t))<min(float(EVENT['available_a_um']),float(EVENT['available_b_um']))
        orig=re.search(rf'(?ms)^segment {n}\n.*?^end segment',src)[0]
        block=orig
        for k0,v in [('begin.x',g0[0]),('end.x',g1[0]),('end.z',2*half)]+([('arc_iangle',g0[1]),('arc_fangle',g1[1])] if curved else []):
            key=re.escape(k0)
            if source=='a' and span==26:assert abs(float(re.search(key+r' = ([\d.e+-]+)',orig)[1])-v)<1.e-8
            block=re.sub(key+r' = [\d.e+-]+',f'{k0} = {v:.12f}',block)
        src=src.replace(orig,block)
    for key,x in [('grid_size',dx),('grid_size_y',dx),('step_size',dz),('slice_output_format','OUTPUT_NONE')]:
        src,n=re.subn(rf'(?m)^{key} = .*$',f'{key} = {x}',src);assert n==1
    src='launch_tilt = '+str(int(tilt))+'\n'+src
    return src.encode(),2*half
def job(source='a',curved=True,dx=.25,dz=.35,tilt=True,span=26,aligned=True):
    files=[];values=[];desc=dict(source=source,curved=curved,dx=dx,dz=dz,tilt=tilt,span=span)
    name='e581_'+source+('_arc' if curved else '_line')
    OUT.mkdir(exist_ok=True,parents=True)
    for pair in [False,True]:
        raw,length=design(source,curved,pair,dx,dz,tilt,span)
        if aligned:raw=b'launch_align_file = 1\n'+raw
        if '--run' in sys.argv:
            d,r=execute_aux(name,raw,dict(**desc,pair=pair,old_sha=sha(archive(curved,pair))),args=[f'monitor_step_size={dz}'],label='bpm_low')
            assert r['success']
        else:
            runs=[p for p in (S/'bpm_low'/name).glob('*/attempt-*/execution.json') if jread(p)['success'] and jread(p)['design_sha256']==sha(raw)]
            if not runs:return
            d=runs[-1].parent
        log=jread(d/'execution.json')
        assert all(sha(d/x)==log['outputs'][x] for x in ('out.mon','out.fld','design.ind'))
        a=read_monitor(d);files.append(d);values.append(a)
        assert abs(a[-1,0]-length)<dz+.01
        (OUT/(name+'_'+sha(raw)[:10]+'.ind')).write_bytes(raw)
    ref,act=values
    assert np.array_equal(ref[:,0],act[:,0]) and abs(ref[0,1]-act[0,1])<1.e-6
    r=dict(event_id=581,route_id=int(EVENT['route_'+source]),**desc,angle_deg=abs(float(EVENT['theta_b_deg'])),
           expected_um=length,station_um=act[-1,0],input_p0=act[0,1],input_px=act[0,3],raw=files[1].relative_to(S).as_posix(),
           control=files[0].relative_to(S).as_posix(),pair_sha256=sha(files[1]/'out.mon'),control_sha256=sha(files[0]/'out.mon'),
           file_aligned=aligned,launch_ok=bool(act[0,1]>.9995),output_neighbour_3=act[-1,5:8].sum(),background_neighbour_3=ref[-1,5:8].sum())
    for label,cols in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
        P=act[:,cols].sum(1);R=ref[:,cols].sum(1)
        tr=db(P/P[0],R/R[0])
        r.update({label+'_db':tr[-1],label+'_end':P[-1],label+'_ref_end':R[-1],
                  label+'_last10um_span_db':np.ptp(tr[act[:,0]>length-10])})
    print(utc(),source,curved,dx,tilt,span,r['input_p0'],r['fund_db'],r['guided_db'],flush=True)
    return r
def run():
    data=[]
    gate=cread(OUT/'alignment_gate.csv')
    assert any(r['how']=='auto' and r['tilt']=='True' and float(r['input0'])>.9995 for r in gate)
    assert any(r['how']=='old' and float(r['input0'])<.6 for r in gate)
    assert any(r['how']=='auto' and r['tilt']=='False' and float(r['input0'])<.95 for r in gate)
    for group in [('a',True,.25,.35,True,26),('a',True,.25,.35,False,26),
                  ('a',False,.25,.35,True,26),('b',True,.25,.35,True,26),
                  ('a',True,.175,.35,True,26),('b',True,.175,.35,True,26),
                  ('a',False,.175,.35,True,26),('a',True,.175,.175,True,26),
                  ('a',True,.175,.35,True,34),('b',True,.175,.35,True,34)]:
        r=job(*group)
        if r:
            assert r['launch_ok'] or not r['tilt'],r
            data.append(r)
            cwrite(OUT/'event_581.csv',data)
    if data:assert all(r['launch_ok'] or not r['tilt'] for r in data)
if __name__=='__main__':run()


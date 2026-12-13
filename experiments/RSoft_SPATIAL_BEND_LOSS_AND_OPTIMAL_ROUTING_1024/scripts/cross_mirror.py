"""Directional control for G4 event 581 after a linear-mirror check failed.

Keep h, dz, physical centrelines, number of samples and y mesh fixed.
Move the lateral mesh by 0.075 and 0.150 um, verify its actual field coordinates.
The original failure and all directional results are retained, including the
sensitivity of the curved-guide result to source position.
"""
from curve581 import *
from collections import defaultdict
D=OUT/'mirror'
H=.175;DZ=.35;TEST=1.e-4
Q=S/'queues'/'event_mirror'
def render(k,curved,pair,offset):
    raw,L=design(k,curved,pair,H,DZ,True,26)
    raw='launch_align_file = 1\n'+raw.decode('ascii')
    for side,z in [('min',-51.),('max',51.)]:
        raw,c=re.subn(rf'(?m)^boundary_{side} = .*$',f'boundary_{side} = {z+offset:.12f}',raw)
        assert c==1
    return raw.encode('ascii')
def observe(k,curved,label,offset,run):
    if label=='original':
        r,=[a for a in cread(OUT/'event_581.csv')+cread(OUT/'supplementary.csv')
           if a['tilt']=='True' and a['source']==k and float(a['dx'])==H and float(a['dz'])==DZ
           and a['curved']==str(curved) and int(a['span'])==26]
    val=[];meta={}
    for pair,name in [(False,'control'),(True,'raw')]:
        if label=='original':
            d=S/r[name];m=jread(d/'execution.json')
            assert m['outputs']['out.mon']==r['pair_sha256' if pair else 'control_sha256']
        else:
            txt=render(k,curved,pair,offset)
            n=f'e581_{label}_{k}_'+('arc' if curved else 'line')
            spec=dict(source=k,event=581,curved=curved,pair=pair,offset_x=offset,dx=H,dz=DZ,span=26)
            if run:d,m=execute_aux(n,txt,spec,args=[f'monitor_step_size={DZ}'],label='event_mirror')
            else:
                found=[p for p in (S/'event_mirror'/n).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(txt) and jread(p)['success']]
                if not found:return None
                d=found[-1].parent;m=jread(found[-1])
            assert sha(txt)==m['design_sha256']
        assert m['success'] and all(m['outputs'][z]==sha(d/z) for z in ('out.mon','out.fld','design.ind'))
        x,y,E,z=read_field(d/'out.fld')
        assert len(x)==583 and len(y)==286 and abs(x[291]+.075-offset)<1.e-6 and abs(y[143]-.025)<1.e-6
        assert abs(x[0]+51.-offset)<1.e-6 and abs(x[-1]-50.85-offset)<1.e-6
        a=read_monitor(d);assert min(a[0,1],a[0,2])>.9995
        val.append(a)
        meta.update({name+'_path':d.relative_to(S).as_posix(),name+'_monitor_sha':sha(d/'out.mon'),name+'_field_sha':sha(d/'out.fld')})
        (D/(f"{label}_{k}_{'arc' if curved else 'line'}_{name}.ind")).write_bytes((d/'design.ind').read_bytes())
    ref,act=val
    assert np.array_equal(ref[:,0],act[:,0])
    obs=dict(variant=label,axis=k,curved=curved,route=int(EVENT['route_'+k]),dx_um=H,dz_um=DZ,shift_um=offset,
         xmin_um=x[0],xmax_um=x[-1],center_x_um=x[291],center_y_offset_um=y[143],nx=len(x),ny=len(y),**meta)
    for field,cols in [('fund',[1]),('guided',[1,3,4]),('window',[2])]:
        a,b=act[:,cols].sum(1),ref[:,cols].sum(1)
        v=db(a/a[0],b/b[0])
        obs[field+'_db']=v[-1];obs[field+'_last10_db']=np.ptp(v[act[:,0]>act[-1,0]-10])
        if label=='original':assert abs(v[-1]-float(r[field+'_db']))<1.e-8
    return obs

def run(full,final):
    D.mkdir(parents=True,exist_ok=True);Q.mkdir(parents=True,exist_ok=True)
    if full and not (Q/'limit.txt').exists():(Q/'limit.txt').write_text('15')
    out=[];checks=[]
    cases=[(s,dx,a) for a in (False,True) for s,dx in [('original',0.),('centered',.075),('reflected',.15)]]
    for label,offset,arc in cases:
        both=[]
        for k in 'ab':
            v=observe(k,arc,label,offset,full)
            if v is not None:both.append(v);out.append(v)
        if len(both)!=2:continue
        a,b=both
        diff={sc+'_delta_db':a[sc+'_db']-b[sc+'_db'] for sc in ['fund','guided','window']}
        checks.append(dict(variant=label,curved=arc,x0_um=a['center_x_um'],**diff,
                 mirror_test_target_db=None if arc else TEST,mirror_pass=None if arc else abs(diff['guided_delta_db'])<TEST))
        cwrite(D/'runs.csv',out);cwrite(D/'difference.csv',checks)
        print(utc(),label,arc,diff,flush=True)
    if final:
        assert len(out)==12 and len(checks)==6
        q={r['variant']:r for r in checks if not r['curved']}
        assert not q['original']['mirror_pass']
        partial=dict(criterion_db=TEST,observed_original_failure=True,
            recentred_pass=q['centered']['mirror_pass'],original_plus_reflected_db=q['original']['guided_delta_db']+q['reflected']['guided_delta_db'],
            residual_curved_db=checks[4]['guided_delta_db'],basis='signed 723 minus 743. Original comparison retained even if a recentered control passes.')
        jwrite(D/'finding.json',partial)
        assert partial['recentred_pass'] and abs(partial['original_plus_reflected_db'])<TEST,partial
if __name__=='__main__':run('--run' in sys.argv,'--final' in sys.argv)


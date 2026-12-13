"""Forward-port crossing campaign with actual file-mode excitation, 5--90 degrees."""
from cross_extend import *
from beam import exact_source
from collections import Counter
import gzip
XD=DEST/'file_mode'
SET={'M':(.25,.35,24.,0.),'F':(.20,.25,24.,0.),'U':(.175,.175,24.5,0.),
     'lead':(.25,.35,24.,60.),'pad':(.25,.35,30.,0.)}
KNOTS=sorted(set([*np.arange(5.,10.01,.25),5.153763,*np.arange(10.,15.1,.5),
    10.475314,14.835112,*np.arange(15.,20.1,1.),*np.arange(20.,40.1,1.25),*np.arange(40.,90.1,2.5)]))
EXTRA=[5.153763,7.5,10.475314,15.,20.,30.,40.,45.,60.,75.,85.,90.]
def draw(angle,tier):
    dx,dz,pad,lead=SET[tier];steps=0
    if angle is None:
        L=math.ceil(1000/dz)*dz
    else:
        a=math.radians(angle)
        if angle==90:
            z0=3.5;w=2*pad+4.; x=0.
        else:
            z0=((pad+2)*math.cos(a)+3.5)/math.sin(a)+1e-5
            x=z0*math.tan(a)
            w=7/math.cos(a)
            assert x-w/2>pad
        steps=math.ceil((max(50.,z0+10.)+lead)/dz)
        L=2*steps*dz
        assert L<1000
    deck=exact_source(make([[L,0.,0.]],dx=dx,dz=dz,pad=pad,lead=0,order=2,pade_form='PADE_DIRECT'))
    deck=deck.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    if angle is not None:
        deck+=b'\n'+seg(2,L/2-z0,L/2+z0,**{'begin.x':-x,'end.x':x,'begin.width':w,'end.width':w}).encode()
    return deck,L
def run(tier,angle):
    dx,dz,pad,lead=SET[tier];mat,L=draw(angle,tier)
    desc=dict(angle=angle,tier=tier,dx=dx,dz=dz,pad=pad,L=L,source='global_basis0')
    name='straight' if angle is None else 'a'+str(float(angle))
    d,m=execute_aux(name,mat,desc,args=[f'monitor_step_size={dz}'],label='bpm_verified')
    assert m['success']
    f=read_monitor(d)
    assert f[0,1]>.9999 and min(f[:,1])>.65 and abs(f[-1,0]-L)<dz+.02
    return d
def table():
    out=defaultdict(dict)
    for p in (S/'bpm_verified').glob('*/*/attempt-*/execution.json'):
        v=jread(p);i=v['data']
        if not v['success']:continue
        d=p.parent
        assert v['design_sha256']==sha(draw(i['angle'],i['tier'])[0])
        assert all(sha(d/n)==v['outputs'][n] for n in ['out.mon','out.fld','design.ind'])
        out[i['tier']][i['angle']]=d
    return out
def reduce_exact():
    rows=[]
    for tier,dct in sorted(table().items()):
        dx,dz,pad,lead=SET[tier]
        if None not in dct:continue
        straight=dct[None]
        for a,d in sorted([(x,y) for x,y in dct.items() if x is not None]):
            L=draw(a,tier)[1]
            r=compare(d,straight,min(10.,L*.1),L,dz)
            assert r['input_fund']>.9999
            rows.append(dict(tier=tier,angle_deg=a,dx_um=dx,dz_um=dz,pad_um=pad,length_um=L,
                **r,monitor_sha256=sha(d/'out.mon'),reference_sha256=sha(straight/'out.mon'),
                local_dir=d.relative_to(S).as_posix()))
    if rows:cwrite(XD/'bpm_native.csv',rows)
    print('matched runs',Counter(r['tier'] for r in rows),flush=True)
    return rows

def main():
    for tier in ('M','F','pad','lead','U'):
        run(tier,None)
        xx=list(dict.fromkeys([*EXTRA,*KNOTS])) if tier in ('M','F') else EXTRA
        if tier in ('pad','lead','U'):xx=[*xx,5.] # include the low-angle domain edge in the 1000 um reference
        for a in xx:run(tier,a)
        reduce_exact()
if __name__=='__main__':
    if '--reduce' in sys.argv:reduce_exact()
    else:main()


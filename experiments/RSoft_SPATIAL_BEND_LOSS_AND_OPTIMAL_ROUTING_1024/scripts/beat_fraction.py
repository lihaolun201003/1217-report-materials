"""Straight-guide reference wavenumber and modal-mixture probe.
Predictions made from the 10% odd calibration and linearized paraxial equation.
Falsification control: explicitly fix kbar. No regression on these or route data.
"""
from beat_reference import incident,WEIGHTS,execute_aux,make,exact_source,CONFIGS
from postbeam import *
from collections import defaultdict,Counter
import psutil
WORK=ME/'straight_beat'/'fraction'
L=6000.;NE=1.50375562;K=2*np.pi*NE/1.31
DEFAULT='automatic'
FIXED='specified'
CASES=[('M',DEFAULT,q) for q in [.01,.25,.002,.05,.40,.10]]+[('M',FIXED,q) for q in [.01,.25,.10,.40]]+[
       ('F',t,q) for t in (DEFAULT,FIXED) for q in [.01,.25]]+[('U',DEFAULT,q) for q in [.01,.25]]
def prediction(tier,q):
    measured=cread(ME/'straight_beat/calibration.csv')
    a=[float(r['beat_um']) for r in measured if r['tier']==tier]
    assert len(a)==2
    base=mean(a);gap=2*np.pi/base
    # If kbar ~ beta0 - q * (beta0-beta1), BPM phase period scales
    # linearly with kbar to first order (apart from discretization).
    return base*(K-q*gap)/(K-.1*gap)
def ident(t,mode,q):return 'fraction_'+t+'_'+mode+'_'+str(round(1000*q))
def plan():
    WORK.mkdir(parents=True,exist_ok=True)
    p=WORK/'predictions.json'
    choose=[dict(tier=t,selector=mode,q=q,case=ident(t,mode,q),beat_prediction_um=prediction(t,q if mode==DEFAULT else 0.)) for t,mode,q in CASES]
    lock=dict(geometry_um=L,neff=NE,source=sha(ME/'straight_beat/calibration.csv'),
          rationale='Observed a different beat on the middle straight of Z1778 #116. Test a dependence on modal composition at fixed numerical resolution.',
          hypotheses=choose)
    if p.exists():
        a=jread(p);assert a['prediction']==lock
    else:
        assert not list((S/'fraction_probe').glob('*/**/execution.json'))
        jwrite(p,dict(utc=utc(),prediction=lock))
    return choose
def material(q):
    y=WORK/('mix_'+str(round(1000*q))+'.dat')
    if y.is_file():
        assert sha(y)==jread(y.with_suffix('.json'))['sha256']
        return y
    g=np.zeros((193,193))
    for f,w in zip(BFILES,[1.-q,.55*q,.45*q]):
        x,z,b,_=read_field(BASIS/f)
        assert x[0]==-24 and x[-1]==24 and np.array_equal(x,z)
        g+=math.sqrt(w)*b/(np.linalg.norm(b)*.25)
    g/=np.linalg.norm(g)*.25
    with y.open('w',encoding='ascii',newline='\n') as stream:
        stream.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n193 -24 24 0 OUTPUT_REAL_3D Wavelength=1.31\n193 -24 24\n')
        np.savetxt(stream,g.T,fmt='%.12e')
    assert np.max(abs(g-read_field(y)[2]))<1.e-11
    jwrite(y.with_suffix('.json'),dict(q=q,sha256=sha(y),basis_sha256={k:sha(BASIS/k) for k in BFILES}))
    return y
def build(c):
    src=material(c['q']);o=CONFIGS[c['tier']]
    deck=exact_source(make([[L,0.,0.]],**o,lead=0.,ref=True))
    deck=deck.replace(b'launch_file = basis0.dat',b'launch_file = '+src.name.encode())
    deck=deck.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    if c['selector']==FIXED:deck=f'kbar = k0*{NE}\n'.encode()+deck
    return deck,src
def evaluate(c,d):
    j=jread(d/'execution.json')
    assert j['success'] and sha(d/'out.mon')==j['outputs']['out.mon'] and j['start_utc']>=jread(WORK/'predictions.json')['utc']
    y=read_monitor(d);z=y[:,0]
    assert abs(y[0,1]-(1.-c['q']))<.001 and abs(y[0,2]-1.)<.001 and abs(y[-1,0]-L)<1.
    r=[]
    for n,k in enumerate(['X','Y'],1):
        th=np.unwrap(np.deg2rad(y[:,5+n]-y[:,5]))
        def slope(i,j):
            mask=(z>=i)&(z<=j)
            a=th[mask];x=z[mask]-np.mean(z[mask]);b,m=np.polyfit(x,a,1)
            assert b<0 and abs(b+.016)<.002
            return -2*np.pi/b,np.std(a-m-b*x)
        a,err=slope(1000.,5500.);b,e=slope(1000.,3250.);u,l=slope(3250.,5500.)
        r.append(dict(**c,axis=k,measured_um=a,residual_um=a-c['beat_prediction_um'],
              first_um=b,second_um=u,difference_halves_um=u-b,sigma_rad=err,
              fund_in=y[0,1],odd_in=y[0,3]+y[0,4],odd_out=y[-1,3]+y[-1,4],
              start_utc=j['start_utc'],monitor_sha256=j['outputs']['out.mon'],deck_sha256=sha(d/'design.ind'),
              raw=d.relative_to(S).as_posix()))
    np.savez_compressed(WORK/(c['case']+'.npz'),native=y[::round(5/CONFIGS[c['tier']]['dz'])])
    print(utc(),c['case'],'measured',np.round([b['measured_um'] for b in r],6),'pred',round(c['beat_prediction_um'],6),flush=True)
    return r
def main(run=False,final=False):
    rows=[];lst=plan()
    for c in lst:
        n=c['case'];raw,src=build(c);o=CONFIGS[c['tier']]
        (WORK/(n+'.ind')).write_bytes(raw)
        if run:
            d,m=execute_aux(n,raw,c,label='fraction_probe',args=[f'monitor_step_size={o["dz"]}'],auxiliary={src.name:src})
        else:
            files=[p for p in (S/'fraction_probe'/n).glob('*/attempt-*/execution.json') if jread(p)['success'] and jread(p)['design_sha256']==sha(raw)]
            if not files:continue
            d=files[-1].parent
        rows+=evaluate(c,d)
        cwrite(WORK/'results.csv',rows)
    if final:assert len(rows)==2*len(CASES)
    out=[]
    for tier in ['M','F','U']:
        for name in [DEFAULT,FIXED]:
            r=[x for x in rows if x['tier']==tier and x['selector']==name]
            if len(r)<4:continue
            g=sorted(set(x['q'] for x in r))
            y=[mean([z['measured_um'] for z in r if z['q']==v]) for v in g]
            out.append(dict(tier=tier,selector=name,n=len(y),gain_um_per_unit_q=np.polyfit(g,y,1)[0],
                      expected_gain_um_per_unit_q=(prediction(tier,1)-prediction(tier,0)) if name==DEFAULT else 0.,
                      observed_range_um=np.ptp(y),max_abs_residual_um=max(abs(v['residual_um']) for v in r),
                      max_split_um=max(abs(v['difference_halves_um']) for v in r)))
    if out:cwrite(WORK/'summary.csv',out)
if __name__=='__main__':main('--run' in sys.argv,'--final' in sys.argv)

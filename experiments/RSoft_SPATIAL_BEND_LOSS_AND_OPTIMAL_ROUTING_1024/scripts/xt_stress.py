"""Stress the *same* parallel-section inventory under common process changes.

This does not predict launch fractions, backwards channels, incoming radiation
or a total crosstalk probability. The directional kernel is calibrated against
independent even/odd sectors on the actual material, with grid-aligned cores.
"""
from common import *
from modal_xt import Green,WORK,direct_double
from process_stress import SKETCH,AFFINE,OUTDIR
from ledger import compressed
from collections import defaultdict
import argparse,psutil,gc
TARGET=OUTDIR/'coupled'
CACHE=S/'modal_xt'/'process'
FRACTIONS=[0.,.01,1.]
DOMAINS=[20,28,40]
CASES=['nominal',*SKETCH,*AFFINE,'inward_0p5','outward_0p5']
version=uid(['conditional_flat_stress_v1',sha(Path(__file__).with_name('modal_xt.py')),sha(Path(__file__).with_name('field.py'))])
def guard():
    while True:
        if (CACHE/'stop').exists():raise InterruptedError
        vm=psutil.virtual_memory().available/2**30;cpu=psutil.cpu_percent(.32)
        if vm>1.85 and cpu<87 and not (CACHE/'pause').exists():break
        time.sleep(12)
def db(a):
    assert a>0 and np.isfinite(a)
    return 10*math.log10(a)
def direct(g,n,material):
    # Keep the core edges on cell faces. The validation separation can differ
    # from 50 um by <= h; use that same separation in the kernel.
    spec=SKETCH.get(material,{})
    w=spec.get('core',7.);h=w/n
    half=round(35./h)*h
    sep=2*round(25./h)*h
    path=CACHE/(material+'_'+str(n)+'_'+version[:12]+'.json')
    if path.is_file():
        d=jread(path);assert d['version']==version and d['separation_um']==sep
    else:
        guard()
        d=dict(version=version,scenario=material,cells_across=n,**direct_double(h,half,sep,**spec))
        jwrite(path,d)
    kernel=g.evaluate(0.,sep)
    out=[]
    for m,k in [('0','k0_um_inv'),('_x','kxx_um_inv'),('_y','kyy_um_inv')]:
        a=abs(kernel[k]);b=abs(d['direct'+m])
        floor=max(2.e-12,10*d['residual']/g.beta.min())
        out.append(dict(**d,mode=m.strip('_'),absolute_split=b,absolute_green=a,
             split_minus_green_relative=b/a-1.,resolved=bool(b>floor),floor=floor,green_half=g.half))
    return out

def geometry(r,c):
    x,y=map(float,[r['dx_um'],r['dy_um']])
    a,b=AFFINE.get(c,(1.,1.))
    if c.startswith(('inward','outward')):
        a=b=1+(-.5 if c.startswith('inward') else .5)/math.hypot(x,y)
        mult=1.
    else:mult=a
    return x*a,y*b,mult*float(r['length_mm'])*1000
def compute(tags,direct_checks):
    TARGET.mkdir(exist_ok=True,parents=True)
    CACHE.mkdir(exist_ok=True,parents=True)
    by={t:cread(WORK/(t+'_sections.csv')) for t in tags}
    checks=[];meas=[];grouped=defaultdict(dict);aggregate=[]
    inputs={v:sha(WORK/(v+'_sections.csv')) for v in tags}
    for material in ['nominal',*SKETCH]:
        spec=SKETCH.get(material,{})
        width=spec.get('core',7.)
        for n in DOMAINS:
            guard()
            h=width/n
            box=round(49./h)*h
            g=Green(h,box,**spec)
            if direct_checks and n==28:
                checks.extend(direct(g,n,material));cwrite(TARGET/'material_validation.csv',checks)
            for c in [material]+([v for v in CASES if v not in SKETCH and v!='nominal'] if material=='nominal' else []):
                common={}
                for t,seg in by.items():
                    powers=defaultdict(lambda:np.zeros(2))
                    for j,r in enumerate(seg):
                        x,y,L=geometry(r,c);pair=int(r['i']),int(r['j'])
                        assert 0<L and 1<=min(pair)<max(pair)<=1024
                        if (x,y) not in common:common[x,y]=g.evaluate(x,y)
                        output=common[x,y]
                        amp=L*np.asarray([output['k0_um_inv'],output['kmax_odd_um_inv']])
                        assert 0<min(amp)<=max(amp)<math.pi/2
                        if c=='nominal' and n==28:
                            assert abs(math.sin(amp[1])**2/float(r['pOdd'])-1.)<1.e-7
                            assert abs(math.sin(amp[0])**2/float(r['p0'])-1.)<1.e-7
                        powers[tuple(sorted(pair))]+=amp
                        meas.append(dict(board=t,section=j,i=pair[0],j=pair[1],case=c,cells=n,length_um=L,**output))
                    for p in powers.values():assert max(p)<math.pi/2
                    for frac in FRACTIONS:
                        pairp={k:(1-frac)*math.sin(a[0])**2+frac*math.sin(a[1])**2 for k,a in powers.items()}
                        k=max(pairp,key=pairp.get)
                        inbound=defaultdict(float)
                        for (i,j),v in pairp.items():
                            inbound[i]+=v;inbound[j]+=v
                        w=max(inbound,key=inbound.get)
                        row=dict(board=t,case=c,cells=n,assumed_odd_fraction=frac,sections=len(seg),pairs=len(pairp),partial_victims=len(inbound),
                           i=k[0],j=k[1],pair_max_db=db(pairp[k]),sum_worst_victim=w,partial_linear=inbound[w],
                           partial_sum_db=db(inbound[w]),absolute_valid=False)
                        aggregate.append(row);grouped[t,c,frac][n]=row
            print(utc(),material,n,len(meas),flush=True)
            del g;gc.collect()
    assert len(aggregate)==len(CASES)*len(tags)*len(FRACTIONS)*len(DOMAINS)
    def label():
        if set(tags)=={'Z1778','Z2177'}:return 'baseline'
        if not set(tags).intersection({'Z1778','Z2177'}):return 'selected'
        return 'combined'
    root=TARGET/label()
    cols=list(meas[0])
    compressed(root/'kernels.csv.gz',cols,([v[k] for k in cols] for v in meas))
    cwrite(root/'grid_results.csv',aggregate)
    summary=[]
    for (t,c,frac),grid in grouped.items():
        v=grid[28];ref=grouped[t,'nominal',frac][28]
        summary.append(dict(**v,shift_db=v['partial_sum_db']-ref['partial_sum_db'],g40_minus_g28_db=grid[40]['partial_sum_db']-v['partial_sum_db'],
                   min_grid_db=min(a['partial_sum_db'] for a in grid.values()),max_grid_db=max(a['partial_sum_db'] for a in grid.values())))
    cwrite(root/'summary.csv',summary)
    jwrite(root/'inputs.json',dict(cases=CASES,sections=inputs,identity=version,n_materials=1+len(SKETCH),cells=DOMAINS,
         scope='fixed sections only, common material or single affine perturbation, source odd fraction fixed, worst singular direction; other mechanisms excluded'))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='*',default=['Z1778','Z2177']);p.add_argument('--direct',action='store_true')
    a=p.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    compute(a.tags,a.direct)


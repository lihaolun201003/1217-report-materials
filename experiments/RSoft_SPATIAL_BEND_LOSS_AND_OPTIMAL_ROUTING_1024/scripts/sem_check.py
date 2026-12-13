"""Qualification controls for the complementary coherent propagation study."""
from sem_forward import *
from spatial import G
from itertools import product
import argparse
def guard():
    while psutil.virtual_memory().available<1.18*2**30 or shutil.disk_usage(S).free < 14*2**30 or (CACHE/'pause').exists():
        time.sleep(12.)
    if (CACHE/'stop').exists():raise InterruptedError
def d4(solver):
    n=solver.n;gen=np.random.default_rng(127)
    r=gen.standard_normal(n*n)+1j*gen.standard_normal(n*n)
    r=r/np.linalg.norm(r)
    # Non-symmetric random state with both parities.
    tests=[(0.,0.),(1/15000.,0.),(-1/15000.,0.),(0.,1/15000.),(0.,-1/15000.),
           (-.25/15000.,-.77/15000.),(.77/15000.,-.25/15000.)]
    out=[]
    for a,b in tests:
        guard()
        k,(p,inv)=solver.transform(a,b)
        H0=solver.hamiltonian(*k)
        H=solver.hamiltonian(a,b)
        diff=np.max(abs(H[np.ix_(p,p)]-H0))
        w,V,Q=solver.operator(a,b)[0]
        if isinstance(solver,ForwardSolver):w=root(w,solver.B)
        length=1655.75
        y=V@(np.exp(1j*w*length)*(Q@r))
        x,err=solver.apply(length,a,b,r)
        z,_=solver.apply(length*.75,a,b,r)
        u,_=solver.apply(length*.25,a,b,z)
        out.append(dict(kx=a,ky=b,canonical=k,H_max=diff,action_L2=np.linalg.norm(x-y),
                   composition_L2=np.linalg.norm(u-x),loss_of_passivity=max(np.linalg.norm(x)-1,0.)))
        assert max(out[-1][m] for m in ['H_max','action_L2','composition_L2','loss_of_passivity'])<1.e-8
    return out

def anchors():
    return {**{'V'+str(h):vertical(h) for h in [*range(50,451,50),700]},
           **{'P'+str(a):[[15000.*np.radians(a),1./15000,0.]] for a in [2,5,15,45,90,180]},
           'V450minus':vertical(-450),'A180mm':[[180000,0.,0.]]}
def encode(d):
    m={'variant':d.slug(),'code':sha(Path(__file__).with_name('sem.py'))}
    if isinstance(d,ForwardConfig):m['oneway']=sha(Path(__file__).with_name('sem_forward.py'))
    return uid(m)
def tally(labels,check=False):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    DEST.mkdir(exist_ok=True,parents=True)
    (CACHE/'controls').mkdir(exist_ok=True,parents=True)
    for label in labels:
        target=CACHE/'controls'/(label+'.json')
        c=CONFIGS[label]
        if target.exists() and jread(target)['identity']==encode(c) and (not check or jread(target)['symmetries']):continue
        guard()
        start=time.perf_counter()
        z=Solver(c,cache=True,save_min=1 if label in ['s24w','s28w','s32w','s24_3'] else 200)
        rows=[]
        for name,bend in anchors().items():
            try:
                q=z.run(bend)
                rows.append(dict(level=label,id=name,**q,passed_reference=True))
            except AssertionError as err:
                if not label.startswith('g'):raise
                rows.append(dict(level=label,id=name,passed_reference=False,reason='rejected numerical check',error=str(err)[:600]))
        tests=d4(z) if check else []
        jwrite(target,dict(utc=utc(),identity=encode(c),variant=asdict(c),source=sha(Path(__file__).with_name('sem.py')),
            level=label,guide=z.info,records=rows,symmetries=tests,operators=z.events,elapsed_s=time.perf_counter()-start))
        print(utc(),label,round(z.info['beat_um'],4),sum(bool(r['passed_reference']) for r in rows),round(time.perf_counter()-start,1),flush=True)
        del z
def aggregate():
    q=[jread(p) for p in sorted((CACHE/'controls').glob('*.json')) if jread(p)['identity']==encode(CONFIGS[p.stem])]
    cwrite(DEST/'straight_modes.csv',[dict(level=m['level'],**m['guide'],**m['variant'],identity=m['identity'],elapsed_s=m['elapsed_s']) for m in q])
    cwrite(DEST/'axis_equivalence.csv',[dict(level=m['level'],**r) for m in q for r in m['symmetries']])
    cwrite(DEST/'integration_tests.csv',[r for m in q for r in m['records']])
    cwrite(DEST/'spectral_residuals.csv',[dict(level=m['level'],**r) for m in q for r in m['operators']])
    rows=[]
    by={(v['level'],v['id']):v for m in q for v in m['records'] if v['passed_reference']}
    combos=[('s24w','s28w'),('s28w','s32w'),('s24_3','s24w'),('s28_3','s28w'),('s28_3','s32_3'),
            ('s24_3','s24h'),('s24_3','s24c'),('s24_3','p3'),('s28_3','p3'),('h24w','h28w'),('h28w','h32w'),('s28w','h28w')]
    for a,b in combos:
        for name in anchors():
            if (a,name) not in by or (b,name) not in by:continue
            rows.append(dict(level_1=a,level_2=b,id=name,
               **{k+'_difference_db':by[a,name][k+'_db']-by[b,name][k+'_db'] for k in ['fund','guided','window']}))
    cwrite(DEST/'anchor_differences.csv',rows)
    for a,b in combos:
        vs=[v for v in rows if v['level_1']==a and v['level_2']==b]
        if vs:print(a,b,max(abs(q['fund_difference_db']) for q in vs),max(abs(q['guided_difference_db']) for q in vs))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('levels',nargs='*');p.add_argument('--symmetry',action='store_true')
    a=p.parse_args();tally(a.levels,a.symmetry);aggregate()


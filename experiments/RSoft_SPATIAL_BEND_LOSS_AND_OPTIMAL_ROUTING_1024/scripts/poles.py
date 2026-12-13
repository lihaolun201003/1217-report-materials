"""Section eigen-amplitudes of the central oblique turn, with coherent suffix.

A mode at a curved section is labelled by its residue in the straight test
basis. Complex, leaky eigenvectors are NOT treated as an orthogonal power
partition. Algebraic recomposition at the fundamental output is verified
against each stored continuous solution.
"""
from sem_forward import Solver,CONFIGS
from common import *
from scipy.signal import find_peaks
from sem_analysis import read_level
import argparse,psutil
from collections import Counter
P=ROOT/'04_parameter_sweep/refinement_2'
D=ROOT/'06_physical_mechanism/turn_modes'
Q=S/'queues/turn_modes'
def db(x):
    assert x>0.
    return -10*math.log10(x)
def supported():
    for k,r in jread(P/'geometries.json').items():
        yield k,'sensitivity',r,3
    for k,r in jread(ROOT/'01_geometry_extraction/centerlines.json').items():
        if r['kind']=='through_ramp' and r['stats']['n_inclined_arcs']==1:
            j,=[i for i,v in enumerate(r['analytic']) if v['kind']=='tilted_arc']
            yield k,'real',r,j

def margins(engine,seq,j,known):
    L,x,y=seq[j]
    k0=math.hypot(x,y)
    assert k0>0
    g=engine.modes[0]
    par=engine.modes[1]*(x/k0)+engine.modes[2]*(y/k0)
    lat=engine.modes[1]*(-y/k0)+engine.modes[2]*(x/k0)
    test=np.stack([g,par,lat])
    lead=engine.c.lead
    # H is complex symmetric. Hence each exp(i H l) equals its transpose.
    # The backwards application is a covector calculation, not time reversal.
    head=engine.apply(lead,0.,0.,engine.start)[0]
    f=head;v=head
    for u,a,b in seq[:j]:f=engine.apply(u,a,b,f)[0]
    for u,a,b in reversed(seq[j+1:]):v=engine.apply(u,a,b,v)[0]
    k,(a,b)=engine.transform(x,y)
    w,U,W=engine.get(k)
    proj=test[:,a]
    residues=abs((proj@U)*(W@proj.T).T)
    i0,ip,it=residues.argmax(axis=1)
    assert len({i0,ip,it})==3
    # u_out = v^T U diag(exp(i L beta)) U^{-1} f, with canonical permutations.
    coeff=(v[a]@U)*(W@f[a])
    contributions=coeff*np.exp(1j*L*w)
    z=sum(contributions)
    ref=float(known['ref_fund']) if 'ref_fund' in known else abs(engine.modes[0]@engine.apply(2*lead+sum(l for l,x,y in seq),0,0,engine.start)[0])**2
    p=abs(z)**2/ref
    full=db(p);check=full-float(known['fund_db'])
    assert abs(check)<2.e-7,(check,full,known)
    a0,ap,at=contributions[[i0,ip,it]]
    two=a0+at
    rest=z-at
    neutral=db((abs(at)**2+abs(rest)**2)/ref)
    out=dict(central_arc_um=L,n=engine.n**2,ref_fund=ref,turn_radius_mm=.001/k0,phase_scrambled_db=neutral,
         interference_db=full-neutral,remove_transverse_db=db(abs(rest)**2/ref),
         two_component_db=db(abs(two)**2/ref),three_component_db=db(abs(two+ap)**2/ref),
         incoherent_two_db=db((abs(a0)**2+abs(at)**2)/ref),fund_db=full,recomposition_error_db=check,
         two_error_db=db(abs(two)**2/ref)-full,three_error_db=db(abs(two+ap)**2/ref)-full,
         remainder_amplitude=abs(z-a0-ap-at),straight_beat_um=engine.info['beat_um'],
         projection_cross_term=2*(rest.conjugate()*at).real/ref,angular_near_zero=x/k0,
         entry_test_fund=abs(test[0]@f)**2,entry_test_parallel=abs(test[1]@f)**2,
         entry_test_transverse=abs(test[2]@f)**2,entry_window=np.vdot(f,f).real)
    for i,(u,label) in enumerate(zip((i0,ip,it),('even','parallel','transverse'))):
        b=w[u];delta=w[i0]-b
        out.update({label+'_'+k:num for k,num in dict(q_real=b.real,q_imag=b.imag,
           amp=abs(contributions[u]),phase_rad=np.angle(contributions[u]),prefactor_abs=abs(coeff[u]),
           prefactor_angle=np.angle(coeff[u]),beat_even_um=2*np.pi/abs(delta.real) if i else None,
           beat_equiv_deg=np.degrees(2*np.pi*k0/abs(delta.real)) if i else None,
           field_survival=math.exp(-b.imag*L),residue=residues[i,u]).items()})
    return out
def tally(level,run):
    case=list(supported())
    known={r['id']:r for r in cread(P/(level+'.csv'))}
    known.update({r['id']:r for r in read_level(level,'parts')})
    inputs=uid([sha(__file__),sha(Path(__file__).with_name('sem.py')),sha(Path(__file__).with_name('sem_forward.py'))])
    q=Q/level;q.mkdir(exist_ok=True,parents=True)
    src=S/'turn_modes'/level
    sol=None;rows=[]
    start=time.monotonic()
    for h,source,t,j in case:
        seq=t['sequence']
        ident=uid([level,seq,j,known[h]['fund_db'],h,inputs])
        p=src/(ident+'.json')
        if p.exists():
            row=jread(p)
        elif run:
            while True:
                cpu=psutil.cpu_percent(interval=.25);mem=psutil.virtual_memory().available/2**30
                with (q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,h])
                if (Q/'stop').exists():raise InterruptedError
                if cpu<89. and mem>(1.74 if sol else 1.98) and not (Q/'pause').exists():break
                time.sleep(10)
            if sol is None:sol=Solver(CONFIGS[level],cache=True,save_min=100000)
            v=margins(sol,seq,j,known[h])
            row=dict(id=h,key=ident,level=level,source=source,groups='|'.join(t.get('groups',[])),theta_deg=t['stats']['theta_xy_abs_deg'],
                     height_um=t['stats']['dz_um'],turn_piece=j,**v)
            jwrite(p,row)
        else:raise FileNotFoundError(p)
        assert row['id']==h and row['key']==ident
        rows.append(row)
        if len(rows)%10==0 or len(rows)==len(case):
            print(utc(),level,h,len(rows),len(case),round(time.monotonic()-start,2),flush=True)
            jwrite(q/'checkpoint.json',dict(utc=utc(),total=len(case),completed=len(rows),active=[],failed=[]))
            cwrite(D/(level+'.csv'),rows)
    return rows

def report(rows):
    stats=[]
    for level in sorted({x['level'] for x in rows}):
        for group in ['theta50','theta100','height30','height60','real']:
            g=[r for r in rows if r['level']==level and (group in r['groups'].split('|') or r['source']==group)]
            a=dict(level=level,group=group,n=len(g))
            for k in ['recomposition_error_db','two_error_db','three_error_db','interference_db','phase_scrambled_db',
                      'fund_db','transverse_beat_even_um','parallel_beat_even_um','transverse_beat_equiv_deg',
                      'transverse_field_survival','parallel_field_survival','entry_test_transverse']:
                v=np.array([r[k] for r in g])
                a[k+'_range']=np.ptp(v);a[k+'_median']=np.median(v);a[k+'_abs_max']=np.max(abs(v))
                a[k+'_mean_abs']=np.mean(abs(v));a[k+'_std']=np.std(v)
            if group.startswith('theta'):
                g.sort(key=lambda x:x['theta_deg'])
                A=lambda k:np.array([p[k] for p in g])
                pk=find_peaks(A('fund_db'))[0]
                a['n_local_peaks']=len(pk)
                a['median_peak_spacing_deg']=np.median(np.diff(A('theta_deg')[pk]))
                a['median_peak_spacing_um']=np.median(np.diff(A('central_arc_um')[pk]))
                # Estimate the period from the unwrapped phase, including the
                # variation of the two entry/exit prefactors with theta.
                ph=np.unwrap(A('even_phase_rad')-A('transverse_phase_rad'))
                b,c=np.polyfit(A('theta_deg'),ph,1)
                a['period_from_phase_deg']=2*np.pi/abs(b)
                a['phase_fit_rms_rad']=np.std(ph-b*A('theta_deg')-c)
                a['range_after_scrambling_over_before']=np.ptp(A('phase_scrambled_db'))/np.ptp(A('fund_db'))
                a['std_1st_difference_after_over_before']=np.std(np.diff(A('phase_scrambled_db')))/np.std(np.diff(A('fund_db')))
                print(level,group,round(a['period_from_phase_deg'],5),round(a['std_1st_difference_after_over_before'],6),flush=True)
            stats.append(a)
    cwrite(D/'summary.csv',stats)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--levels',nargs='+',default=['h28w','s28w'])
    p.add_argument('--run',action='store_true')
    a=p.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    report([r for l in a.levels for r in tally(l,a.run)])


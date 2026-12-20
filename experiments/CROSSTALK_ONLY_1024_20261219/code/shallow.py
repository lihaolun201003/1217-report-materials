"""Targeted scalar model of the 44 G4 physical crossings for which the first
Born P3 operator failed its internal check. No angle sweep and no use of loss
as leakage. Solve both source arms with their own removed-neighbour control.
Coordinates in micrometres. Scalar y symmetry, lab x, bisector z."""
from paths_xt import *
import csv,time,math,argparse,concurrent.futures
from scipy.interpolate import RegularGridInterpolator
from scipy.fft import dct,idct,fft,ifft,fftfreq
from fields import wave
from functools import lru_cache
from numpy.linalg import norm
from itertools import groupby
P8=EXP/'09_MULTIPLE_CROSSINGS'
PRIORS=OLD/'03_real_geometry_simulations/planar_crossing/curvature_panel/applicability.csv'
DEST=CACHE/'g4_projection';DEST.mkdir(exist_ok=True)
K=2*np.pi/1.31
HASH=sha(Path(__file__).read_bytes()+(CODE/'fields.py').read_bytes())
# Transverse spacing, longitudinal step limit, sample counts, damping onset (um).
LEVELS={'M':(.25,.35,400,112,40.,22.),'F':(.175,.175,576,160,40.,22.)}
def groups():
    book={}
    def csvfile(p):
        return csv.DictReader(io.StringIO(tracked(p,book).decode('utf-8-sig')))
    at={(int(r['event']),r['arm']):r for r in csvfile(PRIORS) if r['board']=='G4'}
    events=[r for r in csvfile(CROSS/'crossborn/survey/event_tangents.csv') if r['board']=='G4' and r['arm']=='a' and r['branch']=='P3' and int(r['alignment'])==1 and r['status']=='UNCONVERGED']
    seen={}
    for event in events:
        n=int(event['event']);r=at[n,'a'];s=at[n,'b']
        require(r['status']==s['status']=='in_domain' and r['source']==event['source'] and r['neighbor']==event['receiver'],'geometry and source')
        require(r['source']==s['neighbor'] and r['neighbor']==s['source'],'arm pair')
        theta=float(r['theta_deg']);a=abs(theta);sign=np.sign(theta)
        require(abs(a-float(event['abs_angle_deg']))<1e-5 and 0<a<20,'acute forward')
        k1,k2=[float(r[k])*sign for k in ('k1_um_inv','k2_aligned_um_inv')]
        require(np.allclose([k1,k2],sign*np.array([float(s['k2_aligned_um_inv']),float(s['k1_um_inv'])]),atol=1e-11),'reciprocal curvature')
        # Reflect x and swap source and destination only when both analytic curvatures match.
        flip=(-k2,-k1)<(k1,k2)
        if flip:k1,k2=-k2,-k1
        key=(round(a,7),round(k1,12),round(k2,12))
        x=seen.setdefault(key,dict(idx=len(seen),angle=a,k1=k1,k2=k2,members=[]))
        require(abs(x['angle']-a)<1.1e-7 and max(abs(x['k1']-k1),abs(x['k2']-k2))<1e-11,'same collective geometry')
        half=13./np.tan(np.deg2rad(a)/2)
        require(min(float(r['available1_um']),float(r['available2_um']))>1.1*half,'primitive clearance')
        x['members'].append(dict(event=n,source=int(r['source']),receiver=int(r['neighbor']),flip=flip,
                                 original_angle=theta,shape=r['shape'],half_um=half))
    require(sum(len(v['members']) for v in seen.values())==len(events),'all selected')
    for i in range(2):tracked(P8/f'jobs/sb_m1/basis{i}.dat',book)
    save(DEST/'plan.json',dict(code=HASH,groups=list(seen.values()),inputs=book))
    return list(seen.values())
@lru_cache(None)
def basis(i):
    x,y,M=wave((P8/f'jobs/sb_m1/basis{i}.dat').read_bytes())
    require(norm(M-M[::-1])<1.e-6*norm(M),'even y')
    return RegularGridInterpolator((y,x),M.real,bounds_error=False,fill_value=0.)
def frame(z,theta,k):
    if k==0:return z*np.tan(theta),theta
    a=np.arcsin(np.sin(theta)+k*z)
    return (np.cos(theta)-np.cos(a))/k,a
def beam(x,y,xc,a,i):
    U,V=np.meshgrid((x-xc)*np.cos(a),y)
    M=basis(i)((V,U))
    beta=K*(1.503744386 if i==0 else 1.500386852)
    F=M*np.exp(1j*beta*np.sin(a)*(x-xc))
    return F/norm(F)
def port(x,y,z,axes,field):
    modes=np.array([beam(x,y,*frame(z,*ax),i) for ax in axes for i in (0,1)])
    A=modes.reshape(4,-1).T;S=field.reshape(4,-1).T
    G=A.conj().T@A;require(np.linalg.cond(G)<1.12,'port basis')
    B=A.conj().T@S;Z=np.linalg.solve(G,B)
    out=[]
    for j in (0,1):
        sl=slice(2*(1-j),2*(2-j))
        f=G[sl,sl]
        def powers(c):return float((c.conj()@f@c).real)
        def naive(l):return powers(np.linalg.solve(f,B[sl,l]))
        v=Z[sl,j];w=Z[sl,2+j]
        out.append(dict(axis=j,z=z,all=powers(v),fund=float(abs((f@v)[0])**2),amp=complex2(v),blank=powers(w),
                        separate=naive(j),blank_separate=naive(2+j),power_window=norm(S[:,j])**2,
                        cond=np.linalg.cond(G),blank_window=norm(S[:,j+2])**2))
    return out
def solve(rec,tier):
    name=f"g{rec['idx']:02d}_{tier}"
    result=DEST/(name+'.json')
    if result.is_file():
        j=obj(result)
        if j['code']==HASH and j['geometry']==rec:return j['summary']
    begin=time.monotonic()
    h,dz,nx,ny,absx,absy=LEVELS[tier];a=np.deg2rad(rec['angle'])/2
    axes=[(-a,rec['k1']),(a,rec['k2'])]
    L=13./np.tan(a)
    N=math.ceil(2*L/dz);step=2*L/N
    x=(np.arange(nx)+.5-nx/2)*h;y=(np.arange(ny)+.5)*h
    kx=2*np.pi*fftfreq(nx,h);ky=np.pi*np.arange(ny)/(ny*h)
    k0=K*1.5
    U=np.exp(1j*step*(np.sqrt((k0**2-kx[None,:]**2-ky[:,None]**2)+0j)-k0))
    # Fourier split of the exact cladding dispersion and a first-order local index term.
    edge=(np.maximum(0,(abs(x)-absx)/(nx*h/2-absx))**3)[None,:]+(np.maximum(0,(y-absy)/(ny*h-absy))**3)[:,None]
    taper=np.exp(-.5*step*.55*edge)
    core=round(3.5/h);require(abs(core*h-3.5)<1e-9,'square y')
    F=np.array([beam(x,y,*frame(-L,*ax),0) for ax in axes]*2)
    hold=sorted(set([N-round(q/step) for q in (5,2.5,0)]))
    history=[]
    def strips(z):
        limits=[]
        for ax in axes:
            xc,ang=frame(z,*ax)
            # Local oblique section of the square. Circular sag term < 0.0005 um.
            hw=3.5/np.cos(ang)
            limits.append((xc-hw,xc+hw))
        def overlap(A,B):return np.clip((np.minimum(x+h/2,B)-np.maximum(x-h/2,A))/h,0,1)
        first,second=[overlap(*b) for b in limits]
        both=first+second-overlap(max(t[0] for t in limits),min(t[1] for t in limits))
        return np.stack((both,both,first,second))
    free=U[None,:,:]
    for i in range(N):
        z=-L+step*(i+.5)
        fill=(strips(z-step/np.sqrt(12))+strips(z+step/np.sqrt(12)))/2
        half=np.exp((.5j*K*.0065*step)*fill)[:,None,:]
        F*=taper;F[:,:core]*=half
        G=fft(dct(F,type=2,norm='ortho',axis=1,overwrite_x=True),axis=-1,overwrite_x=True)
        G*=free
        F=idct(ifft(G,axis=-1,overwrite_x=True),type=2,norm='ortho',axis=1,overwrite_x=True)
        F*=taper;F[:,:core]*=half
        if i+1 in hold:history.extend(port(x,y,-L+step*(i+1),axes,F))
    summary=[]
    for j in (0,1):
        arr=[v for v in history if v['axis']==j]
        require(len(arr)==3,'three cuts')
        last=arr[-1];p=last['all']
        gap=min(db(v['all']/max(v['blank'],v['blank_separate'],1.e-30)) for v in arr)
        variation=np.ptp([db(v['all']) for v in arr])
        check=max(abs(db(v['separate']/v['all'])) for v in arr)
        require(0<min(v['all'] for v in arr) and max(v['power_window'] for v in arr)<1+1e-8,'bounded')
        summary.append(dict(key=name,shape_id=rec['idx'],axis=j,angle=rec['angle'],k1=rec['k1'],k2=rec['k2'],tier=tier,
            h=h,dz=step,half_um=L,n_steps=N,xt_db=db(p),power=p,fund_db=db(last['fund']),blank_db=db(last['blank']),
            min_margin_db=gap,span_db=variation,max_fit_db=check,window=last['power_window'],blank_window=last['blank_window'],
            local_screen=bool(gap>=10 and variation<=1 and check<=1)))
    save(result,dict(code=HASH,geometry=rec,summary=summary,planes=history,elapsed=time.monotonic()-begin))
    return summary
def batch(selected=None,workers=3):
    items=groups()
    if selected:items=[q for q in items if any(i['event'] in selected for i in q['members'])]
    rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        tasks={pool.submit(solve,rec,t):rec for rec in items for t in ['M','F']}
        for f in concurrent.futures.as_completed(tasks):
            r=f.result();print(r[0]['key'],round(r[0]['angle'],3),[round(v['xt_db'],3) for v in r],[v['local_screen'] for v in r],flush=True)
            rows.extend(r)
    if not selected:
        index={(r['shape_id'],r['tier'],r['axis']):r for r in rows}
        results=[]
        for rec in items:
            for q in rec['members']:
                for i,j in [(0,1),(1,0)]:
                    axis=1-i if q['flip'] else i
                    u,v=[index[rec['idx'],t,axis] for t in ['M','F']]
                    delta=abs(u['xt_db']-v['xt_db'])
                    results.append(dict(event=q['event'],source=q['source' if i==0 else 'receiver'],
                        receiver=q['receiver' if i==0 else 'source'],shape=q['shape'],**v,coarse_xt_db=u['xt_db'],
                        min_margin_both=min(u['min_margin_db'],v['min_margin_db']),grid_delta_db=delta,screen=bool(u['local_screen'] and v['local_screen'] and delta<=1)))
        save(DEST/'projected.json',dict(rows=results,solves=sorted(rows,key=lambda v:(v['shape_id'],v['tier'],v['axis']))))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('events',nargs='*',type=int);parser.add_argument('--workers',type=int,default=3)
    p=parser.parse_args();batch(p.events,p.workers)


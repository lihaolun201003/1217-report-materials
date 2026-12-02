"""Phase 5 L. Independent unidirectional scalar finite-difference split-step experiments.
Run from any directory: python complex/run_complex.py (one numerical worker).
"""
from pathlib import Path
import csv, hashlib, json, math, os, platform, sys, time
from datetime import datetime, timezone
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
from scipy import fft, sparse, ndimage
from scipy.sparse.linalg import eigsh
import scipy, psutil

HERE=Path(__file__).resolve().parent
L=HERE.parent
REPO=L.parents[2]
ARCH=REPO/'experiments/RSoft_FINAL/optical_database/interlayer_coupling.csv'
G4=REPO/'experiments/variable_bend_radius_1024/00_baseline_frozen/routes_l3d.json'
R=15000.
K0=2*np.pi/1.31
BETA=K0*1.5
V=K0*K0*(1.5065**2-1.5000**2)/(2*BETA)
RISE=2*np.sqrt(2*R*25-25**2)
def utc(): return datetime.now(timezone.utc).isoformat()
def dump(path,data):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf8')
    temp.replace(path)
def write_csv(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def area(t,h): return np.clip((3.5+h/2-np.abs(t))/h,0,1)
def shift(mode,x,y,h,xc,yc):
    return ndimage.map_coordinates(mode,[(x-xc)/h+(mode.shape[0]-1)/2,(y-yc)/h+(mode.shape[1]-1)/2],order=3,mode='constant')
def basis(h):
    n=2*int(30/h)+1
    t=(np.arange(n)-n//2)*h
    stencil=sparse.diags([np.ones(n-1),-2*np.ones(n),np.ones(n-1)],[-1,0,1])/h**2
    mat=sparse.kronsum(stencil,stencil)/(2*BETA)+sparse.diags((V*area(t,h)[:,None]*area(t,h)[None,:]).ravel())
    rng=np.random.default_rng(12)
    v,f=eigsh(mat,k=3,which='LA',tol=3e-11,v0=rng.normal(size=n*n))
    fund=f[:,-1].reshape(n,n)
    if fund[n//2,n//2]<0: fund=-fund
    odd=f[:,0].reshape(n,n)
    ox=odd-odd[::-1,:]; oy=odd-odd[:,::-1]
    modes=[a/(np.linalg.norm(a)*h) for a in [fund,ox,oy]]
    return modes,float((BETA+v[-1])/K0)
def sag(x):return np.square(x)/(R+np.sqrt(R*R-np.square(x)))
def centers(c,s):
    kind=c['kind'];length=c['length'];u=s-length/2;h=c['height'];o=c.get('offset',0)
    zero=np.zeros_like(s)
    if kind=='two_rises_G4':
        return zero,-sag(s),zero,100+sag(s)
    if kind=='cross':
        return zero,zero,o+u*np.tan(np.deg2rad(c['angle'])),zero+h
    if kind=='rise_rise':
        y=np.where(s<=length/2,sag(s),50-sag(length-s))
        return zero,y,zero+o,50-y
    y=np.where(s<=length/2,sag(s),50-sag(length-s))
    bx=o+u*np.tan(np.deg2rad(c.get('angle',0)))
    if kind=='rise_arc':bx=bx+sag(u)
    return zero,y,bx,zero+h
def coeff(c,s):
    v=np.asarray(centers(c,s));a=max(0,s-.002);b=min(c['length'],s+.002)
    dv=(np.asarray(centers(c,b))-np.asarray(centers(c,a)))/(b-a)
    return v,dv
def cases():
    out=[]
    for h,a,o in [(10,5,0),(15,5,0),(15,5,10),(50,5,0),(50,10,0)]:
        out.append(dict(id=f'cross_h{h}_a{a}_x{o}',kind='cross',height=h,angle=a,offset=o,length=500.))
    for k,h,o,a in [('rise_line',100,0,0),('rise_line',25,15,0),('rise_arc',25,15,0),('rise_line',25,25,2),('rise_rise',25,15,0)]:
        out.append(dict(id=f'{k}_h{h}_x{o}_a{a}',kind=k,height=h,offset=o,angle=a,length=RISE))
    out.append(dict(id='G4_335_829_endpoint_300',kind='two_rises_G4',height=100.,angle=0,offset=0,length=300.))
    return out
def verify_anchor():
    d=json.loads(G4.read_text(encoding='utf-8-sig'))
    rt={int(q['route_id']):q for q in d['routes']}
    p=rt[335]['parts'][1];q=rt[829]['parts'][3]
    assert np.allclose(p['end'],q['start']) and np.allclose(p['direction'],-np.array(q['direction']))
    assert abs((q['z0']-p['z1'])*1000-100)<1e-8
    assert np.allclose([p['radius_mm'],q['radius_mm']],[15,15])
    a=rt[1]['parts'][2];b=rt[408]['parts'][2]
    lines=[a['primitives'][0],b['primitives'][5]]
    x,y=[np.asarray(m['p0']) for m in lines]
    u,v=[np.asarray(m['p1'])-m['p0'] for m in lines]
    alpha,eta=np.linalg.solve(np.column_stack((u,-v)),y-x)
    assert .0<alpha<1 and .0<eta<1
    point=x+u*alpha
    assert np.allclose(point,[5.625,32.875]) and abs(np.dot(u,v))<1e-6
    gap=abs(a['z_mm']-b['z_mm'])*1000
    assert abs(gap-50)<1e-6
    return dict(route_file=str(G4.relative_to(REPO)),sha256=hashlib.sha256(G4.read_bytes()).hexdigest(),cross_xy_mm=point.tolist(),cross_gap_um=gap,cross_angle_deg=90,cross_segments=['1/2:0','408/2:5'],rise_segments=['335/1:0','829/3:0'],rise_ref='300 um finite tangent-compatible section beginning at nearest endpoints')
def sim(c,h,dz,pad,reverse,modes,neff):
    tick=time.perf_counter()
    length=c['length']
    fine_s=np.linspace(0,length,2001)
    cx,cy,bx,by=centers(c,fine_s)
    # Aligned distance at a common propagation plane; exact 3D nearest distance is reported independently.
    from scipy.optimize import minimize
    ix=int(np.argmin(np.hypot(cx-bx,cy-by)))
    def dist2(st):
        aa=centers(c,st[0]);bb=centers(c,st[1])
        return (st[0]-st[1])**2+(aa[0]-bb[2])**2+(aa[1]-bb[3])**2
    trial=[minimize(dist2,[t,t],bounds=[(0,length)]*2,method='L-BFGS-B') for t in [0.,fine_s[ix],length]]
    sol=min(trial,key=lambda t:t.fun)
    lowx=int(np.floor((min(cx.min(),bx.min())-pad)/h))
    lowy=int(np.floor((min(cy.min(),by.min())-pad)/h))
    nx=fft.next_fast_len(int(np.ceil((max(cx.max(),bx.max())+pad)/h))-lowx+1)
    ny=fft.next_fast_len(int(np.ceil((max(cy.max(),by.max())+pad)/h))-lowy+1)
    x=(np.arange(nx)+lowx)*h;y=(np.arange(ny)+lowy)*h
    xx,yy=np.meshgrid(x,y,indexing='ij')
    def port(s,i,m,sgn):
        pos,t=coeff(c,s)
        a,b=pos[i*2:i*2+2];u,v=t[i*2:i*2+2]
        e=shift(modes[m],xx,yy,h,a,b)*np.exp(1j*sgn*neff*K0*(u*(xx-a)+v*(yy-b))/np.sqrt(1+u*u+v*v))
        return e/(np.linalg.norm(e)*h)
    dirsign=-1 if reverse else 1
    start,end=(length,0.) if reverse else (0.,length)
    primary=1 if reverse else 0;target=1-primary
    init=port(start,primary,0,dirsign)
    field=np.stack([init.copy(),init.copy()])
    nsteps=int(np.ceil(length/dz));step=length/nsteps
    # Same transverse second-difference generator as the reference eigensolver.
    kx=(2*np.sin(np.pi*fft.fftfreq(nx))/h)**2
    ky=(2*np.sin(np.pi*fft.fftfreq(ny))/h)**2
    free=np.exp(-.5j*step*(kx[:,None]+ky[None,:])/BETA)
    # Outer 8 um quadratic absorbing layer; never identify its transmission as PML.
    d_edge=np.minimum(np.minimum(xx-x[0],x[-1]-xx),np.minimum(yy-y[0],y[-1]-yy))
    atten=np.exp(-.06*(np.maximum(0.,1-d_edge/8)**2)*step/2)
    for k in range(nsteps):
        s=start+dirsign*(k+.5)*step
        ax,ay,cx_,cy_=centers(c,s)
        va=area(x-ax,h)[:,None]*area(y-ay,h)[None,:]
        vb=area(x-cx_,h)[:,None]*area(y-cy_,h)[None,:]
        both=np.exp(.5j*step*V*np.maximum(va,vb))*atten
        only=np.exp(.5j*step*V*(vb if reverse else va))*atten
        field[0]*=both;field[1]*=only
        field=fft.ifft2(fft.fft2(field,axes=(-2,-1))*free,axes=(-2,-1))
        field[0]*=both;field[1]*=only
    def amp(i,m):
        e=port(end,i,m,dirsign)
        return np.einsum('ij,kij->k',e.conj(),field)*h*h
    through=amp(primary,0)
    dst=np.array([amp(target,m) for m in range(3)])
    near=np.hypot(cx-bx,cy-by)<=100
    ds=np.diff(fine_s)
    dsa=np.sqrt(ds**2+np.diff(cx)**2+np.diff(cy)**2)
    return dict(case=c['id'],geometry=c,reverse_reciprocal=reverse,dx_um=h,dz_um=step,window_padding_um=pad,shape=[nx,ny],neff_scalar=neff,
        window_um=[x[0],x[-1],y[0],y[-1]],steps=nsteps,elapsed_seconds=time.perf_counter()-tick,
        min_center_um=float(np.sqrt(sol.fun)),closest_ab_s_um=sol.x.tolist(),endpoint_referenced=c['kind']=='two_rises_G4',
        same_station_length_within_100um=float(np.sum(dsa*(near[:-1].astype(float)+near[1:])/2)),
        through_00_pair_control=np.abs(through**2).tolist(),modal_amp_pair_control=[[[float(a.real),float(a.imag)] for a in row] for row in dst],
        cross_00_pair_control=(np.abs(dst[0])**2).tolist(),cross_odd_x_pair_control=(np.abs(dst[1])**2).tolist(),
        cross_odd_y_pair_control=(np.abs(dst[2])**2).tolist(),whole_window_pair_control=(h*h*np.sum(abs(field)**2,axis=(1,2))).tolist(),
        rss_mib=psutil.Process().memory_info().rss/2**20,free_gib=psutil.virtual_memory().available/2**30,
        disk_free_gib=psutil.disk_usage(str(HERE)).free/2**30,host_cpu_pct_at_finish=psutil.cpu_percent())
def main():
    anchor=verify_anchor(); dump(HERE/'real_geometry_controls.json',anchor)
    raw_dir=HERE/'cases';raw_dir.mkdir(exist_ok=True)
    dep=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()+np.__version__+scipy.__version__+anchor['sha256']
    trials=[(1.,3.,18.,False),(.7,1.5,22.,False),(.7,1.5,22.,True)]
    allrows=[]
    for h,dz,pad,reverse in trials:
        modes,n=basis(h)
        for c in cases():
            sig=hashlib.sha256((dep+json.dumps([h,dz,pad,reverse,c],sort_keys=True)).encode()).hexdigest()
            path=raw_dir/(c['id']+'_'+sig[:16]+'.json')
            if path.exists():
                dat=json.loads(path.read_text())
                assert dat['input_sha256']==sig
            else:
                dat=sim(c,h,dz,pad,reverse,modes,n);dat.update(input_sha256=sig,utc=utc(),numpy=np.__version__,scipy=scipy.__version__)
                dump(path,dat)
            dat['file']=str(path.relative_to(L));allrows.append(dat)
    summarize(anchor,allrows)

def summarize(anchor,raw):
    cross=[];rise=[]
    common=dict(wavelength_um=1.31,core_size_um='7 x 7',n_core=1.5065,n_clad=1.5,
                absolute_directional_power_grade='E',v2_release=False)
    for c in cases():
        coarse,fine,rev=[r for r in raw if r['case']==c['id']]
        p,b=fine['cross_00_pair_control'];pc,bc=coarse['cross_00_pair_control'];pr,br=rev['cross_00_pair_control']
        def db_ratio(a,b):return 10*np.log10(max(1e-300,a)/max(1e-300,b))
        delta=abs(db_ratio(p,pc)); reciprocity=abs(db_ratio(p,pr))
        gate=min(db_ratio(p,b),db_ratio(pc,bc),db_ratio(pr,br))
        accepted=gate>=10 and delta<=3 and reciprocity<=3 and p>=1e-12
        r=dict(**common,case=c['id'],geometry='G4 actual finite subsection' if c['kind']=='two_rises_G4' else 'nominal diagnostic',
            structure=c['kind'],record_type='independent scalar propagation engineering candidate' if accepted else 'independent scalar numerical diagnostic',
            evidence='B' if accepted else 'D',center_distance_um=fine['min_center_um'],
            physical_z_parameter_um=c['height'],lateral_offset_um=c.get('offset',0),angle_parameter_deg=c.get('angle',0),propagation_length_um=c['length'],
            geometric_length_A_common_station_d_le_100um=fine['same_station_length_within_100um'],
            input_mode='incident scalar fundamental, A toward +s',output_port='B toward +s, isolated tilted fundamental and odd modes',
            power_pair_00=p,power_control_00=b,power_pair_odd_x=fine['cross_odd_x_pair_control'][0],power_control_odd_x=fine['cross_odd_x_pair_control'][1],
            power_pair_odd_y=fine['cross_odd_y_pair_control'][0],power_control_odd_y=fine['cross_odd_y_pair_control'][1],
            p_00_engineering_candidate=p if accepted else None,p_00_numerical_sensitivity_low=min(p,pc,pr) if accepted else None,p_00_numerical_sensitivity_high=max(p,pc,pr) if accepted else None,
            grid_step_padding_change_db=delta,reciprocal_change_db=reciprocity,min_pair_over_control_db=gate,
            source_coarse=coarse['file'],source_fine=fine['file'],source_reciprocal=rev['file'],
            validity='one-way scalar, finite isolated pair; reverse launch verifies reciprocity only; odd-mode powers diagnostic',
            curvature_radius_um=R if c['kind']!='cross' else None)
        (cross if c['kind']=='cross' else rise).append(r)
    hist=read_csv(ARCH)
    for r in hist:
        if 'matched projection crossing' in r['method']:
            cross.append(dict(**common,case=r['case'],geometry='prior nominal two-height crossing',structure='line_line',record_type='historical matched BeamPROP diagnostic',
                evidence='D',center_distance_um=r['vertical_gap_um'],constant_vertical_axis_gap_um=float(r['vertical_gap_um'])-7,
                angle_parameter_deg=r['angle_deg'],power_pair_00=r['p_cross_forward_00'],power_control_00=r['control_cross_00'],
                power_pair_guided=r['p_cross_forward_guided'],power_control_guided=r['control_cross_guided'],
                power_pair_odd_x=r['p_cross_odd_x'],power_pair_odd_y=r['p_cross_odd_y'],source_fine='experiments/RSoft_FINAL/optical_database/interlayer_coupling.csv#'+r['case'],
                validity='forward modal background exceeds pair power'))
    hist_r=[r for r in hist if 'R15 S-bend' in r['method']]
    a,b=sorted(hist_r,key=lambda r:r['neighbor_present'],reverse=True)
    rise.append(dict(**common,case='archived_R15_rise50_gap50',geometry='prior nominal finite S-bend neighbor',structure='rise_line',
        record_type='historical matched BeamPROP diagnostic',evidence='D',center_distance_um=a['min_center_separation_um'],physical_z_parameter_um=a['rise_um'],
        power_pair_00=a['neighbor_00_relative'],power_control_00=b['neighbor_00_relative'],probe_s_um=a['sample_z_um'],
        source_fine='experiments/RSoft_FINAL/optical_database/interlayer_coupling.csv#'+a['path'],validity='virtual-port background exceeds with-neighbor signal'))
    cross.append(dict(**common,case='G4_1_408_vertical_90',geometry='actual G4 finite lines',structure='line_line',
        center_distance_um=anchor['cross_gap_um'],constant_vertical_axis_gap_um=43,angle_parameter_deg=90,record_type='exact geometry',
        evidence='E',source_fine='complex/real_geometry_controls.json',validity='90 degree receiver outside one-way paraxial angular support'))
    rise.append(dict(**common,case='three_or_more_guides_adjacent_to_rise',record_type='missing optical calibration',evidence='E',
        structure='multi_neighbour_rise',validity='simultaneous multiport interaction with radiation and modal phases unavailable'))
    write_csv(L/'vertical_crossing_coupling.csv',cross)
    write_csv(L/'transition_neighbour_coupling.csv',rise)
    d=dict(utc=utc(),unique_runs=len(raw),evidence_B_candidate_ids=[r['case'] for r in cross+rise if r['evidence']=='B'],
       archive_hash=hashlib.sha256(ARCH.read_bytes()).hexdigest(),source_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       used_RSoft=False,numerical_workers=1,software=[sys.version,scipy.__version__,np.__version__,platform.platform()],stage='L',
       max_rss_mib=max(r['rss_mib'] for r in raw),min_free_gib=min(r['free_gib'] for r in raw),min_disk_free_gib=min(r['disk_free_gib'] for r in raw),
       sum_numeric_wall_seconds=sum(r['elapsed_seconds'] for r in raw),board_optics='one G4 dual-rise subsection diagnostic; no calibrated whole-board XT')
    dump(HERE/'verification.json',d)
    print(json.dumps(d),flush=True)
if __name__=='__main__':main()

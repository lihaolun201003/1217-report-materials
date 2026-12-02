"""Real simultaneous-neighbour finite scalar propagation controls, Phase 5 L."""
import csv, hashlib, json, os, sys, time
from pathlib import Path
HERE=Path(__file__).resolve().parent
STAGE=HERE.parent
sys.path.insert(0,str(STAGE/"complex"))
import run_complex as m
from actual_complex import xyz
import numpy as np
from scipy import fft
import psutil

ROUTES=[("498","5:0"),("278","2:2"),("280","2:2")]
EVENTS=["512_E4.278.2:2.498.5:0.0","512_E4.280.2:2.498.5:0.0"]
CONFIG=("all_three","main_and_278","main_and_280","main_only")
def geometry():
    table=STAGE/"geometry/512_E4.csv"; audit=STAGE.parent/"00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
    with table.open(encoding="utf8",newline="") as f:
        events=[r for r in csv.DictReader(f) if r["event_id"] in EVENTS+["512_E4.492.2:2.498.5:0.0"]]
    assert len(events)==3
    active=[r for r in events if r["event_id"] in EVENTS]
    previous=next(r for r in events if r not in active)
    # 498 is route B for each event. Leave a 1 um guard at membership boundaries.
    assert all(r["route_b"]=="498" and r["segment_b"]=="5:0" for r in events)
    s0=max(float(previous["s_b_max_mm"]),*[float(r["s_b_min_mm"]) for r in active])+.001
    s1=min(float(r["s_b_max_mm"]) for r in active)-.001
    with audit.open(encoding="utf-8-sig",newline="") as f:
        rows={(r["route_a"],r["segment_a"]):r for r in csv.DictReader(f) if r["scheme"]=="512_E4" and (r["route_a"],r["segment_a"]) in ROUTES and r["record_type"] in ["transition","line"]}
    main=rows[ROUTES[0]]
    org,end=xyz(main,np.array([s0,s1])-float(main["s_a_mm"]))*1000
    u=end[:2]-org[:2];length=float(np.linalg.norm(u));u/=length; side=np.array([-u[1],u[0]])
    xyz_tracks=[]
    for key in ROUTES:
        r=rows[key];l=float(r["length_mm"])
        s=np.linspace(0,l,1+int(np.ceil(l/.00025))) if r["record_type"]=="transition" else np.array([0.,l])
        pts=xyz(r,s)*1000-org
        axis=pts[:,:2]@u
        assert np.all(np.diff(axis)>0) and axis[0]<=0. and axis[-1]>=length
        xyz_tracks.append((axis,pts[:,:2]@side,pts[:,2]))
    def tracks(st):
        return np.array([[np.interp(st,t,v),np.interp(st,t,z)] for t,v,z in xyz_tracks])
    meta=dict(scheme="512_E4",routes=ROUTES,events=events,arc_interval_main_mm=[s0,s1],propagation_length_um=length,
              unit_axis_xy=u.tolist(),origin_um=org.tolist(),sources=[rows[k]["members"] for k in ROUTES],
              source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [audit,table]})
    return meta,tracks
def run(meta,tracks,h,dz,pad):
    tick=time.perf_counter();length=meta["propagation_length_um"]
    modes,neff=m.basis(h)
    track=tracks(np.linspace(0,length,2001));grids=[]
    for coord in range(2):
        low=np.floor((track[:,coord,:].min()-pad)/h)
        n=fft.next_fast_len(int(np.ceil((track[:,coord,:].max()+pad)/h)-low+1))
        grids.append((low+np.arange(n))*h)
    x,y=grids;nx,ny=len(x),len(y)
    xx,yy=np.meshgrid(x,y,indexing="ij")
    def port(s,idx):
        a,b=max(0.,s-.01),min(length,s+.01)
        tilt=(tracks(b)[idx]-tracks(a)[idx])/(b-a)
        p=tracks(s)[idx]
        phase=(tilt[0]*(xx-p[0])+tilt[1]*(yy-p[1]))/np.sqrt(1+tilt@tilt)
        mode=m.shift(modes[0],xx,yy,h,*p)*np.exp(1j*neff*m.K0*phase)
        return mode/(np.linalg.norm(mode)*h)
    initial=port(0.,0)
    field=np.stack([initial.copy() for _ in CONFIG])
    steps=int(np.ceil(length/dz));ds=length/steps
    kx=(2*np.sin(np.pi*fft.fftfreq(nx))/h)**2
    ky=(2*np.sin(np.pi*fft.fftfreq(ny))/h)**2
    free=np.exp(-.5j*ds*(kx[:,None]+ky[None,:])/m.BETA)
    dedge=np.minimum(np.minimum(xx-x[0],x[-1]-xx),np.minimum(yy-y[0],y[-1]-yy))
    absorb=np.exp(-.06*np.maximum(0.,1-dedge/8)**2*ds/2)
    for k in range(steps):
        sites=tracks((k+.5)*ds)
        a,b,c=[m.area(x-px,h)[:,None]*m.area(y-py,h)[None,:] for px,py in sites]
        potential=np.stack([np.maximum.reduce([a,b,c]),np.maximum(a,b),np.maximum(a,c),a])
        half=np.exp(.5j*ds*m.V*potential)*absorb
        field*=half;field=fft.ifft2(fft.fft2(field,axes=(-2,-1))*free,axes=(-2,-1));field*=half
    amp=np.array([np.einsum("ij,kij->k",port(length,i).conj(),field)*h*h for i in range(3)])
    power=abs(amp)**2; norms=(abs(field)**2).sum(axis=(1,2))*h*h
    assert min(norms)>0 and max(norms)<1+1e-9 and np.isfinite(power).all()
    return dict(h_um=h,dz_um=ds,pad_um=pad,length_um=length,steps=steps,shape=[nx,ny],config=CONFIG,
                port_order=[k[0] for k in ROUTES],complex_amplitudes_re_im=np.stack((amp.real,amp.imag),axis=-1).tolist(),
                projected_P=power.tolist(),total_window_P=norms.tolist(),scalar_neff=neff,
                pair_vs_all_difference=[float(power[1,0]-power[1,1]),float(power[2,0]-power[2,2])],
                joint_minus_single_neighbour_increments=(power[:,0]-power[:,1]-power[:,2]+power[:,3]).tolist(),
                each_pair_over_no_neighbour_db=[float(10*np.log10(power[i,i]/power[i,3])) for i in (1,2)],
                main_to_neighbour_same_station_um=[[float(a.min()),float(a.max())] for a in np.linalg.norm(track[1:]-track[:1],axis=1)],
                elapsed_seconds=time.perf_counter()-tick,rss_mib=psutil.Process().memory_info().rss/2**20,
                available_gib=psutil.virtual_memory().available/2**30,free_disk_gib=psutil.disk_usage(HERE.anchor).free/2**30)
def main():
    meta,tracks=geometry(); runs=[]
    for h,dz,pad in [(1.,3.,18.),(.7,1.5,22.)]:
        source=[Path(__file__),STAGE/"complex/run_complex.py",STAGE/"complex/actual_complex.py"]
        key=hashlib.sha256(b''.join(p.read_bytes() for p in source)+json.dumps([meta,h,dz,pad,np.__version__,m.scipy.__version__],sort_keys=True).encode()).hexdigest()
        path=HERE/("transition_three_"+key[:16]+".json")
        if path.is_file():
            rec=json.loads(path.read_text());assert rec["input_sha256"]==key
        else:
            rec=run(meta,tracks,h,dz,pad);rec.update(input_sha256=key,geometry=meta);m.dump(path,rec)
        runs.append((path,rec))
    coarse,fine=(t[1] for t in runs)
    sensitivity=[float(10*np.log10(fine["projected_P"][i][0]/coarse["projected_P"][i][0])) for i in (1,2)]
    margin=min(v for p,r in runs for v in r["each_pair_over_no_neighbour_db"])
    summary=dict(evidence="D",scope="actual forward 498 input, 278/280 fundamental ports; coherent three-core finite scalar propagation; conservative diagnostic without vector calibration or reciprocal controls",
        common_interval_mm=meta["arc_interval_main_mm"],length_um=meta["propagation_length_um"],
        min_pair_over_no_neighbour_db=margin,coarse_fine_three_core_shift_db=sensitivity,
        port_power_matrix=fine["projected_P"],config=CONFIG,files=[p.relative_to(STAGE).as_posix() for p,r in runs])
    m.dump(HERE/"transition_three_summary.json",summary);print(json.dumps(summary))
if __name__=="__main__":main()


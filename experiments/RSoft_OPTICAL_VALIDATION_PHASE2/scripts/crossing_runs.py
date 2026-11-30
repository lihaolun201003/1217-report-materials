"""Phase 2 matched crossing controls using the Phase 1 RSoft templates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import re
import time

import psutil

import crossing
from convergence_runs import ROOT,BASE,basis,symbols
import run_rsoft as rs


def bpm(install,a,g,dz,pad,wide,data):
    tag=f"a{a:g}_g{g:g}_z{dz:g}_p{pad:g}_{'wide' if wide else 'paraxial'}"
    out=[]
    for pair in (False,True):
        design=crossing.bpm_cross(a,g,dz,pad,pair,0,wide)
        design=re.sub(rb"(?ms)^monitor \d+\n(?:(?!^end monitor).)*?monitor_type = MONITOR_FILE_PHASE\n(?:(?!^end monitor).)*?^end monitor\n",b"",design)
        for n,match in reversed(list(enumerate(re.finditer(rb"(?m)^monitor \d+",design),1))):
            design=design[:match.start()]+f"monitor {n}".encode()+design[match.end():]
        out.append(rs.run(install,"02_crossing_loss",tag+("_pair" if pair else "_control"),
                          "bsimw32",design,("out.mon","out.fld"),0,
                          {"monitor_step_size":4,"num_threads":2},timeout=900,inputs=data))
    return all(out)


def fdtd_design(a,g,pad,ypad,pml,stop,distances,pair,modal,separate):
    source=crossing.fdtd_cross(a,g,pad,pair)
    source=source.split(b"time_monitor ",1)[0].rstrip()
    source=symbols(source,{"boundary_min_y":-ypad,"boundary_max_y":ypad,
                          "fdtd_pml_width_x":pml,"fdtd_pml_width_y":pml,"fdtd_pml_width_z":pml,
                          "fdtd_stop_time":stop,"fdtd_monitor_time":.262})
    a_r=math.radians(a)
    u,v=math.sin(a_r),math.cos(a_r)
    blocks=[]
    start=3 if pair else 2
    for distance in distances:
        for name,(x,z,phi) in {
            "through":(0,distance,0),"cross_plus":(u*distance,v*distance,a),
            "cross_minus":(-u*distance,-v*distance,a+180),"reflect":(0,-distance,180),
            "input":(0,-distance,0),
        }.items():
            masks=(1024,128) if separate else (1152,)
            for mask in masks:
                i=start+len(blocks)
                blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n\ttype = TIMEMON_EXTENDED\n"
                              f"\ttimeaverage = 2\n\tmonitoroutputmask = {mask}\n\tphi = {phi:.10f}\n"
                              f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                              "\tbegin.width = 16\n\tbegin.height = 16\nend time_monitor")
    if modal:
        distance=distances[len(distances)//2]
        for x,z,phi in ((0,distance,0),(u*distance,v*distance,a),(-u*distance,-v*distance,a+180)):
            for index in range(6):
                i=start+len(blocks)
                blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n\ttype = TIMEMON_EXTENDED\n"
                              f"\ttimeaverage = 2\n\tmonitoroutputmask = 1024\n\tphi = {phi:.10f}\n"
                              f"\toverlap_type = 1\n\tmonitor_file = mode_ey.m{index:02d}\n"
                              f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                              "\tbegin.width = 16\n\tbegin.height = 16\nend time_monitor")
    return source+b"\n\n"+"\n\n".join(blocks).encode("ascii")+b"\n"


def fdtd(install,a,g,pad,ypad,pml,stop,distances,timeout,modal,separate,mpi,only):
    port_tag="-".join(f"{d:g}" for d in distances)
    tag=f"a{a:g}_g{g:g}_p{pad:g}_y{ypad:g}_pml{pml:g}_t{stop:g}_ports{port_tag}"
    inputs=None
    if separate:
        tag+="_split"
    if modal:
        saved=ROOT/"00_baseline_audit"/"reference_fields"
        names=[f"mode_{c}.m{i:02d}" for c in ("ex","ey","ez","hx","hy","hz") for i in range(6)]
        if all((saved/name).is_file() for name in names):
            inputs={name:(saved/name).read_bytes() for name in names}
        else:
            import json
            status,=(BASE/"01_mode_analysis"/"g0.25_p24").glob("*/success.json")
            native=status.parent/json.loads(status.read_text(encoding="utf-8"))["attempt"]
            inputs={name:(native/name.replace("mode_","out_",1)).read_bytes() for name in names}
        tag+="_modes"
    if mpi>1:
        tag+=f"_mpi{mpi}"
    out=[]
    variants={"control":(False,), "pair":(True,), "both":(False,True)}[only]
    for pair in variants:
        # Estimate total memory before spawning the solver ranks. Retain headroom
        # for monitor buffers and the existing Windows session.
        shape=((2*pad+2*pml)/g)**2*((2*ypad+2*pml)/g)
        required=max(1536*2**20,110*shape+768*2**20)
        start=time.monotonic()
        while psutil.virtual_memory().available<required:
            if time.monotonic()-start>=timeout:
                rs.write_json(ROOT/"logs"/(tag+"_memory_defer.json"),
                              {"available_bytes":psutil.virtual_memory().available,
                               "estimated_required_bytes":required,"reason":"insufficient launch headroom"})
                return False
            time.sleep(15)
        design=fdtd_design(a,g,pad,ypad,pml,stop,distances,pair,modal,separate)
        out.append(rs.run(install,"03_crossing_crosstalk",tag+("_pair" if pair else "_control"),
                          "fullwave",design,("out.tmn",),0,timeout=timeout,inputs=inputs,mpi=mpi))
    return all(out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=("wide","bpm","fdtd"))
    p.add_argument("--angles",type=float,nargs="+",required=True)
    p.add_argument("--grid",type=float,nargs="+",required=True)
    p.add_argument("--step",type=float,default=.35)
    p.add_argument("--pad",type=float,default=24)
    p.add_argument("--ypad",type=float,default=11)
    p.add_argument("--pml",type=float,default=2)
    p.add_argument("--stop",type=float,default=140)
    p.add_argument("--ports",type=float,nargs="+",default=(10,12,14))
    p.add_argument("--timeout",type=float,default=2400)
    p.add_argument("--workers",type=int,choices=(1,2),default=1)
    p.add_argument("--modal",action="store_true")
    p.add_argument("--separate",action="store_true")
    p.add_argument("--mpi",type=int,choices=(1,2,4),default=1)
    p.add_argument("--only",choices=("both","control","pair"),default="both")
    a=p.parse_args()
    install=rs.install_path(None)
    data=None if a.kind=="fdtd" else basis()
    def case(job):
        angle,g=job
        if a.kind=="fdtd":
            return fdtd(install,angle,g,a.pad,a.ypad,a.pml,a.stop,a.ports,a.timeout,a.modal,a.separate,a.mpi,a.only)
        return bpm(install,angle,g,a.step,a.pad,a.kind=="wide",data)
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        done=list(pool.map(case,[(angle,g) for angle in a.angles for g in a.grid]))
    if not all(done):
        raise SystemExit(1)


if __name__=="__main__":
    main()

"""Phase 3 directional FullWAVE and BeamPROP runs with audited matched controls."""
import argparse
from contextlib import contextmanager
import hashlib
import math
import msvcrt
import re
import time

import psutil
import crossing
from convergence_runs import ROOT,basis,symbols
from crossing_runs import fdtd_design
import run_rsoft as rs


@contextmanager
def seat(kind,count):
    directory=ROOT/"logs"/"slots"
    directory.mkdir(exist_ok=True)
    while True:
        if (ROOT/"PAUSED").is_file():
            raise SystemExit("Phase 3 dispatch is paused.")
        for i in range(count):
            f=(directory/f"{kind}_{i}.lock").open("a+b")
            if not f.tell():
                f.write(b"0")
                f.flush()
            f.seek(0)
            try:
                msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            except OSError:
                f.close()
                continue
            try:
                yield
            finally:
                f.seek(0)
                msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
                f.close()
            return
        time.sleep(10)


def resource_gate(cells,folder,new_bytes):
    required=max(1200*2**20,120*cells+700*2**20)
    start=time.monotonic()
    while time.monotonic()-start<1500:
        memory=psutil.virtual_memory()
        available=psutil.disk_usage(str(ROOT.drive)+"/").free
        if memory.available>=required and available>new_bytes+2*2**30:
            rs.write_json(folder,{"available_bytes":memory.available,"required_estimated_bytes":required,
                                  "free_disk_bytes":available,"estimated_cells":cells,
                                  "resource_wait_s":round(time.monotonic()-start,2)})
            return True
        time.sleep(15)
    rs.write_json(folder,{"result":"deferred","estimated_cells":cells,"estimated_required_bytes":required,
                          "available_bytes":psutil.virtual_memory().available,
                          "free_disk_bytes":psutil.disk_usage(str(ROOT.drive)+"/").free})
    return False


def fullwave(install,a,g,pad,ypad,pml,stop,ports,half,modal,mpi,only,shift,dt, *, xpad=None, ortho=False, retries=1, pilot_slot=False):
    xpad=pad if xpad is None else xpad
    tag=(f"a{a:.9g}_g{g:g}_p{pad:g}_y{ypad:g}_pml{pml:g}_t{stop:g}_ports"
         +"-".join(f"{x:g}" for x in ports)
         +f"_half{int(half)}_m{int(modal)}_s{shift:g}_dt{dt:g}_mpi{mpi}"+(f"_x{xpad:g}" if xpad!=pad else "")+("_ortho" if ortho else ""))
    variant={"control":(False,), "pair":(True,), "both":(False,True)}[only]
    data=None
    if modal or ortho:
        fields=ROOT/"00_baseline_audit"/("orthogonal_reference_fields" if ortho else "reference_fields")
        data={p.name:p.read_bytes() for p in sorted(fields.glob("mode_*"))}
        if len(data)!=36:
            raise ValueError("Missing published vector auxiliary fields")
    cells=math.ceil((2*pad+2*pml)/g)*math.ceil((2*xpad+2*pml)/g)*math.ceil(((1 if half else 2)*(ypad+pml))/g)
    if ports[-1]>=pad-4:
        raise ValueError("Incident/reflect monitor must be downstream of the source plane")
    for pair in variant:
        name=f"a{a:.6g}_g{g:g}_"+hashlib.sha256(tag.encode()).hexdigest()[:12]+("_pair" if pair else "_control")
        design=fdtd_design(a,g,pad,ypad,pml,stop,ports,pair,modal or ortho,True,ortho)
        setting=dict(boundary_min=-xpad+shift*g,boundary_max=xpad+shift*g)
        if half:
            setting.update(boundary_min_y=0,fdtd_bc_bottom="FDTD_BC_SYMMETRIC")
        if dt:
            setting.update(fdtd_time_step_auto=0,fdtd_time_step=dt)
        if setting:
            design=symbols(design,setting)
        with seat("fullwave",3 if pilot_slot else 2):
            if pilot_slot:
                if cells > 3_500_000:
                    raise ValueError("Additional pilot slot is limited to 3.5 million cells")
                start=time.monotonic()
                reserved_bytes=int(1.7*2**30 + 215*cells)
                while psutil.virtual_memory().available < reserved_bytes:
                    if time.monotonic()-start>=2100:
                        return False
                    time.sleep(15)
            if not resource_gate(cells,ROOT/"logs"/f"{name}_resources.json",32*cells):
                return False
            rs.write_json(ROOT/"logs"/f"{name}_config.json",dict(angle_deg=a,grid_um=g,pad_um=pad,xpad_um=xpad,vertical_pad_um=ypad,pml_um=pml,stop_time_um=stop,ports_um=ports,half=half,modal=modal or ortho,orthogonal=ortho,mpi=mpi,shift=shift,dt=dt,pair=pair,tag=tag))
            path=rs.run(install,"02_fullwave_convergence",name,"fullwave",design,
                        ("out.tmn",),retries,timeout=4800,inputs=data,mpi=mpi,
                        estimated_bytes=95*cells+250*2**20)
        if path is None:
            return False
    return True


def bpm(install,a,g,step,pad,order):
    tag=f"a{a:.9g}_g{g:g}_z{step:g}_p{pad:g}_pa{order}"
    for pair in (False,True):
        design=crossing.bpm_cross(a,g,step,pad,pair,0,order>0)
        if order:
            design=symbols(design,{"pade_order":order,"pade_order_denominator":order})
        design=re.sub(rb"(?ms)^monitor \d+\n(?:(?!^end monitor).)*?monitor_type = MONITOR_FILE_PHASE\n(?:(?!^end monitor).)*?^end monitor\n",b"",design)
        for n,match in reversed(list(enumerate(re.finditer(rb"(?m)^monitor \d+",design),1))):
            design=design[:match.start()]+f"monitor {n}".encode()+design[match.end():]
        with seat("bpm",3):
            if not rs.run(install,"03_beamprop_convergence",tag+("_pair" if pair else "_control"),
                          "bsimw32",design,("out.mon","out.fld"),0,{"monitor_step_size":4,"num_threads":2},
                          timeout=1800,inputs=basis()):
                return False
    return True


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=("fw","bp"))
    p.add_argument("--angles",nargs="+",type=float,required=True)
    p.add_argument("--grid",nargs="+",type=float,required=True)
    p.add_argument("--pad",type=float,default=18)
    p.add_argument("--xpad",type=float)
    p.add_argument("--ypad",type=float,default=10)
    p.add_argument("--pml",type=float,default=2)
    p.add_argument("--stop",type=float,default=110)
    p.add_argument("--ports",nargs="+",type=float,default=(8,10,12))
    p.add_argument("--half",action="store_true")
    p.add_argument("--modal",action="store_true")
    p.add_argument("--ortho",action="store_true")
    p.add_argument("--shift",type=float,default=0)
    p.add_argument("--dt",type=float,default=0)
    p.add_argument("--mpi",type=int,choices=(1,2,4),default=4)
    p.add_argument("--step",type=float,default=.35)
    p.add_argument("--order",nargs="+",type=int,choices=(0,1,2,3),default=(2,))
    p.add_argument("--retries",type=int,choices=(0,1,2),default=1)
    p.add_argument("--pilot-slot",action="store_true")
    p.add_argument("--only",choices=("both","control","pair"),default="both")
    a=p.parse_args()
    install=rs.install_path(None)
    ok=[]
    for angle in a.angles:
        for g in a.grid:
            if a.kind=="fw":
                ok.append(fullwave(install,angle,g,a.pad,a.ypad,a.pml,a.stop,a.ports,a.half,a.modal,
                                   a.mpi,a.only,a.shift,a.dt,xpad=a.xpad,ortho=a.ortho,retries=a.retries,pilot_slot=a.pilot_slot))
            else:
                for order in a.order:
                    ok.append(bpm(install,angle,g,a.step,a.pad,order))
    if not all(ok):
        raise SystemExit(1)


if __name__=="__main__":
    main()










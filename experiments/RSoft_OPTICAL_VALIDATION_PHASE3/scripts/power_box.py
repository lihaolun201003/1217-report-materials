"""Measure oriented closed-box flux on a matched 90-degree FullWAVE control and pair."""
import argparse
import time
import psutil

from convergence_runs import ROOT
from crossing_runs import fdtd_design
from phase3_runs import seat, resource_gate
from reduce_crossings import native_tmn
import run_rsoft as rs
from summarize import csv_table, native_files


def faces(pair,grid,stop):
    base=fdtd_design(90,grid,18,10,2,stop,(10,),pair,False,True)
    dx,dy=8,7.5
    face_settings=(
        ("X+", dx,0,0,90,0,2*dx,2*dy),
        ("X-", -dx,0,0,-90,0,2*dx,2*dy),
        ("Y+", 0,dy,0,0,90,2*dx,2*dx),
        ("Y-", 0,-dy,0,0,-90,2*dx,2*dx),
        ("Z+", 0,0,dx,0,0,2*dx,2*dy),
        ("Z-", 0,0,-dx,180,0,2*dx,2*dy),
    )
    monitors=[]
    for sequence,(_,x,y,z,phi,theta,w,h) in enumerate(face_settings,13 if pair else 12):
        monitors.append(f"time_monitor {sequence}\n\tprofile_type = PROF_INACTIVE\n"
                        f"\ttype = TIMEMON_EXTENDED\n\ttimeaverage = 2\n\tmonitoroutputmask = 128\n"
                        f"\tphi = {phi}\n\ttheta = {theta}\n\tbegin.x = {x}\n\tbegin.y = {y}\n"
                        f"\tbegin.z = {z}\n\tbegin.width = {w}\n\tbegin.height = {h}\nend time_monitor")
    return base + ("\n\n"+"\n\n".join(monitors)+"\n").encode("ascii")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid",type=float,default=.32)
    parser.add_argument("--stop",type=float,default=140.)
    opts=parser.parse_args()
    install=rs.install_path(None)
    group="01_fullwave_solver_audit"
    prefix=f"fluxbox90_g{opts.grid:g}_t{opts.stop:g}"
    rows=[]
    for pair in (False,True):
        label=prefix+("_pair" if pair else "_control")
        with seat("fullwave",3):
            start=time.monotonic()
            while psutil.virtual_memory().available < 2.75*2**30:
                if time.monotonic()-start>=2100:
                    raise SystemExit("Insufficient memory headroom for additional pilot")
                time.sleep(15)
            if not resource_gate(int(40**2*24/opts.grid**3),ROOT/"logs"/f"{label}_resources.json",128*2**20):
                continue
            job=rs.run(install,group,label,"fullwave",faces(pair,opts.grid,opts.stop),("out.tmn",),1,
                       timeout=3900,mpi=4)
        if not job:
            continue
        native=native_tmn(job)
        incident=native[10,128][0]
        if incident<=0:
            raise ValueError("The native incident flux has invalid orientation")
        flux=[native[i,128] for i in range(11,17)]
        net=sum(x[0] for x in flux)
        prior=sum(x[2] for x in flux)
        rows.append(dict(variant="crossing" if pair else "straight",grid_um=opts.grid,ct_um=opts.stop,
                         raw_incident_flux=incident,relative_late_net_outward=net/incident,
                         relative_early_net_outward=prior/incident,
                         relative_xy_flux_sum=sum(x[0] for x in flux[:4])/incident,
                         relative_face_xp=flux[0][0]/incident,relative_face_xm=flux[1][0]/incident,
                         relative_face_yp=flux[2][0]/incident,relative_face_ym=flux[3][0]/incident,
                         relative_face_zp=flux[4][0]/incident,relative_face_zm=flux[5][0]/incident,
                         path=job.relative_to(ROOT).as_posix()))
    csv_table(ROOT/group/"closed_box_flux_pilot.csv",rows)


if __name__=="__main__":
    main()




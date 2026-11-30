"""Record runner availability and estimate unexecuted FullWAVE domain costs."""
import math
import platform
import sys

import psutil

from convergence_runs import ROOT
from run_rsoft import digest, install_path, write_json
from summarize import csv_table


def main():
    install=install_path(None)
    version_dir=install.parents[0].name
    artifacts={}
    for solver in ("fullwave","bsimw32","femsim","fwmpirun"):
        p=install/"bin"/f"{solver}.exe"
        artifacts[solver]=dict(binary_path=str(p),available=p.is_file(),sha256=digest(p) if p.is_file() else None)
    write_json(ROOT/"logs"/"environment.json",
               dict(installed_rsoft_release=version_dir,source="desktop RSoft CAD shortcut and binary directory",
                    rsoft_install=str(install),python=sys.version,os=platform.platform(),
                    logical_cpu_count=psutil.cpu_count(),physical_cpu_count=psutil.cpu_count(logical=False),
                    ram_total_bytes=psutil.virtual_memory().total,
                    available_bytes_at_probe=psutil.virtual_memory().available,
                    free_disk_bytes_at_probe=psutil.disk_usage(str(ROOT.drive)+"/").free,
                    main_simultaneous_mpi_jobs=2,additional_small_pilot_seat=1,mpi_ranks_per_job=4,solvers=artifacts))
    rows=[]
    for a in (5,10,15,20,30,45,60,75,90):
        d=10/math.sin(math.radians(a))
        pad_z=max(18,d+8)
        pad_x=max(18,d*math.sin(math.radians(a))+8)
        for g in (.3,.18,.12,.1,.0875,.08,.07,.06):
            nx=math.ceil((2*pad_x+4)/g)
            nz=math.ceil((2*pad_z+4)/g)
            ny=math.ceil(12/g)
            cells=nx*ny*nz
            rows.append(dict(angle_deg=a,required_mode_center_separation_um=10,
                             estimated_port_distance_um=d,estimated_z_half_span_um=pad_z,
                             estimated_x_half_span_um=pad_x,half_y_cells=ny,nx=nx,nz=nz,
                             grid_um=g,cells=cells,admission_memory_estimate_bytes=120*cells+700*2**20,
                             budget_only=True))
    csv_table(ROOT/"01_fullwave_solver_audit"/"rectangular_domain_cost_estimate.csv",rows)


if __name__=="__main__":
    main()



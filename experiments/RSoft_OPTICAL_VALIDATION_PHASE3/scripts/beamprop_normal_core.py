"""Validate and rerun BeamPROP with a 7 µm core normal to the tilted guide."""
import argparse
import math
import re

from crossing import bpm_cross
from convergence_runs import ROOT, basis, symbols
from phase3_runs import seat
from run_rsoft import CORE, install_path, run


def normal_width(design, angle):
    projected = CORE / math.cos(math.radians(angle))
    design,count = re.subn(rb"(?m)^end segment(?=\npathway 2\n|\n\npathway 2\n)",
                           f"\tbegin.width = {projected:.12f}\n\tend.width = {projected:.12f}\nend segment".encode(),
                           design)
    if count != 1:
        raise ValueError("No unique tilted segment in BeamPROP design")
    return design


def remove_phase(design):
    design = re.sub(rb"(?ms)^monitor \d+\n(?:(?!^end monitor).)*?monitor_type = MONITOR_FILE_PHASE\n(?:(?!^end monitor).)*?^end monitor\n",
                    b"",design)
    for n, match in reversed(list(enumerate(re.finditer(rb"(?m)^monitor \d+",design),1))):
        design = design[:match.start()] + f"monitor {n}".encode() + design[match.end():]
    return design


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--angles",type=float,nargs="+",default=(45.,))
    arg.add_argument("--grid",type=float,nargs="+",default=(.175,))
    arg.add_argument("--step",type=float,default=.35)
    arg.add_argument("--pad",type=float,default=24)
    arg.add_argument("--order",type=int,nargs="+",default=(2,))
    arg.add_argument("--index",action="store_true")
    arg.add_argument("--priority",action="store_true")
    args = arg.parse_args()
    path, probes = install_path(None), basis()
    success = []
    for a in args.angles:
        for g in args.grid:
            for order in args.order:
                for pair in ((True,) if args.index else (False,True)):
                    native = normal_width(bpm_cross(a,g,args.step,args.pad,pair,0,order>0),a)
                    native = remove_phase(native)
                    if order:
                        native = symbols(native,{"pade_order":order,"pade_order_denominator":order})
                    tag=f"a{a:.9g}_g{g:g}_z{args.step:g}_p{args.pad:g}_pa{order}"
                    if args.index:
                        z=26/math.tan(math.radians(a)) + 5
                        job=run(path,"01_fullwave_solver_audit",f"normal_{tag}",
                                "bsimw32",native,("out.ipf",),0,{"index_profile":1,"domain_min":z,
                                "domain_max":z,"slice_display_mode":"DISPLAY_CONTOURMAPXY"},
                                timeout=80,inputs=probes)
                    else:
                        with seat("bpm",4 if args.priority else 3):
                            job=run(path,"05_crossing_database",tag+("_pair" if pair else "_control"),
                                    "bsimw32",native,("out.mon","out.fld"),1,
                                    {"monitor_step_size":4,"num_threads":2},timeout=1500,inputs=probes)
                    success.append(bool(job))
    if not all(success):
        raise SystemExit(1)


if __name__=="__main__":
    main()



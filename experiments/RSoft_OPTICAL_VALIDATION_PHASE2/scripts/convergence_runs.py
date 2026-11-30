"""Generate matched RSoft Phase 2 convergence cases without modifying Phase 1."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import os
from pathlib import Path
import re
import subprocess

import run_rsoft as rs
import summarize

ROOT=rs.ROOT
BASE=Path(os.environ.get("RSOFT_PHASE1",ROOT.parents[1]/"仿真"/"RSoft_OPTICAL_VALIDATION_1024"))


def basis():
    saved=ROOT/"00_baseline_audit"/"reference_fields"
    if all((saved/f"basis{i}.dat").is_file() for i in range(3)):
        return {f"basis{i}.dat":(saved/f"basis{i}.dat").read_bytes() for i in range(3)}
    expected=BASE/"01_mode_analysis"/"g0.25_p24"
    status,=expected.glob("*/success.json")
    import json
    folder=status.parent/json.loads(status.read_text(encoding="utf-8"))["attempt"]
    return summarize.basis_inputs(folder)


def symbols(design, replacement):
    text=design.decode("ascii")
    for name,value in replacement.items():
        text,count=re.subn(rf"(?m)^{name} = [^\r\n]+",f"{name} = {value}",text)
        if not count:
            text=f"{name} = {value}\n"+text
    return text.encode("ascii")


def sb_case(install, data, h, grid, step, pad, frac, boundary, timeout):
    physical=200+2*rs.RADIUS*math.acos(1-h/(2*rs.RADIUS))
    tag=f"h{h}_g{grid:g}_z{step:g}_p{pad:g}_o{frac:g}_{boundary}"
    for bend in (False,True):
        rise=h if bend else 0
        design=rs.bpm_design(grid,step,pad,length=physical,rise=rise,project=True)
        xmin=-pad+grid*frac
        xmax=xmin+math.ceil((rise+pad-xmin)/grid)*grid
        design=symbols(design,{"boundary_min":xmin,"boundary_max":xmax,
                               "boundary_min_y":-pad+grid*frac,
                               "boundary_max_y":-pad+grid*frac+math.ceil((2*pad-grid*frac)/grid)*grid,
                               "bc_type":boundary})
        design=re.sub(rb"(?ms)^monitor \d+\n(?:(?!^end monitor).)*?monitor_type = MONITOR_FILE_PHASE\n(?:(?!^end monitor).)*?^end monitor\n",b"",design)
        for n,match in reversed(list(enumerate(re.finditer(rb"(?m)^monitor \d+",design),1))):
            design=design[:match.start()]+f"monitor {n}".encode()+design[match.end():]
        result=rs.run(install,"01_s_bend_convergence",tag+("_bend" if bend else "_straight"),
                      "bsimw32",design,("out.mon","out.fld"),0,
                      {"monitor_step_size":25,"num_threads":2},timeout=timeout,inputs=data)
        if result is None:
            return False
    return True


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--heights",type=int,nargs="+",default=rs.HEIGHTS)
    p.add_argument("--grid",type=float,nargs="+",default=(.35,.25))
    p.add_argument("--step",type=float,default=1)
    p.add_argument("--pad",type=float,default=24)
    p.add_argument("--offset",type=float,default=0)
    p.add_argument("--boundary",default="BC_STBC")
    p.add_argument("--workers",type=int,choices=(1,2,3),default=2)
    p.add_argument("--timeout",type=int,default=1200)
    a=p.parse_args()
    install=rs.install_path(None)
    data=basis()
    jobs=[(h,g) for h in a.heights for g in a.grid]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        done=list(pool.map(lambda j:sb_case(install,data,*j,a.step,a.pad,a.offset,a.boundary,a.timeout),jobs))
    if not all(done):
        raise SystemExit(1)


if __name__=="__main__":
    main()

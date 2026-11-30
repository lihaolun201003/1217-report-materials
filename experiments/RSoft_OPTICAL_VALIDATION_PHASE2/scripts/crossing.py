"""Run bounded local three-dimensional crossing probes in RSoft."""
import argparse
import math

import numpy as np

from run_rsoft import base, bpm_design, install_path, render, run, segment, ROOT
from summarize import basis_inputs, csv_table, monitors, native_files, loss


def bpm_cross(angle, grid, step, pad, present, vertical_gap, wide=False):
    extent = 26
    length = 2*extent/math.tan(math.radians(angle))
    design = bpm_design(grid, step, pad, length=length, project=True)
    head = design.decode("ascii")
    if wide:
        head = head.replace("pade_order = 1", "pade_order = 2\npade_form = PADE_DIRECT")
        head = head.replace("pade_order_denominator = 0", "pade_order_denominator = 2")
    if vertical_gap:
        height = vertical_gap+pad
        head = head.replace(f"boundary_max_y = {pad}", f"boundary_max_y = {height}")
    head = head.replace(f"boundary_min = {-pad}", f"boundary_min = {-extent-pad}")
    head = head.replace(f"boundary_max = {pad}", f"boundary_max = {extent+pad}")
    profile = "PROF_STEPINDEX" if present else "PROF_INACTIVE"
    guide = segment(2,-extent,0,extent,length,f"\tprofile_type = {profile}\n")
    if vertical_gap:
        guide = guide.replace("begin.y = 0",f"begin.y = {vertical_gap}").replace(
            "end.y = 0",f"end.y = {vertical_gap}")
    blocks = [guide, "pathway 2\n\t2\nend pathway"]
    for j in range(3):
        blocks.append(f"monitor {8+j}\n\tpathway = 2\n\tmonitor_type = MONITOR_FILE_POWER\n"
                      f"\tmonitor_file = basis{j}.dat\n\tmonitor_tilt = 1\nend monitor")
    return (head + "\n".join(blocks) + "\n").encode("ascii")


def fdtd_cross(angle, grid, pad, present):
    a = math.radians(angle)
    ux, uz = math.sin(a), math.cos(a)
    r = pad-6
    settings = base("ST_FULLWAVE",grid,-pad,pad,14)
    settings.update(step_size=grid, domain_min=-pad, domain_max=pad,
                    fdtd_stop_time_auto=0, fdtd_stop_time=9*pad,
                    fdtd_time_step_auto=1, fdtd_monitor_time_auto=0, fdtd_monitor_time=0.3275,
                    fdtd_optimize_warned=1, fdtd_stop_auto=0, polarization=1)
    blocks = [segment(1,0,-pad-3,0,pad+3,"\textended = 1\n")]
    if present:
        ext = (pad+3)/max(ux,uz)
        blocks.append(segment(2,-ext*ux,-ext*uz,ext*ux,ext*uz,
                              "\textended = 1\n\tposition_taper = TAPER_LINEAR\n"))
    blocks += ["pathway 1\n\t1\nend pathway",
               "launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_WGMODE\n"
               f"\tlaunch_position_z = {-pad+4}\nend launch_field"]
    for i,(x,z,phi) in enumerate(((0,r,0),(r*ux,r*uz,angle),
                                  (-r*ux,-r*uz,angle+180),(0,-r,180)),3 if present else 2):
        blocks.append(f"time_monitor {i}\n\tprofile_type = PROF_INACTIVE\n"
                      "\ttype = TIMEMON_EXTENDED\n\ttimeaverage = 2\n"
                      f"\tmonitoroutputmask = 1152\n\tphi = {phi}\n"
                      f"\tbegin.x = {x:.10f}\n\tbegin.y = 0\n\tbegin.z = {z:.10f}\n"
                      "\tbegin.width = 18\n\tbegin.height = 18\nend time_monitor")
    return render(settings, blocks)


def reduce_bpm():
    sources = dict(native_files("06_crossing")) | dict(native_files("07_interlayer_coupling"))
    by_directory = {"06_crossing": [], "07_interlayer_coupling": []}
    for label, folder in sources.items():
        if not label.startswith(("bpm_cross_","wide_cross_")) or not label.endswith("_pair"):
            continue
        control = sources.get(label.removesuffix("_pair") + "_control")
        if control is None:
            continue
        _, p = monitors(folder)
        _, q = monitors(control)
        out, ref = p[-1], q[-1]
        attrs = label.split("_")
        primary, other = out[[1,4,5]], out[8:11]
        ref_primary, ref_other = ref[[1,4,5]], ref[8:11]
        ratio0 = primary[0]/ref_primary[0]
        ratio_g = primary.sum()/ref_primary.sum()
        cross0 = other[0]/ref_primary[0]
        cross_g = other.sum()/ref_primary.sum()
        floor0 = ref_other[0]/ref_primary[0]
        floor_g = ref_other.sum()/ref_primary.sum()
        has_signal0 = cross0>10*floor0 and cross0>0
        has_signal_g = cross_g>10*floor_g and cross_g>0
        by_directory[folder.relative_to(ROOT).parts[0]].append(
            dict(case=label, angle_deg=float(attrs[2][1:]), vertical_gap_um=float(attrs[3][1:]),
                 p_through_00=ratio0,p_through_guided=ratio_g,p_cross_forward_00=cross0,
                 p_cross_forward_guided=cross_g,p_cross_odd_x=other[1]/ref_primary.sum(),
                 p_cross_odd_y=other[2]/ref_primary.sum(),control_cross_00=floor0,
                 control_cross_guided=floor_g,
                 il00_db=loss(ratio0),il_guided_db=loss(ratio_g),
                 xt_forward_00_db=10*math.log10(cross0) if has_signal0 else None,
                 xt_forward_guided_db=10*math.log10(cross_g) if has_signal_g else None,
                 xt_00_status="pilot above control" if has_signal0 else "floor limited",
                 xt_guided_status="pilot above control" if has_signal_g else "floor limited",
                 p_total_window=out[2],p_outside_window=1-out[2],
                 p_window_minus_modal=out[2]-primary.sum()-other.sum(),
                 path=folder.relative_to(ROOT).as_posix()))
    for name, rows in by_directory.items():
        csv_table(ROOT/name/"bpm_crossing.csv",rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("bpm","wide","fdtd","summarize"))
    parser.add_argument("--angles", nargs="+", type=float, default=(1,2,3,4,5,7.5,10))
    parser.add_argument("--grid", type=float, default=.5)
    parser.add_argument("--step", type=float, default=1)
    parser.add_argument("--pad", type=float, default=23)
    parser.add_argument("--gap",type=float,default=0)
    parser.add_argument("--timeout",type=float,default=360)
    args=parser.parse_args()
    if args.method == "summarize":
        reduce_bpm()
        return
    install=install_path(None)
    inputs=None
    if args.method in ("bpm","wide"):
        inputs=basis_inputs(dict(native_files("01_mode_analysis"))["g0.25_p24"])
    group="07_interlayer_coupling" if args.gap else "06_crossing"
    for angle in args.angles:
        if args.method=="bpm" and not 0<angle<=10:
            parser.error("Paraxial BeamPROP probes are limited here to small-angle cases (<=10°)")
        for present in (False,True):
            label=(f"{args.method}_cross_a{angle}_d{args.gap}_g{args.grid}_"
                   f"z{args.step}_p{args.pad}_{'pair' if present else 'control'}")
            if args.method in ("bpm","wide"):
                design=bpm_cross(angle,args.grid,args.step,args.pad,present,args.gap,args.method=="wide")
                solver,expected="bsimw32",("out.mon","out.fld")
            else:
                design=fdtd_cross(angle,args.grid,args.pad,present)
                solver,expected="fullwave",("out.tmn",)
            run(install,group,label,solver,design,expected,retries=0,timeout=args.timeout,inputs=inputs)


if __name__=="__main__":
    main()

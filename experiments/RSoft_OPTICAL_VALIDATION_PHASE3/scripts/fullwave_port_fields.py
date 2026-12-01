"""Capture complex FullWAVE port fields for an independent power normalization."""
import argparse
import math
import re

import run_rsoft as rs
from convergence_runs import symbols
from crossing_runs import fdtd_design


def design(angle, grid, pair, distance=12, pad=20, stop=145, pml=2, ypad=9, periods=1, half=False):
    source = fdtd_design(angle, grid, pad, ypad, pml, stop, (distance,), pair, False, True)
    if half:
        source = symbols(source, {"boundary_min_y": 0, "fdtd_bc_bottom": "FDTD_BC_SYMMETRIC"})
    if periods > 1:
        source = symbols(source, {"fdtd_dft_cw_timewindow": f"{periods}*free_space_wavelength"})
    theta = math.radians(angle)
    x, z = distance * math.sin(theta), distance * math.cos(theta)
    ports = ((0, -distance, 0), (0, distance, 0), (x, z, angle), (-x, -z, angle+180))
    first = 13 if pair else 12
    blocks = []
    for number, (px, pz, tilt) in enumerate(ports, first):
        blocks.append(f"time_monitor {number}\n\tprofile_type = PROF_INACTIVE\n"
                      "\ttype = TIMEMON_EXTENDED\n\ttimeaverage = 2\n\tcomplexmonitor = 1\n"
                      f"\tmonitoroutputmask = 0\n\tfieldoutputmask = {63 if grid == .30 and not pair else 127}\n"
                      "\tfieldoutputformat = OUTPUT_AMP_PHASE\n\tfrequencyanalysis = TIMEMON_FA_DFT\n"
                      f"\tphi = {tilt:.10f}\n\tbegin.x = {px:.10f}\n\tbegin.y = 0\n"
                      f"\tbegin.z = {pz:.10f}\n\tbegin.width = 16\n\tbegin.height = 16\nend time_monitor")
    return source + ("\n" + "\n\n".join(blocks) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle", type=float, default=45)
    parser.add_argument("--grid", type=float, default=.30)
    parser.add_argument("--stop", type=float, default=145)
    parser.add_argument("--periods", type=int, choices=(1, 8), default=1)
    parser.add_argument("--half", action="store_true")
    parser.add_argument("--mpi", type=int, choices=(1, 2, 4), default=4)
    parser.add_argument("--only", choices=("control", "pair", "both"), default="both")
    args = parser.parse_args()
    install = rs.install_path(None)
    for pair in (False, True):
        variant = "pair" if pair else "control"
        if args.only not in ("both", variant):
            continue
        suffix = f"_w{args.periods}" if args.periods != 1 else ""
        suffix += "_half" if args.half else ""
        name = f"phasor_a{args.angle:g}_g{args.grid:g}_t{args.stop:g}{suffix}_{variant}"
        result = rs.run(install, "01_fullwave_solver_audit", name, "fullwave",
                        design(args.angle, args.grid, pair, stop=args.stop, periods=args.periods, half=args.half),
                        ("out.tmn",),
                        0, timeout=2100, mpi=args.mpi, estimated_bytes=450 * 2**20)
        if result is None:
            raise SystemExit(1)
        files = [p for p in result.glob("out*") if re.search(r"_(?:e|h)[xyz]\.dat$", p.name)]
        print(f"PORT FIELD FILES {len(files)} {name}", flush=True)
        if len(files) != (20 if args.grid == .30 and not pair else 24):
            raise SystemExit(2)


if __name__ == "__main__":
    main()

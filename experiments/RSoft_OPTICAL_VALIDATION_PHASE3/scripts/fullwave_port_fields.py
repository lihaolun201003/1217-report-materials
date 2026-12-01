"""Capture complex FullWAVE port fields for an independent power normalization."""
import argparse
import json
import math
from pathlib import Path
import re

import run_rsoft as rs
from convergence_runs import symbols
from crossing_runs import fdtd_design


def design(angle, grid, pair, distance=12, pad=20, stop=145, pml=2, ypad=9, periods=1,
           half=False, xpad=None):
    source = fdtd_design(angle, grid, pad, ypad, pml, stop, (distance,), pair, False, True)
    if xpad is not None:
        source = symbols(source, {"boundary_min": -xpad, "boundary_max": xpad})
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
    parser.add_argument("--reference-config", type=Path)
    args = parser.parse_args()
    install = rs.install_path(None)
    settings = {}
    estimate = 450 * 2**20
    config_tag = ""
    if args.reference_config:
        config = json.loads(args.reference_config.read_text(encoding="utf-8"))
        if len(config["ports_um"]) != 1 or config["shift"] or config["dt"]:
            raise ValueError("Use a single-port, zero-shift, automatic-time-step reference configuration")
        args.angle, args.grid, args.stop = config["angle_deg"], config["grid_um"], config["stop_time_um"]
        args.half, args.mpi = config["half"], config["mpi"]
        settings = dict(distance=config["ports_um"][0], pad=config["pad_um"], pml=config["pml_um"],
                        ypad=config["vertical_pad_um"], xpad=config["xpad_um"])
        pml = settings["pml"]
        cells = math.prod(math.ceil(width / args.grid) for width in (
            2*(settings["pad"]+pml), 2*(settings["xpad"]+pml),
            (1 if args.half else 2)*(settings["ypad"]+pml)))
        estimate = 95*cells + 250*2**20
        config_tag = "_ref" + rs.digest(args.reference_config)[:12]
    for pair in (False, True):
        variant = "pair" if pair else "control"
        if args.only not in ("both", variant):
            continue
        suffix = f"_w{args.periods}" if args.periods != 1 else ""
        suffix += "_half" if args.half else ""
        name = f"phasor_a{args.angle:g}_g{args.grid:g}_t{args.stop:g}{suffix}{config_tag}_{variant}"
        result = rs.run(install, "01_fullwave_solver_audit", name, "fullwave",
                        design(args.angle, args.grid, pair, stop=args.stop, periods=args.periods,
                               half=args.half, **settings),
                        ("out.tmn",),
                        0, timeout=2100, mpi=args.mpi, estimated_bytes=estimate)
        if result is None:
            raise SystemExit(1)
        files = [p for p in result.glob("out*") if re.search(r"_(?:e|h)[xyz]\.dat$", p.name)]
        print(f"PORT FIELD FILES {len(files)} {name}", flush=True)
        if len(files) != (20 if args.grid == .30 and not pair else 24):
            raise SystemExit(2)


if __name__ == "__main__":
    main()

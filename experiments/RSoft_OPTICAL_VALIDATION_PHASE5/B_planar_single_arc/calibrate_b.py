"""Verify guided-mode monitors with tilted uniform straight guides."""
import json
import math
import re
import runpy

import numpy as np

from native_b import ROOT, ORIGINAL, design, run, write_json
from field_check_b import field


def launch_input(path, base, neff, angle, sign):
    bx, by, _, basis = field(base)
    theta = math.radians(angle)
    xx = bx / math.cos(theta)
    beta = (2*math.pi/1.31)*neff
    phase = np.mod(np.rad2deg(sign*beta*math.sin(theta)*xx), 360)
    array = np.empty((len(xx), 2*len(by)))
    array[:, 0::2] = basis.T
    array[:, 1::2] = phase[:, None]
    with path.open("w", encoding="ascii") as stream:
        stream.write(f"/rn,a,b/nx0/ls1\n/r,qa,qb\n{len(xx)} {xx[0]} {xx[-1]} 0 OUTPUT_AMP_PHASE_3D Wavelength=1.31\n{len(by)} {by[0]} {by[-1]}\n")
        np.savetxt(stream, array, fmt="%.9e")


def geometry_for(legacy, angle, level, native_tilt_neff=None):
    _, _, _, length = design(legacy, 15000.0, angle, level, False)
    theta = math.radians(angle)
    x, z = length*math.sin(theta), length*math.cos(theta)
    step = z/math.ceil(z/2)
    canonical = legacy["bpm_design"](0.5, step, 25, length=z, project=True).decode("ascii")
    header, tail = canonical.split("segment 1\n", 1)
    header = re.sub(r"(?m)^boundary_max = [^\n]+", f"boundary_max = {x+25:.12f}", header)
    _, tail = tail.split("end segment", 1)
    if native_tilt_neff is None:
        tail = tail.replace("launch_file = basis0.dat", "launch_file = launch_oblique.dat", 1)
    else:
        tail = tail.replace("launch_file = basis0.dat",
                            "launch_file = basis0.dat\n\tlaunch_tilt = 1\n"
                            f"\tlaunch_angle = {angle}\n\tlaunch_neff = {native_tilt_neff:.12f}\n"
                            "\tlaunch_align_file = 1", 1)
    return (header + legacy["segment"](1, 0, 0, x, z) + tail).encode("ascii"), z, step, length


def check(items):
    monitors, path = items
    p_in = monitors["input"]
    p_out = monitors["output"]
    pin = p_in["mode_powers"][0] / p_in["window"]
    pout = p_out["mode_powers"][0] / p_out["window"]
    return {"path": path, "power": monitors, "input_fundamental_fraction": pin,
            "output_fundamental_fraction": pout,
            "intraguide_fundamental_change_db": -10*math.log10(p_out["mode_powers"][0]/p_in["mode_powers"][0])}


def main():
    legacy = runpy.run_path(str(ORIGINAL / "scripts" / "run_rsoft.py"))
    seed = ORIGINAL / "05_s_bend_loss" / "h100_arc_a0_g0.5_z2_p20_projection"
    bases = sorted(next(seed.glob("*/attempt-*/basis0.dat")).parent.glob("basis*.dat"))
    neff = json.loads((ORIGINAL/"01_mode_analysis/weak_guidance_basis.json").read_text())["neff"][0]
    target = ROOT / "native_calibration_inputs"
    target.mkdir(exist_ok=True)
    previous = ROOT / "native_oblique_straight_calibration.json"
    cases = json.loads(previous.read_text())["cases"] if previous.is_file() else []
    cases = [case for case in cases if "launch_option" not in case]
    for angle in (2, 5):
        name = f"oblique_{angle}_native_tilt"
        output = run(name, *geometry_for(legacy, angle, "base", neff), bases)
        if output:
            cases.append({"angle_deg": angle, "launch_option": "launch_tilt", **check(output)})
        if any(row["angle_deg"] == angle and "carrier_sign" in row for row in cases):
            continue
        for sense in (1, -1):
            directory = target / f"{angle}_{sense}"
            directory.mkdir(exist_ok=True)
            launch = directory / "launch_oblique.dat"
            launch_input(launch, bases[0], neff, angle, sense)
            name = f"oblique_{angle}_{sense}"
            output = run(name, *geometry_for(legacy, angle, "base"), [*bases, launch])
            if output:
                result = {"angle_deg": angle, "carrier_sign": sense, **check(output)}
                cases.append(result)
                if result["input_fundamental_fraction"] > 0.98:
                    break
    write_json(ROOT / "native_oblique_straight_calibration.json",
               {"criterion_for_launch": 0.98, "cases": cases,
                "scope": "checks native launch and same-tilt monitor evolution in uniform guide; compare matched axial control and independent complex-field fit"})
    for item in cases:
        print(item["angle_deg"], item.get("carrier_sign", item.get("launch_option")), item["input_fundamental_fraction"],
              item["output_fundamental_fraction"], item["intraguide_fundamental_change_db"])

if __name__ == "__main__":
    main()


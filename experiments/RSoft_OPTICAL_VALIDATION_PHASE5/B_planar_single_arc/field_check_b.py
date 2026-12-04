"""Independently inspect native complex-field output via an oblique modal fit."""
import json
import math
import sys

import numpy as np
from scipy.interpolate import RectBivariateSpline

from native_b import ORIGINAL, ROOT, geometry, sha, write_json


def field(path):
    with path.open() as stream:
        stream.readline()
        stream.readline()
        nx, xmin, xmax, z, kind, *_ = stream.readline().split()
        ny, ymin, ymax, *_ = stream.readline().split()
        nx, ny = int(nx), int(ny)
        x = np.linspace(float(xmin), float(xmax), nx)
        y = np.linspace(float(ymin), float(ymax), ny)
        values = np.loadtxt(stream).reshape(nx, ny, -1).transpose(1, 0, 2)
    if kind == "OUTPUT_AMP_PHASE_3D":
        e = values[..., 0] * np.exp(1j*np.deg2rad(values[..., 1]))
    elif kind == "OUTPUT_REAL_3D":
        e = values[..., 0]
    else:
        raise ValueError(f"Unsupported complex-field encoding {kind}")
    return x, y, float(z), e


def fit(folder, radius, angle, is_arc, neff, ref):
    x, y, z, e = field(folder / "out.fld")
    theta = math.radians(angle) if is_arc else 0.0
    _, _, xend, zend, _ = geometry(1000*radius, angle)
    center = xend + (z-zend)*math.tan(theta) if is_arc else 0.0
    x_rel = x - center
    cell = (x[1] - x[0])*(y[1] - y[0])
    central = np.abs(x_rel[:-1]) < 2
    vertical = np.abs(y) < 2
    reverse_phase = np.angle(np.vdot(e[np.ix_(vertical, central.nonzero()[0])],
                                     e[np.ix_(vertical, central.nonzero()[0]+1)]))
    wave_sign = math.copysign(1, reverse_phase) if is_arc else 1
    window = float(np.vdot(e, e).real * cell)
    outputs = {}
    for order in (1, 3):
        columns = []
        for index, beta_index in enumerate(neff):
            bx, by, _, b = field(folder / f"basis{index}.dat")
            xn = x_rel * math.cos(theta)
            profile = RectBivariateSpline(by, bx, b, kx=order, ky=order)(y, xn)
            profile *= (np.abs(y[:, None]) <= max(by)) * (np.abs(xn[None, :]) <= max(bx))
            profile = profile * np.exp(1j * wave_sign * (2*np.pi/1.31)*beta_index*math.sin(theta)*x_rel)
            columns.append(profile.ravel())
        design = np.column_stack(columns)
        coeff, _, _, _ = np.linalg.lstsq(design, e.ravel(), rcond=None)
        # Raw field scale is checked separately against the integrated monitor value.
        powers = np.abs(coeff)**2
        outputs[f"order_{order}"] = {
            "mode_amplitudes_re_im": [[v.real, v.imag] for v in coeff],
            "mode_powers_native_field_units": powers.tolist(),
            "projected_energy_fraction_axial": float(np.vdot(design@coeff,design@coeff).real * cell / window),
            "gram_condition": float(np.linalg.cond(design.T.conj()@design)),
        }
    return {"field_sha256": sha(folder / "out.fld"), "field_z_um": z, "assumed_center_x_um": center,
            "field_window_native_units": window, "monitor_window_linear": ref["output"]["window"],
            "field_to_monitor_window_ratio": window/ref["output"]["window"],
            "measured_axial_phase_gradient_rad_um": float(reverse_phase / (x[1]-x[0])),
            "expected_magnitude_phase_gradient_rad_um": (2*np.pi/1.31)*neff[0]*math.sin(theta),
            "fits": outputs}


def main():
    history = ORIGINAL / "01_mode_analysis" / "weak_guidance_basis.json"
    neff = json.loads(history.read_text())["neff"]
    result = {"source_neff_sha256": sha(history), "method": "least-squares guided-mode fit in one native axial slice",
              "scope": "oblique guided-mode consistency diagnostic; does not validate launch/reflection or Maxwell flux",
              "pairs": []}
    for path in sorted(ROOT.glob("native_pair_*.json")):
        pair = json.loads(path.read_text())
        a, r = pair["angle_deg"], pair["radius_mm"]
        entry = {"pair": path.name, "angle_deg": a, "level": pair["level"], "monitor_db": pair["contrast_db"][:2]}
        for kind, member in pair["members"].items():
            entry[kind] = fit(ROOT / member["path"], r, a, kind == "arc", neff, member["power"])
        for order in (1, 3):
            fit_key = f"order_{order}"
            arc, ref = (np.array(entry[k]["fits"][fit_key]["mode_powers_native_field_units"])
                        for k in ("arc", "straight"))
            entry[f"{fit_key}_contrast_db"] = [-10*math.log10(arc[0]/ref[0]), -10*math.log10(arc.sum()/ref.sum())]
        geometric = -10*math.log10(math.cos(math.radians(a)))
        entry["axial_normal_cos_offset_db"] = geometric
        entry["cubic_minus_monitor_db"] = [
            v-w for v,w in zip(entry["order_3_contrast_db"], entry["monitor_db"])
        ]
        entry["remaining_after_cos_offset_db"] = [
            value-geometric for value in entry["cubic_minus_monitor_db"]
        ]
        result["pairs"].append(entry)
    write_json(ROOT / "native_field_checks.json", result)
    for item in result["pairs"]:
        print(item["pair"], item["monitor_db"], item["order_3_contrast_db"])

if __name__ == "__main__":
    main()


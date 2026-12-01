"""Project complex FullWAVE fields using a signed, vector Poynting inner product."""
import math
import re

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from reduce_crossings import db, native_tmn
from run_rsoft import ROOT
from summarize import csv_table, field, native_files


COMPONENTS = ("ex", "ey", "ez", "hx", "hy", "hz")
PORTS = ("incident", "through", "cross_plus", "cross_minus")


def inner(left, right, weights):
    ex, ey, hx, hy = left.conj().transpose(1, 0, 2)
    fx, fy, gx, gy = right.transpose(1, 2, 0)
    return ((ex * weights) @ gy - (ey * weights) @ gx +
            (hy * weights) @ fx - (hx * weights) @ fy) / 4


def weights(x, y):
    wx, wy = np.ones(len(x)), np.ones(len(y))
    wx[[0, -1]], wy[[0, -1]] = .5, .5
    return np.outer(wy, wx).ravel() * (x[1] - x[0]) * (y[1] - y[0])


def reference():
    folder = ROOT / "00_baseline_audit" / "reference_fields"
    modes = []
    for index in range(6):
        values = []
        for component in (0, 1, 3, 4):
            path = folder / f"mode_{COMPONENTS[component]}.m{index:02d}"
            x, y, data = field(path)
            with path.open() as stream:
                header = [stream.readline() for _ in range(3)][2]
            values.append(data * (1j if "OUTPUT_IMAG" in header else 1))
        modes.append(values)
    native = np.array(modes).reshape(6, 4, -1)
    matrix = inner(native, native, weights(x, y))
    normalized = native / np.sqrt(matrix.diagonal().real)[:, None, None]
    matrix = inner(normalized, normalized, weights(x, y))
    spectrum, axes = np.linalg.eigh(matrix)
    if min(spectrum) < .9:
        raise ValueError("FemSIM reference modes are not independent")
    orthogonalizer = (axes / np.sqrt(spectrum)) @ axes.conj().T
    forward = np.einsum("ijk,il->ljk", normalized, orthogonalizer)
    if not np.allclose(inner(forward, forward, weights(x, y)), np.eye(6), atol=1e-10):
        raise ValueError("Reference power Gram audit failed")
    backward = forward.conj() * np.array([1, 1, -1, -1])[None, :, None]
    values = np.concatenate((forward, backward)).reshape(12, 4, len(y), len(x))
    return [RegularGridInterpolator((y, x), m.transpose(1, 2, 0), bounds_error=True)
            for m in values]


def port_data(run, index, tilt, rotate, half=False):
    fields = []
    for component in COMPONENTS:
        path = run / f"out_m{index}_f1_{component}.dat"
        if path.is_file():
            x, y, values = field(path)
        elif component == "hz" and not rotate:
            values = np.zeros((len(y), len(x)))
        else:
            raise ValueError(f"Missing vector field {path}")
        fields.append(values)
    ex, ey, ez, hx, hy, hz = fields
    if half:
        parity = np.array([-1, 1, -1, 1, -1, 1])[:, None, None]
        arrays = np.array(fields)
        if np.all(y >= 0):
            positive = y > 1e-10
            arrays = np.concatenate((parity * arrays[:, positive][:, ::-1], arrays), axis=1)
            y = np.concatenate((-y[positive][::-1], y))
        elif np.allclose(y, -y[::-1]) and np.linalg.norm(arrays[:, y < 0]) < 1e-8 * np.linalg.norm(arrays[:, y > 0]):
            arrays[:, y < 0] = (parity * arrays[:, ::-1])[:, y < 0]
        elif not np.allclose(arrays, parity * arrays[:, ::-1], rtol=1e-2, atol=1e-7):
            raise ValueError(f"Unexpected mirror field convention in {run}")
        ex, ey, ez, hx, hy, hz = arrays
    if rotate:
        angle = math.radians(tilt)
        ex, hx = (f * math.cos(angle) - g * math.sin(angle) for f, g in ((ex, ez), (hx, hz)))
    return x, y, np.array([ex, ey, hx, hy])


def project(interps, x, y, fields, radius):
    keep_x, keep_y = abs(x) <= radius, abs(y) <= radius
    x, y = x[keep_x], y[keep_y]
    xx, yy = np.meshgrid(x, y)
    sample = np.column_stack((yy.ravel(), xx.ravel()))
    basis = np.array([interp(sample).T for interp in interps])
    aperture = weights(x, y)
    gram = inner(basis, basis, aperture)
    signal = fields[:, keep_y][:, :, keep_x].reshape(1, 4, -1)
    coefficient = np.linalg.solve(gram, inner(basis, signal, aperture)).ravel()
    flux = float(inner(signal, signal, aperture)[0, 0].real)
    return coefficient, flux, np.linalg.cond(gram)


def native_timestep(run):
    match = re.search(r"FDTD Auto Time Step = ([\d.eE+-]+)",
                      (run / "log.txt").read_text(errors="replace"))
    if not match:
        raise ValueError(f"Missing native time step in {run}")
    return float(match[1])


def straight_reference(interps, control, half):
    dt = native_timestep(control)
    fluxes, guided_forward, guided_backward = [], [], []
    for index in (12, 13):
        x, y, fields = port_data(control, index, 0, False, half)
        fields[2:] *= np.exp(-1j * math.pi * dt / 1.31)
        amplitudes, flux, _ = project(interps, x, y, fields, 8)
        fluxes.append(flux)
        guided_forward.append(float(np.sum(abs(amplitudes[:6])**2)))
        guided_backward.append(float(np.sum(abs(amplitudes[6:])**2)))
    native = native_tmn(control)
    flux_db = db(fluxes[1] / fluxes[0])
    return dict(native_flux_ratio=native[2,128][0] / native[10,128][0],
                phasor_flux_ratio=fluxes[1] / fluxes[0], phasor_flux_db=flux_db,
                forward_guided_ratio=guided_forward[1] / guided_forward[0],
                backward_guide_through_fraction=guided_backward[1] / guided_forward[0],
                within_005_db_straight_target=flux_db is not None and abs(flux_db) <= .005)


def analyze():
    folder = "01_fullwave_solver_audit"
    runs = dict(native_files(folder))
    interps = reference()
    rows = []
    straight = []
    for name, control in runs.items():
        match = re.fullmatch(r"phasor_a([\d.]+)_g([\d.]+)_t([\d.]+)(?:_w(\d+))?(_half)?"
                             r"(?:_ref[\da-f]+)?_control", name)
        if not match:
            continue
        angle, grid, stop = map(float, match.groups()[:3])
        periods = int(match[4] or 1)
        half = bool(match[5])
        straight.append(dict(angle_deg=angle, grid_um=grid, ct_um=stop, half=half, dft_periods=periods,
                             source=control.relative_to(ROOT).as_posix(), **straight_reference(interps, control, half)))
        pair = runs.get(name.removesuffix("control") + "pair")
        if pair is None:
            continue
        controls, crossing = native_tmn(control), native_tmn(pair)
        io = dict(zip(PORTS, (10, 2, 4, 6)))
        delta = native_timestep(control)
        if not math.isclose(delta, native_timestep(pair)):
            raise ValueError("Comparison requires the same sample time step")
        for radius, staggering in ((8., 0), (8., 1), (7.25, 1), (6.5, 1)):
            def get(run, start, port, rotate=False):
                offset = PORTS.index(port)
                tilt = (0, 0, angle, angle + 180)[offset]
                x, y, fields = port_data(run, start + offset, tilt, rotate, half)
                # Evaluate the Yee half-step phase correction as a candidate.
                # Absolute port use still requires a measured straight reference.
                fields[2:] *= np.exp(-1j * staggering * math.pi * delta / 1.31)
                return project(interps, x, y, fields, radius)

            ci, cf, _ = get(control, 12, "incident")
            pi, pf, _ = get(pair, 13, "incident")
            # The straight reference defines the launch polarization within the
            # near-degenerate fundamental pair. This state is reused at every port.
            launch_mode = ci[:2] / np.linalg.norm(ci[:2])

            def power(amplitudes):
                return abs(np.vdot(launch_mode, amplitudes[:2]))**2, float(np.vdot(amplitudes, amplitudes).real)

            norm = np.array(power(pi[:6]))
            ref_norm = np.array(power(ci[:6]))
            for port, index in io.items():
                raw_ref, raw_pair = controls[index, 128][0], crossing[index, 128][0]
                for rotate in ((False, True) if port.startswith("cross") else (False,)):
                    measured, flux, cond = get(pair, 13, port, rotate)
                    control_has_hz = (control / f"out_m{12 + PORTS.index(port)}_f1_hz.dat").is_file()
                    baseline, ref_flux, _ = get(control, 12, port, rotate and control_has_hz)
                    p = np.array(power(measured[:6])) / norm
                    r = np.array(power(baseline[:6])) / ref_norm
                    comparable = not rotate or control_has_hz
                    through_ratio = ref_flux / cf if port == "through" else None
                    straight_error = db(through_ratio)
                    straight_state = ("candidate_within_straight_flux_target"
                                      if straight_error is not None and abs(straight_error) <= .005
                                      else "straight_flux_target_unmet") if port == "through" else None
                    rows.append(dict(angle_deg=angle, grid_um=grid, ct_um=stop, dft_periods=periods, half=half,
                                     aperture_half_um=radius,
                                     half_time_step_h_phase_trial=bool(staggering), native_dt_ct_um=delta,
                                     port=port, component_frame="global_rotated" if rotate else "as_exported",
                                     straight_phasor_flux_error_db=straight_error,
                                     straight_phasor_calibration_state=straight_state,
                                     fund_relative_power=p[0], guided_relative_power=p[1],
                                     fund_control_power=r[0] if comparable else None,
                                     guided_control_power=r[1] if comparable else None,
                                     fund_excess_il_db=-db(p[0] / r[0]) if port == "through" else None,
                                     guided_excess_il_db=-db(p[1] / r[1]) if port == "through" else None,
                                     backward_guided_relative_power=np.vdot(measured[6:], measured[6:]).real / norm[1],
                                     backward_guided_control_power=(np.vdot(baseline[6:], baseline[6:]).real / ref_norm[1]
                                                                    if comparable else None),
                                     native_flux_ratio=raw_pair / crossing[10,128][0],
                                     native_control_flux_ratio=raw_ref / controls[10,128][0],
                                     native_control_flux_tail_delta=controls[index,128][1]/controls[10,128][0],
                                     native_incident_overlap=controls[9,1024][0],
                                     native_excess_il_db=-db((crossing[1,1024][0]/crossing[9,1024][0])/
                                                             (controls[1,1024][0]/controls[9,1024][0]))
                                     if port == "through" else None,
                                     phasor_flux_ratio=flux / pf,
                                     phasor_control_flux_ratio=ref_flux / cf if comparable else None,
                                     launched_fund_fraction=norm[0] / norm[1],
                                     control_launched_fund_fraction=ref_norm[0] / ref_norm[1],
                                     phasor_incident_flux=pf, phasor_control_incident_flux=cf,
                                     projected_incident_guided=norm[1], projected_control_incident_guided=ref_norm[1],
                                     aperture_gram_condition=cond, pair=pair.relative_to(ROOT).as_posix(),
                                     control=control.relative_to(ROOT).as_posix()))
    csv_table(ROOT / folder / "phasor_port_power_audit.csv", rows)
    csv_table(ROOT / folder / "phasor_straight_reference_audit.csv", straight)


if __name__ == "__main__":
    analyze()

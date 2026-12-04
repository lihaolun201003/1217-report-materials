"""Forward scalar weak-guidance propagation in the moving normal plane.

Distances are micrometres. The absorbent layer is a complex potential (CAP).
All powers are paired to a straight guide with equal centreline length.
"""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
from scipy import __version__ as scipy_version
from scipy import fft, sparse
from scipy.sparse.linalg import eigsh

from native_b import ROOT, LEAD, event, ready, resource, scheduler_signal, sha, write_json

K = 2 * np.pi / 1.31
NCLAD = 1.5
NCORE = 1.5065
BETA = K * NCLAD
SETTINGS = {
    # pitch, longitudinal step, half window, CAP width, CAP peak amplitude damping (/um)
    "base": (0.5, 6.0, 36.0, 12.0, 0.09),
    "grid": (0.35, 6.0, 35.0, 12.0, 0.09),
    "step": (0.5, 3.0, 36.0, 12.0, 0.09),
    "window": (0.5, 6.0, 48.0, 16.0, 0.09),
    "absorber": (0.5, 6.0, 36.0, 12.0, 0.045),
    "fine": (0.25, 3.0, 36.0, 12.0, 0.09),
    "wide_fine": (0.35, 3.0, 49.0, 16.0, 0.09),
    "resolved_base": (0.5, 1.5, 36.0, 12.0, 0.09),
    "resolved_step": (0.5, 0.75, 36.0, 12.0, 0.09),
    "resolved_grid": (0.35, 0.75, 35.0, 12.0, 0.09),
    "resolved_fine": (0.25, 0.5, 36.0, 12.0, 0.09),
    "resolved_window": (0.5, 1.5, 48.0, 16.0, 0.09),
    "resolved_cap": (0.5, 1.5, 36.0, 12.0, 0.045),
}
STANDARD_RADII = (15, 20, 25, 30, 40, 50)
STANDARD_ANGLES = (5, 10, 15, 20, 30, 45, 60, 90, 120, 180)


class Interrupted(RuntimeError):
    pass


def cap_grid(x, onset, width):
    return np.maximum((np.abs(x) - onset) / width, 0) ** 4


class Propagator:
    def __init__(self, config):
        pitch, self.ds, half_width, width, amplitude = config
        n = round(2 * half_width / pitch)
        self.x = pitch * (np.arange(n) - (n - 1)/2)
        # Cell-average the step index; for the selected pitches the physical faces
        # lie exactly at cell boundaries.
        fraction = np.clip((3.5 + pitch/2 - np.abs(self.x))/pitch, 0, 1)
        self.n2 = NCLAD**2 + (NCORE**2 - NCLAD**2) * np.outer(fraction, fraction)
        self.potential = K**2 * (self.n2 - NCLAD**2) / (2 * BETA)
        sponge = cap_grid(self.x, half_width - width, width)
        self.absorb = amplitude * (sponge[:, None] + sponge[None, :])
        # FFT exponentiates the periodic central-difference diffraction operator.
        dispersion = -4 * np.sin(np.pi * fft.fftfreq(n)) ** 2 / pitch**2
        self.diffraction = (dispersion[None, :] + dispersion[:, None]) / (2 * BETA)
        self.cached = {}
        self.steps = 0
        self.job = ""
        self.last_sample = time.monotonic()
        axis = sparse.diags((np.ones(n-1), -2*np.ones(n), np.ones(n-1)), (-1, 0, 1),
                            shape=(n, n), format="lil")
        axis[0, -1] = axis[-1, 0] = 1
        laplace = sparse.kronsum(axis.tocsr(), axis.tocsr()) / (2 * BETA * pitch**2)
        matrix = laplace + sparse.diags(self.potential.ravel())
        rng = np.random.default_rng(57)
        values, vectors = eigsh(matrix, k=6, which="LA", tol=1e-10, v0=rng.standard_normal(n*n))
        selected = values > 0
        if selected.sum() != 3:
            raise ValueError(f"Expected three scalar guided modes; eigenspectrum={values}")
        modes = vectors[:, selected][:, ::-1].T.reshape(3, n, n)
        # Degenerate odd pair: diagonalize the reflection of x within its subspace.
        odd = modes[1:].reshape(2, -1)
        reflected = modes[1:, :, ::-1].reshape(2, -1)
        parity, rot = np.linalg.eigh(odd @ reflected.T)
        modes[1:] = (rot.T @ odd).reshape(2, n, n)
        if not np.allclose(parity, [-1, 1], atol=1e-7):
            raise ValueError(f"Unexpected odd-mode x-reflection parity: {parity}")
        for i, mode in enumerate(modes):
            probe = mode[:, n//2:] if i == 1 else mode[n//2:, :]
            mode *= np.sign(probe.sum())
        self.modes = modes
        self.neff = (BETA + values[selected][::-1]) / K
        self.eigen_residual = max(np.linalg.norm(matrix @ m.ravel() - b*m.ravel())
                                  for m, b in zip(modes, values[selected][::-1]))

    def tick(self):
        self.steps += 1
        if self.steps % 48 == 0:
            signal = scheduler_signal()
            if signal in ("stop", "pause"):
                raise Interrupted(signal)
            if time.monotonic() - self.last_sample > 5:
                resource(self.job, self.process)
                self.last_sample = time.monotonic()

    def advance(self, field, length, curvature):
        count = int(math.floor(length / self.ds))
        field = self.full_steps(field, count, curvature)
        remaining = length - count*self.ds
        if remaining > 1e-10:
            field = self.full_steps(field, 1, curvature, remaining)
        return field

    def full_steps(self, field, count, curvature, step=None):
        if not count:
            return field
        step = self.ds if step is None else step
        key = (step, curvature)
        if key not in self.cached:
            h = 1 + curvature*self.x[None, :]
            # Keep the index/metric potential to second order in curvature.
            # h-weighting of diffraction and backward waves are omitted.
            potential = self.potential + (K**2 * self.n2 * (h*h - 1) + curvature**2/4)/(2*BETA)
            half = np.exp((1j * potential - self.absorb) * (step/2))
            free = np.exp(1j * self.diffraction * step)
            if step == self.ds:
                self.cached[key] = (half, free)
        else:
            half, free = self.cached[key]
        both = half * half
        field = field * half
        for index in range(count):
            self.tick()
            field = fft.ifft2(free * fft.fft2(field, workers=1), workers=1)
            field *= half if index == count - 1 else both
        return field

    def measure(self, field):
        modes = self.modes.reshape(3, -1)
        amplitudes = modes @ field.ravel()
        window = np.vdot(field, field).real
        central = np.abs(self.x) < 18
        detection = field[np.ix_(central, central)]
        detect_power = np.vdot(detection, detection).real
        modal = np.abs(amplitudes) ** 2
        if modal.sum() > window + 1e-10 or window > 1 + 1e-10:
            raise ValueError("Modal or whole-domain power balance failed")
        return {"mode_amplitudes_re_im": [[z.real, z.imag] for z in amplitudes],
                "mode_powers": modal.tolist(), "guided": float(modal.sum()),
                "higher_order": float(modal[1:].sum()), "window": float(window),
                "window_fixed_36um": float(detect_power)}


def contrast(arc, control):
    values = {}
    for key, a, b in (
        ("fundamental", arc["mode_powers"][0], control["mode_powers"][0]),
        ("guided", arc["guided"], control["guided"]),
        ("window", arc["window"], control["window"]),
        ("window_fixed_36um", arc["window_fixed_36um"], control["window_fixed_36um"]),
    ):
        values[key] = -10 * math.log10(a / b)
    return values


def case_filename(radius, angle, level):
    return f"R{radius:.10g}_{angle:.12g}deg_{level}.json"


def calculate(engine, radius, angles, level):
    import psutil
    engine.process = psutil.Process()
    job = f"local_R{radius:.10g}_{level}"
    engine.job = job
    params = {"code_sha256": sha(ROOT / "local_b.py"), "numpy": np.__version__,
              "scipy": scipy_version, "pitch_ds_halfwidth_capwidth_cappeak": SETTINGS[level],
              "radius_mm": radius, "lead_um_each": LEAD, "wavelength_um": 1.31,
              "ncore": NCORE, "nclad": NCLAD, "nominal_material_loss_db_cm": 0.05,
              "applied_material_loss_db_cm": 0, "definition": "fundamental input; normal straight ports"}
    key = hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest()
    target = ROOT / "local" / key
    angles = sorted(set(angles))
    if all((target / case_filename(radius, a, level)).is_file() for a in angles):
        try:
            for a in angles:
                cached = json.loads((target / case_filename(radius, a, level)).read_text())
                if cached["parameters"] != json.loads(json.dumps(params)) or cached["angle_deg"] != a:
                    raise ValueError("Cache parameter mismatch")
            event(job, "cached", key)
            return
        except (OSError, ValueError, KeyError):
            pass
    if not ready(job):
        raise Interrupted(scheduler_signal() or "resource_deferred")
    target.mkdir(parents=True, exist_ok=True)
    event(job, "started", key)
    started = time.monotonic()
    launch = engine.modes[0].astype(complex)
    pre = engine.advance(launch, LEAD, 0)
    arc = straight = pre
    n = 0
    curvature = 1 / (radius*1000)
    for angle in angles:
        length = math.radians(angle) / curvature
        next_n = int(math.floor(length / engine.ds))
        arc = engine.full_steps(arc, next_n-n, curvature)
        straight = engine.full_steps(straight, next_n-n, 0)
        rest = length-next_n*engine.ds
        bend_out = engine.advance(arc, rest, curvature)
        ref_out = engine.advance(straight, rest, 0)
        arc_end = engine.advance(bend_out, LEAD, 0)
        ref_end = engine.advance(ref_out, LEAD, 0)
        bends, refs = engine.measure(arc_end), engine.measure(ref_end)
        result = {"parameters": params, "level": level, "angle_deg": angle, "arc_length_um": length,
                  "control_length_um": length + 2*LEAD, "mode_neff_paraxial": engine.neff.tolist(),
                  "mode_eigen_residual": engine.eigen_residual, "mode_order": ["fundamental", "odd_x", "odd_y"],
                  "launch": engine.measure(launch), "arc_exit_at_junction": engine.measure(bend_out),
                  "arc": bends, "straight": refs, "contrast_db": contrast(bends, refs)}
        if level == "base" and radius == 15 and angle in (2, 90):
            # Save independent composition and sign-reflection checks.
            half_steps = next_n // 2
            left = engine.full_steps(pre, half_steps, curvature)
            right = engine.advance(left, length-half_steps*engine.ds, curvature)
            mirror = engine.advance(engine.advance(pre[:, ::-1], length, -curvature), LEAD, 0)
            result["validation"] = {
                "segment_field_l2_error": float(np.linalg.norm(right-bend_out)),
                "reflection_field_l2_error": float(np.linalg.norm(mirror[:, ::-1]-arc_end)),
                "straight_identity_contrast_db": contrast(refs, refs),
            }
        path = target / case_filename(radius, angle, level)
        write_json(path, result)
        event(job, "case_completed", key, detail=str(path.relative_to(ROOT)))
        print(f"{job} {angle:.6g} deg {result['contrast_db']}", flush=True)
        n = next_n
    resource(job, engine.process)
    event(job, "completed", key, detail=f"{time.monotonic()-started:.2f} s")


def main(group, levels=()):
    if group == "pilot":
        for level in ("base", "grid", "step", "window", "absorber", "fine", "wide_fine"):
            calculate(Propagator(SETTINGS[level]), 15, (2, 5, 90), level)
    elif group == "refine":
        for level in levels or ("resolved_base", "resolved_step", "resolved_grid", "resolved_fine", "resolved_window", "resolved_cap"):
            calculate(Propagator(SETTINGS[level]), 15, (2, 5, 90), level)
    elif group == "scan":
        engine = Propagator(SETTINGS["resolved_base"])
        for radius in STANDARD_RADII:
            calculate(engine, radius, STANDARD_ANGLES + ((2,) if radius == 15 else ()), "resolved_base")
        plan = json.loads((ROOT / "real_geometry_samples.json").read_text(encoding="utf-8"))
        for record in plan["supplemental"]:
            calculate(engine, record["radius_mm"], record["angles_deg"], "resolved_base")
    else:
        raise SystemExit("Expected pilot, refine or scan")


if __name__ == "__main__":
    try:
        main(sys.argv[1], sys.argv[2:])
    except Interrupted as error:
        event("local", str(error))
        raise SystemExit(75)


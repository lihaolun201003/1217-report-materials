"""P-only, single-worker representative forward scalar optical sensitivity."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True

import numpy as np
import psutil
import scipy
from scipy import fft, sparse
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
B = PHASE / "B_planar_single_arc"
sys.path.insert(0, str(B))
import local_b

DATA = {
    "bend": PHASE / "00_audit" / "EXPERIMENT_PRIORITY.json",
    "lift": PHASE / "F_s_bend_extension" / "coverage_matrix.csv",
    "cross": PHASE / "J_real_geometry_crossing" / "solver_frames_j.json",
}
CAP_AMPLITUDE = 0.09
NCLAD = 1.5
NOMINAL = dict(wavelength_um=1.31, delta_n=0.0065, width_um=7.0, height_um=7.0)
GIB = 1024 ** 3
PROCESS = psutil.Process()
START = time.monotonic()


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def csv_rows(path, rows):
    if rows:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def sample(case, blocking=False):
    cpu = psutil.cpu_percent(interval=.2 if blocking else None)
    available = psutil.virtual_memory().available
    disk = psutil.disk_usage(HERE.anchor).free
    with (HERE / "geometry_resource_usage.csv").open("a", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        if stream.tell() == 0:
            writer.writerow(("utc", "case", "pid", "cpu_percent", "available_bytes", "rss_bytes", "free_disk_bytes"))
        writer.writerow((datetime.now(timezone.utc).isoformat(), case, PROCESS.pid, cpu, available,
                         PROCESS.memory_info().rss, disk))
    control = HERE / "control.json"
    if control.is_file() and read(control).get("action", "run") != "run":
        raise InterruptedError("P queue control requested")
    if disk < 5 * GIB or available < 1.5 * GIB:
        raise InterruptedError(f"Resource guard: available={available} free_disk={disk}")
    return cpu, available


def wait_for_capacity(case):
    for _ in range(8):
        cpu, available = sample(case, blocking=True)
        if cpu < 86 and available >= 2 * GIB:
            return
        time.sleep(2)
    raise InterruptedError(f"Resource dispatch deferred after eight checks: CPU={cpu}, RAM={available}")


def flux_measure(modes, field):
    coefficients = modes.reshape(len(modes), -1).conj() @ field.ravel()
    powers = abs(coefficients) ** 2
    domain = float(np.vdot(field, field).real)
    total = float(powers.sum())
    if not 0 <= total <= domain + 5e-10 or domain > 1 + 5e-9:
        raise ValueError(f"Scalar power consistency failed: modes={total}, domain={domain}")
    return dict(modal_amplitudes_re_im=np.column_stack((coefficients.real, coefficients.imag)).tolist(),
                modal_power=powers.tolist(), fundamental_power=float(powers[0]),
                guided_power=total, domain_power=domain)


def cell_fraction(axis, pitch, lo, hi):
    return np.maximum(0, np.minimum(axis + pitch / 2, hi) - np.maximum(axis - pitch / 2, lo)) / pitch


class Engine(local_b.Propagator):
    def __init__(self, config, material):
        self.pitch, self.ds, pad, cap_width = config
        self.material = material
        pitch = self.pitch
        n = round(2 * pad / pitch)
        self.x = pitch * (np.arange(n) - (n - 1) / 2)
        scale = 2 * math.pi / material["wavelength_um"]
        beta = scale * NCLAD
        # Task B applies the curvature and diffraction operators using these module constants.
        local_b.K, local_b.BETA = scale, beta
        self.scale, self.beta = scale, beta
        self.width, self.height = material["width_um"], material["height_um"]
        self.x_in = cell_fraction(self.x, pitch, -self.width / 2, self.width / 2)
        self.y_in = cell_fraction(self.x, pitch, -self.height / 2, self.height / 2)
        self.index_sq_step = (NCLAD + material["delta_n"]) ** 2 - NCLAD ** 2
        self.potential_step = scale ** 2 * self.index_sq_step / (2 * beta)
        self.n2 = NCLAD ** 2 + self.index_sq_step * np.outer(self.y_in, self.x_in)
        self.potential = self.potential_step * np.outer(self.y_in, self.x_in)
        sponge = local_b.cap_grid(self.x, pad - cap_width, cap_width)
        self.absorb = CAP_AMPLITUDE * (sponge[:, None] + sponge[None, :])
        dispersion = -4 * np.sin(np.pi * fft.fftfreq(n)) ** 2 / pitch ** 2
        self.diffraction = (dispersion[None, :] + dispersion[:, None]) / (2 * beta)
        self.cached = {}
        self.steps = 0
        self.last_sample = time.monotonic()
        axis = sparse.diags((np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)), (-1, 0, 1),
                            shape=(n, n), format="lil")
        axis[0, -1] = axis[-1, 0] = 1
        operator = sparse.kronsum(axis.tocsr(), axis.tocsr()) / (2 * beta * pitch ** 2)
        operator += sparse.diags(self.potential.ravel())
        eig, vectors = eigsh(operator, k=6, which="LA", tol=1e-10,
                             v0=np.random.default_rng(57).standard_normal(n * n))
        bound = np.where(eig > 0)[0][::-1]
        if not 0 < len(bound) < len(eig):
            raise ValueError(f"Incomplete scalar guided selector: {eig}")
        self.modes = vectors[:, bound].T.reshape(len(bound), n, n)
        self.neff = (beta + eig[bound]) / scale
        self.residual = max(np.linalg.norm(operator @ vector - value * vector)
                            for value, vector in zip(eig[bound], vectors[:, bound].T))
        if self.residual > 1e-8:
            raise ValueError(f"Scalar eigensolver residual: {self.residual}")
        self.modes[0] *= np.sign(self.modes[0].sum())

    def tick(self):
        self.steps += 1
        if self.steps % 64 == 0 and time.monotonic() - self.last_sample > 3:
            sample(self.job)
            self.last_sample = time.monotonic()

    def cross(self, extent, theta, curvature, vertical_offset, axial_offset):
        # A follows straight z. B follows the local projected circular primitive.
        # The union of rectangular step cores is represented by exact slice-cell fractions.
        launch = self.modes[0].astype(complex)
        count = math.ceil(2 * extent / self.ds)
        ds = 2 * extent / count
        free = np.exp(1j * self.diffraction * ds)
        ylo, yhi = -self.height / 2, self.height / 2
        y_b = cell_fraction(self.x, self.pitch, ylo + vertical_offset, yhi + vertical_offset)
        y_overlap = cell_fraction(self.x, self.pitch, max(ylo, ylo + vertical_offset), min(yhi, yhi + vertical_offset))
        for t in range(count):
            self.tick()
            z = -extent + (t + 0.5) * ds - axial_offset
            local_theta = math.asin(math.sin(theta) + z * curvature)
            center = z * math.tan((theta + local_theta) / 2)
            half_width = self.width / (2 * math.cos(local_theta))
            x_b = cell_fraction(self.x, self.pitch, center - half_width, center + half_width)
            x_overlap = cell_fraction(self.x, self.pitch, max(-self.width / 2, center - half_width),
                                      min(self.width / 2, center + half_width))
            profile = np.outer(self.y_in, self.x_in) + np.outer(y_b, x_b) - np.outer(y_overlap, x_overlap)
            half = np.exp((1j * self.potential_step * profile - self.absorb) * (ds / 2))
            launch = half * fft.ifft2(free * fft.fft2(half * launch, workers=1), workers=1)
        return launch, ds


def setup():
    bend = read(DATA["bend"])["selected_planar_samples"]["B_G4_R15_right_angle"]
    with DATA["lift"].open(encoding="utf-8-sig", newline="") as stream:
        lift = next(r for r in csv.DictReader(stream) if r["scheme"] == "G4" and float(r["height_um"]) == 50)
    cross = next(r for r in read(DATA["cross"]) if r["scheme"] == "G4" and r["event_id"] == 662)
    assert abs(float(bend["length_mm"]) - math.radians(float(bend["signed_angle_deg"])) * float(bend["radius_mm"])) < 1e-9
    assert cross["kappa_a_um_inv"] == 0
    return dict(bend=bend, lift=lift, cross=cross)


def cases(expanded):
    for kind in ("lift", "cross", "bend"):
        yield kind, "nominal", {}, {}
        geometry_axis, values = {
            "bend": ("radius_offset_mm", (-0.25, 0.25)),
            "lift": ("lift_offset_um", (-5.0, 5.0)),
            "cross": ("angle_offset_deg", (-1.0, 1.0)),
        }[kind]
        for sign, value in zip(("minus", "plus"), values):
            yield kind, f"{geometry_axis}_{sign}", {geometry_axis: value}, {}
        if kind == "cross":
            yield kind, "receiver_vertical_offset", dict(vertical_offset_um=0.5), {}
    if expanded:
        for kind in ("lift", "cross", "bend"):
            for axis, values in (
                ("wavelength_um", (1.29, 1.33)),
                ("delta_n", (0.00585, 0.00715)),
                ("width_um", (6.5, 7.5)),
            ):
                for sign, value in zip(("minus", "plus"), values):
                    yield kind, f"{axis}_{sign}", {}, {axis: value}


def tier_config(kind, tag, tier):
    if kind == "cross":
        return {
            "base": (.4, .35, 56., 12.),
            "grid": (.35, .35, 56., 12.),
            "step": (.4, .175, 56., 12.),
            "window": (.4, .35, 64., 16.),
        }[tier]
    return {
        "base": (.5, 1.5, 36., 12.),
        "grid": (.4, 1.5, 36., 12.),
        "step": (.5, .75, 36., 12.),
        "window": (.5, 1.5, 48., 16.),
    }[tier]


def tiers(kind, name):
    if name == "nominal":
        return ("base", "grid", "step", "window")
    return ("base", "grid")


def run_case(kind, label, perturb, material, anchor, tier):
    config = tier_config(kind, label, tier)
    dependencies = {
        "kernel_sha256": sha(B / "local_b.py"), "driver_sha256": sha(Path(__file__)),
        "source_sha256": sha(DATA[kind]), "numpy": np.__version__, "scipy": scipy.__version__,
        "python": sys.version.split()[0],
    }
    identity = dict(kind=kind, label=label, parameters=perturb, material=material, config=config,
                    tier=tier, dependencies=dependencies)
    token = hashlib.sha256(json.dumps(identity, sort_keys=True).encode("utf-8")).hexdigest()
    path = HERE / "geometry_cases" / f"{kind}_{label}_{tier}_{token[:16]}.json"
    if path.is_file():
        row = read(path)
        payload = dict(row)
        old_hash = payload.pop("payload_sha256", None)
        if row["input_key"] == token and digest(payload) == old_hash:
            return row
    name = f"{kind}/{label}/{tier}"
    wait_for_capacity(name)
    started = time.monotonic()
    engine = Engine(config, material)
    engine.job = name
    launch = engine.modes[0].astype(complex)
    if kind == "cross":
        half_span = 160.0
        angle_deg = anchor["theta_b_deg"] + perturb.get("angle_offset_deg", 0)
        vertical = perturb.get("vertical_offset_um", 0.0)
        out, actual_step = engine.cross(half_span, math.radians(angle_deg), anchor["kappa_b_um_inv"], vertical, 0.0)
        length = 2 * half_span
        straight = engine.advance(launch, length, 0.0)
        dimensions = dict(angle_deg=angle_deg, kappa_b_um_inv=anchor["kappa_b_um_inv"],
                          axial_half_window_um=half_span, vertical_offset_um=vertical,
                          step_used_um=actual_step, lead_um=0)
        model_scope = "G4 event 662 local exact tangent+curvature reconstruction at nominal; hypothetical rotation/vertical offset; only the A forward through arm is projected"
    else:
        if kind == "lift":
            radius = 1000 * float(anchor["radius_mm"])
            height = float(anchor["height_um"]) + perturb.get("lift_offset_um", 0.0)
            angle = math.acos(1 - height / (2 * radius))
            pieces = ((radius * angle, -1 / radius), (radius * angle, 1 / radius))
            lead = 100.
            dimensions = dict(radius_um=radius, height_um=-height, two_arc_angle_rad=angle,
                              axial_span_um=2 * radius * math.sin(angle), lead_um=lead)
            model_scope = "F lift family with source G4 route 11 segment 3:0; rotated scalar bend plane; symmetric tangent dual circular arcs, height OFAT at constant R, axial span changes"
        else:
            radius = 1000 * (float(anchor["radius_mm"]) + perturb.get("radius_offset_mm", 0.0))
            angle = math.radians(float(anchor["signed_angle_deg"]))
            pieces = ((radius * angle, 1 / radius),)
            lead = 300.
            dimensions = dict(radius_um=radius, sweep_rad=angle, lead_um=lead)
            model_scope = "G4 5/2:3 nominal physical signed 90-degree planar arc with straight port leads; constant sweep and tangent frames under radius OFAT, endpoints move"
        length = sum(s for s, _ in pieces) + 2 * lead
        field = engine.advance(launch, lead, 0.0)
        for span, curvature in pieces:
            field = engine.advance(field, span, curvature)
        out = engine.advance(field, lead, 0.0)
        straight = engine.advance(launch, length, 0.0)
    signal, reference = (flux_measure(engine.modes, f) for f in (out, straight))
    metrics = {key.removesuffix("_power") + "_db": -10 * math.log10(signal[key] / reference[key])
               for key in ("fundamental_power", "guided_power", "domain_power")}
    if reference["fundamental_power"] < 0.98:
        raise ValueError("Straight control failed the scalar fundamental retention check")
    sample(name)
    row = dict(input_key=token, inputs=identity, anchor=anchor, geometry=dimensions,
               model="Task B finite-difference forward scalar split-step", model_scope=model_scope,
               boundary="outer quartic complex absorbing potential on periodic FFT domain, not an electromagnetic PML",
               normalization="unit discrete scalar launch norm; each monitored endpoint evaluated against its equal arc/axial length straight counterpart",
               output_port="normal plane of principal guide at end; no directional cross port calibration",
               alpha_db_cm=0, length_um=length, neff_paraxial=engine.neff.tolist(),
               eigen_residual=engine.residual, output=signal, straight=reference, contrast_db=metrics,
               directional_xt_db=None, elapsed_s=time.monotonic() - started)
    row["payload_sha256"] = digest(row)
    path.parent.mkdir(exist_ok=True)
    write_json(path, row)
    print(name, metrics, flush=True)
    return row


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode("utf-8")).hexdigest()


def summarize(results, failures, active):
    output = []
    for (kind, label), values in results.items():
        base = values.get("base")
        nominal = results.get((kind, "nominal"), {})
        for metric in ("fundamental_db", "guided_db", "domain_db"):
            find = lambda row: row["contrast_db"][metric]
            delta = u = None
            grade = "E"
            status = "missing paired numerical runs"
            if base is not None and "base" in nominal:
                delta = find(base) - find(nominal["base"])
                common = sorted((set(values) & set(nominal)) - {"base"})
                if "grid" in common and {"step", "window"} <= set(nominal):
                    numerical_spread = sum(abs(find(nominal[c]) - find(nominal["base"])) for c in ("step", "window"))
                    u = numerical_spread + sum(abs((find(values[c]) - find(nominal[c])) - delta) for c in common)
                    if label == "nominal":
                        u = sum(abs(find(nominal[c]) - find(nominal["base"])) for c in ("grid", "step", "window"))
                    stable = u <= .005
                    if label != "nominal" and metric == "guided_db" and len(base["neff_paraxial"]) != len(nominal["base"]["neff_paraxial"]):
                        status = "scalar guided subspace dimension changed"
                        grade = "D"
                    elif label == "nominal" and stable:
                        status, grade = "scoped nominal scalar endpoint candidate", "B"
                    elif label != "nominal" and stable and abs(delta) >= max(.005, 3 * u):
                        status, grade = "resolved at scoped engineering threshold", "B"
                    else:
                        status, grade = "below engineering threshold or numerical convergence unresolved", "D"
                else:
                    status, grade = "paired scalar endpoint available and independent refinement pending", "D"
            if kind == "cross" and metric == "domain_db" and base:
                status, grade = "whole-window diagnostic includes both arms and radiation", "D"
            output.append(dict(structure=kind, scenario=label, metric=metric,
                               base_db=find(base) if base else None, delta_vs_nominal_db=delta,
                               sampled_numerical_change_db=u, evidence_grade=grade, status=status,
                               v2_admitted=False, input_key=base["input_key"] if base else None))
    csv_rows(HERE / "geometry_sensitivity.csv", output)
    write_json(HERE / "geometry_run_status.json", dict(execution_pid=PROCESS.pid if active else None, active=active,
               one_scalar_worker=True, target_is_system_cpu_percent=80, failures=failures,
               results=len(output), raw_count=sum(len(v) for v in results.values()),
               v2_admitted=0, runtime_s=time.monotonic()-START))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expanded", action="store_true")
    args = parser.parse_args()
    anchors = setup()
    results = {}
    failures = []
    try:
        for kind, label, perturb, override in cases(args.expanded):
            material = NOMINAL | override
            values = results.setdefault((kind, label), {})
            for tier in tiers(kind, label):
                try:
                    values[tier] = run_case(kind, label, perturb, material, anchors[kind], tier)
                except (ArithmeticError, ValueError, OSError, scipy.sparse.linalg.ArpackNoConvergence) as error:
                    failures.append(dict(case=kind, label=label, tier=tier, reason=str(error)))
                    print(failures[-1], flush=True)
                    if isinstance(error, InterruptedError):
                        return
            summarize(results, failures, active=True)
    finally:
        summarize(results, failures, active=False)


if __name__ == "__main__":
    main()


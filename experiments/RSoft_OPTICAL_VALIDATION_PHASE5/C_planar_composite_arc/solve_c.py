"""Serial signed-curvature propagation, using the Task B scalar kernel."""
import argparse
import csv
import hashlib
import json
import math
import msvcrt
import os
from pathlib import Path
import sys
import time

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import psutil
import scipy
from geometry_c import OUT, SOURCES, motifs

PHASE = OUT.parent
B = PHASE / "B_planar_single_arc"
sys.path.insert(0, str(B))
from local_b import Propagator, SETTINGS, Interrupted, contrast
from native_b import FIELDS, RESOURCES, append_csv, sha, utc, write_json

SIGNAL = OUT / "scheduler.signal"
METRICS = ("fundamental", "guided", "window", "window_fixed_36um")
LEVELS = ("resolved_base", "resolved_step", "resolved_grid", "resolved_window", "resolved_cap",
          "resolved_fine", "port_600")
MASS = 1024**3
CACHE = OUT / "scalar"
VERSIONS = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
            "kernel_sha256": sha(B / "local_b.py"), "driver_sha256": sha(Path(__file__))}


def signal():
    return SIGNAL.read_text(encoding="ascii").strip() if SIGNAL.exists() else ""


def event(job, state, key="", attempt="", detail=""):
    values = (utc(), "C", job, state, key, attempt, detail)
    append_csv(PHASE / "execution_index.csv", FIELDS, dict(zip(FIELDS, values)))


def checkpoint(status, job, **details):
    path = PHASE / "checkpoint.json"
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    data["task_C"] = dict(status=status, step=job, updated_utc=utc(),
                          scheduler_pid=os.getpid() if status == "running" else None, **details)
    write_json(path, data)


def resource(job, output=None):
    process = psutil.Process()
    values = (utc(), "C", job, process.pid, psutil.cpu_percent(),
              psutil.virtual_memory().available, process.memory_info().rss,
              output.stat().st_size if output and output.exists() else 0)
    append_csv(PHASE / "resource_usage.csv", RESOURCES, dict(zip(RESOURCES, values)))


class Engine(Propagator):
    def tick(self):
        self.steps += 1
        if self.steps % 48:
            return
        request = signal()
        if request:
            raise Interrupted(request)
        now = time.monotonic()
        if now - self.last_sample > 10:
            resource(self.job)
            self.last_sample = now
            if psutil.virtual_memory().available < MASS:
                raise Interrupted("resource_deferred")


def schedule_guard(job):
    for _ in range(6):
        if signal():
            raise Interrupted(signal())
        cpu = psutil.cpu_percent(interval=1)
        resource(job)
        if cpu < 85 and psutil.virtual_memory().available >= MASS:
            return
        time.sleep(5)
    raise Interrupted("resource_deferred")


def sequence(motif):
    return [(p["length_mm"]*1000, p["kappa_mm_inv"]/1000) for p in motif["pieces"]]


def arc(radius, angle):
    return (1000*radius*abs(angle), math.copysign(1/(1000*radius), angle))


def fit(sequence_um):
    x, y, phi = 0.0, 0.0, 0.0
    for length, curvature in sequence_um:
        if curvature:
            end = phi + length*curvature
            x += (math.sin(end) - math.sin(phi))/curvature/1000
            y += (math.cos(phi) - math.cos(end))/curvature/1000
            phi = end
        else:
            x += length*math.cos(phi)/1000
            y += length*math.sin(phi)/1000
    return [x, y, phi]


def controls(geo):
    two, four, single, u, z, three = geo["samples"][:6]
    assert [m["route_id"] for m in (two, four, u, z)] == [2, 156, 330, 744]
    a = four["pieces"][0]["sweep"]
    x, y = four["longitudinal_mm"], four["lateral_mm"]
    r = (x*x+y*y)/(4*abs(y))
    phi = math.copysign(2*math.atan2(abs(y), x), y)
    r_u = abs(u["lateral_mm"])/2
    theta = u["net_rad"]
    actuals = list(motifs("G4", json.loads(SOURCES["G4"].read_text(encoding="utf-8-sig"))["routes"]))
    zseq = sequence(z)
    other = min((m for m in actuals if m["id"] != z["id"] and "Z" in m["tags"]
                 and m["source_valid"] and min(m["lead_available_mm"]) >= 0.6
                 and abs(sequence(m)[0][1]-zseq[0][1]) < 1e-12
                 and abs(sequence(m)[0][0]-zseq[0][0]) < 1e-7
                 and abs(sequence(m)[2][0]-zseq[2][0]) < 1e-7
                 and abs(sequence(m)[2][1]-zseq[2][1]) < 1e-12
                 and abs(sequence(m)[1][0]-zseq[1][0]) > 1e-3),
                key=lambda m: (sequence(m)[1][0], m["id"]))
    result = {
        "traditional_U": (u, [arc(r_u, theta)], "matched endpoints and tangents, same accumulated angle"),
        "traditional_four": (four, [arc(r, phi), arc(r, -phi)], "matched endpoints and tangents and length"),
        "unequal_four": (four, [arc(15, phi), arc(2*r-15, -phi)], "matched endpoints, tangents, length, lateral offset; R15/R45"),
        "same_turn_four": (four, [arc(15, a), arc(15, a), arc(15, -a), arc(15, -a)],
                           "permutation of measured signed arcs; same length and cumulative turning, changed endpoints"),
        "other_real_Z": (z, sequence(other), f"other real G4 gap with same signed angles and radii: {other['id']}"),
    }
    for name in ("traditional_U", "traditional_four", "unequal_four"):
        actual, seq, _ = result[name]
        assert np.allclose(fit(seq), [actual["longitudinal_mm"], actual["lateral_mm"],
                                      actual["net_rad"]], atol=1e-10, rtol=0)
    return result, other


def get_plan(geo):
    plan = {}
    for m in geo["samples"]:
        expected = [m["longitudinal_mm"], m["lateral_mm"], m["net_rad"]]
        assert np.allclose(fit(sequence(m)), expected, atol=1e-7, rtol=0)
        plan[m["id"]] = sequence(m)
    pairs, other = controls(geo)
    for name, (_, seq, _) in pairs.items():
        plan[name] = seq
    theta = math.acos(1-0.05/(2*15))
    plan["rotated_h50"] = [arc(15, theta), arc(15, -theta)]
    return plan


def propagate(engine, field, pieces):
    outputs = []
    for length, curvature in pieces:
        field = engine.advance(field, length, curvature)
        outputs.append(engine.measure(field))
    return field, outputs


def calculate(engine, name, pieces, lead, diagnostics):
    ref_cache, iso_cache = {}, {}
    total = sum(length for length, _ in pieces)
    launch = engine.modes[0].astype(complex)
    entrance = engine.advance(launch, lead, 0)

    def reference(body_length):
        key = round(body_length, 8)
        if key not in ref_cache:
            body = engine.advance(entrance, body_length, 0)
            ref_cache[key] = engine.measure(engine.advance(body, lead, 0))
        return ref_cache[key]

    compound, internal = propagate(engine, entrance, pieces)
    output_field = engine.advance(compound, lead, 0)
    output = engine.measure(output_field)
    straight = reference(total)
    isolated = []
    for length, curvature in pieces:
        if not curvature:
            continue
        key = (round(length, 8), abs(curvature))
        if key not in iso_cache:
            bend = engine.advance(entrance, length, abs(curvature))
            iso_cache[key] = engine.measure(engine.advance(bend, lead, 0))
        member = iso_cache[key]
        if curvature < 0:
            member = dict(member, mode_amplitudes_re_im=[[-v for v in a] if i == 1 else a
                          for i, a in enumerate(member["mode_amplitudes_re_im"])])
        iso_ref = reference(length)
        isolated.append(dict(length_um=length, curvature_um_inv=curvature, output=member,
                             straight=iso_ref, loss_db=contrast(member, iso_ref)))
    paired = contrast(output, straight)
    additive = {key: sum(r["loss_db"][key] for r in isolated) for key in METRICS}
    residual = {key: paired[key]-additive[key] for key in METRICS}
    checks = {
        "straight_projection_pass": straight["mode_powers"][0] >= 0.98,
        "orthogonal_odd_background_pass": max(s["mode_powers"][2] for s in [*internal, output, straight]) < 1e-12,
        "budget_powers_pass": True,  # Engine.measure raises on violation at any recorded section.
    }
    if diagnostics:
        # Orthogonal transverse-axis swap implements R90 followed by a sign reflection
        # whose parity is fixed separately on the reflected compound.
        mirror, _ = propagate(engine, entrance[:, ::-1], [(ell, -k) for ell, k in pieces])
        mirror = engine.advance(mirror, lead, 0)
        checks["mirror_complex_l2"] = float(np.linalg.norm(output_field-mirror[:, ::-1]))
        if name == "rotated_h50":
            class RotatedEngine(Engine):
                def advance(self, field, length, curvature):
                    return super().advance(field.T, length, curvature).T

            rotated = RotatedEngine.__new__(RotatedEngine)
            rotated.__dict__ = engine.__dict__
            vertical, _ = propagate(rotated, entrance.T, pieces)
            vertical = rotated.advance(vertical, lead, 0)
            checks["transverse_rotation_complex_l2"] = float(np.linalg.norm(output_field-vertical.T))
            checks["odd_axis_rotation"] = engine.measure(vertical)
    assert all(checks[k] for k in ("straight_projection_pass", "orthogonal_odd_background_pass", "budget_powers_pass"))
    return dict(launch=engine.measure(launch), entrance=engine.measure(entrance), junctions=internal,
                output=output, straight=straight, total_length_um=total+2*lead, isolated=isolated,
                loss_db=paired, additive_db=additive, compound_minus_additive_db=residual,
                checks=checks, scalar_neff=engine.neff.tolist(), eigen_residual=engine.eigen_residual,
                mode_order=["fundamental", "odd_plane", "odd_binormal"])


def compute_case(name, pieces, level):
    lead = 600 if level == "port_600" else 300
    config = SETTINGS["resolved_base" if level == "port_600" else level]
    params = {"case": name, "level": level, "lead_um_each": lead, "sequence_um_um_inv": pieces,
              "pitch_ds_halfwidth_capwidth_cappeak": config, "versions": VERSIONS,
              "wavelength_um": 1.31, "square_core_um": 7, "core_index": 1.5065, "clad_index": 1.5000,
              "nominal_db_cm": 0.05, "model_db_cm": 0.0, "pml": None,
              "boundary": "periodic stencil and quartic CAP", "solver": "Task B forward scalar FFT split step",
              "launch": "unit norm straight fundamental", "ports": "local normal plane",
              "phase_reference": "cladding carrier and B parity-defined real straight modes"}
    params = json.loads(json.dumps(params))
    key = hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest()
    path = CACHE / f"{name}__{level}__{key}.json"
    if path.exists():
        cached = json.loads(path.read_text(encoding="utf-8"))
        if cached.get("parameters") == params and "checks" in cached and "loss_db" in cached:
            event(name, "cached", key, detail=path.name)
            return
        raise ValueError(f"Cache content failed identity check: {path}")
    schedule_guard(name)
    for attempt in (1, 2):
        event(name, "started", key, attempt, level)
        try:
            engine = Engine(config)
            engine.job = name
            result = calculate(engine, name, pieces, lead, level == "resolved_base" and name in
                               ("G4_r2_2p1_2p2", "G4_r156_0p1_0p4", "rotated_h50"))
            write_json(path, dict(parameters=params, **result))
            resource(name, path)
            event(name, "completed", key, attempt, path.name)
            print(f"{name} {level} {result['loss_db']}", flush=True)
            return
        except Interrupted:
            event(name, "interrupted", key, attempt, level)
            raise
        except (ArithmeticError, OSError, ValueError) as error:
            event(name, "failed", key, attempt, str(error))
            if attempt == 2:
                raise


def jobs(plan, group):
    names = list(plan)
    if group == "pilot":
        return [(name, "resolved_base") for name in names[:2]]
    if group == "screen":
        return [(name, "resolved_base") for name in names]
    if group == "refine":
        return [(name, level) for name in names[:2] for level in LEVELS]
    sweep = [(name, "resolved_base") for name in names]
    return sweep + [(name, level) for level in LEVELS[1:] for name in names[:2]]


def run(group, resume):
    geo = json.loads((OUT / "planar_structure_geometry.json").read_text(encoding="utf-8"))
    plan = get_plan(geo)
    CACHE.mkdir(exist_ok=True)
    with (OUT / ".scheduler.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        if resume:
            SIGNAL.unlink(missing_ok=True)
        for name, level in jobs(plan, group):
            job = f"{name}/{level}"
            try:
                if signal():
                    raise Interrupted(signal())
                checkpoint("running", job)
                compute_case(name, plan[name], level)
            except Interrupted as error:
                checkpoint(str(error), job, exit_code=75)
                return 75
            except Exception as error:
                checkpoint("failed", job, error=str(error))
                raise
        checkpoint("queue_finished", group, exit_code=0)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "resume", "pause", "stop", "status"))
    parser.add_argument("group", nargs="?", choices=("all", "pilot", "screen", "refine"), default="all")
    args = parser.parse_args()
    if args.action in ("pause", "stop"):
        temporary = SIGNAL.with_suffix(f".{os.getpid()}.tmp")
        temporary.write_text(args.action, encoding="ascii")
        temporary.replace(SIGNAL)
        return 0
    if args.action == "status":
        state = json.loads((PHASE / "checkpoint.json").read_text(encoding="utf-8-sig")).get("task_C", {})
        pid = state.get("scheduler_pid")
        print(json.dumps({"checkpoint": state, "pid_exists": bool(pid and psutil.pid_exists(pid)),
                          "signal": signal(), "saved_results": len(list(CACHE.glob("*.json")))}, indent=2))
        return 0
    return run(args.group, args.action == "resume")


if __name__ == "__main__":
    raise SystemExit(main())


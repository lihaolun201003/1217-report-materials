"""Task I FullWAVE controls and isolated serial queue."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import msvcrt
import os
from pathlib import Path
import re
import subprocess
import sys
import threading
import time

import psutil

ROOT = Path(__file__).resolve().parent
PHASE = ROOT.parent
sys.path.insert(0, str(PHASE / "G_fullwave_power_normalization"))
import queue_g as g

SIGNAL = ROOT / "scheduler.signal"
LOG_LOCK = threading.Lock()


def append(path, row):
    with LOG_LOCK:
        g.append(path, row)
ARGS = ["-hide", "design.ind", "prefix=out", "wait=0"]
PORTS = {"P1": 180., "P2": 0., "P3": 90., "P4": -90.}
THROUGH = {"P1": "P2", "P2": "P1", "P3": "P4", "P4": "P3"}
CROSS = {p: tuple(q for q in PORTS if q not in (p, THROUGH[p])) for p in PORTS}


def xy(phi, r):
    return tuple(round(r * v, 10) for v in (math.sin(math.radians(phi)), 0, math.cos(math.radians(phi))))


def deck_for(source, kind, angle=90., grid=.32, stop=145, pml=2, margin=15,
             amplitude=1, mode=0, aperture=14, dt=.09, tilt=1, source_radius=12, port_radius=8, global_file=False):
    # Fixed physical port convention. Endpoint order only controls the excited pathway orientation.
    ports = dict(PORTS, P3=angle, P4=angle-180)
    src = ports[source]
    other = CROSS[source]
    origin = xy(src, source_radius)
    phi = ports[THROUGH[source]]
    direction = max(((1, math.sin(math.radians(phi))), (3, math.cos(math.radians(phi)))),
                    key=lambda pair: abs(pair[1]))
    primary = direction[0] if direction[1] > 0 else -direction[0]
    out = g.straight(grid, stop=stop)[0].split("\nsegment ", 1)[0]
    settings = dict(boundary_min=-margin, boundary_max=margin, domain_min=-margin,
                    domain_max=margin, fdtd_pml_width_x=pml, fdtd_pml_width_y=pml,
                    fdtd_pml_width_z=pml, fdtd_time_step_auto=0, fdtd_time_step=dt,
                    fdtd_launch_direction=primary, launch_position=origin[0],
                    launch_position_y=0, launch_position_z=origin[2],
                    launch_angle=phi, launch_theta=0, launch_tilt=tilt,
                    launch_power=amplitude, polarization=1)
    if global_file:
        settings.update(launch_type="LAUNCH_FILE", launch_file=f"mode_ey.m{mode:02d}")
    # Set both the global and local symbol explicitly. FullWAVE 2020.03 manual pp. 56, 68.
    for key, value in settings.items():
        out, updated = re.subn(rf"(?m)^{re.escape(key)} = .*$", f"{key} = {value}", out)
        if not updated:
            out += f"{key} = {value}\n"
    span = max(22, margin+5)
    spans = [(xy(src,span), xy(phi,span), True)]
    if kind == "crossing":
        other_angle = ports[other[0]]
        branch_span = span/max(abs(v) for v in xy(other_angle,1))
        spans.append((xy(other_angle,branch_span),xy(ports[other[1]],branch_span),True))
    elif kind == "noncrossing":
        if angle!=90:
            raise ValueError("Interrupted receiver stubs require orthogonal axes")
        spans.extend((xy(ports[p],5.5),xy(ports[p],22),False) for p in other)
    for i,(a,b,extended) in enumerate(spans,1):
        out += f"\nsegment {i}\n"
        for prefix, point in (("begin", a), ("end", b)):
            for axis, coord in zip("xyz", point):
                out += f"\t{prefix}.{axis} = {coord}\n"
        out += f"\textended = {int(extended)}\nend segment\n"
    launch_type = "LAUNCH_FILE" if mode or global_file else "LAUNCH_WGMODE"
    out += f"\npathway 1\n\t1\nend pathway\n\nlaunch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = {launch_type}\n\tlaunch_mode = 0\n"
    for key in ("launch_position", "launch_position_y", "launch_position_z", "launch_angle",
                "launch_theta", "launch_tilt", "launch_power"):
        out += f"\t{key} = {settings[key]}\n"
    if mode or global_file:
        out += f"\tlaunch_file = mode_ey.m{mode:02d}\n"
    out += "end launch_field\n\n"
    ids = {}
    count = len(spans)+1
    separation = port_radius
    for p, angle_p in ports.items():
        point = xy(angle_p, separation)
        flux_id = count + len(ids) * 2
        # The monitors use each fixed port's outward normal. Keep unmerged flux and vector field.
        out += g.monitor(flux_id, point, aperture, aperture, angle_p, 0)
        out += g.monitor(flux_id+1, point, aperture, aperture, angle_p, 0, 0, True)
        ids[p] = {"net": flux_id, "field": flux_id+1, "xyz_um": point, "normal": xy(angle_p, 1), "phi_deg": angle_p}
    return out.encode("ascii"), dict(source=source, geometry=kind, angle_deg=angle,
        grid_um=grid, stop_ct_um=stop, dt_ct_um=dt, pml_um=pml, aperture_um=aperture,
        xz_half_um=margin, y_bounds_um=[-11,11], monitor_step_ct_um=.131,
        source_xyz_um=origin, fdtd_launch_direction=primary, launch_angle_deg=phi,
        launch_power_requested=amplitude, requested_mode=mode, global_file=global_file, launch_tilt=tilt, monitors=ids,
        material=dict(wavelength_um=1.31, core_um=[7,7], n_core=1.5065, n_clad=1.5,
                      modeled_alpha=0, nominal_routing_alpha_db_cm=.05))


def designs(batch):
    if batch == "calibration":
        for source in PORTS:
            yield "cal_" + source, deck_for(source, "blank")
        yield "cal_P1_power4", deck_for("P1", "blank", amplitude=4)
        yield "cal_P1_raw_baseline", deck_for("P1", "blank", amplitude=1)
        yield "cal_P1_mode2", deck_for("P1", "blank", mode=2)
    elif batch == "source_restore":
        for source in PORTS:
            yield "untilted_" + source, deck_for(source, "blank", tilt=0)
        yield "untilted_P1_cross", deck_for("P1", "crossing", tilt=0)
    elif batch == "orthogonal":
        for source in PORTS:
            yield "orth_" + source, deck_for(source, "crossing")
        for kind in ("blank", "crossing"):
            for suffix, kwargs in (
                ("fine", {"grid":.27}), ("late", {"stop":190}), ("pml", {"pml":3}),
                ("window", {"margin":17}), ("aperture", {"aperture":12}),
                ("dt", {"dt":.075}),
            ):
                yield f"orth_P1_{kind}_{suffix}", deck_for("P1", kind, **kwargs)
        yield "orth_P1_noncrossing", deck_for("P1", "noncrossing")
        yield "orth_P1_mode2", deck_for("P1", "crossing", mode=2)
    elif batch in ("bpm","bpm_mode_restore"):
        yield from bpm_designs(batch=="bpm_mode_restore")
    elif batch == "oblique":
        for angle in (64.32071138054314, 48.721308679441734):
            for kind in ("blank", "crossing"):
                yield f"oblique_{angle:.6f}_P1_{kind}", deck_for("P1", kind, angle=angle,margin=20,source_radius=18,port_radius=15,stop=170)
        for mode,kind in ((0,"blank"),(2,"blank"),(2,"crossing")):
            yield f"fileglobal_m{mode}_{kind}", deck_for("P1",kind,mode=mode,global_file=True)
    else:
        raise ValueError(batch)


def bpm_designs(repair=False):
    sys.path.insert(0, str(PHASE.parent/"RSoft_OPTICAL_VALIDATION_PHASE3/scripts"))
    from crossing import bpm_cross
    from beamprop_normal_core import normal_width, remove_phase
    from convergence_runs import symbols

    angle = 10.47531384
    controls = [
        ("coarse", .25, .35, 24, 2), ("base", .175, .35, 24, 2),
        ("fine", .125, .35, 24, 2), ("step", .175, .175, 24, 2),
        ("window", .175, .35, 30, 2), ("pade", .175, .35, 24, 3),
    ]
    for mode in ((1,) if repair else (0,1)):
        variations = controls[1:3] if repair else (controls if mode==0 else controls[:3])
        for label, grid, step, pad, order in variations:
            for present in (False,True):
                deck = remove_phase(normal_width(bpm_cross(angle,grid,step,pad,present,0,True),angle))
                deck = symbols(deck,{"pade_order":order,"pade_order_denominator":order})
                if mode:
                    deck = deck.replace(b"launch_file = basis0.dat",b"launch_file = basis1.dat")
                if repair:
                    deck = b"launch_type = LAUNCH_FILE\nlaunch_file = basis1.dat\n" + deck
                geometry = "crossing" if present else "blank"
                suffix = "g" if repair else ""
                yield f"bpm_m{mode}{suffix}_{label}_{geometry}", (deck,dict(solver="BeamPROP", geometry=geometry,
                    angle_deg=angle, requested_mode=mode, source="P1", grid_um=grid, z_step_um=step,
                    pad_um=pad,pade_order=order,boundary="BC_STBC", configuration=label,
                    physical_scope="straight coplanar tangent surrogate; scalar one-polarization",
                    route_event_ids=["535","662"],wavelength_um=1.31,core_um=[7,7],n_core=1.5065,n_clad=1.5))


def run_case(name, deck, metadata, exe_hash, bp_aux):
    solver = metadata.get("solver","FullWAVE")
    is_bpm = solver == "BeamPROP"
    mode = metadata["requested_mode"]
    aux = {f"mode_{c}.m{mode:02d}": g.MODES / f"out_{c}.m{mode:02d}" for c in g.COMPONENTS} if mode or metadata.get("global_file") else {}
    exe = g.EXE.with_name("bsimw32.exe") if is_bpm else g.EXE
    if is_bpm:
        aux = bp_aux
    # Net monitors are normalized by the first source unless this is the explicit input-scale control.
    args = ARGS + (["fdtd_p0_index=0"] if name.endswith(("power4", "raw_baseline")) else [])
    if is_bpm:
        args += ["monitor_step_size=4", "num_threads=2"]
    identity = dict(solver=f"RSoft {solver} 2020.03", exe_sha256=exe_hash, args=args,
                    deck_sha256=hashlib.sha256(deck).hexdigest(),
                    aux_sha256={n:hashlib.sha256(value if is_bpm else value.read_bytes()).hexdigest()
                                for n,value in aux.items()})
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    needed = ["design.ind", "log.txt", *aux]
    if is_bpm:
        needed += ["out.mon","out.fld"]
    else:
        needed += ["out.tmn","out.ptm"] + [f"out_m{m['field']}_f1_{c}.dat"
             for m in metadata["monitors"].values() for c in g.COMPONENTS]
    target = ROOT/"native"/name/key[:16]
    for prior in sorted(target.glob("*/result.json"), reverse=True):
        record = json.loads(prior.read_text())
        old = json.loads((prior.parent/"case.json").read_text())
        if old["input_key"] == key and record["success"] and all(
                (prior.parent/n).is_file() and g.sha(prior.parent/n)==record["sha256"].get(n) for n in needed):
            return "cache_hit", prior.parent, key
    if len(list(target.glob("attempt-*"))) >= 2:
        return "retry_budget_exhausted", None, key
    if psutil.virtual_memory().available < 2.75*2**30 or psutil.disk_usage(str(ROOT.anchor)).free < 5*2**30 or psutil.cpu_percent(interval=1)>85:
        return "resource_deferred", None, key
    active = g.processes()
    if any((proc["name"] or "").lower()!="bsimw32.exe" for proc in active) or (active and not is_bpm):
        raise RuntimeError("Another optical solver is active.")
    raw = target/f"attempt-{time.time_ns()}"
    raw.mkdir(parents=True)
    (raw/"design.ind").write_bytes(deck)
    for file, source in aux.items():
        (raw/file).write_bytes(source if is_bpm else source.read_bytes())
    g.save(raw/"case.json", dict(metadata, **{k:v for k,v in identity.items() if k!="solver"},
         solver=identity["solver"], input_key=key, case=name,
         input_sources={"scalar_basis_from":str(g.MODES)} if is_bpm else {n:str(p) for n,p in aux.items()}))
    append(PHASE/"execution_index.csv",(g.now(),"I",name,"started",key,raw.name,""))
    started = time.monotonic()
    interrupted = None
    with (raw/"stdout.log").open("wb") as stdout, (raw/"stderr.log").open("wb") as stderr:
        env = dict(os.environ)
        env["PATH"] = str(exe.parent) + os.pathsep + env.get("PATH","")
        child = subprocess.Popen([str(exe), *args], cwd=raw, stdout=stdout, stderr=stderr, env=env,
                                 creationflags=subprocess.CREATE_NO_WINDOW)
        proc = psutil.Process(child.pid)
        g.save(raw/"process.json", dict(pid=child.pid, create_time=proc.create_time()))
        try:
            while child.poll() is None:
                cpu = psutil.cpu_percent(interval=1)
                mem = psutil.virtual_memory().available
                disk = psutil.disk_usage(str(ROOT.anchor)).free
                try:
                    rss = proc.memory_info().rss
                except psutil.NoSuchProcess:
                    rss = 0
                size = sum(f.stat().st_size for f in raw.glob("out*") if f.is_file())
                row = (g.now(),name,child.pid,cpu,mem,rss,size,disk)
                append(ROOT/"native_resource_usage.csv",row)
                append(PHASE/"resource_usage.csv",(row[0],"I",*row[1:7]))
                if signal() == "stop" or time.monotonic()-started>300 or mem<1.25*2**30 or disk<3*2**30:
                    interrupted = "operator stop, 300 s budget, or critical resource limit"
                    break
        finally:
            if child.poll() is None:
                child.terminate()
            try:
                child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait(timeout=10)
    missing = [n for n in needed if not (raw/n).is_file() or not (raw/n).stat().st_size]
    errors = [line for name_ in ("log.txt","stdout.log","stderr.log") if (raw/name_).is_file()
              for line in (raw/name_).read_text(errors="replace").splitlines()
              if re.search(r"fatal|invalid|license.*(error|fail|denied)|error:",line,re.I)]
    good = child.returncode==0 and not missing and not errors and interrupted is None
    g.save(raw/"result.json", dict(success=good, native_returncode=child.returncode,
        missing=missing, errors=errors, interrupted=interrupted, seconds=time.monotonic()-started,
        sha256={f.name:g.sha(f) for f in raw.iterdir() if f.is_file()}))
    return ("completed" if good else "failed"), raw, key


def signal():
    return SIGNAL.read_text(encoding="ascii").strip() if SIGNAL.exists() else ""


def checkpoint(**updates):
    path = PHASE/"checkpoint.json"
    state = json.loads(path.read_text(encoding="utf-8-sig"))
    task = state.setdefault("task_I", {})
    cases = updates.pop("case", None)
    if cases:
        task.setdefault("native_cases", {})[cases[0]] = cases[1]
    task.update(updated_utc=g.now(), **updates)
    state["task_I"] = task
    g.save(path,state)
    g.save(ROOT/"native_queue_summary.json",task)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("run","resume","pause","stop","status","plan"))
    parser.add_argument("batch", choices=("calibration","source_restore","orthogonal","oblique","bpm","bpm_mode_restore"), nargs="?", default="calibration")
    parser.add_argument("--label", default=".")
    parser.add_argument("--light-workers", type=int, choices=(1,2), default=1)
    args = parser.parse_args()
    if args.operation in ("pause","stop"):
        SIGNAL.write_text(args.operation,encoding="ascii")
        return
    if args.operation == "status":
        print(json.dumps(dict(signal=signal(), solvers=g.processes(),
              task=json.loads((PHASE/"checkpoint.json").read_text(encoding="utf-8-sig")).get("task_I"))))
        return
    pending = [(n,d,m) for n,(d,m) in designs(args.batch) if re.search(args.label,n)]
    if args.operation == "plan":
        print(json.dumps({n:m for n,d,m in pending},indent=2))
        return
    with (PHASE/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        state = "batch_failed"
        try:
            if args.operation == "resume":
                SIGNAL.unlink(missing_ok=True)
            if g.processes():
                raise RuntimeError("Optical solver already active.")
            if not (ROOT/"native_resource_usage.csv").exists():
                append(ROOT/"native_resource_usage.csv",("utc","case","pid","cpu_percent",
                         "available_bytes","rss_bytes","output_bytes","disk_free_bytes"))
            bp_aux = {}
            if args.batch.startswith("bpm"):
                from summarize import basis_inputs
                bp_aux = basis_inputs(g.MODES)
            exe_hash = g.sha(g.EXE.with_name("bsimw32.exe") if args.batch.startswith("bpm") else g.EXE)
            checkpoint(status="running", batch=args.batch, scheduler_pid=os.getpid(), J_started=False)
            g.save(ROOT/f"native_plan_{args.batch}.json",{n:m for n,d,m in pending})
            def collect(name, result):
                label, folder, key = result
                path = folder.relative_to(ROOT).as_posix() if folder else None
                append(PHASE/"execution_index.csv",(g.now(),"I",name,label,key,folder.name if folder else "",path or ""))
                checkpoint(case=(name,dict(status=label,path=path,input_key=key)))
                print(json.dumps([name,label,path]),flush=True)

            workers = args.light_workers if args.batch.startswith("bpm") else 1
            with ThreadPoolExecutor(max_workers=workers) as pool:
                index = 0
                while index<len(pending) and not signal():
                    width = 1
                    if index>=2 and workers==2 and psutil.virtual_memory().available>=3.5*2**30:
                        if psutil.cpu_percent(interval=.3)<80 and psutil.disk_usage(str(ROOT.anchor)).free>=5*2**30:
                            width=2
                    jobs = pending[index:index+width]
                    futures = [(n,pool.submit(run_case,n,d,m,exe_hash,bp_aux)) for n,d,m in jobs]
                    for name,future in futures:
                        collect(name,future.result())
                    index+=len(jobs)
            state = {"stop":"operator_stopped","pause":"paused"}.get(signal(),"batch_exited")
        finally:
            try:
                checkpoint(status=state,scheduler_pid=None,solver_processes=g.processes())
            finally:
                lock.seek(0)
                msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)


if __name__ == "__main__":
    main()


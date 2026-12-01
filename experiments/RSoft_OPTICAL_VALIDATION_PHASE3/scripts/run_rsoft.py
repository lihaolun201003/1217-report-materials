"""RSoft 2020.03 batch runner for local optical validation (lengths in µm)."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

import psutil
import windows_budget as budget

ROOT = Path(__file__).resolve().parents[1]
WAVELENGTH = 1.31
CORE = 7.0
NCLAD = 1.5
DELTA = 0.0065
RADIUS = 15000.0
HEIGHTS = (50, 100, 150, 200, 250, 300, 350, 400, 450, 700)
ALPHA_DB_CM = 0.05
IMAG_INDEX = ALPHA_DB_CM * WAVELENGTH * math.log(10) / (40 * math.pi * 10000)

OFFICIAL = {
    "femsim": ("FemSIM/channel.ind", ("out.nef", "out_ex.m00")),
    "bsimw32": ("BeamPROP/coupler.ind", ("out.mon",)),
    "fullwave": ("FullWAVE/wg.ind", ("out.tmn",)),
}


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def write_json(path, data):
    tmp = path.with_suffix(f".{os.getpid()}.{time.time_ns()}.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def install_path(explicit):
    configured = explicit or os.environ.get("RSOFT_ROOT")
    if configured:
        return Path(configured).resolve(strict=True)
    ps = (
        "$p=Join-Path $env:PUBLIC 'Desktop'; "
        "$l=Get-ChildItem -LiteralPath $p -Filter 'RSoft CAD-Layout*.lnk' | "
        "Sort-Object Name -Descending | Select-Object -First 1; "
        "if($l){(New-Object -ComObject WScript.Shell).CreateShortcut($l.FullName).TargetPath}"
    )
    result = subprocess.check_output(["powershell", "-NoProfile", "-Command", ps], text=True).strip()
    if not result:
        raise FileNotFoundError("RSoft shortcut was not found. Supply --rsoft-root.")
    return Path(result).resolve(strict=True).parent.parent


def run(install, group, name, solver, design, expected, retries, opts=None, timeout=600,
        inputs=None, mpi=1, estimated_bytes=350 * budget.MIB):
    with budget.dispatch_slot(ROOT, solver):
        return _run(install, group, name, solver, design, expected, retries, opts, timeout,
                    inputs, mpi, estimated_bytes)


def _run(install, group, name, solver, design, expected, retries, opts, timeout, inputs, mpi, estimated_bytes):
    if (ROOT / "PAUSED").is_file():
        raise SystemExit("Phase 3 is paused. Remove PAUSED only after explicit authorization.")
    home = ROOT / group / name
    home.mkdir(parents=True, exist_ok=True)
    exe = install / "bin" / (solver + ".exe")
    launcher = install / "bin" / "fwmpirun.exe" if mpi>1 else exe
    if not (exe.is_file() and launcher.is_file()):
        write_json(home/"unavailable.json", {"solver": solver, "expected_executable": str(exe),
                                            "status": "executable missing"})
        print(f"UNAVAILABLE {name} {exe}", flush=True)
        return None
    parameters = {"solver_sha256": digest(exe), "input_sha256": hashlib.sha256(design).hexdigest(),
                  "auxiliary_sha256": {n: hashlib.sha256(b).hexdigest() for n, b in (inputs or {}).items()},
                  "options": opts or {}, "expected": expected}
    if mpi>1:
        parameters.update(mpi=mpi,launcher_sha256=digest(launcher))
    key = hashlib.sha256(json.dumps(parameters, sort_keys=True).encode()).hexdigest()[:16]
    case = home / key
    case.mkdir(exist_ok=True)
    success = case / "success.json"
    if success.exists():
        cached = json.loads(success.read_text(encoding="utf-8"))
        previous = case / cached["attempt"]
        if all((previous / n).is_file() and digest(previous / n) == h
               for n, h in cached["output_sha256"].items()):
            print(f"CACHED {name} {previous}", flush=True)
            return previous
    for _ in range(retries + 1):
        if (ROOT / "PAUSED").is_file():
            raise SystemExit("Phase 3 paused before solver launch.")
        try:
            headroom = budget.await_headroom(ROOT, estimated_bytes, solver)
        except TimeoutError as exc:
            write_json(case / "deferred.json", {"reason": str(exc), "estimated_bytes": estimated_bytes})
            print(f"DEFERRED {name} {exc}", flush=True)
            return None
        budget.check_pause(ROOT)
        attempt = case / f"attempt-{time.time_ns()}"
        attempt.mkdir()
        (attempt / "design.ind").write_bytes(design)
        for filename, contents in (inputs or {}).items():
            (attempt / filename).write_bytes(contents)
        flags=["-np",str(mpi),"-hosts","localhost"] if mpi>1 else []
        cmd=[str(launcher),*flags,"-hide","design.ind","prefix=out","wait=0"]
        cmd.extend(f"{k}={v}" for k, v in (opts or {}).items())
        meta = {"command": cmd, "cwd": str(attempt), "parameters": parameters,
                "timeout_s": timeout, "rsoft_install": str(install), "dispatch_headroom": headroom,
                "estimated_job_bytes": estimated_bytes}
        write_json(attempt / "execution.json", meta)
        start = time.monotonic()
        peak = 0
        ranks_peak = 0
        next_sample = start
        threads = int((opts or {}).get("num_threads", 1))
        pressure_start = None
        samples = []
        with (attempt / "stdout.log").open("wb") as stdout, (attempt / "stderr.log").open("wb") as stderr:
            env = os.environ.copy()
            env["PATH"] = str(exe.parent) + os.pathsep + env.get("PATH", "")
            with budget.launch(cmd, mpi=mpi, threads=threads, cwd=attempt, env=env,
                               stdout=stdout, stderr=stderr) as (process, job, cpus):
                meta.update(logical_cpu_affinity=cpus, priority="below_normal",
                            mpi_ranks=mpi, threads_per_rank=threads)
                write_json(attempt / "execution.json", meta)
                psutil.cpu_percent()
                try:
                    handle = psutil.Process(process.pid)
                except psutil.NoSuchProcess:
                    handle = None
                while process.poll() is None:
                    if handle is not None:
                        try:
                            memory = handle.memory_info()
                            peak = max(peak, getattr(memory, "peak_wset", memory.rss))
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                    if mpi > 1 and time.monotonic() >= next_sample:
                        next_sample = time.monotonic() + 2
                        rank_memory = 0
                        attempt_path = os.path.normcase(str(attempt))
                        for rank in psutil.process_iter(["name"]):
                            if rank.info.get("name", "").casefold() != "fullwave.exe":
                                continue
                            try:
                                if os.path.normcase(rank.cwd()) == attempt_path:
                                    rank_memory += rank.memory_info().rss
                            except (psutil.NoSuchProcess, psutil.AccessDenied):
                                pass
                        ranks_peak = max(ranks_peak, rank_memory)

                    now = time.monotonic()
                    if not samples or now - samples[-1]["elapsed_s"] - start >= 5:
                        sample = budget.sample(job)
                        sample["elapsed_s"] = round(now - start, 3)
                        samples.append(sample)
                        if sample["available_bytes"] < psutil.virtual_memory().total * .15:
                            pressure_start = pressure_start or now
                        else:
                            pressure_start = None
                        if len(samples) == 1 or len(samples) % 6 == 0:
                            write_json(attempt / "resource_trace.json", samples)
                    if (ROOT / "PAUSED").exists() or (pressure_start and now - pressure_start >= 20):
                        meta.update(status="INTERRUPTED", cancelled=True,
                                    cancellation_reason="PAUSED sentinel" if (ROOT / "PAUSED").exists()
                                    else "host available memory below 15% for 20 seconds")
                        process.kill()
                    if time.monotonic() - start > timeout:
                        if mpi>1 and handle is not None:
                            try:
                                for child in handle.children(recursive=True):
                                    try:
                                        child.kill()
                                    except psutil.NoSuchProcess:
                                        pass
                            except psutil.NoSuchProcess:
                                pass
                        process.kill()
                        meta["timed_out"] = True
                    time.sleep(0.1)
                meta["return_code"] = process.returncode
                meta["final_job_sample"] = budget.sample(job)
        write_json(attempt / "resource_trace.json", samples)
        meta["time_s"] = round(time.monotonic() - start, 3)
        meta["peak_working_set_bytes"] = peak or None
        meta["sampled_mpi_rank_aggregate_rss_bytes"] = ranks_peak or None
        meta["missing_outputs"] = [n for n in expected if not (attempt / n).is_file()
                                   or not (attempt / n).stat().st_size]
        native_log = attempt / "log.txt"
        issues = [line.strip() for line in native_log.read_text(errors="replace").splitlines()
                  if "error:" in line.casefold() or "fatal" in line.casefold()
                  or "license checkout failed" in line.casefold()] if native_log.exists() else []
        meta["solver_errors"] = issues
        # 2020.03 FemSIM on this host reproducibly raises ACCESS_VIOLATION
        # after the official example has written its eigenpairs.
        fem_finished = (solver == "femsim" and meta["return_code"] == 0xC0000005
                        and native_log.is_file() and "fem sim  =" in native_log.read_text()
                        and (attempt / "out.dataindex").is_file())
        meta["post_solve_exit_exception"] = fem_finished
        meta["success"] = ((meta["return_code"] == 0 or fem_finished) and not meta["missing_outputs"]
                           and not issues and not meta.get("timed_out") and not meta.get("cancelled"))
        write_json(attempt / "execution.json", meta)
        if meta.get("cancelled"):
            write_json(attempt / "INTERRUPTED.json", {"status": "INTERRUPTED",
                       "cancellation_reason": meta["cancellation_reason"]})
            return None
        state = "POST-SOLVE EXCEPTION" if fem_finished and meta["success"] else (
            "OK" if meta["success"] else "FAILED")
        print(f"{state} {name} {meta['time_s']} s {attempt}", flush=True)
        if meta["success"]:
            write_json(success, {"attempt": attempt.name,
                                 "output_sha256": {p.name: digest(p) for p in attempt.iterdir()
                                                   if p.name.startswith("out")}})
            return attempt
    return None


def render(symbols, blocks):
    return ("\n".join(f"{k} = {v}" for k, v in symbols.items()) +
            "\n\n" + "\n\n".join(blocks) + "\n").encode("ascii")


def segment(number, x0, z0, x1, z1, extra=""):
    return (f"segment {number}\n\tbegin.x = {x0:.12f}\n\tbegin.y = 0\n\tbegin.z = {z0:.12f}\n"
            f"\tend.x = {x1:.12f}\n\tend.y = 0\n\tend.z = {z1:.12f}\n{extra}end segment")


def base(tool, grid, xmin, xmax, ypad):
    return dict(sim_tool=tool, dimension=3, eim=0, structure="STRUCT_CHANNEL",
                profile_type="PROF_STEPINDEX", free_space_wavelength=WAVELENGTH,
                background_index=NCLAD, delta=DELTA, width=CORE, height=CORE,
                grid_size=grid, grid_size_y=grid, boundary_min=xmin, boundary_max=xmax,
                boundary_min_y=-ypad, boundary_max_y=ypad, alpha=0, background_alpha=0)


def fem_design(grid, pad, radius=0, leaky=False, spacing=0, seed=1.50375, pml=8):
    xmax = pad + spacing / 2
    settings = base("ST_FEMSIM", grid, -xmax, xmax, pad)
    settings.update(vector=2, bc_type="BC_DIRICHLET", fem_nev=8, fem_nev_output=8)
    if leaky:
        settings.update(fem_leaky=1, pml_width_x=pml, pml_width_y=pml,
                        fem_neff=seed, fem_neff_seeding=1)
    if radius:
        settings.update(simulated_bend=1, simulated_bend_radius=radius)
    guides = [segment(1, -spacing / 2, 0, -spacing / 2, 100)]
    if spacing:
        guides.append(segment(2, spacing / 2, 0, spacing / 2, 100))
    return render(settings, guides)


def arc(radius, a0, a1):
    return ("\tposition_taper = TAPER_ARC\n\tarc_type = ARC_FREE\n"
            f"\tarc_radius = {radius}\n\tarc_iangle = {a0:.12f}\n\tarc_fangle = {a1:.12f}\n")


def bpm_design(grid, step, pad, length=None, rise=0, attenuated=False, project=False):
    lead = 100
    if rise:
        theta = math.acos(1 - rise / (2 * RADIUS))
        angle = math.degrees(theta)
        span = RADIUS * math.sin(theta)
        length = 2 * (lead + span)
        spans = [(0, 0, 0, lead, ""), (0, lead, rise/2, lead+span, arc(RADIUS, 0, angle)),
                 (rise/2, lead+span, rise, lead+2*span, arc(RADIUS, angle, 0)),
                 (rise, lead+2*span, rise, length, "")]
    else:
        spans = [(0, 0, 0, length, "")]
    settings = base("ST_BEAMPROP", grid, -pad, rise + pad, pad)
    settings.update(vector=0, step_size=step, bc_type="BC_STBC", scheme="SCHEME_CN",
                    field_output_format="OUTPUT_AMP_PHASE_3D", monitor_output=1,
                    pade_order=1, pade_order_denominator=0,
                    slice_display_mode="DISPLAY_CONTOURMAPXZ", slice_step_size=20,
                    slice_output_format="OUTPUT_AMPLITUDE", slice_output_both=1)
    if attenuated:
        settings.update(alpha=IMAG_INDEX, background_alpha=IMAG_INDEX)
    blocks = [segment(i, *span) for i, span in enumerate(spans, 1)]
    launch = ("LAUNCH_FILE\n\tlaunch_file = basis0.dat" if project else "LAUNCH_WGMODE")
    blocks += ["pathway 1\n" + "\n".join(f"\t{i}" for i in range(1, len(spans)+1)) + "\nend pathway",
               f"launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = {launch}\nend launch_field"]
    monitors = [("WGMODE_POWER", 1, 0), ("TOTAL_POWER", 0, 0), ("WGMODE_PHASE", 1, 0),
                ("WGMODE_POWER", 1, 1), ("WGMODE_POWER", 1, 2),
                ("WGMODE_PHASE", 1, 1), ("WGMODE_PHASE", 1, 2)]
    for i, (kind, path, mode) in enumerate(monitors, 1):
        modal_file = ""
        if project and path == 1:
            modal_file = f"\tmonitor_file = basis{mode}.dat\n"
            kind = kind.replace("WGMODE", "FILE")
        blocks.append(f"monitor {i}\n\tpathway = {path}\n\tmonitor_type = MONITOR_{kind}\n"
                      f"{modal_file}\tmonitor_mode = {mode}\n\tmonitor_tilt = {int(path > 0)}\nend monitor")
    return render(settings, blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("official", "modes", "prop", "sbend", "bend", "coupling"))
    parser.add_argument("--rsoft-root")
    parser.add_argument("--retries", type=int, default=1)
    parser.add_argument("--grid", type=float, default=0.5)
    parser.add_argument("--step", type=float, default=2)
    parser.add_argument("--pad", type=float, default=20)
    parser.add_argument("--heights", nargs="+", type=int, default=HEIGHTS)
    parser.add_argument("--lengths", nargs="+", type=int, default=(1000,))
    parser.add_argument("--project", action="store_true")
    parser.add_argument("--with-attenuation", action="store_true")
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--monitor-step", type=float)
    parser.add_argument("--threads", type=int)
    args = parser.parse_args()
    install = install_path(args.rsoft_root)
    jobs = []
    inputs = None
    if args.project:
        from summarize import basis_inputs, native_files

        mode_run = dict(native_files("01_mode_analysis"))["g0.25_p24"]
        inputs = basis_inputs(mode_run)
    if args.stage == "official":
        for solver, (source, outputs) in OFFICIAL.items():
            jobs.append(("00_environment", "official_" + solver, solver,
                         (install / "examples" / source).read_bytes(), outputs))
    elif args.stage == "modes":
        for grid, pad in ((0.5, 18), (0.35, 18), (0.25, 18), (0.25, 24)):
            jobs.append(("01_mode_analysis", f"g{grid}_p{pad}", "femsim",
                         fem_design(grid, pad), ("out.nef", "out_sz.m00")))
    elif args.stage in ("bend", "coupling"):
        if args.stage == "bend":
            for radius in (5, 10, 15, 20, 25, 30, 40, 50):
                jobs.append(("03_bending_loss", f"r{radius}_g{args.grid}_p{args.pad}", "femsim",
                             fem_design(args.grid, args.pad, radius=radius*1000, leaky=True),
                             ("out.nef", "out_sz.m00")))
        else:
            for spacing in (10, 12, 15, 20, 25, 30, 40, 50, 75, 100):
                jobs.append(("07_interlayer_coupling", f"d{spacing}_g{args.grid}_p{args.pad}", "femsim",
                             fem_design(args.grid, args.pad, spacing=spacing),
                             ("out.nef", "out_sz.m00")))
    else:
        geometries = ([(h, None) for h in args.heights] if args.stage == "sbend"
                      else [(0, length) for length in args.lengths])
        for rise, length in geometries:
            theta = math.acos(1 - rise / (2 * RADIUS))
            physical = 200 + 2 * RADIUS * theta if rise else length
            group = "05_s_bend_loss" if rise else "02_propagation_loss"
            geometry = f"g{args.grid}_z{args.step}_p{args.pad}"
            if args.project:
                geometry += "_projection"
            if args.monitor_step:
                geometry += f"_m{args.monitor_step:g}"
            if args.threads:
                geometry += f"_t{args.threads}"
            if not rise and length != 1000:
                geometry += f"_l{length}"
            cases = ((rise, False), (0, False)) if rise else ((0, True), (0, False))
            if rise and args.with_attenuation:
                cases += ((rise, True),)
            for displacement, lossy in cases:
                label = f"h{rise}_{'arc' if displacement else 'straight'}_a{int(lossy)}_{geometry}"
                jobs.append((group, label, "bsimw32", bpm_design(
                    args.grid, args.step, args.pad, length=physical, rise=displacement,
                    attenuated=lossy, project=args.project), ("out.mon", "out.fld")))
    options = {}
    if args.monitor_step:
        options["monitor_step_size"] = args.monitor_step
    if args.threads:
        options["num_threads"] = args.threads
    succeeded = [run(install, *job, retries=args.retries, timeout=args.timeout, inputs=inputs,
                     opts=options)
                 for job in jobs]
    if not all(succeeded):
        raise SystemExit(1)


if __name__ == "__main__":
    main()



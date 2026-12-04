"""Inspect the archived P4 40-degree candidate after the native queue has closed."""
import argparse
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import psutil

from p4_alignment import deembed, match_ports, p3_reading
from p4_evidence import HERE, ROOT, STUDY, blob, require, sha
from p4_prepare import P1_LOCK
from reduce_crossings import native_tmn

sys.path.insert(0, str(ROOT / STUDY / "04_mesh_convergence"))
from p0_cpu_light_probe import commit_headroom_bytes

CASE = "a40_g0.24"
ROLES = ("control", "pair")
P1 = ROOT.parent / "rsoft-crossing-p1" / STUDY / "03_fullwave_angle_sweep"
P1_GENERATED = P1 / "_p1_generated"
COORD = P1_GENERATED / "coordinator"
NATIVE = HERE / "_p4_generated" / "native"
ENVELOPE = HERE / "p4_candidate_envelope.json"
RELEASE = COORD / "p4_release.json"
INSTALL = Path(r"C:\Synopsys\PhotonicSolutions\2020.03\RSoft")
NATIVE_NAMES = {"fullwave.exe", "fwmpirun.exe", "bsimw32.exe", "femsim.exe", "bandsolve.exe",
                "mpiexec.exe", "hydra_service.exe"}
ARCHIVED_PLAN = "a4ce7897e00c131f89647658a4ec8a0934ed9784"
PRIMARY = {"P2": 11, "P3": 13, "P4": 15, "reflection": 17,
           "P1": 19, "P1_reference": 61, "P1_oblique_reference": 63}


def read(path):
    return json.loads(path.read_bytes())


def file_sha(path):
    return sha(path.read_bytes())


def source_sha(path):
    return sha(path.read_bytes().replace(b"\r\n", b"\n"))


def job_id(role):
    return f"fw_long_{CASE}_{role}"


def bundle(role, install):
    data = json.loads(blob(ARCHIVED_PLAN, ENVELOPE.relative_to(ROOT).as_posix()))
    job = next(j for j in data["jobs"] if j["job_id"] == job_id(role))
    fp = data["fingerprints"][job["reference_fingerprint_id"]]
    parameters = dict(P1_LOCK["input_fingerprint"], input_sha256=job["input_sha256"])
    require(all(fp[k] == v for k, v in P1_LOCK["input_fingerprint"].items()), "worker fingerprint drift")
    work = dict(fp, deck_sha256=job["input_sha256"])
    require(sha(json.dumps(work, sort_keys=True, separators=(",", ":")).encode()) == job["stable_work_key"],
            "P4 stable work key mismatch")
    prepared = HERE / "prepared" / "dispatch" / job["job_id"]
    require(read(prepared / "candidate.json") == dict(job=job, fingerprint=fp), "prepared metadata drift")
    deck = (prepared / "design.ind").read_bytes()
    require(sha(deck) == job["input_sha256"], "prepared design hash mismatch")
    fields = {name: (prepared / name).read_bytes() for name in parameters["auxiliary_sha256"]}
    require({k: sha(v) for k,v in fields.items()} == parameters["auxiliary_sha256"], "mode file hash mismatch")
    for executable, key in (("fullwave.exe","solver_sha256"), ("fwmpirun.exe","launcher_sha256")):
        require(file_sha(install / "bin" / executable) == parameters[key], f"{executable} differs from lock")
    # Match run_rsoft._run's actual cache identity (distinct from the queue work key).
    key = sha(json.dumps(parameters, sort_keys=True).encode())[:16]
    attempt_base = NATIVE / "runs" / job["job_id"] / key
    require(attempt_base.resolve().is_relative_to(HERE), "native output escapes P4")
    return dict(job=job, parameters=parameters, deck=deck, fields=fields, cache_key=key, base=attempt_base)


def preflight(work):
    estimate = work["job"]["resource_estimate"]["estimated_job_bytes"]
    profile = P1_LOCK["dispatch_profile"]
    cpu = psutil.cpu_percent(interval=2)
    memory = psutil.virtual_memory()
    commit = commit_headroom_bytes()
    disk = psutil.disk_usage(str(HERE)).free
    visible = psutil.Process().cpu_affinity()
    affinity = visible[-max(len(visible)//2, 1):]
    names = sorted({(p.info["name"] or "").casefold()
                    for p in psutil.process_iter(["name"])} & NATIVE_NAMES)
    fraction = .21 if estimate >= 800 * 2**20 else .25
    floor = math.ceil(memory.total * fraction + estimate)
    checks = dict(
        verified_efficiency_core_range=affinity == profile["logical_cpu_affinity"],
        no_other_native_solver=not names,
        physical_capacity=memory.percent <= 75 and memory.available >= floor,
        system_commit_capacity=commit is not None and commit >= estimate,
        disk_capacity=disk >= profile["disk_free_min_bytes"],
        cpu_capacity=cpu < 85,
        native_roots_not_paused=not any((root / "PAUSED").exists() for root in (NATIVE, P1_GENERATED / "native")),
    )
    return dict(eligible=all(checks.values()), checks=checks, cpu_percent=cpu, logical_cpu_affinity=affinity,
                active_native_names=names, available_phys_bytes=memory.available, physical_floor_bytes=floor,
                estimated_job_bytes=estimate, commit_headroom_bytes=commit, disk_free_bytes=disk)


def trace_header_and_windows(path, deck):
    text = deck.decode("ascii")
    monitors = {int(key): dict(re.findall(r"(?m)^\t([\w.]+) = ([^\n]+)$", body))
                for key, body in re.findall(r"(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor", text)}
    with (path / "out.tmn").open(encoding="ascii") as src:
        header = [list(map(int, src.readline().split(":", 1)[1].split())) for _ in range(3)]
        matrix = np.loadtxt(src, ndmin=2)
    require(len(monitors) == 64 and all(len(row) == 64 for row in header)
            and header[0] == list(range(1, 65)) and header[2] == sorted(monitors)
            and all(int(monitors[idx]["monitoroutputmask"]) == mask for idx,mask in zip(header[2], header[1])),
            "native CIndex or monitor mask layout changed")
    times = matrix[:,0]
    require(matrix.shape[1] == 65 and np.all(np.isfinite(matrix)) and np.all(np.diff(times) > 0)
            and times[0] >= 0 and min(np.count_nonzero((times >= lo*times[-1]) & (times < hi*times[-1]))
                                      for lo,hi in ((.65,.82),(.82,1.001))) >= 2, "invalid native tail windows")
    stop = float(re.search(r"(?m)^fdtd_stop_time = ([\d.]+)$", text)[1])
    require(abs(times[-1]-stop) <= .6, "native trace unfinished or wrong stop time")
    planes = {}
    for name, i in PRIMARY.items():
        data = monitors[header[2][i-1]]
        phi = math.radians(float(data["phi"]))
        planes[name] = dict(point_xyz_um=[float(data[f"begin.{key}"]) for key in ("x","y","z")],
                          normal_xyz=[math.sin(phi),0,math.cos(phi)])
        require(float(data["begin.width"]) == float(data["begin.height"]) == 16,
                f"{name}: unexpected nominal aperture")
    return dict(plan=planes, times=times, windowed=native_tmn(path))


def read_quantity(trace, ordinal, mask=1024):
    signal = trace["windowed"][ordinal,mask]
    return [signal[2], signal[0]]


def observed_ports(trace):
    powers = {name: read_quantity(trace, i) for name,i in PRIMARY.items()}
    flux = {name: read_quantity(trace, i+1, 128) for name,i in PRIMARY.items()}
    require(min(powers["P1_reference"]) >= .01 and min(powers["P1"]) >= .01,
            "native incident TM overlap is below the existing 0.01 floor")
    require(min(flux["P1_reference"]) > 0 and min(flux["P2"]) > 0,
            "native incident or through flux sign failed")
    return dict(power_by_window=powers, signed_flux_by_window=flux,
                input_oblique_over_straight=[u/v for u,v in zip(powers["P1_oblique_reference"],
                                                              powers["P1_reference"])])


def checked_authoritative_ports(trace, witness, work, monitor_sha):
    if not witness.is_file():
        return None
    data = read(witness)
    require(data["job_id"] == work["job"]["job_id"] and data["trace_sha256"] == monitor_sha,
            "port evidence belongs to another attempt")
    for name in ("realized_sample_grid_verified", "aperture_and_other_core_clearance_verified",
                 "tm_launch_polarization_verified", "oblique_input_leakage_accepted",
                 "native_flux_sign_verified", "tail_stability_verified"):
        require(data["verified"][name] is True, f"port evidence failed {name}")
    proof = data["source_files_sha256"]
    require(bool(proof), "no underlying port evidence files")
    for name,digest in proof.items():
        file = (witness.parent / name).resolve()
        require(file.is_relative_to(NATIVE.resolve()) and file.is_file() and file_sha(file) == digest,
                "port evidence file or hash differs")
    match_ports(trace["plan"], data["realized_ports"], data["coordinate_tolerance_um"],
                data["normal_tolerance_deg"])
    return {key: data[key] for key in ("realized_ports", "coordinate_tolerance_um", "normal_tolerance_deg")}


def inspect_attempt(work, witness):
    marker = work["base"] / "success.json"
    if not marker.is_file():
        return None, None
    claim = read(marker)
    require(re.fullmatch(r"attempt-\d+", claim["attempt"]) is not None, "invalid success marker attempt")
    path = (work["base"] / claim["attempt"]).resolve()
    require(path.parent == work["base"].resolve(), "cached attempt escapes its fingerprint root")
    native_hashes = claim["output_sha256"]
    require("out.tmn" in native_hashes and "out.ptm" in native_hashes and "out.txt" in native_hashes,
            "completion marker lacks required original monitor evidence")
    for name,digest in native_hashes.items():
        require(Path(name).name == name and file_sha(path / name) == digest, "native output hash changed")
    meta = read(path / "execution.json")
    require(meta["parameters"] == work["parameters"] and meta["success"] is True
            and meta["return_code"] == 0 and not meta.get("cancelled") and not meta.get("timed_out")
            and not meta.get("solver_errors") and meta["mpi_ranks"] == 4 and meta["threads_per_rank"] == 1
            and meta["logical_cpu_affinity"] == P1_LOCK["dispatch_profile"]["logical_cpu_affinity"],
            "native attempt parameters or completion do not qualify")
    require(file_sha(path / "design.ind") == work["parameters"]["input_sha256"], "executed input drift")
    for name,digest in work["parameters"]["auxiliary_sha256"].items():
        require(file_sha(path / name) == digest, f"executed reference changed: {name}")
    log = (path / "log.txt").read_text(errors="replace")
    cdt = re.search(r"FDTD Auto Time Step = ([\d.]+)", log)
    grid = re.search(r"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)", log)
    require(cdt and grid and "Actual Computation Time" in log, "native completion grid or timer missing")
    trace = trace_header_and_windows(path, work["deck"])
    ports = observed_ports(trace)
    registration = checked_authoritative_ports(trace, witness, work, native_hashes["out.tmn"])
    verified = registration is not None
    return dict(status="role_quality_pass" if verified else "native_complete_needs_port_evidence",
        native_completed=True, port_geometry_verified=verified, registered_native_ports=registration,
        actual_cdt_um=float(cdt[1]),
        actual_grid_nx_ny_nz_nt=[int(v) for v in grid.groups()], final_ct_um=float(trace["times"][-1]),
        native_attempt=path.relative_to(NATIVE).as_posix(), native_output_sha256=native_hashes,
        log_sha256=file_sha(path / "log.txt"), execution_sha256=file_sha(path / "execution.json"),
        observables=ports), trace


def pair_summary(control, pair, ctrace, ptrace):
    require(control["status"] == pair["status"] == "role_quality_pass", "pair lacks native port acceptance")
    require(control["actual_grid_nx_ny_nz_nt"] == pair["actual_grid_nx_ny_nz_nt"]
            and control["actual_cdt_um"] == pair["actual_cdt_um"]
            and np.array_equal(ctrace["times"],ptrace["times"]), "control and crossing time or grid differs")
    registrations = [item["registered_native_ports"] for item in (control,pair)]
    match_ports(registrations[0]["realized_ports"],registrations[1]["realized_ports"],
                min(item["coordinate_tolerance_um"] for item in registrations),
                min(item["normal_tolerance_deg"] for item in registrations))
    metrics = [role["observables"]["power_by_window"] for role in (control,pair)]
    c,p = metrics
    ils = [deembed(pi, po, ci, co) for pi,po,ci,co in
           zip(p["P1_reference"],p["P2"],c["P1_reference"],c["P2"])]
    sides = {name: p3_reading([x/y for x,y in zip(p[name],p["P1_reference"])],
                             [x/y for x,y in zip(c[name],c["P1_reference"])],
                             available=True, valid_incident=True) for name in ("P3","P4")}
    return dict(status="paired_fundamental_at_registered_ports", fundamental_relative_il_db=ils[-1],
                late_window_drift_db=abs(ils[1]-ils[0]), directional_xt=sides,
                common_three_mode_power=None, common_mode_status="calibrated_complex_E_H_required")


def witness_for(role):
    return NATIVE / "quality" / f"{job_id(role)}.json"


def pending_attempts(work):
    return [p.name for p in sorted(work["base"].glob("attempt-*")) if p.is_dir()]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--role", choices=ROLES, default="control")
    ap.add_argument("--install", type=Path, default=INSTALL)
    flags = ap.add_mutually_exclusive_group()
    flags.add_argument("--inspect", action="store_true", help="read one role's original attempt")
    flags.add_argument("--reduce-pair", action="store_true", help="read and reduce two accepted roles")
    flags.add_argument("--coordinator-release", action="store_true",
                       help="historical flag; rejected after P4 closeout")
    args = ap.parse_args()
    if args.coordinator_release:
        ap.error("P4 closeout: all native dispatch is disabled")
    work = bundle(args.role, args.install)
    if args.reduce_pair:
        results = [inspect_attempt(bundle(role,args.install), witness_for(role)) for role in ROLES]
        require(all(item[0] for item in results), "pair is incomplete")
        output = pair_summary(results[0][0],results[1][0],results[0][1],results[1][1])
    elif args.inspect:
        report, _ = inspect_attempt(work, witness_for(args.role))
        output = report or dict(status="no_verified_completion", attempts=pending_attempts(work))
    else:
        control, _ = (inspect_attempt(bundle("control",args.install), witness_for("control"))
                      if args.role == "pair" else (None,None))
        ready_dependency = args.role == "control" or (control is not None and control["status"] == "role_quality_pass")
        output = dict(dry_run=True, case_id=CASE, job_id=work["job"]["job_id"], native_launches=0,
                      case_dependencies_met=False, archived_role_dependency_met=ready_dependency,
                      dispatch_closed=True, historical_release_file=str(RELEASE),
                      coordinator_lock_required=True, worker_sha256_normalized_lf=source_sha(Path(__file__)),
                      envelope_sha256_normalized_lf=source_sha(ENVELOPE),
                      input_sha256=work["job"]["input_sha256"], stable_work_key=work["job"]["stable_work_key"],
                      expected_runner_cache_key=work["cache_key"], native_output_root=str(work["base"]),
                      existing_attempts=pending_attempts(work), admission=preflight(work))
    print(json.dumps(output, indent=2))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, KeyError, ValueError) as error:
        sys.exit(f"P4 role error: {error}")

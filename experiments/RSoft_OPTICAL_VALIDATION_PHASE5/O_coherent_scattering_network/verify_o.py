"""Independent Phase O integrity and analytic reflected-cascade checks."""
import argparse
from pathlib import Path
import math
import os

import numpy as np

import run_o as q
import coherent_o as o


def reflected_cascade(left, right, p):
    """Connect right port of left block to left port of right block."""
    rl, utl, ltr, lrr = left.ravel()
    rll, rtl, rtr, rr = right.ravel()
    denominator = 1 - lrr*rll*p**2
    if abs(denominator) < 1e-12:
        raise ValueError("Singular internal scattering connection")
    return np.array([[rl + utl*rll*p**2*ltr/denominator, utl*p*rtl/denominator],
                     [rtr*p*ltr/denominator, rr + rtr*lrr*p**2*rtl/denominator]])


def fixture():
    # Explicit synthetic, closed two-port fixtures with independently specified amplitudes.
    lp, rp = .36,.25
    left = np.array([[1j*math.sqrt(lp),math.sqrt(1-lp)],
                     [math.sqrt(1-lp),1j*math.sqrt(lp)]])
    right = np.array([[1j*math.sqrt(rp),math.sqrt(1-rp)],
                      [math.sqrt(1-rp),1j*math.sqrt(rp)]])
    p = np.exp(.42j)
    result = reflected_cascade(left,right,p)
    transfer = left[1,0]*right[1,0]*p
    roundtrip = left[1,1]*right[0,0]*p**2
    series = transfer*sum(roundtrip**n for n in range(45))
    attenuated = reflected_cascade(left,right,.8*p)
    external = np.diag(np.exp(1j*np.array([.13,.61])))
    shifted = external @ result @ external
    sections = np.exp(1j*np.array([.11,.07]))
    left_shifted = np.diag([1,sections[0]]) @ left @ np.diag([1,sections[0]])
    right_shifted = np.diag([sections[1],1]) @ right @ np.diag([sections[1],1])
    internal = reflected_cascade(left_shifted,right_shifted,p/np.prod(sections))
    gain = np.linalg.norm(attenuated,2)
    c = np.array([.001+.002j,-.001+.003j])
    d = -.002+.001j
    h = np.array([c.sum(),d])
    conditions = {
        "geometric_series": abs(series-result[1,0])<1e-13,
        "two_port_reciprocal": o.maxabs(result-result.T)<1e-13,
        "two_port_lossless": o.maxabs(result.conj().T@result-np.eye(2))<1e-13,
        "attenuated_two_port_contractive": gain<1,
        "external_reference_preserves_reciprocity_and_losslessness": o.maxabs(shifted-shifted.T)<1e-13 and
          o.maxabs(shifted.conj().T@shifted-np.eye(2))<1e-13,
        "internal_reference_recovers_reflection_and_transmission": o.maxabs(internal-result)<1e-13,
        "xt_independent_sources_retain_same_source_paths": abs(o.source_power(h,np.eye(2))-30e-6)<1e-13,
        "xt_independent_paths_randomized": abs(o.source_power(np.r_[c,d],np.eye(3))-20e-6)<1e-13,
    }
    try:
        reflected_cascade(np.diag([1,1]),np.diag([1,1]),1)
    except ValueError:
        conditions["singular_loop_rejected"] = True
    else:
        conditions["singular_loop_rejected"] = False
    return dict(tests={k:bool(v) for k,v in conditions.items()},
                complete_two_port_scattering_fixture=o.encode(result),
                max_lossless_residual=o.maxabs(result.conj().T@result-np.eye(2)),
                internal_plane_round_trip_residual=o.maxabs(internal-result),
                attenuated_sigma_max=float(gain),
                xt_independent_sources_linear=o.source_power(h,np.eye(2)),
                xt_independent_paths_linear=o.source_power(np.r_[c,d],np.eye(3)),
                evidence="Analytical synthetic fixture only. The admitted physical S matrix remains null.")


def vector_mirror():
    base, _ = o.fem_sources("grid")
    _, flux = o.fem.bind("main")
    field = {}
    for port in ("P15","M15"):
        folder, indices = base[port]
        field[port] = o.fem.make_basis(folder,list(indices),False,"main")["e"]
    reflected = field["P15"][:,:,::-1,:] * o.fem.MIRROR_X[:,None,None,None]
    overlap = flux(field["M15"],reflected)
    residual = o.maxabs(overlap-np.diag([-1,1]))
    return dict(passed=residual<1e-6,max_abs_residual=residual,overlap=o.encode(overlap),
                scope="Native +/-15 mm FemSIM fundamental fields, x mirror, polar E and axial H.")


def verify(report, remote):
    state = o.read(q.STATE)
    global_state = o.read(q.PHASE/"checkpoint.json")
    manifest = o.read(q.ROOT/"source_manifest.json")
    report_path = q.ROOT/"COHERENT_SCATTERING_NETWORK_REPORT.md"
    N = o.read(o.N/"O_HANDOFF.json")
    checks = {
        "O_scoped_status":state["status"]==q.STATUS and state["executor_pid"] is None,
        "report_present":report_path.is_file() and report_path.stat().st_size>1000,
        "global_O_matches_local_O":global_state["task_O"]==state,
        "N_handoff_hash_unchanged":o.sha(o.N/"O_HANDOFF.json")==global_state["task_N"]["output_sha256"]["O_HANDOFF.json"],
        "N_partial_coverage_boundary":N["evidence_coverage"]["exact_board_power_coefficients"]==0,
        "all_output_hashes_match":all(o.sha(q.ROOT/n)==h for n,h in state["output_sha256"].items()),
        "all_source_hashes_match":all(o.sha(Path(os.path.normpath(q.ROOT/n)))==h for n,h in manifest["source_sha256"].items()),
        "all_queue_code_hashes_match":all(o.sha(q.ROOT/n)==h for n,h in manifest["code_sha256"].items()),
        "P_and_Q_unstarted":not state["P_started"] and not state["Q_started"] and "task_P" not in global_state and "task_Q" not in global_state,
        "no_active_native_solver":not q.native_processes(),
        "no_new_v2_rows":o.read(q.ROOT/"O_verification.json")["new_v2_admitted_rows"]==0,
        "report_after_all_reduction_checks":all(o.read(q.ROOT/"O_verification.json")["gates"].values()),
    }
    mirror = vector_mirror()
    checks["D_native_coordinate_mirror"] = mirror["passed"]
    results = fixture()
    if not all((*checks.values(),*results["tests"].values())):
        raise SystemExit(f"Failed closeout: {checks}, {results['tests']}")
    result = dict(stage="O",utc=q.utc(),integrity_checks=checks,analytic_fixtures=results,D_native_coordinate_mirror=mirror,
                  remote_main=remote,local_head=manifest["source_git_head"],
                  upstream_files_verified=len(manifest["source_sha256"]),P_started=False,Q_started=False,
                  confirmed_native_processes=[])
    if report:
        q.safe_write(q.ROOT/"O_closeout.json",result)
        state["output_sha256"].update({n:o.sha(q.ROOT/n) for n in (report_path.name,"O_closeout.json","verify_o.py")})
        state["updated_utc"]=q.utc()
        q.safe_write(q.STATE,state)
        q.update_global(state)
    return result


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--publish",action="store_true")
    parser.add_argument("--remote-main")
    args=parser.parse_args()
    with q.queue_lock():
        result=verify(args.publish,args.remote_main)
    print(f"Integrity {sum(result['integrity_checks'].values())}/{len(result['integrity_checks'])}; "
          f"reflected and covariance fixtures {sum(result['analytic_fixtures']['tests'].values())}/"
          f"{len(result['analytic_fixtures']['tests'])}; {result['upstream_files_verified']} source hashes.")

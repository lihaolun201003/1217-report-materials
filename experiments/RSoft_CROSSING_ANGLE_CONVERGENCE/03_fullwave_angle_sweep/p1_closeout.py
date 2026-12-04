"""Export a frozen P1 closeout ledger and fitting intake without running solvers."""

import argparse
from collections import Counter
import csv
from decimal import Decimal
import json
import msvcrt
from pathlib import Path
import re
import subprocess

from p1_prep import HERE, audit_variant, decks_for, file_digest, matrix, optical_results
from p1_scope import CONTROL, HOST, P1_NATIVE, PINNED_COMPLETE, other_study, read, snapshot

BASE = HERE.parents[2]
FIELDS = HOST / "Desktop/Graduation Project/experiments/RSoft_OPTICAL_VALIDATION_PHASE3"
P0_NATIVE = HOST / "rsoft-crossing-p0-native"
LEGACY = BASE / "experiments/RSoft_FINAL/optical_database/crossing_loss_final.csv"
ROOT_LABELS = {
    "P1_runs": P1_NATIVE / "runs",
    "P1_cpu_benchmark": P1_NATIVE / "cpu_benchmark",
    "P0_runs": P0_NATIVE / "runs",
    "P0_cpu_benchmark": P0_NATIVE / "cpu_benchmark",
    "phase3_strict_history": FIELDS / "02_fullwave_convergence",
}
P1_HINTS = {"a59_g0.18", "a61_g0.18"}


def csv_read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def csv_write(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def lock_held(path):
    if not path.is_file():
        return False
    with path.open("r+b") as handle:
        try:
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            return True
        msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
    return False


def valid_observables(checkpoint, config, plans):
    observations, used = [], {}
    for case in checkpoint["cases"]:
        if case["status"] not in PINNED_COMPLETE:
            continue
        case_id = case["case_id"]
        _, artifacts = decks_for(plans[case_id], config["input_fingerprint"])
        roles, refs = {}, {}
        for role, item in case["variants"].items():
            source = item["source"]
            phase = "P0" if case["source"] == "P0_reuse" else "P1"
            root_key = "phase3_strict_history" if source == "strict_history" else (
                phase + "_cpu_benchmark" if source == "cpu_benchmark" else phase + "_runs")
            root = ROOT_LABELS[root_key]
            relative = item["evidence_path"]
            roles[role], timing = audit_variant(root, item, artifacts[role], config["input_fingerprint"])
            execution_sha = file_digest(root / relative / "execution.json")
            if execution_sha != item["execution_sha256"]:
                raise ValueError(f"Execution SHA-256 drift: {case_id} {role}")
            used[execution_sha] = (case_id, role)
            refs[role] = dict(source_role=source, evidence_root=root_key, evidence_path=relative,
                input_sha256=item["input_sha256"], execution_sha256=execution_sha,
                native_log_sha256=item["native_log_sha256"],
                native_tmn_sha256=item["output_sha256"]["out.tmn"],
                final_ct_um=timing["final_ct_um"], time_step_ct_um=timing["time_step_ct_um"])
        require_keys = {"pair", "control"}
        if set(roles) != require_keys or refs["pair"]["time_step_ct_um"] != refs["control"]["time_step_ct_um"]:
            raise ValueError(f"Missing or unequal matched roles: {case_id}")
        measurements = optical_results(roles["pair"], roles["control"])
        for item in measurements:
            observations.append(dict(
                case_id=case_id, angle_deg=case["angle_deg"], grid_um=case["grid_um"], series=case["series"],
                solver="FullWAVE", solver_version="2020.03",
                solver_sha256=config["input_fingerprint"]["solver_sha256"],
                wavelength_nm=1310, core_n=1.5065, cladding_n=1.5, normal_core_width_um=7, core_height_um=7,
                domain_x_um="[-18,18]", domain_y_um="[0,10]", domain_z_um="[-18,18]", pml_um=2,
                launch_z_um=-14, launch="native TM fundamental", y_symmetry="even", aperture_um=16,
                requested_stop_ct_um=150, mpi_ranks=4, reference_id=case_id + "_control",
                evidence_source=case["source"], matched_native_verified=True,
                fit_use=("same_grid_sensitivity_and_conditional_fit_review" if item["status"] in
                         {"relative_candidate","resolved_in_configuration"} else "exclude_from_numeric_fit"),
                physical_convergence="not_established_by_this_audit",
                measurement_validity=item["status"], guided_absolute_calibrated=False,
                **{f"{role}_{k}":v for role, meta in refs.items() for k,v in meta.items()},
                **item))
    return observations, used


def compare_historical(fit):
    historical = []
    for item in csv_read(LEGACY):
        if item["geometry_type"] != "line_line" or not 40 <= float(item["angle_deg"]) <= 90:
            continue
        if "loss" not in item["method"].lower():
            continue
        g = re.search(r"_g([0-9.]+)(?:_|/|$)", item["source"])
        historical.append(dict(series="frozen_historical_mixed", angle_deg=item["angle_deg"],
            grid_um=g[1] if g else "", scope=item["mode_scope"], value_db=item["value_db"],
            solver=item["solver"], status=item["validity"], record_type=item["record_type"],
            evidence=item["source"], use="historical_comparison_only"))
    current = [dict(series=o["series"], angle_deg=o["angle_deg"], grid_um=o["grid_um"],
        scope=o["scope"], value_db=o["excess_il_db"], solver=o["solver"], status=o["measurement_validity"],
        record_type="independent_native_matched", evidence=o["pair_execution_sha256"],
        use="same_grid_comparison") for o in fit if o["port"] == "P2" and o["distance_um"] == 10
        and o["measurement_validity"] == "relative_candidate"]
    return historical + current


def dispositions(queue, boundary):
    result = []
    for r in queue:
        if r["phase"] != "P1":
            continue
        cid, status = r["case_id"], r["status"]
        if status in PINNED_COMPLETE:
            disposition, reason = "retained_verified", "Exact native pair replayed; preserve regardless of revised scope."
        elif r["scope"] != "current":
            disposition, reason = "superseded_unlaunched", "Outside revised scope; no dedicated evidence-driven trigger."
        elif cid in P1_HINTS:
            disposition, reason = "optional_future_unverified_not_run_this_round", "Current same-grid coverage supports the bounded conclusion. A 1 degree follow-up is optional for future research."
        elif status == "running":
            disposition, reason = "draining_existing_case", "Already launched; allow natural completion."
        else:
            reasons = {
                "0.24":"Common 2.5 degree baseline is complete; extra coarse angles do not resolve discretization sensitivity.",
                "0.18":"The common baseline is complete; further blanket 1 degree infill is outside the closeout scope.",
                "0.15":"The existing 55 to 65 degree controls and core anchors already support the present comparison.",
                "0.12":"Keep the verified fine nodes; follow-up requires a stated decision that depends on this missing node.",
                "0.10":"The critical anchors are already verified; an extra fine role needs an evidence-based trigger.",
            }
            disposition, reason = "routine_cancelled_at_closeout", reasons[r["grid_um"]]
        result.append(dict(case_id=cid, angle_deg=r["angle_deg"], grid_um=r["grid_um"], series=r["stage"],
                           scope=r["scope"], observed_status=status, disposition=disposition, reason=reason,
                           intercepted=cid == boundary.get("blocked_case")))
    return result



def other_stage_dispositions(queue):
    p3_short = {"a60_g0.24_time_2","a60_g0.24_shift_x0.5_z0","a60_g0.24_shift_x0_z0.5"}
    result=[]
    for r in queue:
        phase,case,status=r["phase"],r["case_id"],r["status"]
        if phase=="P1":
            continue
        if status in {"verified","reuse_only"}:
            decision, reason = "retained_evidence", "Prior verified evidence retained."
        elif phase=="P0":
            decision, reason = ("conditional_not_released","Critical .08 needs evidence and resource authorization.") if r["scope"]=="conditional" else (
                "diagnostic_only","Preserve rejected original incidence records; no new run in closeout.")
        elif phase=="P3":
            if case in p3_short:
                decision, reason="conditional_minimal_followup_not_released","Independent report identifies this single-factor comparison."
            elif case=="a60_g0.24_time_1.5":
                decision, reason="retained_partial_numeric_screen","Central plane passed; three-plane joint screen failed."
            elif status=="rotation_port_unverified":
                decision, reason="blocked_port_or_mode","Require rotated incident TM mode and port geometry first."
            else:
                decision, reason="routine_not_released","No full matrix release in closeout."
        else:
            decision, reason="held_not_released","New long-domain work absent; memory, native-slot and matched-port gates remain."
        result.append(dict(phase=phase,case_id=case,scope=r["scope"],observed_status=status,
                           disposition=decision,reason=reason))
    return result


def merge_jobs(used, boundary):
    jobs = []
    records = set()
    def add(phase, key, data):
        if key in records:
            return
        records.add(key)
        jobs.append(dict(phase=phase, identity=key, **data))

    p3 = other_study("P3") / "05_grid_shift_rotation/_p3_native"
    p4 = other_study("P4") / "07_solver_comparison/_p4_generated/native"
    for phase, root in (("P1", P1_NATIVE), ("P3", p3), ("P4", p4)):
        for path in sorted((root/"runs").glob("*/*/attempt-*/execution.json")):
            x=read(path)
            sha=file_digest(path)
            row, role=used.get(sha, (path.parents[2].name, ""))
            status=("native_success" if x.get("success") else
                    "native_failed_or_cancelled" if "return_code" in x or x.get("cancelled") else "incomplete_or_interrupted")
            log=path.parent/"log.txt"
            add(phase, sha, dict(case_id=row, role=role, event="native_attempt",
                attempt=str(path.parent.relative_to(root)), status=status, return_code=x.get("return_code"),
                launched=True, accepted_into_p1=sha in used, wall_s=x.get("time_s"), input_sha256=x.get("parameters",{}).get("input_sha256"),
                log_sha256=file_digest(log) if log.is_file() else None,
                reason=x.get("cancellation_reason") or " | ".join(x.get("solver_errors",[]))))
    p0=other_study("P0")/"04_mesh_convergence/p0_native_attempts.csv"
    for x in csv_read(p0):
        add("P0","P0:"+x["attempt_path"],dict(case_id=x["case_id"],role=x["variant"],event="native_attempt",
            attempt=x["attempt_path"],status=x["status"],return_code=x["return_code"],launched=True,
            wall_s=x["elapsed_s"],input_sha256=x["input_sha256"],
            reason=f"timed_out={x['timed_out']};cancelled={x['cancelled']};solver_error_count={x['solver_error_count']}"))
    p2=other_study("P2")/"02_beamprop_angle_sweep/beamprop_runtime_resources.csv"
    for x in csv_read(p2):
        add("P2","P2:"+x["case"]+"/"+x["attempt"],dict(case_id=x["case"],event="native_attempt",
            attempt=x["attempt"],status=x["status"],return_code=x["return_code"],launched=True,
            wall_s=x["wall_s"],reason=x["failure"]))
    q=read(P1_NATIVE/"queue_state.json",{})
    coordinator=read(CONTROL/"attempts.json",{})
    for source, ledger in (("legacy",q),("coordinator",coordinator)):
        for case,x in ledger.items():
            if x.get("returncode")==0: continue
            reason = x.get("native_reason") or (str(x.get("resources")) if x.get("resources") else "")
            interception = case.split(":")[-1] == boundary.get("blocked_case") and x.get("returncode") == 75
            key = x.get("dispatch_log") or x.get("log") or source+":"+case
            add("P1","dispatch:"+key,dict(case_id=case,event="dispatch_record",attempt=key,
                status="cancelled_before_native" if interception else x["status"],
                return_code=x.get("returncode"),launched=False if interception or x.get("status")=="resource_deferred" else None,
                wall_s=None, orchestration_wall_s=x.get("elapsed_s"),
                log_sha256=x.get("log_sha256") or x.get("dispatch_log_sha256"),
                reason="User-directed drain at a verified idle native boundary." if interception else reason))
    if (CONTROL/"coarse_trial_release_cancelled.json").exists():
        add("P1","coarse-pilot-cancelled",dict(case_id="a59_g0.24;a61_g0.24",event="withdrawn_trial",
            status="cancelled_before_native",launched=False,reason="Latest user-directed finalization scope."))
    for case_id in sorted(P1_HINTS):
        add("P1","scope:"+case_id,dict(case_id=case_id,event="scope_decision",
            status="optional_future_unverified_not_run_this_round",launched=False,
            reason="Same-grid coverage supports the bounded conclusion; no run or claim about narrower extrema."))
    return jobs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview",action="store_true")
    args=parser.parse_args()
    outcome=snapshot()
    boundary=read(CONTROL/"drain_boundary.json",{})
    checkpoint=read(HERE/"p1_native_checkpoint.json")
    lock_state={"global_coordinator":lock_held(CONTROL/"native_coordinator.lock"),
                "p1_queue":lock_held(P1_NATIVE/"queue.lock"),"p1_native":lock_held(P1_NATIVE/"p1.lock")}
    drained=bool(boundary and (P1_NATIVE/"PAUSED").exists() and not outcome["native_processes"])
    exit_proof=read(CONTROL/"coordinator_orderly_exit_proof.json",{})
    closed=bool(drained and exit_proof and not any(lock_state.values()))
    parked=bool(drained and not closed)
    if not args.preview and not drained:
        raise SystemExit("Final export needs the verified idle drain boundary; use --preview for rapid fitting intake")
    config=read(HERE/"p1_config_lock.json")
    planned={r["case_id"]:r for r in matrix()}
    fit, used=valid_observables(checkpoint,config,planned)
    comp=compare_historical(fit)
    pending=dispositions(outcome["queue"],boundary)
    jobs=merge_jobs(used,boundary)
    out=(CONTROL/"closeout_preview") if args.preview else (HERE/"finalization")
    out.mkdir(parents=True,exist_ok=True)
    csv_write(out/"p1_fit_handoff.csv",fit)
    csv_write(out/"historical_vs_same_grid.csv",comp)
    csv_write(out/"p1_case_disposition.csv",pending)
    cov=[r for r in pending if r["grid_um"]=="0.18" and r["scope"]=="current"]
    csv_write(out/"p1_g018_coverage.csv",cov)
    csv_write(out/"native_jobs_ledger.csv",jobs)
    csv_write(out/"p0_p3_p4_disposition.csv",other_stage_dispositions(outcome["queue"]))
    totals={}
    for phase in ("P0","P1","P2","P3","P4"):
        work=[r for r in jobs if r["phase"]==phase and r["event"]=="native_attempt"]
        totals[phase]=dict(unique_native_attempts=len(work),status_counts=dict(Counter(r["status"] for r in work)),
            known_wall_s=round(sum(float(r["wall_s"]) for r in work if r.get("wall_s") not in (None,"")),3),
            attempts_missing_wall_s=sum(r.get("wall_s") in (None,"") for r in work))
    original_groups={key:[r for r in checkpoint["cases"] if predicate(r)] for key,predicate in (
        ("baseline_2p5",lambda row:row["wave"]<=2),("historical_refinement",lambda row:row["wave"]>2))}
    historical_coverage={k:dict(target=len(v),verified=sum(r["status"] in PINNED_COMPLETE for r in v))
                         for k,v in original_groups.items()}
    result=dict(timestamp_utc=outcome["timestamp_utc"],preview=args.preview,
        coordinator_parked=parked,coordinator_closed=closed,exit_proof=exit_proof if closed else None,
        scope_crosswalk={"revised_scope_migration_snapshot":{"verified":54,"target":147,
                         "timestamp_utc":"2026-12-04T03:09:35.168691+00:00"},
                         "revised_scope_closeout":outcome["stages"]["P1"]["verified"],
                         "historical_original_matrix":historical_coverage},
        p1_archive_commit=subprocess.check_output(["git","log","-1","--format=%H","--",
            str((HERE/"p1_native_checkpoint.json").relative_to(BASE))],cwd=BASE,text=True).strip(),
        evidence_checkpoint_sha256=file_digest(HERE/"p1_native_checkpoint.json"),frozen_historical_sha256=file_digest(LEGACY),
        model_config_sha256=file_digest(HERE/"p1_config_lock.json"),stage_status=outcome["stages"],
        fit_rows=len(fit),fit_unique_pairs=len({o["case_id"] for o in fit}),strict_native_role_replays=len(used),
        comparison_rows=len(comp),drain_boundary=boundary,native_processes=outcome["native_processes"],
        locks=lock_state,
        same_g018_target=len(cov),same_g018_complete=sum(r["disposition"]=="retained_verified" for r in cov),
        same_g018_missing=[r["angle_deg"] for r in cov if r["disposition"]!="retained_verified"],
        optional_future_unverified_not_run_this_round=sorted(P1_HINTS),jobs=totals,
        p1_disposition=dict(Counter(r["disposition"] for r in pending)),
        historical_mixed_source=str(LEGACY.relative_to(BASE)),roots={k:str(v) for k,v in ROOT_LABELS.items()},
        costing="Known native wall seconds summed per unique attempt; reused aliases and dispatch duration excluded. Stage sums can overlap and do not represent elapsed project time.",
        source_coverage="P0 and P2 stage runtime CSVs; P1/P3/P4 raw native runs roots and P1 dispatch audits. Old off-ledger historical sources are excluded.",
        conclusion="No verified physical peak near 60 degrees on these sampled common-grid center-plane nodes; 0.005 dB and 1 dB gates remain to be confirmed jointly.")
    (out/"p1_finalization_summary.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:result[k] for k in ("timestamp_utc","preview","coordinator_parked","coordinator_closed","fit_rows","fit_unique_pairs",
          "same_g018_target","same_g018_complete","jobs","locks","p1_disposition")}, indent=2))


if __name__=="__main__":
    main()

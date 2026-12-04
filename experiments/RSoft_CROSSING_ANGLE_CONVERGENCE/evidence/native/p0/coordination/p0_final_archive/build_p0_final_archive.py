"""Create and verify a solver-free P0 final evidence handoff."""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys

import psutil

worktree, native, history, dest = (Path(arg).resolve() for arg in sys.argv[1:5])
git_head = sys.argv[5]
assert git_head == "a126185ffbc610d494368a7a914739bc673230d7"
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
study_rel = Path("experiments/RSoft_CROSSING_ANGLE_CONVERGENCE")
study = worktree / study_rel
out = study / "04_mesh_convergence"
phase3_scripts = Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE3/scripts")
source_fields = Path("00_baseline_audit/orthogonal_reference_fields")
sys.path.insert(0, str(out))
from p0_run import signature, design_for, read_json

ROOTS = {"p0_worktree":worktree, "p0_native":native, "phase3_history":history}
PUBLISHED_STATUS = {"new_native","strict_history","mixed_native_strict_history"}
PORTS = ("P2","P3","P4")
ANGLES = (45,60,75,90)
GRIDS = (.25,.24,.20,.18,.15,.12,.10)


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def numeric(value):
    return float(value) if value not in (None,"") else None


def relativize(root, path):
    relative = path.relative_to(ROOTS[root])
    assert not relative.is_absolute() and ".." not in relative.parts
    return relative.as_posix()


def digest(path):
    a = path.stat()
    checksum = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            checksum.update(chunk)
    result = checksum.hexdigest()
    b = path.stat()
    assert (a.st_size,a.st_mtime_ns) == (b.st_size,b.st_mtime_ns), f"File changed while hashing: {path.name}"
    return result, a.st_size


def jsonl(name, items):
    temp = dest / (name+".tmp")
    with temp.open("w", encoding="utf-8", newline="\n") as handle:
        for item in items:
            handle.write(json.dumps(item,ensure_ascii=False,allow_nan=False,separators=(",",":"))+"\n")
    temp.replace(dest/name)


def jsonfile(name, item):
    temp = dest / (name+".tmp")
    temp.write_text(json.dumps(item,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
    temp.replace(dest/name)


def attempt_folder(item):
    base = item.get("evidence_root", item["source"])
    root, subdir = {"new_native":("p0_native","runs"),"cpu_benchmark":("p0_native","cpu_benchmark"),
                    "strict_history":("phase3_history","02_fullwave_convergence")}[base]
    folder = ROOTS[root] / subdir / item["evidence_path"]
    return root, folder


def dict_observable(row):
    if row is None:
        return None
    return dict(status=row["status"], incident_overlap_min=numeric(row["native_input_overlap_min"]),
                pair_tail_ratio=numeric(row["pair_tail_ratio"]), control_tail_ratio=numeric(row["control_tail_ratio"]),
                excess_il_db=numeric(row["excess_il_db"]), tail_delta_db=numeric(row["tail_delta_db"]),
                conditional_xt_threshold_db=numeric(row["conditional_xt_threshold_db"]),
                xt_candidate_db=numeric(row["xt_candidate_db"]), observed_floor=numeric(row["observed_floor"]),
                absolute_calibration_state=row["absolute_calibration_state"] or None)


manifest = read_json(study/"simulation_manifest.json")
inputs = manifest["input_fingerprint"]
case_index = {r["case_id"]:r for r in manifest["cases"]}
matrix = read_table(study/"experiment_matrix.csv")
measurements = read_table(out/"p0_native_observables.csv")
checks = read_table(out/"p0_adjacent_mesh_checks.csv")
planes = {r["case_id"]:r for r in read_table(out/"p0_through_plane_diagnostics.csv")}
obs = {(r["case_id"],r["port"],float(r["distance_um"]),r["scope"]):r for r in measurements}
assert len(obs) == len(measurements)
history_required = {file for file in (history/source_fields).glob("mode_*") if file.is_file()}
assert {f.name for f in history_required} == inputs["auxiliary_sha256"].keys()
required_hashes = {}
case_audit, matched = [], []
main_variants = Counter()
variant_seconds = defaultdict(list)
repeat_count = 0
for item in sorted(matrix,key=lambda r:(float(r["angle_deg"]),-float(r["grid_um"]))):
    cid, archive_status = item["case_id"], item["status"]
    angle, grid = float(item["angle_deg"]), float(item["grid_um"])
    source = case_index[cid]
    assert source["status"] == archive_status and read_json(native/"state"/(cid+".json"))["status"] == archive_status
    accepted = archive_status in PUBLISHED_STATUS
    cancelled = grid == .08
    assert (archive_status=="resource_deferred") == cancelled
    evidence = {}
    for role, variant in source["variants"].items():
        root, folder = attempt_folder(variant)
        if root == "phase3_history":
            history_required.update(f for f in folder.rglob("*") if f.is_file())
            history_required.add(folder.parent/"success.json")
        marker = read_json(folder.parent/"success.json")
        assert marker["attempt"] == folder.name and marker["output_sha256"] == variant["output_sha256"]
        sha = signature(design_for(angle, grid, role=="pair"))
        assert sha==variant["input_sha256"]
        execution = read_json(folder/"execution.json")
        assert execution["success"] and not execution.get("cancelled") and not execution.get("timed_out")
        assert execution["parameters"] == dict(inputs,input_sha256=sha)
        for key,val in {"design.ind":sha,"log.txt":variant["native_log_sha256"],**variant["output_sha256"]}.items():
            required_hashes[root,relativize(root,folder/key)] = val
        seconds = variant["execution_seconds"]
        main_variants[archive_status] += 1
        assert seconds is not None and seconds > 0
        variant_seconds[archive_status].append(seconds)
        evidence[role]=dict(root=root, native_path=relativize(root,folder),
                            success_marker=relativize(root,folder.parent/"success.json"),
                            execution_record=relativize(root,folder/"execution.json"),
                            source=variant["source"], input_sha256=sha,
                            output_sha256=variant["output_sha256"], native_log_sha256=variant["native_log_sha256"],
                            seconds=seconds, peak_job_commit_bytes=variant["job_peak_commit_bytes"],
                            time_step_ct_um=variant["time_step_ct_um"], final_ct_um=variant["final_ct_um"])
    for attempt in source["attempts"]:
        if attempt.get("partial_monitor_sha256"):
            required_hashes["p0_native",attempt["evidence_path"]+"/out.tmn"] = attempt["partial_monitor_sha256"]
        if attempt["status"]=="native_quality_repeat":
            for v in attempt["variants"].values():
                repeat_count += 1
                required_hashes["p0_native",v["evidence_path"]+"/design.ind"] = v["input_sha256"]
                for name,sha in v["output_sha256"].items():
                    required_hashes["p0_native",v["evidence_path"]+"/"+name] = sha
                variant_seconds["diagnostic_repeat"].append(v["execution_seconds"])
    for dispatch in source["dispatch_observations"]:
        required_hashes["p0_native",dispatch["evidence_path"]] = dispatch["sha256"]
    center = {port:dict_observable(obs.get((cid,port,10.0,"fund"))) for port in PORTS}
    center["guided_relative_only"]=dict_observable(obs.get((cid,"P2",10.0,"guided_relative_only")))
    if not accepted and not cancelled:
        assert archive_status=="failed_quality" and center["P2"]["status"]=="invalid_incident"
        assert center["P2"]["incident_overlap_min"] < .01 and center["P2"]["excess_il_db"] is None
    state = ("cancelled_scope" if cancelled else "accepted_matched" if accepted else "rejected_incident_overlap")
    reason = ("latest study scope cancelled all 0.08 micron cases; prior resource deferral retained" if cancelled
              else item["reason"] or None)
    row = dict(case_id=cid,angle_deg=angle,grid_um=grid, archived_matrix_status=archive_status,
               final_case_status=state, in_final_planned_scope=not cancelled, reason=reason,
               evidence_qualified_for_p6_matched_grid=accepted, reuse_eligible_as_exact_case=accepted,
               final_model_calibration_ready=False, comprehensive_convergence_established=False,
               center_10um=center,variants=evidence, attempts=source["attempts"],
               dispatch_observations=source["dispatch_observations"],
               native_variant_seconds_sum=round(sum(x["seconds"] for x in evidence.values()),3) if evidence else None)
    case_audit.append(row)
    if not accepted:
        continue
    assert set(evidence)=={"control","pair"} and center["P2"]["status"]==center["guided_relative_only"]["status"]=="relative_candidate"
    assert evidence["control"]["time_step_ct_um"]==evidence["pair"]["time_step_ct_um"]
    for port in ("P3","P4"):
        assert (center[port]["xt_candidate_db"] is not None) == (center[port]["status"]=="resolved_in_configuration")
    nearest = next((r for r in checks if float(r["angle_deg"])==angle and float(r["fine_grid_um"])==grid),None)
    nearest_group = [{**r,"abs_change_db":numeric(r["abs_change_db"]),"threshold_db":numeric(r["threshold_db"])}
                     for r in checks if nearest and (r["angle_deg"],r["coarse_grid_um"],r["fine_grid_um"]) ==
                     (nearest["angle_deg"],nearest["coarse_grid_um"],nearest["fine_grid_um"])]
    table_row = dict(case_id=cid,angle_deg=angle,grid_um=grid, grid_series_id=f"p0_g{grid:.2f}",
                     group_by_crossing_angle_for_cross_validation=True, solver="FullWAVE 2020.03",
                     wavelength_um=manifest["model"]["wavelength_um"], native_source=archive_status,
                     main_port_distance_um=10.0, time_step_ct_um=evidence["pair"]["time_step_ct_um"],
                     evidence_qualified_for_p6_matched_grid=True, final_model_calibration_ready=False,
                     comprehensive_convergence_established=False,
                     main_il_evidence="matched_straight_reference_relative_only",
                     modal_fund_excess_il_db=center["P2"]["excess_il_db"],
                     through_six_mode_relative_excess_il_db=center["guided_relative_only"]["excess_il_db"],
                     through_six_mode_absolute_power_calibrated=False,
                     through_fund_excess_il_db_by_distance={str(d):numeric(obs[cid,"P2",d,"fund"]["excess_il_db"]) for d in (8.0,10.0,12.0)},
                     through_fund_port_span_db=numeric(planes[cid]["span_db"]),
                     through_fund_port_screen_status=planes[cid]["marker"],
                     p3_xt=center["P3"], p4_xt=center["P4"],
                     p3_xt_value_qualified=center["P3"]["status"]=="resolved_in_configuration",
                     p4_xt_value_qualified=center["P4"]["status"]=="resolved_in_configuration",
                     project_adjacent_mesh_screen=nearest_group,
                     control_input_sha256=evidence["control"]["input_sha256"], pair_input_sha256=evidence["pair"]["input_sha256"],
                     control_out_tmn_sha256=evidence["control"]["output_sha256"]["out.tmn"],
                     pair_out_tmn_sha256=evidence["pair"]["output_sha256"]["out.tmn"],
                     control_native_seconds=evidence["control"]["seconds"], pair_native_seconds=evidence["pair"]["seconds"])
    assert all(math.isfinite(table_row[key]) for key in ("modal_fund_excess_il_db","through_six_mode_relative_excess_il_db"))
    matched.append(table_row)

assert len(case_audit)==40 and len(matched)==28 and repeat_count==4
assert Counter(r["final_case_status"] for r in case_audit)=={"accepted_matched":28,"rejected_incident_overlap":8,"cancelled_scope":4}
assert {(r["angle_deg"],r["grid_um"]) for r in matched}=={(a,g) for a in ANGLES for g in GRIDS}
for angle in ANGLES:
    pt=[r for r in matched if r["angle_deg"]==angle and r["grid_um"]==.10][0]
    assert all(r["screen_status"]=="within_project_threshold" for r in pt["project_adjacent_mesh_screen"] if r["port"]=="P2")
for grid in GRIDS:
    four=sorted((r for r in matched if r["grid_um"]==grid),key=lambda r:r["angle_deg"])
    for metric in ("modal_fund_excess_il_db","through_six_mode_relative_excess_il_db"):
        assert all(a[metric]>b[metric] for a,b in zip(four,four[1:]))

attempt_index=set()
native_include=("runs","cpu_benchmark","quality-repeat","reference_replay","logs","state")
auxiliary_prior=("coordination/p0_case_dependency_handoff.json","coordination/straight_reference_reuse_offline")
files={"p0_worktree":{f for directory in (study,worktree/phase3_scripts) for f in directory.rglob("*") if f.is_file()},
       "p0_native":{f for name in native_include for f in (native/name).rglob("*") if f.is_file()} |
                   {f for f in native.iterdir() if f.is_file()} |
                   {f for name in auxiliary_prior for f in ((native/name).rglob("*") if (native/name).is_dir()
                                                           else [(native/name)]) if f.is_file()},
       "phase3_history":history_required}
index=[]
inventory_counts=Counter()
inventory_bytes=Counter()
mode_hashes=inputs["auxiliary_sha256"]
for root, paths in files.items():
    for path in sorted(paths):
        if path.suffix==".lock" or "__pycache__" in path.parts:
            continue
        rel=relativize(root,path)
        sha,size=digest(path)
        if (root,rel) in required_hashes:
            assert required_hashes.pop((root,rel))==sha, (root,rel)
        if root=="phase3_history" and path.parent==history/source_fields:
            assert mode_hashes[path.name]==sha
        if path.name=="execution.json" and root!="p0_worktree":
            attempt_index.add((root,rel))
        index.append(dict(root=root,path=rel,size_bytes=size,sha256=sha,
                          role="prior_coordination_context" if root=="p0_native" and rel.startswith("coordination/")
                          else "same_case_native_recovery" if root!="p0_worktree" else "source_artifact_or_code"))
        inventory_counts[root]+=1
        inventory_bytes[root]+=size
assert not required_hashes, required_hashes

attempt_records=[]
for root, rel in sorted(attempt_index):
    folder=ROOTS[root]/rel
    a=read_json(folder)
    elapsed=a.get("time_s")
    status=("success" if a.get("success") else "cancelled_memory_pressure"
            if a.get("cancellation_reason","").startswith("host available memory")
            else "failed_native" if "return_code" in a else "interrupted_no_native_exit")
    attempt_records.append(dict(root=root, execution_record=rel, path=rel.rsplit("/",1)[0],
                                evidence_subset=rel.split("/",1)[0], native_run_status=status,
                                native_seconds=elapsed, peak_job_commit_bytes=(a.get("final_job_sample") or {}).get("peak_job_commit_bytes"),
                                input_sha256=a.get("parameters",{}).get("input_sha256"),
                                return_code=a.get("return_code"), cancelled=bool(a.get("cancelled")),timed_out=bool(a.get("timed_out"))))

dest.mkdir(parents=True,exist_ok=True)
jsonl("p6_matched_grid_observations.jsonl",matched)
jsonl("p0_final_case_audit.jsonl",case_audit)
jsonl("p0_native_attempt_durations.jsonl",attempt_records)
jsonl("p0_file_recovery_index.jsonl",index)
scope_counts=dict(original_matrix=40,final_scope=36,accepted=28,new_native=26,strict_history=2,
                  rejected_incident_overlap=8,cancelled_0p08=4,planned_0p06=0,remaining_dispatch=0)
report=dict(schema_version=1, prepared_utc=datetime.now(timezone.utc).isoformat(),
    official_p0_commit=git_head, frozen_main=manifest["frozen_main"], phase5_comparison=manifest["phase5_comparison"],
    scope_counts=scope_counts, official_original_statuses_retained=True,
    active_policy="all 0.08 cancelled; 0.06 outside scope; this handoff authorizes no native dispatch",
    evidence="28 are genuine matched-grid observations; keep each grid as a separate series and cross-validate by angle",
    limitations=dict(comprehensive_convergence_established=False,final_model_calibration_ready=False,
        peak_near_60_degrees="C_unresolved_at_P0_spacing",guided_total_power="relative_only",
        crosstalk="conditional numerical resolution only; null is neither zero nor a fit target",
        baseline_reuse="exact input, reference-field, solver and output fingerprints for same case only",
        cross_angle_pilot="offline only; production cross-angle reuse not authorized by P0"),
    roots=dict(p0_worktree="rsoft-crossing-p0", p0_native="rsoft-crossing-p0-native",
        phase3_history="Desktop/Graduation Project/experiments/RSoft_OPTICAL_VALIDATION_PHASE3"),
    roots_base="Windows user profile, relative root paths",
    model=manifest["model"], solver_input_fingerprint=inputs,
    native_main_variant_counts=dict(main_variants), native_quality_repeat_variant_count=repeat_count,
    aggregate_native_role_seconds={bucket:round(sum(times),3) for bucket,times in variant_seconds.items()},
    aggregate_native_role_seconds_semantics="sum of recorded role durations, not machine wall time; excludes queue waits",
    indexed_attempt_status_counts=dict(Counter(a["native_run_status"] for a in attempt_records)),
    indexed_attempt_elapsed_missing=sum(a["native_seconds"] is None for a in attempt_records),
    inventory=dict(files=len(index),bytes=sum(inventory_bytes.values()),files_by_root=dict(inventory_counts),
        bytes_by_root=dict(inventory_bytes),threshold_for_native_large_file_reporting_bytes=500000,
        native_large_files=sum(row["role"]=="same_case_native_recovery" and row["size_bytes"]>=500000 for row in index),
        excluded=["transient locks", "Python cache", "licensed executables", "unrelated history", "current local package itself"],
        prior_coordination_context="earlier conditional fine-grid handoff retained as history; superseded by this final scope"),
    read_only_replay=dict(decks=80,conditions=40,adjacent_checks=144,verified_main_variants=72,verified_repeat_variants=4,
                          through_records=112,directional_records=216),
    recovery_steps=["Resolve three root aliases to original read-only roots or restored copies.",
                    "For each indexed file, copy the byte content to the listed relative path and verify the recorded SHA-256 and size.",
                    "Retain relative run/success-marker layout; do not substitute a different angle, mesh, or auxiliary file.",
                    "Run existing p0_verify.py in offline replay mode against restored roots; no native worker is required.",
                    "Use p6_matched_grid_observations.jsonl for matched-grid evidence and p0_final_case_audit.jsonl for denominator and provenance."])
jsonfile("p0_archive_manifest.json",report)

def read_jsonl(path):
    with path.open(encoding="utf-8") as f:
        return [json.loads(line) for line in f]

assert read_jsonl(dest/"p6_matched_grid_observations.jsonl")==matched
assert read_jsonl(dest/"p0_final_case_audit.jsonl")==case_audit
assert read_jsonl(dest/"p0_file_recovery_index.jsonl")==index
assert read_jsonl(dest/"p0_native_attempt_durations.jsonl")==attempt_records
print(json.dumps(dict(scope=scope_counts,inventory=report["inventory"],main_variant_counts=dict(main_variants),
      aggregate_native_role_seconds=report["aggregate_native_role_seconds"],
      attempt_count=len(attempt_records),attempt_status=report["indexed_attempt_status_counts"],
      qualified_by_port={k:sum(r[k] for r in matched) for k in ("p3_xt_value_qualified","p4_xt_value_qualified")}),indent=2))


"""Build the offline P2 closeout from pinned native BeamPROP evidence."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
from collections import Counter
from zipfile import ZIP_DEFLATED, ZipFile

import psutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
import sys
sys.path.insert(0, str(ROOT))
import run_p2 as runner
import reduce_p2 as reducer

REPO = reducer.REPOSITORY
BASE_STAGES = {"baseline", "peak_neighbor", "small_peak_neighbor"}
PARAMETERS = ("angle_deg", "grid_um", "step_um", "pad_um", "pade_order", "boundary", "grid_shift_fraction_xy")
HASH_FIELDS = ("solver_sha256", "input_sha256", "auxiliary_sha256", "options")
MONITOR_COLUMNS = ("total_plane", "p2_mode1", "p2_mode2", "p3_mode0", "p3_mode1", "p3_mode2")
PORTABLE_META = ("status", "success", "return_code", "time_s", "wall_s", "cpu_s", "peak_working_set_bytes",
                 "peak_job_commit_bytes", "priority", "failure", "idle_host_retry", "initial_resources", "timeout_s")
SAFE_LOGS = ("log.txt", "stdout.log", "stderr.log")
PRIVATE_TEXT = re.compile(r"(?i)(?:\b[A-Z]:[\\/]|\\\\[^\s\\]+\\|file:/+|https?://[^/\s@:]+:[^/\s@]+@|"
                          r"-----BEGIN [A-Z ]*PRIVATE KEY-----|[A-Z0-9._%+-]+@[A-Z0-9.-]+\.[A-Z]{2,})")

def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

def sha_bytes(value):
    return hashlib.sha256(value).hexdigest()

def fingerprint(value):
    return sha_bytes(json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii"))

def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))

def csv_bytes(rows):
    assert rows
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")

def assert_public_text(value, name):
    if PRIVATE_TEXT.search(value.decode("utf-8", errors="replace")):
        raise ValueError(f"Nonportable content in {name}")

def stats(rows):
    wall = [row["wall_s"] for row in rows]
    cpu = [row["cpu_s"] for row in rows if row["cpu_s"] is not None]
    return {"count": len(rows), "wall_s_sum": round(sum(wall),3), "cpu_s_sum": round(sum(cpu),3),
            "cpu_times_recorded": len(cpu), "wall_s_median": round(statistics.median(wall),3),
            "wall_s_min": min(wall), "wall_s_max": max(wall)}

def native_attempt(path, selected):
    meta = read_json(path / "execution.json")
    params = {key: meta["parameters"][key] for key in HASH_FIELDS}
    fp = fingerprint(params)
    return {"path": path.relative_to(REPO).as_posix(), "execution_fingerprint": fp,
            "status": "accepted" if selected else ("duplicate_success" if meta.get("success") else "interrupted"),
            "return_code": meta.get("return_code"), "reason": meta.get("failure"),
            "wall_s": meta.get("wall_s", meta.get("time_s")), "cpu_s": meta.get("cpu_s"),
            "sha256_execution": runner.digest(path / "execution.json"), "meta": meta}

def safe_metadata(record):
    raw = record["meta"]
    return {**{key: raw.get(key) for key in PORTABLE_META if key in raw},
            "parameters": {key: raw["parameters"][key] for key in HASH_FIELDS},
            "execution_fingerprint": record["execution_fingerprint"], "source_evidence": record["path"],
            "archive_status": record["status"], "source_execution_sha256": record["sha256_execution"]}

def configuration(row):
    return tuple(float(row[key]) if key != "boundary" else row[key] for key in PARAMETERS)

def p6_record(case, subset, descriptors):
    row = case["rows"][0]
    notes = []
    theta = float(row["angle_deg"])
    if theta <= 2.5: notes.append("small_angle_port_separation_verified_physical_cause_unresolved")
    if 6.75 <= theta <= 8.25: notes.append("shallow_guided_peak_C")
    if theta == 1.0: notes.append("half_cell_xy_loss_variation_exceeds_0.005dB")
    if theta == 40.0: notes.append("p3_mesh_span_exceeds_1dB_and_cross_solver_gate_open")
    record = {"pair_id": case["id"], "dataset": subset, "angle_split_group": row["angle_deg"],
              "stages": "|".join(dict.fromkeys(item["stage"] for item in case["rows"])),
              "protocol_id": "P2_BASE_0p25_0p35" if subset != "control" else "P2_CONTROL",
              **{key: row[key] for key in PARAMETERS},
              "guide_normal_width_um":row["guide_normal_width_um"], "length_um":row["length_um"],
              "output_monitor_z_um":row["output_monitor_z_um"],
              "output_monitor_separation_um":row["output_monitor_separation_um"],
              "separated_tail_samples":row["separated_tail_samples"],
              "evidence": "native_beamprop_matched_straight",
              "use": ("baseline_fit_candidate" if subset=="baseline" else
                      "fixed_protocol_independent_angle_supplement" if subset=="supplement" else "sensitivity_only"),
              "physical_release": "conditional_pending_scope_and_cross_solver_validation",
              "notes": "|".join(notes),
              "control_fingerprint": descriptors["control"], "crossing_fingerprint": descriptors["pair"]}
    for scope in ("fund","guided"):
        status = row[f"{scope}_p3_status"]
        floor = float(row[f"{scope}_p3_floor_power"]) if row[f"{scope}_p3_floor_power"] else 0.0
        record[f"p2_{scope}_extra_il_db"] = row[f"{scope}_extra_il_db"]
        record[f"p2_{scope}_tail_span_il_db"] = row[f"{scope}_tail_span_il_db"]
        record[f"p3_forward_{scope}_status"] = status
        record[f"p3_forward_{scope}_target_db"] = row[f"{scope}_p3_candidate_db"] if status=="candidate_above_background" else ""
        record[f"p3_forward_{scope}_target_linear"] = row[f"{scope}_p3_power"] if status=="candidate_above_background" else ""
        record[f"p3_forward_{scope}_conditional_threshold_db"] = 10*math.log10(10*floor) if floor>0 else ""
        record[f"p4_backward_{scope}_target_db"] = ""
        record[f"p4_backward_{scope}_status"] = row["p4_status"]
        record[f"p1_reflection_{scope}_target_db"] = ""
        record[f"p1_reflection_{scope}_status"] = row["reflection_status"]
    return record

def power_sample(case_id, evidence, role, angle, index, sample, incident, length, terminal):
    z, p2mode0, total, p2mode1, p2mode2, p3mode0, p3mode1, p3mode2 = (float(value) for value in sample)
    centered = z - length/2
    distance = abs(centered)*math.tan(math.radians(angle))
    return {"pair_id":case_id,"evidence":evidence,"role":role,"angle_deg":angle,
            "z_sample_index":int(index),"z_native_um":z,"z_centered_um":centered,
            "guide_center_separation_x_um":distance,"independent_output_side":centered>0 and distance>=20,
            "terminal_sample":index==terminal,"incident_fund_overlap_at_z0":incident,
            **{name+"_per_input":value/incident for name,value in zip(
                ("total_plane","p2_mode0","p2_mode1","p2_mode2","p3_mode0","p3_mode1","p3_mode2"),
                (total,p2mode0,p2mode1,p2mode2,p3mode0,p3mode1,p3mode2))}}

def inspect_pair(case, known):
    row = case["rows"][0]
    theta = float(row["angle_deg"])
    length = float(row["length_um"])
    cfg = configuration(row)[1:]
    paths = {role: REPO/row[role+"_evidence"] for role in ("control","pair")}
    metrics = reducer.reduce_pair(theta,cfg,paths["control"],paths["pair"])
    assert all(math.isclose(metrics[k],float(row[k]),abs_tol=1e-12) for k in
               ("fund_extra_il_db","guided_extra_il_db","output_monitor_z_um"))
    case["fingerprints"] = {}
    for role,path in paths.items():
        fp = fingerprint({key:read_json(path/"execution.json")["parameters"][key] for key in HASH_FIELDS})
        locked = known[fp]
        assert locked["path"] == path.relative_to(REPO).as_posix()
        for key, filename in (("design","design.ind"),("log","log.txt"),("monitor","out.mon")):
            assert runner.digest(path/filename)==row[f"{role}_{key}_sha256"]
        case["fingerprints"][role]=fp
    assert fingerprint(case["fingerprints"])==case["id"]
    terminal_rows, profiles = [], []
    include_profiles = theta<=2.5 or 6.75<=theta<=8.25
    for role,path in paths.items():
        data = runner.monitor_data(path)
        terminal, = [i for i, sample in enumerate(data) if math.isclose(sample[0],metrics["output_monitor_z_um"],abs_tol=1e-9)]
        arguments = (case["id"],path.relative_to(REPO).as_posix(),role,theta)
        incident = float(data[0,1])
        terminal_rows.append(power_sample(*arguments,terminal,data[terminal],incident,length,terminal))
        if include_profiles:
            profiles.extend(power_sample(*arguments,i,sample,incident,length,terminal)
                            for i,sample in enumerate(data))
    return terminal_rows, profiles

def add_native_payload(payload, records, record):
    path = REPO/record["path"]
    key = f"{path.parent.name}__{path.name}"
    root = f"native/{record['status']}/{key}"
    if any(name.startswith(root+"/") for name in payload): raise ValueError("Evidence name collision")
    data_names = ("design.ind","out.mon","out.dataindex") if record["status"]=="accepted" else ("design.ind",)
    for name in (*data_names,*SAFE_LOGS,"resource_trace.json"):
        original = path/name
        if not original.is_file():
            continue
        data = original.read_bytes()
        try:
            assert_public_text(data, name)
        except ValueError:
            if name not in SAFE_LOGS: raise
            safe = PRIVATE_TEXT.sub("[REDACTED]", data.decode("utf-8",errors="replace"))
            safe_lines = [line if "[REDACTED]" not in line else "[REDACTED: local path or address]" for line in safe.splitlines()]
            name = "redacted_"+name
            data=("\n".join(safe_lines)+"\n").encode("utf-8")
        payload[root+"/"+name]=data
    payload[root+"/execution.safe.json"]=json_bytes(safe_metadata(record))
    if record["status"]=="accepted":
        saved=record["original_success_marker"]
        payload[root+"/success.safe.json"]=json_bytes({"attempt":saved["attempt"],
            "output_sha256":saved["output_sha256"],"declared_missing_local":record["declared_missing_local"]})
    records.append({"source_evidence":record["path"],"portable_prefix":root,"status":record["status"],
                    "execution_fingerprint":record["execution_fingerprint"],"wall_s":record["wall_s"],
                    "cpu_s":record["cpu_s"],"reason":record["reason"]})

def main():
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    head = subprocess.check_output(["git","rev-parse","HEAD"],cwd=REPO,text=True).strip()
    audit = read_json(ROOT/"native_local"/"p2_reuse_audit.local.json")
    assert head==audit["summary"]["head"]=="db049187d471e78d94a993780cc4e890180a6260"
    queue=read_csv(ROOT/"p2_queue.csv")
    assert len(queue)==243 and all(row["state"]=="paired_native" for row in queue)
    by_path={job["path"]:key for key,job in audit["native_job_index"].items()}
    groups={}
    for row in queue:
        key=fingerprint({role:by_path[row[role+"_evidence"]] for role in ("control","pair")})
        groups.setdefault(key,{"id":key,"rows":[]})["rows"].append(row)
    assert len(groups)==241 and len(by_path)==482
    training={name:[] for name in ("baseline","supplement","control")}
    terminal, profiles=[],[]
    for case in sorted(groups.values(),key=lambda case:configuration(case["rows"][0])):
        targets, traces=inspect_pair(case,audit["native_job_index"])
        terminal.extend(targets)
        profiles.extend(traces)
        stages={row["stage"] for row in case["rows"]}
        subset="baseline" if "baseline" in stages else "supplement" if stages & BASE_STAGES else "control"
        if subset!="control":
            assert configuration(case["rows"][0])[1:]==runner.BASE
        training[subset].append(p6_record(case,subset,case["fingerprints"]))
    assert tuple(map(len,training.values()))==(55,10,176)
    assert len({row["angle_deg"] for row in training["baseline"]+training["supplement"]})==65
    assert len(terminal)==482

    accepted={path:native_attempt(REPO/path,True) for path in sorted(by_path)}
    local={path.parent.relative_to(REPO).as_posix():path.parent
           for path in (ROOT/"native_local").glob("*/attempt-*/execution.json")}
    extra=[native_attempt(path,False) for key,path in local.items() if key not in accepted]
    all_attempts=list(accepted.values())+extra
    failures=[item for item in extra if item["status"]=="interrupted"]
    duplicates=[item for item in extra if item["status"]=="duplicate_success"]
    assert len(local)==415 and len(failures)==4 and len(duplicates)==1
    assert duplicates[0]["execution_fingerprint"] in audit["native_job_index"]
    assert runner.digest(REPO/duplicates[0]["path"]/"out.mon")==audit["native_job_index"][duplicates[0]["execution_fingerprint"]]["out_mon_sha256"]

    local_files=[]
    portable={}
    pointers=[]
    for item in all_attempts:
        path=REPO/item["path"]
        for file in sorted(path.iterdir()):
            if file.is_file():
                local_files.append({"source_evidence":item["path"],"attempt_status":item["status"],
                                    "file":file.name,"bytes":file.stat().st_size,"sha256":runner.digest(file)})
        if item["status"]=="accepted":
            saved=read_json(path.parent/"success.json")
            assert saved["attempt"]==path.name
            digests={entry["file"]:entry["sha256"] for entry in local_files if entry["source_evidence"]==item["path"]}
            missing=[name for name in saved["output_sha256"] if name not in digests]
            item["declared_missing_local"]=missing
            item["original_success_marker"]=saved
            assert not set(missing) & {"out.mon"}
            assert all(digests[name]==digest for name,digest in saved["output_sha256"].items() if name in digests)
        add_native_payload(portable,pointers,item)

    for subset, rows in training.items(): portable[f"P6/{subset}_native.csv"]=csv_bytes(rows)
    portable["P5/terminal_modal_evidence.csv"]=csv_bytes(terminal)
    portable["P5/longitudinal_modal_profiles.csv"]=csv_bytes(profiles)
    portable["P5/peak_resolution_native.csv"]=(ROOT/"beamprop_peak_resolution.csv").read_bytes()
    portable["P5/small_angle_peaks_native.csv"]=(ROOT/"beamprop_small_angle_peaks_native.csv").read_bytes()
    portable["native/member_index.csv"]=csv_bytes(pointers)
    for name,data in runner.basis().items():
        assert sha_bytes(data) in next(iter(audit["native_job_index"].values()))["auxiliary_sha256"].values()
        portable[f"native/shared_scalar_basis/{name}"]=data
    for name in ("p2_queue.csv","p2_status.json","beamprop_runtime_resources.csv","p2_resource_events.csv",
                 "beamprop_acceptance.csv","beamprop_peak_neighbors_native.csv"):
        portable[f"records/{name}"]=(ROOT/name).read_bytes()
    portable["records/P2_HANDOFF.md"]=(ROOT.parent/"P2_HANDOFF.md").read_bytes()
    for file in sorted((ROOT/"figures").iterdir()):
        if file.suffix in {".png",".svg",".pdf"}:
            portable["figures/"+file.name]=file.read_bytes()
    assert sum(key.startswith("figures/") for key in portable)==15

    signed_jobs=[item for item in accepted.values() if item["path"] in local]
    new_success=signed_jobs+duplicates
    historic=[item for item in accepted.values() if item["path"] not in local]
    latest=sorted(signed_jobs,key=lambda item:int(Path(item["path"]).name.removeprefix("attempt-")))[-10:]
    missing=Counter(name for item in accepted.values() for name in item["declared_missing_local"])
    counts={"source_commit":head,"baseline_angles":55,"supplement_angles":10,"control_rows":178,
            "independent_control_configurations":176,"distinct_matched_pairs":241,"distinct_accepted_members":482,
            "p2_native_attempts":415,"p2_accepted_distinct_members":len(signed_jobs),
            "p2_successful_attempts":stats(new_success),"p2_interrupted_attempts":stats(failures),
            "p2_all_attempts":stats(new_success+failures),"historic_reused_members":stats(historic),
            "historic_reused_pairs":36,"latest_ten_unique_current":stats(latest),
            "duplicate_success_attempts":len(duplicates),"aliased_control_rows":2,"remaining_required_p2":0,
            "terminal_mode_rows":len(terminal),"longitudinal_mode_rows":len(profiles),
            "catalogued_original_file_count":len(local_files),"catalogued_original_bytes":sum(item["bytes"] for item in local_files),
            "declared_output_absent_from_local_evidence":dict(missing),
            "available_native_fields_kept_at_original_locations":True}
    assert (len(signed_jobs),len(historic),len(new_success))==(410,72,411)
    portable["records/coverage_runtime_summary.json"]=json_bytes(counts)
    portable["README.md"]=(HERE/"ARCHIVE_README.md").read_bytes()

    for name,data in portable.items():
        if name.endswith((".md",".csv",".txt",".json",".ind",".log",".mon",".dataindex",".dat")):
            assert_public_text(data,name)
    manifest=[{"path":name,"bytes":len(data),"sha256":sha_bytes(data)} for name,data in sorted(portable.items())]
    portable["shareable_manifest.csv"]=csv_bytes(manifest)
    portable["SHA256SUMS"]=("\n".join(f"{sha_bytes(data)}  {name}" for name,data in sorted(portable.items()))+"\n").encode("ascii")
    zip_out=HERE/"P2_shareable.zip"
    tmp=HERE/"P2_shareable.tmp"
    with ZipFile(tmp,"w",compression=ZIP_DEFLATED,compresslevel=4) as zipped:
        for name,data in sorted(portable.items()):
            zipped.writestr(name,data)
    with ZipFile(tmp) as zipped:
        assert zipped.testzip() is None and set(zipped.namelist())==set(portable)
        assert all(sha_bytes(zipped.read(row["path"]))==row["sha256"] for row in manifest)
    tmp.replace(zip_out)
    (HERE/"local_native_files_sha256.csv").write_bytes(csv_bytes(local_files))
    (HERE/"coverage_runtime_summary.json").write_bytes(json_bytes(counts))
    (HERE/"shareable_manifest.csv").write_bytes(portable["shareable_manifest.csv"])
    (HERE/"P2_shareable.zip.sha256").write_text(f"{runner.digest(zip_out)}  {zip_out.name}\n",encoding="ascii")
    for name,data in portable.items():
        if name.startswith(("P5/","P6/")):
            dest=HERE/name
            dest.parent.mkdir(exist_ok=True)
            dest.write_bytes(data)
    print(json.dumps(counts,ensure_ascii=False,indent=2))
    print("ZIP_ENTRIES",len(portable),"ZIP_BYTES",zip_out.stat().st_size,"ZIP_SHA",runner.digest(zip_out))

if __name__=="__main__":
    main()

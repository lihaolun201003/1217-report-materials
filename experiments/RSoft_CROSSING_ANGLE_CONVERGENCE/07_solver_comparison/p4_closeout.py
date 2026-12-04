"""Close the P4 native queue and audit only pinned existing evidence."""
import argparse
import csv
from io import StringIO
import json
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

from p4_evidence import HERE, P0, P2, P1_DIR, PHASE3, ROOT, STUDY, blob, csv_rows, evidence_records, git, matches, require, sha

P1 = "0329abf1a87cae074d8155a4e7ea8a9b3c942fd0"
PLAN = "a4ce7897e00c131f89647658a4ec8a0934ed9784"
TARGETS = (5, 10, 15, 20, 30, 40, 45)
SOLE_RECOMMENDATION = "a40_g0.24"
RELATIVE = f"{STUDY}/{HERE.name}"
HISTORY = f"{PHASE3}/02_fullwave_convergence"
LEGACY_METRICS = f"{HISTORY}/native_port_metrics.csv"
P1_TABLE = f"{P1_DIR}/p1_same_grid_center_observables.csv"
P0_TABLE = f"{STUDY}/04_mesh_convergence/p0_native_observables.csv"
P1_NATIVE = ROOT.parent / "rsoft-crossing-p1" / P1_DIR / "_p1_generated/native/runs"
P0_NATIVE = ROOT.parent / "rsoft-crossing-p0-native/runs"


def design_domain(deck, fullwave):
    anchors = ("domain_min", "domain_max") if fullwave else (None, None)
    keys = ("boundary_min", "boundary_max", "boundary_min_y", "boundary_max_y", *anchors)
    numbers = [float(re.search(rf"(?m)^{key} = ([\d.+-]+)", deck)[1]) if key else None for key in keys]
    return [numbers[:2], numbers[2:4], numbers[4:]]


def bpm_rows():
    native = [r for r in evidence_records() if float(r["angle_deg"]) in TARGETS]
    for row in native:
        deck = blob(row["evidence_commit"], row["pair_evidence"]+"/design.ind").decode("ascii")
        bounds = design_domain(deck, False)
        bounds[-1] = [0, row["length_um"]]
        row.update(domain_xyz_um=bounds, mode_scope="forward scalar fundamental and summed three spatial modes",
                   monitor_plane="native BPM P2 z; P3 angle-tilt requested on same exit slice",
                   valid_backwards_channels=False)
    return native


def legacy_role(path):
    deck = blob(P0, f"{path}/design.ind")
    log = blob(P0, f"{path}/log.txt")
    run = json.loads(blob(P0, f"{path}/execution.json"))
    require(matches(deck, run["parameters"]["input_sha256"]), f"historical input hash changed: {path}")
    parent, attempt = path.rsplit("/",1)
    listing = git("ls-tree", "-r", "--name-only", P0, parent).decode().splitlines()
    complete = f"{parent}/success.json" in listing and f"{path}/out.tmn" in listing
    trace = None
    if complete:
        record = json.loads(blob(P0, f"{parent}/success.json"))
        trace = record["output_sha256"]["out.tmn"]
        require(record["attempt"] == attempt and matches(blob(P0, f"{path}/out.tmn"), trace)
                and run["success"], f"historical complete evidence differs: {path}")
    text = deck.decode("ascii")
    through = re.findall(r"(?ms)^time_monitor \d+\n.*?^end time_monitor",text)
    positions = sorted({float(re.search(r"begin.z = ([\d.+-]+)", t)[1]) for t in through
                       if "phi = 0.0000000000" in t
                       and float(re.search(r"begin.z = ([\d.+-]+)", t)[1]) > 0})
    dt = re.search(rb"FDTD Auto Time Step = ([\d.]+)",log)
    return dict(path=path, design_sha256=run["parameters"]["input_sha256"],
                log_blob_sha256=sha(log), native_monitor_sha256=trace, finished_trace_verified=complete,
                domain_xyz_um=design_domain(text, True),
                grid_um=float(re.search(r"(?m)^grid_size = ([\d.]+)",text)[1]),
                cdt_um=float(dt[1]) if dt else None, requested_p2_planes_um=positions,
                expected_p2_normal="+Z", expected_aperture_um=16,
                requested_ct_um=float(re.search(r"(?m)^fdtd_stop_time = ([\d.]+)",text)[1]))


def legacy_rows():
    provisional = [r for r in csv_rows(P0, LEGACY_METRICS) if float(r["angle_deg"]) in (15,20)]
    runs = {}
    for row in provisional:
        for role in ("pair","control"):
            path = f"{PHASE3}/{row[role]}"
            if path not in runs:
                runs[path] = legacy_role(path)
        require(min(float(row[k]) for k in ("incident_power","control_incident_power")) < .01,
                "legacy row no longer meets the rejection rule")
        # Preserve rejected-file provenance and input overlap. No rejected IL or XT enters the optics table.
    diagnostics = [dict(angle_deg=float(r["angle_deg"]), grid_um=float(r["grid_um"]),
                        p2_distance_um=float(r["port_distance_um"]), port=r["port"],
                        incident_power=float(r["incident_power"]), control_incident_power=float(r["control_incident_power"]),
                        status="invalid_incident_below_0p01", pair_path=f"{PHASE3}/{r['pair']}",
                        control_path=f"{PHASE3}/{r['control']}") for r in provisional]
    for variant in ("a20_g0.24_6eb19a9836ae_control","a30_g0.3_add2dd6acad0_control"):
        root = f"{HISTORY}/{variant}"
        design, = [p for p in git("ls-tree","-r","--name-only",P0,root).decode().splitlines()
                   if p.endswith("/design.ind")]
        path = design.rsplit("/",1)[0]
        runs[path] = legacy_role(path)
    return diagnostics, runs


def center_fullwave():
    p1_cases = json.loads(blob(P1,f"{P1_DIR}/p1_native_checkpoint.json"))["cases"]
    p0 = json.loads(blob(P0,f"{STUDY}/simulation_manifest.json"))
    combination = []
    for angle, cases, native, source, table in (
        (40,p1_cases,P1_NATIVE,P1,P1_TABLE),(45,p0["cases"],P0_NATIVE,P0,P0_TABLE),
    ):
        collection = csv_rows(source,table)
        for case in cases:
            cid = case["case_id"]
            if not cid.startswith(f"a{angle}_"):
                continue
            data = [r for r in collection if r["case_id"] == cid and float(r["distance_um"]) == 10]
            if not any(r["port"] == "P2" and r["status"] == "relative_candidate" for r in data):
                continue
            provenance = {}
            for role, rec in case["variants"].items():
                path = native / rec["evidence_path"]
                if rec.get("evidence_root") == "cpu_benchmark":
                    path = native.parent / "cpu_benchmark" / rec["evidence_path"]
                digest = rec["output_sha256"]["out.tmn"]
                checked = (path / "out.tmn").is_file()
                if checked:
                    require(sha((path/"out.tmn").read_bytes()) == digest, f"{cid} {role} native monitor hash")
                provenance[role] = dict(evidence_path=rec["evidence_path"], monitor_sha256=digest,
                    design_sha256=rec["input_sha256"], on_disk_monitor_verified=checked,
                    cdt_um=rec.get("time_step_ct_um"), native_grid=rec.get("nx_ny_nz_nt"),
                    realized_ct_um=rec.get("final_ct_um"))
            combination.append(dict(case_id=cid, angle_deg=angle, grid_um=float(cid.split("_g")[1]),
                source_commit=source, source_table=table, domain_and_ports=p0["model"],
                mode_scope="P2 native TM fundamental and separate six-vector-mode relative sum",
                role_evidence=provenance, center_rows=data))
    require({row["case_id"] for row in combination} >= {"a40_g0.24","a40_g0.18","a40_g0.12","a45_g0.10"},
            "required FullWAVE native anchors missing")
    return combination


def axial45():
    path = f"{PHASE3}/04_cross_solver_validation/same_axial_port_il.csv"
    rows = [r for r in csv_rows(P0,path) if float(r["angle_deg"]) == 45
            and float(r["distance_from_crossing_um"]) == 12
            and (float(r["fullwave_mesh_um"]),float(r["beamprop_mesh_um"])) in ((.18,.18),(.1,.125))]
    return dict(source_table=path, source_commit=P0, qualification="interpolated_one_axial_coordinate_only",
                reason="BeamPROP sample interpolated in linear power; shared realized aperture and polarization power not established",
                rows=rows)


def angle_table(beam, full, legacy, roles):
    out = []
    for angle in TARGETS:
        choices = [r for r in beam if float(r["angle_deg"]) == angle]
        b = next((r for r in choices if r["stage"] == "fine_grid_and_step"), choices[0])
        selected = min((r for r in full if r["angle_deg"] == angle),key=lambda r:r["grid_um"],default=None)
        legacy_at = [r for r in legacy if r["angle_deg"] == angle and r["port"] == "through"]
        if selected:
            status = "verified_relative_separate_port_and_modal_scope"
        elif legacy_at:
            status = "rejected_invalid_incident"
        elif angle == 30:
            status = "straight_reference_only"
        else:
            status = "no_qualified_fullwave_archive_found"
        measures = selected["center_rows"] if selected else []
        def feature(port, scope, field):
            return next((r.get(field) or None for r in measures if r["port"] == port and r["scope"] == scope),None)
        historic = ([roles[path] for path in sorted({r["pair_path"] for r in legacy_at})]
                    if legacy_at else [v for k,v in roles.items() if "/a30_" in k] if angle == 30 else [])
        settings = (selected["domain_and_ports"]["domain_xyz_um"] if selected else
                    historic[0]["domain_xyz_um"] if historic else None)
        grid = selected["grid_um"] if selected else historic[0]["grid_um"] if historic else None
        planes = selected["domain_and_ports"]["port_distances_um"] if selected else (
            sorted({z for case in historic for z in case["requested_p2_planes_um"]}) if historic else None)
        out.append(dict(angle_deg=angle, bpm_record=b["stage"], bpm_mode_definition=b["mode_scope"],
            bpm_grid_um=b["grid_um"], bpm_propagation_step_um=b["step_um"], bpm_domain_xyz_um=b["domain_xyz_um"],
            bpm_centered_p2_z_um=b["output_z_centered_um"], bpm_p2_fund_il_db=b["fund_il_db"],
            bpm_p2_three_mode_il_db=b["scalar3_il_db"], bpm_p3_status=b["fund_p3_status"],
            bpm_p3_candidate_db=b["fund_p3_candidate_db"], bpm_p3_condition_line_db=b["fund_p3_threshold_db"],
            fullwave_status=status, fullwave_case_id=selected["case_id"] if selected else None,
            fullwave_mode_definition=(selected["mode_scope"] if selected else
                "historical TM incident/through overlap only, no accepted paired modal result" if historic else None),
            fullwave_grid_um=grid, fullwave_other_known_grids_um=sorted({r["grid_um"] for r in full
                if r["angle_deg"] == angle} | {r["grid_um"] for r in historic}),
            fullwave_domain_xyz_um=settings, fullwave_requested_p2_planes_um=planes,
            fullwave_main_p2_z_um=10 if selected else None, fullwave_aperture_um=16 if settings else None,
            fullwave_p2_fund_il_db=feature("P2","fund","excess_il_db"),
            fullwave_p2_six_mode_il_db=feature("P2","guided_relative_only","excess_il_db"),
            fullwave_p3_status=feature("P3","fund","status"),
            fullwave_p3_condition_line_db=feature("P3","fund","conditional_xt_threshold_db"),
            fullwave_p3_candidate_db=feature("P3","fund","xt_candidate_db"),
            fullwave_p4_status=feature("P4","fund","status"),
            fullwave_p4_condition_line_db=feature("P4","fund","conditional_xt_threshold_db"),
            fullwave_p4_candidate_db=feature("P4","fund","xt_candidate_db"),
            qualified_cross_solver_difference_db=None,
            comparability=("same fundamental physical family; unmatched realized apertures/ports, incomplete solver convergence and no shared three-mode power"
                           if selected else "no accepted paired FullWAVE value")))
    return out


def serial_csv(rows):
    text = StringIO(newline="")
    writer = csv.DictWriter(text,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows({k:json.dumps(v,separators=(",",":")) if isinstance(v,(list,dict)) else v for k,v in r.items()} for r in rows)
    return text.getvalue().encode()


def close_queue():
    data = json.loads(blob(PLAN,f"{RELATIVE}/p4_candidate_envelope.json"))
    dispositions = []
    for row in data["fullwave_conditions"]:
        cid = row["condition_id"]
        original = row["included_in_current_denominator"]
        recommendation = cid == SOLE_RECOMMENDATION
        reason = ("only if a future separately approved test requires resolving the 40 degree physical-plane mismatch"
                  if recommendation else "archive-only reduction supersedes new long-domain work")
        closeout = ("recommendation_only" if recommendation else "cancelled_no_dispatch") if (
            original or row["scope"].startswith("conditional_")) else "historical_superseded"
        row.update(closeout_disposition=closeout, auto_dispatch=False)
        if original:
            dispositions.append(dict(condition_id=cid, angle_deg=row["angle_deg"], grid_um=row["grid_um"],
                previous_scope=row["scope"], disposition=closeout, dispatchable=False, reason=reason,
                prior_control_deck_sha256=row["current_plan_sha256"]["control"],
                prior_pair_deck_sha256=row["current_plan_sha256"]["pair"]))
    for job in data["jobs"]:
        if job["native_variants_to_dispatch"]:
            job["previous_dispatch_state"] = job["dispatch_state"]
            job["dispatch_state"] = ("recommendation_only" if job["job_id"].startswith(
                f"fw_long_{SOLE_RECOMMENDATION}_") else "cancelled_no_dispatch")
            job["native_variants_to_dispatch"] = 0
        job["auto_dispatch"] = False
    data.update(dispatch_closed=True, current_fullwave_pair_denominator=0, native_candidates_by_state={},
                closeout=dict(prior_fullwave_pair_denominator=97, cancelled=96, recommendation_only=1,
                              automatic_native_variants=0, native_solutions_added=0, source_plan_commit=PLAN,
                              legacy_reader_flag="included_in_current_denominator preserves the old scope label only"))
    require(len(dispositions)==97 and sum(r["disposition"]=="recommendation_only" for r in dispositions)==1
            and not any(j["native_variants_to_dispatch"] or j["auto_dispatch"] for j in data["jobs"]), "closure coverage mismatch")
    return dispositions,data


def pack_json(data):
    return (json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+"\n").encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write the closed coordinator view and read-only audit outputs")
    args = parser.parse_args()
    bpm = bpm_rows()
    full = center_fullwave()
    legacy, roles = legacy_rows()
    angles = angle_table(bpm,full,legacy,roles)
    disp,envelope = close_queue()
    require(len(angles)==7 and {r["angle_deg"] for r in angles if r["fullwave_p2_fund_il_db"] is not None}=={40,45},
            "audit coverage changed")
    data = dict(pins=dict(p0=P0,p1=P1,p2=P2,previous_p4_plan=PLAN),
                exact_turn_angle_count=7, exact_angle_beamprop_archive_count=7,
                exact_angle_fullwave_qualified_relative_count=2, aligned_cross_solver_accepted_count=0,
                all_native_dispatch_disabled=True, beamprop=bpm, fullwave_native_center=full,
                historical_fullwave_rejection_rows=legacy, historical_fullwave_attempts=roles,
                historical_45_axial_diagnostic=axial45())
    files = {"p4_final_angle_audit.csv":serial_csv(angles),"p4_final_evidence.json":pack_json(data),
             "p4_long_domain_disposition.csv":serial_csv(disp),"p4_candidate_envelope.json": pack_json(envelope)}
    for name, payload in files.items():
        path = HERE/name
        if args.write:
            with NamedTemporaryFile(dir=HERE, prefix=".p4-closeout-", delete=False) as temp:
                temp.write(payload)
            Path(temp.name).replace(path)
        else:
            require(path.read_bytes().replace(b"\r\n",b"\n")==payload,f"closeout differs: {name}")
    print("Verified 7 audited angles, 97 dispositions, zero automatic native dispatches")


if __name__ == "__main__":
    main()

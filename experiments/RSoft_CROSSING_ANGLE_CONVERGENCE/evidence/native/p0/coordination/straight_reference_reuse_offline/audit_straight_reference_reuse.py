"""Read-only source audit. Outputs go only into the new local pilot directory."""
from collections import Counter
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

worktree, native, history, p1, install, dest = map(Path, sys.argv[1:])
relative = Path("experiments/RSoft_CROSSING_ANGLE_CONVERGENCE")
study = worktree / relative
sys.path[:0] = [str(study / "04_mesh_convergence"), str(p1 / relative / "03_fullwave_angle_sweep")]
import p0_run as p0
import p1_scope as scope
from p1_prep import audit_variant

manifest = p0.read_json(study / "simulation_manifest.json")
fingerprint = manifest["input_fingerprint"]
cases = {row["case_id"]: row for row in manifest["cases"]}
fields = history / "00_baseline_audit/orthogonal_reference_fields"
assert p0.parameters(install, {f.name: f.read_bytes() for f in fields.glob("mode_*")}) == fingerprint
anchors = (45, 60, 75, 90)
grid = .18


def read_native(folder):
    with (folder / "out.tmn").open(encoding="ascii") as handle:
        indexes, masks, ids = [[int(x) for x in next(handle).split(":", 1)[1].split()] for _ in range(3)]
        columns = np.loadtxt(handle, ndmin=2)
    assert len(indexes) == len(masks) == len(ids) == columns.shape[1]-1
    assert len(set(ids)) == len(ids) and len(set(indexes)) == len(indexes)
    assert np.isfinite(columns).all() and (np.diff(columns[:, 0]) > 0).all()
    return columns[:, 0], list(zip(indexes, masks, ids)), columns[:, 1:]


def reduce(time, columns, mapping):
    output = {}
    for k, m in enumerate(mapping):
        idx, mask, _ = m
        raw = columns[:, k]
        values = raw**2
        if mask == 128:
            values *= np.sign(raw)
        windows = [(time >= a*time[-1]) & (time < b*time[-1]) for a, b in ((.65,.82),(.82,1.001))]
        early, tail = (float(np.mean(values[selected])) for selected in windows)
        output[idx, mask] = tail, abs(early-tail), early
    return output


def split(deck):
    matches = list(re.finditer(rb"(?m)^time_monitor (\d+)\n([\s\S]*?\nend time_monitor)(?=\n)", deck))
    blocks = {int(match[1]): match[2] for match in matches}
    prefix = deck[:matches[0].start()]
    assert len(blocks) == len(matches)
    assert rebuild(prefix, blocks) == deck
    return prefix, blocks


def rebuild(prefix, blocks):
    return prefix + b"\n\n".join(b"time_monitor %d\n%s" % (i, b) for i, b in blocks.items()) + b"\n"


def attributes(body):
    fields = {}
    for line in body.decode("ascii").splitlines()[:-1]:
        name, value = line.strip().split(" = ", 1)
        assert name not in fields
        fields[name] = value
    return fields


def roots_for(info):
    root = info.get("evidence_root", info["source"])
    return {"strict_history": history / "02_fullwave_convergence",
            "cpu_benchmark": native / "cpu_benchmark", "new_native": native / "runs"}[root]


def archived(angle, mesh, role):
    info = cases[f"a{angle}_g{mesh:.2f}"]["variants"][role]
    folder = roots_for(info) / info["evidence_path"]
    expected = p0.design_for(angle, mesh, role == "pair")
    assert (folder / "design.ind").read_bytes() == expected
    data, timings = audit_variant(roots_for(info), info, {"input_sha256": p0.signature(expected)}, fingerprint)
    meta = p0.read_json(folder / "execution.json")
    return folder, info, data, timings, meta


baseline = {}
mesh_checks = []
for mesh in (.25, .24, .20, .18, .15, .12, .10):
    baselines = {}
    for angle in anchors:
        folder, info, values, timings, meta = archived(angle, mesh, "control")
        header, blocks = split((folder / "design.ind").read_bytes())
        time, layout, data = read_native(folder)
        assert len(layout) == 60 and set(entry[2] for entry in layout) == set(blocks)
        assert all(int(attributes(blocks[cidx])["monitoroutputmask"]) == mask for _, mask, cidx in layout)
        assert reduce(time, data, layout) == values
        baselines[angle] = dict(folder=folder, info=info, header=header, blocks=blocks, time=time, layout=layout,
                                data=data, values=values, timings=timings, meta=meta)
    a45 = baselines[45]
    same = set.intersection(*(set(row["blocks"]) for row in baselines.values()))
    common = [id_ for id_ in sorted(same) if all(row["blocks"][id_] == a45["blocks"][id_]
                                                for row in baselines.values())]
    assert len(common) == 36 and all(row["header"] == a45["header"] for row in baselines.values())
    same_time = all(np.array_equal(row["time"], a45["time"]) for row in baselines.values())
    assert same_time
    max_delta = max(float(np.max(np.abs(row["data"][:, id_-2]-a45["data"][:, id_-2])))
                    for id_ in common for row in baselines.values())
    p3_power = {a: row["values"][(13,1024)][0]/row["values"][(19,1024)][0] for a,row in baselines.items()}
    through_equal = all(row["values"][(i,1024)] == a45["values"][(i,1024)]
                        for i in (1,11,21) for row in baselines.values())
    assert through_equal
    mesh_checks.append(dict(grid_um=mesh, common_monitor_count=len(common),
                            common_columns_max_abs_amplitude_difference=max_delta,
                            through_fund_three_planes_exact=through_equal, time_axis_exact=same_time,
                            p3_center_tail_background_normalized=p3_power,
                            p3_center_background_span_db=10*math.log10(max(p3_power.values())/min(p3_power.values()))))
    if mesh == grid:
        baseline = baselines

first, second = baseline[45], baseline[90]
merged = dict(first["blocks"])
index_map = {45: dict(zip(first["blocks"], first["blocks"])), 90: {}}
by_body = {body:i for i,body in merged.items()}
assert len(by_body) == len(merged)
for original, body in second["blocks"].items():
    if body not in by_body:
        allocated = max(merged)+1
        merged[allocated] = body
        by_body[body] = allocated
    index_map[90][original] = by_body[body]
assert len(merged) == 84 and list(merged) == list(range(2,86))
assert all(len(set(mapping.values())) == len(mapping) == 60 for mapping in index_map.values())

deck = rebuild(first["header"], merged)
prefix, check = split(deck)
assert prefix == first["header"] == second["header"] and check == merged
for angle, row in baseline.items():
    changes = {}
    for cid, old in first["blocks"].items():
        for name, value in attributes(old).items():
            if attributes(row["blocks"][cid])[name] != value:
                changes.setdefault(cid, []).append(name)
    assert all(set(values) <= {"begin.x","begin.z","phi"} for values in changes.values())
    row["different_monitor_fields_vs_45"] = changes

# Scan the current admitted P1 set and all directly applicable native caches. No scheduler writes.
snapshot_start = datetime.now(timezone.utc).isoformat()
check_path = scope.HERE / "p1_native_checkpoint.json"
checkpoint_hash_before = p0.rs.digest(check_path)
inventory = [r for r in scope.p1_inventory(scope.native_processes()) if r["grid_um"] == "0.18" and r["scope"] == "current"]
assert len(inventory) == 61
p3_tree = worktree.parent / "rsoft-crossing-p3" / relative
p3_envelope = p3_tree / "06_boundary_time_port_controls/p3_coordinator_envelope.json"
p3_native = p3_tree / p0.read_json(p3_envelope)["native_root_from_study"]
additional_roots = {"p0_cpu_cache": native/"cpu_benchmark", "phase4_archive": history.parent/"RSoft_OPTICAL_VALIDATION_PHASE4"/"02_crossing_crosstalk",
                    "p3_native": p3_native}
secondary = {}
target_input_hashes = {p0.signature(p0.design_for(float(row["angle_deg"]),grid,role=="pair"))
                       for row in inventory for role in ("control","pair")}
for label, root in additional_roots.items():
    for marker in root.rglob("success.json"):
        claim = p0.read_json(marker)
        folder = marker.parent / claim["attempt"]
        meta = p0.read_json(folder/"execution.json")
        sha = meta["parameters"].get("input_sha256")
        if sha in target_input_hashes and meta["parameters"] == dict(fingerprint,input_sha256=sha):
            secondary.setdefault(sha, []).append((label,root,folder,claim,meta))

results = []
for row in inventory:
    cid, angle = row["case_id"], float(row["angle_deg"])
    header, blocks = split(p0.design_for(angle, grid, False))
    assert header == first["header"] and list(blocks) == list(first["blocks"])
    side_ids = {slot for slot in first["blocks"] if first["blocks"][slot] != second["blocks"][slot]}
    changed = {slot for slot in blocks if blocks[slot] != first["blocks"][slot]}
    assert changed == (side_ids if angle != 45 else set())
    for slot in changed:
        reference = attributes(first["blocks"][slot])
        trial = attributes(blocks[slot])
        assert reference.keys() == trial.keys()
        assert {k for k in trial if trial[k] != reference[k]} <= {"begin.x", "begin.z", "phi"}
    found = {}
    for role in ("control","pair"):
        sha = p0.signature(p0.design_for(angle, grid, role == "pair"))
        expected = dict(fingerprint,input_sha256=sha)
        for label, root, name in (("p1_native",scope.P1_NATIVE/"runs",cid+"_"+role),
                                 ("p0_native",native/"runs",cid+"_"+role),
                                 ("phase3_history",history/"02_fullwave_convergence",p0.legacy_name(angle,grid,role))):
            folder, item = p0.native_state(root,name,label,expected)
            if folder is not None:
                break
        if folder is None and sha in secondary:
            label, root, folder, claim, meta = secondary[sha][0]
            item = dict(evidence_path=folder.relative_to(root).as_posix(), input_sha256=sha,
                        output_sha256=claim["output_sha256"], execution_seconds=meta.get("time_s"))
        if folder is not None:
            _, details = p0.validate_trace(folder)
            audit_variant(root, dict(item, **details), {"input_sha256":sha}, fingerprint)
            found[role] = dict(root=label, path=folder.relative_to(root).as_posix(),
                               input_sha256=sha, tmn_sha256=item["output_sha256"]["out.tmn"],
                               native_execution_seconds=item.get("execution_seconds"))
    results.append(dict(case_id=cid, inventory_status=row["status"], checkpoint_status=row["archived_status"],
                        verified_native=found, missing_control="control" not in found))
checkpoint_hash_after = p0.rs.digest(check_path)
counts = Counter((r["checkpoint_status"],"control" in r["verified_native"],"pair" in r["verified_native"]) for r in results)

# Offline fixture: take the exact common columns once and keep every angle-specific column separately.
# This recombines existing samples for extractor validation without manufacturing a solver file.
fixture = {}
mapping_rows = []
for angle in (45,90):
    row = baseline[angle]
    for col,(ni,mask,object_id) in enumerate(row["layout"]):
        merged_id=index_map[angle][object_id]
        native_key = ni, mask
        raw = row["data"][:,col]
        if merged_id in fixture:
            assert np.array_equal(fixture[merged_id],raw)
        else:
            fixture[merged_id]=raw
        attrs=attributes(merged[merged_id])
        assert merged[merged_id]==row["blocks"][object_id] and int(attrs["monitoroutputmask"])==mask
        category = ["P2","P3","P4","reflection","incident"][col%10//2] if col<30 else [
            "P2","P3","P4","incident","reflection"][((col-30)//6)]
        plane = (8,10,12)[col//10] if col<30 else 10
        mapping_rows.append(dict(angle_deg=angle, original_native_monitor_ordinal=ni, mask=mask,
           original_deck_component_index=object_id, merged_deck_component_index=merged_id,
           predicted_merged_native_monitor_ordinal=merged_id-1, port=category, plane_distance_um=plane,
           mode_ordinal=(col-30)%6 if col>=30 else 0 if mask==1024 else None, fields=attrs))
assert len(fixture)==84 and len(mapping_rows)==120
# Exercise lookup by component index rather than private assumptions about column order.
permuted_ids = list(reversed(merged))
permuted = np.column_stack([fixture[id_] for id_ in permuted_ids])
mask_by_cid = {id_:int(attributes(body)["monitoroutputmask"]) for id_,body in merged.items()}
reader_lookup = {(id_,mask_by_cid[id_]):col for col,id_ in enumerate(permuted_ids)}
optical_replay = {}
for a in (45,90):
    row = baseline[a]
    view = [record for record in mapping_rows if record["angle_deg"] == a]
    columns = [reader_lookup[(r["merged_deck_component_index"],r["mask"])] for r in view]
    restored = permuted[:,columns]
    assert np.array_equal(row["data"],restored)
    control = reduce(row["time"],restored,row["layout"])
    assert control==row["values"]
    _, _, crossing, _, _ = archived(a,grid,"pair")
    measured = p0.optical_results(crossing,row["values"])
    reproduced = p0.optical_results(crossing,control)
    assert reproduced == measured
    optical_replay[a]=dict(exact_samples=True, original_records_equal=len(reproduced), results=reproduced)

baseline_report = {}
for a in (45,90):
    row=baseline[a]
    info=row["info"]
    log=(row["folder"]/"log.txt").read_text(errors="replace")
    numeric=[float(x) for x in re.findall(r"FDTD estimated monitor memory usage: ([\d.]+) MB",log)]
    baseline_report[a]=dict(deck_sha256=info["input_sha256"], out_tmn_sha256=info["output_sha256"]["out.tmn"],
        relative_attempt_path=row["folder"].relative_to(native).as_posix(),
        native_seconds=info["execution_seconds"], peak_job_commit_bytes=info["job_peak_commit_bytes"],
        sampled_rank_rss_bytes=info["sampled_rank_rss_bytes"], samples=len(row["time"]),
        out_tmn_bytes=(row["folder"]/"out.tmn").stat().st_size,
        observed_monitor_memory_estimate_mb=max(numeric), timing=row["timings"],
        execution_affinity=row["meta"]["logical_cpu_affinity"],
        different_monitor_fields_vs_45=row["different_monitor_fields_vs_45"])
assert baseline_report[45]["timing"]["time_step_ct_um"]==baseline_report[90]["timing"]["time_step_ct_um"]==.081875
for key in ("final_ct_um","nx_ny_nz_nt","reported_rank_nx"):
    assert baseline_report[45]["timing"][key] == baseline_report[90]["timing"][key]
coarse_lock=p0.read_json(scope.HERE/"p1_config_lock.json")["dispatch_profile"]
reserve=.21
base_job=max(coarse_lock["p0_peak_commit_bytes_by_grid"]["0.18"],130*math.ceil(40/grid)**2*math.ceil(12/grid)+420*2**20)
extra=math.ceil(24/60*max(x["observed_monitor_memory_estimate_mb"] for x in baseline_report.values())*2**20)
import psutil
physical=psutil.virtual_memory().total
pending=sum(r["missing_control"] for r in results)
report=dict(snapshot_utc=snapshot_start, checkpoint_sha256_before=checkpoint_hash_before,
    checkpoint_sha256_after=checkpoint_hash_after, checkpoint_stable=checkpoint_hash_before==checkpoint_hash_after,
    decision=dict(integrated_reuse="NO_GO", offline_template="GO", native_pilot="P1_DECIDES_IN_ISOLATION",
                  limitations=["84 simultaneous monitors not established by reviewed native examples",
                               "actual merged numerical or memory results not measured",
                               "production P1 extractor requires exact canonical 60-column native layout"]),
    pilot=dict(deck_sha256=p0.signature(deck), common_monitor_count=36, monitor_count=84,
               canonical_field_prefix=first["header"].decode("ascii"),
               reference_file_hashes=fingerprint["auxiliary_sha256"], native_solver_fingerprint=fingerprint,
               observed_control_baseline=baseline_report, replay_fixture_results=optical_replay),
    archived_same_grid_checks=mesh_checks,
    current_p1_g0p18=dict(target=len(results),
                         generated_decks_verified_nonmonitor_identical=len(results),
                         missing_strict_control=pending,
                         strict_controls_available=len(results)-pending,
                         checkpoint_verified=sum(x["checkpoint_status"] in scope.PINNED_COMPLETE for x in results),
                         count_detail=[dict(checkpoint_status=k[0], control=k[1], pair=k[2], cases=v) for k,v in sorted(counts.items())],
                         explicit_result_snapshot=results,
                         semantics="current admitted 2.5-degree and integer-degree union; no historical superseded jobs"),
    resource_planning=dict(p1_original_single_variant_estimate_bytes=base_job,
        pilot_monitor_increment_heuristic_bytes=extra, pilot_commit_planning_floor_bytes=base_job+extra,
        pilot_physical_planning_floor_bytes=math.ceil(base_job+extra+reserve*physical),
        physical_reserve_fraction=reserve, disk_min_bytes=coarse_lock["disk_free_min_bytes"],
        paired_control_baseline_native_seconds=sum(b["native_seconds"] for b in baseline_report.values()),
        best_two_angle_batch_reference_runs_avoided_after_validation=pending//2,
        planning_note="the coexisting 45/90 anchors are already valid; their pilot itself avoids zero runs. Pairing later candidates is conditional on native validation and performance payback."))
dest.mkdir(exist_ok=True)
(dest/"pilot_45_90_g0.18.ind").write_bytes(deck)
(dest/"monitor_mapping.json").write_text(json.dumps(mapping_rows,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
(dest/"offline_audit.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
print(json.dumps(dict(decision=report["decision"], checkpoint_stable=report["checkpoint_stable"],
    current={k:v for k,v in report["current_p1_g0p18"].items() if k!="explicit_result_snapshot"},
    two_angle_data={a:{k:b[k] for k in ("native_seconds","peak_job_commit_bytes","out_tmn_bytes","samples")} for a,b in baseline_report.items()},
    archived_mesh_checks=mesh_checks, resources=report["resource_planning"]),indent=2))


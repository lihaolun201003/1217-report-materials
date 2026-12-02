"""Reconcile the Phase 5 run ledgers and build portable evidence indexes."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from io import StringIO
from pathlib import Path

PHASE = Path(__file__).resolve().parents[1]
if os.name == "nt" and not str(PHASE).startswith("\\\\?\\"):
    PHASE = Path("\\\\?\\" + str(PHASE))
SHA = re.compile(r"[0-9a-f]{64}\Z")
ATTEMPT = re.compile(r"attempt-\d+\Z")
HISTORY = re.compile(r"(?P<relative>(?:[\w.+()-]+/)+attempt-\d+)(?:/.*)?\Z")
CACHE_STATES = {"cached", "cache_hit", "reused"}
FIELDS = {".dat", ".fld", ".fem", ".fst", ".fdf", ".fsd", ".saf", ".msh", ".pdr"}
SOLVERS = {
    "bsimw32.exe": "BeamPROP",
    "femsim.exe": "FemSIM",
    "fullwave.exe": "FullWAVE",
    "bpm": "BeamPROP",
    "fw": "FullWAVE",
}

# Each series retains its own canonical results, validation, and interpretation.
STUDIES = {
    "A": ("00_audit", "OPTICAL_AUDIT_REPORT.md", "database_evidence.json geometry_evidence.json", "EXPERIMENT_PRIORITY.json REAL_GEOMETRY_REQUIREMENTS.csv MISSING_EXPERIMENTS.csv", "audit_complete", "Route inventory, historical only; local and 3D coverage handled per route."),
    "B": ("B_planar_single_arc", "B_STAGE_SUMMARY.md", "B_coverage_and_validation.json native_field_checks.json", "planar_single_arc_loss.csv paired_convergence.csv native_oblique_straight_calibration.json historical_inputs_audit.json", "conditional_scalar_candidates", "Geometry-controlled scalar evidence; complete arc loss and calibrated oblique launch remain open."),
    "C": ("C_planar_composite_arc", "PLANAR_COMPOSITE_ARC_REPORT.md", "h50_scalar_rotation.json", "planar_composite_arc_loss.csv traditional_vs_composite_optical_comparison.csv planar_structure_geometry.json", "conditional_scalar_candidates", "Matched scalar cases and unresolved large-angle and vector terms."),
    "D": ("D_curvature_transition", "CURVATURE_TRANSITION_REPORT.md", "D_independent_verification.json D_validation_summary.json", "curvature_mode_properties.csv curvature_transition_overlap.csv curvature_convergence.csv bend_higher_search_comparison.csv modal_transition_matrices/E_HANDOFF.json modal_transition_matrices/sha256_index.json", "partial_port_projection", "Complex port projections, partial mode bases, missing reflected and radiated power."),
    "E": ("E_mode_evolution", "MODE_EVOLUTION_AND_RECOUPLING_REPORT.md", "E_verification.json planar_scalar_replay_verification.json", "native_gap_outputs.csv native_history_endpoints.csv native_history_along_path.csv native_straight_mixed_beat.csv gap_mechanism_comparison.csv source_hashes.json F_HANDOFF.json", "verified_scoped_mechanisms", "Conditional mode conversion and recoupling; launch-dependent and phase-limited."),
    "F": ("F_s_bend_extension", "S_BEND_DATABASE_EXTENSION_REPORT.md", "F_verification.json independent_endpoint_fit.csv", "coverage_matrix.csv off_grid_raw_power.csv off_grid_validation.csv frozen_A_raw_power.csv interpolation_leave_one_out.csv G_HANDOFF.json", "discrete_controls_only", "Inherited A nodes remain scoped; continuous interpolation failed leave-one-out controls."),
    "G": ("G_fullwave_power_normalization", "FULLWAVE_POWER_NORMALIZATION_REPORT.md", "G_verification.json state_probe.json", "absolute_power_calibration.csv closed_surface_power_balance.csv modal_gram_audit.csv yee_sampling_diagnostics.json", "absolute_calibration_missing", "Raw net flux and conditional derived diagnostics; absolute directional mode power withheld."),
    "H": ("H_crossing_loss_convergence", "CROSSING_LOSS_CONVERGENCE_REPORT.md", "H_verification.json independent_recalculation.csv independent_trace_verification.csv", "crossing_loss_final_v2.csv convergence_checks.csv native_paired_power.csv raw_data_index.csv historical_configuration_evidence.csv off_grid_validation.csv I_HANDOFF.json", "six_new_local_A_rows", "Isolated true-normal coplanar line crossing; only matched scalar observables and tested angles."),
    "I": ("I_directional_crossing_crosstalk", "DIRECTIONAL_CROSSING_CROSSTALK_REPORT.md", "I_verification.json postprocess_verification.json", "crossing_crosstalk_final_v2.csv directional_calibration.csv native_port_observables.csv historical_original_port_recalculation.csv g4_coverage_vs_frozen.json J_HANDOFF.json", "absolute_directional_xt_missing", "Relative directional observables and conditional lines; absolute forward/reverse powers withheld."),
    "J": ("J_real_geometry_crossing", "REAL_GEOMETRY_CROSSING_REPORT.md", "J_verification.json independent_model_validation.csv field_checks_j.json", "real_crossing_database_v2.csv curvature_effect_validation.csv geometry_inventory.csv native_trace_sha256.csv K_HANDOFF.json", "discrete_real_geometry_candidates", "Local real geometry paired-control results, numerically and modal-launch limited."),
    "K": ("K_multiple_crossing", "MULTIPLE_CROSSING_INTERACTION_REPORT.md", "K_verification.json numerical_sensitivity.csv", "joint_comparison.csv optical_coverage.csv power_columns.csv native_endpoints.csv geometry_coverage.csv post_crossing_arc.csv incoherent_screen.json L_HANDOFF.json", "scoped_joint_candidates", "Scenario-dependent joint differences and incomplete network and directional powers."),
    "L": ("L_interlayer_proximity", "INTERLAYER_AND_PROXIMITY_REPORT.md", "L_verification.json source_audit.json geometry/verification.json", "parallel_coupling_v2.csv vertical_crossing_coupling.csv transition_neighbour_coupling.csv multi_neighbour_coupling.csv board_proximity_events.csv M_HANDOFF.json", "scoped_proximity_candidates", "Native conditional splitting, scalar proxies and unresolved 50 um splitting."),
    "M": ("M_single_channel_budget", "SINGLE_CHANNEL_LOSS_MODEL_REPORT.md", "M_verification.json source_manifest.json", "board_per_route_loss_v2.csv route_component_intervals.csv loss_component_coverage.csv loss_uncertainty_budget.csv engineering_diagnostics.csv N_HANDOFF.json", "partial_channel_budget", "Known terms and row-level masks; full budgets withheld on missing terms."),
    "N": ("N_incoherent_multimode_network", "INCOHERENT_MULTIMODE_NETWORK_REPORT.md", "N_verification.json network_validation_cases/closeout_checks.json", "board_multistage_crosstalk.csv board_power_transfer_matrix.npz network_validity_mask.npz O_HANDOFF.json", "partial_incoherent_network", "Explicit network support masks; physical complete multistage values withheld."),
    "O": ("O_coherent_scattering_network", "COHERENT_SCATTERING_NETWORK_REPORT.md", "O_verification.json O_closeout.json O_local_validation.json", "D_basis_alignment.json D_projection_audit.json K_scalar_phase_candidates.json P_Q_HANDOFF.json", "local_phase_candidates", "Local phase checks; full physical S matrix and coherent board values unavailable."),
    "P": ("P_material_fabrication_sensitivity", "MATERIAL_AND_FABRICATION_SENSITIVITY_REPORT.md", "P_verification.json independent_modes_verification.json bend_layer_verification.json geometry_verification.json profile_verification.json propagation_verification.json", "modal_raw.csv modal_sensitivity.csv bend_layer_femsim_raw.csv bend_layer_femsim_summary.csv geometry_sensitivity.csv profile_summary.csv layer_decay_summary.csv layer_proxy_summary.csv propagation_summary.csv propagation_per_route.csv Q_HANDOFF.json", "nominal_sensitivity_and_proxies", "Controlled one-factor modeled sensitivities and scoped proxies; measurement inputs absent."),
    "Q": ("", "MASTER_RESEARCH_REPORT.md", "", "", "board_evaluation_and_interface", "Separate real-route coverage, local candidates, and incomplete physical board metrics."),
}


@dataclass(frozen=True)
class Event:
    stage: str
    case: str
    key: str
    attempt: str
    status: str
    utc: str
    source: str
    line: int


def relative(path):
    return path.relative_to(PHASE).as_posix()


def tree(path):
    """Enumerate regular files only, using an extended-length root on Windows."""
    return sorted(file for file in path.rglob("*") if file.is_file())


def digest(path):
    hash_value = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            hash_value.update(block)
    return hash_value.hexdigest()


def js(path):
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8-sig"))
    return {}


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def first(mapping, *keys):
    for key in keys:
        if mapping.get(key) is not None:
            return mapping[key]
    return ""


def read_events():
    # Use the global append ledger once. L and O record mirrored entries locally.
    root = PHASE / "execution_index.csv"
    events = [
        Event(row["stage"], row["job"], row["input_key"],
              row["detail"].replace("\\", "/") if row["status"] == "case_completed" else row["attempt"],
              row["status"], row["utc"], relative(root), line)
        for line, row in enumerate(read_rows(root), 2)
        if row.get("stage") in STUDIES
    ]
    for letter, stage_dir, filename in (
        ("P", STUDIES["P"][0], "execution_index.csv"),
    ):
        path = PHASE / stage_dir / filename
        events.extend(
            Event(letter, row["case_id"], row["key"],
                  Path(row["attempt_path"]).name, row["status"], "",
                  relative(path), line)
            for line, row in enumerate(read_rows(path), 2)
        )
    return events


def archive_solver(stage, case, receipt, process):
    if stage == "L" and case.get("executable_sha256") == (
        "161d6c065e3c3ba0d2185f7a20cded42e2cd0cd278b06c14d88a166dd2ec27b3"
    ):
        return "FemSIM"
    solvers = {"B": "BeamPROP", "D": "FemSIM", "E": "BeamPROP", "F": "BeamPROP",
               "G": "FullWAVE", "J": "BeamPROP", "K": "BeamPROP", "P": "FemSIM"}
    if stage in solvers:
        return solvers[stage]
    identity = first(case, "solver", "version") or first(process, "exe") or first(receipt, "solver")
    name = str(identity).replace("\\", "/").split("/")[-1]
    if name.lower() in SOLVERS:
        return SOLVERS[name.lower()]
    for value in set(SOLVERS.values()):
        if value.lower() in name.lower():
            return value
    raise ValueError(f"Unknown solver for stage {stage}: {name}")


def checksums(mapping, *keys):
    result = {}
    for key in keys:
        for name, record in (mapping.get(key) or {}).items():
            value = record.get("sha256") if isinstance(record, dict) else record
            if isinstance(value, str) and SHA.fullmatch(value) and "/" not in name and "\\" not in name:
                result[name] = value
    return result


def artifact_rows(stage, work, expected, verify_fields):
    for file in sorted(work.iterdir()):
        if not file.is_file():
            continue
        value = expected.get(file.name)
        category = "recorded_native_sha256"
        suffix = file.suffix.lower()
        native_field = suffix in FIELDS or re.fullmatch(r"\.m\d{2}", suffix)
        if verify_fields or value is None or not native_field:
            observed = digest(file)
            if value is not None and observed != value:
                raise ValueError(f"Hash mismatch: {relative(file)}")
            value = observed
            category = "observed_sha256"
        yield {
            "stage": stage,
            "attempt_path": relative(work),
            "path": relative(file),
            "bytes": file.stat().st_size,
            "sha256": value,
            "method": category,
        }


def reconsidered(stage, work, result):
    name, truth, field = {
        "J": ("validation_recheck.json", "success", "previous_result_sha256"),
        "L": ("post_validation.json", "usable", "initial_result_sha256"),
    }.get(stage, ("", "", ""))
    if not name:
        return None
    file = work / name
    current = js(file)
    if current.get(truth) is True and current[field] == digest(result):
        return file
    if current:
        raise ValueError(f"Adjudication does not match the original receipt: {relative(file)}")
    return None


def native_archive(events, verify_fields, index_files=True):
    indexed = defaultdict(list)
    for event in events:
        indexed[(event.stage, event.attempt)].append(event)
    native = []
    files = []
    launch_ids = set()
    for stage in "BDEFGHIJKLP":
        stage_root = PHASE / STUDIES[stage][0]
        native_root = stage_root / ("fem" if stage == "L" else "native")
        worklist = [path for path in native_root.rglob("attempt-*")
                    if ATTEMPT.fullmatch(path.name) and path.is_dir() and any(path.iterdir())]
        if stage == "B":
            worklist.extend(path.parent for path in (stage_root / "native_smoke").rglob("result.json"))
        accepted_e = set()
        if stage == "E":
            accepted_e = {(stage_root / item["path"].replace("\\", "/")).as_posix()
                          for item in js(stage_root / "native_queue_summary.json")["results"]}
        for work in sorted(worklist):
            attempt = work.name
            process_file = work / "process.json"
            exec_file = work / "execution.json"
            result_file = work / "result.json"
            case_file = work / "case.json"
            log = work / "log.txt"
            process = js(process_file)
            execution = js(exec_file)
            result = js(result_file)
            case = js(case_file)
            marker = js(work.parent / "success.json")
            key = (first(case, "key", "input_key") or first(execution, "key")
                   or first(execution.get("metadata", {}), "key", "input_key")
                   or first(marker, "key"))
            matching = [event for event in indexed[stage, attempt] if event.status == "started"
                        and (not key or event.key == key)
                        and (not event.key or work.parent.name.startswith(event.key[:16]))]
            launch_event = matching[0] if matching else None
            if not key and launch_event:
                key = launch_event.key
            if stage == "B" and "native_smoke" in work.parts:
                key = result["input_sha256"]
            if stage == "D" and not execution and not process and not result:
                # The native scheduler writes the receipt before starting the process.
                # A logged Windows path failure leaves only design.ind in this attempt folder.
                if {file.name for file in work.iterdir() if file.is_file()} != {"design.ind"}:
                    raise ValueError(f"Indeterminate D preparation: {relative(work)}")
                if index_files:
                    files.extend(artifact_rows(stage, work, {}, verify_fields))
                continue
            if not key:
                raise ValueError(f"No input identity: {relative(work)}")
            start_id = (stage, key, attempt)
            if start_id in launch_ids:
                raise ValueError(f"Duplicate launch identity: {start_id}")
            launch_ids.add(start_id)
            case_name = (launch_event.case if launch_event else
                         work.parent.parent.name if stage == "P" else "official_beamprop_smoke")
            revised = reconsidered(stage, work, result_file)
            log_data = log.read_bytes() if log.is_file() else b""
            femsim_completed = (stage == "P" and marker.get("attempt") == attempt
                                and execution.get("status") == "qualified_output"
                                and execution.get("return_code") is not None
                                and re.search(rb"(?m)^fem sim\s*=\s*[\d.]+ sec", log_data)
                                and all((work / name).is_file() and (work / name).stat().st_size
                                        for name in ("out.nef", "out.dataindex")))
            log_completed = b"Actual Computation Time" in log_data or femsim_completed
            pid = first(process, "pid") or first(execution, "pid", "solver_pid")
            raw_status = first(result, "status") or first(execution, "status")
            if not raw_status:
                raw_status = "success" if result.get("success") else (
                    "failed" if "success" in result else "completed" if pid else "")
            code = first(result, "return_code", "native_returncode", "exit_code")
            if code == "":
                code = first(execution, "return_code", "exit_code")
            if stage == "E" and not execution and log_completed:
                status = "interrupted_receipt_after_native_completion"
            elif stage == "E" and work.as_posix() not in accepted_e:
                status = "superseded_or_failed_scientific_gate"
            elif revised:
                status = "usable_requalified"
            elif result and (result.get("success") is False or result.get("usable") is False):
                status = "failed"
            elif result.get("interrupted"):
                status = "interrupted_native"
            elif execution or result:
                status = "usable"
            else:
                status = "indeterminate"
            start_proof = process_file if process else exec_file if pid else log if log_completed else None
            if stage == "B" and "native_smoke" in work.parts:
                start_proof = result_file
                raw_status = "validated_official_fixture"
            if start_proof is None:
                status = "indeterminate"
            receipt = next((path for path in (revised, result_file, exec_file, log)
                            if path and path.is_file()), None)
            raw = result_file if result else exec_file if execution else log
            native.append({
                "stage": stage,
                "solver": archive_solver(stage, case, execution, process),
                "case": case_name,
                "input_key": key,
                "attempt": attempt,
                "started_utc": launch_event.utc if launch_event else first(execution, "started_utc", "utc_start"),
                "path": relative(work),
                "original_state": raw_status,
                "final_state": status,
                "return_code": code,
                "launch_proof": relative(start_proof) if start_proof else "",
                "launch_proof_sha256": digest(start_proof) if start_proof else "",
                "classification_receipt": relative(receipt) if receipt else "",
                "classification_sha256": digest(receipt) if receipt else "",
                "initial_receipt": relative(raw) if raw.is_file() else "",
            })
            if not index_files:
                continue
            expected = checksums(result, "outputs", "sha256", "checksums")
            if marker.get("attempt") == attempt:
                expected.update(checksums(marker, "outputs", "output_sha256", "hashes", "files"))
            if revised:
                expected.update(checksums(js(revised), "sha256"))
            for name, sha in (
                ("design.ind", first(case, "design_sha256", "deck_sha256") or first(execution, "design_sha256", "input_sha256")),
            ):
                if isinstance(sha, str) and SHA.fullmatch(sha) and (work / name).is_file():
                    expected[name] = sha
            files.extend(artifact_rows(stage, work, expected, verify_fields))
            if marker.get("attempt") == attempt:
                file = work.parent / "success.json"
                files.append({"stage": stage, "attempt_path": relative(work), "path": relative(file),
                              "bytes": file.stat().st_size, "sha256": digest(file), "method": "observed_sha256"})
        for event in events:
            if event.stage == stage and event.status == "started" and ATTEMPT.fullmatch(event.attempt):
                if (stage, event.key, event.attempt) not in launch_ids:
                    raise ValueError(f"Unreconciled scheduler start: {asdict(event)}")
    return native, files


def historic_locator(value, default):
    normalized = value.replace("\\", "/")
    namespace = default
    match = re.search(r"RSoft_OPTICAL_VALIDATION_(1024|PHASE[234])/(.+)", normalized)
    if match:
        namespace, normalized = match.groups()
    elif ":" in normalized:
        namespace, normalized = normalized.split(":", 1)
    match = HISTORY.fullmatch(normalized.strip("/"))
    if not match or ":" in normalized or ".." in normalized.split("/"):
        return None
    namespace = {"phase2": "PHASE2", "phase3": "PHASE3", "phase4": "PHASE4"}.get(namespace, namespace)
    return namespace, match["relative"]


def historic_archive(historical_root):
    inputs = [
        ("B", "historical_inputs_audit.json", "1024"),
        ("C", "h50_scalar_rotation.json", "1024"),
        ("D", "curvature_mode_properties.csv", "1024"),
        ("E", "source_hashes.json", "1024"),
        ("F", "frozen_A_raw_power.csv", "PHASE2"),
        ("F", "off_grid_raw_power.csv", "1024"),
        ("H", "historical_configuration_evidence.csv", "unknown"),
        ("H", "crossing_loss_final_v2.csv", "unknown"),
        ("I", "historical_original_port_recalculation.csv", "1024"),
        ("J", "geometry_cases.json", "unknown"),
        ("L", "source_audit.json", "unknown"),
    ]
    index = defaultdict(set)

    def register(stage, item, source, namespace):
        hit = historic_locator(item, namespace)
        if hit and not hit[1].startswith(("native/", "fem/")):
            index[hit].add((stage, relative(source)))

    def find_json(stage, node, source, namespace):
        if isinstance(node, dict):
            for value in node.values():
                find_json(stage, value, source, namespace)
        elif isinstance(node, list):
            for child in node:
                find_json(stage, child, source, namespace)
        elif isinstance(node, str):
            register(stage, node, source, namespace)

    for stage, filename, default in inputs:
        source = PHASE / STUDIES[stage][0] / filename
        if source.suffix == ".json":
            find_json(stage, js(source), source, default)
            continue
        for row in read_rows(source):
            if stage == "D" and row["source_kind"] != "historical":
                continue
            if filename == "off_grid_raw_power.csv" and row["record_type"] != "native_original":
                continue
            row_archive = re.search(r"RSoft_OPTICAL_VALIDATION_(PHASE[234])/", row.get("archive", ""))
            namespace = row_archive[1] if row_archive else default
            for name, item in row.items():
                if name not in {"data_source", "source", "historical_source", "path", "path_bend", "path_straight",
                                "pair", "control", "crossing_original_path", "blank_original_path"}:
                    continue
                register(stage, item, source, namespace)
    unique_namespaces = defaultdict(set)
    for namespace, locator in index:
        if namespace != "unknown":
            unique_namespaces[locator].add(namespace)
    for namespace, locator in list(index):
        if namespace == "unknown" and len(unique_namespaces[locator]) == 1:
            unique = next(iter(unique_namespaces[locator]))
            index[unique, locator].update(index.pop((namespace, locator)))
    rows = []
    for (namespace, path), refs in sorted(index.items()):
        artifact = historical_root / path / "design.ind" if historical_root and namespace == "1024" else None
        rows.append({
            "archive": namespace,
            "native_attempt_path": path,
            "stages": " ".join(sorted({stage for stage, _ in refs})),
            "catalog_references": " | ".join(sorted({ref for _, ref in refs})),
            "local_deck_sha256": digest(artifact) if artifact and artifact.is_file() else "",
            "verification": "local_deck_read" if artifact and artifact.is_file() else
                            "unresolved_archive_namespace" if namespace == "unknown" else "catalog_reference",
        })
    return rows


def reuse_and_derived(events):
    reuse = defaultdict(list)
    for event in events:
        if event.status in CACHE_STATES and event.stage != "O":
            reuse[event.stage, event.case, event.key].append(event)
    for (stage, case, key), group in sorted(reuse.items()):
        # B's cached entries refer to actual named native attempts. C's are custom scalar.
        if any(event.attempt for event in group) or stage == "D":
            kind = "native_cache_request"
        else:
            kind = "derived_cache_request"
        event = group[0]
        yield {"stage": stage, "kind": kind, "identity": case, "key": key, "records": len(group),
               "source": event.source, "source_line": event.line,
               "count_unit": "one distinct stage, case and input key"}
    for stage, state in (("B", "case_completed"), ("E", "scalar_completed"), ("O", "cache_hit")):
        outputs = defaultdict(list)
        for event in events:
            if event.stage == stage and event.status == state:
                outputs[event.case, event.key, event.attempt].append(event)
        for (case, key, attempt), group in sorted(outputs.items()):
            event = group[0]
            yield {"stage": stage, "kind": "derived_cache_request" if stage == "O" else "derived_execution_event",
                   "identity": attempt or case, "key": key, "records": len(group), "source": event.source,
                   "source_line": event.line, "count_unit": "one distinct stage, case, input key and receipt"}
    for stage, directory, hint in (("B", "local", "verified setting output"), ("C", "scalar", "paired scalar output")):
        stage_path = PHASE / STUDIES[stage][0] / directory
        for file in sorted(stage_path.rglob("*.json")):
            yield {"stage": stage, "kind": "derived_output_file", "identity": file.stem,
                   "key": digest(file), "records": 1, "source": relative(file), "source_line": "",
                   "count_unit": hint}
    # The other post-processing series use unlike observables and artifact shapes.
    for stage in "DEFGHIJKLM NOPQ".replace(" ", ""):
        folder, _, _, products, _, _ = STUDIES[stage]
        for filename in products.split():
            file = PHASE / folder / filename
            if file.is_file():
                yield {"stage": stage, "kind": "derived_series_artifact", "identity": filename,
                       "key": "", "records": 1, "source": relative(file), "source_line": "",
                       "count_unit": "catalogued series file; counts of physical metrics differ"}
    stage_dir = PHASE / STUDIES["P"][0]
    bad_csv = stage_dir / "prelaunch_path_failure.csv"
    for line, row in enumerate(read_rows(bad_csv), 2):
        if row["launches"] != "0":
            raise ValueError("Unexpected P prelaunch solver activity")
        yield {"stage": "P", "kind": "prelaunch_failure", "identity": row["case_id"], "key": row["key"],
               "records": 1, "source": relative(bad_csv), "source_line": line, "count_unit": "zero solver launches"}
    d_root = PHASE / STUDIES["D"][0]
    for work in sorted((d_root / "native").rglob("attempt-*")):
        if work.is_dir() and not (work / "execution.json").is_file() and (work / "design.ind").is_file():
            log = d_root / "queue.stderr.log"
            if work.name not in log.read_text(encoding="utf-8-sig"):
                raise ValueError(f"Unexplained D prelaunch attempt: {relative(work)}")
            yield {"stage": "D", "kind": "prelaunch_failure", "identity": work.parent.parent.name,
                   "key": work.parent.name, "records": 1, "source": relative(log), "source_line": "",
                   "count_unit": "zero solver launches"}
    h_path = PHASE / STUDIES["H"][0] / "native_queue_summary.json"
    for case, detail in js(h_path).get("native_cases", {}).items():
        if detail.get("status") == "scheduler_error":
            yield {"stage": "H", "kind": "prelaunch_failure", "identity": case, "key": "",
                   "records": 1, "source": relative(h_path), "source_line": "", "count_unit": "zero solver launches"}
    for event in events:
        if event.status == "geometry_withheld":
            yield {"stage": event.stage, "kind": "withheld_at_preflight", "identity": event.case,
                   "key": event.key, "records": 1, "source": event.source, "source_line": event.line,
                   "count_unit": "zero solver launches"}


def csv_meta(path):
    counts = defaultdict(Counter)
    rows = 0
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        grade = {"evidence", "precision_state", "evidence_grade", "grade", "release_admission"}
        selectors = [field for field in (reader.fieldnames or [])
                     if field in grade or field.endswith("_grade") or field.startswith("grade_")]
        if not selectors:
            return "", ""
        for row in reader:
            rows += 1
            for field in selectors:
                token = row[field]
                if token in {"A", "B", "C", "D", "E", "eligible_new_A", "inherited_A", "withheld"}:
                    counts[field][token] += 1
    return rows, json.dumps(counts, sort_keys=True, separators=(",", ":"))


def ledger():
    for stage, (folder, report, checks, products, status, scope) in STUDIES.items():
        base = PHASE / folder
        if stage == "Q":
            checks = " ".join(relative(path) for directory in ("board_results", "16_board_comparison", "Q_board_comparison")
                              for path in (PHASE / directory).glob("*verification*.json"))
            operations = PHASE / "logs/Q_OPERATIONS_ACCEPTANCE.json"
            if operations.is_file():
                checks += " " + relative(operations)
            products = " ".join(relative(path) for directory in ("board_results", "optical_database", "api")
                                 for path in tree(PHASE / directory)
                                 if path.suffix in {".py", ".csv", ".json", ".md", ".npz"} and
                                 "__pycache__" not in path.parts)
        for category, filenames in (("report", report), ("verification", checks), ("canonical_evidence", products)):
            for name in filenames.split():
                path = base / name
                if not path.is_file():
                    if stage == "Q":
                        continue
                    raise FileNotFoundError(relative(path))
                count, grades = csv_meta(path) if path.suffix == ".csv" else ("", "")
                yield {"stage": stage, "kind": category, "dataset": relative(path), "bytes": path.stat().st_size,
                       "sha256": digest(path), "count_if_graded_csv": count, "grade_columns": grades,
                       "report": relative(base / report), "scope": scope}


def summaries(native, extras, historical):
    by_stage = defaultdict(Counter)
    for entry in native:
        by_stage[entry["stage"]][entry["final_state"]] += 1
    ext_by_stage = defaultdict(Counter)
    for entry in extras:
        ext_by_stage[entry["stage"]][entry["kind"]] += 1
    historical_by_stage = Counter(stage for entry in historical for stage in entry["stages"].split())
    native_cache_keys = defaultdict(set)
    for entry in extras:
        if entry["kind"] == "native_cache_request":
            native_cache_keys[entry["stage"]].add(entry["key"])
    for stage, (folder, report, checks, _, status, scope) in STUDIES.items():
        count = by_stage[stage]
        extra = ext_by_stage[stage]
        yield {
            "stage": stage, "directory": folder or ".",
            "report": f"{folder}/{report}" if folder else report,
            "validation": " | ".join(f"{folder}/{name}" for name in checks.split()) if folder else
                          " | ".join(name for name in ("board_results/Q_board_verification.json",
                                                       "logs/Q_OPERATIONS_ACCEPTANCE.json") if (PHASE / name).is_file()),
            "scientific_status": status,
            "native_starts_proven": count.total() - count["indeterminate"],
            "native_final_usable_outputs": count["usable"] + count["usable_requalified"],
            "native_requalified_outputs_in_usable": count["usable_requalified"],
            "native_superseded_or_rejected_outputs": count["superseded_or_failed_scientific_gate"],
            "native_failed_outputs": count["failed"],
            "native_process_interrupted": count["interrupted_native"],
            "accounting_interrupted_after_native_completed": count["interrupted_receipt_after_native_completion"],
            "native_indeterminate": count["indeterminate"],
            "prelaunch_failure": extra["prelaunch_failure"],
            "geometry_withheld_before_launch": extra["withheld_at_preflight"],
            "distinct_logged_native_cache_requests": extra["native_cache_request"],
            "distinct_native_cache_input_keys_in_stage": len(native_cache_keys[stage]),
            "catalogued_historical_case_locators": historical_by_stage[stage],
            "distinct_derived_cache_requests": extra["derived_cache_request"],
            "distinct_derived_execution_records_selected": extra["derived_execution_event"],
            "catalogued_derived_output_files": extra["derived_output_file"],
            "catalogued_derived_series_files": extra["derived_series_artifact"],
            "scope": scope,
        }


def csv_bytes(rows):
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def artifact(path, data, verify):
    file = PHASE / path
    if verify:
        if file.read_bytes() != data:
            raise ValueError(f"Archive verification mismatch: {path}")
        return
    file.parent.mkdir(exist_ok=True)
    temporary = file.with_name(file.name + ".tmp")
    temporary.write_bytes(data)
    os.replace(temporary, file)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="compare existing index bytes without writing")
    parser.add_argument("--verify-fields", action="store_true",
                        help="read and verify all native field hashes too; several GB of sequential I/O")
    parser.add_argument("--reuse-file-index", action="store_true",
                        help="rehash run receipts and reports, trusting the existing hashed native file inventory")
    parser.add_argument("--historical-root", type=Path,
                        help="optional read-only RSoft 1024 archive root used for selective original deck hashes")
    args = parser.parse_args()
    if args.reuse_file_index and args.verify_fields:
        parser.error("--reuse-file-index and --verify-fields are mutually exclusive")
    events = read_events()
    native, files = native_archive(events, args.verify_fields, not args.reuse_file_index)
    if args.reuse_file_index:
        name = "archive/native_file_index.csv"
        expected = js(PHASE / "archive/archive_verification.json")["outputs_sha256"][name]
        if digest(PHASE / name) != expected:
            raise ValueError("Native file index hash changed; regenerate from original data")
        files = list(read_rows(PHASE / name))
        for row in files:
            row["bytes"] = int(row["bytes"])
    # Verification depth changes I/O, never the reported evidence origin.
    if args.verify_fields:
        native, files = native_archive(events, False)
    historical = historic_archive(args.historical_root)
    extras = list(reuse_and_derived(events))
    stages = list(summaries(native, extras, historical))
    evidence = list(ledger())
    outputs = {
        "archive/native_attempt_index.csv": csv_bytes(native),
        "archive/native_file_index.csv": csv_bytes(files),
        "archive/historical_case_index.csv": csv_bytes(historical),
        "archive/reuse_and_derived_index.csv": csv_bytes(extras),
        "OPTICAL_EVIDENCE_LEDGER.csv": csv_bytes(evidence),
        "EXPERIMENT_STATUS.csv": csv_bytes(stages),
    }
    native_states = Counter(row["final_state"] for row in native)
    counts_by_solver = Counter(row["solver"] for row in native if row["final_state"] != "indeterminate")
    totals = {field: sum(row[field] for row in stages)
              for field in stages[0] if isinstance(stages[0][field], int)}
    totals["catalogued_historical_case_locators"] = len(historical)
    board_checks = js(PHASE / "board_results/Q_board_verification.json")
    summary = {
        "q_board_validation": {field: board_checks[field] for field in (
            "physical_geometry_schemes", "physical_routes", "same_layer_crossing_events",
            "scalar_H_A_event_count", "scalar_H_B_event_count", "complete_budget_numeric_routes",
            "absolute_directional_event_operators", "complete_board_xt_numeric_routes", "added_native_runs",
        ) if field in board_checks},
        "counting_basis": "Stage, full input key, and attempt ID. Cache, derived, and historical locators excluded from native starts.",
        "count_fields": totals,
        "native_attempt_state_counts": native_states,
        "native_starts_by_solver": counts_by_solver,
        "native_files": len(files),
        "native_bytes": sum(row["bytes"] for row in files),
        "native_hash_methods": Counter(row["method"] for row in files),
        "historical_locator_states": Counter(row["verification"] for row in historical),
        "historical_root_scanned": args.historical_root is not None,
        "historical_count_scope": "Only indexed locators in the named A–P catalogs; their count does not imply total earlier native launches.",
        "usable_count_scope": "Stage accepted output, which can be a diagnostic, not a physical grade or v2 database admission.",
        "outputs_sha256": {path: hashlib.sha256(data).hexdigest() for path, data in outputs.items()},
    }
    assert sum(counts_by_solver.values()) == totals["native_starts_proven"]
    assert sum(native_states.values()) == len(native)
    for path, data in outputs.items():
        artifact(path, data, args.verify)
    artifact("archive/archive_verification.json", (json.dumps(summary, ensure_ascii=False, indent=2) + "\n").encode("utf-8"), args.verify)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()


"""Index historical results and reconcile native execution records without launching RSoft."""

import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import subprocess


BASELINE_COMMIT = "dc79a23e8e169a40a6bcdd56e8f8a370a1ce0e72"
PHASE1_COMMIT = "cda7f732e0c85af6411370499801dd254e7ace7c"
PHASE2_COMMIT = "c32fa7c7eb32b208424721aaa2611d5937c2359f"
PHASE3_COMMIT = "bf64cb69f541ba3f602c322b0c00fcf11c4bca04"
ROOTS = (
    Path("仿真/RSoft_OPTICAL_VALIDATION_1024"),
    Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE2"),
    Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE3"),
    Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE4"),
)
ATTEMPT_REFERENCE = re.compile(r"(?<![\w-])([0-9a-f]{16})[/\\](attempt-\d+)")


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    before = path.stat()
    check = hashlib.sha256()
    with path.open("rb") as stream:
        while data := stream.read(1024 * 1024):
            check.update(data)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError(f"Source changed while reading: {path}")
    return before.st_size, check.hexdigest()


def json_output(path, contents):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(contents, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def csv_output(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def identify_run(root, number, record):
    metadata = load_json(record)
    native_dir = record.parent
    relative = record.relative_to(root)
    command = metadata["command"]
    command_text = command if isinstance(command, str) else " ".join(command)
    solver_match = re.search(r"(bsimw32|femsim|fullwave|fwmpirun)\.exe", command_text, re.I)
    if not solver_match:
        raise ValueError(f"Unknown native program: {record}")
    solver = {"bsimw32": "BeamPROP", "femsim": "FemSIM",
              "fullwave": "FullWAVE", "fwmpirun": "FullWAVE"}[solver_match[1].lower()]
    attempt = relative.parent.name
    case_id = relative.parent.parent.name
    confirmed_by = "execution.json with terminal outcome"
    manual_accept = record.name == "command.json"
    if manual_accept:
        if solver == "BeamPROP":
            marker = "Actual Computation Time"
            output = "out.mon"
        elif solver == "FullWAVE":
            marker = "Actual Computation Time"
            output = "out.tmn"
        else:
            marker = "fem sim  ="
            output = "out.nef"
        if marker not in (native_dir / "log.txt").read_text(errors="replace"):
            raise ValueError(f"No solver completion line in manual smoke test: {record}")
        if not (native_dir / output).stat().st_size:
            raise ValueError(f"No solver output in manual smoke test: {record}")
        confirmed_by = "manual command.json; native solver completion line and nonempty result"
    elif metadata.get("output_monitors"):
        manual_accept = metadata["return_code"] == 0 and all(
            (native_dir / name).stat().st_size for name in metadata["output_monitors"]
        )
        confirmed_by = "adapter execution.json; return 0 and nonempty out.mon"
    elif metadata.get("native_monitor"):
        manual_accept = metadata["return_code"] == 0 and (native_dir / "vendor.tmn").stat().st_size > 0
        confirmed_by = "MPI vendor execution.json; return 0 and nonempty vendor.tmn"

    if metadata.get("timed_out"):
        status, detail = "interrupted", "timeout"
    elif metadata.get("superseded"):
        status, detail = "interrupted", "superseded"
    elif metadata.get("cancelled") or metadata.get("status") == "INTERRUPTED" or (native_dir / "INTERRUPTED.json").exists():
        status, detail = "interrupted", "cancelled"
    elif metadata.get("success") is True or manual_accept:
        status, detail = "success", "accepted_post_solve_exit_exception" if metadata.get("post_solve_exit_exception") else "native_outputs_completed"
    elif metadata.get("success") is False:
        status, detail = "failure", "recorded_unsuccessful"
    else:
        raise ValueError(f"No verified execution outcome: {record}")

    parameters = metadata.get("parameters", {})
    options = parameters.get("options", {})
    export = bool(options.get("index_profile") and options.get("domain_max") is not None
                  and options.get("domain_min") == options.get("domain_max"))
    if export and status == "success":
        if not (native_dir / "out.ipf").is_file():
            raise ValueError(f"CAD export missing its raw index profile: {record}")
        kind = "cad_index_only"
    elif export:
        logfile = native_dir / "log.txt"
        native_log = logfile.read_text(errors="replace") if logfile.is_file() else ""
        if solver != "FullWAVE" or "FDTD" not in native_log:
            raise ValueError(f"Index-profile invocation may not have entered optical solver: {record}")
        kind = "fdtd_entered_during_index_probe"
    else:
        kind = "optical_solver"

    identity = f"{case_id}/{attempt}" if attempt.startswith("attempt-") else f"P{number}:{relative.parent.as_posix()}"
    design = native_dir / ("official.ind" if record.name == "command.json"
                           or metadata.get("output_monitors") else "vendor.ind" if metadata.get("native_monitor") else "design.ind")
    _, input_sha256 = digest(design)
    if input_sha256 != parameters.get("input_sha256", input_sha256):
        raise ValueError(f"Input project digest does not match execution metadata: {record}")
    return {
        "phase": number,
        "attempt_identity": identity,
        "solver": solver,
        "kind": kind,
        "status": status,
        "detail": detail,
        "source_record": relative.as_posix(),
        "input_project": design.relative_to(root).as_posix(),
        "input_sha256": input_sha256,
        "solver_sha256": parameters.get("solver_sha256", ""),
        "return_code": metadata.get("return_code"),
        "duration_s": metadata.get("time_s", metadata.get("time_seconds")),
        "cancellation_reason": metadata.get("cancellation_reason", ""),
        "confirmed_by": confirmed_by,
    }


def audit_runs(roots, destination):
    runs = []
    identified = {}
    reports = []
    non_launches = []
    for phase, root in enumerate(roots, 1):
        phase_runs = sorted(root.rglob("execution.json"))
        native_index = root / "logs" / ("executions.csv" if phase == 4 else "execution_index.csv")
        index_column = {1: "log", 2: "record", 3: "record", 4: "source"}[phase]
        listed = {r[index_column] for r in read_csv(native_index)}
        discovered = {p.relative_to(root).as_posix() for p in phase_runs}
        if listed != discovered:
            raise ValueError(f"Phase {phase} execution index differs from disk: {listed ^ discovered}")
        manual = sorted((root / "00_environment").glob("*/command.json"))
        if phase != 1 and manual:
            raise ValueError(f"New manual run evidence in phase {phase}")
        for path in [*phase_runs, *manual]:
            row = identify_run(root, phase, path)
            key = row["attempt_identity"]
            if key in identified:
                old = identified[key]
                if old["input_sha256"] != row["input_sha256"] or old["solver"] != row["solver"]:
                    raise ValueError(f"Conflicting execution identity: {key}")
                continue
            identified[key] = row
            runs.append(row)
        for folder in sorted(root.rglob("attempt-*")):
            if folder.is_dir() and not (folder / "execution.json").exists():
                if phase != 3 or any(p.name in {"log.txt", "stdout.log", "stderr.log", "out.mon", "out.tmn"}
                                     for p in folder.iterdir()):
                    raise ValueError(f"Unclassified attempt directory: {folder}")
                non_launches.append({"phase": phase, "path": folder.relative_to(root).as_posix(),
                                     "status": "prelaunch_windows_path_error", "source": "logs/prelaunch_path_errors.json"})
        subset = [r for r in runs if r["phase"] == phase]
        native = Counter(r["status"] for r in subset)
        physical = Counter(r["status"] for r in subset if r["kind"] != "cad_index_only")
        reports.append({
            "phase": phase,
            "recorded_native_invocations": len(subset),
            "native_success": native["success"],
            "failed": native["failure"],
            "interrupted": native["interrupted"],
            "successful_index_only_exports": native["success"] - physical["success"],
            "optical_solver_invocations": sum(physical.values()),
            "optical_solver_success": physical["success"],
            "prelaunch_failures_excluded": sum(r["phase"] == phase for r in non_launches),
            "execution_index_rows": len(listed),
            "confirmed_manual_smoke_runs": len(manual),
        })
    csv_output(destination / "evidence/native_run_ledger.csv", list(runs[0]), runs)
    return reports, identified, non_launches


def audit_reuse(roots, identified, destination):
    def references(phase, paths, source_kind):
        for owner, path in paths:
            for match in ATTEMPT_REFERENCE.finditer(path.read_text(encoding="utf-8-sig")):
                key = "/".join(match.groups())
                prior = identified.get(key)
                if prior and prior["phase"] < phase and prior["status"] == "success":
                    uses[(phase, key)].add((source_kind, f"P{owner}:{path.relative_to(roots[owner-1]).as_posix()}"))

    uses = defaultdict(set)
    roots_by_phase = dict(enumerate(roots, 1))
    phase1, phase2, phase3, phase4 = roots
    phase1_csv_inputs = [(1, phase1 / r["path_in_phase1"]) for r in
                         read_csv(phase2 / "00_baseline_audit/phase1_inputs.csv")
                         if r["path_in_phase1"].endswith(".csv")]
    references(2, phase1_csv_inputs, "retained_declared_baseline_input")
    basis_marker, = (phase1 / "01_mode_analysis/g0.25_p24").glob("*/success.json")
    basis_id = f"{basis_marker.parent.name}/{load_json(basis_marker)['attempt']}"
    for phase, provider in ((2, 2), (3, 3), (4, 3)):
        path = roots_by_phase[provider] / "00_baseline_audit/reference_fields/basis0.dat"
        if path.is_file():
            uses[(phase, basis_id)].add(("inherited_femsim_mode_basis", f"P{provider}:{path.relative_to(roots_by_phase[provider]).as_posix()}"))

    p3_baseline = [("00_baseline_audit/" + name) for name in
                   ("phase2_beamprop.csv", "phase2_fullwave.csv", "phase2_sbend_cases.csv")]
    references(3, [(3, phase3 / rel) for rel in p3_baseline + ["s_bend_final.csv"]],
               "retained_analysis_source")
    references(4, [(4, phase4 / rel) for rel in
                   ("02_crossing_crosstalk/native_and_inherited_evidence.csv", "crossing_database_final.csv")],
               "retained_analysis_source")
    references(4, [(3, phase3 / rel) for rel in
                   ("05_crossing_database/native_modal_metrics.csv", "02_fullwave_convergence/native_port_metrics.csv",
                    "s_bend_final.csv", "06_real_geometry_crossing/paired_curvature_sensitivity.csv")],
               "source_of_inherited_loss_or_crosstalk")

    reused = []
    for (consuming_phase, key), sources in sorted(uses.items()):
        row = identified[key]
        reused.append({"consuming_phase": consuming_phase, "original_phase": row["phase"],
                       "attempt_identity": key, "original_record": row["source_record"],
                       "reuse_evidence": " | ".join(f"{kind} {path}" for kind, path in sorted(sources))})
    csv_output(destination / "evidence/cross_phase_reuse.csv", list(reused[0]), reused)

    checkpoint_counts = Counter()
    for path in sorted((phase4 / "logs").glob("native*checkpoint.json")):
        checkpoint_counts.update(e["status"] for e in load_json(path))
    return {"documented_distinct_inherited_successful_attempts_by_consuming_phase":
                {str(phase): sum(r["consuming_phase"] == phase for r in reused) for phase in range(1, 5)},
            "documented_distinct_inherited_successful_attempts_total": len({r["attempt_identity"] for r in reused}),
            "phase4_checkpoint_decisions": dict(checkpoint_counts),
            "exact_runtime_cache_hit_event_count": None,
            "runtime_cache_count_reason": "Native runners print cache-hit events to transient stdout without a persistent event ledger."}


def artifact_type(path):
    suffix = path.suffix.lower()
    if path.name in {"execution.json", "command.json", "success.json", "INTERRUPTED.json"}:
        return "native_run_record"
    if suffix == ".ind":
        return "native_design"
    if suffix == ".py":
        return "processing_or_automation_code"
    if suffix in {".csv", ".json", ".npz", ".npy"}:
        return "structured_record"
    if suffix == ".md":
        return "report_or_notes"
    if suffix in {".pdf", ".svg", ".png"}:
        return "figure_or_report"
    if suffix in {".log", ".txt"}:
        return "text_output_or_log"
    if suffix in {".pyc", ".lock", ".pid", ".tmp"}:
        return "historical_runtime_metadata"
    if "attempt-" in path.as_posix() or path.name.startswith("out."):
        return "native_output_or_auxiliary_field"
    return "other"


def audit_zip_archives(roots, workspace, destination):
    phase3 = load_json(roots[2] / "MANIFEST.json")["archived_native_outputs"]
    phase4 = load_json(roots[3] / "MANIFEST.json")["raw_archive"]

    def referenced_chain(archive):
        if "name" in archive:
            yield archive
        else:
            yield from referenced_chain(archive["base"])
            yield from referenced_chain(archive["overlay"])

    expected = {entry["name"]: entry for entry in (*referenced_chain(phase3), phase4)}
    paths = sorted((workspace / "tmp/1217-rsoft-release-assets").glob("rsoft-*.zip"))
    paths += sorted((workspace / "experiments").glob("RSoft_OPTICAL_VALIDATION_PHASE*_RAW*.zip"))
    rows = []
    for path in paths:
        size, sha256 = digest(path)
        pin = expected.get(path.name)
        state = "not_in_final_historical_chain"
        if pin is not None:
            state = "verified" if (size, sha256) == (pin["bytes"], pin["sha256"]) else "mismatch"
        if path.name.startswith("rsoft-"):
            state = "local_phase1_release_export"
        rows.append({"workspace_relative_path": path.relative_to(workspace).as_posix(),
                     "bytes": size, "sha256": sha256, "historical_chain_state": state})
    csv_output(destination / "archive/local_zip_sha256.csv", list(rows[0]), rows)
    json_output(destination / "archive/restore_chain.json",
                {"phase3_extraction_order": [entry["name"] for entry in referenced_chain(phase3)],
                 "phase4_archive": phase4["name"],
                 "missing_expected_zips": sorted(expected.keys() - {path.name for path in paths})})


def audit_archive(roots, workspace, destination, repository):
    repo_visible = None
    if repository is not None:
        process = subprocess.run(["git", "-C", str(repository), "ls-tree", "-r", "--name-only",
                                  "-z", BASELINE_COMMIT, "experiments"], check=True, capture_output=True)
        repo_visible = set(process.stdout.decode("utf-8").rstrip("\0").split("\0"))

    inventory = []
    manifests = []
    deltas = []
    historical_commits = [PHASE1_COMMIT, PHASE2_COMMIT, PHASE3_COMMIT, BASELINE_COMMIT]
    for phase, root in enumerate(roots, 1):
        original_manifest = load_json(root / "MANIFEST.json")["files"]
        seen = set()
        changes = Counter()
        total_bytes = 0
        published = 0
        file_count = 0
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(root)
            relative_name = rel.as_posix()
            size, sha256 = digest(path)
            github_path = f"experiments/{root.name}/{relative_name}"
            repo_path = github_path if repo_visible is not None and github_path in repo_visible else ""
            file_count += 1
            total_bytes += size
            published += bool(repo_path)
            inventory.append({"phase": phase, "path": relative_name, "bytes": size,
                              "sha256": sha256, "kind": artifact_type(rel), "published_path_at_baseline": repo_path})
            seen.add(relative_name)
            if relative_name in original_manifest:
                original = original_manifest[relative_name]
                if (size, sha256) != (original["bytes"], original["sha256"]):
                    changes["changed"] += 1
                    deltas.append({"phase": phase, "path": relative_name, "state": "changed",
                                   "original_sha256": original["sha256"], "actual_sha256": sha256})
            else:
                changes["unindexed_by_original_manifest"] += 1
        for relative_name in sorted(original_manifest.keys() - seen):
            changes["missing"] += 1
            deltas.append({"phase": phase, "path": relative_name, "state": "missing",
                           "original_sha256": original_manifest[relative_name]["sha256"], "actual_sha256": ""})
        manifests.append({"phase": phase, "workspace_relative_root": root.relative_to(workspace).as_posix(),
                          "remote_experiment_directory": f"experiments/{root.name}",
                          "historical_commit": historical_commits[phase-1],
                          "local_file_count": file_count, "local_bytes": total_bytes,
                          "indexed_at_baseline": published if repo_visible is not None else None,
                          "original_manifest_files": len(original_manifest),
                          "original_manifest_sha256": digest(root / "MANIFEST.json")[1],
                          "original_manifest_verified_files": len(original_manifest)-changes["missing"]-changes["changed"],
                          "original_manifest_compared_files": dict(changes)})

    csv_output(destination / "archive/phase_file_sha256.csv", list(inventory[0]), inventory)
    csv_output(destination / "archive/historical_manifest_deltas.csv",
               ["phase", "path", "state", "original_sha256", "actual_sha256"], deltas)
    json_output(destination / "archive/historical_versions.json",
                {"baseline_commit": BASELINE_COMMIT, "phases": manifests})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path.cwd())
    parser.add_argument("--repository", type=Path, help="Git checkout containing the frozen publication baseline")
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--runs-only", action="store_true")
    parser.add_argument("--zips-only", action="store_true")
    args = parser.parse_args()
    if sum((args.archive_only, args.runs_only, args.zips_only)) > 1:
        parser.error("Choose at most one inventory scope")
    workspace = args.workspace.resolve()
    roots = [workspace / root for root in ROOTS]
    destination = workspace / "experiments/RSoft_FINAL"
    if not (args.archive_only or args.zips_only):
        reports, identified, non_launches = audit_runs(roots, destination)
        reuse = audit_reuse(roots, identified, destination)
        summary = {"by_phase": reports, "total": {key: sum(r[key] for r in reports)
                   for key in reports[0] if key != "phase"}, "cache_and_reuse": reuse,
                   "confirmed_nonlaunch_records": non_launches}
        json_output(destination / "evidence/native_run_summary.json", summary)
    if not (args.runs_only or args.zips_only):
        audit_archive(roots, workspace, destination, args.repository)
    if not (args.runs_only or args.archive_only):
        audit_zip_archives(roots, workspace, destination)


if __name__ == "__main__":
    main()

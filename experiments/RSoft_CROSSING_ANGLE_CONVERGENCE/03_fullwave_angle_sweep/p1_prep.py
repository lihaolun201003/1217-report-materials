"""Prepare and audit P1 FullWAVE inputs. This CLI never dispatches a solver."""
import argparse
import csv
from decimal import Decimal
import json
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
PHASE3 = STUDY.parent / "RSoft_OPTICAL_VALIDATION_PHASE3"
P0_STUDY = STUDY.parents[2] / "rsoft-crossing-p0" / STUDY.parent.name / STUDY.name
sys.path.insert(0, str(STUDY / "04_mesh_convergence"))
from p0_run import case_name, design_for, optical_results, read_json, rs, signature, validate_trace

GRIDS = tuple(Decimal(g) for g in ("0.24", "0.18", "0.15", "0.12", "0.10"))
BASE = {Decimal(a) / 2 for a in range(80, 181, 5)}
INTEGER = {Decimal(a) for a in range(40, 91)}
HALF = {Decimal(a) / 2 for a in range(110, 131)}
QUARTER = {Decimal(a) / 4 for a in range(220, 261)}
NEIGHBORHOOD = BASE & HALF
ANCHORS = {45, 60, 75, 90}
ELIGIBLE_P0 = {"new_native", "strict_history", "mixed_native_strict_history"}
ROLE_ORDER = ("control", "pair")
NATIVE_MASKS = [1024, 128] * 15 + [1024] * 30


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_digest(path):
    return rs.digest(path)


def json_digest(data):
    return signature(json.dumps(data, sort_keys=True, separators=(",", ":")).encode())


def source_digest(path):
    return signature(path.read_bytes().replace(b"\r\n", b"\n"))


def case_id(angle, grid):
    return case_name(float(angle), float(grid))


def priority_angle(angle, center=Decimal(60)):
    return abs(angle - center), angle


def matrix():
    stages = (
        ("neighborhood_2p5", NEIGHBORHOOD),
        ("baseline_2p5", BASE - NEIGHBORHOOD),
        ("integer_1", INTEGER - BASE),
        ("peak_0p5", HALF - BASE - INTEGER),
        ("peak_0p25", QUARTER - BASE - INTEGER - HALF),
    )
    rows = []
    for wave, (stage, angles) in enumerate(stages, 1):
        for grid in GRIDS:
            series = f"fullwave_g{grid}_p0_auto_ct150_center10"
            for angle in sorted(angles, key=priority_angle):
                dependencies = ["p0_final_handoff", "p1_dispatch_authorization", "shared_host_capacity"]
                if angle in ANCHORS:
                    dependencies.append("p0_anchor_audit:" + case_id(angle, grid))
                if stage in {"integer_1", "peak_0p5", "peak_0p25"}:
                    predecessor_sets = {
                        "integer_1": BASE, "peak_0p5": BASE | INTEGER,
                        "peak_0p25": BASE | INTEGER | HALF,
                    }
                    predecessor = predecessor_sets[stage]
                    brackets = (max(a for a in predecessor if a < angle),
                                min(a for a in predecessor if a > angle))
                    dependencies.extend(case_id(a, grid) for a in brackets)
                    if stage.startswith("peak_"):
                        dependencies.append("evidence_for_refinement")
                rows.append(dict(case_id=case_id(angle, grid), angle_deg=str(angle),
                                 grid_um=str(grid), stage=stage, wave=wave,
                                 order=len(rows) + 1, series=series,
                                 dependencies=";".join(dependencies), status="planned"))
    return rows


def write_matrix(rows):
    with (HERE / "p1_matrix.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verify_matrix(rows):
    with (HERE / "p1_matrix.csv").open(encoding="utf-8", newline="") as stream:
        recorded = list(csv.DictReader(stream))
    require(recorded == [{key: str(value) for key, value in row.items()} for row in rows],
            "Checked-in matrix differs from generated plan")
    require(len({row["case_id"] for row in rows}) == len(rows) == 445,
            "Unexpected size or duplicate case in the five-grid plan")
    require(sum(row["wave"] <= 2 for row in rows) == 105, "Expected 105 base pairs")
    by_id = {row["case_id"]: row for row in rows}
    for row in rows:
        for key in row["dependencies"].split(";"):
            if key in by_id:
                earlier = by_id[key]
                require(earlier["wave"] < row["wave"] and earlier["series"] == row["series"],
                        f"Invalid refinement dependency: {row['case_id']} needs {key}")


def select_cases(rows, scope):
    limits = {"neighborhood": 1, "base": 2, "all": 5}
    return [row for row in rows if row["wave"] <= limits[scope]]


def parse_deck(deck):
    text = deck.decode("ascii")
    blocks = text.strip().split("\n\n")
    symbols = dict(line.split(" = ", 1) for line in blocks[0].splitlines())
    geometry = {}
    monitors = []
    for block in blocks[1:]:
        head, *body, tail = block.splitlines()
        if head.startswith("time_monitor "):
            require(tail == "end time_monitor", f"Invalid monitor block {head}")
            monitors.append((int(head.split()[1]), dict(line.strip().split(" = ", 1) for line in body)))
        else:
            geometry[head] = block
    return symbols, geometry, monitors


def validate_pair(angle, grid, decks):
    pair, control = (parse_deck(decks[role]) for role in ("pair", "control"))
    common, geom, monitors = control
    require(common == pair[0], "Crossing and reference symbols differ")
    expected = dict(
        sim_tool="ST_FULLWAVE", dimension="3", profile_type="PROF_STEPINDEX",
        free_space_wavelength="1.31", background_index="1.5", delta="0.0065",
        width="7.0", height="7.0", polarization="1",
        grid_size=f"{grid:g}", grid_size_y=f"{grid:g}", step_size=f"{grid:g}",
        boundary_min="-18.0", boundary_max="18.0", boundary_min_y="0", boundary_max_y="10",
        domain_min="-18.0", domain_max="18.0", fdtd_bc_bottom="FDTD_BC_SYMMETRIC",
        fdtd_pml_width_x="2", fdtd_pml_width_y="2", fdtd_pml_width_z="2",
        fdtd_stop_time="150.0", fdtd_time_step_auto="1", fdtd_monitor_time="0.262",
    )
    require(all(common.get(k) == v for k, v in expected.items()), "Changed FullWAVE settings")
    require(set(geom) == {"segment 1", "pathway 1", "launch_field 1"}
            and set(pair[1]) == set(geom) | {"segment 2"}
            and all(pair[1][key] == value for key, value in geom.items()),
            "Reference must retain the same launch, pathway, and only the through core")
    require("\tlaunch_type = LAUNCH_WGMODE\n" in geom["launch_field 1"]
            and "\tlaunch_position_z = -14.0\n" in geom["launch_field 1"],
            "Unexpected fundamental launch")

    side = dict(re.findall(r"(?m)^\t([^\n]+) = ([^\n]+)$", pair[1]["segment 2"]))
    ends = [tuple(float(side[f"{which}.{axis}"]) for axis in "xz") for which in ("begin", "end")]
    (x0, z0), (x1, z1) = ends
    require(math.isclose(angle, math.degrees(math.atan2(x1 - x0, z1 - z0)), abs_tol=1e-9)
            and math.isclose(x0, -x1, abs_tol=1e-11) and math.isclose(z0, -z1, abs_tol=1e-11)
            and side["begin.y"] == side["end.y"] == "0"
            and side["extended"] == "1" and side["position_taper"] == "TAPER_LINEAR"
            and set(side) == {"begin.x", "begin.y", "begin.z", "end.x", "end.y", "end.z",
                              "extended", "position_taper"},
            "Unexpected side geometry or explicit width override")
    require([idx for idx, _ in monitors] == list(range(2, 62))
            and [idx for idx, _ in pair[2]] == list(range(3, 63))
            and [m for _, m in monitors] == [m for _, m in pair[2]],
            "Monitor bodies must match in order, with a segment-dependent CAD index offset")
    require([int(m["monitoroutputmask"]) for _, m in monitors] == NATIVE_MASKS,
            "Unexpected overlap/flux mask sequence")
    require(all(m["begin.y"] == "0" and m["begin.width"] == m["begin.height"] == "16"
                and m["timeaverage"] == "2" for _, m in monitors),
            "Unexpected monitor aperture or time averaging")

    u, v = math.sin(math.radians(angle)), math.cos(math.radians(angle))
    planes = []
    for distance in (8, 10, 12):
        planes.extend([(0, distance, 0), (u * distance, v * distance, angle),
                       (-u * distance, -v * distance, angle + 180),
                       (0, -distance, 180), (0, -distance, 0)])
    central = [*planes[5:8], planes[9], planes[8]]
    locations = [p for p in planes for _ in range(2)] + [p for p in central for _ in range(6)]
    for i, ((_, m), point) in enumerate(zip(monitors, locations)):
        require(all(math.isclose(float(m[key]), value, abs_tol=1e-9)
                    for key, value in zip(("begin.x", "begin.z", "phi"), point)),
                f"Unexpected port orientation or coordinates at native monitor {i + 1}")
        if i >= 30:
            require(m["monitor_file"] == f"mode_ey.m{(i-30) % 6:02d}" and m["overlap_type"] == "1",
                    f"Unexpected modal projection at native monitor {i + 1}")


def decks_for(row, fingerprint):
    angle, grid = float(row["angle_deg"]), float(row["grid_um"])
    decks = {role: design_for(angle, grid, role == "pair") for role in ROLE_ORDER}
    validate_pair(angle, grid, decks)
    hashes = {role: signature(deck) for role, deck in decks.items()}
    return decks, {role: dict(input_sha256=value,
                              cache_key_sha256=json_digest(dict(fingerprint, input_sha256=value)))
                   for role, value in hashes.items()}


def snapshot_configuration(lock, manifest):
    for relpath, expected in lock["source_sha256_normalized_lf"].items():
        require(source_digest(STUDY.parent / relpath) == expected, f"Pinned source changed: {relpath}")
    for key in ("model", "input_fingerprint", "solver", "frozen_main"):
        require(manifest[key] == lock[key], f"P0 {key} changed; review and re-lock before reuse")
    require(len(lock["input_fingerprint"]["auxiliary_sha256"]) == 36, "Expected 36 frozen mode fields")


def read_official_manifest(lock, path):
    for relative, expected in lock["p0_official_sha256_normalized_lf"].items():
        source = path if relative == "simulation_manifest.json" else path.parent / relative
        require(source_digest(source) == expected, f"Official P0 artifact changed: {relative}")
    require("**READY_FOR_P1**" in (path.parent / "P0_HANDOFF.md").read_text(encoding="utf-8"),
            "P0 handoff is not READY_FOR_P1")
    manifest = read_json(path)
    snapshot_configuration(lock, manifest)
    return manifest


def verify_local_inputs(args, fingerprint):
    if args.install is None and args.fields is None:
        return "manifest_fingerprints_only"
    require(args.install is not None and args.fields is not None, "--install and --fields are paired")
    for exe, key in (("fullwave.exe", "solver_sha256"), ("fwmpirun.exe", "launcher_sha256")):
        require(file_digest(args.install / "bin" / exe) == fingerprint[key], f"Changed binary: {exe}")
    fields = {p.name: file_digest(p) for p in sorted(args.fields.glob("mode_*")) if p.is_file()}
    require(fields == fingerprint["auxiliary_sha256"], "Frozen modal inputs do not match")
    return "binaries_and_36_fields_verified"


def persist_decks(row, decks, artifacts, write):
    for role in ROLE_ORDER:
        target = HERE / "_p1_generated" / row["case_id"] / f"{role}.ind"
        key = artifacts[role]["input_sha256"]
        artifacts[role]["generated_path"] = target.relative_to(HERE).as_posix()
        if write and not target.is_file():
            target.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=target.parent, prefix=".deck-") as staging:
                staged = Path(staging) / target.name
                staged.write_bytes(decks[role])
                try:
                    staged.rename(target)
                except FileExistsError:
                    pass
        require(target.is_file() and file_digest(target) == key,
                f"Missing or changed generated deck: {target.relative_to(HERE)}")


def safe_join(base, child):
    relative = Path(child)
    require(not relative.is_absolute() and not relative.drive and ".." not in relative.parts,
            f"Invalid evidence path: {child}")
    target = (base / relative).resolve()
    require(target.is_relative_to(base.resolve()), f"Evidence escapes declared root: {child}")
    return target


def audit_variant(root, item, variant, fingerprint):
    attempt = safe_join(root, item["evidence_path"])
    marker = read_json(attempt.parent / "success.json")
    execution = read_json(attempt / "execution.json")
    require(marker.get("attempt") == attempt.name, "Success marker refers to a different attempt")
    require(execution.get("success") is True and not execution.get("cancelled")
            and not execution.get("timed_out"), "Native execution is not a complete success")
    sha = variant["input_sha256"]
    require(item["input_sha256"] == sha == file_digest(attempt / "design.ind"), "Input deck SHA-256 differs")
    require(execution["parameters"] == dict(fingerprint, input_sha256=sha), "Execution fingerprint differs")
    hashes = item["output_sha256"]
    require("out.tmn" in hashes and marker["output_sha256"] == hashes, "Native output index differs")
    require(all(file_digest(safe_join(attempt, name)) == value for name, value in hashes.items()),
            "Native output SHA-256 differs")
    require(file_digest(attempt / "log.txt") == item["native_log_sha256"], "Native log SHA-256 differs")
    with (attempt / "out.tmn").open(encoding="ascii") as stream:
        indexes = [int(s) for s in next(stream).split(":", 1)[1].split()]
        masks = [int(s) for s in next(stream).split(":", 1)[1].split()]
    require(indexes == list(range(1, 61)) and masks == NATIVE_MASKS, "Native trace monitor layout differs")
    data, timings = validate_trace(attempt)
    require(all(all(math.isfinite(x) for x in window) for window in data.values()), "Nonfinite native trace")
    require(timings["time_step_ct_um"] == item["time_step_ct_um"]
            and timings["final_ct_um"] == item["final_ct_um"], "Native timing index differs")
    return data, timings


def audit_anchor(record, artifacts, args, fingerprint):
    if not record:
        return {"status": "p0_record_missing", "variants": {}}
    result = {"status": "p0_pair_incomplete", "p0_status": record["status"], "variants": {}}
    roots = {"new_native": args.p0_native / "runs" if args.p0_native else None,
             "cpu_benchmark": args.p0_native / "cpu_benchmark" if args.p0_native else None,
             "strict_history": args.history / "02_fullwave_convergence" if args.history else None}
    native = {}
    for role, item in record["variants"].items():
        root_key = item.get("evidence_root", item["source"])
        result["variants"][role] = entry = dict(source=root_key, evidence_path=item["evidence_path"])
        root = roots[root_key]
        if root is None:
            entry["status"] = "awaiting_evidence_root"
            continue
        try:
            native[role] = audit_variant(root, item, artifacts[role], fingerprint)
        except (ValueError, OSError, KeyError, StopIteration, IndexError) as error:
            entry.update(status="evidence_rejected", reason=str(error))
            continue
        entry.update(status="native_evidence_verified", **native[role][1])
    statuses = {v["status"] for v in result["variants"].values()}
    if "evidence_rejected" in statuses:
        result["status"] = "p0_evidence_rejected"
    elif "awaiting_evidence_root" in statuses:
        result["status"] = "p0_evidence_unchecked"
    elif set(native) == set(ROLE_ORDER) and record["status"] in ELIGIBLE_P0:
        times = {(t["time_step_ct_um"], t["final_ct_um"]) for _, t in native.values()}
        observations = optical_results(native["pair"][0], native["control"][0])
        valid = {r["scope"] for r in observations if r["port"] == "P2" and r["distance_um"] == 10.0
                 and r["status"] == "relative_candidate"}
        result["status"] = ("p0_matched_evidence_verified" if len(times) == 1
                            and valid == {"fund", "guided_relative_only"} else "p0_pair_quality_rejected")
    elif set(native) == {"control"}:
        result["status"] = "p0_reference_only_verified"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("matrix", "generate", "validate", "dry-run"))
    parser.add_argument("--scope", choices=("neighborhood", "base", "all"), default="neighborhood")
    parser.add_argument("--p0-manifest", type=Path, default=P0_STUDY / "simulation_manifest.json")
    parser.add_argument("--p0-native", type=Path)
    parser.add_argument("--history", type=Path)
    parser.add_argument("--install", type=Path)
    parser.add_argument("--fields", type=Path)
    parser.add_argument("--save-checkpoint", action="store_true",
                        help="Atomically save the dry-run catalog under _p1_generated.")
    args = parser.parse_args()
    rows = matrix()
    if args.action == "matrix":
        write_matrix(rows)
        return
    if args.save_checkpoint and args.action != "dry-run":
        parser.error("--save-checkpoint is only for dry-run")
    verify_matrix(rows)
    lock = read_json(HERE / "p1_config_lock.json")
    manifest = read_official_manifest(lock, args.p0_manifest)
    fingerprint = lock["input_fingerprint"]
    verified_inputs = verify_local_inputs(args, fingerprint)
    run_cases = select_cases(rows, args.scope)
    p0_cases = {r["case_id"]: r for r in manifest["cases"]}
    prepared = []
    for row in run_cases:
        decks, variants = decks_for(row, fingerprint)
        require(variants["control"]["cache_key_sha256"] != variants["pair"]["cache_key_sha256"],
                "Reference and crossing have the same cache key")
        if args.action in ("generate", "validate"):
            persist_decks(row, decks, variants, args.action == "generate")
            continue
        for role in ROLE_ORDER:
            variants[role]["depends_on"] = ([f'{row["case_id"]}/control'] if role == "pair" else [])
        planned = dict(row, variants=variants, status="dry_run_blocked",
                       origin="p1_preparation", result_status="no_p1_native_evidence")
        if Decimal(row["angle_deg"]) in ANCHORS:
            reuse = audit_anchor(p0_cases.get(row["case_id"]), variants, args, fingerprint)
            planned["p0_reuse"] = reuse
            planned["next_action"] = ("reuse_verified_p0_pair" if reuse["status"] == "p0_matched_evidence_verified"
                                      else "resolve_p0_evidence_before_any_dispatch")
        else:
            planned["next_action"] = ("await_native_window_release" if row["wave"] == 1
                                      else "await_prior_wave_and_native_window_release")
        prepared.append(planned)
    if args.action != "dry-run":
        print(f"{args.action}: {len(run_cases)} matched configurations / {2*len(run_cases)} decks; "
              f"{verified_inputs}; no native dispatch.")
        return
    series = {}
    for case in sorted(prepared, key=lambda r: Decimal(r["angle_deg"])):
        series.setdefault(case["series"], []).append(case["case_id"])
    checkpoint = dict(schema_version=2, scope=args.scope, status="p1_preparation_only",
                      p0_config_commit=lock["p0_commit"],
                      p0_evidence_manifest_sha256=file_digest(args.p0_manifest),
                      p0_final_handoff=lock["p0_handoff_at_pin"],
                      dispatch_authorization="pending_p2_exit_and_coordinator_release",
                      dispatch_profile=lock["dispatch_profile"],
                      local_input_status=verified_inputs, generated_pair_configuration_count=len(prepared),
                      native_p1_launches=0, native_p1_results=0, series=series, cases=prepared)
    if args.save_checkpoint:
        output = HERE / "_p1_generated" / f"checkpoint_{args.scope}.json"
        output.parent.mkdir(exist_ok=True)
        rs.write_json(output, checkpoint)
    print(json.dumps(checkpoint, indent=2))
    unsuccessful = {"p0_evidence_rejected", "p0_pair_quality_rejected"}
    if any(r.get("p0_reuse", {}).get("status") in unsuccessful for r in prepared):
        return 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError) as error:
        sys.exit(f"P1 preparation failed: {error}")

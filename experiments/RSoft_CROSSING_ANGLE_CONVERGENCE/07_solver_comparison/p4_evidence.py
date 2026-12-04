"""Pin archived BeamPROP and FullWAVE evidence for P4."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STUDY = HERE.parent.relative_to(ROOT).as_posix()
PHASE3 = "experiments/RSoft_OPTICAL_VALIDATION_PHASE3"
P0 = "a126185ffbc610d494368a7a914739bc673230d7"
P1 = "ed8c7409e2b86be7aedcee75f1f8d30ec44fa673"
P2 = "db049187d471e78d94a993780cc4e890180a6260"
TARGETS = (5, 7.5, 10, 12.5, 15, 20, 25, 30, 35, 40, 45)
EXPLORATORY = (50, 55, 60)
P2_DIR = f"{STUDY}/02_beamprop_angle_sweep"
P1_DIR = f"{STUDY}/03_fullwave_angle_sweep"


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def blob(commit, path):
    return git("cat-file", "blob", f"{commit}:{path}")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def csv_rows(commit, path):
    return list(csv.DictReader(io.StringIO(blob(commit, path).decode("utf-8-sig"))))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def matches(data, digest):
    # Git can store normalized LF for a text file archived with native CRLF.
    return sha(data) == digest or sha(data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")) == digest


def read_monitor(data):
    lines = data.decode("ascii").splitlines()
    require(lines[1].split()[2:] == ["1", "0", "1", "1", "2", "2", "2"], "unexpected BPM paths")
    require(lines[3].split()[2:] == ["1", "0", "1", "1", "1", "1", "1"], "unexpected BPM tilts")
    rows = [tuple(map(float, line.split())) for line in lines[5:] if line.strip()]
    require(all(len(row) == 8 and all(map(math.isfinite, row)) for row in rows), "bad BPM sample")
    require(len(rows) > 1 and all(a[0] < b[0] for a, b in zip(rows, rows[1:])), "bad BPM sampling")
    return rows


def historical_45():
    root = f"{PHASE3}/05_crossing_database"
    row = dict(angle_deg="45", stage="phase3_corrected_45_context", grid_um="0.125", step_um="0.35",
               length_um="52", boundary="BC_STBC", pade_order="2", pad_um="24",
               grid_shift_fraction_xy="0", guide_normal_width_um="7", oblique_x_width_um=str(7*math.sqrt(2)))
    for role in ("pair", "control"):
        prefix = f"{root}/a45_g0.125_z0.35_p24_pa2_{role}"
        markers = [p for p in git("ls-tree", "-r", "--name-only", P0, prefix).decode().splitlines()
                   if p.endswith("/success.json")]
        require(len(markers) == 1, f"{prefix} success marker ambiguity")
        claim = json.loads(blob(P0, markers[0]))
        path = f"{markers[0].rsplit('/', 1)[0]}/{claim['attempt']}"
        native = json.loads(blob(P0, f"{path}/execution.json"))
        row.update({f"{role}_evidence": path, f"{role}_design_sha256": native["parameters"]["input_sha256"],
                    f"{role}_monitor_sha256": claim["output_sha256"]["out.mon"],
                    f"{role}_log_sha256": sha(blob(P0, f"{path}/log.txt"))})
    return row


def pair_record(row):
    angle = float(row["angle_deg"])
    commit = P0 if row["pair_evidence"].startswith(PHASE3) else P2
    samples = {}
    record = {key: row[key] for key in ("angle_deg", "stage", "grid_um", "step_um", "pad_um",
                                         "pade_order", "boundary", "grid_shift_fraction_xy")}
    record.update(evidence_commit=commit, p4_status="unavailable_forward_BPM",
                  reflection_status="unavailable_forward_BPM")
    for role in ("pair", "control"):
        path = row[f"{role}_evidence"]
        meta = json.loads(blob(commit, f"{path}/execution.json"))
        require(meta["success"], f"{path} did not complete")
        params = meta["parameters"]
        record[f"{role}_evidence"] = path
        for kind, filename in (("design", "design.ind"), ("monitor", "out.mon"), ("log", "log.txt")):
            data = blob(commit, f"{path}/{filename}")
            locked = row[f"{role}_{kind}_sha256"]
            require(matches(data, locked), f"{path}/{filename} SHA-256 mismatch")
            record[f"{role}_{kind}_sha256"] = locked
            if kind == "monitor":
                samples[role] = read_monitor(data)
            elif kind == "design":
                segment = data.decode("ascii").split("segment 2", 1)[1].split("end segment", 1)[0]
                width = float(re.search(r"begin\.width = ([\d.]+)", segment)[1])
                end_width = float(re.search(r"end\.width = ([\d.]+)", segment)[1])
                is_active = "PROF_STEPINDEX" in segment and "PROF_INACTIVE" not in segment
                require(is_active == (role == "pair"), f"{path} tilted guide role")
                require(all(math.isclose(w * math.cos(math.radians(angle)), 7.0, abs_tol=1e-10)
                            for w in (width, end_width)), f"{path} invalid normal width")
                require("launch_file = basis0.dat" in data.decode("ascii"), f"{path} unexpected launch")
        require(params["input_sha256"] == record[f"{role}_design_sha256"], f"{path} wrong launch deck")
        record[f"{role}_basis_sha256"] = json.dumps(params["auxiliary_sha256"], sort_keys=True)
        record[f"{role}_solver_sha256"] = params["solver_sha256"]
        record[f"{role}_options"] = json.dumps(params["options"], sort_keys=True)

    for field in ("basis_sha256", "solver_sha256", "options"):
        require(record[f"pair_{field}"] == record[f"control_{field}"], f"{angle} unmatched {field}")
    control, pair = samples["control"], samples["pair"]
    require([r[0] for r in control] == [r[0] for r in pair], f"{angle} unmatched BPM sample positions")
    length = float(row["length_um"])
    tangent = math.tan(math.radians(angle))
    eligible = [i for i, sample in enumerate(pair) if (sample[0] - length / 2) * tangent >= 20]
    require(bool(eligible), f"{angle} has no separated BPM sample")
    tail = eligible[-4:]
    last = tail[-1]
    z = pair[last][0]
    rel_z = z - length / 2
    require(pair[0][0] == 0 and min(pair[0][1], control[0][1]) > 0.01
            and math.isclose(pair[0][1], control[0][1], rel_tol=1e-5)
            and abs(pair[0][5]) / pair[0][1] <= 1e-6, f"{angle} invalid BPM input")
    if "output_monitor_z_um" in row:
        require(float(row["output_monitor_z_um"]) == z, f"{angle} incorrect archived endpoint")
    record.update(separated_tail_samples=len(tail), length_um=length, source_z_centered_um=-length / 2, output_z_native_um=z,
                  output_z_centered_um=rel_z, output_center_separation_x_um=rel_z * tangent,
                  tilted_endpoint_arclength_um=rel_z / math.cos(math.radians(angle)),
                  pair_input_fund_overlap=pair[0][1], control_input_fund_overlap=control[0][1],
                  pair_input_oblique_overlap=pair[0][5] / pair[0][1],
                  p2_mode0_power_per_input=pair[last][1] / pair[0][1],
                  p2_mode1_power_per_input=pair[last][3] / pair[0][1],
                  p2_mode2_power_per_input=pair[last][4] / pair[0][1])
    for name, through, side in (("fund", (1,), (5,)), ("scalar3", (1, 3, 4), (5, 6, 7))):
        il = -10 * math.log10((sum(pair[last][k] for k in through) / pair[0][1]) /
                              (sum(control[last][k] for k in through) / control[0][1]))
        side_tail = [sum(pair[i][k] for k in side) / pair[0][1] for i in tail]
        blank = sum(control[last][k] for k in side) / control[0][1]
        floor = max(blank, max(side_tail) - min(side_tail)) if len(tail) >= 2 else None
        resolved = floor is not None and floor > 0 and side_tail[-1] >= 10 * floor
        if "fund_extra_il_db" in row:
            key = "fund" if name == "fund" else "guided"
            require(math.isclose(il, float(row[f"{key}_extra_il_db"]), abs_tol=1e-12),
                    f"{angle} BPM loss disagrees with pinned table")
            archived_status = row[f"{key}_p3_status"]
            require(resolved == (archived_status == "candidate_above_background"),
                    f"{angle} BPM P3 state disagrees with pinned table")
        status = "candidate_above_background" if resolved else "conditional_floor" if floor else "insufficient_tail"
        record.update({f"{name}_il_db": il, f"{name}_p3_blank_power": blank, f"{name}_p3_floor_power": floor,
                       f"{name}_p3_threshold_db": 10 * math.log10(10 * floor) if floor else None,
                       f"{name}_p3_candidate_db": 10 * math.log10(side_tail[-1]) if resolved else None,
                       f"{name}_p3_status": status})
    return record


def evidence_records():
    base = csv_rows(P2, f"{P2_DIR}/beamprop_baseline_native.csv")
    controls = csv_rows(P2, f"{P2_DIR}/beamprop_convergence_native.csv")
    rows = [row for row in base if float(row["angle_deg"]) in TARGETS]
    rows.extend(row for row in controls if float(row["angle_deg"]) in TARGETS
                and row["stage"] == "fine_grid_and_step"
                and float(row["grid_um"]) == 0.0875 and float(row["step_um"]) == 0.125)
    require(len(rows) == 16 and all(r["state"] == "paired_native" for r in rows), "incomplete P2 lock")
    return [pair_record(row) for row in sorted(rows + [historical_45()],
            key=lambda r: (float(r["angle_deg"]), r["stage"]))]


def fullwave_snapshot():
    data = json.loads(blob(P1, f"{P1_DIR}/p1_native_checkpoint.json"))
    forty = [row for row in data["cases"] if float(row["angle_deg"]) == 40]
    require(len(forty) == 5, "unexpected P1 40-degree target count")
    p0 = csv_rows(P0, f"{STUDY}/04_mesh_convergence/p0_native_observables.csv")
    return dict(p0_commit=P0, p1_commit=P1, p2_commit=P2,
                p1_cases_40deg=forty,
                p0_45deg_p2_p3=[r for r in p0 if float(r["angle_deg"]) == 45
                    and float(r["distance_um"]) == 10 and r["port"] in ("P2", "P3")])

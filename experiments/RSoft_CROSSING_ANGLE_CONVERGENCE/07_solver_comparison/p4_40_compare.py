"""Reproduce the 40-degree P4 comparison using only archived monitors."""
import argparse
import io
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

from p4_alignment import deembed, p3_reading
from p4_evidence import (HERE, P0, P1_DIR, P2, P2_DIR, PHASE3, ROOT, blob, csv_rows,
                         matches, pair_record, read_monitor, require, sha)

sys.path.insert(0, str(ROOT / PHASE3 / "scripts"))
from reduce_crossings import native_tmn

FIRST = "69848819b978aec9b2948c6e319bc2ec5f0fd62a"
SNAPSHOT = "6e445e5"
CASE = "a40_g0.24"


def archived_case(commit):
    index = json.loads(blob(commit, f"{P1_DIR}/p1_native_checkpoint.json"))
    return next(row for row in index["cases"] if row["case_id"] == CASE)


def load_fullwave(root):
    first, current = archived_case(FIRST), archived_case(SNAPSHOT)
    require(first["status"] == current["status"] == "p1_matched_verified"
            and first["variants"] == current["variants"], "P1 snapshots disagree")
    lock = json.loads(blob(FIRST, f"{P1_DIR}/p1_config_lock.json"))
    parameters = lock["input_fingerprint"]
    return load_fullwave_evidence(root, first["variants"], parameters), first, parameters


def load_fullwave_evidence(root, variants, parameters):
    roles = {}
    for role, record in variants.items():
        folder = root / record["evidence_path"]
        files = dict(record["output_sha256"], **{"design.ind": record["input_sha256"],
                     "execution.json": record["execution_sha256"], "log.txt": record["native_log_sha256"]})
        for name, digest in files.items():
            require(sha((folder / name).read_bytes()) == digest, f"invalid {role} {name} hash")
        execution = json.loads((folder / "execution.json").read_bytes())
        require(execution["success"] and execution["return_code"] == 0
                and execution["parameters"] == dict(parameters, input_sha256=record["input_sha256"]),
                f"native parameters disagree for {role}")
        for name, digest in parameters["auxiliary_sha256"].items():
            require(sha((folder / name).read_bytes()) == digest, f"invalid {role} {name} hash")
        deck = (folder / "design.ind").read_text(encoding="ascii")
        monitors = {int(c): dict(re.findall(r"(?m)^\s*([\w.]+) = ([^\n]+)$", body))
                    for c, body in re.findall(r"(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor", deck)}
        with (folder / "out.tmn").open(encoding="ascii") as source:
            header = [list(map(int, source.readline().split(":", 1)[1].split())) for _ in range(3)]
            times = np.loadtxt(source, usecols=0)
        require(len(times) >= 2 and np.all(np.diff(times) > 0)
                and math.isclose(times[-1], record["final_ct_um"], abs_tol=1e-5), "incomplete time trace")
        acquired = {j: monitors[c] for j, mask, c in zip(*header)
                    if int(monitors[c]["monitoroutputmask"]) == mask}
        require(list(acquired) == list(range(1, 61)) and all(len(a) == 60 for a in header),
                "requested monitor and native columns disagree")
        roles[role] = dict(root=folder, trace=native_tmn(folder), monitors=acquired, deck=deck, times=times)
    c, p = roles["control"], roles["pair"]
    drop_guide = re.sub(r"(?ms)^segment 2\n.*?^end segment\n\n", "", p["deck"])
    renumber = re.sub(r"(?m)^time_monitor (\d+)$", lambda m: f"time_monitor {int(m[1])-1}", drop_guide)
    require(renumber == c["deck"] and c["monitors"] == p["monitors"]
            and np.array_equal(c["times"], p["times"]), "FullWAVE pair is not configuration matched")
    return roles


def powers(roles, columns, mask=1024):
    return {role: [sum(data["trace"][j, mask][window] for j in columns) for window in (2, 0)]
            for role, data in roles.items()}


def layout(monitor):
    x, y, z, phi, width, height = [float(monitor[key]) for key in
        ("begin.x", "begin.y", "begin.z", "phi", "begin.width", "begin.height")]
    rad = math.radians(phi)
    return dict(x_um=x, y_um=y, z_um=z, phi_deg=phi, normal_x=math.sin(rad), normal_y=0,
                normal_z=math.cos(rad), aperture_width_um=width, aperture_height_um=height)


def fullwave_ports(roles):
    result = []
    monitors = roles["pair"]["monitors"]
    theta = math.radians(40)
    for j, distance in enumerate((8, 10, 12)):
        gap = distance * math.sin(theta) - 8 * math.cos(theta) - 3.5
        base = 10 * j
        for label, offset in (("P2", 1), ("P3", 3), ("P4", 5), ("reflection", 7), ("P1", 9)):
            k = base + offset
            pin = powers(roles, [base + 9])
            out = powers(roles, [k])
            flux = powers(roles, [k + 1], 128)
            valid = min(*pin["pair"], *pin["control"]) >= 0.01
            require(valid, "FullWAVE input fails the native incident threshold")
            pair = [a/b for a, b in zip(out["pair"], pin["pair"])]
            control = [a/b for a, b in zip(out["control"], pin["control"])]
            status = "native_input"
            loss = drift = limit = candidate = None
            if label == "P2":
                windows = [deembed(pin["pair"][i], out["pair"][i], pin["control"][i],
                                   out["control"][i]) for i in range(2)]
                loss, drift, status = windows[-1], abs(windows[-1] - windows[0]), "relative_candidate"
            elif label in ("P3", "P4", "reflection"):
                signal = p3_reading(pair, control, available=True, valid_incident=valid)
                status, limit, candidate = (signal[key] for key in
                    ("status", "conditional_threshold_db", "value_db"))
            result.append(dict(distance_um=distance, port=label, monitor_ordinal=k, **layout(monitors[k]),
                coordinates="native_deck_registered; realized sample grid not exported",
                aperture_clearance_to_other_core_um=gap, pair_input_late=pin["pair"][-1],
                control_input_late=pin["control"][-1], pair_input_early=pin["pair"][0],
                control_input_early=pin["control"][0], pair_late_ratio=pair[-1], control_late_ratio=control[-1],
                pair_early_ratio=pair[0], control_early_ratio=control[0], pair_late_signed_flux=flux["pair"][-1],
                control_late_signed_flux=flux["control"][-1], status=status, fundamental_extra_il_db=loss,
                tail_delta_il_db=drift, conditional_xt_threshold_db=limit, accepted_xt_db=candidate))
    return result


def field_grid(data):
    lines = data.splitlines()
    axes = tuple(tuple(float(v) for v in line.split()[:3]) for line in lines[2:4])
    field = np.loadtxt(io.BytesIO(data), skiprows=4)
    require(field.shape == (int(axes[1][0]), int(axes[0][0])), "reference field shape mismatch")
    return axes, field.ravel()


def mode_diagnostic(roles, bpm):
    rows = [blob(P0, f"{PHASE3}/00_baseline_audit/reference_fields/basis{i}.dat") for i in range(3)]
    hashes = json.loads(bpm[0]["pair_basis_sha256"])
    require(all(matches(raw, hashes[f"basis{i}.dat"]) for i, raw in enumerate(rows)), "wrong BPM fields")
    require(all(row["pair_basis_sha256"] == bpm[0]["pair_basis_sha256"] for row in bpm),
            "BeamPROP basis varies across controls")
    frames = [[field_grid(raw) for raw in rows]]
    folder = roles["pair"]["root"]
    for axis in ("x", "y"):
        frames.append([field_grid((folder / f"mode_e{axis}.m{i:02d}").read_bytes()) for i in range(6)])
    axes = frames[0][0][0]
    require(all(grid == axes for frame in frames for grid, array in frame), "reference grid differs")
    scalar, ex, ey = [np.stack([a for grid, a in frame]) for frame in frames]
    norms = [np.linalg.norm(a, axis=1) for a in (scalar, ex, ey)]
    corr = (scalar / norms[0][:, None]) @ (ey / norms[2][:, None]).T
    six_in = powers(roles, range(49, 55))
    six_out = powers(roles, range(31, 37))
    ratios = {r: [b/a for a,b in zip(six_in[r], six_out[r])] for r in roles}
    il = [-10 * math.log10(p/c) for p,c in zip(ratios["pair"], ratios["control"])]
    return dict(field_sample_axes=axes, abs_normalized_scalar_Ey_correlation=np.abs(corr).tolist(),
                Ey_fraction_transverse_E_squared=(norms[2]**2 / (norms[1]**2 + norms[2]**2)).tolist(),
                p2_six_reference_late_powers={r: [roles[r]["trace"][i,1024][0] for i in range(31,37)]
                    for r in roles},
                p1_six_reference_late_powers={r: [roles[r]["trace"][i,1024][0] for i in range(49,55)]
                    for r in roles},
                p2_to_p1_six_mode_window_ratios=ratios, six_mode_relative_extra_il_db=il[-1],
                six_mode_tail_delta_il_db=abs(il[-1]-il[0]), common_three_mode_power_status="pending",
                absolute_six_mode_calibration_status="pending")


def beamprop_scan():
    rows = [r for table in ("beamprop_baseline_native.csv", "beamprop_convergence_native.csv")
            for r in csv_rows(P2, f"{P2_DIR}/{table}") if float(r["angle_deg"]) == 40]
    require(len(rows) == 24 and all(r["state"] == "paired_native" for r in rows), "P2 coverage changed")
    return [pair_record(row) for row in rows]


def compare(ports, bpm, modes):
    through = [r for r in ports if r["port"] == "P2"]
    fine = next(r for r in bpm if r["stage"] == "fine_grid_and_step" and r["grid_um"] == "0.0875")
    losses = [r["fund_il_db"] for r in bpm]
    baseline, center = bpm[0], through[1]
    items = []
    for r in through:
        d = float(r["distance_um"])
        items.append(dict(observable="P2_fundamental_relative_IL", port_distance_um=d,
            fullwave_result=r["fundamental_extra_il_db"], beamprop_baseline=baseline["fund_il_db"],
            beamprop_finest=fine["fund_il_db"],
            observed_difference_to_baseline=r["fundamental_extra_il_db"]-baseline["fund_il_db"],
            observed_difference_to_finest=r["fundamental_extra_il_db"]-fine["fund_il_db"],
            direct_delta_db=None, status="native_diagnostic_with_port_and_mesh_mismatch"))
    items.extend([
        dict(observable="P2_fullwave_six_mode_relative_IL", port_distance_um=10,
             fullwave_result=modes["six_mode_relative_extra_il_db"], status="solver_native_scope_only"),
        dict(observable="P2_beamprop_three_scalar_mode_relative_IL",
             beamprop_baseline=baseline["scalar3_il_db"], beamprop_finest=fine["scalar3_il_db"],
             status="solver_native_scope_only"),
        dict(observable="P2_common_modal_subset_relative_IL", status="pending_power_basis_qualification"),
        dict(observable="P3_forward_fundamental_XT", port_distance_um=10,
             beamprop_finest=fine["fund_p3_candidate_db"], status="fullwave_below_resolution; separate_conditional_floors"),
        dict(observable="P4_backward_fundamental_XT", port_distance_um=10,
             status="beamprop_unavailable; fullwave_below_resolution"),
        dict(observable="P1_backward_reflection", port_distance_um=10,
             status="beamprop_unavailable; fullwave_below_resolution"),
    ])
    gap = {name: selection["output_z_centered_um"] - center["z_um"]
           for name, selection in (("baseline", baseline), ("finest", fine))}
    near = {}
    for name, selection in (("baseline", baseline), ("finest", fine)):
        data = read_monitor(blob(selection["evidence_commit"], f"{selection['pair_evidence']}/out.mon"))
        positions = [s[0] - selection["length_um"]/2 for s in data]
        near[name] = []
        for row in through:
            closest = min(positions, key=lambda p: abs(p-row["z_um"]))
            near[name].append(dict(fullwave_z_um=row["z_um"], beamprop_nearest_native_z_um=closest,
                                   center_separation_um=closest*math.tan(math.radians(40))))
    return items, dict(beamprop_fund_il_span_db=max(losses)-min(losses),
          fullwave_fund_il_span_db=max(r["fundamental_extra_il_db"] for r in through)-
                                  min(r["fundamental_extra_il_db"] for r in through),
          output_z_gap_um=gap, beamprop_nearest_native_planes=near,
          fullwave_at_p2_center_same_z_guide_center_delta_x_um=10*math.tan(math.radians(40)),
          beamprop_source_centered_z_um=baseline["source_z_centered_um"])


def csv_bytes(rows):
    import csv
    stream = io.StringIO(newline="")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--p1-native-runs", type=Path, required=True, help="P1 native runs folder, read only")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    roles, case, lock = load_fullwave(args.p1_native_runs)
    ports = fullwave_ports(roles)
    bpm = beamprop_scan()
    modes = mode_diagnostic(roles, bpm)
    comparison, gaps = compare(ports, bpm, modes)
    exported = csv_rows(FIRST, f"{P1_DIR}/p1_same_grid_center_observables.csv")
    center = {r["scope"]: r for r in exported if r["case_id"] == CASE and r["port"] == "P2"}
    require(math.isclose(comparison[1]["fullwave_result"], float(center["fund"]["excess_il_db"]), abs_tol=1e-12)
            and math.isclose(modes["six_mode_relative_extra_il_db"],
                             float(center["guided_relative_only"]["excess_il_db"]), abs_tol=1e-12),
            "P1 center values did not reproduce")
    evidence = dict(p1_first_commit=FIRST, p1_control_snapshot=SNAPSHOT, p2_commit=P2,
                    fullwave_case=case, fullwave_input_fingerprint=lock, gaps=gaps, modes=modes)
    artifacts = {
        "p4_40_comparison.csv": csv_bytes(comparison), "p4_40_fullwave_ports.csv": csv_bytes(ports),
        "p4_40_beamprop_controls.csv": csv_bytes(bpm),
        "p4_40_evidence.json": (json.dumps(evidence, indent=2, allow_nan=False)+"\n").encode(),
    }
    for name, payload in artifacts.items():
        path = HERE / name
        if args.write and not path.exists():
            with path.open("xb") as out:
                out.write(payload)
        else:
            existing = path.read_bytes().replace(b"\r\n", b"\n")
            if name.endswith(".json") and existing != payload:
                # BLAS rounding in shape-only diagnostic varies by host.
                old = json.loads(existing)
                for key in ("abs_normalized_scalar_Ey_correlation", "Ey_fraction_transverse_E_squared"):
                    require(np.allclose(old["modes"].pop(key), evidence["modes"][key], atol=1e-13, rtol=0),
                            f"archived modal probe differs: {key}")
                current = json.loads(payload)
                for key in ("abs_normalized_scalar_Ey_correlation", "Ey_fraction_transverse_E_squared"):
                    del current["modes"][key]
                require(old == current, f"archived output differs: {name}")
            else:
                require(existing == payload, f"archived output differs: {name}")
    print(f"Verified {len(ports)} FullWAVE port rows, {len(bpm)} BeamPROP pairs and 3x6 modal shape checks")


if __name__ == "__main__":
    main()

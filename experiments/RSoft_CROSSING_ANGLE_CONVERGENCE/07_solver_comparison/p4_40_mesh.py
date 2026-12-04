"""Compare the two archived FullWAVE 40-degree grids on the same requested ports."""
import argparse
import json
import math
from pathlib import Path
import re

import numpy as np

from p4_40_compare import (csv_bytes, field_grid, fullwave_ports, load_fullwave,
                           load_fullwave_evidence, mode_diagnostic)
from p4_evidence import HERE, P0, P1_DIR, PHASE3, blob, csv_rows, require

P1_FINE_VISIBLE_SNAPSHOT = "8af42351243462a1eb00a7ff249a2d4a95a7c03f"
FINE_ARCHIVE = "64992e0abcab663f110cfdd4883c2fff465450f9"
FINE_CASE = "a40_g0.18"
FINE = {
    "control": {
        "evidence_path": "a40_g0.18_control/10f01f445c4752dd/attempt-1796350053850976400",
        "input_sha256": "b0807e5fe3fd30ea7bb1c7825eb24a367a03c2e915c51c056d17bdfb6847ec4e",
        "execution_sha256": "0b14183dde7144824301e7346bde28d61ca96862336a56d3ae3629de4f6277ed",
        "native_log_sha256": "206aa96be2c01f99078518a13a5b66a82264219647fa271459878c19739496f1",
        "output_sha256": {
            "out.tmn": "b0788d12d0d5d42b80645f32a985fffabd671722a0c805118d06848fe054e4f8",
            "out.ptm": "2854e54b9716a88857c188dde7584b064065f69be1ec8c12ad0560a442a85d25",
            "out.txt": "244d608bcc088a2c30c0c9f690512a821a0857d6e0a5deaffad1932f75fd8d96",
            "out.dataindex": "4258a71f21c87bb576f9d9a58fcc1ada41e24fe9dd8fdf162b5eb017a20dbeb3",
        },
        "final_ct_um": 149.8313,
    },
    "pair": {
        "evidence_path": "a40_g0.18_pair/af405b8b22ada8b7/attempt-1796350303949115400",
        "input_sha256": "3186f2419065959cbe8e8a3ed876b8fc235d717f2129007d71afd01ff05e0018",
        "execution_sha256": "0b903da9564815089ba731b4b8525a38a1e620dd321d2089ba11192021cc5ab1",
        "native_log_sha256": "ad508ae3f63b09c3ec4f29c29490be9f4d137f63bb302be0e45c17b761524aaf",
        "output_sha256": {
            "out.tmn": "500b577ae2c74ea3add38152de80c8bbab7ad8a2890bcea32a68675d4a456081",
            "out.ptm": "0ab4738084c5a6028d68f22660e2d41ef657a0e5aec0aa915573fe9eba74fda0",
            "out.txt": "9b1e65bc92a1004e5c820b3e9df9b959a9bc507e1fea394aa905ba96789c5256",
            "out.dataindex": "7f46725871b9a3f692b3e6df626a034aca95ab213261385baeb98017dd97e9e4",
        },
        "final_ct_um": 149.8313,
    },
}


def native_grid(roles, grid):
    result = {}
    for role, data in roles.items():
        log = (data["root"] / "log.txt").read_text(encoding="ascii", errors="replace")
        dt = re.search(r"FDTD Auto Time Step = ([\d.]+), Stability Limit = ([\d.]+)", log)
        shape = re.search(r"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)", log)
        for key in ("grid_size", "grid_size_y", "step_size"):
            require(re.search(rf"(?m)^{key} = ([\d.]+)$", data["deck"])[1] == str(grid), f"wrong {key}")
        final_ct = float(data["times"][-1])
        result[role] = dict(grid_um=grid, cdt_um=float(dt[1]), automatic_stability_limit_um=float(dt[2]),
                            native_grid_counts=[int(v) for v in shape.groups()],
                            monitor_final_ct_um=final_ct, monitor_sample_count=len(data["times"]))
    require(result["pair"] == result["control"], "native grid or time differs within pair")
    return result["pair"]


def compare_decks(coarse, fine):
    keys = r"(?m)^(grid_size|grid_size_y|step_size) = [\d.]+$"
    for role in coarse:
        reduced = [re.sub(keys, r"\1 = GRID", data[role]["deck"]) for data in (coarse, fine)]
        require(reduced[0] == reduced[1], f"uncontrolled change in {role} deck")
        require(coarse[role]["monitors"] == fine[role]["monitors"], f"monitor layout changed for {role}")


def polarization_shape(fine, correlations):
    # Fit a transverse linear combination on the already verified reference grid.
    # This establishes reference shapes only. Native traces do not supply complex E/H.
    folder = fine["pair"]["root"]
    fits = []
    for j, row in enumerate(correlations):
        modes = sorted(sorted(range(6), key=row.__getitem__, reverse=True)[:2])
        require(min(row[i] for i in modes) > .99, "unexpected polarization doublet")
        _, scalar = field_grid(blob(P0, f"{PHASE3}/00_baseline_audit/reference_fields/basis{j}.dat"))
        x, y = [np.column_stack([field_grid((folder / f"mode_e{axis}.m{i:02d}").read_bytes())[1]
                                 for i in modes]) for axis in ("x", "y")]
        target = np.concatenate((np.zeros_like(scalar), scalar))
        coeff, _, rank, _ = np.linalg.lstsq(np.vstack((x, y)), target, rcond=None)
        require(rank == 2, "degenerate reference fit")
        scale = np.linalg.norm(scalar)
        fits.append(dict(beamprop_basis=f"basis{j}.dat", fullwave_modes=[f"m{i:02d}" for i in modes],
                         real_E_shape_coefficients=coeff.tolist(),
                         Ex_residual_norm_per_scalar_norm=float(np.linalg.norm(x @ coeff)/scale),
                         Ey_shape_error_norm_per_scalar_norm=float(np.linalg.norm(y @ coeff-scalar)/scale),
                         transfer_status="reference_geometry_only; no calibrated complex E_H monitor phasors"))
    return fits


def comparison(ports_by_grid, modes_by_grid, bpm):
    rows = []
    baseline = next(r for r in bpm if r["stage"] == "baseline")
    finest = next(r for r in bpm if r["stage"] == "fine_grid_and_step" and r["grid_um"] == "0.0875")
    for a, b in zip(*ports_by_grid):
        require((a["port"], a["distance_um"]) == (b["port"], b["distance_um"]), "port order differs")
        port, distance = a["port"], a["distance_um"]
        if port == "P2":
            x, y = [r["fundamental_extra_il_db"] for r in (a, b)]
            rows.append(dict(port=port, distance_um=distance, quantity="fundamental_relative_IL",
                fullwave_024_db=x, fullwave_018_db=y, fullwave_018_minus_024_db=y-x,
                tail_delta_024_db=a["tail_delta_il_db"], tail_delta_018_db=b["tail_delta_il_db"],
                bpm_baseline_db=float(baseline["fund_il_db"]), bpm_finest_db=float(finest["fund_il_db"]),
                diagnostic_018_minus_bpm_baseline_db=y-float(baseline["fund_il_db"]),
                diagnostic_018_minus_bpm_finest_db=y-float(finest["fund_il_db"]),
                status="same_requested_fullwave_ports; BPM planes and solver settings differ"))
        if port in ("P3", "P4"):
            rows.append(dict(port=port, distance_um=distance, quantity="fundamental_directional_XT",
                fullwave_024_db=a["accepted_xt_db"], fullwave_018_db=b["accepted_xt_db"],
                fullwave_024_floor_db=a["conditional_xt_threshold_db"],
                fullwave_018_floor_db=b["conditional_xt_threshold_db"],
                fullwave_024_status=a["status"], fullwave_018_status=b["status"],
                status="configuration_dependent_floor; matched solver comparison not available"))
    x, y = [m["six_mode_relative_extra_il_db"] for m in modes_by_grid]
    rows.append(dict(port="P2", distance_um=10, quantity="fullwave_six_mode_relative_IL",
                     fullwave_024_db=x, fullwave_018_db=y, fullwave_018_minus_024_db=y-x,
                     status="same FullWAVE six-mode scope only"))
    rows.append(dict(port="P2", distance_um=10, quantity="common_TM_three_mode_relative_IL",
                     status="calibrated complex projection pending"))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p1-native-runs", type=Path, required=True)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    coarse, coarse_case, lock = load_fullwave(args.p1_native_runs)
    index = json.loads(blob(FINE_ARCHIVE, f"{P1_DIR}/p1_native_checkpoint.json"))
    case = next(row for row in index["cases"] if row["case_id"] == FINE_CASE)
    require(case["status"] == "p1_matched_verified"
            and all(all(case["variants"][role][key] == value for key, value in record.items())
                    for role, record in FINE.items()), "P1 archive differs from the explicit fine-grid file pins")
    fine = load_fullwave_evidence(args.p1_native_runs, FINE, lock)
    compare_decks(coarse, fine)
    grids = (native_grid(coarse, .24), native_grid(fine, .18))
    require(grids[0]["cdt_um"] != grids[1]["cdt_um"], "unexpected fixed time step")
    bpm_commit = "c58cbc9c8c60c2a29e63517e0bd1acd3d1b79d87"
    bpm_rows = csv_rows(bpm_commit, f"{HERE.relative_to(HERE.parents[2]).as_posix()}/p4_40_beamprop_controls.csv")
    require(len(bpm_rows) == 24, "archived BeamPROP comparison coverage changed")
    ports = [fullwave_ports(config) for config in (coarse, fine)]
    projections = [mode_diagnostic(config, bpm_rows) for config in (coarse, fine)]
    fit = polarization_shape(fine, projections[1]["abs_normalized_scalar_Ey_correlation"])
    for entry in fit:
        entry["real_E_shape_coefficients"] = [float(f"{v:.11g}") for v in entry["real_E_shape_coefficients"]]
        for key in ("Ex_residual_norm_per_scalar_norm", "Ey_shape_error_norm_per_scalar_norm"):
            entry[key] = float(f"{entry[key]:.11g}")
    rows = comparison(ports, projections, bpm_rows)
    center = next(r for r in rows if r["port"] == "P2" and r["distance_um"] == 10
                  and r["quantity"] == "fundamental_relative_IL")
    require(math.isclose(center["fullwave_018_db"], .05373169, abs_tol=5e-9, rel_tol=0)
            and math.isclose(projections[1]["six_mode_relative_extra_il_db"], .05181157,
                             abs_tol=5e-9, rel_tol=0), "independent 0.18 um checkpoint differs")
    native_ports = [dict(grid_um=grid, **row) for grid, section in zip((.24, .18), ports) for row in section]
    evidence = dict(coarse_case_id=coarse_case["case_id"], fine_case_id=FINE_CASE,
                    p1_fine_visible_snapshot=P1_FINE_VISIBLE_SNAPSHOT,
                    p1_fine_archive_commit=FINE_ARCHIVE,
                    fine_source="independently verified native files matched to the P1 archive",
                    fine_native=FINE, reused_fullwave_input_fingerprint=lock, grid_and_time=grids,
                    beamprop_p4_archive=bpm_commit,
                    fullwave_six_mode_relative_ratios_by_grid=[p["p2_to_p1_six_mode_window_ratios"]
                                                                for p in projections],
                    polarization_shape_fit=fit)
    output = {"p4_40_mesh_comparison.csv": csv_bytes(rows),
              "p4_40_mesh_fullwave_ports.csv": csv_bytes(native_ports),
              "p4_40_mesh_evidence.json": (json.dumps(evidence, indent=2, allow_nan=False) + "\n").encode()}
    for name, data in output.items():
        path = HERE / name
        if args.write and not path.exists():
            with path.open("xb") as f:
                f.write(data)
        else:
            require(path.read_bytes().replace(b"\r\n", b"\n") == data, f"archive drift: {name}")
    print(f"Verified two native pairs, {len(native_ports)} port observations and {len(fit)} reference fits")


if __name__ == "__main__":
    main()

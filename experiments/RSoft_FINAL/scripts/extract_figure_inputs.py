"""Extract presentation-sized input tables from completed RSoft studies."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

FINAL = Path(__file__).resolve().parents[1]
DATA = FINAL / "figures/data"
PHASE1 = "RSoft_OPTICAL_VALIDATION_1024"
MODE_RUNS = {
    "straight": "01_mode_analysis/g0.25_p24/c97c680e237423a7/attempt-1796043080820355800",
    "positive": "03_bending_loss/fund_r15000_g0.35_p32_pml10/6b50cc190e3a09bf/attempt-1796043290782043500",
    "negative": "03_bending_loss/fund_r-15000_g0.35_p32_pml10/13e517ad89949df7/attempt-1796043320012500500",
}


def native_grid(path):
    """Read the real longitudinal flux of an RSoft plane in native x-major order."""
    with path.open() as stream:
        stream.readline()
        stream.readline()
        nx, xmin, xmax, _, kind, neff, *_ = stream.readline().split()
        ny, ymin, ymax, *_ = stream.readline().split()
        if kind not in {"OUTPUT_REAL_3D", "OUTPUT_REAL_IMAG_3D"}:
            raise ValueError(f"Unsupported field type {kind} in {path}")
        x = np.linspace(float(xmin), float(xmax), int(nx))
        y = np.linspace(float(ymin), float(ymax), int(ny))
        field = np.loadtxt(stream).reshape(len(x), len(y), -1)[..., 0].T
    return x, y, field, float(neff)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase1-root", type=Path)
    args = parser.parse_args()
    possible = [FINAL.parent / PHASE1, FINAL.parent.parent / "仿真" / PHASE1]
    phase1 = args.phase1_root or next((p for p in possible if (p / "optical_database.json").exists()), possible[0])
    phase3 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE3"
    phase4 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE4"
    DATA.mkdir(parents=True, exist_ok=True)
    index = {}

    def provenance(root, rel):
        path = root / rel
        return {"original": f"experiments/{root.name}/{rel}",
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

    for rel, dest in {
        "02_propagation_loss/attenuation_fit.json": "propagation_fit.json",
        "03_bending_loss/bend_arc_loss_envelope.csv": "bend_arc_envelope.csv",
        "04_mode_mismatch/fundamental_overlap.csv": "fundamental_overlap.csv",
        "07_interlayer_coupling/parallel_green_overlap.csv": "parallel_green_overlap.csv",
        "07_interlayer_coupling/parallel_supermodes.csv": "parallel_supermodes.csv",
    }.items():
        target = DATA / dest
        if dest == "fundamental_overlap.csv":
            columns = ["junction", "fundamental_subspace_mean_power", "mismatch_db", "conversion_to_straight_higher"]
            pd.read_csv(phase1 / rel)[columns].to_csv(target, index=False)
        else:
            shutil.copyfile(phase1 / rel, target)
        index[dest] = [provenance(phase1, rel)]

    modal_sources = []
    straight_rel = f"{MODE_RUNS['straight']}/out_sz.m00"
    x, y, sz, neff = native_grid(phase1 / straight_rel)
    xsel, ysel = abs(x) <= 12, abs(y) <= 12
    xx, yy = np.meshgrid(x[xsel], y[ysel])
    # Values are raw longitudinal power density, cropped to the display window.
    pd.DataFrame({"x_um": xx.ravel(), "y_um": yy.ravel(),
                  "sz_native": sz[np.ix_(ysel, xsel)].ravel()}).to_csv(DATA / "fundamental_mode_field.csv", index=False)
    index["fundamental_mode_field.csv"] = [provenance(phase1, straight_rel)]

    mode_table = "01_mode_analysis/femsim_modes.csv"
    modes = pd.read_csv(phase1 / mode_table)
    guided = modes[modes.source.eq("g0.25_p24") & modes.guided_vs_cladding]
    maps = []
    map_paths = [provenance(phase1, mode_table)]
    for row in guided.itertuples():
        rel = f"{MODE_RUNS['straight']}/out_sz.m{row.vector_index:02}"
        x, y, density, index_value = native_grid(phase1 / rel)
        if index_value != row.effective_index:
            raise ValueError(f"Mode effective index mismatch in {rel}")
        xi = np.flatnonzero(abs(x) <= 14)[::2]
        yi = np.flatnonzero(abs(y) <= 14)[::2]
        xx, yy = np.meshgrid(x[xi], y[yi])
        maps.append(pd.DataFrame({"vector_index": row.vector_index, "neff": index_value,
                                  "x_um": xx.ravel(), "y_um": yy.ravel(),
                                  "sz_native": density[np.ix_(yi, xi)].ravel()}))
        map_paths.append(provenance(phase1, rel))
    pd.concat(maps).to_csv(DATA / "guided_mode_fields.csv", index=False)
    index["guided_mode_fields.csv"] = map_paths

    profiles = []
    for name, path in MODE_RUNS.items():
        rel = f"{path}/out_sz.m00"
        x, y, sz, _ = native_grid(phase1 / rel)
        marginal = np.trapezoid(sz, y, axis=0)
        sel = abs(x) <= 10
        profiles.append(pd.DataFrame({"geometry": name, "x_um": x[sel],
                                      "sz_marginal_normalized": marginal[sel] / marginal.max()}))
        modal_sources.append(provenance(phase1, rel))
    pd.concat(profiles).to_csv(DATA / "mode_profiles.csv", index=False)
    index["mode_profiles.csv"] = modal_sources

    # Values in the old-vs-corrected 45-degree comparison are the rounded observations
    # explicitly chosen by the Phase 3 report. Keep geometry diagnostics separate.
    geometry = pd.read_csv(phase3 / "01_fullwave_solver_audit/index_rasterization.csv")
    rows = geometry[(geometry.angle_deg == 45) & (geometry.grid_um == 0.18)
                    & (geometry["shift"] == 0) & (geometry.cut_relative_um == 5)]
    native = dict(zip(rows.geometry_template, rows.integrated_native_equivalent_area_um2))
    corrected = pd.read_csv(phase3 / "01_fullwave_solver_audit/normal_core_check.csv")
    areas = [native["bsimw32"],
             corrected.loc[corrected.case.eq("normal_a45_g0.18_z0.35_p24_pa2"), "area_um2"].iloc[0],
             native["fullwave"]]
    pd.DataFrame({"case": ["legacy", "corrected", "fullwave"], "angle_deg": [45] * 3,
                  "projected_width_um": [7, 7 / np.cos(np.pi / 4), 7 / np.cos(np.pi / 4)],
                  "normal_width_um": [7 * np.cos(np.pi / 4), 7, 7],
                  "cad_equivalent_core_area_um2": areas,
                  "fund_il_db": [0.01740, 0.02985, 0.05264]}).to_csv(DATA / "normal_core_45deg.csv", index=False)
    index["normal_core_45deg.csv"] = [provenance(phase3, rel) for rel in [
        "BEAMPROP_FULLWAVE_COMPARISON.md", "01_fullwave_solver_audit/index_rasterization.csv",
        "01_fullwave_solver_audit/normal_core_check.csv"]]

    source = "08_board_prediction/transition_geometry.csv"
    transitions = pd.read_csv(phase1 / source)
    transitions[transitions.route_id.eq(1) & transitions.signed_height_um.gt(0)].to_csv(
        DATA / "s_bend_geometry_reference.csv", index=False)
    index["s_bend_geometry_reference.csv"] = [provenance(phase1, source)]

    bounds = {
        "wavelength_nm": 1310, "core_width_um": 7, "core_height_um": 7, "alpha_db_per_cm": 0.05,
        "radius_mm": 15, "layer_pitch_um": 50, "board_mm": [150, 150], "channels": 1024,
        "fundamental_neff": neff, "s_bend_acceptance_db": {"fund": 0.005, "guided": 0.002},
        "resolutions": {"A": "达到设置的数值控制目标", "B": "有限精度候选或工程估计",
                        "C": "有独立证据的严格上界", "D": "仅有配置分辨信息", "E": "缺少合格数据"},
    }
    (DATA / "study_parameters.json").write_text(json.dumps(bounds, ensure_ascii=False, indent=2) + "\n",
                                                 encoding="utf-8")
    index["study_parameters.json"] = [provenance(phase1, "optical_database.json"),
                                      provenance(phase3, "S_BEND_FINAL_REPORT.md"),
                                      provenance(phase4, "FINAL_CROSSING_DATABASE_REPORT.md")]
    (DATA / "original_sources.json").write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                                                  encoding="utf-8")


if __name__ == "__main__":
    main()

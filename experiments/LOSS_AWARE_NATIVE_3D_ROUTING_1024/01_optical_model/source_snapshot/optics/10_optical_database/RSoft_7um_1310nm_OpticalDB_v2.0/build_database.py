"""Produce a reproducible candidate database manifest from immutable source files."""

import argparse
import hashlib
import json
from pathlib import Path

from optical_model import HERE, EXPERIMENTS, P6_DIR, VERSION, source_path


FROZEN = EXPERIMENTS / "RSoft_FINAL" / "optical_database"
PHASE5 = EXPERIMENTS / "RSoft_OPTICAL_VALIDATION_PHASE5"
INHERITED = {
    "propagation": ["propagation_loss.json"],
    "planar_bend_radiation": ["planar_bending_loss.csv"],
    "local_mode_mismatch": ["local_mode_mismatch.csv"],
    "complete_lift": ["s_bend_loss_final.csv"],
    "crossing_insertion_loss_legacy": ["crossing_loss_final.csv"],
    "directional_crosstalk_legacy": ["crossing_crosstalk_final.csv", "crossing_crosstalk_selection.json"],
    "interlayer_coupling": ["interlayer_coupling.csv", "parallel_coupling.csv"],
    "real_curvature_crossing": ["real_curvature_crossing.csv"],
    "optical_configuration": ["material_parameters.json", "mode_properties.csv", "database_schema.md"],
}
P6_FILES = ("engineering_model.json", "model_api.py", "model_metrics.csv", "model_residuals.csv",
            "native_observations.csv", "input_manifest.json", "xt_lookup.csv")


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(p6_dir, check=False):
    prior = json.loads((FROZEN / "database_manifest.json").read_text(encoding="utf-8"))
    refs = {}
    for key, filenames in INHERITED.items():
        refs[key] = []
        for name in filenames:
            path = FROZEN / name
            digest = _sha(path)
            if digest != prior["files"][name]:
                raise ValueError(f"Frozen v1.0 record changed: {name}")
            refs[key].append({"source": source_path(path), "sha256": digest})
    evidence = [{"source": source_path(P6_DIR / name), "sha256": _sha(p6_dir / name)}
                for name in P6_FILES]
    phase5 = PHASE5 / "optical_database/RSoft_7um_1310nm_OpticalDB_v2.0/database.json"
    contents = {
        "version": VERSION, "release": "crossing_closeout_candidate", "frozen": False,
        "wavelength_nm": 1310, "normal_core_dimensions_um": [7, 7],
        "nominal_core_index": 1.5065, "nominal_cladding_index": 1.5000,
        "inherit_from": prior["version"], "inherited_records": refs,
        "previous_phase5_release": {"source": source_path(phase5), "sha256": _sha(phase5)},
        "crossing_candidate_evidence": evidence, "candidate_api_sha256": _sha(HERE / "optical_model.py"),
        "modal_scope": {"fund": "fundamental output with fundamental input",
                        "guided_3mode_bpm": "three same-polarization scalar guided modes",
                        "guided_6mode_fullwave": "six-mode relative FullWAVE observable"},
        "validity": {"strict_board_absolute_xt": "unknown", "strict_board_end_to_end_loss": "unknown",
                     "zero_angle": "no independent crossing", "target_angle_deg": [5, 90],
                     "numerical_window": "solver and angle dependent"},
    }
    data = (json.dumps(contents, indent=2) + "\n").encode("utf-8")
    target = HERE / "database.json"
    if check:
        if target.read_bytes() != data:
            raise ValueError("Candidate database manifest differs")
    else:
        target.write_bytes(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--p6-dir", type=Path, default=P6_DIR)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    build(args.p6_dir, args.check)

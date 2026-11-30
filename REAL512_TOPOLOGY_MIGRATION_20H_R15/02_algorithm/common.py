"""Frozen input and pinned 1130 router bindings for the local experiment."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "00_inputs"
TOPOLOGY = ROOT / "01_topology_analysis"
IMPORT = ROOT.parent / "real_engineering_512_import"
MATERIALS = Path(os.environ.get("REAL512_1130", ROOT.parents[2] / "1130-report-materials"))
COLD = MATERIALS / "experiments/COLD_START_20_HEIGHT_1024"
G7 = MATERIALS / "experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024"
SNAPSHOT = G7 / "01_algorithm/code_snapshot"
sys.path.insert(0, str(SNAPSHOT))
from four_side_1024.fanout1024.coldstart20 import bootstrap
bootstrap.assert_20_height_profile("REAL512")
from four_side_1024.fanout1024.native3d import validate_native3d as native
from four_side_1024.fslw import config as mpo

PLANES = native._model_planes()
MODEL = native._build_model(PLANES)
HEIGHT = MODEL["z_map"]
INTERFACE = {1: 1001, 2: 1002}
STAGES = {
    "E0": "E0_ORIGINAL_ENGINEERING_BASELINE",
    "E1": "E1_FIXED_TWO_LAYER_R15",
    "E2": "E2_NATIVE_3D_20_HEIGHT",
    "E3": "E3_LOCAL_3D_JOINT_OPTIMIZATION",
    "E4": "E4_MULTIARC_OPTIMIZATION",
}


def stage(key):
    return ROOT / "03_experiments" / STAGES[key]


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def atomic_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_name(path.name + ".tmp")
    pending.write_text(text, encoding="utf-8", newline="\n")
    pending.replace(path)


def json_out(path, data, compact=False):
    atomic_text(path, json.dumps(data, ensure_ascii=False,
                                 indent=None if compact else 2, allow_nan=False) + "\n")


def csv_out(path, rows, fields=None):
    import io
    rows = list(rows)
    if fields is None:
        fields = list(dict.fromkeys(key for row in rows for key in row))
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(path, buffer.getvalue())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fingerprint():
    files = ("connectivity_real512_mapped.csv", "mapped_ports.csv", "engineering_config.json",
             "port_mapping.csv", "route_mapping.csv")
    hashes = {name: sha(INPUT / name) for name in files}
    return {"sha256": hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
            "files": hashes}


def frozen():
    expected = read_json(INPUT / "topology_validation.json")["fingerprint"]
    if fingerprint() != expected:
        raise ValueError("Frozen input fingerprint mismatch")
    config = read_json(INPUT / "engineering_config.json")
    if sha(INPUT / "authority_20h_profile.json") != config["profile_input_sha256"]:
        raise ValueError("Frozen 1130 profile fingerprint mismatch")
    routes = {int(r["route_id"]): r for r in read_csv(INPUT / "connectivity_real512_mapped.csv")}
    endpoints = {}
    for port in read_csv(INPUT / "mapped_ports.csv"):
        endpoints[port["endpoint_id"]] = {
            **port, "z_mm": float(port["z_mm"]), "row": int(port["row"]),
            "routing_xy": [float(port["x_mm"]), float(port["y_mm"])],
            "inward": [float(port["inward_x"]), float(port["inward_y"])],
        }
    return routes, endpoints, expected["sha256"]

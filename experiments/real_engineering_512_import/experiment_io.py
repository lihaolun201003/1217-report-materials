"""Files and the connection CSV contract shared by the experiment commands."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCES = {1: "256图一11.30.dxf", 2: "256图二11.30.dxf"}
SNAPSHOT = ROOT.parent / (
    "G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/01_algorithm/code_snapshot"
)
ROLES = ("source", "target")
PORT_FIELDS = ("side", "connector", "row", "column", "channel")
CSV_FIELDS = (
    "route_id", *(f"{role}_{field}" for role in ROLES for field in PORT_FIELDS),
    "relation",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)
                    + "\n", encoding="utf-8", newline="\n")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_csv(path, rows, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))

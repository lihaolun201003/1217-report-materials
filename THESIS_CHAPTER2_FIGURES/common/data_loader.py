"""Read frozen baseline inputs from the enclosing repository without modifying them."""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT.parent / "experiments/variable_bend_radius_1024/00_baseline_frozen"
ROUTE_IDS = (852, 856, 458)
SIDES = "NSEW"
BOARD = 150.0
CENTER0 = 7.5
GROUP_PITCH = 9.0
COLUMN_PITCH = 0.25
SAGITTA = 0.0005
MIN_CROSS_ANGLE = 5
ARC_TYPES = ("6a", "6b", "6c", "6d", "7a", "7b", "7c")


def read_json(path):
    return json.loads(path.read_bytes())


def load(name):
    return read_json(BASELINE / (name + ".json"))


def planes():
    return sorted(load("layer_planes")["planes"], key=lambda p: p["z_mm"])


def routes():
    return {r["route_id"]: r for r in load("routes_l3d")["routes"]}


def interface_centers():
    return CENTER0 + np.arange(16) * GROUP_PITCH


def columns():
    return (np.arange(1, 17) - 8.5) * COLUMN_PITCH


def port_xyz(side, group, row, column):
    along = interface_centers()[group-1] + columns()[column-1]
    xy = dict(N=(along, BOARD), S=(along, 0), E=(BOARD, along), W=(0, along))
    return (*xy[side], (0.025, 0.525)[row-1])


def ports():
    return np.array([port_xyz(side, group, row, column)
                     for side in SIDES for group in range(1, 17)
                     for row in (1, 2) for column in range(1, 17)]).reshape(4, 16, 2, 16, 3)


def endpoint(key):
    group, row, column = key.split(":")
    return port_xyz(group[0], int(group[1:]), int(row), int(column))


def verify_baseline():
    expected = {
        "routes_l3d": "35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753",
        "layer_planes": "40e3940260aad26afacd4858f09d39068e14b2117a6217cea4dd66a5e85a099f",
        "process_rules": "da223ccd107286d1122db08abc1a46ec569a2be1955ce779f943f17b2c3de592",
        "crossing_stats": "02ee0533bb338d8c020b1abaad7334be3809994cd2e95eb880a408086c05203d",
        "validation": "b6526b6dc537d2f8c64e96f054eb130cd13194cea12570912d431cbe99162367",
    }
    # Normalize line endings only when Git's checkout mode has altered text.
    for name, digest in expected.items():
        source = (BASELINE / (name + ".json")).read_bytes()
        assert digest in {hashlib.sha256(source).hexdigest(),
                          hashlib.sha256(source.replace(b"\r\n", b"\n")).hexdigest(),
                          hashlib.sha256(source.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")).hexdigest()}, name
    d, c, v = load("routes_l3d"), load("crossing_stats"), load("validation")
    assert d["routed"] == len(d["routes"]) == len(routes()) == 1024 and d["failed"] == 0
    assert c["totals"]["crossings"] == len(c["crossing_events"]) == 1283
    assert v["validation_pass"] and v["violation_count"] == 0
    return dict(hashes=expected, routed=d["routed"], crossings=c["totals"]["crossings"],
                validator_violations=v["violation_count"])

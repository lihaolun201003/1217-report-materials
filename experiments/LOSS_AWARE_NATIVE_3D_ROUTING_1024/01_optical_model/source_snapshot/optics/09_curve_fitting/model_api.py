"""Evaluate published P6 candidate segments using only the Python standard library."""

from bisect import bisect_right
import csv
import json
from math import exp, isfinite, radians, sin
from pathlib import Path

HERE = Path(__file__).resolve().parent


def evaluate_model(model_type, p, angle):
    """Evaluate a model within an already checked angular domain."""
    if model_type == "pchip":
        i = min(bisect_right(p["knots_deg"], angle) - 1, len(p["knots_deg"]) - 2)
        a, b, c, d = p["coefficients_descending"][i]
        delta = angle - p["knots_deg"][i]
        return ((a * delta + b) * delta + c) * delta + d

    csc_offset = 1 / sin(radians(angle)) - 1
    x = angle / p.get("scale_deg", 1)
    b, a, *shape = p["coefficients"]
    if model_type == "power":
        return b + a * x ** (-shape[0])
    if model_type == "exponential":
        return b + a * exp(-shape[0] * x)
    if model_type == "inverse_sine":
        return b + a * csc_offset
    if model_type == "inverse_sine_power":
        return b + a * ((1 + csc_offset) ** shape[0] - 1)
    if model_type == "inverse_sine_quadratic":
        return b + a * csc_offset + shape[0] * csc_offset**2
    if model_type == "rational":
        return (b + a * x) / (1 + shape[0] * x)
    if model_type == "piecewise_linear":
        return b + a * x + sum(
            weight * max(0.0, (angle - knot) / p["scale_deg"])
            for weight, knot in zip(shape, p["knots_deg"], strict=True)
        )
    raise ValueError(f"Unknown model: {model_type}")


def crossing_loss(angle_deg, mode_scope, geometry_type="straight_crossing", *,
                  solver=None, segment_id=None, model_file=None):
    """Return a candidate, an explicit ambiguity, or an unknown."""
    angle = float(angle_deg)
    if not isfinite(angle):
        raise ValueError("Angle must be finite")
    spec = json.loads(Path(model_file or HERE / "engineering_model.json").read_text(encoding="utf-8"))
    segments = [
        seg for seg in spec["segments"]
        if seg["mode_scope"] == mode_scope
        and seg["geometry_type"] == geometry_type
        and (solver is None or solver == seg["solver"])
        and (segment_id is None or segment_id == seg["segment_id"])
        and (segment_id is not None or seg["primary_in_solver"])
        and seg["angle_min_deg"] <= angle <= seg["angle_max_deg"]
    ]
    if len(segments) != 1:
        if segments:
            status = "ambiguous_solver"
        elif angle == 0:
            status = "not_an_independent_crossing"
        else:
            status = "unknown"
        return {"angle_deg": angle, "value_db": None, "status": status,
                "available_segments": [seg["segment_id"] for seg in segments]}

    seg = segments[0]
    p = seg["parameters"]
    return {**seg, "angle_deg": angle,
            "value_db": evaluate_model(seg["model_type"], p, angle)}


def crossing_crosstalk(angle_deg, direction, mode_scope, *, solver=None,
                       table_file=None):
    """Return all applicable exact-angle candidates and conditional thresholds."""
    angle = float(angle_deg)
    if not isfinite(angle):
        raise ValueError("Angle must be finite")
    entries = []
    with Path(table_file or HERE / "xt_lookup.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if (float(row["angle_deg"]) == angle and row["direction"] == direction
                    and row["mode_scope"] == mode_scope
                    and (solver is None or row["solver"] == solver)):
                for key in ("angle_deg", "grid_um", "step_um", "distance_um", "candidate_db",
                            "conditional_threshold_db", "blank_power_ratio", "tail_floor_power_ratio"):
                    row[key] = float(row[key]) if row[key] else None
                entries.append(row)
    return {"angle_deg": angle, "direction": direction, "mode_scope": mode_scope,
            "value_db": None, "status": "configuration_lookup" if entries else "unknown",
            "observations": entries}

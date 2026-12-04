"""Geometry and evidence rules for the Phase 5 M loss budget."""
import csv
import hashlib
import json
import math
from pathlib import Path
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass

OUT = Path(__file__).resolve().parent
PHASE = OUT.parent
EXP = PHASE.parent
ROOT = EXP.parent
ALPHA = 0.005  # nominal dB/mm
EPS = 1e-7  # mm, station comparison tolerance
ANGLE_EPS = 1e-6  # degrees, exact knot matching only
GEOMETRY = "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
L_DIR = "L_interlayer_proximity/"
L_EVENTS = L_DIR + "board_proximity_events.csv"
L_MAP = L_DIR + "mapping/board_parallel_mapping.csv"
J_DIR = "J_real_geometry_crossing/"
K_DIR = "K_multiple_crossing/"
F_TABLE = "F_s_bend_extension/frozen_A_raw_power.csv"
B_TABLE = "B_planar_single_arc/planar_single_arc_loss.csv"
C_TABLE = "C_planar_composite_arc/planar_composite_arc_loss.csv"
H_TABLE = "H_crossing_loss_convergence/crossing_loss_final_v2.csv"
SCENARIOS = {
    "M0_to_M0": ("M0", "M0", "BeamPROP_compatible_scalar"),
    "M0_to_same_pol_guided3": ("M0", "M0+M1+M2", "BeamPROP_compatible_scalar"),
    "M1_to_same_pol_guided3": ("M1", "M0+M1+M2", "BeamPROP_compatible_scalar"),
    "M2_to_same_pol_guided3": ("M2", "M0+M1+M2", "BeamPROP_compatible_scalar"),
    "vector_fund_to_guided6": ("fund_polarization_unselected", "six_vector_modes",
                               "FullWAVE_absolute_uncalibrated"),
}
SCALAR_FUND = tuple(SCENARIOS)[:2]
STRUCTURES = ("single_arc", "compound_arc", "lift", "same_layer_crossing",
              "proximity_transfer", "multistage_mode_evolution")
SOURCES = (
    "00_audit/EXPERIMENT_PRIORITY.json", GEOMETRY, "00_audit/geometry_evidence.json",
    B_TABLE, "B_planar_single_arc/B_coverage_and_validation.json",
    C_TABLE, "C_planar_composite_arc/planar_structure_geometry.json",
    "D_curvature_transition/curvature_transition_overlap.csv",
    "D_curvature_transition/D_independent_verification.json",
    "E_mode_evolution/E_verification.json", "E_mode_evolution/native_gap_outputs.csv",
    F_TABLE, "F_s_bend_extension/coverage_matrix.csv", "F_s_bend_extension/G_HANDOFF.json",
    "F_s_bend_extension/F_verification.json", "G_fullwave_power_normalization/G_verification.json",
    H_TABLE, "H_crossing_loss_convergence/H_verification.json",
    "I_directional_crossing_crosstalk/I_verification.json",
    J_DIR + "curvature_effect_validation.csv", J_DIR + "J_verification.json",
    J_DIR + "geometry_inventory.csv", K_DIR + "geometry_coverage.csv",
    K_DIR + "joint_comparison.csv", K_DIR + "L_HANDOFF.json",
    K_DIR + "K_verification.json", L_EVENTS, L_MAP, L_DIR + "M_HANDOFF.json",
    L_DIR + "L_verification.json", L_DIR + "mapping/board_optical_coverage.csv",
    "../RSoft_FINAL/optical_database/material_parameters.json",
    "../RSoft_FINAL/optical_database/propagation_loss.json",
    "../RSoft_FINAL/board_results/board_per_route_final.csv",
)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for line, row in enumerate(csv.DictReader(stream), 2):
            yield line, row


def load(name):
    return json.loads((PHASE / name).read_text(encoding="utf-8-sig"))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2 ** 20), b""):
            digest.update(block)
    return digest.hexdigest()


def close(left, right, eps=EPS):
    return math.isclose(left, right, abs_tol=eps, rel_tol=0.0)


def db(ratio):
    if not math.isfinite(ratio) or ratio <= 0:
        raise ValueError("through-power ratio must be finite and positive")
    return -10.0 * math.log10(ratio)


def deembed(linear_outputs, launch, ref_outputs, ref_launch):
    return db((math.fsum(linear_outputs) / launch) / (math.fsum(ref_outputs) / ref_launch))


def traction_db(retained, transfer, independent_debit=None):
    """Use the operator's retained column once when there is an explicit transfer."""
    if independent_debit is not None:
        raise ValueError("explicit transfer and independent debit share an event")
    if any(power < 0.0 for power in (retained, *transfer)):
        raise ValueError("negative power")
    if math.fsum((retained, *transfer)) > 1.0 + 1e-12:
        raise ValueError("operator is not passive")
    return db(retained)


def independent_length(row, segment):
    if row["record_type"] == "line":
        return math.dist((*segment["p0"], float(row["z_a_mm"])),
                         (*segment["p1"], float(row["z_b_mm"])))
    if row["record_type"] == "arc":
        return abs(segment["sweep"]) * segment["radius"]
    radius = segment["radius_mm"]
    rise = abs(segment["z1"] - segment["z0"])
    # For two tangent arcs, rise=4R sin²(theta/2). Invert without cancellation.
    theta = 2.0 * math.asin(math.sqrt(rise / (4.0 * radius)))
    assert close(abs(segment["theta_rad"]), theta)
    assert close(segment["footprint_mm"], 2.0 * radius * math.sin(theta))
    return 2.0 * radius * theta


def merge_intervals(intervals):
    """Connected union of closed stress supports, with one charge per cluster."""
    result = []
    for start, end in sorted(intervals):
        assert start <= end
        if result and start <= result[-1][1] + EPS:
            result[-1] = result[-1][0], max(result[-1][1], end)
        else:
            result.append((start, end))
    return result


def ratio(covered, denominator):
    return covered / denominator if denominator else None


def check_exclusive(intervals):
    ordered = sorted(intervals)
    for (_, end, key), (start, _, next_key) in zip(ordered, ordered[1:]):
        if end > start + EPS:
            raise ValueError(f"overlapping optically priced intervals: {key}, {next_key}")


@dataclass(frozen=True)
class Evidence:
    grade: str
    loss_db: float
    numerical_db: float | None
    source: str
    matched_reference: str
    numerator: float | None = None
    denominator: float | None = None


class Geometry:
    def __init__(self):
        self.routes = {}
        self.primitive = defaultdict(dict)
        self.structures = defaultdict(list)
        self.crossings = defaultdict(list)
        self.joint_windows = {}
        self.near = defaultdict(list)
        self.pair_events = Counter()
        self.near_events = Counter()
        self.b_near_events = Counter()
        self.b_near_clean_events = Counter()
        self.b_near = Counter()
        self.b_near_clean = Counter()
        self.proximity_ids = set()
        self.length_error = 0.0

    def load_audit(self):
        for line, row in rows(PHASE / GEOMETRY):
            kind = row["record_type"]
            if kind not in {"route", "line", "arc", "transition", "single_arc", "compound_arc", "crossing"}:
                continue
            row["audit_line"] = line
            key = row["scheme"], row["route_a"]
            if kind == "route":
                assert key not in self.routes
                self.routes[key] = row
            elif kind in {"line", "arc", "transition"}:
                assert row["segment_a"] not in self.primitive[key]
                self.primitive[key][row["segment_a"]] = row
                if kind == "transition":
                    self.structures[key].append(row)
            elif kind in {"single_arc", "compound_arc"}:
                self.structures[key].append(row)
            else:
                self.pair_events[key[0]] += 1
                for side in ("a", "b"):
                    self.crossings[(key[0], row["route_" + side])].append((row, side))
        for key in self.routes:
            self.validate_route(key)

    def validate_route(self, key):
        route = self.routes[key]
        current = 0.0
        planar_members = []
        primitive = self.primitive[key]
        for row in sorted(primitive.values(), key=lambda r: float(r["s_a_mm"])):
            start, end = window(row)
            length = independent_length(row, json.loads(row["members"]))
            assert close(start, current) and close(end - start, length) and length > 0, (key, row)
            current = end
        route_length = float(route["length_mm"])
        self.length_error = max(self.length_error, abs(current - route_length))
        assert close(current, route_length) and route_length > 0
        for row in self.structures[key]:
            if row["record_type"] == "transition":
                continue
            members = [member[0] for member in json.loads(row["members"])]
            assert close(window(row)[0], window(primitive[members[0]])[0])
            assert close(window(row)[1], window(primitive[members[-1]])[1])
            planar_members.extend(members)
        assert Counter(planar_members) == Counter(k for k, row in primitive.items()
                                                 if row["record_type"] == "arc")
        check_exclusive([(*window(r), r["segment_a"]) for r in self.structures[key]])

    def load_proximity(self):
        handoff = load(L_DIR + "M_HANDOFF.json")
        primary = handoff["geometry"]["primary_schemes"]
        mapped = {row["event_id"]: row for _, row in rows(PHASE / L_MAP)}
        assert len(mapped) == handoff["optical"]["conditional_B_rows"]
        for _, row in rows(PHASE / L_EVENTS):
            scheme, event = row["scheme"], row["event_id"]
            assert scheme in primary and event not in self.proximity_ids
            self.proximity_ids.add(event)
            self.near_events[scheme] += 1
            mapping = mapped.get(event)
            is_clean = mapping is not None and not mapping["third_route_ids_with_interval_overlap"]
            if mapping is not None:
                assert mapping["evidence"] == "B"
                self.b_near_events[scheme] += 1
                self.b_near_clean_events[scheme] += is_clean
            for side in ("a", "b"):
                key = scheme, row["route_" + side]
                length = float(self.routes[key]["length_mm"])
                lo, hi = (float(row[f"s_{side}_{end}_mm"]) for end in ("min", "max"))
                assert -EPS <= lo <= hi <= length + EPS, (event, side, lo, hi, length)
                self.near[key].append((max(0, lo), min(length, hi)))
                if mapping is not None:
                    assert mapping["route_" + side] == key[1]
                    self.b_near[key] += 1
                    self.b_near_clean[key] += is_clean
        assert set(mapped) <= self.proximity_ids
        assert sum(self.near_events.values()) == handoff["geometry"]["geometry_intervals"]
        assert sum(self.b_near_clean_events.values()) == 13
        self.proximity_ids.clear()

    def load_joint_windows(self):
        for _, row in rows(PHASE / (J_DIR + "geometry_inventory.csv")):
            for side in ("a", "b"):
                lo, hi = (row[f"{side}_t14_{end}_mm"] for end in ("start", "end"))
                if lo and hi:
                    self.joint_windows[row["scheme"], row["event_id"], side] = float(lo), float(hi)


def window(row):
    return float(row["s_a_mm"]), float(row["s_a_end_mm"])


def evidence(row, grade, loss, uncertainty, source, reference, numerator=None, denominator=None):
    value = float(row[loss])
    observed = float(row[uncertainty]) if uncertainty and row[uncertainty] else None
    if numerator and denominator:
        num, den = float(row[numerator]), float(row[denominator])
        assert close(db(num / den), value, 2e-10), (source, value, db(num / den))
    else:
        num = den = None
    return Evidence(grade, value, observed, source, reference, num, den)


class Library:
    def __init__(self):
        self.lifts = {}
        self.single = {}
        self.compound = {}
        self.crossing = defaultdict(dict)
        for line, row in rows(PHASE / F_TABLE):
            assert row["precision_state"] == "A" and row["validity"] == "applicable"
            key = float(row["radius_mm"]), float(row["height_um"])
            for i, mode in enumerate(("fund", "guided")):
                short = ("fund", "guided")[i]
                ref = f"{row['path_straight']}; equal 3D length and straight modal port"
                self.lifts[key, mode] = evidence(
                    row, "A", ("lfund_db", "lguided_db")[i], f"observed_{short}_uncertainty_db",
                    f"{F_TABLE}:{line}::{row['path_bend']}", ref, f"bend_{short}", f"straight_{short}")
        for line, row in rows(PHASE / B_TABLE):
            if row["evidence_grade"] != "B":
                continue
            key = float(row["radius_mm"]), float(row["angle_deg"])
            raw = load(str(Path(B_TABLE).parent / row["source"]))
            for mode, suffix in (("fund", "fundamental"), ("guided", "guided")):
                num = raw["arc"]["mode_powers"][0] if mode == "fund" else raw["arc"]["guided"]
                den = raw["straight"]["mode_powers"][0] if mode == "fund" else raw["straight"]["guided"]
                self.single[key, mode] = evidence(
                    row | {"num": num, "den": den}, "B", f"{suffix}_loss_db", f"uncertainty_{suffix}_db",
                    f"{B_TABLE}:{line}::{row['source']}",
                    f"same source JSON straight and {row['reference_length_mm']} mm length", "num", "den")
        for line, row in rows(PHASE / C_TABLE):
            for mode, suffix in (("fund", "fundamental"), ("guided", "guided")):
                if row[f"grade_{suffix}"] != "B" or row["geometry_kind"] != "actual":
                    continue
                self.compound[row["case_id"], mode] = evidence(
                    row, "B", f"loss_{suffix}_db", f"numerical_span_{suffix}_db",
                    f"{C_TABLE}:{line}::{row['source']}", f"same basis and {row['reference_length_mm']} mm straight",
                    f"output_{suffix}_power", f"reference_{suffix}_power")
        for line, row in rows(PHASE / H_TABLE):
            if row["evidence_grade"] != "A" or row["solver"] != "BeamPROP":
                continue
            assert row["release_admission"] in {"inherited_A", "eligible_new_A"}
            assert close(float(row["raw_il_db"]) - float(row["control_raw_il_db"]),
                         float(row["excess_il_db"]), 1e-10)
            self.crossing[row["mode_scope"]][float(row["angle_deg"])] = evidence(
                row, "A", "excess_il_db", "uncertainty_db", f"{H_TABLE}:{line}::{row['pair_source']}",
                row["straight_reference"])

    def structure(self, kind, row, key, mode):
        radius = float(row["radius_mm"]) if row["radius_mm"] else None
        if kind == "lift":
            height = abs(float(row["height_um"]))
            rounded = round(height, 6)
            if close(height, rounded, 1e-6):
                value = self.lifts.get(((radius, rounded), mode))
                if value is not None:
                    return value, "exact_R15_dual_arc_isolated_scalar_mirror"
            return None, "F_no_exact_height_radius_or_matched_local_geometry"
        if kind == "single_arc":
            angle = abs(float(row["signed_angle_deg"]))
            for (sample, sample_mode), value in self.single.items():
                if sample_mode == mode and close(radius, sample[0]) and close(angle, sample[1], ANGLE_EPS):
                    return value, "B_exact_radius_angle_isolated_scalar_mirror"
            return None, "B_no_exact_converged_full_arc"
        a, b = (row[f"segment_{side}"].replace(":", "p") for side in ("a", "b"))
        case_id = f"{key[0]}_r{key[1]}_{a}_{b}"
        result = self.compound.get((case_id, mode))
        return result, ("C_exact_frozen_composite_geometry" if result else "C_no_exact_converged_full_composite")

    def cross(self, row, mode):
        value = float(row["angle_deg"])
        knots = self.crossing[mode]
        angles = sorted(knots)
        pos = bisect_left(angles, value)
        for angle in angles[max(0, pos - 1):pos + 1]:
            if close(angle, value, ANGLE_EPS):
                return knots[angle], "H_exact_A_same_layer_straight"
        if 0 < pos < len(angles):
            lo, hi = angles[pos - 1:pos + 1]
            x = (value - lo) / (hi - lo)
            a, b = knots[lo], knots[hi]
            return Evidence("B", a.loss_db + x * (b.loss_db - a.loss_db),
                            max(a.numerical_db, b.numerical_db),
                            f"{a.source} | {b.source}", f"{a.matched_reference} | {b.matched_reference}"), \
                "H_same_solver_A_bracket_interpolation_engineering"
        return None, "H_no_qualified_scalar_knot_or_bracket"

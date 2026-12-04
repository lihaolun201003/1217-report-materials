"""Scoped 7 µm, 1310 nm optical costs for routing and evidence accounting."""
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
import json
import math
from pathlib import Path


PHASE = Path(__file__).resolve().parents[1]
VERSION = "RSoft_7um_1310nm_OpticalDB_v2.0"
DB = PHASE / "optical_database" / VERSION / "database.json"
CROSSING_DOMAIN = (
    "isolated same-height straight/straight crossing, true-normal 7 µm core, "
    "forward scalar M0 launch, fixed propagation polarization, matched straight control"
)
LIFT_DOMAIN = (
    "isolated tangent equal-and-opposite R15 double arc, mirror-symmetric local "
    "scalar model, exact absolute height, M0 launch and matched equal-length straight control"
)
XT_DOMAIN = (
    "archived BeamPROP oriented P1 launch and P3 receiver, isolated same-height "
    "straight/straight true-normal crossing, local same-polarization scalar projection"
)
H = "H_crossing_loss_convergence/crossing_loss_final_v2.csv"
F = "F_s_bend_extension/G_HANDOFF.json"
J = "J_real_geometry_crossing/J_verification.json"
K = "K_multiple_crossing/K_verification.json"
L = "L_interlayer_proximity/M_HANDOFF.json"
G = "G_fullwave_power_normalization/G_verification.json"
I = "I_directional_crossing_crosstalk/I_verification.json"
M = "M_single_channel_budget/N_HANDOFF.json"
N = "N_incoherent_multimode_network/N_verification.json"
O = "O_coherent_scattering_network/O_verification.json"
P = "P_material_fabrication_sensitivity/Q_HANDOFF.json"
SCOPES = {"fund": "fund", "guided": "guided", "M0_to_M0": "fund",
          "M0_to_same_pol_guided3": "guided"}
ANGLE_TOLERANCE_DEG = 1e-6


@dataclass(frozen=True)
class Cost:
    """A local observation, nominal input, scenario, or explicitly missing cost."""
    value_db: float | None
    metric: str
    status: str
    grade: str | None
    record_type: str
    domain: str
    sources: tuple[str, ...]
    reason: str | None = None
    numerical_sensitivity_db: float | None = None
    numerical_interval_db: tuple[float, float] | None = None
    uncertainty_kind: str | None = None
    model_uncertainty_db: float | None = None
    admission: str | None = None
    reported_power_ratio: float | None = None
    mode_scope: str | None = None


@dataclass(frozen=True)
class OwnedInterval:
    """One structural owner on actual 3D centerline stations in mm."""
    owner: str
    start_mm: float
    end_mm: float
    observation: Cost


@lru_cache(maxsize=1)
def _database():
    contents = json.loads(DB.read_text(encoding="utf-8"))
    if contents["database_version"] != VERSION:
        raise ValueError("unexpected optical database version")
    return contents


def _number(value, name, minimum=None):
    number = float(value)
    if not math.isfinite(number) or (minimum is not None and number < minimum):
        raise ValueError(f"invalid {name}: {value}")
    return number


def _missing(metric, domain, reason, *sources, status="missing"):
    return Cost(None, metric, status, "E", "missing", domain, sources, reason)


def _point(table, coordinate, value, scope, tolerance=0):
    mode = SCOPES.get(scope)
    return next(
        (row for row in _database()[table]
         if row["mode_scope"] == mode and abs(row[coordinate] - value) <= tolerance),
        None,
    )


def _accepted(row, metric, domain):
    value = row["value_db"]
    observed = row.get("observed_interval_db")
    power_sign = -1 if metric == "local_excess_loss" else 1
    return Cost(
        value, metric, "local_A", row["grade"], row.get("record_type", "native_solve_derived"),
        domain, tuple(row["sources"]), numerical_sensitivity_db=row["observed_sensitivity_db"],
        numerical_interval_db=tuple(observed) if observed is not None else None,
        uncertainty_kind=row["uncertainty_kind"], admission=row["admission"],
        reported_power_ratio=10 ** (power_sign * value / 10), mode_scope=row["mode_scope"],
    )


def propagation_loss(length_3d_mm, *, scenario_alpha_db_cm=None):
    """Apply attenuation once to the complete physical 3D centerline."""
    metric = "path_propagation_loss"
    domain = "frozen nominal 7 µm model; physical 3D centerline length in mm"
    source = _database()["propagation_nominal"]
    if length_3d_mm is None:
        return _missing(metric, domain, "physical 3D length is unavailable", source["source"], P)
    length = _number(length_3d_mm, "3D length", minimum=0)
    coefficient = source["alpha_db_per_cm"]
    status, record, references = "nominal", "nominal_input", (source["source"],)
    if scenario_alpha_db_cm is not None:
        coefficient = _number(scenario_alpha_db_cm, "scenario attenuation", minimum=0)
        status, record, references = "scenario", "engineering_scenario", (source["source"], P)
    loss = coefficient * length / 10
    return Cost(loss, metric, status, None, record, domain, references,
                reported_power_ratio=10 ** (-loss / 10))


def planar_single_arc_loss(radius_mm, turn_deg, mode_scope):
    """Query complete single-arc loss including the straight/curved endpoints."""
    if radius_mm is not None:
        _number(radius_mm, "bend radius", minimum=0)
    if turn_deg is not None:
        _number(turn_deg, "turn angle")
    return _missing(
        "local_excess_loss", "complete planar arc with both straight/curved joints",
        "B has sampled scalar candidates and D numerical envelopes; no A complete-arc value",
        "B_planar_single_arc/planar_single_arc_loss.csv", "B_planar_single_arc/paired_convergence.csv",
    )


def planar_composite_arc_loss(arc_members, mode_scope):
    """Query the complete arc group given ordered (radius_mm, signed_turn_deg) pairs."""
    if arc_members is not None:
        for radius, turn in arc_members:
            _number(radius, "group member radius", minimum=0)
            _number(turn, "group member turn angle")
    return _missing(
        "local_excess_loss", "complete tangent arc group with ordered curvature and turn signs",
        "C/D candidate values and isolated overlap screens cannot price the whole group",
        "C_planar_composite_arc/PLANAR_COMPOSITE_ARC_REPORT.md",
        "D_curvature_transition/D_independent_verification.json", "E_mode_evolution/E_verification.json",
    )


def lift_loss(height_um, radius_mm, mode_scope, *, tangent_equal_opposite=None,
              isolated=None, mirror_symmetric=None):
    """Lookup a full de-embedded lift with separate propagation accounting."""
    metric = "local_excess_loss"
    geometry = tangent_equal_opposite, isolated, mirror_symmetric
    if height_um is None or radius_mm is None or None in geometry:
        return _missing(metric, LIFT_DOMAIN, "height/radius or local applicability is unknown", F)
    height = abs(_number(height_um, "height"))
    radius = _number(radius_mm, "lift radius", minimum=0)
    if radius != 15 or not all(flag is True for flag in geometry):
        return _missing(metric, LIFT_DOMAIN, "geometry is outside the verified lift domain", F,
                        status="out_of_domain")
    row = _point("isolated_r15_dual_arc_lift", "height_um", height, mode_scope, 1e-8)
    if row is None:
        return _missing(metric, LIFT_DOMAIN, "height or scalar launch/receiver has no exact accepted point", F)
    return _accepted(row, metric, LIFT_DOMAIN)


def _line_crossing(geometry):
    if any(value is None for value in geometry):
        return "missing", "same-height, curvature, true-normal core or isolation is unknown"
    same_z, first_curvature, second_curvature, true_normal_core, isolated = geometry
    curvature = (_number(first_curvature, "first curvature"), _number(second_curvature, "second curvature"))
    if curvature != (0.0, 0.0) or not all(flag is True for flag in (same_z, true_normal_core, isolated)):
        return "out_of_domain", "actual geometry is outside the isolated coplanar straight/straight domain"
    return "local_A", None


def crossing_loss(angle_deg, mode_scope, *, same_z=None, kappa_a_mm_inv=None, kappa_b_mm_inv=None,
                  true_normal_core=None, isolated=None, direction="forward"):
    """Lookup through loss using both local curvatures and the actual crossing geometry."""
    metric = "local_excess_loss"
    if angle_deg is None:
        return _missing(metric, CROSSING_DOMAIN, "crossing angle is unavailable", H, J)
    angle = _number(angle_deg, "crossing angle", minimum=0)
    status, reason = _line_crossing((same_z, kappa_a_mm_inv, kappa_b_mm_inv, true_normal_core, isolated))
    if reason:
        return _missing(metric, CROSSING_DOMAIN, reason, H, J, K, status=status)
    if direction != "forward":
        return _missing(metric, CROSSING_DOMAIN, "launch direction is outside the verified scalar domain", H,
                        status="out_of_domain")
    row = _point("isolated_scalar_crossing_loss", "angle_deg", angle, mode_scope, ANGLE_TOLERANCE_DEG)
    if row is None:
        return _missing(metric, CROSSING_DOMAIN, "angle or scalar mode has no exact accepted point", H, G)
    return _accepted(row, metric, CROSSING_DOMAIN)


def crossing_crosstalk(angle_deg, direction, mode_scope, *, launch_port=None, same_z=None,
                       kappa_a_mm_inv=None, kappa_b_mm_inv=None, true_normal_core=None,
                       isolated=None, observable="absolute_directional"):
    """Query absolute directional transfer or the explicit historical scalar P3 scope."""
    angle = None if angle_deg is None else _number(angle_deg, "crossing angle", minimum=0)
    if direction not in {"P3", "P4", None}:
        raise ValueError("direction must name the oriented P3 or P4 receiver")
    if observable == "absolute_directional":
        return _missing(
            "absolute_directional_transfer", "oriented launch and receiving ports with power-normalized mode basis",
            "absolute mode-power calibration and transferable direction-specific coefficients remain unresolved",
            G, I, J, K,
        )
    if observable != "historical_p3_scalar":
        raise ValueError("unknown directional observable")
    metric = "historical_p3_scalar_projection"
    status, reason = _line_crossing((same_z, kappa_a_mm_inv, kappa_b_mm_inv, true_normal_core, isolated))
    if reason:
        return _missing(metric, XT_DOMAIN, reason, I, J, K, status=status)
    if launch_port != "P1" or direction != "P3":
        return _missing(metric, XT_DOMAIN, "archived readout covers only the oriented P1 to P3 scope", I)
    if angle is None:
        return _missing(metric, XT_DOMAIN, "crossing angle is unavailable", I)
    row = _point("historical_p3_scalar_receiver_projection", "angle_deg", angle, mode_scope,
                 ANGLE_TOLERANCE_DEG)
    if row is None:
        return _missing(metric, XT_DOMAIN, "angle or mode has no exact archived A projection", I)
    return _accepted(row, metric, XT_DOMAIN)


def proximity_coupling(center_distance_um, overlap_mm, mode_scope, *, geometry_type):
    """Query the joint nearby-guide transfer at oriented ports."""
    if center_distance_um is not None:
        _number(center_distance_um, "center distance", minimum=0)
    if overlap_mm is not None:
        _number(overlap_mm, "overlap length", minimum=0)
    return _missing(
        "absolute_proximity_transfer", "oriented matched neighbouring guides with calibrated receiving ports",
        f"{geometry_type} has no qualified absolute coefficient; local B scenarios and D floors are documented",
        L, G, I,
    )


def route_subtotal(length_3d_mm, intervals=(), *, mode_scope="fund", inventory_complete=False,
                   scenario_alpha_db_cm=None):
    """Count local A evidence on exclusive support and expose the missing route closure."""
    mode = SCOPES.get(mode_scope)
    if mode is None:
        raise ValueError("local scalar subtotal requires one declared scalar observable")
    length = None if length_3d_mm is None else _number(length_3d_mm, "3D length", minimum=0)
    terms = sorted(intervals, key=lambda term: (term.start_mm, term.end_mm))
    if len({term.owner for term in terms}) != len(terms):
        raise ValueError("duplicate structural owner")
    status_counts = Counter()
    qualified = []
    previous_end = 0
    for term in terms:
        start = _number(term.start_mm, "start station", minimum=0)
        end = _number(term.end_mm, "end station", minimum=start)
        if end <= start or (length is not None and end > length + 1e-7):
            raise ValueError("invalid local support range")
        if start < previous_end - 1e-7:
            raise ValueError("structural owners overlap; give joint support a single owner")
        previous_end = end
        observation = term.observation
        status_counts[observation.status] += 1
        if observation.status != "local_A" or observation.metric != "local_excess_loss":
            continue
        if observation.mode_scope != mode:
            raise ValueError("local costs must use the same launch and receiver scope")
        qualified.append(observation)

    propagation = propagation_loss(length)
    scenario = None if scenario_alpha_db_cm is None else propagation_loss(
        length, scenario_alpha_db_cm=scenario_alpha_db_cm
    )
    denominator = len(terms) if inventory_complete else None
    local = math.fsum(obs.value_db for obs in qualified) if qualified else None
    numeric_sensitivity = None
    if qualified and all(obs.numerical_sensitivity_db is not None for obs in qualified):
        numeric_sensitivity = math.fsum(obs.numerical_sensitivity_db for obs in qualified)
    return {
        "propagation": propagation,
        "engineering_propagation_scenario": scenario,
        "mode_scope": mode,
        "covered_local_a_db": local,
        "nominal_plus_covered_local_a_db": (
            propagation.value_db + local if propagation.value_db is not None and local is not None else None
        ),
        "covered_local_a_numeric_sensitivity_sum_db": numeric_sensitivity,
        "qualified_local_terms": len(qualified),
        "listed_local_status_counts": dict(status_counts),
        "inventory_local_terms": denominator,
        "local_coverage_fraction": len(qualified) / denominator if denominator else None,
        "full_route_loss_db": None,
        "full_route_status": "missing_transfer_and_modal_closure",
        "sources": (M, N, O),
    }


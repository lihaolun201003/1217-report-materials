"""Run only Phase 5 M. Use the phase mutex and cache independently by layout."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from contextlib import contextmanager
from datetime import datetime, timezone
import csv
import hashlib
import json
import math
import msvcrt
import os
from pathlib import Path
import statistics
import threading
import time

import psutil

from budget_model import (ALPHA, EPS, EXP, ROOT, PHASE, OUT, SOURCES, GEOMETRY, B_TABLE, C_TABLE,
                          F_TABLE, H_TABLE, L_DIR, L_MAP, L_EVENTS, J_DIR, K_DIR, STRUCTURES,
                          SCENARIOS, SCALAR_FUND, Geometry, Library, check_exclusive, load, merge_intervals,
                          ratio, rows, sha, window)

CACHE = OUT / "layout_cache"
MISSING_Z = "physical_Z_and_metric_route_roster_unavailable"
CONTROL = OUT / "queue_control.txt"
NEAR_SCHEMES = tuple(load(L_DIR + "M_HANDOFF.json")["geometry"]["primary_schemes"])
UNAVAILABLE_L = "no_Phase_L_105um_event_denominator_for_layout"
GROUP_BASIS = "connected_union_of_unqualified_local_windows_and_L_intervals"
SECTIONS = {
    "route_component_intervals.csv": ("scheme route_id component_id component start_mm end_mm members paired_route "
                                     "pair_event_id accounting_model geometry_source match_reason grade "
                                     "M0_to_M0_db M0_to_same_pol_guided3_db M0_to_M0_numerical_db "
                                     "M0_to_same_pol_guided3_numerical_db M0_to_M0_ratio_num M0_to_M0_ratio_den "
                                     "M0_to_same_pol_guided3_ratio_num M0_to_same_pol_guided3_ratio_den "
                                     "fund_evidence_source guided_evidence_source matched_control_source"),
    "board_per_route_loss_v2.csv": ("scheme route_id geometry_status geometry_source scenario launch_mode output_modes basis "
                                  "path_length_3d_mm alpha_nominal_db_per_mm nominal_propagation_db propagation_coverage_count "
                                  "propagation_denominator A_lift_db A_crossing_db A_local_subtotal_db "
                                  "nominal_plus_A_scoped_subtotal_db B_arc_candidate_db B_compound_candidate_db "
                                  "B_crossing_candidate_db B_candidate_subtotal_db complete_budget_db "
                                  "local_owner_denominator local_owner_A_count local_owner_B_count local_owner_uncovered_count "
                                  "local_A_fraction local_A_or_B_fraction near_interval_incidence near_absolute_qualified "
                                  "near_conditional_pair_B_incidence near_without_screened_third_incidence near_union_mm "
                                  "mode_chain_denominator mode_chain_qualified "
                                  "stress_known_groups stress_known_union_mm stress_low_increment_db "
                                  "stress_high_increment_db stress_basis unsupported_reason"),
    "loss_uncertainty_budget.csv": ("scheme route_id scenario A_local_count A_with_numerical_observation "
                                    "A_observed_linear_sum_db A_observed_RSS_reference_db A_scoped_observed_low_db "
                                    "A_scoped_observed_high_db B_local_count B_with_numerical_observation "
                                    "B_observed_linear_sum_db B_actual_geometry_model_error_db B_interpolation_model_error_db "
                                    "propagation_material_uncertainty_db near_directional_uncertainty_db "
                                    "complete_budget_uncertainty_db stress_groups stress_union_mm stress_basis "
                                    "stress_low_increment_db stress_high_increment_db uncertainty_status"),
    "loss_component_coverage.csv": ("scheme scenario component denominator_kind denominator qualified_A "
                                    "conditional_B utilization_qualified utilization_A_or_B pressure_applicable_routes "
                                    "pressure_applicable_fraction scope_reason source"),
    "engineering_diagnostics.csv": ("stage scheme route_id event_id traversal launch_mode metric grade "
                                    "local_value relative_difference_or_stress low_observed high_observed unit "
                                    "accounting_use applicability source"),
}
SECTIONS = {name: fields.split() for name, fields in SECTIONS.items()}


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def atomic_json(path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def write_table(path, fields, records):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    os.replace(tmp, path)


def processes():
    return sorted((p.info for p in psutil.process_iter(["pid", "name"])
                   if (p.info["name"] or "").lower().startswith(
                       ("beamprop", "bpm", "femsim", "fullwave", "rsoft", "bsim", "bdgsim", "fw_sim"))),
                  key=lambda p: p["pid"])


@contextmanager
def queue_lock():
    with (PHASE / ".phase5_queue.lock").open("r+b") as stream:
        msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            yield
        finally:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)


class Monitor:
    def __init__(self):
        self.done = threading.Event()
        self.job = "source_hash"
        self.samples = []
        self.p = psutil.Process()
        self.worker = threading.Thread(target=self.sample, name="M-resource-sampler")

    def sample(self):
        psutil.cpu_percent(interval=None)
        path = OUT / "resource_usage.csv"
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("utc", "stage", "job", "pid", "host_cpu_percent",
                             "host_available_bytes", "process_rss_bytes", "disk_free_bytes",
                             "live_native_solver_count"))
            while not self.done.wait(0.5):
                row = (now(), "M", self.job, os.getpid(), psutil.cpu_percent(interval=None),
                       psutil.virtual_memory().available, self.p.memory_info().rss,
                       psutil.disk_usage(OUT.anchor).free, len(processes()))
                self.samples.append(row)
                writer.writerow(row)
                stream.flush()

    def __enter__(self):
        self.worker.start()
        return self

    def __exit__(self, *_):
        self.done.set()
        self.worker.join()

    def summary(self):
        return {
            "sampling_interval_s": 0.5,
            "sample_count": len(self.samples),
            "cpu_mean_pct": statistics.mean(r[4] for r in self.samples) if self.samples else None,
            "cpu_peak_pct": max((r[4] for r in self.samples), default=None),
            "samples_at_or_over_80_pct": sum(r[4] >= 80 for r in self.samples),
            "minimum_available_ram_bytes": min((r[5] for r in self.samples), default=None),
            "peak_process_rss_bytes": max((r[6] for r in self.samples), default=None),
            "minimum_disk_free_bytes": min((r[7] for r in self.samples), default=None),
            "native_launches": 0, "license_requests": 0, "max_layout_workers": 1,
            "desktop_responsiveness": "no_interactive_UI_timing_measured",
        }


def log(job, status, input_key, attempt, detail):
    path = OUT / "execution_index.csv"
    initial = not path.exists()
    with path.open("a", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        if initial:
            writer.writerow(("utc", "stage", "job", "status", "input_key", "attempt", "detail"))
        writer.writerow((now(), "M", job, status, input_key, attempt, detail))


def route_index(geo, key):
    return sorted(float(row[f"s_{side}_mm"]) for row, side in geo.crossings[key])


def h_candidate(geo, indexes, row):
    angle = float(row["angle_deg"])
    if row["structure"] != "line_line":
        return "real_curvature_or_mixed_geometry_requires_J_controls"
    if not 5.0 - 1e-6 <= angle <= 30.0 + 1e-6:
        return "H_angle_outside_A_scalar_domain"
    half_window = 0.026 / math.tan(math.radians(angle))
    for side in ("a", "b"):
        key = row["scheme"], row["route_" + side]
        station = float(row[f"s_{side}_mm"])
        lo, hi = window(geo.primitive[key][row["segment_" + side]])
        if station - half_window < lo - EPS or station + half_window > hi + EPS:
            return "H_P2_reference_window_spans_primitive_boundary"
        local = indexes[key]
        pos = bisect_left(local, station)
        neighbors = local[max(0, pos - 1):pos] + local[pos + 1:pos + 2]
        # The largest tested H half-window occurs at 5 degrees.
        largest = 0.026 / math.tan(math.radians(5.0))
        if any(abs(station - x) < half_window + largest for x in neighbors):
            return "overlap_with_nearby_crossing_window_requires_joint_model"
    return None


def unresolved_cross_window(geo, key, row, side):
    station = float(row[f"s_{side}_mm"])
    range_ = geo.joint_windows.get((key[0], row["id"], side))
    if range_ is not None:
        return range_, "J_t14_geometric_screen"
    half = 0.014 / max(math.sin(math.radians(float(row["angle_deg"]))), 1e-12)
    return (max(0.0, station - half), min(float(geo.routes[key]["length_mm"]), station + half)), \
        "t14_straight_tangent_stress_screen"


def make_entry(key, component_id, kind, interval, members, source, reason, pair="", other="",
               accounting="conditioned_local_straight_deembedded"):
    return dict(scheme=key[0], route_id=key[1], component_id=component_id, component=kind,
                start_mm=interval[0], end_mm=interval[1], members=members, paired_route=other,
                pair_event_id=pair, geometry_source=source, match_reason=reason, accounting_model=accounting)


def attach_evidence(entry, evidence):
    a, b = evidence
    entry["grade"] = a.grade if a else "E"
    for mode_scope, v in zip(SCALAR_FUND, evidence):
        if v is None:
            continue
        entry[f"{mode_scope}_db"] = v.loss_db
        entry[f"{mode_scope}_numerical_db"] = v.numerical_db
        entry[f"{mode_scope}_ratio_num"] = v.numerator
        entry[f"{mode_scope}_ratio_den"] = v.denominator
        entry[("fund_evidence_source" if mode_scope == SCALAR_FUND[0] else "guided_evidence_source")] = v.source
        entry["matched_control_source"] = v.matched_reference


def ledger(geo, key, lib, indexes, cross_flags):
    entries = []
    for row in geo.structures[key]:
        kind = "lift" if row["record_type"] == "transition" else row["record_type"]
        first, last = row["segment_a"], row["segment_b"]
        evidence = [lib.structure(kind, row, key, mode) for mode in ("fund", "guided")]
        source = f"{GEOMETRY}:{row['audit_line']}::{row['source']}"
        entry = make_entry(key, f"{kind}:{first}:{last}", kind, window(row), row["members"], source,
                           evidence[0][1], accounting=("conditioned_local_straight_deembedded"
                                                        if evidence[0][0] else "unpriced_structure_owner"))
        attach_evidence(entry, [v for v, _ in evidence])
        entries.append(entry)
    for row, side in geo.crossings[key]:
        event = row["id"] or f"A-row-{row['audit_line']}"
        other = row["route_b" if side == "a" else "route_a"]
        cross_key = row["audit_line"]
        if cross_key not in cross_flags:
            cross_flags[cross_key] = h_candidate(geo, indexes, row)
        fail = cross_flags[cross_key]
        evidence = [lib.cross(row, mode) if fail is None else (None, fail) for mode in ("fund", "guided")]
        center = float(row[f"s_{side}_mm"])
        if evidence[0][0] is not None:
            half = 0.026 / math.tan(math.radians(float(row["angle_deg"])))
            scope = (center - half, center + half)
            screen = "H_test_port_window"
        else:
            scope, screen = unresolved_cross_window(geo, key, row, side)
        source = f"{GEOMETRY}:{row['audit_line']}::{screen}"
        info = {name: row[name] for name in ("angle_deg", "segment_a", "segment_b",
                                            "structure", "direction", "kappa_a_mm_inv", "kappa_b_mm_inv")}
        info["side"] = side
        entry = make_entry(key, "cross:" + event, "same_layer_crossing", scope,
                           json.dumps(info, separators=(",", ":")), source, evidence[0][1], event, other,
                           accounting=("conditioned_local_straight_deembedded"
                                       if evidence[0][0] else "unpriced_crossing_screen"))
        attach_evidence(entry, [v for v, _ in evidence])
        entries.append(entry)
    if key == ("G4", "417"):
        children = [r for r in entries if r["pair_event_id"] in {"341", "342"}]
        assert len(children) == 2 and all(r["grade"] == "E" for r in children)
        source = f"{K_DIR}geometry_coverage.csv::G4/417/341;342"
        entries.append(make_entry(key, "joint:341;342", "K_joint_overlay",
                                  (min(r["start_mm"] for r in children), max(r["end_mm"] for r in children)),
                                  "cross:341;cross:342", source, "K_sampled_scope_local_candidate",
                                  "341;342", accounting="joint_advisory_no_board_debit") | {"grade": "B"})
    priced = [r for r in entries if r["accounting_model"] == "conditioned_local_straight_deembedded"]
    check_exclusive([(r["start_mm"], r["end_mm"], r["component_id"]) for r in priced])
    ids = [r["component_id"] for r in entries]
    assert len(ids) == len(set(ids))
    return sorted(entries, key=lambda r: (r["start_mm"], r["end_mm"], r["component_id"]))


def sum_or_blank(vals):
    return math.fsum(vals) if vals else None


def stress(unknown_windows, measure_available):
    union = merge_intervals(unknown_windows)
    distance = math.fsum(hi - lo for lo, hi in union)
    count = len(union)
    # Deliberate independent stress increments, not a bound or a substituted solution.
    low = count * 0.01 + distance * 0.0001
    high = count * 0.05 + distance * 0.001
    return count, distance, low if measure_available else None, high if measure_available else None


def route_summary(geo, key, entries, scenario, near_union):
    scheme, rid = key
    gid = geo.routes[key]
    length = float(gid["length_mm"])
    launch, outputs, basis = SCENARIOS[scenario]
    geom = f"{GEOMETRY}:{gid['audit_line']}::{gid['source']}"
    vector = scenario.startswith("vector")
    nominal = ALPHA * length
    near_good = scheme in NEAR_SCHEMES
    incidence = len(geo.near[key]) if near_good else None
    actual = [v for v in entries if v["component"] in STRUCTURES]
    chain = int(len(actual) + (incidence or 0) >= 2)
    a_group, b_group = defaultdict(list), defaultdict(list)
    unknown = list(near_union)
    coverage = Counter()
    for v in actual:
        value = v.get(f"{scenario}_db")
        q = v.get(f"{scenario}_numerical_db")
        grade = v["grade"] if value is not None else None
        coverage[v["component"], "denominator"] += 1
        if grade:
            coverage[v["component"], grade] += 1
            (a_group if grade == "A" else b_group)[v["component"]].append((value, q))
        else:
            unknown.append((v["start_mm"], v["end_mm"]))
    a = [x for group in a_group.values() for x in group]
    b = [x for group in b_group.values() for x in group]
    a_sub = sum_or_blank([x[0] for x in a])
    b_sub = sum_or_blank([x[0] for x in b])
    count, union_mm, low, high = stress(unknown, near_good)
    n_low = [q for _, q in a if q is not None]
    b_num = [q for _, q in b if q is not None]
    known = len(a) + len(b)
    subtotal = None if vector else nominal + (a_sub if a_sub is not None else 0)
    reasons = []
    if vector:
        reasons.append("G_absolute_six_mode_power_uncalibrated")
    elif launch != "M0":
        reasons.append("no_route_applicable_HOM_input_columns")
    if len(actual) > known:
        reasons.append("one_or_more_local_owners_outside_qualified_domain")
    if b:
        reasons.append("B_candidates_not_in_A_subtotal")
    if near_good and incidence:
        reasons.append("L_absolute_directional_transfer_uncalibrated")
    elif not near_good:
        reasons.append(UNAVAILABLE_L)
    if chain:
        reasons.append("E_K_multistage_modal_conversion_and_recapture_unresolved")
    if not reasons:
        reasons.append("board_end_to_end_acceptance_unavailable")
    common = dict(scheme=scheme, route_id=rid, scenario=scenario, complete_budget_db=None)
    out = common | dict(
        geometry_status="physical_typed_3d", geometry_source=geom, launch_mode=launch,
        output_modes=outputs, basis=basis, path_length_3d_mm=length, alpha_nominal_db_per_mm=ALPHA,
        nominal_propagation_db=nominal, propagation_coverage_count=1, propagation_denominator=1,
        A_lift_db=sum_or_blank([v for v, _ in a_group["lift"]]),
        A_crossing_db=sum_or_blank([v for v, _ in a_group["same_layer_crossing"]]),
        A_local_subtotal_db=a_sub, nominal_plus_A_scoped_subtotal_db=subtotal,
        B_arc_candidate_db=sum_or_blank([v for v, _ in b_group["single_arc"]]),
        B_compound_candidate_db=sum_or_blank([v for v, _ in b_group["compound_arc"]]),
        B_crossing_candidate_db=sum_or_blank([v for v, _ in b_group["same_layer_crossing"]]),
        B_candidate_subtotal_db=b_sub, local_owner_denominator=len(actual), local_owner_A_count=len(a),
        local_owner_B_count=len(b), local_owner_uncovered_count=len(actual) - known,
        local_A_fraction=ratio(len(a), len(actual)), local_A_or_B_fraction=ratio(known, len(actual)),
        near_interval_incidence=incidence, near_absolute_qualified=0 if near_good else None,
        near_conditional_pair_B_incidence=geo.b_near[key] if near_good and launch == "M0" else None,
        near_without_screened_third_incidence=geo.b_near_clean[key] if near_good and launch == "M0" else None,
        near_union_mm=math.fsum(hi - lo for lo, hi in near_union) if near_good else None,
        mode_chain_denominator=chain, mode_chain_qualified=0, stress_known_groups=count,
        stress_known_union_mm=union_mm, stress_low_increment_db=low, stress_high_increment_db=high,
        stress_basis=GROUP_BASIS, unsupported_reason=";".join(reasons))
    u_a = sum_or_blank(n_low)
    u_b = sum_or_blank(b_num)
    if u_a is not None and len(n_low) == len(a):
        obs_lo, obs_hi = subtotal - u_a, subtotal + u_a
    else:
        obs_lo = obs_hi = None
    uncertainty = dict(scheme=scheme, route_id=rid, scenario=scenario, A_local_count=len(a),
                       A_with_numerical_observation=len(n_low), A_observed_linear_sum_db=u_a,
                       A_observed_RSS_reference_db=math.hypot(*n_low) if n_low else None,
                       A_scoped_observed_low_db=obs_lo, A_scoped_observed_high_db=obs_hi,
                       B_local_count=len(b), B_with_numerical_observation=len(b_num),
                       B_observed_linear_sum_db=u_b, stress_groups=count, stress_union_mm=union_mm,
                       stress_basis=GROUP_BASIS, stress_low_increment_db=low, stress_high_increment_db=high,
                       uncertainty_status="tested_local_numerics_only;model_form_and_full_route_uncertainty_unknown")
    coverage["multistage_mode_evolution", "denominator"] += chain
    return out, uncertainty, coverage


def coverage_row(scheme, case, component, denominator_kind, denominator, a, b, why, source):
    return dict(scheme=scheme, scenario=case, component=component, denominator_kind=denominator_kind,
                denominator=denominator, qualified_A=a, conditional_B=b, utilization_qualified=ratio(a, denominator),
                utilization_A_or_B=ratio(a + b, denominator), scope_reason=why, source=source)


def coverage_summary(geo, scheme, route_keys, by_case):
    coverage = []
    source = {"single_arc": B_TABLE, "compound_arc": C_TABLE, "lift": F_TABLE,
              "same_layer_crossing": H_TABLE + " | " + J_DIR + "geometry_inventory.csv",
              "multistage_mode_evolution": "E_mode_evolution/E_verification.json | " + K_DIR + "K_verification.json"}
    reasons = dict(single_arc="B_exact_R15_angular_knots_only", compound_arc="C_exact_frozen_groups_only",
                   lift="F_exact_R15_height_matched_local_scalar_only",
                   same_layer_crossing="H_exact_straight_coplanar_or_B_bracket_and_port_fit_only;J_K_not_admitted",
                   multistage_mode_evolution="E_K_no_applicable_end_to_end_operator")
    for case in SCENARIOS:
        counter = by_case[case]
        for component in source:
            n = counter[component, "denominator"]
            why = reasons[component] if case in SCALAR_FUND else "launch_or_vector_basis_outside_applicable_domain"
            coverage.append(coverage_row(scheme, case, component,
                                         "route_count_with_multiple_events" if component.startswith("multi") else "route_incidence",
                                         n, counter[component, "A"], counter[component, "B"], why, source[component]))
        coverage.append(coverage_row(scheme, case, "nominal_propagation_geometry", "physical_routes",
                                     len(route_keys), len(route_keys), 0, "geometry_verified_nominal_coefficient",
                                     GEOMETRY))
        for kind, denominator, b in (
            ("unique_pair_intervals", geo.near_events[scheme], geo.b_near_events[scheme]),
            ("route_incidence", 2 * geo.near_events[scheme], 2 * geo.b_near_events[scheme]),
        ):
            measured = scheme in NEAR_SCHEMES
            scoped_b = b if case in SCALAR_FUND else 0
            coverage.append(coverage_row(scheme, case, "proximity_transfer", kind, denominator if measured else None,
                                         0, scoped_b if measured else 0,
                                         "L_absolute_missing;B_is_local_isolated_pair_counterfactual"
                                         if measured else UNAVAILABLE_L, L_EVENTS + " | " + L_MAP))
        for level in ("low", "high"):
            applicable = len(route_keys) if scheme in NEAR_SCHEMES else 0
            pressure = coverage_row(scheme, case, f"engineering_pressure_{level}", "physical_routes",
                                    len(route_keys), 0, 0,
                                    "defined_hypothetical_increment" if applicable else UNAVAILABLE_L,
                                    L_EVENTS + " | M interval union")
            pressure.update(pressure_applicable_routes=applicable,
                            pressure_applicable_fraction=ratio(applicable, len(route_keys)))
            coverage.append(pressure)
        coverage.append(coverage_row(scheme, case, "complete_board_budget", "physical_routes",
                                     len(route_keys), 0, 0, "unverified_port_and_interaction_chain", "M"))
    coverage.append(coverage_row(scheme, "geometry", "same_layer_crossing", "unique_pair_events",
                                 geo.pair_events[scheme], 0, 0, "A_geometry_denominator_only", GEOMETRY))
    return coverage


def build_layout(geo, lib, scheme, route_keys, indexes, cross_flags):
    by_case = defaultdict(Counter)
    ledgers, budgets, uncertainties = [], [], []
    for key in route_keys:
        values = ledger(geo, key, lib, indexes, cross_flags)
        ledgers.extend(values)
        near_union = merge_intervals(geo.near[key])
        for scenario in SCENARIOS:
            budget, uncertainty, coverage = route_summary(geo, key, values, scenario, near_union)
            budgets.append(budget)
            uncertainties.append(uncertainty)
            by_case[scenario].update(coverage)
    return {"route_component_intervals.csv": ledgers, "board_per_route_loss_v2.csv": budgets,
            "loss_uncertainty_budget.csv": uncertainties,
            "loss_component_coverage.csv": coverage_summary(geo, scheme, route_keys, by_case)}


def diagnostics():
    for line, r in rows(PHASE / L_MAP):
        yield dict(stage="L", scheme=r["scheme"], route_id=r["route_a"], event_id=r["event_id"],
                   traversal="identical_codirected_pair_model", launch_mode="M0",
                   metric="isolated_pair_transfer_linear", grade="B", local_value=r["isolated_pair_power"],
                   relative_difference_or_stress=r["model_stress_power"],
                   low_observed=r["sampled_scalar_power_min"], high_observed=r["sampled_scalar_power_max"],
                   unit="linear_power_fraction", accounting_use="diagnostic_only_no_board_debit",
                   applicability="third_neighbour_screened" if r["third_route_ids_with_interval_overlap"] else
                   "no_third_neighbour_seen_in_L_screen",
                   source=f"{L_MAP}:{line}::{r['coefficient_source']}")
    for line, r in rows(PHASE / (J_DIR + "curvature_effect_validation.csv")):
        if r["evidence_grade"] == "B" and r["real_excess_il_db"]:
            yield dict(stage="J", scheme=r["scheme"], event_id=r["event_id"], traversal=r["traversal"],
                       launch_mode=r["launch_mode"], metric=r["mode_scope"] + "_curved_isolated_arm_excess",
                       grade="B", local_value=r["real_excess_il_db"],
                       relative_difference_or_stress=r["delta_crossing_db"], unit="dB",
                       low_observed=r["min_observed_difference_db"], high_observed=r["max_observed_difference_db"],
                       accounting_use="diagnostic_only_no_board_debit",
                       applicability=f"{r['variant']};{r['port_selection']};{r['candidate_scope']}",
                       source=f"{J_DIR}curvature_effect_validation.csv:{line}")
    for line, r in rows(PHASE / (K_DIR + "joint_comparison.csv")):
        if r["family"] == "pair417" and r["evaluation"] == "endpoint" and r["evidence"] == "B" and r["il_joint_db"]:
            yield dict(stage="K", scheme=r["scheme"], route_id=r["main_route"], event_id=r["event_ids"],
                       traversal=r["traversal"], launch_mode=r["launch_mode"], metric=r["metric"],
                       grade="B", local_value=r["il_joint_db"], relative_difference_or_stress=r["delta_il_db"],
                       unit="dB", accounting_use="joint_alternative_no_board_debit",
                       applicability=f"{r['variant']};{r['event_intervals_um']} um;matched local R0",
                       source=f"{K_DIR}joint_comparison.csv:{line}")


def artifact_records(scheme, products):
    if scheme == "512_E0":
        for scenario, (launch, outputs, basis) in SCENARIOS.items():
            products["board_per_route_loss_v2.csv"].append(
                dict(scheme=scheme, scenario=scenario, geometry_status="roster_unavailable_scheme_placeholder",
                     propagation_denominator=512, propagation_coverage_count=0, launch_mode=launch,
                     output_modes=outputs, basis=basis, unsupported_reason=MISSING_Z))
            products["loss_uncertainty_budget.csv"].append(
                dict(scheme=scheme, scenario=scenario, uncertainty_status=MISSING_Z))
            for component in (*STRUCTURES, "nominal_propagation_geometry", "complete_board_budget",
                              "engineering_pressure_low", "engineering_pressure_high"):
                is_pressure = component.startswith("engineering_pressure_")
                route_denom = is_pressure or component in {"nominal_propagation_geometry", "complete_board_budget"}
                summary = coverage_row(scheme, scenario, component, "expected_routes" if route_denom else "unavailable",
                                       512 if route_denom else None, 0, 0, MISSING_Z,
                                       "00_audit/geometry_evidence.json")
                if is_pressure:
                    summary.update(pressure_applicable_routes=0, pressure_applicable_fraction=0.0)
                products["loss_component_coverage.csv"].append(summary)
    else:
        for scenario in SCENARIOS:
            products["loss_component_coverage.csv"].append(
                coverage_row(scheme, scenario, "alias", "not_applicable", None, 0, 0,
                             "512_best_is_byte_identical_alias_of_512_E4", "00_audit/geometry_evidence.json"))


class QueueControl(Exception):
    """Cooperative request handled at a layout or input boundary."""


def check_signal(state, input_key):
    signal = CONTROL.read_text(encoding="utf-8-sig").strip() if CONTROL.exists() else "run"
    if signal not in {"run", "pause", "stop"}:
        raise ValueError(f"unrecognized M queue control: {signal!r}")
    if signal in {"pause", "stop"}:
        state["status"] = {"pause": "paused", "stop": "stopped"}[signal]
        atomic_json(OUT / "checkpoint.json", state)
        log("M", state["status"], input_key, 0, "cooperative boundary; no live solver")
        raise QueueControl(state["status"])


def resume_or_build(geo, lib, input_key, state, monitor):
    products = defaultdict(list)
    schemes = dict.fromkeys(s for s, _ in geo.routes)
    indexes = {key: route_index(geo, key) for key in geo.routes}
    cross_flags = {}
    for scheme in schemes:
        check_signal(state, input_key)
        monitor.job = scheme
        path = CACHE / f"{scheme}.json"
        record = state["layouts"].get(scheme, {})
        if record.get("input_key") == input_key and path.exists() and record.get("sha256") == sha(path):
            payload = json.loads(path.read_text(encoding="utf-8"))
            log(scheme, "cache_hit", input_key, 0, f"{len(payload['board_per_route_loss_v2.csv'])} rows")
        else:
            attempt = (record.get("attempts", 0) if record.get("input_key") == input_key else 0) + 1
            if attempt > 2:
                raise RuntimeError(f"{scheme}: retry budget exhausted for {input_key}")
            state["layouts"][scheme] = dict(input_key=input_key, attempts=attempt, status="running")
            atomic_json(OUT / "checkpoint.json", state)
            route_keys = sorted((key for key in geo.routes if key[0] == scheme), key=lambda k: int(k[1]))
            payload = build_layout(geo, lib, scheme, route_keys, indexes, cross_flags)
            atomic_json(path, payload)
            state["layouts"][scheme].update(status="completed", sha256=sha(path))
            atomic_json(OUT / "checkpoint.json", state)
            log(scheme, "completed", input_key, attempt, f"{len(payload['board_per_route_loss_v2.csv'])} rows")
        for name, records in payload.items():
            products[name].extend(records)
    artifact_records("512_E0", products)
    artifact_records("512_best", products)
    return products


def build():
    begin = time.monotonic()
    with queue_lock():
        assert not processes(), "a native RSoft process is active"
        available = psutil.virtual_memory().available
        free = psutil.disk_usage(OUT.anchor).free
        if available < 2.75 * 2**30 or free < 5 * 2**30:
            raise RuntimeError("M source processing withheld due to memory or disk")
        CACHE.mkdir(exist_ok=True)
        with Monitor() as monitor:
            fingerprints = {name: sha(PHASE / name) for name in SOURCES}
            fingerprints.update({path.name: sha(path) for path in (Path(__file__), OUT / "budget_model.py")})
            for table in (B_TABLE, C_TABLE):
                folder = Path(table).parent
                for _, row in rows(PHASE / table):
                    if row.get("evidence_grade") == "B" or row.get("grade_fundamental") == "B":
                        name = (folder / row["source"]).as_posix()
                        fingerprints[name] = sha(PHASE / name)
                        if row.get("source_sha256"):
                            assert fingerprints[name] == row["source_sha256"]
            audited = load(L_DIR + "M_HANDOFF.json")["output_sha256"]
            assert fingerprints[L_EVENTS] == audited["board_proximity_events.csv"]
            assert fingerprints[L_MAP] == load(L_DIR + "L_verification.json")["support_sha256"][
                "mapping/board_parallel_mapping.csv"]
            input_key = hashlib.sha256(json.dumps(fingerprints, sort_keys=True).encode()).hexdigest()
            checkpoint = OUT / "checkpoint.json"
            state = json.loads(checkpoint.read_text(encoding="utf-8")) if checkpoint.exists() else {"layouts": {}}
            state.update(stage="M", status="running", input_key=input_key, native_launches=0, N_started=False)
            atomic_json(checkpoint, state)
            atomic_json(OUT / "source_manifest.json", dict(input_key=input_key, sha256=fingerprints,
                        nominal_RSoft_version="2020.03", phase5_M_native_launches=0,
                        local_native_input_root=str(ROOT.parent / "\u4eff\u771f")))
            log("M", "started", input_key, 0, "foreground postprocessing; one layout worker")
            check_signal(state, input_key)
            geo, lib = Geometry(), Library()
            monitor.job = "load_audit_3D_geometry"
            geo.load_audit()
            check_signal(state, input_key)
            monitor.job = "load_L_geometric_intervals"
            geo.load_proximity()
            geo.load_joint_windows()
            products = resume_or_build(geo, lib, input_key, state, monitor)
            check_signal(state, input_key)
            monitor.job = "merge_M_deliverables"
            products["engineering_diagnostics.csv"] = list(diagnostics())
            for name, values in products.items():
                write_table(OUT / name, SECTIONS[name], values)
        summary = monitor.summary() | {"wall_s": time.monotonic() - begin,
                   "route_primitive_chainage_max_error_mm": geo.length_error,
                   "physical_routes": len(geo.routes), "same_layer_crossing_pair_events": sum(geo.pair_events.values()),
                   "L_pair_intervals": sum(geo.near_events.values()), "L_local_B_pairs": sum(geo.b_near_events.values()),
                   "L_local_B_without_screened_third_pairs": sum(geo.b_near_clean_events.values()),
                   "products": {name: len(records) for name, records in products.items()},
                   "live_solver_processes_at_build_exit": processes()}
        atomic_json(OUT / "resource_summary.json", summary)
        state.update(status="built_awaiting_independent_verification", artifacts={
            name: sha(OUT / name) for name in (*products, "source_manifest.json", "resource_summary.json")})
        atomic_json(checkpoint, state)
        log("M", "built", input_key, 0, "awaiting independent verification")
        print(json.dumps(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.parse_args()
    try:
        build()
    except QueueControl as request:
        print(f"M {request}")
        raise SystemExit(3)

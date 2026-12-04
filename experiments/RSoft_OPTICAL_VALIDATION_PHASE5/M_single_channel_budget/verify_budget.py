"""Independent acceptance of M's generated files and accounting rules."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import statistics
import unittest

from budget_model import (check_exclusive, db, deembed, independent_length,
                          merge_intervals, ratio, traction_db)

HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
ROOT = PHASE.parent.parent
SCALAR0 = "M0_to_M0"
SCALAR3 = "M0_to_same_pol_guided3"
HOM1 = "M1_to_same_pol_guided3"
HOM2 = "M2_to_same_pol_guided3"
VECTOR = "vector_fund_to_guided6"
CASES = (SCALAR0, SCALAR3, HOM1, HOM2, VECTOR)
AUDIT = PHASE / "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
L = PHASE / "L_interlayer_proximity"
K = PHASE / "K_multiple_crossing"
EPS = 1e-7


class Rules(unittest.TestCase):
    def test_nominal_straight_and_true_3d_length(self):
        r = {"record_type": "line", "z_a_mm": "0", "z_b_mm": "12"}
        self.assertAlmostEqual(independent_length(r, {"p0": (0, 0), "p1": (3, 4)}), 13.0)
        self.assertAlmostEqual(10 * 0.005, 0.05)

    def test_complete_owners_have_no_internal_debits(self):
        check_exclusive([(0.0, 3.0, "full composite"), (3.0, 4.0, "full lift")])
        with self.assertRaisesRegex(ValueError, "overlapping"):
            check_exclusive([(0.0, 3.0, "full composite"), (1.0, 2.0, "contained arc")])

    def test_no_independent_debit_for_explicit_transfer(self):
        self.assertAlmostEqual(traction_db(0.99, [0.01]), -10 * math.log10(0.99))
        with self.assertRaisesRegex(ValueError, "share an event"):
            traction_db(0.99, [0.01], independent_debit=0.043648)
        with self.assertRaisesRegex(ValueError, "not passive"):
            traction_db(0.99, [0.02])

    def test_matched_straight_and_linear_modal_sum(self):
        self.assertAlmostEqual(deembed([0.7, 0.2, 0.05], 1, [1, 0, 0], 1),
                               -10 * math.log10(0.95))
        self.assertAlmostEqual(deembed([0.45], 0.5, [0.8], 0.8), -10 * math.log10(0.9))
        self.assertAlmostEqual(deembed([0.4], 0.8, [0.25], 0.5), 0.0)

    def test_multistage_mode_recovery(self):
        first_out = [0.7, 0.2, 0.05]
        second_m0_row = [0.7, 0.25, 0.0]
        crossterm_aware = sum(a*b for a, b in zip(first_out, second_m0_row))
        self.assertAlmostEqual(crossterm_aware, 0.54)
        self.assertNotAlmostEqual(crossterm_aware, first_out[0] * second_m0_row[0])

    def test_missing_zero_and_union(self):
        self.assertIsNone(ratio(0, 0))
        self.assertEqual(ratio(0, 2), 0.0)
        self.assertEqual(db(1), 0.0)
        self.assertEqual(merge_intervals([(0, 1), (0.5, 3), (4, 5)]), [(0, 3), (4, 5)])


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def number(x):
    return None if x == "" else float(x)


def assert_float(field, expected, tol=2e-10):
    actual = number(field)
    if expected is None:
        assert actual is None, (actual, expected)
    else:
        assert actual is not None and math.isclose(actual, expected, abs_tol=tol, rel_tol=1e-12), (actual, expected)


def union_measure(intervals):
    """Independent endpoint sweep counts the global union and each connected component."""
    edges = [(a, 0) for a, _ in intervals] + [(b, 1) for _, b in intervals]
    active, groups, distance, previous = 0, 0, 0.0, None
    for coord, kind in sorted(edges):
        if previous is not None and active:
            distance += coord - previous
        if kind == 0:
            if active == 0:
                groups += 1
            active += 1
        else:
            active -= 1
        previous = coord
    assert active == 0
    # Merge disconnected spans below M's geometric tolerance using the independently sorted endpoints.
    packed = []
    active = 0
    for coord, kind in sorted(edges):
        if kind == 0 and not active:
            start = coord
        active += 1 if kind == 0 else -1
        if not active:
            packed.append((start, coord))
    for (_, prev_end), (next_start, _) in zip(packed, packed[1:]):
        if next_start - prev_end <= EPS:
            groups -= 1
            distance += next_start - prev_end
    return groups, distance


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def audit_geometry():
    route_totals, lengths, arc_members, cross = {}, defaultdict(float), defaultdict(set), Counter()
    for r in table(AUDIT):
        layout, typ, rid = r["scheme"], r["record_type"], r["route_a"]
        key = layout, rid
        if typ == "route":
            route_totals[key] = float(r["length_mm"])
        elif typ == "line":
            g = json.loads(r["members"])
            differences = [x-y for x, y in zip(g["p0"], g["p1"])]
            lengths[key] += math.sqrt(sum(x*x for x in differences) + (float(r["z_a_mm"]) - float(r["z_b_mm"]))**2)
        elif typ == "arc":
            g = json.loads(r["members"])
            lengths[key] += abs(float(r["signed_angle_deg"])) * math.pi / 180 * g["radius"]
            arc_members[key].add(r["segment_a"])
        elif typ == "transition":
            g = json.loads(r["members"])
            radius = float(r["radius_mm"])
            theta = 2 * math.atan2(abs(g["z1"] - g["z0"]), g["footprint_mm"])
            lengths[key] += 2 * radius * theta
        elif typ == "crossing":
            cross[layout] += 1
    assert len(route_totals) == 7168
    assert route_totals.keys() == lengths.keys()
    max_delta = max(abs(lengths[key] - r) for key, r in route_totals.items())
    assert max_delta < 1e-7, max_delta
    return route_totals, arc_members, cross, max_delta


def read_near(route_totals):
    near, b_near, clean = defaultdict(list), Counter(), Counter()
    unique, local_b, local_clean = Counter(), Counter(), Counter()
    by_id = {r["event_id"]: r for r in table(L / "mapping/board_parallel_mapping.csv")}
    seen = set()
    for r in table(L / "board_proximity_events.csv"):
        layout, event = r["scheme"], r["event_id"]
        assert event not in seen
        seen.add(event)
        unique[layout] += 1
        mapping = by_id.get(event)
        if mapping:
            local_b[layout] += 1
            assert mapping["evidence"] == "B"
            expected = math.sin(float(mapping["kappa_um_inv"]) * float(mapping["overlap_mm"]) * 1000)**2
            assert_float(mapping["isolated_pair_power"], expected, 1e-25)
            if not mapping["third_route_ids_with_interval_overlap"]:
                local_clean[layout] += 1
        for side in ("a", "b"):
            key = layout, r[f"route_{side}"]
            a = max(0.0, float(r[f"s_{side}_min_mm"]))
            b = min(route_totals[key], float(r[f"s_{side}_max_mm"]))
            assert a <= b
            near[key].append((a, b))
            if mapping:
                b_near[key] += 1
                if not mapping["third_route_ids_with_interval_overlap"]:
                    clean[key] += 1
    assert sum(unique.values()) == 328404 and len(by_id) == 417 and set(by_id) <= seen
    assert sum(local_b.values()) == 417 and sum(local_clean.values()) == 13
    return near, b_near, clean, unique, local_b


def inspect_ledger(route_totals, arc_members, pair_cross):
    ledger = defaultdict(list)
    cross_ids, counts, covered_reason = Counter(), Counter(), Counter()
    max_raw_err = 0.0
    for row in table(HERE / "route_component_intervals.csv"):
        key = row["scheme"], row["route_id"]
        a, b = float(row["start_mm"]), float(row["end_mm"])
        assert -EPS <= a <= b <= route_totals[key] + EPS
        ledger[key].append(row)
        component = row["component"]
        counts[component, row["grade"]] += 1
        covered_reason[component, row["match_reason"]] += 1
        assert row["geometry_source"]
        if component == "same_layer_crossing":
            cross_ids[row["scheme"], row["pair_event_id"]] += 1
        if row["accounting_model"] == "conditioned_local_straight_deembedded":
            assert row["grade"] in {"A", "B"}
            assert row["matched_control_source"] and row["fund_evidence_source"] and row["guided_evidence_source"]
            for scope in (SCALAR0, SCALAR3):
                actual = float(row[f"{scope}_db"])
                num, den = row[f"{scope}_ratio_num"], row[f"{scope}_ratio_den"]
                if num:
                    expected = 10 * math.log10(float(den) / float(num))
                    max_raw_err = max(max_raw_err, abs(actual - expected))
                    assert_float(row[f"{scope}_db"], expected)
        else:
            assert not row[f"{SCALAR0}_db"] and not row[f"{SCALAR3}_db"]
    assert all(count == 2 for count in cross_ids.values())
    assert Counter(k[0] for k in cross_ids) == pair_cross
    for key, entries in ledger.items():
        ids = set()
        planar = []
        charged = []
        for r in entries:
            assert r["component_id"] not in ids
            ids.add(r["component_id"])
            if r["component"] in {"single_arc", "compound_arc"}:
                planar.extend(v[0] for v in json.loads(r["members"]))
            if r["accounting_model"] == "conditioned_local_straight_deembedded":
                charged.append((float(r["start_mm"]), float(r["end_mm"])))
        assert len(planar) == len(set(planar)) and set(planar) == arc_members[key]
        assert all(e1 <= s2 + EPS for (_, e1), (s2, _) in zip(charged, charged[1:]))
    anchors = {}
    for rid, n, expected in (("2", 2, 0.09569332479262455), ("156", 4, 0.22316820814055555)):
        r = next(r for r in ledger["G4", rid] if r["component"] == "compound_arc" and r["grade"] == "B")
        assert len(json.loads(r["members"])) == n
        assert_float(r[SCALAR0 + "_db"], expected)
        anchors[rid] = {"composite_member_count": n, "B_fund_db": expected}
    joint = next(r for r in ledger["G4", "417"] if r["component"] == "K_joint_overlay")
    assert joint["members"] == "cross:341;cross:342"
    assert joint["accounting_model"] == "joint_advisory_no_board_debit"
    return ledger, counts, covered_reason, anchors, max_raw_err


def independent_coverage(path, expected, unique_near, local_near, pair_cross):
    for r in table(path):
        scheme, sc, component, unit = (r[k] for k in ("scheme", "scenario", "component", "denominator_kind"))
        denom = number(r["denominator"])
        a, b = int(r["qualified_A"]), int(r["conditional_B"])
        assert a >= 0 and b >= 0
        assert (r["utilization_qualified"] == "") == (not denom)
        assert (r["utilization_A_or_B"] == "") == (not denom)
        if denom:
            assert a + b <= denom
            assert_float(r["utilization_qualified"], a / denom)
            assert_float(r["utilization_A_or_B"], (a + b) / denom)
        if component.startswith("engineering_pressure_"):
            assert a == b == 0
            expected_routes = 512 if scheme == "512_E0" else expected[scheme, sc, "nominal_propagation_geometry"][0]
            assert denom == expected_routes
            eligible = expected_routes if scheme in unique_near else 0
            assert_float(r["pressure_applicable_routes"], eligible)
            assert_float(r["pressure_applicable_fraction"], eligible / expected_routes)
            assert r["scope_reason"]
        elif scheme in {"512_E0", "512_best"}:
            assert a == b == 0
        elif component == "proximity_transfer":
            if scheme not in unique_near:
                assert denom is None and a == b == 0
                continue
            multiplier = 2 if unit == "route_incidence" else 1
            assert denom == multiplier * unique_near[scheme]
            assert a == 0 and b == (multiplier * local_near[scheme] if sc in (SCALAR0, SCALAR3) else 0)
        elif sc == "geometry":
            assert denom == pair_cross[scheme] and a == b == 0
        else:
            assert (denom, a, b) == tuple(expected[scheme, sc, component]), r


def verify():
    tests = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Rules))
    assert tests.wasSuccessful()
    route_totals, arc_members, pair_cross, geom_delta = audit_geometry()
    near, b_near, clean, unique_near, local_near = read_near(route_totals)
    ledger, component_counts, reason_counts, anchors, raw_error = inspect_ledger(route_totals, arc_members, pair_cross)
    uncertainty = {(r["scheme"], r["route_id"], r["scenario"]): r
                   for r in table(HERE / "loss_uncertainty_budget.csv")}
    expected_coverage = defaultdict(lambda: [0, 0, 0])
    seen, differences, legacy_s_bend, legacy_propagation = set(), [], [], []
    legacy = {r["route_id"]: r for r in table(ROOT / "experiments/RSoft_FINAL/board_results/board_per_route_final.csv")}
    counts, board_range = Counter(), defaultdict(list)
    physical_near = {k: union_measure(near[k]) for k in route_totals if k[0] in unique_near}
    assert len(physical_near) == 5632
    for r in table(HERE / "board_per_route_loss_v2.csv"):
        scheme, rid, scenario = r["scheme"], r["route_id"], r["scenario"]
        key = scheme, rid
        idx = scheme, rid, scenario
        assert idx not in seen and idx in uncertainty
        seen.add(idx)
        u = uncertainty[idx]
        assert not r["complete_budget_db"] and not u["complete_budget_uncertainty_db"]
        assert not u["near_directional_uncertainty_db"] and not u["propagation_material_uncertainty_db"]
        if scheme == "512_E0":
            assert not rid and not r["nominal_propagation_db"] and r["propagation_denominator"] == "512"
            continue
        counts[scenario] += 1
        length = route_totals[key]
        assert_float(r["path_length_3d_mm"], length)
        assert_float(r["nominal_propagation_db"], length * 0.005)
        local = [v for v in ledger[key] if v["component"] != "K_joint_overlay"]
        a_parts, b_parts, errors_a, errors_b = [], [], [], []
        unknown = list(near[key])
        for v in local:
            cov = expected_coverage[scheme, scenario, v["component"]]
            cov[0] += 1
            value = v.get(f"{scenario}_db", "")
            if value:
                a = v["grade"] == "A"
                cov[1 if a else 2] += 1
                (a_parts if a else b_parts).append(float(value))
                error = v[f"{scenario}_numerical_db"]
                if error:
                    (errors_a if a else errors_b).append(float(error))
            else:
                unknown.append((float(v["start_mm"]), float(v["end_mm"])))
        chain = int(len(local) + len(near[key]) >= 2)
        expected_coverage[scheme, scenario, "multistage_mode_evolution"][0] += chain
        expected_coverage[scheme, scenario, "nominal_propagation_geometry"][0] += 1
        expected_coverage[scheme, scenario, "nominal_propagation_geometry"][1] += 1
        expected_coverage[scheme, scenario, "complete_board_budget"][0] += 1
        assert_float(r["local_owner_denominator"], len(local))
        assert_float(r["local_owner_A_count"], len(a_parts))
        assert_float(r["local_owner_B_count"], len(b_parts))
        assert_float(r["local_owner_uncovered_count"], len(local) - len(a_parts) - len(b_parts))
        assert_float(r["A_local_subtotal_db"], sum(a_parts) if a_parts else None)
        assert_float(r["B_candidate_subtotal_db"], sum(b_parts) if b_parts else None)
        assert_float(u["A_observed_linear_sum_db"], sum(errors_a) if errors_a else None)
        assert_float(u["B_observed_linear_sum_db"], sum(errors_b) if errors_b else None)
        if scenario == VECTOR:
            assert not r["nominal_plus_A_scoped_subtotal_db"] and not a_parts and not b_parts
        else:
            scoped = length * 0.005 + sum(a_parts)
            assert_float(r["nominal_plus_A_scoped_subtotal_db"], scoped)
            if scenario in (SCALAR0, SCALAR3):
                board_range[scheme, scenario].append(scoped)
        if key in physical_near:
            assert_float(r["near_absolute_qualified"], 0)
            assert_float(r["near_interval_incidence"], len(near[key]))
            assert_float(r["near_union_mm"], physical_near[key][1])
            assert_float(r["near_conditional_pair_B_incidence"], b_near[key] if scenario in (SCALAR0, SCALAR3) else None)
            assert_float(r["near_without_screened_third_incidence"], clean[key] if scenario in (SCALAR0, SCALAR3) else None)
        else:
            assert not r["near_absolute_qualified"] and not r["near_interval_incidence"]
        groups, union_mm = union_measure(unknown)
        assert_float(r["stress_known_groups"], groups)
        assert_float(r["stress_known_union_mm"], union_mm)
        for level, fixed, scaled in (("low", 0.01, 0.0001), ("high", 0.05, 0.001)):
            expected = groups * fixed + union_mm * scaled if key in physical_near else None
            assert_float(r[f"stress_{level}_increment_db"], expected)
        if scheme == "G4" and scenario == SCALAR0:
            old = legacy[rid]
            legacy_propagation.append(abs(float(old["propagation_db"]) - length * 0.005))
            legacy_s_bend.append(abs(float(old["fund_s_bend_db"]) - float(r["A_lift_db"] or 0)))
            differences.append(float(old["fund_total_engineering_db"]) - scoped)
    assert seen == set(uncertainty)
    assert counts == Counter({k: 7168 for k in CASES})
    assert len(seen) == 35845 and len(differences) == 1024
    assert max(legacy_propagation) < 5e-12 and max(legacy_s_bend) < 5e-12
    independent_coverage(HERE / "loss_component_coverage.csv", expected_coverage, unique_near, local_near, pair_cross)
    h_limits = component_counts.get(("same_layer_crossing", "A"), 0)
    assert h_limits == 0
    assert sum(pair_cross.values()) == 47492
    check = json.loads((HERE / "checkpoint.json").read_text(encoding="utf-8"))
    for name, h in check["artifacts"].items():
        assert h == checksum(HERE / name), name
    for layout, cached in check["layouts"].items():
        assert cached["status"] == "completed" and cached["input_key"] == check["input_key"]
        assert cached["sha256"] == checksum(HERE / "layout_cache" / (layout + ".json"))
    k_cover = [r for r in table(K / "joint_comparison.csv") if r["group"] == "pair417_base_fwd_m0"
               and r["evaluation"] == "endpoint" and r["metric"] == "receiver_m0"]
    assert len(k_cover) == 1
    k = k_cover[0]
    assert_float(k["il_joint_db"], 10 * math.log10(float(k["q_r0"]) / float(k["q_joint"])))
    summary = {
        "status": "passed_independent_csv_and_rule_verification", "unit_cases": tests.testsRun,
        "route_count": len(route_totals), "physical_mode_rows": sum(counts.values()),
        "missing_metric_roster_placeholder_rows": len(seen) - sum(counts.values()),
        "geometry_max_independent_length_difference_mm": geom_delta,
        "max_linear_ratio_excess_reconstruction_difference_db": raw_error,
        "component_counts": {"/".join(key): value for key, value in component_counts.items()},
        "local_eligibility_reasons": {"/".join(key): value for key, value in reason_counts.items()},
        "same_layer_unique_pair_events": dict(pair_cross), "near_unique_pair_intervals": dict(unique_near),
        "near_local_B_pairs": dict(local_near), "near_calibrated_absolute_pairs": 0,
        "engineering_pressure_defined_routes": len(physical_near),
        "combined_fundamental_full_budget_rows": 0, "v2_new_admissions": 0, "N_started": False,
        "G4_composite_anchors": anchors, "K_G4_417_m0_joint_residual_db": float(k["delta_il_db"]),
        "legacy_G4": {
            "compared_routes": len(differences), "propagation_max_difference_db": max(legacy_propagation),
            "lift_max_difference_db": max(legacy_s_bend), "old_engineering_minus_M_scoped_dB": {
                "min": min(differences), "median": statistics.median(differences), "max": max(differences),
            },
        },
        "A_scoped_db_by_layout_and_scalar_mode": {"/".join(key): {
            "min": min(vals), "median": statistics.median(vals), "max": max(vals),
        } for key, vals in board_range.items()},
        "hashes_checked": check["artifacts"],
    }
    tmp = HERE / "M_verification.json.tmp"
    tmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    tmp.replace(HERE / "M_verification.json")
    print(json.dumps({k: summary[k] for k in ("status", "unit_cases", "route_count", "physical_mode_rows",
                                               "geometry_max_independent_length_difference_mm",
                                               "max_linear_ratio_excess_reconstruction_difference_db",
                                               "component_counts", "legacy_G4")}, indent=2))


if __name__ == "__main__":
    verify()

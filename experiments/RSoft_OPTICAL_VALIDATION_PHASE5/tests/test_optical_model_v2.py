"""Boundary and provenance regression tests for the Phase 5 cost API."""
import json
import math
from pathlib import Path
import sys
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "api"))
from optical_model_v2 import (  # noqa: E402
    DB, OwnedInterval, crossing_crosstalk, crossing_loss, lift_loss, planar_composite_arc_loss,
    planar_single_arc_loss, propagation_loss, proximity_coupling, route_subtotal,
)


CROSSING = dict(same_z=True, kappa_a_mm_inv=0.0, kappa_b_mm_inv=0.0, true_normal_core=True, isolated=True)
LIFT = dict(tangent_equal_opposite=True, isolated=True, mirror_symmetric=True)
ADDITIONS = {
    (7.5, "fund"): 0.40373560186362323, (7.5, "guided"): 0.29596141860884617,
    (12.5, "fund"): 0.19183305686900315, (12.5, "guided"): 0.17776627667583828,
    (25.0, "fund"): 0.07190466096317619, (25.0, "guided"): 0.07124027678110523,
}


class OpticalModelTests(unittest.TestCase):
    def test_nominal_path_and_sensitivity(self):
        nominal = propagation_loss(120)
        scenario = propagation_loss(120, scenario_alpha_db_cm=0.07)
        self.assertEqual(nominal.status, "nominal")
        self.assertAlmostEqual(nominal.value_db, 0.6)
        self.assertEqual(scenario.status, "scenario")
        self.assertAlmostEqual(scenario.value_db, 0.84)
        self.assertIsNone(scenario.model_uncertainty_db)
        self.assertEqual(propagation_loss(0).value_db, 0)
        self.assertIsNone(propagation_loss(None).value_db)
        with self.assertRaises(ValueError):
            propagation_loss(math.nan)

    def test_formal_release_excludes_candidates(self):
        db = json.loads(DB.read_text(encoding="utf-8"))
        rows = db["isolated_scalar_crossing_loss"]
        self.assertEqual(len(rows), 18)
        self.assertEqual(len(db["isolated_r15_dual_arc_lift"]), 20)
        self.assertEqual(len(db["historical_p3_scalar_receiver_projection"]), 10)
        self.assertEqual({row["grade"] for row in rows}, {"A"})
        new = [row for row in rows if row["admission"] == "eligible_new_A"]
        self.assertEqual({(row["angle_deg"], row["mode_scope"]) for row in new}, ADDITIONS.keys())
        for row in new:
            self.assertEqual(len(row["native_artifacts"]), 8)
            self.assertTrue(all(len(item["sha256"]) == 64 for item in row["native_artifacts"]))

    def test_all_new_h_observables(self):
        for (angle, scope), expected in ADDITIONS.items():
            with self.subTest(angle=angle, scope=scope):
                value = crossing_loss(angle, scope, **CROSSING)
                self.assertEqual(value.status, "local_A")
                self.assertEqual(value.admission, "eligible_new_A")
                self.assertEqual(value.mode_scope, scope)
                self.assertAlmostEqual(value.value_db, expected, places=13)
                self.assertAlmostEqual(value.reported_power_ratio, 10 ** (-expected / 10))
                self.assertGreater(value.numerical_sensitivity_db, 0)
                self.assertLess(value.numerical_interval_db[0], value.value_db)
                self.assertGreater(value.numerical_interval_db[1], value.value_db)
                self.assertIsNone(value.model_uncertainty_db)

    def test_crossing_domain_requires_actual_geometry(self):
        self.assertEqual(crossing_loss(7.5, "fund").status, "missing")
        for flags in ({"same_z": False}, {"kappa_a_mm_inv": 1 / 15}, {"isolated": False},
                      {"true_normal_core": False}, {"direction": "reverse"}):
            result = crossing_loss(7.5, "fund", **(CROSSING | flags))
            self.assertEqual(result.status, "out_of_domain")
            self.assertIsNone(result.value_db)
        self.assertIsNone(crossing_loss(7.50001, "fund", **CROSSING).value_db)
        self.assertIsNone(crossing_loss(5.7021484596541, "fund", **CROSSING).value_db)
        self.assertIsNone(crossing_loss(45, "fund", **CROSSING).value_db)
        self.assertIsNone(crossing_loss(25, "vector_fund_to_guided6", **CROSSING).value_db)
        self.assertEqual(crossing_loss(30, "guided", **CROSSING).admission, "inherited_A")

    def test_full_lift_lookup_uses_verified_geometry_and_height(self):
        loss = lift_loss(-50, 15, "M0_to_M0", **LIFT)
        self.assertAlmostEqual(loss.value_db, 0.058987132895439484)
        self.assertEqual(loss.admission, "inherited_A")
        self.assertGreater(loss.numerical_sensitivity_db, 0)
        self.assertIsNone(lift_loss(75, 15, "fund", **LIFT).value_db)
        self.assertIsNone(lift_loss(50, 15, "fund").value_db)
        self.assertEqual(lift_loss(50, 20, "fund", **LIFT).status, "out_of_domain")
        self.assertEqual(lift_loss(50, 15, "fund", **(LIFT | {"isolated": False})).status, "out_of_domain")

    def test_directional_scope_and_missing_coefficients(self):
        for direction in ("P3", "P4"):
            abs_transfer = crossing_crosstalk(5, direction, "fund", launch_port="P1", **CROSSING)
            self.assertIsNone(abs_transfer.reported_power_ratio)
            self.assertEqual(abs_transfer.grade, "E")
        historic = crossing_crosstalk(
            5, "P3", "fund", launch_port="P1", observable="historical_p3_scalar", **CROSSING,
        )
        self.assertEqual(historic.metric, "historical_p3_scalar_projection")
        self.assertAlmostEqual(historic.value_db, -18.310940673270636)
        self.assertIsNone(crossing_crosstalk(
            5, "P4", "fund", launch_port="P1", observable="historical_p3_scalar", **CROSSING,
        ).value_db)
        self.assertIsNone(proximity_coupling(50, 108.75, "fund", geometry_type="parallel").value_db)

    def test_subtotal_partial_coverage_and_exclusive_owner(self):
        lift = lift_loss(50, 15, "fund", **LIFT)
        gap = planar_single_arc_loss(15, 90, "fund")
        terms = [OwnedInterval("lift_1", 1, 3, lift), OwnedInterval("arc_2", 4, 9, gap)]
        result = route_subtotal(20, terms, inventory_complete=True, scenario_alpha_db_cm=0.03)
        self.assertEqual(result["local_coverage_fraction"], 0.5)
        self.assertEqual(result["listed_local_status_counts"], {"local_A": 1, "missing": 1})
        self.assertAlmostEqual(result["covered_local_a_db"], lift.value_db)
        self.assertAlmostEqual(result["propagation"].value_db, 0.1)
        self.assertAlmostEqual(result["engineering_propagation_scenario"].value_db, 0.06)
        self.assertIsNone(result["full_route_loss_db"])
        self.assertIsNone(route_subtotal(None, terms)["inventory_local_terms"])
        self.assertIsNone(route_subtotal(20, inventory_complete=True)["local_coverage_fraction"])
        self.assertIsNone(route_subtotal(20)["covered_local_a_db"])
        with self.assertRaisesRegex(ValueError, "overlap"):
            route_subtotal(20, terms + [OwnedInterval("joint_3", 3, 5, gap)])
        with self.assertRaisesRegex(ValueError, "same launch and receiver"):
            route_subtotal(20, terms, mode_scope="guided")
        self.assertIsNone(planar_composite_arc_loss([(15, 35), (20, -35)], "fund").value_db)


if __name__ == "__main__":
    unittest.main()


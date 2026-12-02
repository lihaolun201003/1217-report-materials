import csv
import hashlib
import json
import math
import sys
import unittest
from collections import Counter
from pathlib import Path


FINAL = Path(__file__).resolve().parents[1]
DB = FINAL / "optical_database"
P4 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE4"
sys.path.insert(0, str(FINAL / "api"))

import optical_model as optical


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class TestOpticalModel(unittest.TestCase):
    def test_manifest_hash_and_core_parameter(self):
        manifest = json.loads((DB / "database_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["version"], "RSoft_7um_1310nm_OpticalDB_v1.0")
        for path, sha in manifest["files"].items():
            self.assertEqual(hashlib.sha256((DB / path).read_bytes()).hexdigest(), sha, path)
            if path.endswith(".csv"):
                self.assertTrue(all(row["normal_core_um"] == "7 x 7" and row["wavelength_nm"] == "1310"
                                    for row in rows(DB / path)), path)
        modes = [row for row in rows(DB / "mode_properties.csv") if row["baseline"] == "True"]
        self.assertEqual(Counter(row["basis"] for row in modes),
                         {"full_vector": 6, "weak_guidance_scalar": 3})
        self.assertEqual(len(rows(DB / "s_bend_loss_final.csv")), 10)

    def test_nominal_and_planar_resolution(self):
        self.assertEqual(optical.propagation_loss(150)["value"], .75)
        r15 = optical.planar_bend_loss(15, 90)
        self.assertEqual(r15["confidence"], "D")
        self.assertEqual(r15["validity"], "envelope_only")
        self.assertAlmostEqual(r15["value"], 7.275286558667515e-6)
        r17 = optical.planar_bend_loss(17, 60)
        self.assertTrue(r17["engineering_proxy"])
        self.assertEqual(r17["rate_db_per_cm"], r15["rate_db_per_cm"])
        self.assertIsNone(optical.planar_bend_loss(80, 30)["value"])

    def test_s_bend_and_complete_route(self):
        bend = optical.s_bend_loss(200, "fund")
        self.assertAlmostEqual(bend["value"], .13857397318803055)
        self.assertIsNone(optical.s_bend_loss(125, "fund")["value"])
        route = {"length_mm": 100, "planar": {}, "elevation": [[200, 15]], "crossings": []}
        budget = optical.evaluate_route(route)
        self.assertAlmostEqual(budget["value"], .5+bend["value"])
        higher = optical.evaluate_route(dict(route, elevation=[[200, 25]]))
        self.assertIsNone(higher["value"])
        self.assertTrue(higher["out_of_range"])
        self.assertIsNone(optical.evaluate_route({"length_mm": 100})["value"])
        for field, malformed in (("crossings", {}), ("elevation", ""), ("planar_bends", "")):
            self.assertIsNone(optical.evaluate_route(dict(route, **{field: malformed}))["value"])
        board = optical.evaluate_board({"routes": {"10": route}, "crossings": ""})["fund"]
        self.assertIsNone(board["directed_events"])
        self.assertIsNone(board["routes"]["10"]["value"])

    def test_crossing_reference_and_interpolation(self):
        reference = rows(DB / "crossing_loss_final.csv")
        self.assertEqual(len(reference), 42)
        for row in reference:
            actual = optical.crossing_loss(row["angle_deg"], row["mode_scope"], "line_line")
            self.assertEqual(actual["value"], float(row["value_db"]))
        left = optical.crossing_loss(45, "fund", "line_line")
        right = optical.crossing_loss(50, "fund", "line_line")
        estimate = optical.crossing_loss(47.5, "fund", "line_line")
        self.assertTrue(estimate["interpolated"])
        self.assertAlmostEqual(estimate["value"], .5*(left["value"]+right["value"]))
        self.assertAlmostEqual(left["value"], .03393, places=5)
        self.assertAlmostEqual(optical.crossing_loss(90, "fund", "line_line")["value"],
                               .01905, places=5)

    def test_directional_values_and_resolution(self):
        reference = rows(DB / "crossing_crosstalk_final.csv")
        self.assertEqual(len(reference), 84)
        for row in reference:
            result = optical.crossing_crosstalk(row["angle_deg"], row["direction"], row["mode_scope"])
            self.assertEqual(result["confidence"], row["precision_state"])
            if row["value_db"]:
                self.assertAlmostEqual(result["value"], float(row["value_db"]))
            else:
                self.assertIsNone(result["value"])
            if row["resolution_db"]:
                self.assertAlmostEqual(result["resolution_db"], float(row["resolution_db"]))
        at90 = optical.crossing_crosstalk(90, "P3", "fund")
        self.assertAlmostEqual(at90["resolution_db"], -88.42, places=2)
        self.assertIsNone(at90["upper_bound_db"])
        self.assertIsNone(optical.crossing_crosstalk(44.5, "P3", "fund")["value"])
        a = optical.crossing_crosstalk(5, "P3", "fund")["value"]
        b = optical.crossing_crosstalk(5.153763, "P3", "fund")["value"]
        c = optical.crossing_crosstalk((5+5.153763)/2, "P3", "fund")
        self.assertAlmostEqual(c["value"], 10*math.log10((10**(a/10)+10**(b/10))/2))

    def test_parallel_model(self):
        kappa = 4.3268055089737575e-13
        p = optical.parallel_coupling(50, 150)
        self.assertEqual(p["confidence"], "B")
        self.assertAlmostEqual(p["value"], math.sin(kappa*150000)**2, delta=1e-28)
        self.assertAlmostEqual(p["model_envelope_power"], 1.1910655332832172e-12, delta=1e-20)
        self.assertTrue(optical.parallel_coupling(55, 150)["interpolated"])
        self.assertIsNone(optical.parallel_coupling(150, 150)["value"])

    def test_linear_pair_sum_and_missing(self):
        geometry = {"length_mm": 100, "planar": {}, "elevation": []}
        board = {"routes": {1: geometry, 2: geometry}, "crossings": [
            {"event_id": 9, "angle_deg": 5, "structure": "line_line", "branch": "P3",
             "route_a": 1, "route_b": 2, "s_a_mm": 50, "s_b_mm": 50},
            {"event_id": 10, "angle_deg": 5, "structure": "line_line", "branch": "P4",
             "route_a": 1, "route_b": 2, "s_a_mm": 50, "s_b_mm": 50},
        ]}
        first = optical.evaluate_board(board)["fund"]["direct_crosstalk_pairs"][0]
        candidate = optical.crossing_crosstalk(5, "P3", "fund")["value"]
        self.assertIsNone(first["power"])
        self.assertAlmostEqual(first["partial_power"], 10**((candidate-.5)/10))
        self.assertFalse(first["valid"])
        self.assertEqual(first["missing_count"], 1)
        board["crossings"][1]["branch"] = "P3"
        pair = optical.evaluate_board(board)["fund"]["direct_crosstalk_pairs"][0]
        self.assertTrue(pair["valid"])
        self.assertAlmostEqual(pair["power"], 2*first["partial_power"])

    def test_five_phase4_budgets_and_g4_curvature(self):
        source = P4 / "04_geometry_mapping"
        expected = {row["geometry"]: row for row in rows(P4 / "scheme_comparison.csv")}
        for scheme in ("G4", "variable_radius", "G5", "G6", "G7"):
            board = json.loads((source / f"{scheme}_geometry.json").read_text(encoding="utf-8-sig"))
            board["scheme"] = scheme
            board["crossings"] = rows(source / f"{scheme}_events.csv")
            result = optical.evaluate_board(board)
            for scope in ("fund", "guided"):
                for statistic, value in result[scope]["loss_statistics_db"].items():
                    if statistic != "n":
                        self.assertAlmostEqual(value, float(expected[scheme][f"{scope}_loss_{statistic}"]), places=10)
                self.assertEqual(result[scope]["directed_events_with_crosstalk_coefficient"],
                                 int(expected[scheme][f"{scope}_xt_covered_events"]))
                for side, value in zip(("lo", "hi"), result[scope]["mean_engineering_stress_interval_db"]):
                    self.assertAlmostEqual(value, float(expected[scheme][f"{scope}_mean_stress_{side}_db"]), places=10)
            if scheme == "G4":
                event = next(row for row in board["crossings"] if row["event_id"] == "581")
                exact = dict(event, source_route="723", destination_route="743", use_g4_curvature=True)
                loss = optical.crossing_loss(event["angle_deg"], "fund", exact)
                self.assertAlmostEqual(loss["value"], .0743208424865345)
                self.assertFalse(loss["engineering_proxy"])
                changed = dict(exact, kappa_b_mm_inv=-float(exact["kappa_b_mm_inv"]))
                self.assertTrue(optical.crossing_loss(event["angle_deg"], "fund", changed)["engineering_proxy"])


if __name__ == "__main__":
    unittest.main()

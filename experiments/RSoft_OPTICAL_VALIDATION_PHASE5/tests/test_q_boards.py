"""Independently check the published Q ledgers against upstream masks and route evidence."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import unittest

import numpy as np

PHASE = Path(__file__).resolve().parents[1]
OUT = PHASE / "board_results"
SCALAR = "M0_to_M0"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class BoardResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inventory = {r["scheme"]: r for r in read_csv(OUT / "Q_scheme_inventory.csv")}
        cls.routes = read_csv(OUT / "Q_route_loss.csv")
        cls.events = read_csv(OUT / "Q_crossing_coverage.csv")
        cls.result = json.loads((OUT / "Q_board_verification.json").read_bytes())

    def test_real_geometry_and_denominators(self):
        count = Counter(r["scheme"] for r in self.events)
        references = dict(G4=1283, variable_radius=1266, G5=4136, G6=4578, G7=4353,
                          **{"512_E1": 30266, "512_E2": 977, "512_E3": 317, "512_E4": 316, "512_E4-A": 317})
        for scheme, n in references.items():
            self.assertEqual(count[scheme], n)
        self.assertEqual(len({(r["scheme"], r["event_id"]) for r in self.events}), len(self.events))
        self.assertEqual(self.inventory["512_E4-B"]["alias_of"], "512_E4")
        self.assertEqual(self.inventory["512_best"]["alias_of"], "512_E4")
        self.assertEqual(self.inventory["512_E0"]["typed_routes"], "0")
        self.assertEqual(self.inventory["512_E0"]["same_layer_events"], "")
        self.assertEqual(self.inventory["512_E0"]["published_crossing_count"], "30542")
        self.assertFalse(any(r["scheme"] in {"512_best", "512_E4-B", "512_E0"} for r in self.routes))
        for scheme in references:
            rows = [r for r in self.routes if r["scheme"] == scheme and r["scenario"] == SCALAR]
            self.assertEqual(sum(int(r["same_layer_cross_event_incidence"]) for r in rows), 2 * count[scheme])

    def test_p_propagation_and_p95(self):
        route_by_key = {(r["scheme"], r["route_id"]): r for r in self.routes if r["scenario"] == SCALAR}
        p = PHASE / "P_material_fabrication_sensitivity/propagation_per_route.csv"
        for r in read_csv(p):
            local = route_by_key[r["scheme"], r["route_id"]]
            self.assertAlmostEqual(float(local["path_length_3d_mm"]) * float(r["alpha_db_cm"]) / 10,
                                   float(r["propagation_loss_db"]), places=12)
        by_scheme = defaultdict(list)
        for (scheme, _), r in route_by_key.items():
            nominal = float(r["path_length_3d_mm"]) * 0.005
            self.assertAlmostEqual(float(r["nominal_propagation_db"]), nominal, places=12)
            local_a = float(r["A_local_subtotal_db"] or 0)
            self.assertAlmostEqual(float(r["nominal_plus_A_scoped_subtotal_db"]), nominal + local_a, places=12)
            by_scheme[scheme].append(nominal + local_a)
        for r in read_csv(OUT / "Q_board_summary.csv"):
            if r["scenario"] == SCALAR and r["metric"] == "nominal_plus_A_scoped_subtotal_db" and r["n_geometry"] != "0":
                values = by_scheme[r["scheme"]]
                self.assertEqual(int(r["n_numeric"]), len(values))
                self.assertAlmostEqual(float(r["p95"]), float(np.quantile(values, 0.95)), places=12)
                self.assertAlmostEqual(float(r["population_sd"]), statistics.pstdev(values), places=12)

    def test_h_domain_and_k_ownership(self):
        h = read_csv(PHASE / "H_crossing_loss_convergence/crossing_loss_final_v2.csv")
        h_new = {(float(r["angle_deg"]), r["mode_scope"]) for r in h if r["release_admission"] == "eligible_new_A"}
        self.assertEqual(h_new, {(a, m) for a in (7.5, 12.5, 25.0) for m in ("fund", "guided")})
        for r in self.events:
            if r["scalar_fund_grade"] == "A":
                self.assertEqual(r["structure"], "line_line")
                self.assertAlmostEqual(float(r["z_a_mm"]), float(r["z_b_mm"]), places=7)
                self.assertTrue(r["H_exact_A_angle_candidate_deg"])
            self.assertEqual(r["board_direct_absolute_grade"], "E")
        k = {r["event_id"]: r for r in self.events if r["K_exclusive_group"]}
        self.assertEqual(set(k), {"341", "342"})
        self.assertTrue(all(r["scalar_fund_A_db"] == "" and r["scalar_fund_B_db"] == "" for r in k.values()))

    def test_unavailable_board_coefficients_stay_null(self):
        mask = PHASE / "N_incoherent_multimode_network/network_validity_mask.npz"
        with np.load(mask, allow_pickle=False) as n:
            self.assertFalse(bool(n["exact_terminal_default_valid"]))
            self.assertEqual(n["exact_terminal_valid_coordinates"].shape, (0, 5))
        for r in self.routes:
            self.assertEqual(r["complete_loss_valid"], "False")
            self.assertTrue(all(r[col] == "" for col in ("complete_budget_db", "direct_crosstalk_linear",
                                                        "multistage_crosstalk_linear")))
        route_masks = read_csv(OUT / "Q_crosstalk_route_mask.csv")
        self.assertEqual(len(route_masks), self.result["physical_routes"] * 2)
        for r in route_masks:
            self.assertEqual((r["direct_valid"], r["multistage_valid"]), ("False", "False"))
            self.assertTrue(all(r[col] == "" for col in ("direct_power", "direct_db", "multistage_power", "multistage_db")))
        for r in read_csv(OUT / "Q_crosstalk_coverage.csv"):
            self.assertEqual(r["complete_absolute_same_layer_event_count"], "0")
            self.assertEqual(r["max_complete_board_crosstalk_db"], "")
            self.assertEqual(r["direct_same_layer_event_denominator"], r["E_unqualified_absolute_same_layer_event_count"])

    def test_outputs_match_recorded_hash(self):
        for name, expected in self.result["outputs"].items():
            self.assertEqual(hashlib.sha256((OUT / name).read_bytes()).hexdigest(), expected, name)


if __name__ == "__main__":
    unittest.main()


"""Acceptance checks for database integration and missing-state propagation."""

import sys
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import optical_model as optical


class CandidateAPI(unittest.TestCase):
    def test_missing_crossing_is_not_a_zero(self):
        for angle in (0, 2.5):
            self.assertIsNone(optical.crossing_loss(angle, "fund", "line_line")["value"])
        self.assertIsNone(optical.crossing_loss(60, "fund", "arc_arc")["value"])

    def test_mixed_guided_requires_mode_selection(self):
        self.assertIsNone(optical.crossing_loss(60, "guided", "line_line")["value"])

    def test_forward_crosstalk_contains_no_absolute_fabrication(self):
        for port in optical.DIRECTIONS:
            result = optical.crossing_crosstalk(10, port, "fund")
            self.assertIsNone(result["value"])
            self.assertIn("observations", result)

    def test_missing_inventory_and_zero_events_are_distinct(self):
        route = {"length_mm": 150, "planar": {}, "elevation": []}
        self.assertIsNone(optical.evaluate_route(route)["value"])
        complete = optical.evaluate_route(dict(route, crossings=[]))
        self.assertAlmostEqual(complete["value"], .75)
        self.assertEqual(complete["components"]["crossing"]["value"], 0)
        self.assertIsNone(complete["complete_end_to_end_loss_db"])

    def test_board_routes_require_independent_port_evidence(self):
        route = {"length_mm": 10, "planar": {}, "elevation": []}
        board = {"routes": {"1": route, "2": route}, "crossings": [{
            "route_a": "1", "route_b": "2", "s_a_mm": 5, "s_b_mm": 5,
            "event_id": "1", "angle_deg": 60, "branch": "P4", "structure": "line_line",
        }]}
        result = optical.evaluate_board(board)["fund"]
        self.assertEqual(result["directed_events"], 2)
        self.assertEqual(result["absolute_xt_by_local_port"]["P4"]["coverage"], 0.0)
        self.assertEqual(result["engineering_statistics_db"]["n"], 0)
        self.assertIsNone(result["absolute_crosstalk_db"])

    @unittest.skipUnless(optical.MODEL_FILE.is_file(), "P6 outputs require the integrated study")
    def test_integrated_fits_remain_solver_and_mode_specific(self):
        self.assertIsNone(optical.crossing_loss(40, "fund", "line_line")["value"])
        for angle, mode, solver in (
            (15, "fund", "BeamPROP"), (60, "fund", "FullWAVE"),
            (15, "guided_3mode_bpm", "BeamPROP"), (60, "guided_6mode_fullwave", "FullWAVE"),
        ):
            result = optical.crossing_loss(angle, mode, {"structure": "line_line", "solver": solver})
            self.assertIsNotNone(result["value"])
            self.assertIsNotNone(result["validation_error_db"])
            self.assertEqual(result["solver"], solver)


if __name__ == "__main__":
    unittest.main()

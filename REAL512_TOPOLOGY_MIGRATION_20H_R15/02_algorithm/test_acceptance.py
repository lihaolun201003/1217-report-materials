"""Focused controls for the 512 input seam and the retained geometry gates."""
import copy
import math
import unittest

from router import *
from validate import frozen_geometry_errors, radius_check, crossing_recount


class AcceptanceControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records, cls.ports, cls.digest = frozen()
        cls.rid = next(rid for rid, record in cls.records.items()
                       if 15 < abs(cls.ports[record["source_endpoint"]]["routing_xy"][1]
                                   - cls.ports[record["target_endpoint"]]["routing_xy"][1]) < 65)
        cls.record = cls.records[cls.rid]

    def test_frozen_mapping_coverage_and_profile(self):
        self.assertEqual(len(self.records), 512)
        self.assertEqual(len(self.ports), 1024)
        self.assertEqual(len(HEIGHT), 20)
        self.assertEqual(self.digest, fingerprint()["sha256"])
        self.assertFalse(19 in HEIGHT)
        self.assertEqual(set((self.ports[p]["row"], self.ports[p]["z_mm"]) for p in self.ports),
                         {(1, 0.025), (2, 0.525)})

    def test_minimum_radius_and_retained_transition_rule(self):
        row = int(self.record["source_row"])
        route = make_route(self.record, self.ports, INTERFACE[row], radius=16.)
        self.assertEqual(radius_check([route])["violations"], [])
        hidden = copy.deepcopy(route)
        arc = next(p for p in hidden["parts"][0]["primitives"] if p["kind"] == "arc")
        arc["radius"] = 14.9
        self.assertIn("flat_arc_radius_below_minimum",
                      [v["kind"] for v in radius_check([hidden])["violations"]])
        lifted = make_route(self.record, self.ports, 8)
        lifted["parts"][1]["radius_mm"] = 14.9
        self.assertIn("transition_declared_radius_not_r15",
                      [v["kind"] for v in radius_check([lifted])["violations"]])

    def test_49_micron_layer_pitch_is_rejected(self):
        model_planes = copy.deepcopy(PLANES)
        model_planes[3]["z_mm"] -= .001
        checks = native.check_model(model_planes, "49 um negative control")
        self.assertTrue(checks["violations"])

    def test_strict_d56_rejects_79_micron_parallel_gap(self):
        a = d56.prepare_route([dict(kind="line", p0=[1., 10.], p1=[149., 10.])], 1)
        b = d56.prepare_route([dict(kind="line", p0=[1., 10.079], p1=[149., 10.079])], 2)
        check = d56.evaluate_pair(a, b, clearance=CLEARANCE, policy="strict")
        self.assertFalse(check["valid"])
        self.assertIn("spacing", [v["kind"] for v in check["violations"]])

    def test_bad_port_and_transition_pose_are_rejected(self):
        route = make_route(self.record, self.ports, 8)
        self.assertEqual(native.check_structure([route], MODEL, self.ports)["violations"], [])
        dirty = copy.deepcopy(route)
        dirty["parts"][1]["start"][1] += .001
        self.assertTrue(native.check_structure([dirty], MODEL, self.ports)["violations"])
        self.assertTrue(frozen_geometry_errors({self.rid: route}, {self.rid: dirty}))
        dirty = copy.deepcopy(route)
        dirty["source_endpoint"], dirty["target_endpoint"] = (
            dirty["target_endpoint"], dirty["source_endpoint"])
        self.assertTrue(native.check_structure([dirty], MODEL, self.ports)["violations"])

    def test_d56_rejects_overlap_and_accepts_genuine_crossing(self):
        p = lambda a, b: [dict(kind="line", p0=a, p1=b)]
        a = d56.prepare_route(p((0., 5.), (150., 5.)), 1)
        b = d56.prepare_route(p((30., 5.), (150., 5.)), 2)
        self.assertFalse(d56.evaluate_pair(a, b, policy="strict")["valid"])
        c = d56.prepare_route(p((10., 1.), (140., 31.)), 3)
        valid = d56.evaluate_pair(a, c, policy="strict")
        self.assertTrue(valid["valid"])
        self.assertEqual(len(valid["crossings"]), 1)
        self.assertLess(math.degrees(math.asin(valid["crossings"][0]["sine"])), 45.)
        d = d56.prepare_route(p((10., 1.9), (140., 8.1)), 4)
        self.assertFalse(d56.evaluate_pair(a, d, policy="strict")["valid"])

    def test_projection_cross_height_is_separate(self):
        row = int(self.record["source_row"])
        a = dict(route_id=1, parts=[dict(kind="flat", z_mm=HEIGHT[INTERFACE[row]], primitives=[
            dict(kind="line", p0=[0., 70.], p1=[150., 70.])])])
        b = dict(route_id=2, parts=[dict(kind="flat", z_mm=HEIGHT[INTERFACE[3-row]], primitives=[
            dict(kind="line", p0=[0., 60.], p1=[150., 85.])])])
        same, project, bad, _ = crossing_recount([a, b])
        self.assertEqual(len(same), 0)
        self.assertEqual(len(project), 1)
        self.assertFalse(bad)


if __name__ == "__main__":
    unittest.main()

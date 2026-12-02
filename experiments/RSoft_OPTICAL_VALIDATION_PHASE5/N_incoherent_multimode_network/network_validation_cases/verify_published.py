"""Validate published masks and a deliberately isolated, ordered G4 stress slice."""
from collections import Counter
import csv
import json
from math import isclose, log10
from pathlib import Path
import sys

import numpy as np

OUT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(OUT))
from multimode_power_transfer import Edge, Network, Port
from verify_n import write_json, read_rows, SCHEMES, L_SCHEMES

GEOMETRY_TOL = 2e-8


def verify_exports():
    count = Counter()
    numeric_columns = ("direct_crosstalk_linear","multistage_crosstalk_linear",
                       "complete_board_output_linear","complete_direct_db","complete_multistage_db")
    for row in read_rows(OUT/"board_multistage_crosstalk.csv"):
        assert row["complete_valid"] == "False" and all(not row[k] for k in numeric_columns)
        assert row["direction"] in {"+","-"}
        count[row["scheme"],row["direction"]] += 1
        if row["direction"]=="-" or row["scenario"]=="vector_fund_to_guided6":
            assert not row["M_forward_scoped_A_subtotal_db"]
        if row["scenario"]=="vector_fund_to_guided6":
            assert not row["nominal_no_event_power"]
        if row["scheme"] in L_SCHEMES:
            assert row["L_screen_inventory_available"]=="True"
        else:
            assert row["L_screen_inventory_available"]=="False" and not row["L_pair_incidence"]
    assert sum(count.values()) == 71690
    assert sum(count["512_E0",d] for d in {"+","-"}) == 10
    return {"serialized_rows":sum(count.values()),"exact_board_results":0,
            "physical_rows":sum(count.values())-10,"E0_placeholder_rows":10}


def selected_stress():
    with np.load(OUT/"board_power_transfer_matrix.npz",allow_pickle=False) as board, \
         np.load(OUT/"network_validity_mask.npz",allow_pickle=False) as mask:
        assert board["exact_coo"].shape == mask["exact_terminal_valid_coordinates"].shape == (0,5)
        assert board["exact_linear_power"].size == 0 and np.isnan(board["exact_board_power_default"])
        assert not mask["full_board_quantitative_ready"] and not mask["exact_terminal_default_valid"]
        for name in SCHEMES:
            p = name+"__"
            n = len(board[p+"route_id"])
            inputs = board[p+"terminal_input_station_by_route_direction"]
            outputs = board[p+"terminal_output_station_by_route_direction"]
            np.testing.assert_array_equal(inputs[:,::-1],outputs)
            assert np.all(inputs[:,0] < inputs[:,1])
            np.testing.assert_array_equal(board[p+"terminal_port_count_by_basis"], [6*n,12*n])
        ids = board["G4__event_id"]
        station = board["G4__station_mm"]
        event = board["G4__side_event"]
        route = board["G4__side_route"]
        center = board["G4__side_center"]
        angle = board["G4__event_angle_deg"]
        orient = board["G4__event_J_orientation_b_aligned"]
        tangent = board["G4__side_tangent_plus_at_center"]
        anchors = {}
        for label in ("341","342"):
            index = np.flatnonzero(ids == "A:"+label).item()
            slots = np.flatnonzero(event == index)
            assert len(slots)==2 and list(route[slots])[0]==417
            anchors[label] = {"locations":[{"route":int(route[k]),"s_mm":float(station[center[k]]),
                "positive_tangent":tangent[k].tolist(),"station_index":int(center[k])} for k in slots],
                "branch_aligned_to_main":int(orient[index]),"J_signed_native_angle_deg":float(angle[index])}
        assert anchors["341"]["branch_aligned_to_main"] == 1
        assert anchors["342"]["branch_aligned_to_main"] == -1
        a,b = (anchors[key]["locations"][0] for key in ("341","342"))
        span = b["s_mm"]-a["s_mm"]
        assert abs(span*1000-402.709911585049) < GEOMETRY_TOL*1000
        assert [anchors[key]["locations"][1]["route"] for key in ("341","342")] == [432,435]
        # Product along the measured station axis, using the board's nominal
        # factors; its consistency is tested against an independent dB formula.
        lo = board["G4__edge_lo"]
        hi = board["G4__edge_hi"]
        live = ((lo >= a["station_index"]) & (hi <= b["station_index"]) &
                (board["G4__edge_route_id"] == 417))
        assert live.any()
        factor = float(np.prod(board["G4__edge_nominal_factor"][live]))
        assert isclose(factor,10**(-.005*span/10),abs_tol=1e-13)
        n_overlapped=int(np.count_nonzero(board["G4__edge_window_depth"][live]))
        assert n_overlapped > 0
    return anchors, span, factor, n_overlapped


def run():
    exports = verify_exports()
    anchors, span, t, n_overlapped = selected_stress()
    cases = []

    for d, first, second, p, q in ((1,"341","342",.10,.20),(-1,"342","341",.08,.12)):
        def main(plane):
            return Port("417",plane,d,"scalar3_fixed_pol","M0")
        def branch(key, plane):
            a = anchors[key]
            return Port(str(a["locations"][1]["route"]),plane,d*a["branch_aligned_to_main"],
                        "scalar3_fixed_pol","M0")

        source, retained = branch(first,"source"), branch(first,"receiver")
        left, right, main_exit = main(first+"out"),main(second+"in"),main(second+"out")
        dst = branch(second,"receiver")
        support = [Edge(source,retained,1-p,0),Edge(source,left,p,1),Edge(left,right,t,0),
                   Edge(right,dst,q,1),Edge(right,main_exit,1-q,0)]
        n = Network(support,[retained,main_exit,dst])
        assumed = n.solve(source)
        expected = np.asarray([[1-p,0,0],[0,p*t*(1-q),0],[0,0,p*t*q]])
        np.testing.assert_allclose(assumed.exact_power,expected,rtol=0,atol=2e-13)
        assert isclose(assumed.complete_total.sum(),1-p*(1-t),abs_tol=3e-13)
        unresolved_edges = [Edge(e.src,e.dst,None if e.src!=left else t,e.transfers) for e in support]
        unresolved = Network(unresolved_edges,[retained,main_exit,dst]).solve(source)
        assert not unresolved.valid[2,2] and np.isnan(unresolved.complete_total[2])
        assert unresolved.accepted_only[2,2] == 0
        cases.append({"route_417_direction":d,"event_order":[first,second],
                      "source_branch":{"route":source.route,"direction":source.direction},
                      "destination_branch":{"route":dst.route,"direction":dst.direction},
                      "assumed_crossing_coefficients":[p,q],
                      "status":"synthetic_coefficients_on_true_geometry",
                      "receiver_power_linear_under_assumptions":float(assumed.exact_power[2,2]),
                      "receiver_power_db_under_assumptions":10*log10(assumed.exact_power[2,2]),
                      "direct_receiver_power_linear_under_assumptions":float(assumed.exact_power[1,2]),
                      "masked_receiver_power":None,
                      "stress_receiver_exact_with_unresolved_inputs":bool(unresolved.valid[2,2]),
                      "observed_declared_column_total":float(assumed.complete_total.sum())})
    result = {"historical_geometric_anchors": anchors,"main_span_mm":span,"nominal_span_factor":t,
              "board_spans_with_active_unresolved_windows":n_overlapped,
              "basis":"scalar3_fixed_pol, only M0 injects; the scenario assumes no cross-mode transfer",
              "scope_assumptions":["Only these two events connect the three local routes",
                                   "Assigned p and q exercise direction and order; they are arbitrary stress inputs",
                                   "No reflection, external routes, other local interactions or mode conversion",
                                   "Power addition assumes incoherence; nominal attenuation only on main span"],
              "cases":cases,"board_eligible":False,"published_export_checks":exports}
    write_json(OUT/"network_validation_cases"/"G4_417_two_direction_mask_and_stress.json",result)
    return result


if __name__=="__main__":
    print(json.dumps(run(),ensure_ascii=False))

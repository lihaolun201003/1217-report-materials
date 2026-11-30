"""Check final tables against successfully recorded native RSoft cases."""
import json
import math

from convergence_runs import ROOT
from reduce_crossings import table
from run_rsoft import HEIGHTS,digest


def verify():
    s=table(ROOT/"s_bend_final.csv")
    assert {int(r["height_um"]) for r in s}==set(HEIGHTS)
    assert all(int(r["tested_grid_levels"])>=3 for r in s)
    for r in s:
        calc=-10*math.log10(float(r["bend_fund"])/float(r["straight_fund"]))
        assert abs(calc-float(r["lfund_db"]))<1e-10
        guided=-10*math.log10(float(r["bend_guided"])/float(r["straight_guided"]))
        assert abs(guided-float(r["lguided_db"]))<1e-10
        for key in ("path_bend","path_straight"):
            p=ROOT/r[key]
            execution=json.loads((p/"execution.json").read_text(encoding="utf-8"))
            assert execution["success"]
            assert digest(p/"design.ind")==execution["parameters"]["input_sha256"]
            cached=json.loads((p.parent/"success.json").read_text(encoding="utf-8"))
            assert cached["attempt"]==p.name
            assert digest(p/"out.mon")==cached["output_sha256"]["out.mon"]
    crosses=table(ROOT/"crossing_final.csv")
    assert len(crosses)==25
    assert {5.153763,45,60,75,90}.issubset({float(r["angle_deg"]) for r in crosses})
    f=table(ROOT/"03_crossing_crosstalk"/"fullwave_convergence.csv")
    for phase,pairs in (("out.mon",table(ROOT/"02_crossing_loss"/"bpm_convergence.csv")),("out.tmn",f)):
        unique={(r["pair"],r["control"]) for r in pairs}
        for pair in unique:
            for rel in pair:
                p=ROOT/rel
                data=json.loads((p/"execution.json").read_text(encoding="utf-8"))
                cache=json.loads((p.parent/"success.json").read_text(encoding="utf-8"))
                assert data["success"] and cache["attempt"]==p.name
                assert digest(p/phase)==cache["output_sha256"][phase]
    assert len(table(ROOT/"04_board_prediction"/"board_engineering_budget.csv"))==1024
    board=json.loads((ROOT/"04_board_prediction"/"board_budget_summary.json").read_text(encoding="utf-8"))
    assert board["transition_events"]==1950 and board["crossing_events"]==1283
    assert not board["network_ready"]
    assert not (ROOT/"crosstalk_matrix.npz").exists()
    print("Verified 10 rise classes, 25 crossing angles, 1024 route budgets and native output hashes.")


if __name__=="__main__":
    verify()

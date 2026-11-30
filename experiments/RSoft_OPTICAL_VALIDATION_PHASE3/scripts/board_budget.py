"""Create documented partial board loss budgets and the requested comparison figures."""
from collections import defaultdict,Counter
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from convergence_runs import ROOT,BASE
from reduce_crossings import table
from run_rsoft import ALPHA_DB_CM,write_json
from summarize import csv_table,native_files


def board():
    saved=ROOT/"00_baseline_audit"/"reference_geometry"
    g=saved if (saved/"routes_geometry.csv").is_file() else BASE/"08_board_prediction"
    ref=saved/"phase1_bend_arc_loss_envelope.csv"
    if not ref.is_file():
        ref=BASE/"03_bending_loss"/"bend_arc_loss_envelope.csv"
    r15_noise=max(float(r["max_abs_computed_db_per_cm"]) for r in table(ref)
                  if float(r["radius_mm"])==15)
    routes=table(g/"routes_geometry.csv")
    bends=defaultdict(list)
    crossings=Counter()
    for t in table(g/"transition_geometry.csv"):
        bends[int(t["route_id"])].append((abs(round(float(t["signed_height_um"])))))
    for c in table(g/"crossings_geometry.csv"):
        crossings.update([int(c["route_a"]),int(c["route_b"])])
    estimates={int(r["height_um"]):r for r in table(ROOT/"s_bend_final.csv")}
    rows=[]
    for r in routes:
        route_id=int(r["route_id"])
        length=float(r["total_length_mm"])
        prop=length*ALPHA_DB_CM/10
        counts=bends[route_id]
        row=dict(route_id=route_id,length_mm=length,nominal_prop_db=prop,
                 planar_arc_length_mm=float(r["planar_arc_length_mm"]),
                 planar_r15_resolution_budget_db=r15_noise*float(r["planar_arc_length_mm"])/10,

                 sbend_count=len(counts),crossing_count=crossings[route_id],
                 sbend_candidate_complete=all(h in estimates for h in counts),
                 sbend_controls_within_target_count=sum(estimates[h]["status"] in {"tested_controls_within_target","tested_nearby_controls_within_target"}
                                                         for h in counts if h in estimates))
        for scope in ("fund","guided"):
            val,lo,hi=0.,0.,0.
            if row["sbend_candidate_complete"]:
                for h in counts:
                    center=float(estimates[h][f"l{scope}_db"])
                    uncertainty=float(estimates[h][f"observed_{scope}_uncertainty_db"])
                    val+=center
                    lo+=center-uncertainty
                    hi+=center+uncertainty
                row.update({f"sbend_{scope}_budget_db":val, f"prop_plus_{scope}_budget_db":prop+val,
                            f"prop_plus_{scope}_sampled_sensitivity_lo_db":prop+lo,
                            f"prop_plus_{scope}_sampled_sensitivity_hi_db":prop+hi})
            else:
                row.update({f"sbend_{scope}_budget_db":None,f"prop_plus_{scope}_budget_db":None,
                            f"prop_plus_{scope}_sampled_sensitivity_lo_db":None,
                            f"prop_plus_{scope}_sampled_sensitivity_hi_db":None})
        rows.append(row)
    csv_table(ROOT/"08_board_prediction"/"board_engineering_budget.csv",rows)
    summary={}
    for field in ("nominal_prop_db","sbend_fund_budget_db","sbend_guided_budget_db",
                  "planar_r15_resolution_budget_db","prop_plus_fund_budget_db","prop_plus_guided_budget_db"):
        values=np.asarray([r[field] for r in rows if r[field] is not None])
        if len(values):
            summary[field]={name:float(f(values)) for name,f in
                (("min",min),("max",max),("mean",np.mean),("median",np.median),("p95",lambda x:np.percentile(x,95)),("p99",lambda x:np.percentile(x,99)))}
    worst={field: max((r for r in rows if r[field] is not None),key=lambda r:r[field])["route_id"] for field in summary}
    write_json(ROOT/"board_summary.json",{
        "geometry":"Phase 1 frozen G4", "routes":len(rows),"crossing_events":sum(crossings.values())//2,
        "routes_with_crossing":len(crossings),"transition_events":sum(map(len,bends.values())),
        "scope":"Nominal propagation and independently fundamental-launched S-bend bookkeeping.",
        "excluded":"Crossings and modal recoupling remain unquantified. The prior planar R15 resolution envelope is a separate term.",
        "uncertainty":"Envelope of sampled S-bend numerical settings, not a physical bound or confidence interval.",
        "statistics":summary,"worst_route_by_available_budget_metric":worst,"network_ready":False,"matrix_ready":False,"models":{"A":"partial engineering budget","B":"missing directional guided-modes transfer","C":"missing complex scattering"}})


if __name__=="__main__":
    board()



"""Complete four-configuration Green-field scans for the 27 additional board segments.
Run python -B fem/scalar/board_displacements.py after board_proximity_events.csv is assembled.
Inputs are restricted to measured local displacement components of exact parallel events.
"""
import csv
import hashlib
import json
import math

import green_scan as g

BOARD = g.OUT.parents[1]/"board_proximity_events.csv"
# Approximate group identifiers reported by the complete board geometry extraction.
# All model inputs use full-precision coordinates read from the event table.
GROUPS = ((14.608016,100),(27.556783,100),(13.173777,100),(54.853714,50),
          (46.804575,50),(26.726900,50),(59.579964,50),(56.448876,50),
          (43.978071,50),(12.402155,100))
TOL_UM = 1.e-5


def get_segments():
    groups = [[] for _ in GROUPS]
    with BOARD.open(encoding="utf-8-sig",newline="") as stream:
        for row in csv.DictReader(stream):
            if row["event_class"]!="parallel" or float(row["signed_angle_deg"])>=90:
                continue
            if float(row["overlap_parallel_mm"])<=0:
                continue
            dx=1000*math.hypot(float(row["x_a_mm"])-float(row["x_b_mm"]),
                               float(row["y_a_mm"])-float(row["y_b_mm"]))
            dy=abs(float(row["dz_um"]))
            for i,(qx,qy) in enumerate(GROUPS):
                if abs(dx-qx)<=TOL_UM and abs(dy-qy)<=TOL_UM:
                    assert abs(math.hypot(dx,dy)-float(row["center_distance_um"]))<TOL_UM
                    groups[i].append((row["event_id"],row["scheme"],row["route_a"],row["route_b"],
                                      dx,dy,float(row["overlap_parallel_mm"])))
                    break
    assert all(groups) and sum(map(len,groups))==27
    return [sorted(group) for group in groups]


def main():
    groups = get_segments()
    offsets=[]
    for group in groups:
        # First observed event supplies this group's actual offset. Report residuals.
        _,_,_,_,dx,dy,_=group[0]
        offsets.append((math.hypot(dx,dy),"xy",dx,dy))
    cases=[]
    provenance={}
    for src in g.CASES:
        rows,provenance[src]=g.read_case(src,offsets)
        cases.extend(rows)
    models,joins=[],[]
    for group,(d,axis,dx,dy) in zip(groups,offsets):
        records=[r for r in cases if r["d_um"]==d]
        assert len(records)==4
        primary=next(r for r in records if r["case"]==g.CASES[-1])
        k=primary["kappa_um_inv"]
        s=primary["amplitude_overlap"]
        in_domain=d<=100
        grade="B" if in_domain else "D"
        max_offset_error=max(math.hypot(dx-gdx,dy-gdy) for _,_,_,_,gdx,gdy,_ in group)
        assert max_offset_error<2*TOL_UM
        model_key=f"green_xy_{dx:.6f}_{dy:.6f}"
        models.append(dict(displacement_id=model_key,dx_um=dx,dy_um=dy,center_spacing_um=d,
                    minimum_square_edge_gap_um=math.hypot(max(0,dx-7),max(0,dy-7)),
                    scalar_kappa_um_inv=k,kappa_grid_window_min=min(r["kappa_um_inv"] for r in records),
                    kappa_grid_window_max=max(r["kappa_um_inv"] for r in records),
                    scalar_mode_amplitude_overlap=s,scalar_mode_intensity_overlap=s*s,
                    overlap_grid_window_min=min(r["amplitude_overlap"] for r in records),
                    overlap_grid_window_max=max(r["amplitude_overlap"] for r in records),
                    scalar_lc_mm=math.pi/(2*k*1000),scalar_evidence=grade,
                    scalar_status="within_archived_distance_range_engineering_candidate" if in_domain else "beyond_100um_conditional_extrapolation",
                    native_status="no_matching_native_observation",native_evidence="E",configuration_count=4,
                    max_group_displacement_discrepancy_um=max_offset_error,event_count=len(group),
                    route_pairs="|".join(f"{scheme}.{a}-{b}" for _,scheme,a,b,_,_,_ in group),
                    event_ids="|".join(r[0] for r in group)))
        for eid,scheme,a,b,exact_dx,exact_dy,length in group:
            joins.append(dict(event_id=eid,scheme=scheme,route_a=a,route_b=b,dx_um=exact_dx,dy_um=exact_dy,
                              positive_parallel_length_mm=length,displacement_id=model_key,
                              scalar_evidence=grade))
    assert len({r["event_id"] for r in joins})==len(joins)==27 and len(cases)==40
    assert all(0<r["kappa_grid_window_min"]<=r["scalar_kappa_um_inv"]<=r["kappa_grid_window_max"] for r in models)
    g.write_csv("board_displacement_models.csv",models)
    g.write_csv("board_displacement_cases.csv",cases)
    g.write_csv("board_displacement_events.csv",joins)
    manifest=dict(board_geometry="L/board_proximity_events.csv",selected_geometry_sha256=g.sha(g.OUT/"board_displacement_events.csv"),
        code_sha256=g.sha(__import__("pathlib").Path(__file__)),green_core_code_sha256=g.sha(g.OUT/"green_scan.py"),
        native_source=provenance,n_offsets=len(models),n_cases=len(cases),n_events=len(joins),
        counts_by_evidence={gr:sum(r["event_count"] for r in models if r["scalar_evidence"]==gr) for gr in ("B","D")},
        method="Axis-resolved local displacement inside the 2D K0 overlap kernel for the normalized scalar fundamental. Finite source-core samples; four native grid/window settings. Identical straight guides, positive co-propagating overlap and phase matching only.",
        domain="10-20 um independently calibrated from archived resolved native splitting. 20-100 um historical scalar model range with reduced native observability. d>100 um is outside the historical model range. Empirical sensitivity spans have no strict-bound interpretation.",
        sha256={name:g.sha(g.OUT/name) for name in ("board_displacement_models.csv","board_displacement_cases.csv","board_displacement_events.csv")})
    tmp=g.OUT/"board_displacement_verification.tmp"
    tmp.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding="utf-8")
    tmp.replace(g.OUT/"board_displacement_verification.json")
    print(manifest["counts_by_evidence"])


if __name__=="__main__":
    main()

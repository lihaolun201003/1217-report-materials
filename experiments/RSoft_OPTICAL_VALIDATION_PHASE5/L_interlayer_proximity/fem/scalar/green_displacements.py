"""Matched displacement Green scans using SOURCE geometry; writes only in fem/scalar."""
import csv
import math
from pathlib import Path
import green_scan as g

board = g.OUT.parents[3]/"RSoft_FINAL"/"board_results"/"04_geometry_mapping"/"G4_parallel_neighbours.csv"
pairs = []
for row in csv.DictReader(board.open(encoding="utf-8-sig")):
    d = float(row["separation_um"])
    dy = abs(float(row["z_a"])-float(row["z_b"]))*1000
    if abs(d-50)<1.e-5 or abs(dy-50)>1.e-5:
        continue
    dx = math.sqrt(d*d-dy*dy)
    pairs.append((row,dx,dy,d))

configs = [(22,"y",0.,22.), (24,"y",0.,24.)]
for _,dx,dy,d in pairs:
    if min(abs(d-q[0]) for q in configs)>1.e-6:
        configs.append((d,"xy",dx,dy))
cases = []
for case in g.CASES:
    records, _ = g.read_case(case,configs)
    cases.extend(records)
summary = []
for d,axis,dx,dy in configs:
    group = [r for r in cases if r["d_um"]==d]
    main = next(r for r in group if r["case"]==g.CASES[-1])
    k, s = main["kappa_um_inv"], main["amplitude_overlap"]
    summary.append(dict(center_spacing_um=d,dx_um=dx,dy_um=dy,
        minimum_square_edge_gap_um=math.hypot(max(0,dx-7),max(0,dy-7)),
        scalar_kappa_um_inv=k,scalar_mode_amplitude_overlap=s,
        scalar_mode_intensity_overlap=s*s,scalar_lc_mm=math.pi/(2*k*1000),
        scalar_delta_neff=k*1.31/math.pi,scalar_Ptransfer_1mm=math.sin(1000*k)**2,
        kappa_grid_window_min=min(r["kappa_um_inv"] for r in group),
        kappa_grid_window_max=max(r["kappa_um_inv"] for r in group),
        overlap_grid_window_min=min(r["amplitude_overlap"] for r in group),
        overlap_grid_window_max=max(r["amplitude_overlap"] for r in group),
        scalar_evidence="B",source="archived axial FemSIM fundamental; 2-D Green integral at actual displacement",
        geometry_input_sha256=g.sha(board) if dx else "",route_pairs="|".join(
            f"{row['route_a']}-{row['route_b']}" for row,_,_,sep in pairs if abs(d-sep)<1.e-6)))
assert len(configs)==5 and len(pairs)==6 and len(cases)==20
g.write_csv("scalar_additional.csv",summary)
g.write_csv("scalar_additional_cases.csv",cases)

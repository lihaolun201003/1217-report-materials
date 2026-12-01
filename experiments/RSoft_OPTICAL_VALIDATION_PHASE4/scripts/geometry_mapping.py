"""Reconstruct event coordinates and measure qualified straight-neighbour lengths."""
from collections import defaultdict
import hashlib
import json
import math
import subprocess

import numpy as np
from shapely import LineString, STRtree, box

from runtime import ROOT, P3
from analytic_geometry import bounds, intersections, length
from reduce_crossings import table
from summarize import csv_table
from run_rsoft import write_json


def scheme_input(row):
    folder = ROOT.parents[1] / "work" / ("1130-report-materials" if row["repository"] == "1130"
                                          else "1217-real-engineering-512")
    local = folder/row["routes_source"]
    raw = local.read_bytes() if local.is_file() else b""
    if hashlib.sha256(raw).hexdigest() != row["routes_sha256"]:
        raw = subprocess.check_output(["git","-C",str(folder),"show",f"{row['commit']}:{row['routes_source']}"])
    if hashlib.sha256(raw).hexdigest() != row["routes_sha256"]:
        raise ValueError(f"Frozen route hash differs for {row['scheme']}")
    return json.loads(raw)["routes"]


def route_parts(routes):
    metrics, levels = {}, defaultdict(list)
    for route in routes:
        rid = int(route["route_id"])
        s, planar, changes = 0., defaultdict(float), []
        for part in route["parts"]:
            if part["kind"] == "transition":
                changes.append((abs(round((part["z1"]-part["z0"])*1000)), part["radius_mm"]))
                s += float(part["length_mm"])
                continue
            if part["kind"] != "flat":
                raise ValueError(f"Unexpected part {part['kind']}")
            for primitive in part["primitives"]:
                ell = length([primitive])
                if ell <= 1e-8:
                    continue
                levels[round(part["z_mm"],8)].append((rid,s,ell,primitive))
                if primitive["kind"] == "arc":
                    planar[primitive["radius"]] += ell
                s += ell
        metrics[rid] = dict(length_mm=s, planar=dict(planar), elevation=changes)
    return metrics, levels


def foot(item, xy):
    _, start, ell, shape = item
    if shape["kind"] == "line":
        direction = (np.asarray(shape["p1"])-shape["p0"])/ell
        return start + float(np.dot(xy-shape["p0"],direction)), direction, 0.
    delta = xy-shape["center"]
    phi = math.atan2(delta[1],delta[0])
    sense = math.copysign(1,shape["sweep"])
    distance = sense * (phi-shape["start_angle"]) % (2*math.pi)
    if distance > 2*math.pi-1e-8:
        distance = 0.
    return start + distance*shape["radius"], sense*np.array([-math.sin(phi),math.cos(phi)]), sense/shape["radius"]


def analytic_events(levels):
    found = {}
    for z, segments in levels.items():
        boxes = [box(*bounds(segment[3], width=2e-7)) for segment in segments]
        index = STRtree(boxes)
        for i,j in index.query(boxes).T:
            if j <= i:
                continue
            a,b = sorted((segments[i],segments[j]), key=lambda item:item[0])
            if a[0] == b[0]:
                continue
            points, overlap = intersections(a[3],b[3])
            if overlap:
                continue
            for point in points:
                s_a,t_a,k_a = foot(a,point)
                s_b,t_b,k_b = foot(b,point)
                dot = float(t_a@t_b)
                angle = math.degrees(math.acos(min(1.,abs(dot))))
                if angle <= 1e-5:
                    continue
                key = (a[0],b[0],z,round(float(point[0]),6),round(float(point[1]),6))
                found[key] = dict(route_a=a[0],route_b=b[0],z_mm=z,x_mm=float(point[0]),y_mm=float(point[1]),
                                  angle_deg=angle,s_a_mm=s_a,s_b_mm=s_b,
                                  kappa_a_mm_inv=k_a,kappa_b_mm_inv=k_b,branch="P4" if dot<0 else "P3",
                                  structure=("_".join(sorted([a[3]["kind"],b[3]["kind"]],reverse=True))))
    return [dict(event_id=i,**row) for i,row in enumerate(found.values(),1)]


def frozen_g4_events():
    return [dict(event_id=int(r["event_id"]), route_a=int(r["route_a"]),route_b=int(r["route_b"]),
                 **{key:float(r[key]) for key in ("z_mm","x_mm","y_mm","angle_deg","s_a_mm","s_b_mm",
                                                   "nearest_transition_a_mm","nearest_transition_b_mm") if r[key]},
                 kappa_a_mm_inv=float(r["curvature_a_mm_inv"]),kappa_b_mm_inv=float(r["curvature_b_mm_inv"]),
                 branch="P4" if r["bpm_secondary_reversed"]=="True" else "P3", structure=r["structure"])
            for r in table(P3/"06_real_geometry_crossing/local_frames.csv")]


def neighbour_lengths(levels):
    """Exact projected overlap of parallel straight segments across adjacent layers."""
    lines = {z: [(r,s,n,p) for r,s,n,p in group if p["kind"]=="line"] for z,group in levels.items()}
    result = []
    for za, earlier in sorted(lines.items()):
        zb = round(za+.05,8)
        later = lines.get(zb)
        if not later or not earlier:
            continue
        ga = [LineString([p["p0"],p["p1"]]) for _,_,_,p in earlier]
        gb = [LineString([p["p0"],p["p1"]]) for _,_,_,p in later]
        for i,j in STRtree(gb).query(ga,predicate="dwithin",distance=.04).T:
            a,b = earlier[i],later[j]
            if a[0]==b[0]:
                continue
            p,q = np.asarray(a[3]["p0"]),np.asarray(b[3]["p0"])
            u = (np.asarray(a[3]["p1"])-p)/a[2]
            v = (np.asarray(b[3]["p1"])-q)/b[2]
            if abs(float(np.linalg.det([u,v]))) > 1e-6 or u@v < 0:
                continue
            start = float((q-p)@u)
            lo,hi = max(0.,start),min(a[2],start+b[2])
            if hi-lo <= .001:
                continue
            separation = 1000*math.hypot(.05,float(np.linalg.det([u,q-p])))
            result.append(dict(route_a=a[0],route_b=b[0],z_a=za,z_b=zb,
                               separation_um=separation,overlap_mm=hi-lo,
                               s_a_mm=a[1]+(hi+lo)/2,s_b_mm=b[1]+(hi+lo)/2-start))
    return result


def main():
    directory = ROOT/"04_geometry_mapping"
    for scheme in table(P3/"09_scheme_comparison/frozen_geometry_evidence.csv"):
        name = scheme["scheme"]
        routes,levels = route_parts(scheme_input(scheme))
        events = frozen_g4_events() if name=="G4" else analytic_events(levels)
        nominal = int(scheme["crossings"])
        info = dict(source=scheme, route_count=len(routes), route_length_mm=sum(r["length_mm"] for r in routes.values()),
                    height_count=len(levels), event_count=len(events), expected_event_count=nominal,
                    count_matches=len(events)==nominal, minimum_angle_deg=min((r["angle_deg"] for r in events),default=None))
        csv_table(directory/f"{name}_events.csv",events)
        write_json(directory/f"{name}_geometry.json",dict(routes=routes, audit=info))
        if name=="G4":
            csv_table(directory/"G4_parallel_neighbours.csv",neighbour_lengths(levels))
        print(name, info["event_count"], nominal, flush=True)


if __name__=="__main__":
    main()

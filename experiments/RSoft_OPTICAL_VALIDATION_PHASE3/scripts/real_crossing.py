"""Construct local circular-arc crossings from frozen G4 tangents and curvatures."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import re

from crossing import bpm_cross
from phase3_runs import seat
from reduce_crossings import table
import run_rsoft as rs
from convergence_runs import ROOT, basis
from summarize import csv_table


GEOMETRY = ROOT / "00_baseline_audit" / "reference_geometry"
ROUTES_HASH = "35d7ebed00339bee21fe0ca47075c9b34008120522a47933a099efacf0b90753"


def route_segments(source):
    if rs.digest(source) != ROUTES_HASH:
        raise ValueError("G4 frozen routes failed the SHA-256 check")
    pieces = defaultdict(list)
    for route in json.loads(source.read_text(encoding="utf-8-sig"))["routes"]:
        s = 0.
        for part in route["parts"]:
            if part["kind"] == "transition":
                s += part["length_mm"]
                continue
            for piece in part["primitives"]:
                length = (math.dist(piece["p0"], piece["p1"]) if piece["kind"] == "line" else
                          piece["radius"] * abs(piece["sweep"]))
                if length > 1e-12:
                    pieces[route["route_id"]].append((s, s + length, piece))
                s += length
    return pieces


def tangent(segments, path_position, kind):
    s, end, piece = min((p for p in segments if p[2]["kind"] == kind),
                        key=lambda x: max(x[0] - path_position, path_position - x[1], 0))
    if not s - 1e-8 <= path_position <= end + 1e-8:
        raise ValueError("Frozen crossing foot does not agree with route segment")
    if kind == "line":
        ux, uy = ((b-a)/(end-s) for a,b in zip(piece["p0"], piece["p1"]))
        k = 0.
    else:
        sign = math.copysign(1, piece["sweep"])
        angle = piece["start_angle"] + sign * (path_position-s) / piece["radius"]
        ux, uy = -sign * math.sin(angle), sign * math.cos(angle)
        k = sign / piece["radius"] / 1000
    return ux, uy, k, 1000 * min(path_position-s, end-path_position)


def select(source):
    pieces = route_segments(source)
    rows = []
    for event in table(GEOMETRY / "crossings_geometry.csv"):
        primary, secondary = [tangent(pieces[int(event[f"route_{c}"])], float(event[f"s_{c}_mm"]),
                                      event[f"primitive_{c}"]) for c in "ab"]
        ax, ay, ka, la = primary
        bx, by, kb, lb = secondary
        dot, cross = ax*bx+ay*by, ax*by-ay*bx
        reverse = dot < 0
        theta = math.atan2(-cross if reverse else cross, abs(dot))
        if abs(abs(math.degrees(theta))-float(event["angle_deg"])) > 4e-5:
            raise ValueError("Nominal and analytic angles disagree")
        shape = "_".join(sorted([event["primitive_a"], event["primitive_b"]], reverse=True))
        rows.append(dict(event, structure=shape, tangent_a_x=ax, tangent_a_y=ay, tangent_b_x=bx,
                         tangent_b_y=by, bpm_secondary_reversed=reverse,
                         theta_b_deg=math.degrees(theta), kappa_a_um_inv=ka,
                         kappa_b_um_inv=-kb if reverse else kb,
                         available_a_um=la, available_b_um=lb))
    csv_table(ROOT / "06_real_geometry_crossing" / "local_frames.csv", rows)
    return rows


def arc_endpoints(center_angle, curvature, half):
    points = []
    for z in (-half, half):
        if curvature:
            angle = math.asin(math.sin(center_angle) + curvature * z)
            x = (math.cos(center_angle) - math.cos(angle)) / curvature
        else:
            angle, x = center_angle, z * math.tan(center_angle)
        points.append((x, half+z, math.degrees(angle)))
    return points


def design(row, g, step, pad, pair, curved=True, width_normal=True):
    theta_b = math.radians(row["theta_b_deg"])
    a = abs(math.degrees(theta_b))
    half = 26 / math.tan(abs(theta_b))
    k_a = row["kappa_a_um_inv"] if curved else 0
    k_b = row["kappa_b_um_inv"] if curved else 0
    text = bpm_cross(a, g, step, pad, pair, 0, True).decode("ascii")
    for i, (theta, k, available) in enumerate(((0., k_a, row["available_a_um"]),
                                                 (theta_b, k_b, row["available_b_um"])), 1):
        (x0,z0,t0),(x1,z1,t1) = arc_endpoints(theta, k, half)
        arc_length = abs(math.radians(t1-t0)/k) if k else math.hypot(x1-x0,z1-z0)
        if max(abs(x0), abs(x1)) > 27 or (curved and available < .55 * arc_length):
            raise ValueError("Candidate window reaches beyond the tested local primitive")
        projected = rs.CORE / math.cos(theta)
        if k:
            extra = rs.arc(1/abs(k), t0, t1)
        elif theta and width_normal:
            extra = f"\tbegin.width = {projected:.12f}\n\tend.width = {projected:.12f}\n"
        else:
            extra = ""
        if i == 2 and not pair:
            extra += "\tprofile_type = PROF_INACTIVE\n"
        block = rs.segment(i,x0,z0,x1,z1,extra)
        text,count = re.subn(rf"(?ms)^segment {i}\n.*?^end segment",lambda _:block,text)
        if count != 1:
            raise ValueError("Could not replace native segment")
    text = re.sub(r"(?ms)^monitor \d+\n(?:(?!^end monitor).)*?monitor_type = MONITOR_FILE_PHASE\n(?:(?!^end monitor).)*?^end monitor\n","",text)
    for i, match in reversed(list(enumerate(re.finditer(r"(?m)^monitor \d+", text), 1))):
        text = text[:match.start()] + f"monitor {i}" + text[match.end():]
    return text.encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("routes", type=Path)
    parser.add_argument("--angles", type=float, nargs="+", default=(20,30,45))
    parser.add_argument("--events", type=int, nargs="+")
    parser.add_argument("--grid", type=float, nargs="+", default=(.175,))
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    rows = select(args.routes)
    if args.audit_only:
        return
    install = rs.install_path(None)
    inputs = basis()
    choices = []
    if args.events:
        by_event = {int(row["event_id"]): row for row in rows if row["structure"] != "line_line"}
        choices = [by_event[event] for event in args.events]
    else:
        for shape in ("line_arc","arc_arc"):
            for target in args.angles:
                near = [r for r in rows if r["structure"] == shape and abs(float(r["angle_deg"])-target) < 3
                        and min(r["available_a_um"], r["available_b_um"]) > 100]
                if near:
                    chosen = min(near, key=lambda r: abs(float(r["angle_deg"])-target))
                    if chosen not in choices:
                        choices.append(chosen)
    inventory = ROOT / "06_real_geometry_crossing" / "representatives.csv"
    previous = table(inventory) if inventory.exists() else []
    selected = {int(r["event_id"]): r for r in previous + choices}
    csv_table(inventory, [selected[event] for event in sorted(selected)])
    all_ok = True
    for row in choices:
        a = abs(row["theta_b_deg"])
        for g in args.grid:
            for curved in (True, False):
                for pair in (False,True):
                    tag = f"a{a:.9g}_g{g:g}_z0.35_p25_pa2_e{row['event_id']}"
                    name = tag + ("_pair" if pair else "_control")
                    model = design(row,g,.35,25,pair,curved)
                    group = "06_real_geometry_crossing" if curved else "04_cross_solver_validation"
                    with seat("bpm", 3):
                        done = rs.run(install,group,name,"bsimw32",model,("out.mon","out.fld"),1,
                                      {"monitor_step_size":4, "num_threads":2},timeout=900,inputs=inputs)
                    all_ok &= bool(done)
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()




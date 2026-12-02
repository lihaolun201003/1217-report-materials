"""Build Task K planar BeamPROP decks from the frozen native route primitives."""
import csv
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
PHASE = ROOT.parent
J = PHASE / "J_real_geometry_crossing"
sys.path.insert(0, str(J))
from native_j import EXE, case_input, digest, read, arc, bpm_design, segment, symbols
from geometry_j import read_sources

# scheme, main route, crossings in increasing native station order, branch policy.
FAMILIES = {
    "pair417": ("G4", 417, (341, 342), "local"),
    "pair623": ("G4", 623, (653, 656), "local"),
    "pair974": ("G4", 974, (405, 404), "local"),
    "pair743": ("G4", 743, (568, 579), "local"),
    "pairV148": ("variable_radius", 148, (8, 10), "local"),
    "triple623": ("G4", 623, (652, 653, 656), "local"),
    "cluster417": ("G4", 417, (341, 342), "cluster"),
    "splitA417": ("G4", 417, (341,), "split_A"),
    "splitB417": ("G4", 417, (342,), "split_B"),
    "cross_arc535": ("G4", 535, (679,), "follow_arc"),
}
# dx/dy, dz, transverse padding, main lead in excess of branch isolation, and stub clearance, in µm.
CONFIGS = {
    "pilot": (.25, .50, 23., 35., 24.),
    "base": (.175, .35, 25., 45., 27.),
    "fine": (.125, .35, 25., 45., 27.),
    "ports": (.175, .35, 25., 100., 33.),
    "lead_only": (.175, .35, 25., 100., 27.),
    "thread_probe": (.25, .50, 23., 35., 24.),
    "window": (.175, .35, 31., 45., 27.),
    "step": (.175, .175, 25., 45., 27.),
}
FULL = ("R0", "A", "B", "AB")
TRIPLE = ("R0", "A", "B", "C", "AB", "ABC")
BATCHES = {
    "pilot": [("pair417", "pilot", 1, 0, FULL)],
    "pairs": [(name, variant, 1, 0, FULL) for name, variant in (
        ("pair417", "base"), ("pair417", "ports"), ("pair417", "fine"),
        ("pair623", "base"), ("pair974", "base"), ("pairV148", "base"))],
    "validation": [("pair417", variant, 1, 0, FULL) for variant in ("window", "step")],
    "mode_order": [("pair417", "base", direction, mode, FULL)
                   for direction, mode in ((-1, 0), (1, 1), (1, 2))],
    "multiple": [("triple623", "pilot", 1, 0, TRIPLE),
                 ("cluster417", "pilot", 1, 0, FULL)],
    "triple_refine": [("triple623", "base", 1, 0, TRIPLE)],
    "resource_probe": [("pair417", "thread_probe", 1, 0, ("R0",))],
    "distance": [("pair743", "base", 1, 0, FULL)],
    "additional": [("cluster417", "base", 1, 0, FULL),
                   ("cross_arc535", "base", 1, 0, ("R0", "A")),
                   ("pair417", "lead_only", 1, 0, FULL),
                   ("pair743", "pilot", 1, 0, FULL)],
    "split": [("splitA417", "base", 1, 0, ("R0", "A"))] +
             [("splitB417", "base", 1, mode, ("R0", "A")) for mode in range(3)],
}


def inventory():
    with (J / "geometry_inventory.csv").open(encoding="utf-8-sig", newline="") as stream:
        return {(r["scheme"], int(r["event_id"])): r for r in csv.DictReader(stream)}


def arm(event, route):
    return next(k for k in "ab" if int(event[f"{k}_route_id"]) == route)


def pose(route, station, origin, forward, side, direction=1):
    piece = route.pieces[max(i for i, p in enumerate(route.pieces) if p.start <= station + 1e-11)]
    u = min(piece.length, max(0., station - piece.start))
    dr = np.array(piece.position(u)) - origin
    t = np.array(piece.tangent(u)) * direction
    return [float(1000 * (dr @ side)), float(1000 * (dr @ forward)),
            float(math.degrees(math.atan2(t @ side, t @ forward)))]


def clipped(route, s0, s1, origin, forward, side):
    direction = 1 if s1 > s0 else -1
    lo, hi = sorted((s0, s1))
    if lo < 0 or hi > route.length:
        raise ValueError("slice leaves route")
    pieces = [(p, max(p.start, lo), min(p.end, hi)) for p in route.pieces
              if min(p.end, hi) - max(p.start, lo) > 1e-9]
    result = []
    for p, first, last in pieces[::direction]:
        if p.kind == "transition":
            raise ValueError("nonplanar primitive in slice")
        a, b = (first, last) if direction == 1 else (last, first)
        ends = [pose(route, s, origin, forward, side, direction) for s in (a, b)]
        # Use archived primitive endpoints and signed tangent geometry in the solver frame.
        if ends[1][1] <= ends[0][1] or max(abs(e[2]) for e in ends) > 25.:
            raise ValueError("primitive tilt outside 25-degree scalar screening")
        result.append(dict(segment=p.token, kind=p.kind, radius_um=p.radius * 1000 if p.radius else None,
                           stations_mm=[a, b], endpoints=ends))
    return result


def branch_endpoint(main, station, branch, branch_station, sense, event_angle, clearance):
    # Measure distance to the corresponding native main route, not the projected axial displacement.
    step = clearance / (1000 * math.sin(math.radians(event_angle)))
    for factor in (1.05, 1.2, 1.4, 1.7, 2.0):
        s = branch_station + sense * step * factor
        if not 0 < s < branch.length:
            break
        if main.distance(branch.position(s)) * 1000 >= clearance:
            return s
    raise ValueError(f"cannot place isolated branch endpoint for main station {station}")


def family(name, variant, direction, mode, routes, events, provenance):
    scheme, main_id, ids, policy = FAMILIES[name]
    grid, step, pad, lead, clearance = CONFIGS[variant]
    route_set = routes[scheme]
    main = route_set[main_id]
    rows = [events[scheme, event_id] for event_id in ids[::direction]]
    primary, secondaries = [], []
    for row in rows:
        a = arm(row, main_id)
        b = "b" if a == "a" else "a"
        primary.append(float(row[f"{a}_station_mm"]))
        secondaries.append((int(row[f"{b}_route_id"]), float(row[f"{b}_station_mm"]), float(row["angle_deg"])))
    if len({rid for rid, _, _ in secondaries}) != len(secondaries):
        raise ValueError("same-branch paths require an independently checked isolation protocol")
    if any(not 0 < angle <= 25. for _, _, angle in secondaries):
        raise ValueError("event crossing angle exceeds 25-degree scalar screening")
    start = primary[0] - direction * (lead + clearance / math.tan(math.radians(secondaries[0][2]))) / 1000
    end = primary[-1] + direction * (lead + clearance / math.tan(math.radians(secondaries[-1][2]))) / 1000
    split_station = None
    arc_start = None
    if policy.startswith("split"):
        shared = [events[scheme, i] for i in (341, 342)]
        anchors = [float(e[f"{arm(e, main_id)}_station_mm"]) for e in shared]
        split_station = sum(anchors) / 2
        if policy == "split_A":
            end = split_station
        else:
            start = split_station
    if policy == "follow_arc":
        arc_start = next(p.start for p in main.pieces if p.kind == "arc" and p.start > primary[-1])
        end = arc_start + .15
    if policy == "cluster":
        stations = []
        for rid, _, _ in secondaries:
            side_arm = arm(events[scheme, 347], rid)
            stations.append(float(events[scheme, 347][f"{side_arm}_station_mm"]))
        # Branch 347 is far transverse to the main arm. Its z must fit the common window.
        end += direction * .58
    origin = np.array(main.position(start))
    p = main.pieces[max(i for i, p in enumerate(main.pieces) if p.start <= start)]
    forward = np.array(p.tangent(start - p.start)) * direction
    side = np.array([-forward[1], forward[0], 0.])
    if abs(forward[2]) > 1e-10:
        raise ValueError("launch is outside the planar tangent plane")
    main_pieces = clipped(main, start, end, origin, forward, side)
    z_end = main_pieces[-1]["endpoints"][1][1]
    arc_start_z = pose(main, arc_start, origin, forward, side, direction)[1] if arc_start is not None else None
    branches = []
    for index, ((rid, station, angle), crossing) in enumerate(zip(secondaries, primary)):
        rr = route_set[rid]
        pp = rr.pieces[max(i for i, p in enumerate(rr.pieces) if p.start <= station)]
        orientation = 1 if np.array(pp.tangent(station - pp.start)) @ forward > 0 else -1
        b0, b1 = [branch_endpoint(main, crossing, rr, station, orientation * s, angle, clearance)
                  for s in (-1, 1)]
        if policy == "cluster":
            target = stations[index]
            b0, b1 = sorted((b0, b1, target - .16, target + .16))[::3][::orientation]
        pieces = clipped(rr, b0, b1, origin, forward, side)
        if (pieces[0]["endpoints"][0][1] < 0 or pieces[-1]["endpoints"][1][1] > z_end):
            raise ValueError("branch endpoint extends outside common z window")
        branches.append(dict(route=rid, orientation=orientation, station_mm=station, angle_deg=angle,
                             clearance_um=[float(main.distance(rr.position(t)) * 1000) for t in (b0, b1)],
                             pieces=pieces))
    included = {main_id: (start, end), **{b["route"]: (b["pieces"][0]["stations_mm"][0],
                                                      b["pieces"][-1]["stations_mm"][1]) for b in branches}}
    local_events = []
    for (board, event_id), row in events.items():
        if board != scheme:
            continue
        route_ids = [int(row[f"{k}_route_id"]) for k in "ab"]
        if all(r in included and min(included[r]) - 1e-9 <= float(row[f"{k}_station_mm"])
               <= max(included[r]) + 1e-9 for k, r in zip("ab", route_ids)):
            local_events.append(dict(event_id=event_id, routes=route_ids))
    expected = set(ids) | ({347} if policy == "cluster" else set())
    if {e["event_id"] for e in local_events} != expected:
        raise ValueError(f"local event mismatch {local_events}; expected {expected}")

    all_pieces = main_pieces + [piece for b in branches for piece in b["pieces"]]
    x = [v[0] for p in all_pieces for v in p["endpoints"]]
    window = [min(x) - pad - 2., max(x) + pad + 2.]
    cells = math.ceil((window[1] - window[0]) / grid) * math.ceil(2 * pad / grid)
    if cells > 1_100_000 or math.ceil(z_end / step) * cells > 2.5e9:
        raise ValueError(f"grid exceeds K scalar pilot envelope ({cells} cells/slice; z={z_end:.3f} um)")
    return dict(board=scheme, scheme=scheme, native_source=provenance[scheme], main_route=main_id,
                event_ids=list(ids[::direction]), actual_local_crossings=local_events, policy=policy,
                main_stations_mm=primary, split_station_mm=split_station, following_arc_start_mm=arc_start,
                following_arc_start_z_um=arc_start_z, inter_event_arclength_um=[abs(a-b)*1000 for a,b in itertools.pairwise(primary)],
                event_z_um=[pose(main, s, origin, forward, side, direction)[1] for s in primary],
                main_pieces=main_pieces, branches=branches, origin_mm=origin.tolist(),
                forward=forward.tolist(), transverse=side.tolist(), traversal=direction,
                launch_mode=mode, launch_frame="main input tangent", variant=variant,
                window_x_um=window, window_y_um=[-pad,pad], window_z_um=[0,z_end],
                solver="3D scalar BeamPROP", pade_order=2, grid_um=grid, step_um=step, boundary="BC_STBC",
                pml_um=None, wavelength_um=1.31, n_core=1.5065, n_clad=1.5, core_um=[7,7],
                attenuation_modeled=0, nominal_alpha_db_cm=.05,
                monitor_step_request_um=2, window_cells_per_slice=cells)


def make_deck(meta, kind):
    z_end = meta["window_z_um"][1]
    pad = meta["window_y_um"][1]
    settings = bpm_design(meta["grid_um"], meta["step_um"], pad, length=z_end,
                          project=True).split(b"segment 1\n", 1)[0]
    settings = symbols(settings, dict(boundary_min=meta["window_x_um"][0],
                                       boundary_max=meta["window_x_um"][1],
                                       pade_order=2, pade_order_denominator=2,
                                       pade_form="PADE_DIRECT")).decode("ascii")
    if meta["launch_mode"]:
        settings=(f"launch_type = LAUNCH_FILE\nlaunch_file = basis{meta['launch_mode']}.dat\n"+settings)
    blocks = []

    def add_pieces(pieces, active):
        numbers = []
        for piece in pieces:
            number = len(blocks) + 1
            (x0,z0,a0), (x1,z1,a1) = piece["endpoints"]
            extra = arc(piece["radius_um"], a0, a1) if piece["radius_um"] else ""
            # Keep the 7 µm normal width in each transverse coordinate slice to first order.
            for label, angle in (("begin",a0),("end",a1)):
                extra += f"\t{label}.width = {7/math.cos(math.radians(angle)):.12f}\n"
            if not active:
                extra += "\tprofile_type = PROF_INACTIVE\n"
            blocks.append(segment(number, x0,z0,x1,z1,extra))
            numbers.append(str(number))
        return numbers

    main = add_pieces(meta["main_pieces"], True)
    for char, b in zip("ABC", meta["branches"]):
        add_pieces(b["pieces"], char in kind)
    blocks += ["pathway 1\n\t" + "\n\t".join(main) + "\nend pathway",
               "launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_FILE\n"
               f"\tlaunch_file = basis{meta['launch_mode']}.dat\nend launch_field"]
    for m in range(3):
        blocks.append(f"monitor {m+1}\n\tpathway = 1\n\tmonitor_type = MONITOR_FILE_POWER\n"
                      f"\tmonitor_file = basis{m}.dat\n\tmonitor_tilt = 1\nend monitor")
    blocks.append("monitor 4\n\tpathway = 0\n\tmonitor_type = MONITOR_TOTAL_POWER\nend monitor")
    return (settings + "\n\n".join(blocks) + "\n").encode("ascii")


def jobs(batch):
    routes, provenance = read_sources()
    events = inventory()
    for name, variant, direction, mode, kinds in BATCHES[batch]:
        group = f"{name}_{variant}_{'fwd' if direction == 1 else 'rev'}_m{mode}"
        try:
            meta = family(name,variant,direction,mode,routes,events,provenance)
        except (ValueError, IndexError) as exc:
            yield group, None, dict(family=name,variant=variant,expected_jobs=list(kinds),reason=str(exc))
        else:
            for kind in kinds:
                yield f"{group}_{kind}", make_deck(meta,kind), dict(meta,family=name,group=group,case=kind)


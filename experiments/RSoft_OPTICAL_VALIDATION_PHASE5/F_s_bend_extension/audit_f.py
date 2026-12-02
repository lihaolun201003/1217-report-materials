"""Rebuild Phase 5 F geometry coverage and independently held-out height checks."""
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import queue_f as queue

ROOT = Path(__file__).resolve().parent
PHASE = ROOT.parent
REPO = PHASE.parents[1]
AUDIT = PHASE / "00_audit"
FINAL = REPO / "experiments/RSoft_FINAL/optical_database/s_bend_loss_final.csv"
SOURCE = queue.e.SOURCE
P0, PW, PH0, P1, P2, PH1, PH2 = range(1, 8)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def save_table(name, rows):
    if not rows:
        return
    tmp = ROOT / (name + ".tmp")
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(ROOT / name)


def coverage(final):
    required = AUDIT / "REAL_GEOMETRY_REQUIREMENTS.csv"
    evidence = queue.e.read(AUDIT / "geometry_evidence.json")["schemes"]
    priority = queue.e.read(AUDIT / "EXPERIMENT_PRIORITY.json")
    counts = Counter()
    route_count = Counter()
    arc_radii = defaultdict(set)
    maxima = defaultdict(float)
    examples = {}
    midpoint = {}
    curvature_expected = {}
    for row in table(required):
        scheme, kind = row["scheme"], row["record_type"]
        if kind == "route":
            route_count[scheme] += 1
        if kind == "arc":
            arc_radii[scheme].add(float(row["radius_mm"]))
        if kind == "transition_midpoint_joint":
            midpoint[scheme, row["route_a"], row["segment_a"]] = (
                float(row["kappa_a_mm_inv"]), float(row["kappa_b_mm_inv"]))
        if kind != "transition":
            continue
        h = float(row["height_um"])
        key = scheme, float(row["radius_mm"]), round(abs(h), 7)
        curvature_expected[scheme, row["route_a"], row["segment_a"]] = math.copysign(1/key[1], h)
        counts[key + ("up" if h > 0 else "down" if h < 0 else "zero",)] += 1
        examples.setdefault(key, (row["route_a"], row["segment_a"]))
        m = json.loads(row["members"])
        r = key[1]
        theta = float(m["theta_rad"])
        errors = (abs(1000 * (m["z1"] - m["z0"]) - h),
                  abs(1000 * (2 * r * (1 - math.cos(theta))) - abs(h)),
                  abs(m["length_mm"] - 2 * r * theta),
                  abs(math.dist(m["start"], m["end"]) - 2 * r * math.sin(theta)))
        if m["kind"] != "transition" or m["radius_mm"] != r or max(errors) > 1e-6:
            raise ValueError(f"Inconsistent dual-arc geometry: {row}")
        maxima[scheme] = max(maxima[scheme], max(errors))
    rows = []
    for scheme, info in evidence.items():
        if info["status"] == "identical_source_alias":
            continue
        keys = sorted(key for key in examples if key[0] == scheme)
        if not keys:
            rows.append(dict(scheme=scheme, routes=route_count.get(scheme), status=(
                "not_applicable_no_transition" if route_count[scheme] else "uncovered_geometry"),
                source=info.get("source"), source_status=info.get("status"), source_sha256=info.get("sha256")))
            continue
        if route_count[scheme] != info["records"]["route"]:
            raise ValueError(scheme)
        for _, radius, height in keys:
            record = final.get((radius, height))
            up, down, zero = (counts[scheme, radius, height, d] for d in ("up", "down", "zero"))
            route, segment = examples[scheme, radius, height]
            rows.append(dict(scheme=scheme, routes=route_count[scheme], radius_mm=radius, height_um=height,
                             up=up, down=down, zero=zero, example_route=route, example_segment=segment,
                             status="covered_A_scalar_conditional" if record else "uncovered",
                             actual_planar_radii_mm=" ".join(map(str, sorted(arc_radii[scheme]))),
                             geometry_max_record_check_error=maxima[scheme], source=info["source"],
                             source_status=info["status"], source_sha256=info.get("sha256"),
                             source_frozen_hash_match=info.get("frozen_hash_match")))
    for scheme, info in evidence.items():
        if info["status"] != "identical_source_alias":
            continue
        alias = info["alias_of"]
        if info["sha256"] != evidence[alias]["sha256"]:
            raise ValueError(f"Geometry alias checksum mismatch: {scheme}")
        rows.extend([dict(row, scheme=scheme, status="covered_A_alias_of_"+alias,
                          source=info["source"], source_status=info["status"], alias_of=alias)
                     for row in rows if row["scheme"] == alias])
    for scheme in route_count.keys() - evidence.keys():
        raise ValueError(f"Missing geometry manifest for {scheme}")
    if set(midpoint) != set(curvature_expected) or any(
            abs(midpoint[key][0] - a) > 1e-10 or abs(midpoint[key][1] + a) > 1e-10
            for key, a in curvature_expected.items()):
        raise ValueError("Wrong signed midpoint sequence")
    for scheme in route_count.keys():
        transitions = sum(n for key, n in counts.items() if key[0] == scheme)
        joints = [pair for key, pair in midpoint.items() if key[0] == scheme]
        if (transitions != evidence[scheme]["records"].get("transition", 0) or len(joints) != transitions
                or any(not a or abs(a + b) > 1e-10 for a, b in joints)):
            raise ValueError(f"Wrong count or curvature sequence: {scheme}")
    return rows, dict(
        source_sha256={x.name: queue.e.sha(x) for x in (
            required, AUDIT / "geometry_evidence.json", AUDIT / "EXPERIMENT_PRIORITY.json", FINAL)},
        schemes=dict(route_count), transition_total=sum(counts.values()), midpoint_total=len(midpoint),
        priority_stage=priority["stage"],
        statuses=dict(Counter(row["status"] for row in rows)))


def interp(final, h, omit=False):
    heights = sorted(height for radius, height in final if radius == 15 and (not omit or height != h))
    lo = max(x for x in heights if x < h)
    hi = min(x for x in heights if x > h)
    a, b = final[15, lo], final[15, hi]
    weight = (h - lo) / (hi - lo)
    return (lo, hi, *(float(a[k]) * (1 - weight) + float(b[k]) * weight
                      for k in ("lfund_db", "lguided_db")))


def z_to_s(z, h):
    theta = math.acos(1 - abs(h) / (2 * queue.e.RADIUS))
    radius = queue.e.RADIUS
    span = radius * math.sin(theta)
    return np.select(
        [z <= 100, z <= 100 + span, z <= 100 + 2 * span],
        [z, 100 + radius*np.arcsin(np.clip((z-100)/radius, -1, 1)),
         100 + radius*(2*theta-np.arcsin(np.clip((100+2*span-z)/radius, -1, 1)))],
        default=z+2*(radius*theta-span))


def archive_case(h, kind):
    basename = f"h{h}_{kind}_a0_g0.5_z2_p20_projection_m10"
    marker, = (SOURCE / basename).glob("*/success.json")
    j = queue.e.read(marker)
    path = marker.parent / j["attempt"]
    meta = queue.e.read(path / "execution.json")["parameters"]
    expected = {"design.ind": meta["input_sha256"], **meta["auxiliary_sha256"], **j["output_sha256"]}
    if not all(queue.e.sha(path / name) == sha for name, sha in expected.items()):
        raise ValueError(f"Original digest mismatch: {path}")
    return path, meta["solver_sha256"]


def power_row(label, source, path, solver_hash, h, bend, grade):
    design = (path / "design.ind").read_text(encoding="ascii")
    for key, val in {"free_space_wavelength": 1.31, "background_index": 1.5, "delta": .0065,
                     "width": 7, "height": 7, "alpha": 0, "background_alpha": 0, "vector": 0}.items():
        if float(queue.settings(design, key)) != val:
            raise ValueError(f"{path}: {key}")
    theta = math.acos(1 - abs(h) / (2*queue.e.RADIUS))
    length = 200 + 2*queue.e.RADIUS*theta
    endpoint = 200 + 2*queue.e.RADIUS*math.sin(theta) if bend else length
    if abs(float(queue.last(design, "end.z")) - endpoint) > 1e-6:
        raise ValueError(f"Wrong geometry endpoint: {path}")
    if bend and abs(float(queue.last(design, "end.x")) - h) > 1e-6:
        raise ValueError(f"Wrong displacement: {path}")
    if bend and [float(x) for x in queue.assignments(design, "arc_radius")] != [15000, 15000]:
        raise ValueError(f"Wrong arc radii: {path}")
    stride = 10 if source == "native_original" else 2
    if stride == 10:
        raw = np.loadtxt(path / "out.mon", skiprows=5, ndmin=2)
        data = queue.e.monitor(path / "out.mon", raw[-1, 0])
        if abs(raw[-1, 0] - endpoint) > stride + .1:
            raise ValueError(f"Incomplete historical propagation: {path}")
    else:
        data = queue.e.monitor(path / "out.mon", endpoint)
    queue.e.validate_launch(data, 0)
    s = z_to_s(data[:, 0], h) if bend else data[:, 0]
    if s[-1] < length - 100:
        raise ValueError(f"Terminal monitor outside straight lead: {path}")
    meta = dict(id=label, record_type=source, grade=grade, height_signed_um=h, structure="bend" if bend else "straight",
                solver="BeamPROP 2020.03", solver_sha256=solver_hash,
                path=str(path.relative_to(queue.e.ORIGINAL if stride == 10 else ROOT)),
                cad_sha256=queue.e.sha(path / "design.ind"), monitor_sha256=queue.e.sha(path / "out.mon"),
                field_sha256=queue.e.sha(path / "out.fld"), design_s_um=length,
                monitor_stride_um=stride, launch_p0=data[0, P0], launch_p1=data[0, P1], launch_p2=data[0, P2])
    for key in ("grid_size", "grid_size_y", "step_size", "boundary_min", "boundary_max",
                "boundary_min_y", "boundary_max_y", "bc_type", "scheme", "pade_order",
                "pade_order_denominator"):
        meta[key] = queue.settings(design, key)
    return meta, data, s


def raw_row(meta, z, s, x):
    return dict(meta, z_last_um=z, s_last_um=s, p0=x[P0], p_odd_bend=x[P1], p_odd_orthogonal=x[P2],
                p_retained_3=x[P0]+x[P1]+x[P2], p_window=x[PW], phase0_deg=x[PH0],
                phase1_deg=x[PH1], phase2_deg=x[PH2])


def compare(final, bend, straight):
    mb, db, sb = bend
    ms, ds, ss = straight
    s = min(sb[-1], ss[-1])
    def power(data, seq):
        p = [np.interp(s, seq, data[:, idx]) for idx in (P0, P1, P2, PW)]
        return p[0], sum(p[:3]), p[3]
    bp, sp = power(db, sb), power(ds, ss)
    loss = [-10 * math.log10(b/s) for b, s in zip(bp, sp)]
    lo, hi, p0, p3 = interp(final, abs(mb["height_signed_um"]))
    return dict(bend_id=mb["id"], straight_id=ms["id"], grade=mb["grade"],
                height_signed_um=mb["height_signed_um"], common_s_um=s,
                bend_p0=bp[0], bend_p3=bp[1], bend_window=bp[2],
                straight_p0=sp[0], straight_p3=sp[1], straight_window=sp[2],
                lfund_db=loss[0], lguided3_db=loss[1], lwindow_db=loss[2],
                low_um=lo, high_um=hi, pred_fund_db=p0, pred_guided3_db=p3,
                error_fund_db=p0-loss[0], error_guided3_db=p3-loss[1])


def run():
    final = {(float(x["radius_mm"]), float(x["height_um"])): x for x in table(FINAL)
             if x["precision_state"] == "A"}
    if sorted(h for r, h in final if r == 15) != [50,100,150,200,250,300,350,400,450,700]:
        raise ValueError("Unexpected FINAL release set")
    rows, verification = coverage(final)
    save_table("coverage_matrix.csv", rows)
    save_table("frozen_A_raw_power.csv", list(final.values()))
    loo = []
    for h in sorted(h for r, h in final if r == 15)[1:-1]:
        lo, hi, p0, p3 = interp(final, h, omit=True)
        measured = final[15, h]
        loo.append(dict(height_um=h, low_um=lo, high_um=hi, predicted_fund_db=p0,
                        predicted_guided3_db=p3, measured_fund_db=float(measured["lfund_db"]),
                        measured_guided3_db=float(measured["lguided_db"]),
                        error_fund_db=p0-float(measured["lfund_db"]),
                        error_guided3_db=p3-float(measured["lguided_db"]), source_grade="A",
                        derived_grade="D"))
    cases = {}
    pairs = []
    for h in (190, 210, 240, 260):
        ids = []
        for kind in ("arc", "straight"):
            path, solver_hash = archive_case(h, kind)
            label = f"archive_{h}_{kind}"
            cases[label] = power_row(label, "native_original", path, solver_hash, h, kind == "arc", "D")
            ids.append(label)
        pairs.append(compare(final, *(cases[k] for k in ids)))
        save_table("off_grid_raw_power.csv", [raw_row(m, d[-1,0], s[-1], d[-1]) for m,d,s in cases.values()])
        save_table("off_grid_validation.csv", pairs)
    for marker in sorted((ROOT / "native").glob("*/*/success.json")):
        j = queue.e.read(marker)
        path = marker.parent / j["attempt"]
        meta = j["metadata"]
        if not all(queue.e.sha(path / name) == sha for name, sha in j["hashes"].items()):
            raise ValueError(f"Generated digest mismatch: {path}")
        label = marker.parent.parent.name
        cases[label] = power_row(label, "native_F", path, meta["solver_sha256"], meta["height_um"],
                                 not meta["straight"], "B")
    for tier in ("base", "fine"):
        for direction in ("plus", "minus"):
            b, s = [f"{tier}_{direction}_{shape}" for shape in ("arc", "ref")]
            if b in cases and s in cases:
                pairs.append(compare(final, cases[b], cases[s]))
    save_table("off_grid_raw_power.csv", [raw_row(m, d[-1,0], s[-1], d[-1]) for m,d,s in cases.values()])
    save_table("off_grid_validation.csv", pairs)
    save_table("interpolation_leave_one_out.csv", loo)
    verification.update(worksheet="R15 equal-and-opposite tangent double arc",
                        final_A_rows=len(final), off_grid_pairs=len(pairs),
                        native_F_valid_cases=sum(m["record_type"] == "native_F" for m,_,_ in cases.values()),
                        thresholds_db={"fund": .005, "retained_3": .002},
                        max_LOO_error_db={k: max(abs(x[k]) for x in loo)
                                          for k in ("error_fund_db", "error_guided3_db")},
                        query_mode="exact_discrete_height_only", v2_admitted_new_rows=0)
    queue.e.save(ROOT / "F_verification.json", verification)


if __name__ == "__main__":
    run()

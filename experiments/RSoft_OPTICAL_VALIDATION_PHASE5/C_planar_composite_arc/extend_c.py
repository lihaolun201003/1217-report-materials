"""Reproduce supplemental real motifs and the 50 um rotation audit."""
import csv
import json
import math
import re
import msvcrt
import sys

import numpy as np
from geometry_c import OUT, SOURCES, primitive, record
import solve_c as solver
from native_b import ORIGINAL, sha, write_json


def ports(m):
    pp, qq = m["pieces"][0], m["pieces"][-1]
    m["lead_model_mm"] = [0.3, 0.3]
    m["lead_extension_mm"] = [max(0, 0.3-x) for x in m["lead_available_mm"]]
    m["port_in_xy_mm"] = [x-0.3*t for x,t in zip(pp["p0"], pp["tangent_in"])]
    m["port_out_xy_mm"] = [x+0.3*t for x,t in zip(qq["p1"], qq["tangent_out"])]
    return m


def five_arcs():
    candidates = []
    counts = {}
    for scheme, path in SOURCES.items():
        routes = json.loads(path.read_text(encoding="utf-8-sig"))["routes"]
        count = 0
        for route in routes:
            for j, part in enumerate(route["parts"]):
                if part["kind"] != "flat":
                    continue
                shapes = [primitive(p, f"{j}:{i}", part["z_mm"])
                          for i, p in enumerate(part["primitives"])]
                pieces = [p for p in shapes if p]
                indices = [i for i,p in enumerate(pieces) if p["kind"] == "arc"]
                if len(indices) < 5:
                    continue
                i, k = indices[0], indices[-1]
                m = record(scheme, route["route_id"], pieces[i:k+1], pieces[i-1] if i else None,
                           pieces[k+1] if k+1<len(pieces) else None, "flat_5plus_with_lines")
                if m["source_valid"]:
                    count += 1
                    candidates.append(m)
        counts[scheme] = count
    m = min(candidates, key=lambda m: (sum(max(0,0.3-v) for v in m["lead_available_mm"]), m["length_mm"], m["id"]))
    m["tags"].append("five_plus_with_lines")
    m["selection_reason"] = "Shortest verified five-plus-arc chain among candidates requiring the least synthetic lead; internal straight gaps kept"
    return ports(m), counts


def audit_double_same():
    path = OUT.parent / "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
    components = {}
    counts = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["scheme"] not in ("G4", "G5", "G6", "G7", "variable_radius"):
                continue
            kinds = counts.setdefault(row["scheme"], dict(five_plus_consecutive=0, consecutive_unequal=0,
                                                         consecutive_same_direction_double=0))
            if row["record_type"] == "compound_arc":
                members = json.loads(row["members"])
                kinds["five_plus_consecutive"] += len(members) >= 5
                kinds["consecutive_unequal"] += len({a[1] for a in members}) > 1
                kinds["consecutive_same_direction_double"] += len(members)==2 and members[0][2]*members[1][2]>0
            seg = row["segment_a"]
            if row["scheme"] == "G6" and row["route_a"] == "157" and seg in ("2:2", "2:3", "2:4", "2:5"):
                if row["record_type"] in ("arc", "line"):
                    components[seg] = primitive(json.loads(row["members"]), seg, float(row["z_a_mm"]))
    a,b,c,d = [components[f"2:{i}"] for i in range(2,6)]
    m = record("G6", 157, [b,c], a, d, "consecutive")
    assert m["source_valid"] and math.dist(b["center"], c["center"]) < 1e-9
    m["selection_reason"] = "Shortest A-index G6 double of the same sign; shared circle, no curvature discontinuity"
    m["source"] = "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv, G6 route 157, components 2:2 to 2:5"
    return ports(m), counts


def history():
    directory = ORIGINAL / "05_s_bend_loss"
    table = directory / "height_best_available.csv"
    with table.open(encoding="utf-8-sig", newline="") as stream:
        h50 = next(row for row in csv.DictReader(stream) if row["rise_um"] == "50")
    bend = ORIGINAL / h50["path"]
    straight_root = directory / f"h50_straight_a0_{h50['config']}"
    straight_attempts = sorted(straight_root.glob("*/*/design.ind"))
    assert len(straight_attempts) == 1
    control = straight_attempts[0].parent
    files = {}
    for prefix, case in (("bent", bend), ("straight", control)):
        for file in ("design.ind", "basis0.dat", "basis1.dat", "basis2.dat", "out.mon"):
            p = case / file
            files[f"{prefix}_{file}"] = {"path": p.relative_to(ORIGINAL).as_posix(), "sha256": sha(p)}
    def monitor(case):
        mon = (case / "out.mon").read_text().splitlines()
        assert "FILE_POWER" in mon[2] and "TOTAL_POWER" in mon[2]
        start, end = [list(map(float, line.split())) for line in (mon[5], mon[-1])]
        execution = json.loads((case / "execution.json").read_text(encoding="utf-8"))
        metadata = execution["parameters"]
        assert files[("bent" if case == bend else "straight")+"_design.ind"]["sha256"] == metadata["input_sha256"]
        assert execution["return_code"] == 0
        return dict(sample_end_z_um=end[0], launch_mode_powers=[start[i] for i in (1,4,5)],
                    launch_window=start[2], output_mode_powers=[end[i] for i in (1,4,5)],
                    output_window=end[2], output_mode_phases_deg=[end[i] for i in (3,6,7)],
                    monitor_step_z_um=metadata["options"]["monitor_step_size"],
                    native_solver_sha256=metadata["solver_sha256"])

    monitored = {name:monitor(p) for name,p in (("bent",bend),("straight",control))}
    aa,bb = monitored["bent"],monitored["straight"]
    losses = {}
    for key, measure in (("fundamental",lambda p:p["output_mode_powers"][0]),
                         ("guided",lambda p:sum(p["output_mode_powers"])),
                         ("window",lambda p:p["output_window"])):
        losses[key] = -10*math.log10((measure(aa)/aa["launch_window"])/(measure(bb)/bb["launch_window"]))
    assert math.isclose(losses["fundamental"],float(h50["l00_extra_db"]),abs_tol=1e-10)
    assert math.isclose(losses["guided"],float(h50["lguided_extra_db"]),abs_tol=1e-10)
    assert aa["native_solver_sha256"] == bb["native_solver_sha256"]
    bent = (bend / "design.ind").read_text()
    ref = (control / "design.ind").read_text()
    assert "vector = 0" in bent and "vector = 0" in ref
    assert 50 in [float(v) for v in re.findall(r"end\.x\s*=\s*([-\d.]+)", bent)]
    assert {float(v) for v in re.findall(r"end\.y\s*=\s*([-\d.]+)", bent)} == {0.0}
    theta = math.acos(1-0.05/(2*15))
    assert math.isclose(float(h50["physical_length_um"]), 2*15000*theta+200, abs_tol=1e-7)
    return dict(files=files, table_sha256=sha(table), reported=h50, vector_flag=0,
                raw_monitors=monitored, recomputed_extra_db=losses,
                solver="BeamPROP 2020.03, fixed axial scalar", solver_coordinates="offset +x, constant y",
                x_bounds_bent_um=[-24,74], x_bounds_straight_um=[-24,24], y_bounds_um=[-24,24],
                hx_um=0.25, hy_um=0.25, dz_um=0.5, lead_um_each=100, bc="BC_STBC",
                end_global_z_um=1931.328969318098, rotation_reuse_eligible=False)


def extra_geometry(base):
    same, counts = audit_double_same()
    five, five_counts = five_arcs()
    selected_gaps, other = solver.controls(base)
    pairs = {}
    for key, (actual, pieces, description) in selected_gaps.items():
        pairs[key] = dict(actual=actual["id"], sequence_um_um_inv=pieces, match=description,
                          relative_endpoint_x_y_mm_tangent_rad=solver.fit(pieces),
                          body_length_mm=sum(ell for ell, _ in pieces)/1000)
    pairs["other_real_Z"]["real_geometry"] = ports(other)
    single = [solver.arc(15, -math.pi)]
    pairs["same_circle_180"] = dict(actual=same["id"], sequence_um_um_inv=single,
                                   match="Identical centerline, endpoints, tangents, radius and length; remove artificial seam",
                                   relative_endpoint_x_y_mm_tangent_rad=solver.fit(single),
                                   body_length_mm=sum(ell for ell, _ in single)/1000)
    categories = dict(single="single", double_same="double_same", double_reverse="double_reverse",
                      S="S", U="U", Z="Z", three="three", four="four", many="five_plus_with_lines",
                      arc_line_arc="arc_line_arc", unequal="unequal", complex="complex")
    coverage = {category: {"exact_real_examples": [m["id"] for m in [*base["samples"],same,five,other]
                                                  if tag in m["tags"]]}
                for category,tag in categories.items()}
    coverage["many"]["qualifier"] = "Includes internal straight segments; no five consecutive arcs identified"
    coverage["unequal"]["derived_control"] = "unequal_four"
    coverage["unequal"]["qualifier"] = "Endpoint/length-constrained analysis geometry; real successive unequal arcs not found"
    return {"structure_coverage": coverage, "additional_real_samples": [same, five], "paired_controls": pairs, "task_A_compound_counts": counts,
            "five_arc_span_counts": five_counts, "history_h50": history(),
            "coverage_caveat": "No verified real unequal-radius consecutive group or five consecutive arcs in A's five 1024-scheme compound index. Five-arc flat spans with gaps are separately counted for G4 and variable_radius."}


def rotation_100():
    name = "historical_H50_matched_leads"
    path = OUT / "h50_scalar_rotation.json"
    theta = math.acos(1-0.05/(2*15))
    pieces = [solver.arc(15, theta), solver.arc(15, -theta)]
    config = (0.25, 0.5, 36.0, 12.0, 0.09)
    identity = dict(versions=solver.VERSIONS, driver_sha256=sha(OUT / "extend_c.py"),
                    sequence_um_um_inv=pieces, config=config, lead_um_each=100,
                    material="1310 nm, 7 um square, n=1.5065/1.5, nominal loss 0.05 dB/cm disabled")
    identity = json.loads(json.dumps(identity))
    if path.exists() and json.loads(path.read_text())["identity"] == identity:
        solver.event(name, "cached")
        return
    solver.schedule_guard(name)
    solver.event(name, "started")
    engine = solver.Engine(config)
    engine.job = name
    result = solver.calculate(engine, name, pieces, 100, False)
    initial = engine.advance(engine.modes[0].astype(complex), 100, 0)
    horizontal, _ = solver.propagate(engine, initial, pieces)
    horizontal = engine.advance(horizontal, 100, 0)
    # Active proper rotation about the propagation axis: x maps to y and y maps to -x.
    def rotate(u):
        return u.T[:, ::-1]

    vertical = rotate(initial)
    for length, kappa in [*pieces, (100, 0)]:
        vertical = rotate(engine.advance(vertical[:, ::-1].T, length, kappa))
    powers = engine.measure(vertical)
    error = float(np.linalg.norm(rotate(horizontal)-vertical))
    assert error < 1e-10
    assert np.allclose(powers["mode_powers"], [result["output"]["mode_powers"][i] for i in (0,2,1)], atol=1e-10)
    source_coefficients = np.array([complex(*a) for a in result["output"]["mode_amplitudes_re_im"]])
    dest_coefficients = np.array([complex(*a) for a in powers["mode_amplitudes_re_im"]])
    c0,cx,cy = source_coefficients
    coefficient_error = float(np.linalg.norm(dest_coefficients-np.array([c0,-cy,cx])))
    assert coefficient_error < 1e-9
    write_json(path, dict(identity=identity, horizontal=result, vertical_output=powers,
                          rotation_modal_amplitude_l2=coefficient_error,
                          proper_rotation_complex_l2=error,
                          scope="Same scalar operator under a rotated grid and basis. Vector E/H coefficients untested."))
    solver.resource(name, path)
    solver.event(name, "completed", detail=path.name)


def main():
    path = OUT / "planar_structure_geometry.json"
    base = json.loads(path.read_text(encoding="utf-8"))
    extra = extra_geometry(base)
    if sys.argv[1] == "geometry":
        write_json(path, {**base, **extra})
        print(json.dumps({k: extra[k] for k in ("task_A_compound_counts","five_arc_span_counts")}))
        return 0
    with (OUT / ".scheduler.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        supplemental = {m["id"]: solver.sequence(m) for m in extra["additional_real_samples"]}
        supplemental["same_circle_180"] = extra["paired_controls"]["same_circle_180"]["sequence_um_um_inv"]
        name = "supplemental"
        try:
            for name, pieces in supplemental.items():
                solver.checkpoint("running", name + "/resolved_base")
                solver.compute_case(name, pieces, "resolved_base")
            name = "historical_H50_matched_leads"
            solver.checkpoint("running", name)
            rotation_100()
        except solver.Interrupted as exc:
            solver.checkpoint(str(exc), name, exit_code=75)
            return 75
        except Exception as exc:
            solver.checkpoint("failed", name, error=str(exc))
            raise
        solver.checkpoint("queue_finished", "supplemental", exit_code=0)
        return 0


if __name__ == "__main__":
    raise SystemExit(main())


"""Reduce the split route 417 through-arm power cascade using tracked modes m0-m2."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
QUEUE = ROOT / "native_queue_summary.json"
OUT = ROOT / "incoherent_screen.json"
MODES = ("m0", "m1", "m2")
FAMILIES = ("splitA417", "splitB417", "pair417")
CASE_NAMES = {
    "splitA417": ("R0", "A"),
    "splitB417": ("R0", "A"),
    "pair417": ("R0", "AB"),
}
INPUT_MODES = {"splitA417": (0,), "splitB417": (0, 1, 2), "pair417": (0,)}
SETUP_KEYS = ("scheme", "main_route", "traversal", "variant", "native_source", "solver",
              "wavelength_um", "n_core", "n_clad", "core_um", "grid_um", "step_um",
              "pade_order", "boundary", "pml_um", "basis_sha256", "executable_sha256")
# This is only a sanity screen for nominal mode identity, not a modal calibration.
MIN_DOMINANCE = 0.9


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_sample(cases, family, mode, kind):
    name = f"{family}_base_fwd_m{mode}_{kind}"
    entry = cases.get(name, {})
    queue_status = entry.get("status", "not_recorded")
    data = dict(job=name, queue_status=queue_status, evidence_ready=False)
    if queue_status not in ("completed", "cache_hit"):
        if entry.get("detail"):
            data["reason"] = entry["detail"]
        return data, None

    folder = (ROOT / entry["path"]).resolve()
    try:
        if not folder.is_relative_to(ROOT / "native"):
            raise ValueError("Native path leaves K evidence directory")
        result = load_json(folder / "result.json")
        if not result["success"] or result["input_key"] != entry["input_key"]:
            raise ValueError("Native attempt is not a matching success")
        for filename in ("case.json", "out.mon"):
            if hashlib.sha256((folder / filename).read_bytes()).hexdigest() != result["checksums"][filename]:
                raise ValueError(f"Checksum mismatch: {filename}")
        case = load_json(folder / "case.json")
        if (case["input_key"] != result["input_key"] or case["family"] != family or
                case["case"] != kind or case["launch_mode"] != mode):
            raise ValueError("Native case identity mismatch")
        chosen = result["monitor_verification"]
        arr = np.loadtxt(folder / "out.mon", skiprows=5, ndmin=2)
        if (chosen["header"][2] != ["FILE_POWER"] * 3 + ["TOTAL_POWER"] or
                arr.shape != (chosen["samples"], 5) or len(arr) < 5 or
                not np.isfinite(arr).all() or np.any(arr[:, 1:] < 0) or
                not np.array_equal(arr[[0, -1]], chosen["first_and_last_rows"]) or
                np.any(np.diff(arr[:, 0]) <= 0) or abs(arr[0, 0]) > 1e-8):
            raise ValueError("Native monitor layout or endpoint verification failed")
        launch, output = arr[[0, -1]]
        inp, out = launch[1:4], output[1:4]
        if launch[4] <= 0:
            raise ValueError("Nonpositive launch computational window total")
        fraction = float(inp[mode] / launch[4])
        launch_ok = fraction >= MIN_DOMINANCE and int(np.argmax(inp)) == mode
        data.update(
            evidence_ready=bool(launch_ok),
            reason=None if launch_ok else "Requested launch mode does not pass power dominance screen",
            attempt=entry["path"], input_key=entry["input_key"],
            native_monitor_sha256=result["checksums"]["out.mon"],
            launch_mode=MODES[mode], launch_mode_fraction_of_window_total=fraction,
            launch=raw_sample(launch), endpoint=raw_sample(output),
            end_sample_minus_nominal_um=float(output[0] - case["window_z_um"][1]),
            output_by_input_window_total=(out / launch[4]).tolist(),
            output_by_requested_input_mode=(out / inp[mode]).tolist() if launch_ok else None,
        )
        return data, case
    except (KeyError, OSError, ValueError) as exc:
        data["reason"] = str(exc)
        return data, None


def raw_sample(row):
    z, m0, m1, m2, total = map(float, row)
    tracked = m0 + m1 + m2
    return dict(z_um=z, modal_power=[m0, m1, m2], tracked_sum=tracked,
                computational_window_total=total, window_total_minus_tracked=total - tracked)


def world_position(meta, point):
    x, z, _ = point
    return np.array(meta["origin_mm"]) + (
        x * np.array(meta["transverse"]) + z * np.array(meta["forward"])
    ) / 1000.


def world_tangent(meta, point):
    phi = math.radians(point[2])
    return math.cos(phi) * np.array(meta["forward"]) + math.sin(phi) * np.array(meta["transverse"])


def main_port(meta, direction):
    piece, side = (meta["main_pieces"][0], 0) if direction == "input" else (meta["main_pieces"][-1], 1)
    point = piece["endpoints"][side]
    return piece["stations_mm"][side], world_position(meta, point), world_tangent(meta, point)


def port_match(left, left_port, right, right_port):
    s1, p1, t1 = main_port(left, left_port)
    s2, p2, t2 = main_port(right, right_port)
    return dict(station_difference_um=1000 * abs(s1-s2),
                center_difference_um=1000 * float(np.linalg.norm(p1-p2)),
                tangent_vector_l2_difference=float(np.linalg.norm(t1-t2)))


def geometry_checks(metadata):
    a = metadata["splitA417", 0, "A"]
    b = metadata["splitB417", 0, "A"]
    pair = metadata["pair417", 0, "AB"]
    edges = {
        "split_A_output_to_B_input": port_match(a, "output", b, "input"),
        "split_A_input_to_joint_input": port_match(a, "input", pair, "input"),
        "split_B_output_to_joint_output": port_match(b, "output", pair, "output"),
    }
    definitions_match = all(all(m[key] == a[key] for key in SETUP_KEYS) for m in metadata.values())
    same_paired_templates = all(
        all(m[k] == metadata[family, 0, CASE_NAMES[family][0]][k]
            for k in ("event_ids", "main_pieces", "branches", "window_x_um", "window_y_um",
                      "window_z_um", "origin_mm", "forward", "transverse"))
        for (family, _, _), m in metadata.items()
    )
    ports_match = all(all(values[key] <= limit for key, limit in (
        ("station_difference_um", 1e-6), ("center_difference_um", 1e-6),
        ("tangent_vector_l2_difference", 1e-7))) for values in edges.values())
    slices_match_pair = a["event_ids"] + b["event_ids"] == pair["event_ids"] == [341, 342] and all(
        split["branches"][0]["route"] == original["route"] and
        [p["stations_mm"] for p in split["branches"][0]["pieces"]] ==
        [p["stations_mm"] for p in original["pieces"]]
        for split, original in zip((a, b), pair["branches"])
    )
    station, center, tangent = main_port(a, "output")
    end_a = world_position(a, a["branches"][0]["pieces"][-1]["endpoints"][1])
    begin_b = world_position(b, b["branches"][0]["pieces"][0]["endpoints"][0])
    left_gap = 1000 * float((center - end_a) @ tangent)
    right_gap = 1000 * float((begin_b - center) @ tangent)
    return dict(nominal_matching=definitions_match and same_paired_templates and ports_match
                and slices_match_pair and min(left_gap, right_gap) > 0,
                paired_templates_match=same_paired_templates,
                ordered_split_branch_station_extents_match_joint=slices_match_pair,
                frozen_geometry_basis_and_settings_match=definitions_match,
                nominal_port_alignment=edges, split_station_mm=station,
                split_world_center_mm=center.tolist(), split_world_tangent=tangent.tolist(),
                split_to_upstream_branch_endpoint_normal_distance_um=left_gap,
                split_to_downstream_branch_endpoint_normal_distance_um=right_gap)


def comparison(predicted, reference, direct, direct_reference):
    scopes = {mode: (p, r, d, q) for mode,p,r,d,q in zip(MODES,predicted,reference,direct,direct_reference)}
    scopes["tracked_sum_m0_m2"] = tuple(map(sum, (predicted, reference, direct, direct_reference)))
    rows = {}
    for name, (p, r, d, q) in scopes.items():
        p, r, d, q = map(float, (p, r, d, q))
        rp = p / r if r > 0 else None
        rd = d / q if q > 0 else None
        error = -10. * math.log10(rd / rp) if rd and rp else None
        rows[name] = dict(predicted_power=p, split_reference_power=r, joint_power=d,
                          joint_reference_power=q, normalized_prediction=rp,
                          normalized_joint=rd,
                          normalized_prediction_loss_db=-10. * math.log10(rp) if rp else None,
                          normalized_joint_loss_db=-10. * math.log10(rd) if rd else None,
                          joint_minus_prediction_db=error,
                          joint_minus_prediction_linear=(rd-rp if rd is not None and rp is not None else None))
    return rows


def build(cases):
    evidence, metadata = {}, {}
    for family in FAMILIES:
        for mode in INPUT_MODES[family]:
            for kind in CASE_NAMES[family]:
                key = family, mode, kind
                data, source = read_sample(cases, *key)
                evidence[key] = data
                if source:
                    metadata[key] = source
    pending = [item["job"] for item in evidence.values() if not item["evidence_ready"]]
    content = dict(
        status="incomplete_native_columns", evidence_grade="E",
        scheme="G4", main_route=417, event_order=[341, 342],
        tracked_basis=list(MODES), launch_mode_dominance_min=MIN_DOMINANCE,
        units="RSoft BeamPROP linear monitor power, matched launch normalization",
        ordered_native_inputs=list(evidence.values()), unresolved_jobs=pending,
        numerical_scope="3D scalar unidirectional BeamPROP, local exact frozen planar route slices",
        data_kind="derived candidate from native linear monitor power",
        A_normalization="A endpoint modal power divided by computational window total at A launch",
        B_normalization="B endpoint modal power divided by its selected launch-mode projection",
        B_alternative_normalization="B endpoint modal power divided by computational window total at B launch",
        direct_normalization="Direct endpoint modal power divided by computational window total at direct launch",
        baseline_definition="Cascade debranch reference is M_B0 @ p_A0; direct denominator is its independently simulated R0",
        loss_residual_definition="Joint normalized loss minus cascade normalized loss, -10 log10(T_joint/T_cascade)",
        phase_and_ports_scope="Dephase at the nominal split, retain the main arm and m0/m1/m2 only; omit other modes, radiation, side ports, reflection, backward propagation, and re-entry from these channels. FILE_POWER uses a moving tilted modal monitor in a solver-axis propagation slice. Alignment verifies nominal center/tangent and matched basis, not an independent numerical cross-plane field transport calibration.",
        endpoint_sampling="Use last outbound monitor point, preserving its z offset from the nominal port. Differences in computational windows, termination, truncation, and endpoint sampling contribute alongside phase removal.",
        coherent_cascade=None, directional_crosstalk=None, coordinates=None,
        primary=None, normalization_diagnostic=None, modal_ratio_scope="m0 and tracked sum engineering candidates. Weak-reference individual-mode dB values withheld.",
        rerun_commands=["python -B -u native_k.py run split --width 2",
                        "python -B cascade_k.py"])
    if pending:
        if any(item["queue_status"] in ("completed", "cache_hit") for item in evidence.values()
               if not item["evidence_ready"]):
            content.update(status="native_checks_unsatisfied", evidence_grade="D")
        return content

    alignment = geometry_checks(metadata)
    content["coordinates"] = alignment
    if not alignment["nominal_matching"]:
        content.update(status="nominal_alignment_unsatisfied", evidence_grade="D")
        return content

    a, a0 = [np.array(evidence["splitA417", 0, kind]["output_by_input_window_total"]) for kind in ("A", "R0")]
    direct, direct0 = [np.array(evidence["pair417", 0, kind]["output_by_input_window_total"]) for kind in ("AB", "R0")]

    def from_matrix(normalization):
        b, b0 = [np.column_stack([evidence["splitB417", i, kind][normalization] for i in range(3)])
                 for kind in ("A", "R0")]
        prediction, reference = b @ a, b0 @ a0
        rows = comparison(prediction, reference, direct, direct0)
        for name in ("m1", "m2"):
            for label in ("normalized_prediction", "normalized_joint", "normalized_prediction_loss_db",
                          "normalized_joint_loss_db", "joint_minus_prediction_db", "joint_minus_prediction_linear"):
                rows[name][label] = None
        return dict(B_matrix_out_row_input_column=b.tolist(), B0_matrix_out_row_input_column=b0.tolist(),
                    final_comparison=rows)

    content.update(
        status="complete_tracked_through_screen", evidence_grade="B",
        A_end_input_vector=a.tolist(), A0_end_input_vector=a0.tolist(),
        joint_end_output_vector=direct.tolist(), joint_R0_end_output_vector=direct0.tolist(),
        primary=from_matrix("output_by_requested_input_mode"),
        normalization_diagnostic=from_matrix("output_by_input_window_total"),
    )
    for scope in ("m0", "tracked_sum_m0_m2"):
        first = content["primary"]["final_comparison"][scope]["joint_minus_prediction_db"]
        alternative = content["normalization_diagnostic"]["final_comparison"][scope]["joint_minus_prediction_db"]
        content["primary"]["final_comparison"][scope]["absolute_db_change_by_B_normalization"] = (
            abs(first-alternative) if first is not None and alternative is not None else None
        )
    return content


def check_arithmetic():
    # Non-diagonal example checks output-row orientation and zero error when joint equals cascade.
    b = np.array([[.8, .1, 0], [.15, .85, 0], [0, 0, .9]])
    a = np.array([.85, .10, .02])
    prediction = b @ a
    assert np.allclose(prediction, [.69, .2125, .018])
    rows = comparison(prediction, a, prediction, a)
    assert all(row["joint_minus_prediction_db"] == 0 for row in rows.values())
    deficit = comparison(prediction, a, prediction * .5, a)
    assert math.isclose(deficit["m0"]["joint_minus_prediction_db"], 10 * math.log10(2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run checks and summarize available evidence without writing")
    args = parser.parse_args()
    check_arithmetic()
    cases = load_json(QUEUE).get("native_cases", {}) if QUEUE.is_file() else {}
    result = build(cases)
    if not args.check:
        temp = OUT.with_suffix(".json.tmp")
        temp.write_text(json.dumps(result, indent=2, allow_nan=False, ensure_ascii=False) + "\n", encoding="utf-8")
        temp.replace(OUT)
    print(json.dumps(dict(status=result["status"], evidence_grade=result["evidence_grade"],
                          unresolved_jobs=result["unresolved_jobs"])))


if __name__ == "__main__":
    main()


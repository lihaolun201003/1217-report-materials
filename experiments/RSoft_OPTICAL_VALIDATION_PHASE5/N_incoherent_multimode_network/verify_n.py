"""Cross-check the layout artifacts against separately streamed source records."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from board_topology import EPS, OUT, PHASE, SCHEMES, L_SCHEMES, SOURCES, read_rows
from multimode_power_transfer import BASIS_MODES

M = PHASE / "M_single_channel_budget"
NATIVE_ROOT = PHASE.parents[2] / "仿真" / "RSoft_OPTICAL_VALIDATION_1024"

EXTRA_SOURCES = (
    "M_single_channel_budget/N_HANDOFF.json", "M_single_channel_budget/M_verification.json",
    "K_multiple_crossing/joint_comparison.csv", "K_multiple_crossing/K_verification.json",
    "L_interlayer_proximity/L_verification.json",
    "I_directional_crossing_crosstalk/crossing_crosstalk_final_v2.csv",
    "I_directional_crossing_crosstalk/I_verification.json",
    "G_fullwave_power_normalization/G_verification.json",
)
NATIVE_FILES = (
    "06_crossing/bpm_crossing.csv", "06_crossing/fullwave_pilot.csv",
    "07_interlayer_coupling/parallel_supermodes.csv",
    "07_interlayer_coupling/parallel_green_overlap.csv",
)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() if hasattr(hashlib, "file_digest") else _sha310(stream)


def _sha310(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(1024*1024), b""):
        digest.update(block)
    return digest.hexdigest()


def write_json(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def csv_write(path, rows):
    first = next(rows)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, tuple(first))
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)
    tmp.replace(path)


def _local_comparisons(directory):
    k_path = PHASE / "K_multiple_crossing/joint_comparison.csv"
    selected = []
    maximum = 0.
    for ordinal, r in enumerate(read_rows(k_path), 2):
        if (r["status"], r["evidence"], r["joint_case"], r["evaluation"]) != ("computed","B","AB","endpoint"):
            continue
        if not all(r[k] for k in ("q_r0","q_a","q_b","q_joint","t_independent","t_joint","delta_il_db")):
            continue
        q0, qa, qb, qab = (float(r[k]) for k in ("q_r0","q_a","q_b","q_joint"))
        if min(q0, qa, qb, qab) <= 0:
            continue
        independent = qa*qb/q0**2
        joint = qab/q0
        delta = -10 * math.log10(joint/independent)
        maximum = max(maximum, abs(independent-float(r["t_independent"])),
                      abs(joint-float(r["t_joint"])), abs(delta-float(r["delta_il_db"])))
        selected.append({
            "group":r["group"], "variant":r["variant"], "direction":r["traversal"],
            "launch_scalar_mode":r["launch_mode"], "scheme":r["scheme"], "route":r["main_route"],
            "crossings_in_traversal_order":r["event_ids"], "spacing_um":r["event_intervals_um"],
            "metric":r["metric"], "q_R0":q0, "q_A":qa, "q_B":qb, "q_AB":qab,
            "t_independent":independent, "t_AB":joint, "delta_IL_dB":delta,
            "evidence":"B", "applicability":"same BeamPROP scalar window, modes, geometry and R0",
            "board_operator_eligible":False, "source_csv_row":ordinal, "case_references":r["paths"],
        })
    assert selected and maximum < 1e-11
    csv_write(directory / "K_common_reference.csv", iter(selected))
    base = next(r for r in selected if r["group"] == "pair417_base_fwd_m0"
                and r["metric"] == "receiver_m0")

    selected_l = []
    delta_l = 0.0
    for line, r in enumerate(read_rows(PHASE / SOURCES["b"]), 2):
        p = math.sin(float(r["kappa_um_inv"])*1000*float(r["overlap_mm"])) ** 2
        delta_l = max(delta_l, abs(p - float(r["isolated_pair_power"])))
        selected_l.append({
            "scheme":r["scheme"], "event_id":r["event_id"], "route_a":r["route_a"], "route_b":r["route_b"],
            "overlap_mm":r["overlap_mm"], "kappa_um_inv":r["kappa_um_inv"],
            "conditional_pair_power":p, "source_pair_power":r["isolated_pair_power"],
            "sampled_power_min":r["sampled_scalar_power_min"], "sampled_power_max":r["sampled_scalar_power_max"],
            "observed_native_status":r["native_status"], "neighbour_screen":r["simultaneous_neighbours"],
            "conditional_stress_power":r["model_stress_power"], "evidence":"B",
            "scope":"isolated, identical, phase matched, one scalar M0 launch",
            "board_operator_eligible":False, "source_csv_row":line,
        })
    assert len(selected_l) == 417 and delta_l < 1e-19
    csv_write(directory / "L_isolated_conditional_pairs.csv", iter(selected_l))

    native = {}
    for rel in NATIVE_FILES:
        p = NATIVE_ROOT / rel
        assert p.resolve().is_relative_to(NATIVE_ROOT.resolve())
        raw = list(read_rows(p))
        assert raw
        native[rel] = {"sha256":sha(p), "rows":len(raw), "columns":list(raw[0]),
                       "applicability":"historical diagnostics with original settings"}
    native_cross = list(read_rows(NATIVE_ROOT / NATIVE_FILES[0]))
    example = next(r for r in native_cross if r["case"] == "bpm_cross_a10.0_d0_g0.35_z0.5_p27.0_pair")
    example_raw = {key: float(example[key]) for key in (
        "p_through_00","p_through_guided","p_cross_forward_00","p_cross_forward_guided",
        "control_cross_00","control_cross_guided","il00_db","il_guided_db")}
    assert example_raw["p_cross_forward_00"] < example_raw["p_cross_forward_guided"]
    native["single_cross_anchor"] = {
        "case":example["case"], "raw":example_raw, "native_path_as_indexed":example["path"],
        "geometry":"10 degree coplanar line-line; baseline historical launch and forward projection",
        "solver":"RSoft 2020.03 BeamPROP; g=0.35 um, dz=0.5 um; p27 configuration",
        "use":"compare scale and projection scope only; calibrated full directional columns unavailable",
    }
    write_json(directory / "historical_native_comparison.json", native)
    return {
        "K_local_B_endpoint_rows":len(selected), "K_reconstruction_max_abs":maximum,
        "K_G4_417_forward_baseline":base, "L_conditional_pairs":len(selected_l),
        "L_sampled_third_route_absent":sum(r["neighbour_screen"] == "none_at_screen_radius" for r in selected_l),
        "L_reconstruction_max_abs":delta_l, "local_native_tables_hashed":len(NATIVE_FILES),
    }


def verify_layouts(directory, shards):
    a_routes, a_cross, m_owners = {}, Counter(), Counter()
    l_rows, j_rows = Counter(), Counter()
    for r in read_rows(PHASE / SOURCES["a"]):
        if r["record_type"] == "route":
            a_routes[r["scheme"], int(r["route_a"])] = float(r["length_mm"])
        elif r["record_type"] == "crossing":
            a_cross[r["scheme"]] += 1
    for source, key in (("o",m_owners), ("l",l_rows), ("j",j_rows)):
        for r in read_rows(PHASE / SOURCES[source]):
            key[r["scheme"]] += 1

    expected_routes = 0
    maxima = Counter()
    by_layout = {}
    for scheme in SCHEMES:
        with np.load(shards / (scheme+".npz"), allow_pickle=False) as data:
            n = len(data["route_id"])
            expected_routes += n
            summary = dict(directory[scheme]["counts"])
            by_layout[scheme] = summary
            assert summary["crossing_A"] == a_cross[scheme]
            assert summary.get("L_total",0) == l_rows[scheme]
            assert summary.get("J_oriented",0) == j_rows[scheme]
            assert np.sum(data["side_M_csv_line"] > 0) == m_owners[scheme]
            lengths, lo, hi, s = (data[k] for k in ("edge_length_mm","edge_lo","edge_hi","station_mm"))
            np.testing.assert_array_equal(s[hi]-s[lo], lengths)
            np.testing.assert_array_equal(hi, lo+1)
            np.testing.assert_allclose(np.linalg.norm(data["side_tangent_plus_at_center"], axis=1),
                                       1, rtol=0, atol=1e-11)
            np.testing.assert_allclose(data["edge_nominal_factor"], np.exp(-math.log(10)*.0005*lengths),
                                       rtol=1e-14, atol=0)
            indices = data["route_station_offsets"]
            route_refs = data["edge_route_id"]
            nominal = data["edge_nominal_factor"]
            route_lengths = data["route_length_mm"]
            for i, route in enumerate(data["route_id"]):
                offset, stop = indices[i:i+2]
                assert s[offset] == 0
                length_error = abs(a_routes[scheme,int(route)] - s[stop-1])
                assert length_error < EPS
                maxima["length_difference_mm"] = max(maxima["length_difference_mm"],length_error)
                edges_here = slice(offset-i,stop-i-1)
                assert np.all(route_refs[edges_here] == route)
                observed = np.prod(nominal[edges_here])
                residual = abs(observed - 10**(-.0005*s[stop-1]))
                maxima["nominal_telescoping_error"] = max(maxima["nominal_telescoping_error"],residual)
                assert residual < 1e-11
            sl, sh, center = (data[k] for k in ("side_lo","side_hi","side_center"))
            assert np.all(sl <= center) and np.all(center <= sh)
            pair = data["side_other"]
            pair_slots = np.flatnonzero(pair >= 0)
            np.testing.assert_array_equal(pair[pair[pair_slots]], pair_slots)
            np.testing.assert_array_equal(data["side_event"][pair[pair_slots]], data["side_event"][pair_slots])
            assert np.all(data["side_route"][pair[pair_slots]] != data["side_route"][pair_slots])
            valid = data["edge_declared_scalar_model"]
            np.testing.assert_array_equal(valid,np.isfinite(data["edge_conditional_scalar_power"]))
            assert np.all(data["edge_window_depth"][valid] == 0)
            assert not np.any(data["event_complete_directional_operator"])
            assert bool(valid.any()) == (scheme in L_SCHEMES)
            # Independently expand window differences on a flat per-scheme grid.
            active = data["event_active_geometric_support"][data["side_event"]]
            coverage = np.zeros(len(s)+1,dtype=np.int32)
            np.add.at(coverage,sl[active],1)
            np.add.at(coverage,sh[active],-1)
            np.testing.assert_array_equal(np.cumsum(coverage)[lo],data["edge_window_depth"])
            ids = data["event_id"]
            active = data["event_active_geometric_support"]
            alias = np.flatnonzero(np.char.startswith(ids,"L:") & ~active)
            assert len(alias) == summary.get("cross_alias",0)
            alias_links = data["event_link"]
            alias_to_primary = Counter(alias_links[alias].tolist())
            for event in alias:
                primary = alias_links[event]
                assert active[primary] and str(ids[primary]).startswith("A:")
                assert alias_to_primary[primary] == 1
    assert expected_routes == len(a_routes) == 7168
    assert sum(l_rows.values()) == 328404
    assert sum(a_cross.values()) == 47492
    assert sum(j_rows.values()) == 2549
    result = {"layouts":by_layout, "physical_routes":expected_routes,
              "physical_mode_scenarios_from_M":expected_routes*5, "routes_missing_geometry_512_E0":512,
              "physical_directed_mode_scenario_rows":expected_routes*10,
              "same_layer_crossings":sum(a_cross.values()),"near_pair_intervals":sum(l_rows.values()),
              "J_oriented_crossing_checks":sum(j_rows.values()),
              "maxima":dict(maxima), "exact_board_entries":0}
    return result


def source_eligibility():
    handoff = load(M / "N_HANDOFF.json")
    accepted = load(M / "M_verification.json")
    assert handoff["verified_counts"]["full_route_budget_rows"] == accepted["combined_fundamental_full_budget_rows"] == 0
    g = load(PHASE / "G_fullwave_power_normalization/G_verification.json")
    assert g["calibrated_absolute"] is False
    i = list(read_rows(PHASE / "I_directional_crossing_crosstalk/crossing_crosstalk_final_v2.csv"))
    assert all(r["database_eligible"] == "False" and not r["linear_coupled_power"] for r in i)
    assert accepted["near_calibrated_absolute_pairs"] == 0
    return {"G_vector_absolute_calibrated":False, "I_direction_rows_checked":len(i),
            "I_absolute_eligible_rows":0, "M_full_budget_rows":0, "L_absolute_eligible_pairs":0,
            "v2_admitted_rows":0}


def publish_arrays(shards, destination):
    # Use zip-compatible compression and pickle-free arrays.
    matrix = {
        "schema":np.asarray("phase5_N_ordered_partial_operator/1.0"),
        "layout":np.asarray(SCHEMES),
        "direction":np.asarray([1,-1],dtype=np.int8),
        "basis":np.asarray(tuple(BASIS_MODES)),
        "scalar_mode":np.asarray(BASIS_MODES["scalar3_fixed_pol"]),
        "vector_mode_placeholder":np.asarray(BASIS_MODES["vector6_pending_EH"]),
        "alpha_db_per_mm":np.asarray(.005),
        "exact_board_power_default":np.asarray(np.nan),
        "exact_coo":np.empty((0,5),dtype=np.int32),
        "exact_linear_power":np.empty(0,dtype=float),
        "exact_coo_axes":np.asarray(["layout","basis","transfer_order","output_port","input_port"]),
        "transfer_order":np.asarray(["zero","one","two_or_more","sum"]),
    }
    mask = {"schema":np.asarray("phase5_N_directional_coverage/1.0"),
            "layout":np.asarray((*SCHEMES,"512_E0")),
            "typed_route_geometry":np.asarray([True]*len(SCHEMES)+[False]),
            "L_screen_inventory_available":np.asarray([s in L_SCHEMES for s in (*SCHEMES,"512_E0")]),
            "exact_terminal_default_valid":np.asarray(False),
            "exact_terminal_valid_coordinates":np.empty((0,5),dtype=np.int32),
            "full_board_quantitative_ready":np.asarray(False)}
    for scheme in SCHEMES:
        with np.load(shards / (scheme+".npz"),allow_pickle=False) as data:
            prefix = scheme+"__"
            matrix.update({prefix+k:data[k] for k in data.files})
            offsets = data["route_station_offsets"]
            terminals = np.column_stack([offsets[:-1], offsets[1:]-1]).astype(np.int32)
            matrix[prefix+"terminal_input_station_by_route_direction"] = terminals
            matrix[prefix+"terminal_output_station_by_route_direction"] = terminals[:,::-1].copy()
            matrix[prefix+"terminal_port_count_by_basis"] = 2*len(terminals)*np.asarray([3,6],dtype=np.int32)
            mask.update({prefix+k:data[k] for k in ("edge_declared_scalar_model",
                         "edge_primitive_is_line","event_active_geometric_support",
                         "event_complete_directional_operator","edge_window_depth",
                         "side_overlap_group","overlap_group_side_count")})
    for name, arrays in (("board_power_transfer_matrix.npz",matrix),("network_validity_mask.npz",mask)):
        temporary = destination / (name+".tmp")
        with temporary.open("wb") as stream:
            np.savez_compressed(stream,**arrays)
        temporary.replace(destination / name)


def board_rows():
    for r in read_rows(PHASE / SOURCES["r"]):
        for direction in ("+","-"):
            scheme = r["scheme"]
            L_available = scheme in L_SCHEMES
            scalar = r["basis"] == "BeamPROP_compatible_scalar"
            nominal = bool(r["route_id"]) and scalar
            yield {
                "scheme":scheme, "route_id":r["route_id"], "direction":direction, "scenario":r["scenario"],
                "typed_geometry":bool(r["route_id"]), "L_screen_inventory_available":L_available,
                "length_3d_mm":r["path_length_3d_mm"],
                "nominal_no_event_power":10**(-float(r["nominal_propagation_db"])/10) if nominal else "",
                "M_forward_scoped_A_subtotal_db":r["nominal_plus_A_scoped_subtotal_db"] if direction == "+" else "",
                "M_forward_local_B_subtotal_db":r["B_candidate_subtotal_db"] if direction == "+" else "",
                "L_pair_incidence":r["near_interval_incidence"],
                "direct_crosstalk_linear":"", "multistage_crosstalk_linear":"",
                "complete_board_output_linear":"", "complete_direct_db":"", "complete_multistage_db":"",
                "complete_valid":False,
                "scope_reason":r["unsupported_reason"] or "directional_absolute_columns_and_modal_evolution_missing",
            }

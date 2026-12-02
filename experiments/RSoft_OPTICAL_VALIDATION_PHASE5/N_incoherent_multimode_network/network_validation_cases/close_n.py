"""Publish the N-only release after independent verification and worker exit."""
from collections import Counter
import json
import os
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(OUT))
from run_n import STATE, append_log, native_processes, queue_lock, utc
from verify_n import PHASE, load, sha, write_json

DELIVERABLES = (
    "INCOHERENT_MULTIMODE_NETWORK_REPORT.md", "multimode_power_transfer.py",
    "board_power_transfer_matrix.npz", "network_validity_mask.npz",
    "board_multistage_crosstalk.csv", "O_HANDOFF.json", "NETWORK_ARRAYS.md",
    "N_verification.json", "source_manifest.json", "execution_index.csv",
    "resource_usage.csv", "resource_summary.json", "concurrency_probe.json",
)


def report(verification, resource, probe):
    path = OUT/DELIVERABLES[0]
    source = path.read_text(encoding="utf-8")
    layouts = []
    for scheme,state in verification["layouts"].items():
        near = f"{state['L_total']:,}" if "L_total" in state else "—"
        alias = f"{state.get('cross_alias',0):,}" if "L_total" in state else "—"
        layouts.append(f"| {scheme} | {state['routes']:,} | {state['crossing_A']:,} | {near} | {alias} "
                       f"| {state['edges']:,} | {state['conditional_line_edges']:,} |")
    layouts.append("| 512_E0 | — | — | — | — | — | — |")
    fields = {
        "LAYOUT_TABLE":"\n".join(layouts),
        "PROP_ERROR":f"{verification['maxima']['nominal_telescoping_error']:.3g}",
        "SECONDS":f"{resource['foreground_seconds']:.2f}",
        "SERIAL":f"{probe['serial_seconds']:.3f}",
        "PARALLEL":f"{probe['parallel_seconds']:.3f}",
        "SAMPLES":str(resource["samples"]),
        "CPU_AVG":f"{resource['cpu_mean_percent']:.2f}",
        "CPU_MAX":f"{resource['cpu_peak_percent']:.1f}",
        "RAM":f"{resource['minimum_available_ram_bytes']/2**30:.2f}",
        "RSS":f"{resource['peak_combined_rss_bytes']/2**20:.1f}",
        "DISK":f"{resource['minimum_disk_free_bytes']/2**30:.2f}",
    }
    for field,value in fields.items():
        source = source.replace("{{"+field+"}}",value)
    source = source.replace("阶跃包层","阶跃折射率分布")
    source = source.replace("每个事件侧的低/高站位分别定义反向/正向出口的另一端。",
                            "各事件侧的正向从低站位入、高站位出，反向从高站位入、低站位出。")
    assert "{{" not in source
    temp = path.with_suffix(".tmp")
    temp.write_text(source,encoding="utf-8")
    temp.replace(path)


def handoff(verification, exports):
    return {
        "schema":"phase5_N_to_O/1.0","from_stage":"N","target_stage":"O",
        "target_stage_started":False,"scientific_status":"verified_scoped_partial_network",
        "input_key":verification["input_key"],"mode_and_material_contract":"../M_single_channel_budget/N_HANDOFF.json",
        "inputs":{
            "incoherent_algorithm":"multimode_power_transfer.py",
            "ordered_station_topology":"board_power_transfer_matrix.npz",
            "coverage":"network_validity_mask.npz","array_schema":"NETWORK_ARRAYS.md",
            "local_K_common_reference":"network_validation_cases/K_common_reference.csv",
            "local_L_isolated_engineering":"network_validation_cases/L_isolated_conditional_pairs.csv",
            "independent_checks":"N_verification.json",
        },
        "evidence_coverage":{
            "typed_routes":verification["physical_routes"],
            "published_physical_directional_mode_scenarios":exports["physical_rows"],
            "same_layer_events":verification["same_layer_crossings"],
            "near_intervals":verification["near_pair_intervals"],
            "exact_board_power_coefficients":0,"new_v2_admissions":0,
            "near_geometry_missing":["512_E0","512_E1","512_E2","512_E3"],
            "full_layout_alias":{"512_best":"512_E4"},
        },
        "minimum_O_inputs_needed":[
            "Complex mode amplitudes with reference planes, phase convention and comparable E/H flux normalization",
            "Directed input/output modal columns with local coordinates, polarization and reciprocal checks when applicable",
            "Phase accumulation, de-embedding and lead lengths for the same centerline and mode basis",
            "A validated joint scattering block must replace its constituent event supports",
            "Missing complex amplitudes remain unknown; power-only squareroot cannot supply a scattering phase",
        ],
        "Q_usage":{
            "available":["ordered geometric support","direction and route coverage masks",
                         "nominal path attenuation and M scoped A metrics","separate K/L engineering diagnostics",
                         "stress fixtures as declared model sensitivities"],
            "unavailable":["quantitative board crosstalk and its ranking","absolute receiver powers",
                           "reverse transfer inference","physical full-board loss budget","strict board bounds"],
        },
    }


def close():
    global_path = PHASE/"checkpoint.json"
    # The previous executor has already exited. The same lock protects release.
    with queue_lock():
        state = load(STATE)
        assert state["status"] in {"verified_outputs","verified_scoped_partial_network"}
        assert state["executor_pid"] is None and native_processes()==[]
        verification = load(OUT/"N_verification.json")
        assert state["input_key"] == verification["input_key"]
        stress = load(OUT/"network_validation_cases/G4_417_two_direction_mask_and_stress.json")
        assert len(stress["cases"]) == 2 and all(x["masked_receiver_power"] is None for x in stress["cases"])
        manifest = load(OUT/"source_manifest.json")
        for filename,digest in manifest["phase5_derived_sha256"].items():
            assert sha(PHASE/filename)==digest, filename
        for filename,digest in manifest["code_sha256"].items():
            assert sha(OUT/filename)==digest, filename
        for scheme,item in state["layouts"].items():
            assert item["sha256"]==sha(OUT/"shards"/"layouts"/(scheme+".npz")), scheme
        report(verification,load(OUT/"resource_summary.json"),load(OUT/"concurrency_probe.json"))
        write_json(OUT/"O_HANDOFF.json",handoff(verification,stress["published_export_checks"]))
        checks = {
            "main_executor_exited":True,"native_solver_pids":[],"O_started":False,
            "global_queue_lock_available_before_archive":True,
            "exports":stress["published_export_checks"],"real_station_order_both_directions":True,
            "exact_board_entries":0,"source_and_code_hashes_confirmed":True,"updated_utc":utc(),
        }
        write_json(OUT/"network_validation_cases"/"closeout_checks.json",checks)
        append_log("N","archived",state["input_key"],detail="independent export checks passed")
        sources = [*DELIVERABLES,
                   *(x.relative_to(OUT).as_posix() for x in sorted((OUT/"network_validation_cases").iterdir())
                     if x.is_file())]
        hashes = {name:sha(OUT/name) for name in sources}
        state.update(status="verified_scoped_partial_network",queue_status="foreground_batch_closed",
                     solver_pids=[],remaining=[],output_sha256=hashes,updated_utc=utc(),
                     exact_board_entries=0,v2_admitted_rows=0,source_commit=manifest["source_commit"])
        write_json(STATE,state)
        root = load(global_path)
        root["task_N"] = {
            "stage":"N","status":state["status"],"updated_utc":state["updated_utc"],
            "queue_status":state["queue_status"],"executor_pid":None,"native_launches":0,"solver_pids":[],
            "O_started":False,"routes":verification["physical_routes"],
            "absolute_board_entries":0,"v2_admitted_new_rows":0,
            "report":OUT.name+"/"+DELIVERABLES[0],"verification":OUT.name+"/N_verification.json",
            "handoff":OUT.name+"/O_HANDOFF.json","input_key":state["input_key"],
            "output_sha256":{n:hashes[n] for n in DELIVERABLES[:6]},
        }
        write_json(global_path,root)
    print(json.dumps({"stage":"N","closed":True,"queue_lock_released":True,"O_started":False,
                      "complete_board_elements":0,"hashed_outputs":len(hashes)}))


if __name__=="__main__":
    close()

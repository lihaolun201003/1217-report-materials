"""Verify evidence coverage, quantify comparisons and render an audit figure."""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import psutil

from analyze_e import HEIGHTS, csv_save
from native_e import ROOT, PHASE, checkpoint, read, save, sha

GAPS = (0,98,195,293,390)
ARTIFACTS = (
    "native_history_along_path.csv", "native_history_endpoints.csv",
    "native_field_centroids.csv", "native_odd_power_peaks.csv",
    "native_gap_along_path.csv", "native_gap_outputs.csv", "native_straight_mixed_beat.csv",
    "native_independent_endpoint_fit.csv", "source_hashes.json",
    "vector_straight_beat.csv", "straight_equivalent_arc_phase.csv", "vector_gap_diagnostic.csv",
    "vector_projection_coefficients.json", "planar_scalar_along_path.csv",
    "planar_scalar_replay_verification.json", "scalar_gap_controls.csv", "sbend_scalar_along_path.csv",
    "native_plan.json", "native_queue_summary.json", "mode_evolution_controls.png",
    "MODE_EVOLUTION_AND_RECOUPLING_REPORT.md", "F_HANDOFF.json", "frozen_endpoint_reference.json",
)


def records(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def data(name):
    return records(ROOT/(name+".csv"))


def f(rows, field):
    return np.array([float(r[field]) for r in rows])


def spread(rows, field):
    return float(np.ptp(f(rows,field)))


def plots(base, fine, scalar, vec):
    traces = [r for r in data("native_history_along_path") if r["case"]=="h50_archive_selected"]
    fig, ax = plt.subplots(1,3,figsize=(12,3.6),layout="constrained")
    fig.set_facecolor("white")
    s = f(traces,"s_um")/1000
    ax[0].plot(s,f(traces,"p_odd_plane")*100,color="#126c84",linewidth=1.6)
    ax[0].axvline(.96614573,color="#656c73",linestyle="--",linewidth=1)
    ax[0].set(title="Native H50 along path",xlabel="Centreline distance (mm)",ylabel="Bend-plane odd projection (%)")
    ax[1].plot(GAPS,f(fine,"fundamental_deembed_db"),"o-",color="#126c84",label="Native fine")
    ax[1].plot(GAPS,f(base,"fundamental_deembed_db"),"s--",color="#aa502f",label="Native base",markersize=4)
    ax[1].set(title="Fixed arcs, variable straight gap",xlabel="Gap (µm)",ylabel="Fundamental excess loss (dB)")
    ax[1].legend(frameon=False,fontsize=8)
    ax[2].plot(GAPS,100*f(scalar,"coherent_fund"),"o-",label="Coherent",color="#126c84")
    ax[2].plot(GAPS,100*f(scalar,"dephased_odd_only_fund"),"s--",label="Odd dephased",color="#aa502f",markersize=4)
    ax[2].plot(GAPS,100*f(scalar,"removed_odd_fund"),":",label="Odd removed",color="#4f5768")
    ax[2].set(title="Scalar odd-channel controls",xlabel="Gap (µm)",ylabel="Output fundamental power (%)")
    ax[2].legend(frameon=False,fontsize=8)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.grid(axis="y",alpha=.2)
    fig.savefig(ROOT/"mode_evolution_controls.png",dpi=240)
    plt.close(fig)


def verify():
    table = data("native_gap_outputs")
    series = [sorted([r for r in table if r["tier"]==level and r["launch"]=="0"],
                     key=lambda r:int(r["gap_um"])) for level in ("base","fine")]
    base,fine = series
    assert all(tuple(int(r["gap_um"]) for r in a)==GAPS for a in series)
    mix = data("native_straight_mixed_beat")
    assert len(mix)==2
    higher = [r for r in table if r["launch"]=="1"]
    assert len(higher)==2 and all(float(r["p_odd_input"])>.90 for r in higher)
    hist = data("native_history_endpoints")
    assert len(hist)==2*len(HEIGHTS)
    assert {float(r["height_um"]) for r in hist}==set(HEIGHTS)
    fcount = len(data("native_history_along_path"))
    assert fcount>20000
    replay = read(ROOT/"planar_scalar_replay_verification.json")
    assert len(replay)==2 and max(r["max_complex_component_error"] for r in replay)<2e-9
    assert len({r["height_um"] for r in data("sbend_scalar_along_path")})==7
    scalar_all = data("scalar_gap_controls")
    assert len(scalar_all)==19
    scalar = sorted([r for r in scalar_all if r["case"]=="R15_R15_H50" and r["launch"]=="fund"],
                    key=lambda r:int(r["gap_um"]))
    vec = [r for r in data("vector_gap_diagnostic") if r["sequence"]=="P15_S_M15" and r["launch"]=="F_x"]
    assert abs(spread(vec,"output_F_dephased"))<1e-10
    shifts = abs(f(base,"fundamental_deembed_db")-f(fine,"fundamental_deembed_db"))
    gd_shifts = abs(f(base,"projected_deembed_db")-f(fine,"projected_deembed_db"))
    ww_shifts = abs(f(base,"window_deembed_db")-f(fine,"window_deembed_db"))
    phase_d = [float(r["beat_from_Fx_um"]) for r in data("vector_straight_beat") if r["beat_from_Fx_um"]]
    assert len(phase_d)==4
    contrast = spread(fine,"fundamental_deembed_db")
    assert contrast>3*float(shifts.max())
    assert np.argmin(f(base,"fundamental_deembed_db"))==np.argmin(f(fine,"fundamental_deembed_db"))
    scalar_span = spread(scalar,"coherent_fund")
    deph_span = spread(scalar,"dephased_odd_only_fund")
    assert deph_span<scalar_span/3
    fit = [r for r in data("native_independent_endpoint_fit") if r["monitor_fund_fraction_of_retained"]]
    fit_error = abs(f(fit,"field_fund_fraction_of_retained")-f(fit,"monitor_fund_fraction_of_retained"))
    proof = []
    for a,b,c in zip(base,fine,scalar):
        assert a["gap_um"]==b["gap_um"]==c["gap_um"]
        d, = (r for r in vec if r["gap_um"]==a["gap_um"])
        proof.append(dict(gap_um=a["gap_um"],base_loss_db=a["fundamental_deembed_db"],
                          fine_loss_db=b["fundamental_deembed_db"],
                          fine_pfund=b["p_fund"],fine_podd=b["p_odd_plane"],
                          fine_projected_sum=b["projected_sum"],fine_window=b["window"],
                          scalar_coherent_fund=c["coherent_fund"],
                          scalar_dephased_fund=c["dephased_odd_only_fund"],
                          scalar_odd_removed_fund=c["removed_odd_fund"],
                          vector_bent_fund=d["output_F_coherent"],
                          vector_bent_fund_dephased=d["output_F_dephased"]))
    csv_save("gap_mechanism_comparison",proof)
    plots(base,fine,scalar,vec)

    execution = [r for r in records(PHASE/"execution_index.csv") if r["stage"]=="E"]
    resources = [r for r in records(PHASE/"resource_usage.csv") if r["stage"]=="E"]
    native = [r for r in resources if r["job"].startswith(("base_","fine_"))]
    scalar_samples = [r for r in resources if r not in native]
    launched = [r for r in execution if r["status"]=="started"]
    queue = read(ROOT/"native_queue_summary.json")
    plan = read(ROOT/"native_plan.json")
    assert queue["status"]=="finished" and len(queue["results"])==len(plan)==17
    assert not queue["solver_processes"] and queue["scheduler_pid"] is None

    native_ok = []
    for r in queue["results"]:
        work = ROOT/r["path"]
        marker = read(work.parent/"success.json")
        for file,digest in marker["hashes"].items():
            assert sha(work/file)==digest
        native_ok.append(r["key"])

    processes = [p.info for p in psutil.process_iter(["pid","name"])
                 if (p.info["name"] or "").lower() in {"bsimw32.exe","femsim.exe","fullwave.exe","fdtd.exe"}]
    assert not processes, processes
    output = dict(status="finished",scientific_status="verified_scalar_mechanism_with_partial_vector_support",
                  v2_released=0, historical_height_count=len(HEIGHTS), historical_profile_count=len(hist),
                  historical_monitor_count=fcount, native_completed=len(native_ok),
                  native_total_attempt_starts=len(launched), native_discarded_attempts=len(launched)-len(native_ok),
                  scalar_cases_completed=sum(r["status"]=="scalar_completed" for r in execution),
                  peak_native_concurrency=2, native_samples=len(native),
                  native_cpu_sample_mean=float(f(native,"host_cpu_percent").mean()),
                  native_cpu_sample_peak=float(f(native,"host_cpu_percent").max()),
                  native_min_available_gib=float(f(native,"host_available_bytes").min()/1024**3),
                  native_peak_process_rss_mib=float(f(native,"process_rss_bytes").max()/1024**2),
                  verified_end_solver_processes=processes, final_queue_rss_peak_bytes=queue["measured"]["rss_peak_bytes"],
                  scalar_resource_samples=len(scalar_samples),
                  scalar_cpu_sample_peak=float(f(scalar_samples,"host_cpu_percent").max()),
                  native_fund_gap_span_db=contrast,native_fund_base_fine_max_abs_db=float(shifts.max()),
                  native_projected_base_fine_max_abs_db=float(gd_shifts.max()),
                  native_window_base_fine_max_abs_db=float(ww_shifts.max()),
                  native_end_field_retained_fund_abs_delta_max=float(fit_error.max()),
                  vector_straight_beat_um=phase_d,
                  straight_mixed_beats_um=f(mix,"beat_um").tolist(),
                  scalar_beat_um=1.31/(replay[0]["straight_neff"][0]-replay[0]["straight_neff"][1]),
                  finite_gap_beat_fine_um=[float(r["gap_beat_um"]) for r in fine if r["gap_beat_um"]],
                  scalar_odd_dephasing_span_reduction=1-deph_span/scalar_span,
                  vector_redistribution_outputs_present=len(vec),
                  source_git_head="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3",
                  scheduler_pid=None, solver_processes=[])
    output["artifact_sha256"] = {n:sha(ROOT/n) for n in (*ARTIFACTS,"gap_mechanism_comparison.csv")}
    save(ROOT/"E_verification.json",output)
    checkpoint("finished",output | {"step":"E_complete", "verification_sha256":sha(ROOT/"E_verification.json")})
    print("Verified native and derived products through Task E.",flush=True)


if __name__=="__main__":
    verify()


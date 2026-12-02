"""Check completed Phase 5 F cases and generate the final report and handoff."""
from datetime import datetime
import json
import math
import msvcrt
import os
from pathlib import Path

import numpy as np
import psutil

import audit_f as audit
import queue_f as queue

ROOT, PHASE = queue.ROOT, queue.PHASE
e = queue.e
THRESHOLDS = (.005, .002)
REPORT = "S_BEND_DATABASE_EXTENSION_REPORT.md"


def fit_diagnostics():
    from analyze_e import endpoint_fit

    fits = []
    powers = {m["id"]: m for m in audit.table(ROOT/"off_grid_raw_power.csv")}
    for marker in sorted((ROOT/"native").glob("*/*/success.json")):
        case = marker.parent.parent.name
        j = e.read(marker)
        mode = powers[case]
        h = j["metadata"]["height_um"]
        fit = endpoint_fit(marker.parent / j["attempt"], case, 0 if j["metadata"]["straight"] else h)
        retained = float(mode["p_retained_3"])
        result = {}
        for label, column in (("fund", "p0"), ("odd", "p_odd_bend")):
            monitor = float(mode[column]) / retained
            result[f"monitor_{label}_fraction_of_retained"] = monitor
            result[f"delta_{label}_fraction"] = fit[f"field_{label}_fraction_of_retained"] - monitor
        fits.append(dict(fit, **result))
    audit.save_table("independent_endpoint_fit.csv", fits)
    return fits


def delta(first, second):
    metrics = ("lfund_db", "lguided3_db", "lwindow_db")
    return {metric: float(second[metric])-float(first[metric]) for metric in metrics}


def angular_delta(x, target):
    return (x - target + 180) % 360 - 180


def resource_intervals(ledger):
    starts = {}
    intervals = []
    for row in ledger:
        key = row["job"], row["attempt"]
        stamp = datetime.fromisoformat(row["utc"].replace("Z","+00:00"))
        if row["status"] == "started":
            starts[key] = stamp
        elif row["status"] in {"completed", "failed"} and key in starts:
            intervals.append((starts.pop(key), stamp))
    by_concurrency = {1: [], 2: []}
    for row in audit.table(PHASE/"resource_usage.csv"):
        if row["stage"] != "F" or not row["host_cpu_percent"]:
            continue
        stamp = datetime.fromisoformat(row["utc"].replace("Z","+00:00"))
        n = sum(start <= stamp < end for start, end in intervals)
        if n in by_concurrency:
            by_concurrency[n].append(float(row["host_cpu_percent"]))
    return {str(n): dict(samples=len(values), cpu_mean=float(np.mean(values)))
            for n, values in by_concurrency.items() if values}


def verify():
    audit.run()
    v = e.read(ROOT/"F_verification.json")
    summary = e.read(ROOT/"native_queue_summary.json")
    results = summary["results"]
    pairs = {x["bend_id"]: x for x in audit.table(ROOT/"off_grid_validation.csv")}
    fits = fit_diagnostics()
    metrics = summary["measured"]
    host_solver_pids = [p.info["pid"] for p in psutil.process_iter(["pid","name"])
                       if (p.info["name"] or "").lower() in {"bsimw32.exe","fullwave.exe","fsimw32.exe"}]
    if summary["scheduler_pid"] or summary["solver_processes"] or host_solver_pids:
        raise RuntimeError(f"Native solver queue cleanup incomplete: {host_solver_pids}")
    controls = {}
    if "base_plus_arc" in pairs and "fine_plus_arc" in pairs:
        controls["base_to_fine_signed_delta_db"] = delta(pairs["base_plus_arc"], pairs["fine_plus_arc"])
    if "base_plus_arc" in pairs and "base_minus_arc" in pairs:
        controls["plus_to_mirror_signed_delta_db"] = delta(pairs["base_plus_arc"], pairs["base_minus_arc"])
        powers = {x["id"]:x for x in audit.table(ROOT/"off_grid_raw_power.csv")}
        plus, minus = powers["base_plus_arc"], powers["base_minus_arc"]
        odd0 = float(plus["phase1_deg"])-float(plus["phase0_deg"])
        odd1 = float(minus["phase1_deg"])-float(minus["phase0_deg"])
        controls["mirror_relative_odd_phase_minus_180_deg"] = angular_delta(odd1-odd0, 180)
        controls["mirror_modal_loss_threshold_pass"] = all(
            abs(controls["plus_to_mirror_signed_delta_db"][key]) <= cap
            for key, cap in zip(("lfund_db","lguided3_db"),THRESHOLDS))
    metrics = dict(metrics, solver_processes=host_solver_pids)
    ledger_rows = [row for row in audit.table(PHASE/"execution_index.csv") if row["stage"] == "F"]
    metrics["by_concurrency"] = resource_intervals(ledger_rows)
    v.update(native_queue_status=summary["status"], native_attempts=sum(
                x["status"] == "started" for x in ledger_rows), controls=controls,
             native_resource_measurements=metrics, independent_projection=dict(
                 fits=len(fits), max_abs_fund_fraction_delta=max(
                     (abs(x["delta_fund_fraction"]) for x in fits), default=None)),
             shared_queue_lock_reacquired=True, source_git_head="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3")
    e.save(ROOT/"F_verification.json", v)
    return v, pairs, summary


def csv_report_rows(pairs):
    return "\n".join(
        "| " + " | ".join((name, p["grade"], f'{float(p["lfund_db"]):.5f}',
                             f'{float(p["lguided3_db"]):.5f}', f'{float(p["lwindow_db"]):.5f}',
                             f'{float(p["error_fund_db"]):+.5f}', f'{float(p["error_guided3_db"]):+.5f}')) + " |"
        for name, p in pairs.items())


def describe_controls(v):
    resources = v["native_resource_measurements"]
    lines = []
    for key, caption in (("base_to_fine_signed_delta_db", "H190 基础到加密联合配置"),
                         ("plus_to_mirror_signed_delta_db", "H190 基础配置上升到下降镜像")):
        group = v["controls"].get(key)
        if group:
            fund, guided, window = [group[x] for x in ("lfund_db", "lguided3_db", "lwindow_db")]
            lines.append(f"- {caption}的带符号差为基模 {fund:+.6f} dB、三模 {guided:+.6f} dB、"
                         f"窗口 {window:+.6f} dB。")
    if "mirror_relative_odd_phase_minus_180_deg" in v["controls"]:
        error = v["controls"]["mirror_relative_odd_phase_minus_180_deg"]
        lines.append(f"- 固定输出端口基底下，弯曲平面奇模相对基模的镜像相位翻转离 180° 的循环差为 {error:+.5f}°。")
    p = v["independent_projection"]
    if p["fits"]:
        lines.append(f"- 对 {p['fits']} 个 F 末端复场做独立最小二乘再投影，"
                     f"基模在三模保留功率中的占比与文件监测的最大绝对差为 {p['max_abs_fund_fraction_delta']:.3g}。"
                     "该核对以保留子空间为基准。")
    if resources["n_samples"]:
        lines.append(f"- 从一个原生算例扩至最多 {resources['peak_concurrency']} 个，每个求解进程使用两个线程。"
                     f"{resources['n_samples']} 个执行期进程采样中整机 CPU 平均 {resources['cpu_mean']:.1f}%，"
                     f"峰值 {resources['cpu_peak']:.1f}%，最低可用内存 {resources['mem_min_bytes']/e.GIB:.2f} GiB，"
                     f"最低磁盘剩余 {resources['disk_min_bytes']/e.GIB:.1f} GiB。采样包含单例时段及并行进程的各自采样。")
    parts = resources["by_concurrency"]
    if "2" in parts:
        lines.append(f"- 按实际重叠时段分组的双并发整机 CPU 平均为 {parts['2']['cpu_mean']:.1f}%。")
    return "\n".join(lines)


def output(v, pairs, summary):
    template = (ROOT / "report_template.md").read_text(encoding="utf-8")
    (ROOT/REPORT).write_text(template.replace("{{PAIR_ROWS}}", csv_report_rows(pairs))
                             .replace("{{CONTROL_ROWS}}", describe_controls(v))
                             .replace("{{ATTEMPTS}}", str(v["native_attempts"]))
                             .replace("{{NATIVE_VALID}}", str(v["native_F_valid_cases"]))
                             .replace("{{QUEUE_STATUS}}", summary["status"]), encoding="utf-8")
    handoff = {
        "stage":"F", "status":"finished" if summary["status"]=="finished" else "qualified_incomplete",
        "next_stage":"G", "next_stage_started":False, "report":REPORT, "verification":"F_verification.json",
        "v2_admitted_new_rows":0,
        "discrete_R15_heights_um":[50,100,150,200,250,300,350,400,450,700],
        "query_rule":"Exact magnitude and R15 tangent equal-and-opposite dual arc with matched straight fundamental launch under scalar mirror-symmetric local conditions.",
        "missing":"Nonmatching heights/radii/geometry and vector or arbitrary modal launch are unsupported. 512_E0 lacks physical Z. 512_best duplicates 512_E4.",
        "carry_to_G":[
            "Keep scalar S-bend matched-reference power, three-mode retained power, and window power distinct.",
            "The F BeamPROP values do not calibrate FullWAVE absolute power. Preserve G independent E/H flux, forward/backward projection and matched-port calibration.",
            "No new v2 elevation row. Keep nominal propagation on physical length once."
        ],
        "processes":[], "queue_lock_state":"reacquired_for_final_check_then_released",
        "native_queue_status":summary["status"]
    }
    e.save(ROOT/"G_HANDOFF.json", handoff)
    names = (REPORT, "G_HANDOFF.json", "F_verification.json", "coverage_matrix.csv",
             "frozen_A_raw_power.csv", "off_grid_raw_power.csv", "off_grid_validation.csv",
             "interpolation_leave_one_out.csv", "independent_endpoint_fit.csv", "native_plan.json",
             "native_queue_summary.json")
    queue.checkpoint(handoff["status"], summary["results"], step="F_complete", scheduler_pid=None,
                     solver_processes=[], measured=summary["measured"], new_release_rows=0,
                     artifact_sha256={n:e.sha(ROOT/n) for n in names if (ROOT/n).is_file()})
    print(json.dumps(v, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    with (PHASE/".phase5_queue.lock").open("r+b") as handle:
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            output(*verify())
        finally:
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)

"""Replay native pair evidence and publish a same-grid P1 checkpoint."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
from pathlib import Path

from p1_first_wave import NATIVE_ROOT
from p1_prep import (
    ANCHORS, HERE, P0_STUDY, audit_variant, decks_for, file_digest, matrix,
    optical_results, read_json, read_official_manifest, require, rs, verify_matrix,
)

CENTER_FIELDS = (
    "case_id", "series", "angle_deg", "grid_um", "source", "port", "distance_um", "scope",
    "status", "excess_il_db", "tail_delta_db", "xt_candidate_db", "conditional_xt_threshold_db",
    "native_input_overlap_min",
)


def replay_case(record, artifacts, roots, fingerprint):
    native = {}
    indexed = {}
    for role, item in record["variants"].items():
        source = item.get("evidence_root", item["source"])
        root = roots[source]
        data, timing = audit_variant(root, item, artifacts[role], fingerprint)
        local = root / item["evidence_path"]
        native[role] = (data, timing)
        execution = read_json(local / "execution.json")
        summaries = {key: execution.get(key) for key in (
            "return_code", "time_s", "mpi_ranks", "logical_cpu_affinity",
            "timed_out", "cancelled", "dispatch_headroom", "estimated_job_bytes")}
        indexed[role] = dict(source=source, evidence_path=item["evidence_path"],
                             input_sha256=item["input_sha256"], output_sha256=item["output_sha256"],
                             execution_sha256=file_digest(local / "execution.json"), execution=summaries,
                             resource_trace_sha256=file_digest(local / "resource_trace.json")
                             if (local / "resource_trace.json").is_file() else None, **timing)
    if set(native) != {"control", "pair"}:
        return indexed, [], False
    times = {(v[1]["time_step_ct_um"], v[1]["final_ct_um"]) for v in native.values()}
    observations = optical_results(native["pair"][0], native["control"][0])
    central = {r["scope"] for r in observations if r["port"] == "P2" and r["distance_um"] == 10.0
               and r["status"] == "relative_candidate"}
    matched = len(times) == 1 and central == {"fund", "guided_relative_only"}
    if matched and record.get("observables") is not None:
        require(observations == record["observables"], "P1 result does not match independent native replay")
    return indexed, observations, matched


def archive(args):
    lock = read_json(HERE / "p1_config_lock.json")
    p0 = read_official_manifest(lock, args.p0_manifest)
    fingerprint = lock["input_fingerprint"]
    anchor_records = {r["case_id"]: r for r in p0["cases"]}
    anchor_roots = {"new_native": args.p0_native / "runs", "cpu_benchmark": args.p0_native / "cpu_benchmark",
                    "strict_history": args.history / "02_fullwave_convergence"}
    p1_roots = dict(anchor_roots, new_native=NATIVE_ROOT / "runs", cpu_benchmark=NATIVE_ROOT / "cpu_benchmark")
    plan = matrix()
    verify_matrix(plan)
    statuses, results, ledger, rejected = Counter(), [], [], []
    manifest_hash = file_digest(args.p0_manifest)
    queue_path = NATIVE_ROOT / "queue_state.json"
    queue = read_json(queue_path) if queue_path.is_file() else {}
    for row in plan:
        cid = row["case_id"]
        anchor = Decimal(row["angle_deg"]) in ANCHORS
        state = NATIVE_ROOT / "state" / (cid + ".json")
        record = anchor_records.get(cid) if anchor else read_json(state) if state.is_file() else None
        entry = {k: row[k] for k in ("case_id", "angle_deg", "grid_um", "series", "stage", "wave")}
        entry.update(status="pending", source="none")
        if record:
            entry.update(native_status=record["status"], source="P0_reuse" if anchor else "P1_native")
            entry["status"] = record["status"]
            _, artifacts = decks_for(row, fingerprint)
            try:
                require(anchor or (record.get("series", row["series"]) == row["series"]
                                   and record.get("p0_evidence_manifest_sha256", manifest_hash) == manifest_hash),
                        "P1 case belongs to a different configuration or series")
                variants, observations, matched = replay_case(
                    record, artifacts, anchor_roots if anchor else p1_roots, fingerprint)
                entry["variants"] = variants
                if not anchor and record.get("attempt_history"):
                    entry["attempts"] = record["attempt_history"]
                if matched and record["status"] in {"new_native", "strict_history", "mixed_native_strict_history"}:
                    entry["status"] = "p0_reuse_verified" if anchor else "p1_matched_verified"
                    results.extend(dict(case_id=cid, series=row["series"], angle_deg=row["angle_deg"],
                                        grid_um=row["grid_um"], source=entry["source"], **observation)
                                   for observation in observations if observation["distance_um"] == 10.0)
                elif anchor:
                    raise ValueError("P0 anchor did not pass the complete matched-pair gate")
                elif record["status"] == "running" and len(variants) == 1:
                    entry["status"] = "p1_running_second_variant"
            except (ValueError, OSError, KeyError, StopIteration, IndexError) as error:
                entry.update(status="evidence_rejected", reason=str(error))
                rejected.append(cid)
        if cid in queue:
            entry["dispatch"] = queue[cid]
            if entry["status"] == "pending" and queue[cid]["status"] == "resource_deferred":
                entry["status"] = "resource_deferred"
        statuses[entry["status"]] += 1
        ledger.append(entry)
    results.sort(key=lambda r: (Decimal(r["grid_um"]), Decimal(r["angle_deg"]), r["port"], r["scope"]))
    rs.write_json(HERE / "p1_native_checkpoint.json",
                  dict(phase="P1", p0_commit=lock["p0_commit"], p0_manifest_sha256=manifest_hash,
                       target_cases=len(plan), status_counts=dict(statuses), cases=ledger))
    with (HERE / "p1_same_grid_center_observables.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=CENTER_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    write_handoff(ledger, statuses)
    print(dict(statuses))
    return int(bool(rejected))


def write_handoff(ledger, statuses):
    verified = {"p0_reuse_verified", "p1_matched_verified"}
    groups = {}
    for row in ledger:
        if row["wave"] <= 2:
            groups.setdefault(row["grid_um"], []).append(row)
    complete_base = all(all(r["status"] in verified for r in group) for group in groups.values())
    fully_verified = all(r["status"] in verified for r in ledger)
    progress = "P1_COMPLETE" if fully_verified else "P1_BASE_VERIFIED_REFINEMENT_PENDING" if complete_base else "P1_IN_PROGRESS"
    lines = [
        "# P1 同网格角度扫描交接", "",
        f"状态 **{progress}**。P1 新原生完整配对通过复验 **{statuses['p1_matched_verified']}** 组，"
        f"严格复用 P0 **{statuses['p0_reuse_verified']}** 组。计划包含 {len(ledger)} 组及条件加密。"
        "60° 邻域峰值归类保留 C 类。", "",
        "| 网格 μm | 2.5° 基础节点已核验 / 目标 | 其中新 P1 配对 |",
        "|---:|---:|---:|",
    ]
    for grid, rows in groups.items():
        coverage = sum(r["status"] in verified for r in rows)
        new = sum(r["status"] == "p1_matched_verified" for r in rows)
        lines.append(f"| {grid} | {coverage} / {len(rows)} | {new} |")
    lines.extend(["", "## 证据和续跑", "",
                  "每档网格使用同一配置及 10 μm 中心直通口径。未测节点保留空位，禁止跨网格拼接。"
                  "六模结果只用于匹配直参考的相对附加损耗，串扰低于条件分辨线时保留阈值。"
                  "P3/P4 应以已核验节点及各自原生证据为起点，"
                  "并分别验证时间、端口、边界和网格方向。", "",
                  "- [原生证据索引与全部队列状态](p1_native_checkpoint.json)",
                  "- [各网格中心端口观测表](p1_same_grid_center_observables.csv)",
                  "- [配置锁与资源门槛](p1_config_lock.json)",
                  "- [交接后的派发及复验接口](P1_PREP_HANDOFF.md)", ""])
    outstanding = [r for r in ledger if r["status"] not in verified]
    active = [r for r in outstanding if r["status"] != "pending"]
    if outstanding:
        lines.append(f"仍需处理 {len(outstanding)} 组。下一个计划缺点为 `{outstanding[0]['case_id']}`。")
        if active:
            lines.append("已有尝试的待处理状态见证据索引，恢复时先复验原生成功标记和变体指纹。")
    (HERE / "P1_HANDOFF.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p0-manifest", type=Path, default=P0_STUDY / "simulation_manifest.json")
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    return archive(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())

"""Seal the manually paused Phase 3 state. This script launches no solvers."""
from collections import Counter
import csv
from pathlib import Path
import re
import json

from run_rsoft import ROOT, write_json
from summarize import csv_table

snapshot = ROOT/"logs"/"pause_process_snapshot.json"
state = json.loads(snapshot.read_text(encoding="utf-8"))
keys=("Name", "ProcessId", "ParentProcessId", "CreationDate", "CommandLine")
for group in ("schedulers","solvers"):
    state[group] = [{key: item.get(key) for key in keys} for item in state[group]]
write_json(snapshot,state)

queue = {}
expression = re.compile(r"""scripts[/\\](phase3_runs|convergence_runs)\.py['"]?\s+((?:fw |--)[^;\r\n"]*)""")
for process in state["schedulers"]:
    for m in expression.finditer(process.get("CommandLine") or ""):
        args = m[2].strip()
        replay = f"python scripts/{m[1]}.py {args}"
        item = queue.setdefault(replay, {"command":replay,"pids":[],"was_dispatching":False})
        item["pids"].append(process["ProcessId"])
        item["was_dispatching"] |= process["Name"]=="python.exe"

active=[]
counts=Counter()
completed=[]
for path in sorted(ROOT.glob("*/*/*/attempt-*/execution.json")):
    record=json.loads(path.read_text(encoding="utf-8"))
    rel=path.relative_to(ROOT).as_posix()
    if "success" not in record:
        record.update(status="INTERRUPTED",success=False,cancelled=True,
                      cancellation_reason="User requested immediate pause due to CPU load",
                      interrupted_at=state["timestamp"])
        write_json(path,record)
        write_json(path.with_name("INTERRUPTED.json"),
                   {"status":"INTERRUPTED","timestamp":state["timestamp"],"execution_record":rel,
                    "raw_outputs":"kept locally; incomplete and excluded from reductions"})
    if record.get("status")=="INTERRUPTED":
        active.append({"record":rel,"case":path.parents[2].name,"command":record["command"],
                       "parameters":record["parameters"]})
        counts["INTERRUPTED"]+=1
    elif record.get("success"):
        completed.append({"execution_record":rel,"case":path.parents[2].name,"elapsed_s":record.get("time_s"),
                          "input_sha256":record["parameters"]["input_sha256"]})
        counts["SUCCESS"]+=1
    else:
        counts["FAILED"]+=1

csv_table(ROOT/"logs"/"completed_at_pause.csv",completed)
commands = list(queue.values())
write_json(ROOT/"logs"/"pause_checkpoint.json", {
    "state":"PAUSED","automatic_resume":False,"timestamp":state["timestamp"],
    "post_stop_cpu_percent_sample_2s":7.2,"project_processes_remaining_after_stop":0,
    "counts":dict(counts),"interrupted_attempts":active,
    "pending_and_interrupted_batch_replay_commands":commands,
    "replay_policy":"Commands are inert text. Some batches contain successful members. Ordinary solver runs reuse intact matching caches. A new solver version changes the binary cache key."})
names="\n".join("- "+r["case"] for r in active)
(ROOT/"PAUSE_STATUS.md").write_text(f"""# RSoft Phase 3 暂停状态

已停止本项目的调度、重试和等待队列。停机后未发现本项目的求解器或 MPI 进程，2 秒整机 CPU 采样为 7.2%。

已完成 {counts['SUCCESS']} 次原生执行，另有 {counts['FAILED']} 次早期失败和 {counts['INTERRUPTED']} 次本次中断。完成索引见 [completed_at_pause.csv](logs/completed_at_pause.csv)。中断算例保留原始工程、日志和本地中间数据。中断输出未用于规约。

## 中断算例

{names}

## 手动恢复

收到下一步指令后，在实验目录确认 RSoft 版本和安装路径，再运行以下命令解除启动锁，并从 [pause_checkpoint.json](logs/pause_checkpoint.json) 选取单条所需命令。

    Remove-Item -LiteralPath ./PAUSED

例如，恢复本次中断的 90° 终止时间对照：

    python scripts/phase3_runs.py fw --angles 90 --grid .12 --ports 10 --half --modal --stop 150

待执行和中断批次均为文本记录。相同求解器版本和输入下，匹配缓存直接复用。升级版本后仍可使用已完成的数据，由于求解器二进制哈希发生变化，跨版本对照需按所选算例复核。中断算例从原工程重新求解，未验证可从临时场文件接续时间推进。
""",encoding="utf-8",newline="\n")
print(dict(counts),f"{len(commands)} replay batches")


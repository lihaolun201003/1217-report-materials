"""Task E schedule entry point for native work and resumable derived cases."""
import argparse
import msvcrt
import os
from pathlib import Path
import runpy

from native_e import ROOT, PHASE, SIGNAL, checkpoint, read, request, run


def derived():
    lock = PHASE / ".phase5_queue.lock"
    with lock.open("a+b") as handle:
        if handle.tell() == 0:
            handle.write(b"\0")
            handle.flush()
        handle.seek(0)
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        prior = read(PHASE/"checkpoint.json").get("task_E", {})
        try:
            if request():
                return
            checkpoint("running", prior | {"status":"running","step":"derived","scheduler_pid":os.getpid()})
            for script in ("analyze_e.py","scalar_e.py","verify_e.py"):
                if request():
                    break
                runpy.run_path(str(ROOT/script),run_name="__main__")
        finally:
            checkpoint_data = read(PHASE/"checkpoint.json").get("task_E",{})
            if checkpoint_data.get("scheduler_pid")==os.getpid():
                state = request() or "incomplete"
                checkpoint(state,checkpoint_data | {"status":state,"scheduler_pid":None})
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("scope",choices=("all","native","derived"))
    parser.add_argument("--resume",action="store_true")
    args=parser.parse_args()
    if args.resume:
        SIGNAL.unlink(missing_ok=True)
    if args.scope in {"all","native"}:
        run()
    if args.scope in {"all","derived"} and (ROOT/"native_queue_summary.json").exists():
        if read(ROOT/"native_queue_summary.json")["status"]=="finished":
            derived()


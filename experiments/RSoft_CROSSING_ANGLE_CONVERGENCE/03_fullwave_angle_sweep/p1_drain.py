"""Stop the active P1 queue at the next worker entry before native launch."""

from pathlib import Path
import msvcrt
import os

import psutil

from p1_scope import CONTROL, P1_NATIVE, native_processes, now, read, write


def stop_at_boundary(case, request_path):
    record = read(request_path)
    parent = psutil.Process(os.getppid())
    if parent.pid != record["coordinator_pid"] or parent.create_time() != record["coordinator_created"]:
        raise ValueError("Drain request belongs to a different coordinator")
    pause = P1_NATIVE / "PAUSED"
    with (P1_NATIVE / "p1.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            if native_processes():
                raise ValueError("Drain boundary has an active solver; no pause marker was written")
            if not pause.exists():
                with pause.open("x", encoding="utf-8") as stream:
                    stream.write("Coordinator shutdown at idle boundary. Native authorization withdrawn.\\n")
            write(CONTROL / "drain_boundary.json", dict(timestamp_utc=now(), coordinator_pid=parent.pid,
                blocked_case=case, native_at_boundary=[], pause_marker=str(pause), status="no_new_native_launch"))
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
    print(f"{case}: cancelled before all native work at user-directed boundary", flush=True)
    return 75

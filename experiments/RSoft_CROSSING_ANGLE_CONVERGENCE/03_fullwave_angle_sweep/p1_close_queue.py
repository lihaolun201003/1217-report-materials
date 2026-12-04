"""Close the already drained P1 coordinator without signalling other processes."""

import argparse
import ctypes
from ctypes import wintypes
import os
from pathlib import Path
import time

import psutil

from p1_closeout import lock_held
from p1_scope import CONTROL, HERE, P1_NATIVE, native_processes, now, read, write

LOCKS = {
    "global_coordinator": CONTROL / "native_coordinator.lock",
    "p1_queue": P1_NATIVE / "queue.lock",
    "p1_native": P1_NATIVE / "p1.lock",
}
REQUEST = CONTROL / "coordinator_orderly_exit_requested.json"
PROOF = CONTROL / "coordinator_orderly_exit_proof.json"


def locks():
    return {name: lock_held(path) for name, path in LOCKS.items()}


def owned_processes():
    scripts = {"p1_dispatch.py", "p1_batch.py", "p1_first_wave.py"}
    result = []
    for proc in psutil.process_iter(["name", "cmdline", "create_time"]):
        cmd = proc.info["cmdline"] or []
        if not (proc.info["name"] or "").casefold().startswith("python"):
            continue
        for arg in cmd:
            script = Path(arg)
            if script.name.casefold() not in scripts:
                continue
            if script.is_absolute():
                path = script
            else:
                try:
                    path = Path(proc.cwd()) / script
                except (psutil.AccessDenied, psutil.NoSuchProcess):
                    continue
            if path.resolve().parent == HERE:
                result.append(dict(pid=proc.pid, created=proc.info["create_time"], script=script.name))
                break
    return result


def service_identity():
    names = {"smpd.exe", "rslmd.exe", "rslmgrd.exe", "lmgrd.exe", "snpslmd.exe"}
    p1_pids = {p["pid"] for p in owned_processes()}
    return sorted((p.info["name"].casefold(), p.pid, p.info["create_time"])
                  for p in psutil.process_iter(["name", "create_time"])
                  if (p.info["name"] or "").casefold() in names and p.ppid() not in p1_pids)


def console_api():
    api = ctypes.WinDLL("kernel32", use_last_error=True)
    api.AttachConsole.argtypes = [wintypes.DWORD]
    api.AttachConsole.restype = wintypes.BOOL
    api.FreeConsole.restype = wintypes.BOOL
    api.GetConsoleProcessList.argtypes = [ctypes.POINTER(wintypes.DWORD), wintypes.DWORD]
    api.GetConsoleProcessList.restype = wintypes.DWORD
    api.SetConsoleCtrlHandler.argtypes = [ctypes.c_void_p, wintypes.BOOL]
    api.SetConsoleCtrlHandler.restype = wintypes.BOOL
    api.GenerateConsoleCtrlEvent.argtypes = [wintypes.DWORD, wintypes.DWORD]
    api.GenerateConsoleCtrlEvent.restype = wintypes.BOOL
    return api


def proof_snapshot():
    return dict(timestamp_utc=now(), native_processes=native_processes(),
                p1_processes=owned_processes(), locks=locks(), shared_services=service_identity())


def idle_owner():
    boundary = read(CONTROL / "drain_boundary.json", {})
    drain = read(P1_NATIVE / "coordinator_drain_requested.json", {})
    if (boundary.get("status") != "no_new_native_launch" or boundary.get("native_at_boundary")
            or not (P1_NATIVE / "PAUSED").is_file()):
        raise ValueError("The verified drain and persistent launch inhibit are required")
    completed = read(CONTROL / "attempts.json", {})
    blocked = completed.get("P1:" + boundary["blocked_case"], {})
    if blocked.get("returncode") != 75 or not blocked.get("archive_status"):
        raise ValueError("The last prelaunch interception has not finished archiving")
    before = proof_snapshot()
    owner = before["p1_processes"]
    if (before["native_processes"] or before["locks"] !=
            {"global_coordinator": True, "p1_queue": True, "p1_native": False}
            or len(owner) != 1 or owner[0]["script"] != "p1_dispatch.py"):
        raise ValueError("No exclusive, verifiably idle P1 coordinator was found")
    proc = psutil.Process(owner[0]["pid"])
    if (proc.pid != boundary["coordinator_pid"] or proc.pid != drain["coordinator_pid"]
            or proc.create_time() != drain["coordinator_created"] or "--watch" not in proc.cmdline()):
        raise ValueError("The process no longer matches the drain owner")
    descendants = proc.children(recursive=True)
    if any(x.name().casefold() != "conhost.exe" for x in descendants):
        raise ValueError("The coordinator still has workers or non-console children")
    return proc, before, boundary


def request_console_exit():
    proc, before, boundary = idle_owner()
    previous = read(REQUEST, {})
    if previous.get("method") == "private_console_ctrl_c":
        raise ValueError("An orderly exit already requested. Verify its outcome before repeating.")
    log = CONTROL / "coordinator-20261204-031149.err.log"
    initial_log_bytes = log.stat().st_size if log.is_file() else 0
    api = console_api()
    api.FreeConsole()
    if not api.AttachConsole(proc.pid):
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        members = (wintypes.DWORD * 64)()
        count = api.GetConsoleProcessList(members, len(members))
        if count != 2 or set(members[:count]) != {os.getpid(), proc.pid}:
            raise ValueError("The coordinator does not have a private console")
        if not api.SetConsoleCtrlHandler(None, True):
            raise ctypes.WinError(ctypes.get_last_error())
        confirmed, _, _ = idle_owner()
        if confirmed.pid != proc.pid or confirmed.create_time() != proc.create_time():
            raise ValueError("Coordinator identity changed before the exit request")
        write(REQUEST, dict(timestamp_utc=now(), method="private_console_ctrl_c", pid=proc.pid,
                            proc_created=proc.create_time(), console_pids=list(members[:count]),
                            last_error_log_offset=initial_log_bytes, before=before, boundary=boundary))
        count = api.GetConsoleProcessList(members, len(members))
        if count != 2 or set(members[:count]) != {os.getpid(), proc.pid}:
            raise ValueError("Console membership changed; no exit signal was sent")
        if not api.GenerateConsoleCtrlEvent(0, 0):
            raise ctypes.WinError(ctypes.get_last_error())
        # Detaching immediately could race with console delivery.
        time.sleep(1)
    finally:
        api.FreeConsole()
    print(f"Console interrupt requested for the verified idle P1 coordinator {proc.pid}", flush=True)


def verify_exit():
    request = read(REQUEST)
    if not request:
        raise ValueError("Missing orderly exit request")
    try:
        proc = psutil.Process(request["pid"])
        if proc.create_time() == request["proc_created"]:
            try:
                proc.wait(timeout=30)
            except psutil.TimeoutExpired:
                print("Coordinator has not yet left its bounded wait", flush=True)
                return 2
    except psutil.NoSuchProcess:
        pass
    after = proof_snapshot()
    if after["native_processes"] or after["p1_processes"] or any(after["locks"].values()):
        raise ValueError("P1 processes or active locks remain")
    before = request["before"]
    if [tuple(x) for x in before["shared_services"]] != after["shared_services"]:
        raise ValueError("Shared MPI/licensing service processes changed during the check")
    log = CONTROL / "coordinator-20261204-031149.err.log"
    excerpt = ""
    if log.is_file():
        with log.open("rb") as stream:
            stream.seek(request["last_error_log_offset"])
            excerpt = stream.read(16000).decode("utf-8",errors="replace")
    write(PROOF, dict(method=request["method"], request_utc=request["timestamp_utc"], verified_utc=now(),
        coordinator_pid=request["pid"], before=before, after=after,
        python_interrupt_seen="KeyboardInterrupt" in excerpt,
        python_exit_evidence=excerpt.splitlines()[-12:],
        no_new_native=True, persistent_pause=(P1_NATIVE/"PAUSED").exists()))
    print(f"P1 exited and all locks are free. Proof: {PROOF}", flush=True)
    return 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("probe","request","verify"))
    args=parser.parse_args()
    if args.action=="request":
        request_console_exit()
    elif args.action=="verify":
        return verify_exit()
    else:
        proc, before, _ = idle_owner()
        print(f"Idle coordinator {proc.pid}. Locks: {before['locks']}", flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())

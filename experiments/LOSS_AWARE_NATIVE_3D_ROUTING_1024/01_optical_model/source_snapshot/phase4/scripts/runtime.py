"""Shared frozen inputs and Phase 4 admission policy."""
from contextlib import contextmanager
from pathlib import Path
import sys
import time

import psutil

ROOT = Path(__file__).resolve().parents[1]
P3 = ROOT.parent / "RSoft_OPTICAL_VALIDATION_PHASE3"
sys.path.insert(1, str(P3 / "scripts"))
import windows_budget


class Budget:
    MIB = 2**20
    check_pause = staticmethod(windows_budget.check_pause)
    launch = staticmethod(windows_budget.launch)
    sample = staticmethod(windows_budget.sample)

    @staticmethod
    @contextmanager
    def dispatch_slot(root, solver):
        with windows_budget.dispatch_slot(root, "phase4_shared"):
            yield

    @staticmethod
    def await_headroom(root, estimated_bytes, solver):
        deadline = time.monotonic() + 150
        while True:
            windows_budget.check_pause(root)
            cpu = psutil.cpu_percent(interval=2)
            mem = psutil.virtual_memory()
            forecast = mem.percent + 100 * estimated_bytes / mem.total
            running = any((p.info["name"] or "").lower() in
                          {"fullwave.exe", "fwmpirun.exe", "bsimw32.exe", "femsim.exe"}
                          for p in psutil.process_iter(["name"]))
            sample = dict(cpu_percent=cpu, memory_percent=mem.percent, available_bytes=mem.available,
                          estimated_post_launch_memory_percent=forecast, other_solver_running=running)
            if forecast <= 75 and cpu < 85 and not running:
                return sample
            if time.monotonic() >= deadline:
                raise TimeoutError(str(sample))
            time.sleep(5)


budget = Budget()

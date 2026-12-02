"""Independent synthetic tests for the Q foreground scheduler."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

PHASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PHASE / "scripts"))
from q_scheduler import Job, Queue, queue_lock


WORKER = """\
from pathlib import Path
import sys
import time

kind = sys.argv[1]
output = Path(sys.argv[2])
if kind == 'fail':
    raise SystemExit(3)
if kind in ('pause', 'stop'):
    Path('ready').write_text(kind)
    time.sleep(2 if kind == 'pause' else 30)
(output / 'summary.txt').write_text(Path('source.txt').read_text())
"""


class SchedulerTest(unittest.TestCase):
    def setUp(self):
        sandbox = tempfile.TemporaryDirectory()
        self.addCleanup(sandbox.cleanup)
        self.phase = Path(sandbox.name) / "experiments" / "phase5_fixture"
        self.phase.mkdir(parents=True)
        (self.phase / "fixture_worker.py").write_text(WORKER, encoding="utf-8")
        (self.phase / "source.txt").write_text("original", encoding="utf-8")
        (self.phase / "checkpoint.json").write_text('{"task_A": {"status": "first", "status": "historical"}}',
                                                   encoding="utf-8")
        guard = patch.object(Queue, "headroom", return_value=True)
        self.addCleanup(guard.stop)
        guard.start()

    def queue(self, *kinds):
        jobs = tuple(Job(f"fixture_{index}", ("fixture_worker.py", kind, "{output}"),
                         inputs=("fixture_worker.py", "source.txt"),
                         outputs=("summary.txt",), timeout_s=15)
                     for index, kind in enumerate(kinds))
        return Queue(self.phase, jobs)

    @staticmethod
    def execution_rows(queue):
        with (queue.runtime / "execution_index.csv").open(encoding="utf-8", newline="") as source:
            return list(csv.DictReader(source))

    def wait_until_worker_ready(self, thread):
        deadline = time.monotonic() + 10
        while thread.is_alive() and not (self.phase / "ready").is_file():
            if time.monotonic() >= deadline:
                self.fail("Fixture worker did not signal readiness")
            time.sleep(.05)
        self.assertTrue(thread.is_alive())

    def test_cache_integrity_and_changed_inputs(self):
        queue = self.queue("success")
        self.assertEqual(queue.execute("run", "all"), 0)
        output = self.phase / "board_results/summary.txt"
        self.assertEqual(output.read_text(), "original")
        self.assertEqual(queue.execute("run", "all"), 0)
        self.assertEqual(self.execution_rows(queue)[-1]["status"], "cache_hit")
        output.write_text("damaged")
        self.assertEqual(queue.execute("run", "all"), 0)
        self.assertEqual(output.read_text(), "original")
        self.assertEqual(self.execution_rows(queue)[-1]["status"], "completed")
        (self.phase / "source.txt").write_text("changed")
        self.assertEqual(queue.execute("run", "all"), 0)
        self.assertEqual(output.read_text(), "changed")
        self.assertEqual(len({row["input_key"] for row in self.execution_rows(queue)}), 2)
        latest_key = self.execution_rows(queue)[-1]["input_key"]
        cache = queue.runtime / "attempts" / "fixture_0" / latest_key
        (cache / "success.json").write_text("broken JSON")
        self.assertEqual(queue.execute("run", "all"), 0)
        self.assertTrue(list(cache.glob("invalid-success-*.json")))
        self.assertEqual(self.execution_rows(queue)[-3]["status"], "cache_rejected")
        state = json.loads(queue.global_checkpoint.read_text())
        self.assertEqual(state["task_A"]["status"], "historical")
        self.assertIn(b'"status": "first", "status": "historical"', queue.global_checkpoint.read_bytes())
        self.assertIsNone(state["task_Q"]["operational"]["scheduler_pid"])
        self.assertEqual(queue.status()["global_queue_lock"], "free")

    def test_single_global_lock(self):
        queue = self.queue("success")
        with queue_lock(queue.lock):
            with self.assertRaises(OSError), queue_lock(queue.lock, read_only=True):
                self.fail("Second lock acquisition succeeded")
        self.assertEqual(queue.status()["global_queue_lock"], "free")

    def test_retry_budget_applies_across_invocations(self):
        queue = self.queue("fail")
        self.assertEqual(queue.execute("run", "all"), 1)
        self.assertEqual(queue.execute("resume", "all"), 1)
        rows = self.execution_rows(queue)
        self.assertEqual(sum(row["status"] == "started" for row in rows), 2)
        self.assertEqual(sum(row["status"] == "retry_exhausted" for row in rows), 2)
        self.assertEqual(queue.status()["global_queue_lock"], "free")

    def test_pause_at_boundary_and_resume_from_completed_shard(self):
        queue = self.queue("pause", "success")
        results = []
        thread = threading.Thread(target=lambda: results.append(queue.execute("run", "all")))
        thread.start()
        try:
            self.wait_until_worker_ready(thread)
            queue.request("pause")
        finally:
            thread.join(20)
        self.assertEqual(results, [75])
        self.assertEqual(queue.status()["checkpoint"]["status"], "paused")
        self.assertEqual([row["job"] for row in self.execution_rows(queue) if row["status"] == "started"],
                         ["fixture_0"])
        self.assertEqual(queue.execute("resume", "all"), 0)
        rows = self.execution_rows(queue)
        self.assertTrue(any(row["job"] == "fixture_0" and row["status"] == "cache_hit" for row in rows))
        self.assertTrue(any(row["job"] == "fixture_1" and row["status"] == "completed" for row in rows))

    def test_stop_terminates_only_owned_worker_and_unlocks(self):
        queue = self.queue("stop")
        results = []
        thread = threading.Thread(target=lambda: results.append(queue.execute("run", "all")))
        thread.start()
        try:
            self.wait_until_worker_ready(thread)
            queue.request("stop")
        finally:
            thread.join(20)
        self.assertEqual(results, [75])
        self.assertEqual(queue.status()["checkpoint"]["status"], "stopped")
        self.assertEqual(queue.status()["global_queue_lock"], "free")
        self.assertFalse((self.phase / "board_results/summary.txt").exists())
        self.assertEqual(self.execution_rows(queue)[-1]["status"], "interrupted")

    def test_resource_deferral_does_not_start_or_consume_attempts(self):
        queue = self.queue("success")
        with patch.object(Queue, "headroom", return_value=False):
            self.assertEqual(queue.execute("run", "all"), 75)
        self.assertEqual(self.execution_rows(queue)[0]["status"], "resources_deferred")
        self.assertEqual(queue.execute("resume", "all"), 0)
        self.assertEqual(sum(row["status"] == "started" for row in self.execution_rows(queue)), 1)


if __name__ == "__main__":
    unittest.main()

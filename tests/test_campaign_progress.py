"""Presentation tests: no Garfield transport or production manifest is used."""
from concurrent.futures import wait as real_wait
from contextlib import ExitStack, redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import patch

from scripts.campaign_progress import (ProgressLedger, ProgressDisplay, SeedRows,
                                       WorkerDetails, display_mode)
from scripts import run_particle_batches as runner


def task(event, case, n=1, accepted=None, attempts=()):
    return dict(start_event=event, events=n, case=case, accepted_run=accepted,
                attempts=list(attempts))


class TerminalProgressTests(unittest.TestCase):
    def test_task_and_event_counts_distinct(self):
        tasks = [task(1, "A", 2, "a"), task(1, "B", 2, "b"), task(1, "AB", 2),
                 task(3, "A"), task(3, "B"), task(3, "AB")]
        pick = tasks[2:]
        ledger = ProgressLedger({"tasks": tasks, "events": 3, "start_event":1}, pick, through_event=2)
        d = ledger.snapshot()
        self.assertEqual((d["accepted"], d["planned"], d["common_events"]), (2, 6, 0))
        self.assertEqual(d["case_tasks"], {"A": 1, "B": 1, "AB": 0})
        self.assertEqual(d["case_events"], {"A": 2, "B": 2, "AB": 0})
        ledger.started(tasks[2], {"run_id": "ab", "timeout_s": 30})
        self.assertEqual(ledger.snapshot()["running"], 1)
        ledger.finished(tasks[2], "completed")
        self.assertEqual(ledger.snapshot()["common_events"], 2)
        self.assertEqual((ledger.snapshot()["range_common"],ledger.snapshot()["range_target"]),(2,2))
        ledger.started(tasks[3], {"run_id": "a3", "timeout_s": 30})
        ledger.finished(tasks[3], "failed")
        ledger.skipped(tasks[4])
        d = ledger.snapshot()
        self.assertEqual((d["finished"], d["succeeded"], d["failed"], d["skipped"]), (2, 1, 1, 1))
        self.assertEqual((d["waiting"], d["running"], d["accepted"], d["common_events"]), (1, 0, 3, 2))
        self.assertEqual(d["unaccepted_errors"], 1)

    def test_display_modes_and_final_counts(self):
        class TTY(io.StringIO):
            def isatty(self): return True
        self.assertEqual(display_mode("auto", TTY()), "bar")
        self.assertEqual(display_mode("auto", io.StringIO()), "plain")
        self.assertEqual(display_mode("bar", io.StringIO()), "bar")
        self.assertEqual(display_mode("plain", TTY()), "plain")
        for mode, stream in (("auto", io.StringIO()), ("bar", TTY())):
            with self.subTest(mode=mode):
                a = task(1, "A")
                ledger = ProgressLedger({"tasks": [a], "events": 1}, [a])
                with ProgressDisplay(ledger, mode, False, {}, Path, 1, stream=stream) as display:
                    ledger.started(a, {"run_id": "a", "timeout_s": 30})
                    ledger.finished(a, "completed")
                    display.update(force=True)
                output = stream.getvalue()
                self.assertIn("Campaign accepted tasks 1/1", output)
                self.assertIn("common events 0/1", output)
                if mode == "auto":
                    self.assertNotIn("\r", output)
                else:
                    self.assertIn("\r", output)

    def test_incremental_seed_rows_partial_record_and_inactive_side(self):
        with tempfile.TemporaryDirectory() as td:
            csv_path = Path(td) / "electron_transport.csv"
            reader = SeedRows()
            csv_path.write_bytes(b"event,side,cluster,electron,transported\n1,A,0,0,1\n1,B,0")
            self.assertEqual(reader.poll(csv_path, "A"), 1)
            self.assertEqual(reader.total, 1)
            with csv_path.open("ab") as stream:
                stream.write(b",0,0\n1,A,1,0,0\n")
            self.assertEqual(reader.poll(csv_path, "A"), 2)
            self.assertEqual(reader.total, 3)
            self.assertEqual(reader.poll(csv_path, "A"), 2)
            # Truncation never reuses the previous row count.
            csv_path.write_bytes(b"")
            self.assertEqual(reader.poll(csv_path, "A"), 0)

    def test_worker_stage_and_committed_source_rows(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root/"csv").mkdir()
            (root/"run_status.json").write_text('{"status":"running","stage":"transport"}')
            (root/"csv/electron_transport.csv").write_text("event,side,cluster\n5,A,1\n5,B,1\n")
            monitor = WorkerDetails({(5,"A"):{"n_electrons":2}, (5,"B"):{"n_electrons":4}}, lambda _: root)
            running = [((5,1,"AB"), {"run_id":"run", "timeout_s": 28800}, time.monotonic()-10)]
            line = monitor.lines(running)[0]
            self.assertIn("event 5 AB", line)
            self.assertIn("transport", line)
            self.assertIn("08:00:00", line)
            self.assertIn("seeds 2/6", line)
            (root/"run_status.json").write_text("{")  # writer has not finished
            self.assertIn("transport", monitor.lines(running)[0])
            (root/"run_status.json").write_text('{"status":"completed"}')
            self.assertIn("acceptance", monitor.lines(running)[0])
            self.assertEqual(monitor.lines([]), [])
            self.assertEqual(monitor.rows, {})

    def plan(self, root, events=1):
        return dict(campaign="fixture", primary=str(root), gas=str(root), seed=11,
                    HV_V=760, Ed_Vcm=3500, timeout_s=90, raw_terminals=False, raw_arrivals=True,
                    start_event=1, events=events,
                    tasks=[task(i, s) for i in range(1,events+1) for s in ("A","B","AB")])

    def mocks(self, root, launch):
        stack = ExitStack()
        for name, kwargs in (
            ("resolve_existing", {"side_effect":Path}), ("inputs", {"return_value":{}}),
            ("source_counts", {"return_value":{}}), ("validate_controller_environment", {}),
            ("live_attempts", {"return_value":{}}), ("reference_provenance", {"return_value":{"fixture":True}}),
            ("check_current_reference", {"return_value":None}), ("valid_run", {"return_value":True}),
            ("run_id_exists", {"return_value":False}), ("run_path", {"side_effect":lambda rid:root/rid}),
            ("observed_timeout", {"return_value":90})):
            stack.enter_context(patch.object(runner, name, **kwargs))
        stack.enter_context(patch.object(runner.subprocess, "Popen", side_effect=launch))
        return stack

    def test_parallel_finish_failure_and_retry_matches_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            plan = self.plan(root)
            manifest = root/"campaign.json"
            barrier = threading.Barrier(3)
            started = []
            class Proc:
                pid = 123
                def __init__(self, case, code):
                    self.case, self.code = case, code
                def wait(self):
                    barrier.wait(5)  # all three worker futures active together
                    return self.code
            def launch(*args, **kwargs):
                rid = kwargs["env"]["B2B_RUN_ID"]
                case = kwargs["env"]["B2B_ACTIVE_SIDES"]
                started.append(case)
                output = root/rid
                output.mkdir()
                code = 124 if case == "B" else 0
                (output/"run_status.json").write_text(json.dumps({"status":"failed" if code else "completed",
                                                                  "stage":"transport","exit_code":code}))
                return Proc(case, code)
            stream = io.StringIO()
            with self.mocks(root, launch), redirect_stderr(stream), redirect_stdout(stream):
                self.assertFalse(runner.run_tasks(manifest, plan, 3, 0, progress_mode="plain", progress_detail=True))
            saved = json.loads(manifest.read_text())
            self.assertCountEqual(started, ["A","B","AB"])
            self.assertEqual(sum(bool(t["accepted_run"]) for t in saved["tasks"]), 2)
            self.assertIn("common events 0/1", stream.getvalue())
            self.assertIn("Finished attempts 3/3", stream.getvalue())
            self.assertIn("transport_timeout", stream.getvalue())
            self.assertNotIn("\r", stream.getvalue())
            self.assertEqual(saved["tasks"][1]["attempts"][0]["status"],"failed")
            # Re-submission starts just B with a new run ID. No duplicate acceptance.
            class Completed:
                pid = 456
                def wait(self): return 0
            retry_stream = io.StringIO()
            with self.mocks(root, lambda *a, **k: Completed()), redirect_stderr(retry_stream), redirect_stdout(retry_stream):
                self.assertTrue(runner.run_tasks(manifest, saved, 2, 0, progress_mode="plain"))
            final = json.loads(manifest.read_text())
            self.assertEqual(sum(bool(t["accepted_run"]) for t in final["tasks"]), 3)
            self.assertEqual([len(t["attempts"]) for t in final["tasks"]], [1,2,1])
            self.assertTrue(final["tasks"][1]["accepted_run"].endswith("_a2"))
            self.assertIn("common events 1/1", retry_stream.getvalue())

    def test_ctrl_c_skips_queued_and_persists_active_attempt(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            manifest = root/"campaign.json"
            plan = self.plan(root, 2)
            entered = threading.Event()
            released = threading.Event()
            launches = []
            class Proc:
                pid = 321
                def wait(self):
                    if not released.wait(5):
                        raise RuntimeError("fixture wait timeout")
                    return 130
            def launch(*args, **kwargs):
                launches.append(kwargs["env"]["B2B_RUN_ID"])
                entered.set()
                return Proc()
            first = True
            def wait_once(*args, **kwargs):
                nonlocal first
                if first:
                    first = False
                    self.assertTrue(entered.wait(5))
                    raise KeyboardInterrupt()
                released.set()
                return real_wait(*args, **kwargs)
            stream = io.StringIO()
            with self.mocks(root, launch), patch.object(runner, "wait", side_effect=wait_once), \
                    redirect_stderr(stream), redirect_stdout(stream):
                with self.assertRaises(KeyboardInterrupt):
                    runner.run_tasks(manifest, plan, 1, 0, progress_mode="plain")
            saved = json.loads(manifest.read_text())
            self.assertEqual(len(launches), 1)
            self.assertEqual(saved["tasks"][0]["attempts"][0]["status"], "interrupted")
            self.assertTrue(all(not t["attempts"] for t in saved["tasks"][1:]))
            self.assertIn("common events 0/2", stream.getvalue())
            self.assertIn("skip 5", stream.getvalue())
            self.assertIn("Controller interrupted", stream.getvalue())
            self.assertEqual(len(runner.select_pending(saved)), 6)
            class Completed:
                pid=455
                def wait(self):return 0
            with self.mocks(root,lambda *a, **k:Completed()), redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
                self.assertTrue(runner.run_tasks(manifest,saved,1,1,progress_mode="plain"))
            resumed=json.loads(manifest.read_text())["tasks"][0]
            self.assertEqual([a["status"] for a in resumed["attempts"]],["interrupted","completed"])
            self.assertTrue(resumed["accepted_run"].endswith("_a2"))



if __name__ == "__main__":
    unittest.main()


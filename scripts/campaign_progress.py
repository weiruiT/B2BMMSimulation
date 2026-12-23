"""Presentation-only monitoring of frozen-source production.

The controller publishes state here only after the corresponding manifest
write. A case/range task is not a particle event: AB completeness is the
intersection of accepted event IDs in all three supply configurations.
"""
from collections import Counter
import json
import sys
import threading
import time


CASES = ("A", "B", "AB")


def task_key(task):
    return task["start_event"], task["events"], task["case"]


def seconds(value):
    if value is None:
        return "--"
    n = max(0, int(value))
    h, rest = divmod(n, 3600)
    m, s = divmod(rest, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def display_mode(mode, stream):
    if mode not in ("auto", "bar", "plain"):
        raise ValueError("Invalid progress mode")
    if mode == "auto":
        return "bar" if stream.isatty() else "plain"
    return mode


def tqdm_for(mode, stream):
    if display_mode(mode, stream) != "bar":
        return None
    try:
        from tqdm import tqdm
    except ImportError:
        print("tqdm unavailable; using plain progress.", file=stream, flush=True)
        return None
    return tqdm


class ProgressLedger:
    """Thread-safe, in-memory view of committed task transitions.

    Accepted coverage includes all event IDs in a multi-event task, not
    just its first ID. Failed/interrupted attempts never increase coverage.
    """
    def __init__(self, plan, pending, through_event=None):
        self.lock = threading.Lock()
        self.planned = len(plan["tasks"])
        self.target_events = plan["events"]
        self.range_start = plan.get("start_event", 0)
        full_end = self.range_start + self.target_events - 1
        self.range_end = full_end if through_event is None else min(full_end, through_event)
        self.bounded = self.range_end < full_end
        self.accepted = 0
        self.case_tasks = dict.fromkeys(CASES, 0)
        self.case_events = {s: set() for s in CASES}
        self.unaccepted_errors = set()
        self.states = {task_key(t): "waiting" for t in pending}
        self.active = {}
        for task in plan["tasks"]:
            if task["accepted_run"]:
                self._accept(task)
            elif task["attempts"] and task["attempts"][-1]["status"] in ("failed", "interrupted"):
                self.unaccepted_errors.add(task_key(task))

    def _accept(self, task):
        start, count, case = task_key(task)
        self.accepted += 1
        self.case_tasks[case] += 1
        self.case_events[case].update(range(start, start + count))

    def started(self, task, attempt):
        key = task_key(task)
        with self.lock:
            self.states[key] = "running"
            self.unaccepted_errors.discard(key)
            self.active[key] = (dict(attempt), time.monotonic())

    def finished(self, task, status):
        with self.lock:
            key = task_key(task)
            self.active.pop(key, None)
            self.states[key] = status
            if status == "completed":
                self._accept(task)
            elif status in ("failed", "interrupted"):
                self.unaccepted_errors.add(key)

    def skipped(self, task):
        with self.lock:
            key = task_key(task)
            if self.states[key] == "waiting":
                self.states[key] = "skipped"

    def snapshot(self):
        with self.lock:
            c = Counter(self.states.values())
            common = set.intersection(*self.case_events.values())
            return {
                "selected": len(self.states),
                "finished": c["completed"] + c["failed"] + c["interrupted"],
                "succeeded": c["completed"], "failed": c["failed"],
                "interrupted": c["interrupted"], "running": c["running"],
                "waiting": c["waiting"], "skipped": c["skipped"],
                "accepted": self.accepted, "planned": self.planned,
                "case_tasks": dict(self.case_tasks),
                "case_events": {case: len(ids) for case, ids in self.case_events.items()},
                "common_events": len(common),
                "bounded_range": (self.range_start, self.range_end) if self.bounded else None,
                "range_common": sum(self.range_start <= i <= self.range_end for i in common),
                "range_target": max(0, self.range_end - self.range_start + 1),
                "target_events": self.target_events,
                "unaccepted_errors": len(self.unaccepted_errors),
                "active": [(key, dict(attempt), start) for key, (attempt, start) in sorted(self.active.items())],
            }


class SeedRows:
    """Incrementally count complete rows of the existing, flushed seed CSV.

    This is observation of input rows processed, not a physical probability,
    collection count or estimate of the number of avalanche collisions.
    Never open the potentially very large endpoint files.
    """
    def __init__(self):
        self.offset = self.total = self.active = 0

    def poll(self, file, case):
        try:
            with file.open("rb") as stream:
                stream.seek(0, 2)
                if stream.tell() < self.offset:
                    self.offset = self.total = self.active = 0
                stream.seek(self.offset)
                chunk = stream.read(1024 * 1024)
        except OSError:
            return self.active
        end = chunk.rfind(b"\n")
        if end < 0:
            return self.active
        for row in chunk[:end].split(b"\n"):
            fields = row.split(b",", 2)
            if len(fields) != 3 or not fields[0].isdigit() or fields[1] not in (b"A", b"B"):
                continue
            self.total += 1
            if fields[1].decode() in case:
                self.active += 1
        self.offset += end + 1
        return self.active


class WorkerDetails:
    def __init__(self, source, run_path):
        self.source = source
        self.run_path = run_path
        self.rows = {}
        self.stages = {}

    def lines(self, active):
        lines = []
        seen = set()
        for (event, count, case), attempt, started in active:
            rid = attempt["run_id"]
            seen.add(rid)
            directory = self.run_path(rid)
            stage = self.stages.get(rid, "launch")
            try:
                status = json.loads((directory / "run_status.json").read_text(encoding="utf-8"))
                if status.get("status") in ("completed", "failed"):
                    stage = "acceptance" if status["status"] == "completed" else "finalizing"
                elif status.get("stage"):
                    stage = status["stage"]
            except (OSError, ValueError, TypeError):
                pass  # shell status may be between truncation and rewrite
            self.stages[rid] = stage
            seed_rows = self.rows.setdefault(rid, SeedRows())
            active_rows = seed_rows.poll(directory / "csv/electron_transport.csv", case)
            wanted = [self.source.get((i, side), {}).get("n_electrons")
                      for i in range(event, event + count) for side in case]
            total = sum(wanted) if all(n is not None for n in wanted) else None
            scope = str(event) if count == 1 else f"{event}-{event + count - 1}"
            elapsed = seconds(time.monotonic() - started)
            limit = seconds(attempt.get("timeout_s"))
            label = {"A": "A-only", "B": "B-only", "AB": "AB"}[case]
            progress = f" | seeds {active_rows}/{total}" if total is not None and seed_rows.offset else ""
            lines.append(f"event {scope} {label} | {stage} | {elapsed} | transport limit {limit}{progress}")
        for rid in set(self.rows) - seen:
            del self.rows[rid]
            self.stages.pop(rid, None)
        return lines


class VerificationDisplay:
    """Read-only validation of historically accepted runs, before submission."""
    def __init__(self, total, mode, stream=None):
        self.total = total
        self.stream = stream if stream is not None else sys.stderr
        factory = tqdm_for(mode, self.stream)
        self.bar = factory(total=total, desc="Rechecking accepted runs", unit="run",
                           file=self.stream, dynamic_ncols=True, mininterval=1.0) if factory and total else None
        self.last = time.monotonic()

    def __enter__(self):
        return self

    def update(self, checked):
        if self.bar is not None:
            self.bar.update(1)
        elif checked == self.total or time.monotonic() - self.last >= 15:
            print(f"Rechecked accepted runs {checked}/{self.total}", file=self.stream, flush=True)
            self.last = time.monotonic()

    def __exit__(self, *exc):
        if self.bar is not None:
            self.bar.close()


class ProgressDisplay:
    """Only the controller thread writes to the terminal; workers only update
    the ledger. No renderer controls scheduling or modifies persisted state.
    """
    def __init__(self, ledger, mode, detailed, source, run_path, workers,
                 stream=None, bar_interval=2.0, plain_interval=15.0):
        self.ledger = ledger
        self.stream = stream if stream is not None else sys.stderr
        self.factory = tqdm_for(mode, self.stream)
        self.detailed = WorkerDetails(source, run_path) if detailed else None
        self.workers = workers
        self.interval = bar_interval if self.factory else plain_interval
        self.start = time.monotonic()
        self.last = None
        self.bar = None
        self.lines = []
        self.closed = False

    def __enter__(self):
        if self.factory:
            self.bar = self.factory(total=self.ledger.snapshot()["selected"], desc="Finished attempts",
                                    unit="task", file=self.stream, dynamic_ncols=True,
                                    mininterval=self.interval,
                                    bar_format="{desc}: {percentage:3.0f}%|{bar}| {n_fmt}/{total_fmt}",
                                    position=0)
            selected = self.ledger.snapshot()["selected"]
            rows = 4 + bool(self.ledger.snapshot()["bounded_range"])
            worker_rows = min(self.workers, selected) if self.detailed else 0
            for i in range(rows + worker_rows):
                self.lines.append(self.factory(total=0, desc="", bar_format="{desc}", file=self.stream,
                                               position=i+1, leave=False, dynamic_ncols=True))
        self.update(force=True)
        return self

    def message(self, text):
        if self.factory:
            self.factory.write(text, file=self.stream)
        else:
            print(text, file=self.stream, flush=True)

    def _summary(self, snapshot, elapsed):
        d = snapshot
        rate = d["finished"] / elapsed if elapsed > 0 else 0.
        remaining = d["waiting"] + d["running"]
        eta = remaining / rate if rate and remaining else (0. if not remaining else None)
        tasks = d["case_tasks"]
        summary = [
            f"Campaign accepted tasks {d['accepted']}/{d['planned']} | common events {d['common_events']}/{d['target_events']}",
            f"Modes (tasks/events): A-only {tasks['A']}/{d['case_events']['A']}  B-only {tasks['B']}/{d['case_events']['B']}  AB {tasks['AB']}/{d['case_events']['AB']}",
            f"Session OK {d['succeeded']} | fail {d['failed']} | int {d['interrupted']} | active {d['running']} | wait {d['waiting']} | skip {d['skipped']}",
            f"Elapsed {seconds(elapsed)} | {rate*60:.2f} attempts/min | ETA {seconds(eta)} | unresolved failures {d['unaccepted_errors']}",
        ]
        if d["bounded_range"] is not None:
            lo, hi = d["bounded_range"]
            summary.insert(1, f"Selected event range {lo}-{hi}: common {d['range_common']}/{d['range_target']}")
        return summary

    def update(self, force=False):
        now = time.monotonic()
        if not force and self.last is not None and now - self.last < self.interval:
            return
        self.last = now
        d = self.ledger.snapshot()
        summary = self._summary(d, now - self.start)
        details = self.detailed.lines(d["active"]) if self.detailed else []
        if self.bar is not None:
            self.bar.n = d["finished"]
            self.bar.refresh()
            text = summary + details
            for i, line in enumerate(self.lines):
                line.set_description_str(text[i] if i < len(text) else "", refresh=False)
                line.refresh()
        else:
            print(f"Finished attempts {d['finished']}/{d['selected']} | " + " | ".join(summary),
                  file=self.stream, flush=True)
            for line in details:
                print("  " + line, file=self.stream, flush=True)

    def __exit__(self, *exc):
        if self.closed:
            return
        self.closed = True
        self.update(force=True)
        if self.bar is not None:
            for line in reversed(self.lines):
                line.close()
            self.bar.close()
            d = self.ledger.snapshot()
            print(" | ".join(self._summary(d, time.monotonic() - self.start)),
                  file=self.stream, flush=True)


# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Where a workflow run stands: steps, stages, the last finished jobs, and a stop or failure with the way on.

Reads a run record written by launch.py (launch.json, console.log with its "### bioflux attempt" lines,
status.txt), the run outcome table and this repository's tools/monitor.yaml. Without a record it reads the
newest Snakemake log under the launch folder instead, looks for your own Snakemake processes working in
that folder on this machine (Linux /proc), and says what it cannot see. It prints text, or JSON with
--json, and never writes or deletes anything. Standard library plus PyYAML.

Usage: status.py (--record DIR | --output-dir DIR | --launch-dir DIR) [--monitor PATH] [--json]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import socket
import subprocess
import sys
from dataclasses import asdict, dataclass, replace
from datetime import datetime
from pathlib import Path

import yaml

TEMPLATE_VERSION = "0.2.1"
OUTCOME_COLUMNS = ("finished", "outcome", "failed_jobs", "job_logs", "snakemake_log")
OUTCOME_VALUES = ("success", "failure", "stopped")  # the values the outcome table's `outcome` column may hold
# Snakemake's lines when it is told to stop: on Ctrl-C (SIGINT), and on a plain kill (SIGTERM).
STOP_LINES = ("Terminating processes on user request", "Will exit after finishing currently running jobs")
TAIL_BYTES = 2 * 1024 * 1024  # rule logs and extract files: only their last 2 MiB are read
DEGRADED_CANNOT_SEE = ["the console (banner and messages printed outside Snakemake's log)", "the exit code",
                       ("a run started on another host or by another user (only your own Snakemake processes on "
                        "this machine are seen)")]

_ANSI = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
_STAMP = re.compile(r"^\[(\w{3} \w{3} +\d{1,2} \d{2}:\d{2}:\d{2} \d{4})\]$")
_FINISHED = re.compile(r"^Finished jobid: (\d+) \(Rule: ([^)\s]+)\)")
_STEPS = re.compile(r"^(\d+) of (\d+) steps \(\d+%\) done")
_TOTAL = re.compile(r"^total\s+(\d+)$")
_STATS_ROW = re.compile(r"^(\S+)\s+\d+$")
_ERROR = re.compile(r"^Error in (?:rule|group) (\S+):$")  # a group job: its name stands for the rule
_BLOCK_KEY = re.compile(r"^ {4}(jobid|message|log): ?(.*)$")
_LOG_SUFFIX = " (check log file(s) for error details)"
_STARTED = re.compile(r"^started (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})(?:\s.*)?$")
_EXITED = re.compile(r"^exit (\d+) (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})(?:\s.*)?$")
_WILDCARD = re.compile(r"\{\w+\}")
_LOG_NAME = re.compile(r"^(\d{4}-\d{2}-\d{2})T(\d{2})(\d{2})(\d{2})")


@dataclass
class ErrorBlock:
    rule: str
    jobid: int | None
    logs: list[str]
    message: str | None


@dataclass
class ConsoleSummary:
    total_steps: int | None
    done_steps: int | None
    finished: list[tuple[str, int, str | None]]
    errors: list[ErrorBlock]
    exiting_failed: bool
    complete_100: bool
    nothing_to_do: bool
    lines: list[str]
    scheduled: set[str] | None = None  # the rules in the Job stats table, None when no row of one was read
    told_to_stop: bool = False  # Snakemake printed one of STOP_LINES


@dataclass
class Attempt:
    started: str
    exit: int | None
    ended: str | None


# ------------------------------------------------------------------ monitor.yaml

def load_monitor(path: Path) -> dict:
    """Read and check monitor.yaml. A ValueError names the first missing or wrong key by its path."""
    path = Path(path)
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ValueError(f"{path} cannot be read: {exc.strerror or exc}") from exc
    except yaml.YAMLError as exc:
        raise ValueError(f"{path} is not valid YAML: {exc}") from exc
    try:
        _check_monitor(data)
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from None
    return data


def _value(node: dict, key: str, label: str):
    if node.get(key) is None:
        raise ValueError(f"{label} is missing")
    return node[key]


def _text(node: dict, key: str, label: str) -> str:
    value = _value(node, key, label)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be non-empty text")
    return value


def _mapping(value, label: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a mapping")  # noqa: TRY004 (load_monitor raises ValueError)
    return value


def _list(node: dict, key: str, label: str) -> list:
    if key not in node:
        raise ValueError(f"{label} is missing")
    if node[key] is None:
        node[key] = []
    if not isinstance(node[key], list):
        raise ValueError(f"{label} must be a list")  # noqa: TRY004 (load_monitor raises ValueError)
    return node[key]


def _regex(value, label: str, groups: int | None = None) -> None:
    try:
        compiled = re.compile(value)
    except (re.error, TypeError) as exc:
        raise ValueError(f"{label} is not a valid regex: {exc}") from None
    if groups is not None and compiled.groups != groups:
        raise ValueError(f"{label} must have exactly {groups} capture group")


def _where(entry: dict, label: str) -> None:
    if entry["where"] not in ("console", "rule_log"):
        raise ValueError(f"{label}.where must be console or rule_log")


def _check_monitor(data) -> None:
    _mapping(data, "the file")
    for key in ("template_version", "workflow", "outcome_file"):
        _text(data, key, key)
    launch = _mapping(_value(data, "launch", "launch"), "launch")
    _text(launch, "output_dir_key", "launch.output_dir_key")
    _text(launch, "snakefile", "launch.snakefile")
    for key in ("cores_key", "sdm", "exclusive_until_rule", "cleaned_marker"):
        if launch.setdefault(key, None) is not None:
            _text(launch, key, f"launch.{key}")
    limit = launch.setdefault("tmpdir_max_length", None)
    if limit is not None and (isinstance(limit, bool) or not isinstance(limit, int) or limit < 1):
        raise ValueError("launch.tmpdir_max_length must be a positive whole number or null")
    keys = launch.get("input_dir_keys")  # optional: dotted keys of input folders in the run config
    launch["input_dir_keys"] = keys = [] if keys is None else keys
    if not isinstance(keys, list) or not all(isinstance(key, str) and key.strip() for key in keys):
        raise ValueError("launch.input_dir_keys must be a list of dotted config keys (text), or absent")
    scripts = data.get("cleanup_scripts")  # optional in a filled 0.1.0 file: None means "not declared"
    data["cleanup_scripts"] = scripts
    if scripts is not None and (not isinstance(scripts, list)
                                or not all(isinstance(name, str) and name.strip() for name in scripts)):
        raise ValueError("cleanup_scripts must be a list of script names (text); [] when the workflow has none")
    files = data.get("run_files")  # optional in a filled 0.1.0 file: None means "not declared"
    data["run_files"] = files
    if files is not None and (not isinstance(files, list) or not all(
            isinstance(name, str) and name.strip() and not name.startswith("/") and ".." not in Path(name).parts
            for name in files)):
        raise ValueError("run_files must list repository paths (relative, without '..'); [] when the skills write none")
    stages = _list(data, "stages", "stages")
    if not stages:
        raise ValueError("stages must list at least one stage")
    for i, stage in enumerate(stages):
        label = f"stages[{i}]"
        _mapping(stage, label)
        _text(stage, "name", f"{label}.name")
        if _text(stage, "done_when", f"{label}.done_when").startswith("/"):
            raise ValueError(f"{label}.done_when must be relative to the output folder")
        if stage.setdefault("finished_rule", None) is not None:
            _text(stage, "finished_rule", f"{label}.finished_rule")
        when = stage.get("when")  # optional: the stage applies only when the run config holds one of these values
        if "when" in stage and not (
                isinstance(when, dict) and isinstance(when.get("key"), str) and when["key"].strip()
                and isinstance(when.get("in"), list) and when["in"]
                and all(isinstance(v, (str, int, float, bool)) for v in when["in"])):
            raise ValueError(f"{label}.when must be {{key: <dotted config key>, in: [values]}}")
        stage.setdefault("extract", [])
        for j, entry in enumerate(_list(stage, "extract", f"{label}.extract")):
            where = f"{label}.extract[{j}]"
            _mapping(entry, where)
            for key in ("label", "file", "regex"):
                _text(entry, key, f"{where}.{key}")
            _regex(entry["regex"], f"{where}.regex", groups=1)
    for i, stop in enumerate(_list(data, "stops", "stops")):
        label = f"stops[{i}]"
        _mapping(stop, label)
        for key in ("rule", "match", "where", "reason", "way_on"):
            _text(stop, key, f"{label}.{key}")
        _regex(stop["match"], f"{label}.match")
        _where(stop, label)
    for i, failure in enumerate(_list(data, "failures", "failures")):
        label = f"failures[{i}]"
        _mapping(failure, label)
        for key in ("match", "where", "cause", "fix"):
            _text(failure, key, f"{label}.{key}")
        _regex(failure["match"], f"{label}.match")
        _where(failure, label)
    for i, pattern in enumerate(_list(data, "benign", "benign")):
        _regex(pattern, f"benign[{i}]")


# ----------------------------------------------------------------- the console

def _clean(line: str) -> str:
    return _ANSI.sub("", line).rstrip()


def _read_block_key(block: ErrorBlock, key: str, value: str) -> None:
    value = value.strip()
    if key == "jobid":
        block.jobid = int(value) if value.isdigit() else None
    elif key == "message":
        block.message = None if value in ("", "None") else value
    else:
        block.logs = [part.strip() for part in value.removesuffix(_LOG_SUFFIX).split(", ") if part.strip()]


def parse_console(lines: list[str]) -> ConsoleSummary:
    """Summarize Snakemake console lines. CRLF endings are fine; a truncated last line matches nothing."""
    summary = ConsoleSummary(None, None, [], [], False, False, False, [_clean(line) for line in lines])
    stamp = block = stats_total = None
    in_stats = False
    for line in summary.lines:
        if block is not None:
            if not line or line[0] in " \t":  # still inside the error block (its shell part may hold blank lines)
                if key := _BLOCK_KEY.match(line):
                    _read_block_key(block, *key.groups())
                continue
            block = None
        if line == "Job stats:":
            in_stats = True
            continue
        if in_stats:
            total = _TOTAL.match(line)
            if total:
                stats_total = int(total.group(1))
            elif row := _STATS_ROW.match(line):
                summary.scheduled = summary.scheduled or set()  # a table without readable rows stays None
                summary.scheduled.add(row.group(1))
            in_stats = bool(line) and not total
        if match := _STAMP.match(line):
            stamp = match.group(1)
        elif match := _FINISHED.match(line):
            summary.finished.append((match.group(2), int(match.group(1)), stamp))
        elif match := _STEPS.match(line):
            summary.done_steps, summary.total_steps = int(match.group(1)), int(match.group(2))
            summary.complete_100 = summary.complete_100 or summary.done_steps == summary.total_steps
        elif match := _ERROR.match(line):
            block = ErrorBlock(match.group(1), None, [], None)
            summary.errors.append(block)
        elif line.startswith("Exiting because a job execution failed"):
            summary.exiting_failed = True
        elif line.startswith(STOP_LINES):
            summary.told_to_stop = True
        elif line.startswith("Nothing to be done"):
            summary.nothing_to_do = True
    if summary.total_steps is None and stats_total is not None:
        summary.total_steps, summary.done_steps = stats_total, 0  # Job stats printed, no job finished yet
    return summary


def split_attempts(lines: list[str]) -> list[list[str]]:
    """Split a console at launch.py's '### bioflux attempt' lines, else at Snakemake's 'Building DAG' lines."""
    marked = any(_clean(line).startswith("### bioflux attempt") for line in lines)

    def opens_section(line: str) -> bool:
        text = _clean(line)
        return text.startswith("### bioflux attempt") if marked else text.strip() == "Building DAG of jobs..."

    sections: list[list[str]] = [[]]
    seen = False
    for line in lines:
        if opens_section(line):
            if seen:
                sections.append([])
            seen = True  # the text before the first separator stays in the first section
        sections[-1].append(line)
    return sections


# ------------------------------------------------------------ the other records

def read_status(path: Path) -> list[Attempt]:
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    attempts: list[Attempt] = []
    for line in text.splitlines():
        line = line.strip()
        if match := _STARTED.match(line):
            attempts.append(Attempt(match.group(1), None, None))
        elif (match := _EXITED.match(line)) and attempts and attempts[-1].exit is None:
            attempts[-1].exit, attempts[-1].ended = int(match.group(1)), match.group(2)
    return attempts


def _cell_list(text: str) -> list[str]:
    return [part.strip() for part in text.split(";") if part.strip() and part.strip() != "-"]


def read_outcome(output_dir: Path, monitor: dict) -> dict | None:
    """The last row of the run outcome table, or None when the table is missing, unreadable or has no usable row.

    The table is tab-separated: a header line naming the columns in OUTCOME_COLUMNS, then one row per
    Snakemake start that ran jobs, the latest last. A cell holding "-" is empty; several jobs or logs in one
    cell are separated by ";". The outcome is one of OUTCOME_VALUES; any other value makes the row unusable.
    BacFlux v2.3.0 and FunFlux v2.2 write it (templates/run-outcome/README.md).
    """
    try:
        text = (Path(output_dir) / monitor["outcome_file"]).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    rows = [line.split("\t") for line in text.splitlines() if line.strip()]
    if len(rows) < 2 or not set(OUTCOME_COLUMNS) <= set(rows[0]) or len(rows[-1]) < len(rows[0]):
        return None  # no row yet, not the table, or a last row cut off while it was written
    row = dict(zip(rows[0], rows[-1]))
    if row["outcome"] not in OUTCOME_VALUES:
        return None
    snakemake_log = row["snakemake_log"].strip()
    return {"finished": row["finished"].strip(), "outcome": row["outcome"],
            "failed_jobs": _cell_list(row["failed_jobs"]), "job_logs": _cell_list(row["job_logs"]),
            "snakemake_log": snakemake_log if snakemake_log not in ("", "-") else None}


def screen_listing() -> str:
    """The output of `screen -ls`, empty when screen cannot be run."""
    try:
        # screen -ls exits non-zero even when it lists sessions, so the exit code is not checked.
        return subprocess.run(["screen", "-ls"], capture_output=True, text=True, timeout=10, check=False).stdout
    except (OSError, subprocess.SubprocessError):
        return ""


def screen_alive(session: str, listing: str | None = None) -> bool:
    """Whether a screen session is listed; pass a listing to check several sessions with one `screen -ls`."""
    if listing is None:
        listing = screen_listing()
    return re.search(rf"^[ \t]*\d+\.{re.escape(session)}\s", listing, re.MULTILINE) is not None


def screen_installed() -> bool:
    return shutil.which("screen") is not None


def this_host() -> str:
    return socket.gethostname()


def _same_folder(a: str, b: str) -> bool:
    return bool(a) and bool(b) and Path(a).resolve() == Path(b).resolve()


PROC = Path("/proc")


def _is_snakemake(words: list[bytes]) -> bool:
    """Whether a command line is snakemake, or python running it (-m snakemake, or the snakemake script)."""
    words = [word for word in words if word]
    if not words:
        return False
    program = os.path.basename(words[0])
    if program == b"snakemake":
        return True
    if not program.startswith(b"python"):
        return False
    if b"-m" in words[1:-1] and words[words.index(b"-m") + 1] == b"snakemake":
        return True
    return len(words) > 1 and os.path.basename(words[1]) == b"snakemake"


def live_snakemake_pids(launch_dir: Path) -> list[int]:
    """PIDs of your own Snakemake processes whose working folder is launch_dir (Linux /proc; [] elsewhere).

    Other users' processes are skipped, never counted and never named."""
    if not PROC.is_dir():
        return []
    found = []
    for entry in PROC.iterdir():
        if not entry.name.isdigit() or int(entry.name) == os.getpid():
            continue
        try:
            if entry.stat().st_uid != os.getuid():
                continue
            if not _is_snakemake((entry / "cmdline").read_bytes().split(b"\0")):
                continue
            cwd = os.readlink(entry / "cwd")
        except OSError:
            continue  # unreadable, or a process that has just exited
        if _same_folder(cwd, str(launch_dir)):
            found.append(int(entry.name))
    return sorted(found)


def _elapsed(attempt: Attempt) -> int | None:
    """Whole seconds from an attempt's start to its exit; None while it runs or when a time is unreadable."""
    if not attempt.ended:
        return None
    try:
        seconds = (datetime.strptime(attempt.ended, "%Y-%m-%d %H:%M:%S")
                   - datetime.strptime(attempt.started, "%Y-%m-%d %H:%M:%S")).total_seconds()
    except ValueError:
        return None
    return int(seconds) if seconds >= 0 else None  # a clock set back gives no usable figure


def _clock(seconds: int) -> str:
    return f"{seconds // 3600}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def _tail(path: Path, limit: int = TAIL_BYTES) -> str:
    try:
        with open(path, "rb") as handle:
            handle.seek(max(0, handle.seek(0, 2) - limit))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def _read_lines(path: Path | None) -> list[str]:
    if path is None:
        return []
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


# ---------------------------------------------------------------------- stages

def _found(matches: list[Path], output_dir: Path, pattern: str) -> str:
    if len(matches) == 1:
        return f"{matches[0].relative_to(output_dir).as_posix()} exists"
    return f"{len(matches)} paths match {pattern}"


def _extract(entries: list[dict], output_dir: Path) -> dict:
    values = {}
    for entry in entries:
        match = re.search(entry["regex"], _tail(Path(output_dir) / entry["file"]), re.MULTILINE)
        if match:
            values[entry["label"]] = match.group(1)
    return values


def stage_states(monitor: dict, output_dir: Path, summary: ConsoleSummary | None,
                 run_state: str | None = None) -> list[dict]:
    """Each stage done, failed or pending.

    A stage is done when its file exists and, given a console, its rule finished. Its file counts as
    output from an earlier run, and the stage as done, when its rule did not finish in this run but
    (a) the run is finished, or (b) its rule is not in this run's Job stats table (Snakemake did not
    schedule it) and the run has ended: stopped, failed or interrupted. Case (b) never applies while
    the run is running or unknown, since a checkpoint can still schedule the rule without printing a
    new table; nor without a run_state, nor when no row of the table could be read.
    """
    output_dir = Path(output_dir)
    finished = {rule for rule, _, _ in summary.finished} if summary else set()
    failed: dict[str, ErrorBlock] = {}
    for block in summary.errors if summary else []:
        failed.setdefault(block.rule, block)
    ended = summary is not None and run_state not in (None, "running", "unknown")
    table = summary.scheduled if ended else None  # case (b) reads it only once the run has ended
    states = []
    for stage in monitor["stages"]:
        pattern, rule = stage["done_when"], stage.get("finished_rule")
        matches = sorted(output_dir.glob(_WILDCARD.sub("*", pattern)))
        values: dict = {}
        if matches and (rule is None or summary is None or rule in finished):
            state = "done"
            evidence = _found(matches, output_dir, pattern) + (f"; rule {rule} finished" if rule and summary else "")
            values = _extract(stage.get("extract") or [], output_dir)
        elif rule is not None and rule in failed:
            state = "failed"
            jobid = failed[rule].jobid
            evidence = f"rule {rule} failed" + (f" (jobid {jobid})" if jobid is not None else "")
        elif matches and (run_state == "finished" or (table is not None and rule not in table)):
            state, evidence = "done", _found(matches, output_dir, pattern) + "; output from an earlier run"
            values = _extract(stage.get("extract") or [], output_dir)
        elif matches:
            state, evidence = "pending", _found(matches, output_dir, pattern) + f", but rule {rule} has not finished"
        else:
            state, evidence = "pending", f"nothing matches {pattern} yet"
        states.append({"name": stage["name"], "state": state, "evidence": evidence, "values": values})
    return states


# -------------------------------------------------------------------- problems

def _problem(kind: str, rule: str | None, logs: list[str], reason: str, next_step: str) -> dict:
    return {"kind": kind, "rule": rule, "logs": logs, "reason": reason, "next_step": next_step}


class _Evidence:
    """Console lines and rule logs without the benign lines, for matching monitor.yaml's stops and failures."""

    def __init__(self, monitor: dict, lines: list[str], launch_dir: Path | None):
        self.monitor = monitor
        self.launch_dir = launch_dir
        self.benign = [re.compile(pattern) for pattern in monitor.get("benign") or []]
        self.console = self._kept(lines)
        self._log_lines: dict[str, list[str]] = {}

    def _kept(self, lines: list[str]) -> list[str]:
        return [line for line in lines if not any(pattern.search(line) for pattern in self.benign)]

    def logs(self, block: ErrorBlock) -> list[str]:
        """The block's logs, relative ones resolved against the launch folder."""
        if self.launch_dir is None:
            return list(block.logs)
        return [log if Path(log).is_absolute() else str(Path(self.launch_dir) / log) for log in block.logs]

    def hit(self, pattern: str, block: ErrorBlock | None = None) -> bool:
        """Whether the pattern matches a console line, or with a block, a line of the block's rule logs."""
        if block is None:
            lines = self.console
        else:
            lines = []
            for log in self.logs(block):
                if log not in self._log_lines:
                    self._log_lines[log] = self._kept(_tail(Path(log)).splitlines())
                lines += self._log_lines[log]
        compiled = re.compile(pattern)
        return any(compiled.search(line) for line in lines)

    def stop(self, blocks: list[ErrorBlock]) -> dict | None:
        for stop in self.monitor.get("stops") or []:
            if stop["where"] == "console":
                if not self.hit(stop["match"]):
                    continue
                block = next((candidate for candidate in blocks if candidate.rule == stop["rule"]), None)
            else:
                block = next((candidate for candidate in blocks if self.hit(stop["match"], candidate)), None)
                if block is None:
                    continue
            logs = self.logs(block) if block else []
            return _problem("deliberate_stop", stop["rule"], logs, stop["reason"], stop["way_on"])
        return None

    def failure(self, blocks: list[ErrorBlock]) -> dict | None:
        for failure in self.monitor.get("failures") or []:
            if failure["where"] == "console":
                if not self.hit(failure["match"]):
                    continue
                block = blocks[0] if blocks else None
            else:
                block = next((candidate for candidate in blocks if self.hit(failure["match"], candidate)), None)
                if block is None:
                    continue
            rule, logs = (block.rule, self.logs(block)) if block else (None, [])
            return _problem("known_failure", rule, logs, failure["cause"], failure["fix"])
        if not blocks:
            return None
        logs = self.logs(blocks[0])
        return _problem("failure", blocks[0].rule, logs, "the job failed",
                        "Read the rule log named above" if logs else "Read the console around the error")


def match_problem(monitor: dict, summary: ConsoleSummary, launch_dir: Path | None) -> dict | None:
    """A deliberate stop, else a known failure, else the first failed job; None when nothing failed."""
    evidence = _Evidence(monitor, summary.lines, launch_dir)
    return evidence.stop(summary.errors) or evidence.failure(summary.errors)


def _is_stop(problem: dict | None) -> bool:
    return problem is not None and problem["kind"] == "deliberate_stop"


def _outcome_blocks(outcome: dict) -> list[ErrorBlock]:
    """The failed jobs of an outcome row ("rule (wildcards)"). The row puts the logs of all its jobs in one
    cell, so they go with a job only when it is the only one."""
    jobs = outcome["failed_jobs"]
    logs = outcome["job_logs"] if len(jobs) == 1 else []
    return [ErrorBlock(job.split(" (", 1)[0], None, list(logs), None) for job in jobs]


def _ended_before(outcome: dict, started: str | None) -> bool:
    """Whether the outcome row was written before the reported run started, so it belongs to an earlier run.

    Both are the machine's local wall-clock times; an offset, if the row has one, is dropped, not converted.
    """
    if not started:
        return False
    try:
        ended = datetime.fromisoformat(str(outcome.get("finished"))).replace(tzinfo=None)
        return ended < datetime.strptime(started, "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return False


def _ended_state(problem: dict | None, told_to_stop: bool) -> str:
    """How a run that did not succeed ended: stopped on purpose, told to stop (Ctrl-C or a kill), or failed."""
    if _is_stop(problem):
        return "stopped"
    return "interrupted" if told_to_stop else "failed"


# --------------------------------------------------------------------- summary

def _newest_snakemake_log(launch_dir: Path) -> Path | None:
    logs = [path for path in (Path(launch_dir) / ".snakemake" / "log").glob("*.snakemake.log") if path.is_file()]
    return max(logs, key=lambda path: (path.stat().st_mtime, path.name)) if logs else None


def _record_config(record: Path) -> dict | None:
    """The run config of the record's last attempt, or None when it is missing, unreadable or not a mapping."""
    attempts = []
    for path in Path(record).glob("config-attempt-*.yaml"):
        number = path.stem.rsplit("-", 1)[-1]
        if number.isascii() and number.isdigit():
            attempts.append((int(number), path))
    path = max(attempts)[1] if attempts else Path(record) / "config.yaml"
    try:
        data = yaml.safe_load(path.read_text())
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        return None
    return data if isinstance(data, dict) else None


_MISSING = object()


def _config_value(config: dict, dotted: str):
    node = config
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return _MISSING
        node = node[part]
    return node


def applicable_stages(monitor: dict, config: dict | None) -> tuple[list[dict], list[str]]:
    """The stages that apply to this run's config, and the notes for cannot_see.

    A stage without `when` always applies; one with it applies when its config key holds a value in `in`.
    Stages stay when the config or the key cannot be read, since then nothing says they do not apply.
    """
    stages = monitor["stages"]
    if not any(stage.get("when") for stage in stages):
        return list(stages), []
    if config is None:
        named = ", ".join(str(stage.get("name")) for stage in stages if stage.get("when"))
        return list(stages), ["the run config, so monitor.yaml's stage conditions are not checked",
                              f"which of these stages belong to this run, whatever their state says: {named}"]
    kept, notes = [], []
    for stage in stages:
        when = stage.get("when")
        if not when:
            kept.append(stage)
            continue
        value = _config_value(config, when["key"])
        if value is _MISSING:
            note = f"{when['key']} in the run config, so the stages that depend on it are shown"
            if note not in notes:
                notes.append(note)
            kept.append(stage)
        elif any(value == option for option in when["in"]):
            kept.append(stage)
    return kept, notes


def _record_order(record: Path) -> tuple[str, str, int]:
    """Sort key for <YYYYmmdd-HHMMSS>-<name>[-<n>]: start time, then the name, then the number (-10 after -2)."""
    match = re.match(r"(\d{8}-\d{6})-(.*?)(?:-(\d+))?$", record.name)
    if match is None:
        return ("", record.name, 0)
    return (match.group(1), match.group(2), int(match.group(3) or 1))


def _newest_record(output_dir: Path) -> Path | None:
    """The record folder with the latest start time; launches in the same second are told apart by their number."""
    runs = Path(output_dir) / "bioflux" / "runs"
    records = sorted((path for path in runs.iterdir() if path.is_dir()), key=_record_order) if runs.is_dir() else []
    return records[-1] if records else None


def _record_output_dir(record: Path, info: dict, launch_dir: Path | None) -> Path | None:
    if info.get("output_dir"):
        path = Path(info["output_dir"])
        return path if path.is_absolute() or launch_dir is None else launch_dir / path
    if record.parent.name == "runs" and record.parent.parent.name == "bioflux":
        return record.parent.parent.parent
    return None


def summarize(record: Path | None, output_dir: Path | None, launch_dir: Path | None, monitor: dict) -> dict:
    """The status payload. The state comes from the first of these that applies:

    1. without a record (degraded): running while a Snakemake process of yours works in the launch folder
       on this machine (snakemake_pids names them; a record is never checked this way). Nothing then comes
       from the newest log, not even its name or start time, which may be an earlier run's: a dry run or an
       unlock writes none, and a new run writes its own only once it has started. Nor from the outcome
       table: the run in progress has not ended, so its last row is an earlier run's;
    2. the outcome table's last row (unless it ended before the last attempt started): success is
       finished; otherwise the state is stopped for a deliberate stop, interrupted when Snakemake was told
       to stop (Ctrl-C or a kill: the row says stopped, or the console shows a stop line), else failed;
    3. without a record: finished on a 100% line or "Nothing to be done" with no error block; after
       "Exiting because a job execution failed" or a stop line, as for a failure in 2; else unknown;
    4. the last attempt's exit line: 0 is finished on a 100% line or "Nothing to be done", else unknown;
       non-zero as for a failure in 2;
    5. no exit line: unknown when launch.json names another host or screen is not installed here
       (cannot_see says which), else running while the record's screen session lives, else interrupted.
    The failed jobs come from the console; the outcome row names them only when the console does not.
    """
    record = Path(record) if record else None
    info = _read_json(record / "launch.json") if record else {}
    if launch_dir is None and info.get("launch_dir"):
        launch_dir = Path(info["launch_dir"])
    launch_dir = Path(launch_dir) if launch_dir else None
    if output_dir is None and record is not None:
        output_dir = _record_output_dir(record, info, launch_dir)
    output_dir = Path(output_dir) if output_dir else None
    degraded = record is None
    cannot_see = list(DEGRADED_CANNOT_SEE) if degraded else []
    pids = live_snakemake_pids(launch_dir) if degraded and launch_dir else []
    if degraded:  # see 1. above: a run seen by its process takes nothing from the newest log
        console = _newest_snakemake_log(launch_dir) if launch_dir and not pids else None
        attempts: list[Attempt] = []
        name = _LOG_NAME.match(console.name) if console else None
        started = f"{name[1]} {name[2]}:{name[3]}:{name[4]}" if name else None
    else:
        console = record / "console.log"
        attempts = read_status(record / "status.txt")
        started = attempts[-1].started if attempts else None
    lines = _read_lines(console)
    sections = [lines] if degraded else split_attempts(lines)  # a Snakemake log holds a single run
    last = parse_console(sections[-1]) if lines else None
    if output_dir is None:
        cannot_see.append("the output folder (stage files and the outcome file)")

    problem = match_problem(monitor, last, launch_dir) if last else None
    outcome = read_outcome(output_dir, monitor) if output_dir and not pids else None  # see 1. above
    if outcome is not None and _ended_before(outcome, started):
        outcome = None  # written by an earlier run in the same output folder
    # Snakemake was told to stop: a stop line in the console, or the outcome row says so
    told_to_stop = (last is not None and last.told_to_stop) or (outcome is not None and outcome["outcome"] == "stopped")
    if pids:  # degraded: a run is going in the launch folder, whatever its log or an outcome row says
        state = "running"
    elif outcome is not None:
        if outcome["outcome"] == "success":
            state, problem = "finished", None
        else:
            if problem is None:  # the console names no failed job, so the row's jobs are used
                blocks = _outcome_blocks(outcome)
                evidence = _Evidence(monitor, last.lines if last else [], launch_dir)
                problem = evidence.stop(blocks) or evidence.failure(blocks[:1])
            state = _ended_state(problem, told_to_stop)
    elif degraded:
        if last and (last.complete_100 or last.nothing_to_do) and not last.errors:
            state, problem = "finished", None
        elif last and (last.exiting_failed or last.told_to_stop):
            state = _ended_state(problem, told_to_stop)
        else:
            state = "unknown"
    elif attempts and attempts[-1].exit is not None:
        if attempts[-1].exit == 0:
            complete = last is not None and (last.complete_100 or last.nothing_to_do)
            state, problem = ("finished", None) if complete else ("unknown", problem)
        else:
            state = _ended_state(problem, told_to_stop)
    else:
        session, host = info.get("screen_session"), info.get("host")
        if isinstance(host, str) and host and host != this_host():
            state = "unknown"
            cannot_see.append(f"the screen session (the run was started on another host: {host})")
        elif session and not screen_installed():
            state = "unknown"
            cannot_see.append("screen sessions (screen is not installed here)")
        else:
            state = ("running" if screen_alive(session) else "interrupted") if session else "unknown"
    if state == "interrupted" and told_to_stop and not _is_stop(problem):
        problem = _problem("stopped_by_signal", None, [],
                           "Snakemake was told to stop (Ctrl-C, or a kill signal), so the jobs it cut short show as failed",
                           "Ask the user whether the stop was intended; to go on, resume the run")
    if state == "failed" and problem is None:
        log = (outcome or {}).get("snakemake_log") or (console if lines else None)
        logs = [str(log)] if log else []
        problem = _problem("failure", None, logs, "Snakemake ended with an error outside any job",
                           "Read the end of the log named above" if logs else "Read the console")

    stages = []
    if output_dir is not None:
        # Jobs finished in earlier attempts count for the stages; failures count from the last attempt only.
        everything = parse_console(lines) if last is not None and len(sections) > 1 else last
        config = None if degraded else _record_config(record)
        applicable, notes = applicable_stages(monitor, config)
        cannot_see.extend(notes)
        stages = stage_states(dict(monitor, stages=applicable), output_dir,
                              replace(last, finished=everything.finished) if last else None, state)

    done = last.done_steps if last else None
    total = last.total_steps if last else None
    return {
        "template_version": TEMPLATE_VERSION,
        "workflow": monitor["workflow"],
        "record": str(record) if record else None,
        "output_dir": str(output_dir) if output_dir else None,
        "console": str(console) if console is not None and console.is_file() else None,
        "state": state,
        "snakemake_pids": pids,
        "attempts": [dict(asdict(attempt), elapsed=_elapsed(attempt)) for attempt in attempts],
        "steps": {"done": done, "total": total,
                  "percent": round(100 * done / total) if done is not None and total else None},
        "stages": stages,
        "last_finished": [{"rule": rule, "jobid": jobid, "time": time}
                          for rule, jobid, time in (last.finished[-5:] if last else [])],
        "problem": problem,
        "outcome": outcome,
        "degraded": degraded,
        "cannot_see": cannot_see,
    }


# ------------------------------------------------------------------ the output

def render_text(payload: dict) -> str:
    out = [f"{payload['workflow']} run: {payload['state']}"]
    if payload["snakemake_pids"]:
        out.append("degraded: no run record, so the state comes from the live Snakemake process, and no log is read")
    elif payload["degraded"]:
        out.append("degraded: no run record, so this comes from Snakemake's own log")
    for key, label in (("record", "record"), ("output_dir", "output folder"), ("console", "console")):
        if payload[key]:
            out.append(f"{label}: {payload[key]}")
    if payload["snakemake_pids"]:
        out.append(f"live Snakemake process in the launch folder: PID {', '.join(map(str, payload['snakemake_pids']))}")
    steps = payload["steps"]
    if steps["total"] is not None:
        percent = f" ({steps['percent']}%)" if steps["percent"] is not None else ""
        out.append(f"steps: {'?' if steps['done'] is None else steps['done']} of {steps['total']}{percent}")
    for number, attempt in enumerate(payload["attempts"], 1):
        end = "no exit yet" if attempt["exit"] is None else f"exit {attempt['exit']} at {attempt['ended']}"
        elapsed = f", elapsed {_clock(attempt['elapsed'])}" if attempt.get("elapsed") is not None else ""
        out.append(f"attempt {number}: started {attempt['started']}, {end}{elapsed}")
    if payload["stages"]:
        out.append("stages:")
        width = max(len(stage["name"]) for stage in payload["stages"])
        for stage in payload["stages"]:
            values = "".join(f"; {label}={value}" for label, value in stage["values"].items())
            out.append(f"  {stage['state']:<8} {stage['name']:<{width}}  {stage['evidence']}{values}")
    if payload["last_finished"]:
        out.append("last finished:")
        out += [f"  {job['time'] or '?'}  {job['rule']} (jobid {job['jobid']})" for job in payload["last_finished"]]
    problem = payload["problem"]
    if problem:
        rule = f" in rule {problem['rule']}" if problem["rule"] else ""
        out.append(f"problem: {problem['kind'].replace('_', ' ')}{rule}")
        out.append(f"  reason: {problem['reason']}")
        out += [f"  log: {log}" for log in problem["logs"]]
        out.append(f"  next step: {problem['next_step']}")
    if payload["outcome"]:
        out.append(f"outcome file: {payload['outcome']['outcome']}, finished {payload['outcome']['finished']}")
    if payload["cannot_see"]:
        out.append("cannot see: " + "; ".join(payload["cannot_see"]))
    return "\n".join(out)


def _refuse(message: str) -> int:
    print(f"status.py: error: {message}", file=sys.stderr)
    return 2


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Report where a workflow run stands.")
    where = parser.add_mutually_exclusive_group(required=True)
    where.add_argument("--record", type=Path, metavar="DIR", help="a run record, <output>/bioflux/runs/<id>")
    where.add_argument("--output-dir", type=Path, metavar="DIR",
                       help="an output folder: its newest run record; without one, Snakemake's log under the current folder")
    where.add_argument("--launch-dir", type=Path, metavar="DIR",
                       help="the folder Snakemake ran in, for a run started without launch.py")
    parser.add_argument("--monitor", type=Path, metavar="PATH", default=Path(__file__).resolve().parent / "monitor.yaml",
                        help="default: monitor.yaml next to this script")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    args = parser.parse_args(argv)
    folder = args.record or args.output_dir or args.launch_dir
    if not folder.is_dir():
        return _refuse(f"{folder} is not a folder")
    try:
        monitor = load_monitor(args.monitor)
    except ValueError as exc:
        return _refuse(str(exc))
    record, launch_dir = args.record, args.launch_dir
    if args.output_dir is not None:
        record = _newest_record(args.output_dir)
        if record is None:
            launch_dir = Path.cwd()  # a run started by hand from here, as from the repository
    payload = summarize(record, args.output_dir, launch_dir, monitor)
    print(json.dumps(payload, indent=2) if args.json else render_text(payload))
    return 0


if __name__ == "__main__":
    sys.exit(main())

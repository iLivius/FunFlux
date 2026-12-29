# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Start (or resume) a workflow run inside a screen session, with a run record the status script reads.

The run outlives the agent session that started it. launch.py writes the record into
<output>/bioflux/runs/<YYYYmmdd-HHMMSS>-<name>/ (command.txt, config.yaml, code.txt, host.txt,
launch.json, run.sh, console.log, status.txt, summary.json) and one row per started attempt (conda prefix stored as a resolved absolute path) into
$BIOFLUX_CONFIG_DIR/runs.tsv (default ~/.config/bioflux/runs.tsv). It never deletes anything.
The launch folder is the repository, and the output folder is the config's launch.output_dir_key
value from tools/monitor.yaml, relative to the repository when not absolute. launch.json records the
host and the TMPDIR the run gets (--tmpdir, else machine.json's tmpdir, else the inherited TMPDIR).

Usage: launch.py --config PATH --name NAME [--cores N] [--resume] [--accept-warnings] [--summarize-at-end]
                 [--dry-run] [--json] [--python PATH] [--tmpdir DIR] [--conda-prefix DIR] [--monitor PATH]
                 [--repo DIR] [-- SNAKEMAKE_ARGS...]

Exit 0: started, or shown with --dry-run. Exit 1: the preflight warns and --accept-warnings is missing.
Exit 2: refused (the message says why). Refusals, in this order: bad arguments, including
--delete-all-output, --delete-temp-output, --directory or -d after -- (deleting outputs is the user's
job, and a different folder would move .snakemake away from the lock check); an unusable machine.json
(a tmpdir, conda_prefix or downloads_dir that is not text); the cleaned marker;
nothing to resume (--resume without a record), a --name that differs from the resumed run's recorded
name, or a resume of a record started on another host whose
last attempt has no exit line; TMPDIR too long; a preflight FAIL (a WARN needs --accept-warnings);
another active run on the same output folder, or a lock while a run started by launch.py or a
Snakemake process of yours is active in the launch folder; a stale lock without --resume; an active
run on the same conda prefix that has not yet finished the exclusive rule. --dry-run runs the
read-only preflight and the same refusals, shows the plan beginning "would start" with a preflight block,
and creates nothing. With unaccepted warnings it still shows the whole plan and exits 1.

With --resume the newest record is reused and keeps its name (a --name equal to it is fine): the logs of the failed jobs go to failed_logs/attempt-<n>/, a
stale lock is cleared with "snakemake --unlock" (after a second look for live Snakemake), and attempt n+1 runs with --rerun-incomplete.
launch.json is rewritten with the new attempt's values (its screen session in particular).

--json prints one JSON object instead of text, with the same exit codes. Keys:
  result          "started", "would_start", "needs_accept_warnings" or "refused"
  reason          why it did not start (text), else null
  name, workflow  the run name and the workflow named in monitor.yaml (null until the monitor is read)
  attempt         the attempt number, 1 for a new run
  record          the run record folder, null when none is made or planned
  session         the screen session name, and "attach": "screen -r <session>"
  status_command  "python tools/status.py --record <record>"
  output_dir, launch_dir, command (the Snakemake argv), unlock (true when a stale lock would be cleared)
  preflight       the preflight's own JSON (workflow, checks, ...), null when it did not run;
                  present on every refusal that comes after it (a FAIL, a WARN, a lock, ...)
Bad command-line arguments are reported by argparse on stderr, as text, with exit 2.

Standard library plus PyYAML.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python -I, which leaves the folder out
from preflight_lib import (
    config_dir,
    dotted_get,
    load_machine_facts,
    read_meminfo_total_gb,
)
from status import (
    _newest_record,
    _same_folder,
    live_snakemake_pids,
    load_monitor,
    parse_console,
    read_status,
    screen_alive,
    screen_listing,
    split_attempts,
)

TEMPLATE_VERSION = "0.2.1"  # the version of the template files this launch.py came from

REGISTRY_HEADER = ["started", "workflow", "name", "output_dir", "record", "screen_session", "conda_prefix",
                   "launch_dir"]
NAME_PATTERN = re.compile(r"[A-Za-z0-9_-]+")
ATTEMPT_LINE = re.compile(r"^### bioflux attempt (\d+)")
STARTED_LINE = re.compile(r"^started \d{4}-\d{2}-\d{2} ")
# Snakemake arguments refused after --, with the shortest prefix argparse accepts for each.
REFUSED_LONG = (("--delete-all-output", "--delete-a"), ("--delete-temp-output", "--delete-t"),
                ("--directory", "--di"))
SNAKEMAKE_FLAGS = set("hntkfFlSDvpa")  # Snakemake's short options that take no value, as in -nd


# ------------------------------------------------------------------ the command and the record

def build_snakemake_argv(python: str, snakefile: str, config: Path, cores: int, sdm: str | None,
                         conda_prefix: str | None, resume: bool, extra: list[str]) -> list[str]:
    argv = [python, "-u", "-m", "snakemake", "-s", snakefile, "--configfile", str(config)]
    if sdm:
        argv += ["--sdm", sdm]
    if conda_prefix:
        argv += ["--conda-prefix", conda_prefix]
    argv += ["--cores", str(cores), "--keep-going"]
    if resume:
        argv.append("--rerun-incomplete")
    return argv + list(extra)


def _record_candidates(output_dir: Path, name: str, now: datetime):
    base = Path(output_dir) / "bioflux" / "runs" / f"{now:%Y%m%d-%H%M%S}-{name}"
    yield base
    number = 2
    while True:
        yield base.with_name(f"{base.name}-{number}")
        number += 1


def free_record_path(output_dir: Path, name: str, now: datetime) -> Path:
    """The folder make_record_dir would create, without creating it."""
    return next(path for path in _record_candidates(output_dir, name, now) if not path.exists())


def make_record_dir(output_dir: Path, name: str, now: datetime) -> Path:
    for path in _record_candidates(output_dir, name, now):
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            path.mkdir()
        except FileExistsError:
            continue
        return path
    raise AssertionError("unreachable")  # pragma: no cover


def _git(repo: Path, *git_args: str) -> str | None:
    try:
        proc = subprocess.run(["git", "-C", str(repo), "--no-optional-locks", *git_args],
                              capture_output=True, text=True, timeout=30, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    return proc.stdout.strip() if proc.returncode == 0 else None


def _code_text(repo: Path) -> str:
    top = _git(repo, "rev-parse", "--show-toplevel")
    if top is None or Path(top).resolve() != Path(repo).resolve():
        return "not a git checkout\n"  # no repository here, or this folder sits inside someone else's
    changed = _git(repo, "status", "--porcelain")
    changes = "unknown" if changed is None else (f"{len(changed.splitlines())} paths differ from the commit"
                                                 if changed else "none")
    return (f"describe: {_git(repo, 'describe', '--tags', '--always') or 'unknown'}\n"
            f"commit: {_git(repo, 'rev-parse', 'HEAD') or 'unknown (no commit yet)'}\n"
            f"changes: {changes}\n")


def _citation_version(repo: Path) -> str:
    """The version line of the repository's CITATION.cff; "unknown" when the file or the line is missing."""
    try:
        text = (Path(repo) / "CITATION.cff").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return "unknown"
    match = re.search(r"^version:\s*['\"]?([^'\"\s]+)", text, re.MULTILINE)
    return match.group(1) if match else "unknown"


def _snakemake_version(python: str) -> str:
    try:
        proc = subprocess.run([python, "-m", "snakemake", "--version"], capture_output=True, text=True,
                              timeout=60, check=False)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    lines = proc.stdout.strip().splitlines()
    return lines[-1].strip() if proc.returncode == 0 and lines else "unknown"


def _host_text() -> str:
    try:
        memory = f"{read_meminfo_total_gb():.1f}"
    except (OSError, ValueError, RuntimeError):
        memory = "unknown"
    return f"hostname: {socket.gethostname()}\ncores: {os.cpu_count()}\nmemory_gb: {memory}\n"


def write_record(record: Path, *, argv: list[str], config: Path, repo: Path, info: dict) -> None:
    record = Path(record)
    (record / "command.txt").write_text(shlex.join(argv) + "\n")
    shutil.copyfile(config, record / "config.yaml")
    (record / "code.txt").write_text(_code_text(repo) + f"version: {_citation_version(repo)}\n"
                                         f"snakemake: {_snakemake_version(argv[0])}\n")
    (record / "host.txt").write_text(_host_text())
    (record / "launch.json").write_text(json.dumps(info, indent=2) + "\n")


def _dq(text: str) -> str:
    """Text inside double quotes for bash."""
    return '"' + re.sub(r'(["\\$`])', r"\\\1", text) + '"'


def inner_script(*, record: Path, launch_dir: Path, python: str, argv: list[str], tmpdir: str | None,
                 attempt: int, summarize: bool, output_dir: Path) -> str:
    """The run.sh that screen runs. python is the argv's interpreter and is not needed again here."""
    console = shlex.quote(str(Path(record) / "console.log"))
    status = shlex.quote(str(Path(record) / "status.txt"))
    stamp = "$(date '+%F %T')"
    lines = ["#!/usr/bin/env bash", f"cd {shlex.quote(str(launch_dir))} || exit 1"]
    if tmpdir:
        lines.append(f"export TMPDIR={shlex.quote(tmpdir)}")
    lines += [f'echo "### bioflux attempt {attempt} started {stamp}" >> {console}',
              f'echo "started {stamp}" >> {status}',
              f"{shlex.join(argv)} >> {console} 2>&1",
              "code=$?",
              f'echo "exit $code {stamp}" >> {status}']
    if summarize:
        summary = shlex.quote(str(Path(record) / "summary.json"))
        errors = shlex.quote(str(Path(record) / "summary.err"))
        lines.append(f'claude -p {_dq(f"/summarize {output_dir}")} --allowedTools Read --output-format json'
                     f" > {summary} 2> {errors} || true")
    lines.append("exit $code")
    return "\n".join(lines) + "\n"


def failed_logs_from_console(console: Path, launch_dir: Path) -> list[Path]:
    """The logs of the error blocks in the console's last attempt, relative ones resolved against launch_dir."""
    try:
        lines = Path(console).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []
    logs: list[Path] = []
    for block in parse_console(split_attempts(lines)[-1]).errors:
        for text in block.logs:
            path = Path(text)
            path = path if path.is_absolute() else Path(launch_dir) / path
            if path not in logs:
                logs.append(path)
    return logs


def unlock(python: str, launch_dir: Path, snakefile: str, config: Path) -> None:
    subprocess.run([python, "-u", "-m", "snakemake", "--unlock", "-s", snakefile, "--configfile", str(config)],
                   cwd=launch_dir, capture_output=True, text=True, check=True)


# ------------------------------------------------------------------ the registry and screen

def registry_path() -> Path:
    return config_dir() / "runs.tsv"


def _field(value) -> str:
    return re.sub(r"[\t\r\n]+", " ", "" if value is None else str(value))


def append_registry(row: dict) -> None:
    path = registry_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    line = "\t".join(_field(row.get(key)) for key in REGISTRY_HEADER) + "\n"
    if not path.exists() or path.stat().st_size == 0:
        line = "\t".join(REGISTRY_HEADER) + "\n" + line
    with open(path, "a", encoding="utf-8") as handle:
        handle.write(line)


def active_runs() -> list[dict]:
    """Registry rows whose screen session is alive."""
    try:
        lines = registry_path().read_text(encoding="utf-8").splitlines()
    except OSError:
        return []
    rows = []
    listing = screen_listing()  # one `screen -ls` for every row
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) != len(REGISTRY_HEADER):
            continue
        row = dict(zip(REGISTRY_HEADER, parts, strict=True))
        if row["screen_session"] and screen_alive(row["screen_session"], listing):
            rows.append(row)
    return rows


def start_screen(session: str, script: Path) -> None:
    subprocess.run(["screen", "-dmS", session, "bash", str(script)], check=True)


def run_preflight(repo: Path, config: Path, python: str, tmpdir: str | None = None) -> tuple[int, dict]:
    """Run <repo>/tools/preflight.py --json. Anything but a readable report counts as a FAIL."""
    env = dict(os.environ, TMPDIR=tmpdir) if tmpdir else None
    stderr = ""
    try:
        proc = subprocess.run([python, str(Path(repo) / "tools" / "preflight.py"), "--config", str(config), "--json"],
                              cwd=repo, capture_output=True, text=True, env=env, check=False)
        stderr = proc.stderr
        report = json.loads(proc.stdout)
        if not isinstance(report, dict) or not isinstance(report.get("checks"), list):
            raise TypeError("no checks in the report")
    except (OSError, ValueError, TypeError) as exc:
        message = f"could not run or read it: {exc}"
        tail = "\n".join(stderr.strip().splitlines()[-20:])
        if tail:
            message += f"\nits last stderr lines:\n{tail}"
        return 2, {"checks": [{"name": "preflight", "status": "FAIL", "message": message,
                               "fix": "run tools/preflight.py by hand and fix what it reports"}]}
    return (proc.returncode if proc.returncode in (0, 1, 2) else 2), report


# ------------------------------------------------------------------ the launch

class Refusal(Exception):
    def __init__(self, code: int, result: str, reason: str, workflow: str | None = None,
                 preflight: dict | None = None):
        super().__init__(reason)
        self.code, self.result, self.reason = code, result, reason
        self.workflow, self.preflight = workflow, preflight


@dataclass
class Plan:
    name: str
    workflow: str
    attempt: int
    record: Path
    session: str
    launch_dir: Path
    output_dir: Path
    argv: list[str]
    info: dict
    unlock: bool
    resume: bool
    preflight: dict | None
    needs_accept: str | None = None  # the warnings text, when --accept-warnings is missing (dry run only)
    config: Path = field(default_factory=Path)
    snakefile: str = ""
    python: str = ""


def _name(text: str) -> str:
    if not NAME_PATTERN.fullmatch(text):
        raise argparse.ArgumentTypeError("use letters, digits, '_' and '-' only")
    return text


def _parser() -> argparse.ArgumentParser:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(prog="launch.py", description="Start a workflow run in a screen session.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--name", type=_name, required=True, help="short run name, [A-Za-z0-9_-]+")
    parser.add_argument("--cores", type=int, help="default: the config's cores_key from monitor.yaml")
    parser.add_argument("--resume", action="store_true", help="start the next attempt in the newest record")
    parser.add_argument("--accept-warnings", action="store_true", help="start although the preflight warns")
    parser.add_argument("--summarize-at-end", action="store_true", help="run claude -p /summarize when the run ends")
    parser.add_argument("--dry-run", action="store_true", help="show the plan and the preflight, create nothing")
    parser.add_argument("--json", action="store_true", help="print one JSON object instead of text")
    parser.add_argument("--python", default=sys.executable, help="default: this interpreter")
    parser.add_argument("--tmpdir", help="TMPDIR for the run, default: tmpdir in machine.json, else the inherited one")
    parser.add_argument("--conda-prefix", help="default: conda_prefix in machine.json")
    parser.add_argument("--monitor", type=Path, default=here / "monitor.yaml", help="default: tools/monitor.yaml")
    parser.add_argument("--repo", type=Path, default=here.parent, help="the launch folder, default: above tools/")
    return parser


def _record_host(record: Path) -> str | None:
    """The host in a record's launch.json, None when it names none."""
    try:
        info = json.loads((record / "launch.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    host = info.get("host") if isinstance(info, dict) else None
    return host if isinstance(host, str) and host else None


def _record_name(record: Path) -> str | None:
    """The run name in a record's launch.json, None when it names none."""
    try:
        info = json.loads((record / "launch.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    name = info.get("name") if isinstance(info, dict) else None
    return name if isinstance(name, str) and name else None


def refused_extra(extra: list[str]) -> tuple[str, str] | None:
    """The first Snakemake argument after -- that launch.py refuses, as (the argument, the option it
    means), also when argparse would read it as an abbreviation (--delete-all, --dir) or a cluster (-nd)."""
    for word in extra:
        if word.startswith("--"):
            key = word.split("=", 1)[0]
            for full, shortest in REFUSED_LONG:
                if key.startswith(shortest) and full.startswith(key):
                    return word, full
        elif word[:1] == "-" and word[1:2].isalpha():
            for letter in word[1:]:
                if letter == "d":
                    return word, "--directory"
                if letter not in SNAKEMAKE_FLAGS:
                    break
    return None


def _attempts_so_far(record: Path) -> int:
    def lines(name: str) -> list[str]:
        try:
            return (record / name).read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            return []
    marked = [int(m[1]) for line in lines("console.log") if (m := ATTEMPT_LINE.match(line))]
    started = sum(1 for line in lines("status.txt") if STARTED_LINE.match(line.strip()))
    return max(max(marked, default=0), started)


def _resolve_prefix(prefix: str | None, base: str | Path | None) -> str | None:
    """A conda prefix as an absolute, normalized path: ~ expanded, a relative one taken from base (or the
    current folder), symbolic links resolved."""
    if not prefix:
        return None
    return os.path.realpath(os.path.join(str(base or "."), os.path.expanduser(prefix)))


def _failing_text(report: dict, statuses: tuple[str, ...]) -> str:
    lines = []
    for check in report["checks"]:
        if check.get("status") in statuses:
            lines.append(f"{check['status']}  {check.get('name')}: {check.get('message')}")
            if check.get("fix"):
                lines.append(f"      fix: {check['fix']}")
    return "\n".join(lines)


def _exclusive_refusal(rule: str, record: str, conda_prefix: str | None, others: list[dict]) -> str | None:
    for other in others:
        if (not conda_prefix or _same_folder(other["record"], record)
                or _resolve_prefix(other.get("conda_prefix"), other.get("launch_dir")) != conda_prefix):
            continue
        try:
            lines = (Path(other["record"]) / "console.log").read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            lines = []
        if not any(done[0] == rule for done in parse_console(split_attempts(lines)[-1]).finished):
            return (f"another run on the conda prefix {conda_prefix} has not finished {rule} yet "
                    f"(its record: {other['record']}); wait for it, then start this one")
    return None


def _check_running(refuse, args: argparse.Namespace, settings: dict, launch_dir: Path, output_dir: Path,
                   resume_record: Path | None, conda_prefix: str | None) -> bool:
    """Refusals 5 to 7: runs and locks in the way. Returns whether a stale lock is to be cleared."""
    others = active_runs()
    for row in others:
        if _same_folder(row.get("output_dir", ""), str(output_dir)):
            raise refuse(2, "refused", f"a run is already active on the output folder {output_dir} "
                                       f"(its record: {row['record']}); wait for it or stop it first")
    locks = launch_dir / ".snakemake" / "locks"
    locked = locks.is_dir() and any(locks.iterdir())
    if locked:
        for row in others:
            if _same_folder(row.get("launch_dir", ""), str(launch_dir)):
                raise refuse(2, "refused", f"a run is already active in {launch_dir} (it holds {locks}; "
                                           f"its record: {row['record']}); wait for it or stop it first")
        pids = live_snakemake_pids(launch_dir)
        if pids:
            raise refuse(2, "refused", f"a Snakemake process is already active in {launch_dir} "
                                       f"(PID {', '.join(map(str, pids))}); wait for it or stop it first")
        if not args.resume:
            raise refuse(2, "refused",
                         f"stale lock in {launch_dir}: no run started by launch.py and no Snakemake process of "
                         "yours is active there; if no other user runs Snakemake in this folder, --resume clears "
                         f"the lock and continues the newest record in {output_dir / 'bioflux' / 'runs'}")
    rule = settings.get("exclusive_until_rule")
    if rule:
        reason = _exclusive_refusal(rule, str(resume_record or ""), conda_prefix, others)
        if reason:
            raise refuse(2, "refused", reason)
    return bool(locked)


def _make_plan(args: argparse.Namespace, extra: list[str]) -> Plan:
    """Every refusal, in order. Read-only: nothing is created here."""
    seen: dict = {"workflow": None, "preflight": None}

    def refuse(code: int, result: str, reason: str) -> Refusal:
        return Refusal(code, result, reason, seen["workflow"], seen["preflight"])

    refused = refused_extra(extra)
    if refused and refused[1] == "--directory":
        raise refuse(2, "refused", f"{refused[0]} after -- would make Snakemake run in another folder and move "
                                   ".snakemake away from the launch folder, where launch.py checks the lock; "
                                   "launch.py always runs Snakemake in the repository")
    if refused:
        raise refuse(2, "refused", f"{refused[0]} after -- would make Snakemake delete outputs ({refused[1]}); "
                                   "deleting outputs is the user's job: show the user the command instead")
    try:
        facts = load_machine_facts()
    except (ValueError, OSError) as exc:
        raise refuse(2, "refused", f"machine.json cannot be used: {exc}; repair or remove the file") from exc
    for key in ("tmpdir", "conda_prefix", "downloads_dir"):
        if facts.get(key) is not None and not isinstance(facts[key], str):
            raise refuse(2, "refused", f"machine.json: {key} must be a folder path (text); repair or remove the file")
    try:
        monitor = load_monitor(args.monitor)
        config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    except (ValueError, OSError, yaml.YAMLError) as exc:
        raise refuse(2, "refused", f"cannot read the monitor file or the config: {exc}") from exc
    if not isinstance(config, dict):
        raise refuse(2, "refused", f"{args.config} must contain a YAML mapping")
    settings = monitor["launch"]
    seen["workflow"] = monitor["workflow"]
    launch_dir = args.repo.resolve()
    config_path = args.config.resolve()
    out_value = dotted_get(config, settings["output_dir_key"])
    if not isinstance(out_value, str) or not out_value:
        raise refuse(2, "refused", f"{args.config} has no {settings['output_dir_key']} (the output folder)")
    output_dir = Path(out_value) if Path(out_value).is_absolute() else launch_dir / out_value
    cores = args.cores if args.cores is not None else (
        dotted_get(config, settings["cores_key"]) if settings.get("cores_key") else None)
    if isinstance(cores, bool) or not isinstance(cores, int) or cores < 1:
        raise refuse(2, "refused", "no usable core count: pass --cores N")
    tmpdir = args.tmpdir or facts.get("tmpdir") or None
    conda_prefix = _resolve_prefix(args.conda_prefix or facts.get("conda_prefix"), launch_dir)

    marker = settings.get("cleaned_marker")
    if marker and (output_dir / marker).exists():
        raise refuse(2, "refused", f"{output_dir} was cleaned ({marker} exists); use a new output folder")
    resume_record = None
    if args.resume:
        resume_record = _newest_record(output_dir)
        if resume_record is None:
            raise refuse(2, "refused", f"nothing to resume: no run record under {output_dir / 'bioflux' / 'runs'}")
        recorded = _record_name(resume_record)
        if recorded and recorded != args.name:
            raise refuse(2, "refused", f"a resumed run keeps its name {recorded}")
        host, attempts = _record_host(resume_record), read_status(resume_record / "status.txt")
        if host and host != socket.gethostname() and (not attempts or attempts[-1].exit is None):
            raise refuse(2, "refused", f"the newest run record {resume_record} was started on the host {host} and "
                                       "its last attempt has no exit line, so that run may still be live there; "
                                       f"check that run on {host} first")
    limit = settings.get("tmpdir_max_length")
    effective_tmp = tmpdir or os.environ.get("TMPDIR") or None
    if limit and effective_tmp and len(os.fsencode(effective_tmp)) > limit:
        raise refuse(2, "refused", f"TMPDIR is {len(os.fsencode(effective_tmp))} bytes, the limit is {limit}; "
                                    "pass a shorter --tmpdir")

    code, report = run_preflight(args.repo, config_path, args.python, tmpdir)
    seen["preflight"] = report
    if code == 2 or any(c.get("status") == "FAIL" for c in report["checks"]):
        raise refuse(2, "refused", "the preflight reports failures:\n" + _failing_text(report, ("FAIL",)))
    warning = None
    if (code == 1 or any(c.get("status") == "WARN" for c in report["checks"])) and not args.accept_warnings:
        warning = ("the preflight warns:\n" + _failing_text(report, ("WARN",))
                   + "\nRead them, then run again with --accept-warnings to start anyway")
        if not args.dry_run:
            raise refuse(1, "needs_accept_warnings", warning)

    try:
        locked = _check_running(refuse, args, settings, launch_dir, output_dir, resume_record, conda_prefix)
    except Refusal:
        if warning:
            raise refuse(1, "needs_accept_warnings", warning) from None  # the warning comes first in the order
        raise

    now = datetime.now()
    attempt = _attempts_so_far(resume_record) + 1 if resume_record else 1
    record = resume_record or free_record_path(output_dir, args.name, now)
    session = f"bioflux-{record.name}" + (f"-a{attempt}" if attempt > 1 else "")
    snakefile = settings["snakefile"]
    argv = build_snakemake_argv(args.python, snakefile, config_path, cores, settings.get("sdm"), conda_prefix,
                                args.resume, extra)
    info = {"workflow": monitor["workflow"], "name": args.name, "launch_dir": str(launch_dir),
            "output_dir": out_value, "screen_session": session, "config": str(config_path),
            "conda_prefix": conda_prefix, "tmpdir": effective_tmp, "cores": cores,
            "template_version": TEMPLATE_VERSION,
            "monitor_template_version": monitor["template_version"], "host": socket.gethostname()}
    return Plan(args.name, monitor["workflow"], attempt, record, session, launch_dir, output_dir, argv, info,
                unlock=bool(locked and args.resume), resume=args.resume, preflight=report, config=config_path,
                snakefile=snakefile, python=args.python,
                needs_accept=warning)


def _copy_failed_logs(plan: Plan) -> None:
    logs = failed_logs_from_console(plan.record / "console.log", plan.launch_dir)
    target = plan.record / "failed_logs" / f"attempt-{plan.attempt - 1}"
    for log in logs:
        if not log.is_file():
            continue
        target.mkdir(parents=True, exist_ok=True)
        destination, number = target / log.name, 2
        while destination.exists():
            destination, number = target / f"{log.name}.{number}", number + 1
        shutil.copy2(log, destination)


def _start(plan: Plan, args: argparse.Namespace) -> None:
    if plan.resume and plan.unlock:
        pids = live_snakemake_pids(plan.launch_dir)
        if pids:
            raise Refusal(2, "refused", f"a Snakemake process is already active in {plan.launch_dir} "
                                        f"(PID {', '.join(map(str, pids))}); not unlocking",
                          plan.workflow, plan.preflight)
        # before anything is written: a failed unlock leaves the record and the registry as they were
        unlock(plan.python, plan.launch_dir, plan.snakefile, plan.config)
    if not plan.resume:
        plan.record = make_record_dir(plan.output_dir, plan.name, datetime.now())
    row = {"started": datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "workflow": plan.workflow,
           "name": plan.name, "output_dir": str(plan.output_dir), "record": str(plan.record),
           "screen_session": plan.session, "conda_prefix": plan.info["conda_prefix"],
           "launch_dir": str(plan.launch_dir)}
    try:
        append_registry(row)  # before the start: a run without a row would look like a stale lock
    except OSError as exc:
        made = "reused" if plan.resume else "created"
        raise Refusal(2, "refused", f"cannot write {registry_path()}: {exc}; the record folder {plan.record} was "
                                    f"{made} but no run was started", plan.workflow, plan.preflight) from exc
    if plan.resume:
        record_config = plan.record / "config.yaml"
        if not record_config.exists() or record_config.read_bytes() != plan.config.read_bytes():
            shutil.copyfile(plan.config, plan.record / f"config-attempt-{plan.attempt}.yaml")
        with open(plan.record / "command.txt", "a", encoding="utf-8") as handle:
            handle.write(shlex.join(plan.argv) + "\n")
        (plan.record / "launch.json").write_text(json.dumps(plan.info, indent=2) + "\n")
        _copy_failed_logs(plan)
    else:
        write_record(plan.record, argv=plan.argv, config=plan.config, repo=plan.launch_dir, info=plan.info)
    script = plan.record / "run.sh"
    script.write_text(inner_script(record=plan.record, launch_dir=plan.launch_dir, python=plan.python,
                                   argv=plan.argv, tmpdir=plan.info["tmpdir"], attempt=plan.attempt,
                                   summarize=args.summarize_at_end, output_dir=plan.output_dir))
    start_screen(plan.session, script)


def _payload(result: str, reason: str | None, args: argparse.Namespace, plan: Plan | None,
             refusal: Refusal | None = None) -> dict:
    data = {"result": result, "reason": reason, "name": args.name, "workflow": None, "attempt": None,
            "record": None, "session": None, "attach": None, "status_command": None, "output_dir": None,
            "launch_dir": None, "command": None, "unlock": None, "preflight": None}
    if refusal is not None:
        data.update(workflow=refusal.workflow, preflight=refusal.preflight)
    if plan is not None:
        data.update(workflow=plan.workflow, attempt=plan.attempt, record=str(plan.record), session=plan.session,
                    attach=f"screen -r {shlex.quote(plan.session)}",
                    status_command=f"python tools/status.py --record {shlex.quote(str(plan.record))}",
                    output_dir=str(plan.output_dir), launch_dir=str(plan.launch_dir), command=plan.argv,
                    unlock=plan.unlock, preflight=plan.preflight)
    return data


def _text(data: dict, plan: Plan) -> str:
    verb = "started" if data["result"] == "started" else "would start"
    lines = [f"{verb} {plan.workflow} run '{plan.name}', attempt {plan.attempt}",
             f"record:  {plan.record}", f"session: {plan.session}",
             f"command: {shlex.join(plan.argv)}"]
    if plan.unlock:
        lines.append("unlock:  the stale lock is cleared with snakemake --unlock first")
    if plan.preflight:
        lines.append("preflight:")
        for check in plan.preflight["checks"]:
            lines.append(f"  {check.get('status')}  {check.get('name')}: {check.get('message')}")
            if check.get("status") in ("WARN", "FAIL") and check.get("fix"):
                lines.append(f"        fix: {check['fix']}")
    if plan.needs_accept:
        lines.append("not started: run again with --accept-warnings to start with these warnings")
    lines += [f"attach:  {data['attach']}", f"status:  {data['status_command']}"]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    extra: list[str] = []
    if "--" in argv:
        split = argv.index("--")
        argv, extra = argv[:split], argv[split + 1:]
    try:
        args = _parser().parse_args(argv)
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 2

    def emit(data: dict, text: str) -> None:
        print(json.dumps(data, indent=2) if args.json else text)

    try:
        plan = _make_plan(args, extra)
    except Refusal as refusal:
        emit(_payload(refusal.result, refusal.reason, args, None, refusal), f"launch.py: {refusal.reason}")
        return refusal.code
    if args.dry_run:
        if plan.needs_accept:
            data = _payload("needs_accept_warnings", plan.needs_accept, args, plan)
            emit(data, _text(data, plan))
            return 1
        data = _payload("would_start", None, args, plan)
        emit(data, _text(data, plan))
        return 0
    try:
        _start(plan, args)
    except Refusal as refusal:
        emit(_payload(refusal.result, refusal.reason, args, None, refusal), f"launch.py: {refusal.reason}")
        return refusal.code
    except (OSError, subprocess.SubprocessError) as exc:
        detail = getattr(exc, "stderr", None) or exc
        reason = f"could not start: {str(detail).strip()} (record: {plan.record})"
        emit(_payload("refused", reason, args, None, Refusal(2, "refused", reason, plan.workflow, plan.preflight)),
             f"launch.py: {reason}")
        return 2
    data = _payload("started", None, args, plan)
    emit(data, _text(data, plan))
    return 0


if __name__ == "__main__":
    sys.exit(main())

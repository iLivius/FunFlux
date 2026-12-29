# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time
import uuid
from datetime import datetime
from pathlib import Path

import launch
import pytest
import status
import yaml

TOOLS = Path(launch.__file__).parent
TOY_SNAKEFILE = '''rule all:
    input: config["out"] + "/b.txt"

rule a:
    output: config["out"] + "/a.txt"
    shell: "echo a > {output}"

rule b:
    input: config["out"] + "/a.txt"
    output: config["out"] + "/b.txt"
    shell: "cp {input} {output}"
'''


@pytest.fixture
def toy(tmp_path, config_dir, monkeypatch):
    repo = tmp_path / "ToyFlux"
    (repo / "tools").mkdir(parents=True)
    (repo / "Snakefile").write_text(TOY_SNAKEFILE)
    (repo / "config.yaml").write_text("out: results\n")
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump({
        "template_version": "0.2.1", "workflow": "toyflux", "outcome_file": "logs/run_outcome.tsv",
        "launch": {"output_dir_key": "out", "snakefile": "Snakefile", "cores_key": None, "sdm": "conda",
                   "tmpdir_max_length": None, "exclusive_until_rule": None, "cleaned_marker": "CLEANED"},
        "stages": [{"name": "b", "done_when": "b.txt", "finished_rule": "b"}],
        "stops": [], "failures": [], "benign": []}))
    write_preflight(repo, 0)
    started = []
    monkeypatch.setattr(launch, "start_screen", lambda session, script: started.append((session, script)))
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: False)
    monkeypatch.setattr(launch, "screen_listing", lambda: "")
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    monkeypatch.setattr(launch, "_snakemake_version", lambda python: "9.0.0")
    return repo, started


def write_preflight(repo, code, status_word="PASS"):
    checks = [{"name": "disk", "status": status_word, "message": "ok", "fix": "free some space"}]
    (repo / "tools/preflight.py").write_text(
        "import json, sys\n"
        f"print(json.dumps({{'workflow': 'toyflux', 'checks': {checks!r}}}))\n"
        f"sys.exit({code})\n")


def args(repo, *extra):
    return ["--config", str(repo / "config.yaml"), "--name", "toy", "--cores", "1",
            "--repo", str(repo), "--monitor", str(repo / "tools/monitor.yaml"), *extra]


def test_build_argv_basic():
    argv = launch.build_snakemake_argv("/env/bin/python", "workflow/Snakefile", Path("/c/run.yaml"), 16,
                                       "conda", None, False, [])
    assert argv == ["/env/bin/python", "-u", "-m", "snakemake", "-s", "workflow/Snakefile", "--configfile",
                    "/c/run.yaml", "--sdm", "conda", "--cores", "16", "--keep-going"]


def test_build_argv_resume_prefix_extra():
    argv = launch.build_snakemake_argv("py", "S", Path("c.yaml"), 4, "conda", "/envs", True, ["--notemp"])
    assert argv[argv.index("--conda-prefix") + 1] == "/envs"
    assert "--rerun-incomplete" in argv and argv[-1] == "--notemp"


def test_make_record_dir_unique(tmp_path):
    now = datetime(2026, 11, 16, 9, 5, 7)
    first = launch.make_record_dir(tmp_path, "f01", now)
    second = launch.make_record_dir(tmp_path, "f01", now)
    assert first == tmp_path / "bioflux/runs/20261116-090507-f01" and first.is_dir()
    assert second.name == "20261116-090507-f01-2"


def test_write_record(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    record = tmp_path / "record"
    record.mkdir()
    info = {"workflow": "toyflux", "name": "toy", "launch_dir": str(repo), "output_dir": "x",
            "screen_session": "s", "config": str(config), "conda_prefix": None, "tmpdir": None,
            "cores": 1, "template_version": "0.2.1"}
    launch.write_record(record, argv=["py", "-u", "-m", "snakemake"], config=config, repo=repo, info=info)
    assert (record / "config.yaml").read_text() == "out: x\n"
    assert (record / "command.txt").read_text().strip() == "py -u -m snakemake"
    assert "describe:" in (record / "code.txt").read_text()
    assert json.loads((record / "launch.json").read_text()) == info
    assert (record / "host.txt").read_text().strip()


def test_write_record_snakemake_unknown_without_interpreter(tmp_path, monkeypatch):
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    record = tmp_path / "record"
    record.mkdir()
    empty = tmp_path / "empty-path"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))  # no interpreter named "py" can be found
    launch.write_record(record, argv=["py", "-u", "-m", "snakemake"], config=config, repo=tmp_path, info={})
    assert "snakemake: unknown" in (record / "code.txt").read_text()


def test_snakemake_version_in_code_txt(tmp_path):
    pytest.importorskip("snakemake")
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=[sys.executable, "-u", "-m", "snakemake"], config=config, repo=tmp_path, info={})
    line = next(x for x in (record / "code.txt").read_text().splitlines() if x.startswith("snakemake:"))
    assert line.split(": ")[1][0].isdigit()


def test_inner_script(tmp_path):
    script = launch.inner_script(record=tmp_path / "rec", launch_dir=tmp_path / "repo", python="/env/bin/python",
                                 argv=["/env/bin/python", "-u", "-m", "snakemake"], tmpdir="/data/tmp",
                                 attempt=2, summarize=True, output_dir=tmp_path / "out")
    assert "export TMPDIR=" in script and "### bioflux attempt 2 started" in script
    assert f">> {tmp_path / 'rec' / 'console.log'} 2>&1" in script.replace("'", "")
    assert 'echo "exit $code' in script and "exit $code" in script.splitlines()[-1]
    assert 'claude -p "/summarize' in script and "--allowedTools Read" in script and "--bare" not in script
    plain = launch.inner_script(record=tmp_path / "rec", launch_dir=tmp_path, python="py", argv=["py"],
                                tmpdir=None, attempt=1, summarize=False, output_dir=tmp_path)
    assert "export TMPDIR" not in plain and "claude -p" not in plain


def test_failed_logs_from_console(tmp_path):
    console = tmp_path / "console.log"
    console.write_text("### bioflux attempt 1 started x\nError in rule a:\n    jobid: 1\n"
                       "    log: logs/a.log (check log file(s) for error details)\n"
                       "Error in rule b:\n    jobid: 2\n    log: /abs/b.log (check log file(s) for error details)\n")
    assert launch.failed_logs_from_console(console, tmp_path) == [tmp_path / "logs/a.log", Path("/abs/b.log")]


def test_dry_run_creates_nothing(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    assert "would start" in capsys.readouterr().out
    assert not (repo / "results").exists() and started == []


def test_preflight_fail_refuses(toy, capsys):
    repo, started = toy
    write_preflight(repo, 2, "FAIL")
    assert launch.main(args(repo)) == 2
    assert "disk" in capsys.readouterr().out and started == []


def test_warnings_need_accept(toy, capsys):
    repo, started = toy
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo)) == 1 and "--accept-warnings" in capsys.readouterr().out
    assert launch.main(args(repo, "--accept-warnings")) == 0 and len(started) == 1


def test_relative_output_dir(toy):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    records = list((repo / "results/bioflux/runs").iterdir())
    assert len(records) == 1 and (records[0] / "run.sh").exists()
    assert started[0][1] == records[0] / "run.sh"


def test_live_lock_refused(toy, monkeypatch, capsys):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: True)
    assert launch.main(args(repo)) == 2 and "already" in capsys.readouterr().out


def test_stale_lock_needs_resume(toy, monkeypatch, capsys):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")
    assert launch.main(args(repo)) == 2 and "--resume" in capsys.readouterr().out
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *a, **k: unlocked.append(a))
    assert launch.main(args(repo, "--resume")) == 0 and unlocked


def test_exclusive_until_rule(toy, monkeypatch, capsys):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["exclusive_until_rule"] = "install_signalp6"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    other = repo.parent / "other_record"
    other.mkdir()
    (other / "console.log").write_text("### bioflux attempt 1 started x\nrule install_signalp6:\n")
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": str(other), "conda_prefix": "/envs", "launch_dir": "/elsewhere", "screen_session": "s"}])
    assert launch.main(args(repo, "--conda-prefix", "/envs")) == 2 and str(other) in capsys.readouterr().out
    (other / "console.log").write_text("### bioflux attempt 1 started x\nFinished jobid: 5 (Rule: install_signalp6)\n")
    assert launch.main(args(repo, "--conda-prefix", "/envs")) == 0


def test_cleaned_marker_refused(toy, capsys):
    repo, _started = toy
    (repo / "results").mkdir()
    (repo / "results/CLEANED").write_text("")
    assert launch.main(args(repo)) == 2 and "cleaned" in capsys.readouterr().out.lower()


def test_registry_row(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    rows = (config_dir / "runs.tsv").read_text().splitlines()
    assert rows[0].split("\t") == ["started", "workflow", "name", "output_dir", "record",
                                   "screen_session", "conda_prefix", "launch_dir"]
    assert len(rows) == 2 and len(rows[1].split("\t")) == 8


def test_resume_reuses_record_and_copies_logs(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    (repo / "logs").mkdir()
    (repo / "logs/b.log").write_text("boom\n")
    (record / "console.log").write_text("### bioflux attempt 1 started x\nError in rule b:\n    jobid: 2\n"
                                        "    log: logs/b.log (check log file(s) for error details)\n")
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
    assert launch.main(args(repo, "--resume")) == 0
    assert (record / "failed_logs/attempt-1/b.log").read_text() == "boom\n"
    assert "### bioflux attempt 2" in (record / "run.sh").read_text()
    assert len(list((repo / "results/bioflux/runs").iterdir())) == 1


def test_dry_run_text_shows_preflight(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    out = capsys.readouterr().out
    assert out.startswith("would start") and "preflight:" in out and "PASS  disk" in out


def test_dry_run_with_warnings_shows_plan_and_exits_1(toy, capsys):
    repo, started = toy
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo, "--dry-run")) == 1
    out = capsys.readouterr().out
    assert "would start" in out and "command:" in out and "WARN  disk" in out and "free some space" in out
    assert "--accept-warnings" in out and started == [] and not (repo / "results").exists()


def test_registry_failure_starts_nothing(toy, monkeypatch, capsys):
    repo, started = toy

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "runs.tsv" in out and "disk quota exceeded" in out and "no run was started" in out
    assert started == []


def fake_proc(tmp_path, repo, cmdline=b"python\x00-u\x00-m\x00snakemake\x00--cores\x001"):
    proc = tmp_path / "fakeproc"
    (proc / "4242").mkdir(parents=True)
    (proc / "4242/cmdline").write_bytes(cmdline)
    (proc / "4242/cwd").symlink_to(repo)
    (proc / "self").mkdir()  # not numeric: ignored
    return proc


def lock(repo):
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")


def test_live_snakemake_pids(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.live_snakemake_pids(repo) == [4242]
    assert launch.live_snakemake_pids(tmp_path) == []
    monkeypatch.setattr(status, "PROC", tmp_path / "missing")
    assert launch.live_snakemake_pids(repo) == []


def test_lock_with_live_snakemake_process_refused(toy, tmp_path, monkeypatch, capsys):
    repo, started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "already active" in out and "4242" in out and started == []


def test_process_without_snakemake_is_ignored(toy, tmp_path, monkeypatch, capsys):
    repo, _started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo, b"python\x00other.py"))
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "stale lock" in out and "--resume" in out and "already active" not in out


def test_active_run_on_same_output_folder_refused(toy, monkeypatch, capsys):
    repo, started = toy
    other = repo.parent / "other_record"
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": str(other), "conda_prefix": "", "launch_dir": "/elsewhere",
         "output_dir": str(repo / "results"), "screen_session": "s"}])
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "already active" in out and str(other) in out and started == []


def test_resume_does_not_unlock_while_snakemake_is_live(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    lock(repo)
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *a, **k: unlocked.append(a))
    pids = iter([[], [777]])
    monkeypatch.setattr(launch, "live_snakemake_pids", lambda folder: next(pids))
    assert launch.main(args(repo, "--resume")) == 2
    assert "already active" in capsys.readouterr().out and unlocked == [] and len(started) == 1


@pytest.mark.integration
@pytest.mark.skipif(shutil.which("screen") is None, reason="needs screen")
def test_toy_run_end_to_end(tmp_path, config_dir, monkeypatch):
    pytest.importorskip("snakemake")
    repo = tmp_path / "ToyFlux"
    (repo / "tools").mkdir(parents=True)
    (repo / "Snakefile").write_text(TOY_SNAKEFILE)
    (repo / "config.yaml").write_text("out: results\n")
    for name in ("launch.py", "status.py", "preflight_lib.py"):
        shutil.copy(TOOLS / name, repo / "tools" / name)
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump({
        "template_version": "0.2.1", "workflow": "toyflux", "outcome_file": "logs/run_outcome.tsv",
        "launch": {"output_dir_key": "out", "snakefile": "Snakefile", "cores_key": None, "sdm": None,
                   "tmpdir_max_length": None, "exclusive_until_rule": None, "cleaned_marker": None},
        "stages": [{"name": "b", "done_when": "b.txt", "finished_rule": "b"}],
        "stops": [], "failures": [], "benign": []}))
    write_preflight(repo, 0)
    name = f"toy{uuid.uuid4().hex[:8]}"
    try:
        proc = subprocess.run([sys.executable, str(repo / "tools/launch.py"), "--config", str(repo / "config.yaml"),
                               "--name", name, "--cores", "1"], cwd=repo, capture_output=True, text=True, check=False)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        record = next((repo / "results/bioflux/runs").iterdir())
        status_file = record / "status.txt"
        for _ in range(120):
            if status_file.exists() and "exit" in status_file.read_text():
                break
            time.sleep(0.5)
        monitor = status.load_monitor(repo / "tools/monitor.yaml")
        payload = status.summarize(record, None, None, monitor)
        assert payload["state"] == "finished" and payload["steps"]["done"] == 3
    finally:
        for info_file in (repo / "results/bioflux/runs").glob("*/launch.json"):
            session = json.loads(info_file.read_text())["screen_session"]
            if status.screen_alive(session):
                subprocess.run(["screen", "-S", session, "-X", "quit"], check=False)


def test_extra_snakemake_args_after_double_dash(toy):
    repo, _started = toy
    assert launch.main(args(repo, "--", "--notemp", "-n")) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    command = (record / "command.txt").read_text()
    assert command.strip().endswith("--keep-going --notemp -n")
    assert "--sdm conda" in command


def test_bad_name_is_refused(toy, capsys):
    repo, started = toy
    argv = args(repo)
    argv[argv.index("--name") + 1] = "bad name"
    assert launch.main(argv) == 2 and started == []


def test_missing_cores_refused(toy, capsys):
    repo, started = toy
    argv = args(repo)
    i = argv.index("--cores")
    del argv[i:i + 2]
    assert launch.main(argv) == 2 and "--cores" in capsys.readouterr().out and started == []


def test_tmpdir_too_long_refused(toy, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["tmpdir_max_length"] = 10
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo, "--tmpdir", "/a/very/long/tmp/folder")) == 2
    assert "10" in capsys.readouterr().out and started == []


def test_bad_machine_facts_refused(toy, config_dir, capsys):
    repo, started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text("{not json")
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "machine.json" in out and "repair or remove" in out
    assert started == [] and not (repo / "results").exists()


def test_machine_facts_supply_tmpdir_and_prefix(toy, config_dir):
    repo, _started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text(json.dumps({"tmpdir": "/data/tmp", "conda_prefix": "/data/envs"}))
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    assert info["tmpdir"] == "/data/tmp" and info["conda_prefix"] == "/data/envs"
    assert "export TMPDIR=/data/tmp" in (record / "run.sh").read_text()
    assert "--conda-prefix /data/envs" in (record / "command.txt").read_text()


def test_resume_without_record_refused(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--resume")) == 2 and started == []


def test_json_started(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    record = next((repo / "results/bioflux/runs").iterdir())
    assert data["result"] == "started" and data["record"] == str(record)
    assert data["session"] == started[0][0] and data["attach"] == f"screen -r {data['session']}"
    assert data["status_command"] == f"python tools/status.py --record {record}"
    assert data["reason"] is None and data["attempt"] == 1 and data["preflight"]["checks"]


def test_json_dry_run_and_refusals(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--json", "--dry-run")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "would_start" and not (repo / "results").exists()
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo, "--json")) == 1
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "needs_accept_warnings" and data["workflow"] == "toyflux"
    assert data["preflight"]["checks"][0]["status"] == "WARN" and data["record"] is None
    write_preflight(repo, 2, "FAIL")
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and "disk" in data["reason"] and data["record"] is None
    assert data["workflow"] == "toyflux" and data["preflight"]["checks"][0]["status"] == "FAIL"
    assert launch.main(args(repo, "--json", "--cores", "0")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["preflight"] is None and data["workflow"] == "toyflux"
    assert started == []


# Final wave C1: the host in launch.json, and no resume of a run that may be live on another host.

def test_launch_json_records_the_host(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    assert json.loads((record / "launch.json").read_text())["host"] == socket.gethostname()


def test_resume_of_a_live_run_on_another_host_refused(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps(dict(info, host="other-host")))
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert "other-host" in out and "check that run on other-host first" in out and len(started) == 1
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
    assert launch.main(args(repo, "--resume")) == 0 and len(started) == 2


def test_resume_of_a_record_without_host_as_before(toy):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    del info["host"]
    (record / "launch.json").write_text(json.dumps(info))
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    assert launch.main(args(repo, "--resume")) == 0 and len(started) == 2


# Final wave C2: Snakemake arguments after -- that delete outputs or move .snakemake.

@pytest.mark.parametrize("extra", ["--delete-all-output", "--delete-temp-output", "--delete-all", "--directory",
                                   "--directory=/elsewhere", "--dir", "-d", "-d/elsewhere", "-nd"])
def test_dangerous_snakemake_args_refused(toy, capsys, extra):
    repo, started = toy
    assert launch.main(args(repo, "--json", "--", "--notemp", extra, "x")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and extra in data["reason"] and data["record"] is None
    assert started == [] and not (repo / "results").exists()


def test_harmless_snakemake_args_pass(toy):
    repo, started = toy
    assert launch.main(args(repo, "--", "-n", "--delete", "-j2", "--dry-run", "-pn")) == 0 and len(started) == 1


# Final wave C3: launch.json records the TMPDIR the run gets.

@pytest.mark.parametrize("given,inherited,expected", [
    ("/data/given", "/data/inherited", "/data/given"),
    (None, "/data/inherited", "/data/inherited"),
    (None, None, None),
])
def test_launch_json_records_the_effective_tmpdir(toy, monkeypatch, given, inherited, expected):
    repo, _started = toy
    if inherited:
        monkeypatch.setenv("TMPDIR", inherited)
    else:
        monkeypatch.delenv("TMPDIR", raising=False)
    assert launch.main(args(repo, *(["--tmpdir", given] if given else []))) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    assert json.loads((record / "launch.json").read_text())["tmpdir"] == expected
    assert ("export TMPDIR=" in (record / "run.sh").read_text()) is (expected is not None)


# 0.2 Task 6: resume keeps the name, conda prefixes resolve, machine.json is validated, refusals carry the plan.

def test_resume_keeps_the_recorded_name(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    argv = args(repo, "--resume")
    assert launch.main(argv) == 0  # the same command plus --resume
    assert json.loads((record / "launch.json").read_text())["name"] == "toy"
    capsys.readouterr()
    argv[argv.index("--name") + 1] = "other"
    assert launch.main(argv) == 2
    assert "a resumed run keeps its name toy" in capsys.readouterr().out
    assert json.loads((record / "launch.json").read_text())["name"] == "toy" and len(started) == 2


def test_conda_prefix_compared_resolved(toy, monkeypatch, capsys):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["exclusive_until_rule"] = "install_signalp6"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    other = repo.parent / "other_record"
    other.mkdir()
    (other / "console.log").write_text("### bioflux attempt 1 started x\nrule install_signalp6:\n")
    row = {"record": str(other), "conda_prefix": str(repo / "envs"), "launch_dir": "/elsewhere",
           "screen_session": "s"}
    monkeypatch.setattr(launch, "active_runs", lambda: [row])
    assert launch.main(args(repo, "--conda-prefix", "envs")) == 2  # relative: against the launch folder
    assert str(other) in capsys.readouterr().out
    assert launch.main(args(repo, "--conda-prefix", str(repo / "envs") + "/")) == 2
    capsys.readouterr()
    row["conda_prefix"] = "envs"  # an older row with a relative prefix, resolved against its own launch folder
    row["launch_dir"] = str(repo)
    assert launch.main(args(repo, "--conda-prefix", str(repo / "envs"))) == 2
    capsys.readouterr()
    assert launch.main(args(repo, "--conda-prefix", str(repo / "other-envs"))) == 0


def test_registry_row_stores_the_resolved_prefix(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo, "--conda-prefix", "envs")) == 0
    row = (config_dir / "runs.tsv").read_text().splitlines()[1].split("\t")
    assert row[6] == str(repo.resolve() / "envs")


@pytest.mark.parametrize("key", ["tmpdir", "conda_prefix", "downloads_dir"])
def test_machine_json_value_must_be_text(toy, config_dir, capsys, key):
    repo, started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text(json.dumps({key: 42}))
    assert launch.main(args(repo)) == 2
    assert f"machine.json: {key} must be a folder path (text)" in capsys.readouterr().out
    assert started == [] and not (repo / "results").exists() and not (config_dir / "runs.tsv").exists()


def test_resume_unlocks_before_writing_the_record(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    before = ((record / "command.txt").read_text(), (record / "launch.json").read_text())
    lock(repo)

    def broken(*a, **k):
        raise subprocess.CalledProcessError(1, "snakemake", stderr="unlock failed")
    monkeypatch.setattr(launch, "unlock", broken)
    assert launch.main(args(repo, "--resume")) == 2
    assert "unlock failed" in capsys.readouterr().out
    assert ((record / "command.txt").read_text(), (record / "launch.json").read_text()) == before
    assert len(started) == 1


def test_a_failed_unlock_writes_no_registry_row(toy, config_dir, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    rows = (config_dir / "runs.tsv").read_text()
    lock(repo)

    def broken(*a, **k):
        raise subprocess.CalledProcessError(1, "snakemake", stderr="unlock failed")
    monkeypatch.setattr(launch, "unlock", broken)
    assert launch.main(args(repo, "--resume")) == 2
    assert "unlock failed" in capsys.readouterr().out
    assert (config_dir / "runs.tsv").read_text() == rows  # no row for an attempt that never started
    assert len(started) == 1


def test_json_refusal_inside_start_carries_workflow_and_preflight(toy, monkeypatch, capsys):
    repo, started = toy

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["workflow"] == "toyflux" and data["preflight"]["checks"][0]["status"] == "PASS"
    assert "was created" in data["reason"] and started == []


def test_json_could_not_start_carries_workflow_and_preflight(toy, monkeypatch, capsys):
    repo, _started = toy

    def broken(session, script):
        raise subprocess.CalledProcessError(1, "screen", stderr="no screen")
    monkeypatch.setattr(launch, "start_screen", broken)
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert "could not start" in data["reason"] and data["workflow"] == "toyflux" and data["preflight"]["checks"]


def test_registry_failure_on_resume_says_reused(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert "was reused" in out and "was created" not in out and len(started) == 1


# 0.2 Task 6 (J1): gaps in the 0.1.0 tests.

def test_dry_run_writes_no_registry_row_and_no_record(toy, config_dir):
    repo, started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    assert not (config_dir / "runs.tsv").exists() and not (repo / "results").exists() and started == []


def test_resume_passes_rerun_incomplete(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    assert launch.main(args(repo, "--resume")) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    first, second = (record / "command.txt").read_text().splitlines()
    assert "--rerun-incomplete" not in first and "--rerun-incomplete" in second


def test_resume_starts_a_new_session_and_adds_a_registry_row(toy, config_dir):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")  # run.sh's job
    assert launch.main(args(repo, "--resume")) == 0
    assert len(started) == 2 and started[0][0] != started[1][0] and started[1][0].endswith("-a2")
    rows = (config_dir / "runs.tsv").read_text().splitlines()
    assert len(rows) == 3 and rows[2].split("\t")[5] == started[1][0]


def test_no_record_message(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert f"nothing to resume: no run record under {repo / 'results/bioflux/runs'}" in out


# Task 7: provenance and output.

def test_launch_json_records_both_template_versions(toy):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["template_version"] = "0.0.9"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    assert info["template_version"] == launch.TEMPLATE_VERSION == "0.2.1"
    assert info["monitor_template_version"] == "0.0.9"


@pytest.mark.parametrize("text, expected", [
    ("cff-version: 1.2.0\nversion: 1.4.2\n", "1.4.2"),
    ("version: '2.0'\n", "2.0"),
    ('version:"3.1" # note\n', "3.1"),
    ("title: x\n", "unknown"),
])
def test_code_txt_version_from_citation(tmp_path, text, expected):
    (tmp_path / "CITATION.cff").write_text(text)
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert f"\nversion: {expected}\n" in (record / "code.txt").read_text()


def test_code_txt_version_unknown_without_file(tmp_path):
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert "version: unknown\n" in (record / "code.txt").read_text()


def test_unreadable_citation_never_fails_the_launch(tmp_path):
    (tmp_path / "CITATION.cff").mkdir()  # reading it raises IsADirectoryError
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert "version: unknown\n" in (record / "code.txt").read_text()


def test_unreadable_preflight_report_shows_its_stderr(toy, capsys):
    repo, started = toy
    (repo / "tools/preflight.py").write_text(
        "import sys\n"
        "for number in range(30):\n"
        "    print(f'noise {number}', file=sys.stderr)\n"
        "print('not json')\n")
    assert launch.main(args(repo)) == 2
    captured = capsys.readouterr()
    out = captured.out + captured.err
    assert "noise 29" in out and "noise 10" in out and not re.search(r"noise 9\b", out)
    assert started == []


def test_active_runs_lists_screen_once(toy, config_dir, monkeypatch):
    rows = ["\t".join(launch.REGISTRY_HEADER)]
    for number in range(5):
        rows.append("\t".join(["t", "toyflux", "toy", "results", f"rec{number}", f"s{number}", "", "/x"]))
    config_dir.mkdir(exist_ok=True)
    (config_dir / "runs.tsv").write_text("\n".join(rows) + "\n")
    calls = []

    def fake_run(command, **kwargs):
        calls.append(command)
        return subprocess.CompletedProcess(command, 1, stdout="There are screens on:\n\t12.s3\t(Detached)\n")

    monkeypatch.setattr(launch, "screen_alive", status.screen_alive)  # the fixture's stubs would hide the real ones
    monkeypatch.setattr(launch, "screen_listing", status.screen_listing)
    monkeypatch.setattr(status.subprocess, "run", fake_run)
    found = launch.active_runs()
    assert [row["screen_session"] for row in found] == ["s3"]
    assert len(calls) == 1


def test_printed_commands_are_quoted(toy, capsys):
    repo, _started = toy
    (repo / "config.yaml").write_text("out: my results\n")
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    record = data["record"]
    assert " " in record
    assert data["status_command"] == f"python tools/status.py --record {shlex.quote(record)}"
    assert data["status_command"].endswith("'")
    assert launch.main(args(repo, "--dry-run")) == 0
    assert "--record '" in capsys.readouterr().out


def test_session_name_is_quoted_in_the_attach_command(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["attach"] == f"screen -r {shlex.quote(data['session'])}"


def test_other_users_snakemake_is_ignored(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.live_snakemake_pids(repo) == [4242]
    monkeypatch.setattr(launch.os, "getuid", lambda: os.stat(tmp_path).st_uid + 1)
    assert launch.live_snakemake_pids(repo) == []


def test_refusal_does_not_name_another_users_process(toy, tmp_path, monkeypatch, capsys):
    repo, started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    monkeypatch.setattr(launch.os, "getuid", lambda: os.stat(tmp_path).st_uid + 1)
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "4242" not in out and "stale lock" in out
    assert started == []


@pytest.mark.parametrize("cmdline, expected", [
    (b"/env/bin/snakemake\x00--cores\x001", [4242]),
    (b"python3.11\x00-u\x00-m\x00snakemake\x00-n", [4242]),
    (b"/env/bin/python\x00/env/bin/snakemake\x00-n", [4242]),
    (b"python\x00train.py\x00--tool\x00snakemake", []),
    (b"vim\x00snakemake.log", []),
    (b"python\x00-m\x00pytest\x00tests/snakemake_helpers", []),
    (b"", []),
])
def test_live_process_match_is_strict(tmp_path, monkeypatch, cmdline, expected):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo, cmdline))
    assert launch.live_snakemake_pids(repo) == expected


def test_resume_picks_the_newest_record_by_suffix_number(toy):
    repo, _started = toy
    runs = repo / "results/bioflux/runs"
    for name in ("20261116-090507-toy", "20261116-090507-toy-2", "20261116-090507-toy-10"):
        (runs / name).mkdir(parents=True)
        (runs / name / "launch.json").write_text(json.dumps({"name": "toy", "host": socket.gethostname()}))
    assert launch._newest_record(repo / "results").name == "20261116-090507-toy-10"


@pytest.mark.parametrize("script", ["launch.py", "status.py"])
def test_the_script_runs_in_isolated_mode(script):
    path = Path(__file__).resolve().parents[1] / script
    done = subprocess.run([sys.executable, "-I", str(path), "--help"], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr


def test_tmpdir_limit_counts_bytes(toy, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["tmpdir_max_length"] = 10
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo, "--tmpdir", "/\u00e9\u00e9\u00e9\u00e9\u00e9\u00e9")) == 2  # 7 characters, 13 bytes
    assert "13 bytes" in capsys.readouterr().out and started == []

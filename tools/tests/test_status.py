# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import json
from pathlib import Path

import pytest
import status
import yaml

FIXTURES = Path(__file__).parent / "fixtures"

MONITOR = yaml.safe_load(r'''
template_version: "0.2.1"
workflow: toy
outcome_file: logs/run_outcome.tsv
launch: {output_dir_key: out, snakefile: Snakefile, cores_key: null, sdm: conda,
         tmpdir_max_length: null, exclusive_until_rule: null, cleaned_marker: null}
stages:
  - {name: first step, done_when: a.txt, finished_rule: a,
     extract: [{label: lines, file: a.txt, regex: "lines=(\\d+)"}]}
  - {name: second step, done_when: "{sample}/b.txt", finished_rule: b}
stops:
  - {rule: check_error_model, match: "\\[check_error_model\\] STOP:", where: console,
     reason: "DADA2's error model did not converge", way_on: "Accept the model code, then run again"}
failures:
  - {match: "AF_UNIX path too long", where: rule_log, cause: "TMPDIR is too long",
     fix: "Set TMPDIR to at most 75 characters, then resume"}
benign:
  - "^\\[FunFlux\\] telomere_units "
''')

FINISHED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
a            1
all          1
total        2

[Mon Nov 16 09:00:01 2026]
localrule a:
    jobid: 1
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 2 steps (50%) done
[FunFlux] telomere_units F01: telomere repeat unit AACCCT
[Mon Nov 16 09:00:03 2026]
Finished jobid: 0 (Rule: all)
2 of 2 steps (100%) done
Complete log(s): /scrubbed/.snakemake/log/x.snakemake.log
"""

FAILED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
total        2

[Mon Nov 16 09:00:05 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
    shell:
        exit 3
Exiting because a job execution failed. Look above for error messages
"""

STOPPED = """Building DAG of jobs...
[check_error_model] STOP: the DADA2 error model of the R2 reads did not converge
[Mon Nov 16 09:10:00 2026]
Error in rule check_error_model:
    message: None
    jobid: 7
    log: out/logs/check_error_model.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages
"""


def make_record(tmp_path, console, status_lines, alive=False, monkeypatch=None, **info):
    out = tmp_path / "out"
    record = out / "bioflux/runs/20261116-090000-toy"
    record.mkdir(parents=True)
    (record / "console.log").write_text(console)
    (record / "status.txt").write_text(status_lines)
    (record / "launch.json").write_text(json.dumps(
        {"workflow": "toy", "launch_dir": str(tmp_path), "output_dir": str(out),
         "screen_session": "bioflux-toy-20261116-090000", **info}))
    if monkeypatch is not None:
        monkeypatch.setattr(status, "screen_alive", lambda session: alive)
        monkeypatch.setattr(status, "screen_installed", lambda: True)
    return record, out


def test_parse_finished():
    s = status.parse_console(FINISHED.splitlines())
    assert (s.total_steps, s.done_steps, s.complete_100, s.errors) == (2, 2, True, [])
    assert [(rule, jobid) for rule, jobid, _ in s.finished] == [("a", 1), ("all", 0)]
    assert s.finished[0][2] == "Mon Nov 16 09:00:02 2026"


def test_parse_failed():
    s = status.parse_console(FAILED.splitlines())
    assert s.exiting_failed and not s.complete_100
    assert s.errors == [status.ErrorBlock("b", 2, ["out/logs/b.log"], None)]


def test_checkpoint_raises_the_total():
    s = status.parse_console(["97 of 99 steps (98%) done", "98 of 102 steps (96%) done"])
    assert (s.done_steps, s.total_steps) == (98, 102)


def test_split_attempts():
    marked = ["x", "### bioflux attempt 1 started 2026-11-16 09:00:00", "a",
              "### bioflux attempt 2 started 2026-11-16 10:00:00", "b"]
    assert status.split_attempts(marked) == [["x", marked[1], "a"], [marked[3], "b"]]
    plain = ["Building DAG of jobs...", "a", "Building DAG of jobs...", "b"]
    assert len(status.split_attempts(plain)) == 2


def test_partial_last_line_and_crlf():
    s = status.parse_console("1 of 3 steps (33%) done\r\n2 of 3 steps (67%) done\r\n3 of".splitlines())
    assert (s.done_steps, s.total_steps) == (2, 3)


def test_load_monitor_names_the_missing_key(tmp_path):
    broken = dict(MONITOR, launch={"snakefile": "Snakefile"})
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match="launch.output_dir_key"):
        status.load_monitor(tmp_path / "m.yaml")
    broken = dict(MONITOR, stops=[{"rule": "x", "match": "y", "where": "console", "reason": "r"}])
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match=r"stops\[0\].way_on"):
        status.load_monitor(tmp_path / "m.yaml")


def test_stage_states(tmp_path):
    (tmp_path / "a.txt").write_text("lines=42\n")
    states = status.stage_states(MONITOR, tmp_path, status.parse_console(FINISHED.splitlines()))
    assert [(s["name"], s["state"]) for s in states] == [("first step", "done"), ("second step", "pending")]
    assert states[0]["values"] == {"lines": "42"}
    failed = status.stage_states(MONITOR, tmp_path, status.parse_console(FAILED.splitlines()))
    assert failed[1]["state"] == "failed"


def test_deliberate_stop(tmp_path):
    problem = status.match_problem(MONITOR, status.parse_console(STOPPED.splitlines()), tmp_path)
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", "check_error_model")
    assert problem["next_step"] == "Accept the model code, then run again"


def test_known_failure_from_rule_log(tmp_path):
    (tmp_path / "out/logs").mkdir(parents=True)
    (tmp_path / "out/logs/b.log").write_text("OSError: AF_UNIX path too long\n")
    problem = status.match_problem(MONITOR, status.parse_console(FAILED.splitlines()), tmp_path)
    assert problem["kind"] == "known_failure" and "75 characters" in problem["next_step"]


def test_benign_lines_are_not_problems(tmp_path):
    assert status.match_problem(MONITOR, status.parse_console(FINISHED.splitlines()), tmp_path) is None


@pytest.mark.parametrize("console,lines,alive,state", [
    (FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n", False, "finished"),
    (FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n", False, "failed"),
    (STOPPED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:10:00\n", False, "stopped"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", True, "running"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", False, "interrupted"),
])
def test_run_state(tmp_path, monkeypatch, console, lines, alive, state):
    record, _ = make_record(tmp_path, console, lines, alive, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


OUTCOME_HEADER = "finished\toutcome\tfailed_jobs\tjob_logs\tsnakemake_log\n"


def write_outcome(out, *rows):
    """The outcome table, one line per row: (finished, outcome, failed_jobs, job_logs, snakemake_log)."""
    (out / "logs").mkdir(exist_ok=True)
    (out / "logs/run_outcome.tsv").write_text(OUTCOME_HEADER + "".join("\t".join(row) + "\n" for row in rows))


def test_outcome_table_decides(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b (sample=S1)", "/x/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] == "b"
    assert payload["problem"]["logs"] == ["/x/b.log"]
    assert payload["outcome"] == {"finished": "2026-11-16T09:05:00", "outcome": "failure",
                                  "failed_jobs": ["b (sample=S1)"], "job_logs": ["/x/b.log"], "snakemake_log": None}


def test_read_outcome_splits_the_cells(tmp_path):
    write_outcome(tmp_path, ("2026-11-16T09:05:00", "success", "-", "-", "-"),
                  ("2026-11-16T10:05:00", "failure", "b (sample=S1);c", "/x/b.log;/x/c.log",
                   "/x/.snakemake/log/2026-11-16T100000.000000.snakemake.log"))
    assert status.read_outcome(tmp_path, MONITOR) == {
        "finished": "2026-11-16T10:05:00", "outcome": "failure", "failed_jobs": ["b (sample=S1)", "c"],
        "job_logs": ["/x/b.log", "/x/c.log"], "snakemake_log": "/x/.snakemake/log/2026-11-16T100000.000000.snakemake.log"}


def test_degraded_mode(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(FINISHED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["degraded"] and payload["state"] == "finished" and len(payload["cannot_see"]) == 3


def test_real_bacflux_failure():
    s = status.parse_console((FIXTURES / "bacflux_failed.log").read_text().splitlines())
    assert s.errors[-1].rule == "conjscan_models" and s.errors[-1].jobid == 61
    assert s.errors[-1].logs[0].endswith("logs/mobilome_conjscan_models.log")
    assert (s.done_steps, s.total_steps, s.exiting_failed) == (80, 87, True)


def test_real_metaflux_finish():
    s = status.parse_console((FIXTURES / "metaflux_16S.log").read_text().splitlines())
    assert (s.done_steps, s.total_steps, s.complete_100, s.errors) == (102, 102, True, [])
    assert ("all", 0) in [(rule, jobid) for rule, jobid, _ in s.finished]


def test_real_funflux_four_starts():
    sections = status.split_attempts((FIXTURES / "funflux_hybrid.log").read_text().splitlines())
    assert len(sections) == 2
    assert status.parse_console(sections[0]).errors[0].rule == "funannotate_prediction"
    last = status.parse_console(sections[-1])
    assert (last.errors, last.complete_100, last.total_steps) == ([], True, 10)
    attempts = status.read_status(FIXTURES / "funflux_status.txt")
    assert [a.exit for a in attempts] == [1, 1, 1, 0]


def test_payload_is_small(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, (FIXTURES / "metaflux_16S.log").read_text(),
                            "started 2026-11-14 22:57:57\nexit 0 2026-11-14 23:05:37\n", False, monkeypatch)
    assert len(json.dumps(status.summarize(record, None, None, MONITOR))) < 8000


def test_cli(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    assert status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml"), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["steps"] == {"done": 2, "total": 2, "percent": 100}
    status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml")])
    text = capsys.readouterr().out
    assert "finished" in text and "2 of 2" in text


# Cases the rules above leave open.

def test_outcome_from_an_earlier_run_is_ignored(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:30:00\n",
                              False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["outcome"], payload["problem"]) == ("finished", None, None)


def test_outcome_failure_with_a_deliberate_stop_is_stopped(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, STOPPED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:10:01", "failure", "check_error_model", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_the_last_row_of_the_outcome_table_counts(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:05:00\n"
                              "started 2026-11-16 09:30:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "/x/b.log", "-"),
                  ("2026-11-16T09:40:00", "success", "-", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("finished", None)
    assert payload["outcome"] is not None and payload["outcome"]["outcome"] == "success"


def test_logs_pair_with_a_failed_job_only_when_it_is_alone(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b (sample=S1);c", "/x/b.log;/x/c.log", "-"))
    problem = status.summarize(record, None, None, MONITOR)["problem"]
    assert problem is not None and (problem["rule"], problem["logs"]) == ("b", [])


@pytest.mark.parametrize("table", [
    "",
    OUTCOME_HEADER,
    "finished\toutcome\n2026-11-16T09:05:00\tfailure\n",
    OUTCOME_HEADER + "2026-11-16T09:05:00\taborted\t-\t-\t-\n",
    OUTCOME_HEADER + "2026-11-16T09:05:00\tfailure\n",
    '{"format": "bioflux-run-outcome/1", "outcome": "error", "ended": "2026-11-16T09:05:00"}\n',
], ids=["empty", "header only", "columns missing", "unknown outcome", "cut-off row", "retired JSON"])
def test_an_unreadable_outcome_table_is_ignored(tmp_path, table):
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs/run_outcome.tsv").write_text(table)
    assert status.read_outcome(tmp_path, MONITOR) is None


TOLD_TO_STOP = """Building DAG of jobs...
[Mon Nov 16 09:00:01 2026]
localrule b:
    jobid: 2
{stop_line}
[Mon Nov 16 09:00:09 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
"""
STOP_LINES = ["Terminating processes on user request, this might take some time.",
              "Will exit after finishing currently running jobs (scheduler)."]


@pytest.mark.parametrize("stop_line", STOP_LINES, ids=["Ctrl-C", "kill"])
def test_a_run_told_to_stop_is_interrupted_not_failed(tmp_path, monkeypatch, stop_line):
    record, _ = make_record(tmp_path, TOLD_TO_STOP.format(stop_line=stop_line),
                            "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_failure_row_after_a_stop_is_interrupted(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, TOLD_TO_STOP.format(stop_line=STOP_LINES[0]),
                              "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:00:10", "failure", "b", "out/logs/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_degraded_run_told_to_stop_is_interrupted(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(TOLD_TO_STOP.format(stop_line=STOP_LINES[0]))
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_read_outcome_accepts_stopped(tmp_path):
    write_outcome(tmp_path, ("2026-11-16T09:00:10", "stopped", "b", "out/logs/b.log", "-"))
    row = status.read_outcome(tmp_path, MONITOR)
    assert row is not None and (row["outcome"], row["failed_jobs"]) == ("stopped", ["b"])


def test_a_stopped_row_is_interrupted_without_a_stop_line(tmp_path, monkeypatch):
    # The writer saw Snakemake's stop lines in its own log; the console here kept none of them.
    record, out = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n",
                              False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:00:10", "stopped", "b", "out/logs/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_deliberate_stop_outranks_a_stopped_row(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, STOPPED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:10:01", "stopped", "check_error_model", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_text_names_the_outcome_row(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "/x/b.log", "-"))
    assert "outcome file: failure, finished 2026-11-16T09:05:00" in status.render_text(
        status.summarize(record, None, None, MONITOR))


@pytest.mark.parametrize("console,state", [
    ("Building DAG of jobs...\nNothing to be done (all requested files are present and up to date).\n", "finished"),
    ("Building DAG of jobs...\nThis was a dry-run (flag -n). The order of jobs does not reflect the order of execution.\n",
     "unknown"),
])
def test_exit_0_without_a_100_percent_line(tmp_path, monkeypatch, console, state):
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


def test_failure_outside_any_job(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nMissingInputException in rule a in file Snakefile, line 3:\n"
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] is None
    assert payload["problem"]["logs"] == [str(record / "console.log")]


def test_stages_across_attempts(tmp_path, monkeypatch):
    console = ("### bioflux attempt 1 started 2026-11-16 09:00:00\nFinished jobid: 1 (Rule: a)\n"
               "Error in rule b:\n    jobid: 2\n### bioflux attempt 2 started 2026-11-16 10:00:00\n"
               "Building DAG of jobs...\n")
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n"
                              "started 2026-11-16 10:00:00\n", True, monkeypatch)
    (out / "a.txt").write_text("lines=7\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert [stage["state"] for stage in payload["stages"]] == ["done", "pending"]
    assert (payload["state"], payload["problem"]) == ("running", None)


def test_cli_folders(tmp_path, monkeypatch, capsys):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                              False, monkeypatch)
    newer = record.parent / "20261116-100000-toy"
    newer.mkdir()
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    monitor = ["--monitor", str(tmp_path / "monitor.yaml"), "--json"]
    assert status.main(["--output-dir", str(out), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["record"] == str(newer)
    assert status.main(["--record", str(tmp_path / "missing"), *monitor]) == 2
    (tmp_path / "bare").mkdir()
    monkeypatch.chdir(tmp_path)
    assert status.main(["--output-dir", str(tmp_path / "bare"), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["degraded"] is True


# Final wave B1: a stage file from an earlier run in the same output folder.

LATER_RUN = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
all          1
total        2

[Mon Nov 16 10:00:01 2026]
localrule b:
    jobid: 2
"""


def test_stage_file_from_an_earlier_run_in_a_finished_run(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nFinished jobid: 0 (Rule: all)\n1 of 1 steps (100%) done\n"
    record, out = make_record(tmp_path, console, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:00:05\n",
                              False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert payload["state"] == "finished" and first["state"] == "done"
    assert "output from an earlier run" in first["evidence"] and first["values"] == {"lines": "42"}


ENDED = "started 2026-11-16 10:00:00\nexit 1 2026-11-16 10:00:05\n"


def test_stage_whose_rule_is_not_scheduled_is_done(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert [(s["state"], "earlier run" in s["evidence"]) for s in payload["stages"]] == [
        ("done", True), ("pending", False)]


def test_stage_whose_rule_is_scheduled_stays_pending(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN.replace("b            1", "a            1"), ENDED, False,
                              monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    first = status.summarize(record, None, None, MONITOR)["stages"][0]
    assert first["state"] == "pending" and "rule a has not finished" in first["evidence"]


# Residual fix R1: while the run may be live, a rule absent from the Job stats table can still
# be scheduled by a checkpoint, so its stage stays pending. In an ended run, the stage also
# stays pending when no row of the table could be read, or there is no table.

@pytest.mark.parametrize("alive,info,state", [(True, {}, "running"), (False, {"host": "other-host"}, "unknown")])
def test_unscheduled_stage_of_a_live_run_stays_pending(tmp_path, monkeypatch, alive, info, state):
    record, out = make_record(tmp_path, LATER_RUN, "started 2026-11-16 10:00:00\n", alive, monkeypatch, **info)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert (payload["state"], first["state"], first["values"]) == (state, "pending", {})
    assert "rule a has not finished" in first["evidence"]


UNREAD_TABLE = """Building DAG of jobs...
Job stats:
job      count    min threads    max threads
-----  -------  -------------  -------------
b            1              1              1
total        1              1              1

"""


@pytest.mark.parametrize("console", ["Building DAG of jobs...\n", UNREAD_TABLE], ids=["no table", "unread table"])
def test_stage_stays_pending_without_a_read_job_stats_table(tmp_path, monkeypatch, console):
    assert status.parse_console(console.splitlines()).scheduled is None
    record, out = make_record(tmp_path, console, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["stages"][0]["state"]) == ("failed", "pending")


# Final wave B2: a run started on another host, or no screen here.

RUNNING = "1 of 2 steps (50%) done\n"


def test_run_on_another_host_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host="other-host")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "the screen session (the run was started on another host: other-host)" in payload["cannot_see"]


def test_run_on_this_host_reads_screen(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host=status.this_host())
    assert status.summarize(record, None, None, MONITOR)["state"] == "interrupted"


def test_another_host_with_an_exit_line_is_read_as_usual(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n",
                            False, monkeypatch, host="other-host")
    assert status.summarize(record, None, None, MONITOR)["state"] == "failed"


def test_without_screen_the_state_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    monkeypatch.setattr(status, "screen_installed", lambda: False)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "screen sessions (screen is not installed here)" in payload["cannot_see"]


@pytest.mark.parametrize("alive,state", [(True, "running"), (False, "interrupted")])
def test_record_without_host_reads_screen(tmp_path, monkeypatch, alive, state):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", alive, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == (state, [])


# Final wave B3: elapsed time per attempt.

def test_elapsed_per_attempt(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 10:02:03\n"
                            "started 2026-11-16 11:00:00\n", True, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert [attempt["elapsed"] for attempt in payload["attempts"]] == [3723, None]
    text = status.render_text(payload)
    assert "exit 1 at 2026-11-16 10:02:03, elapsed 1:02:03" in text
    assert "started 2026-11-16 11:00:00, no exit yet\n" in text + "\n"


# Final wave D2: the optional launch.input_dir_keys.

def test_load_monitor_input_dir_keys(tmp_path):
    path = tmp_path / "m.yaml"
    for keys, loaded in ((["reads.dir", "long_reads.dir"], ["reads.dir", "long_reads.dir"]), (None, [])):
        launch = dict(MONITOR["launch"], **({} if keys is None else {"input_dir_keys": keys}))
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=launch)))
        assert status.load_monitor(path)["launch"]["input_dir_keys"] == loaded
    for bad in ("reads.dir", ["reads.dir", 3], [""], {"reads": "dir"}):
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=dict(MONITOR["launch"], input_dir_keys=bad))))
        with pytest.raises(ValueError, match=r"m\.yaml: launch\.input_dir_keys"):
            status.load_monitor(path)


# D14: the optional cleanup_scripts list.

def test_load_monitor_reads_cleanup_scripts(tmp_path):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=["clean_a.sh", "clean_b.sh"])))
    assert status.load_monitor(path)["cleanup_scripts"] == ["clean_a.sh", "clean_b.sh"]
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=[])))
    assert status.load_monitor(path)["cleanup_scripts"] == []
    path.write_text(yaml.safe_dump(MONITOR))
    assert status.load_monitor(path)["cleanup_scripts"] is None


@pytest.mark.parametrize("bad", ["clean.sh", [""], [3]])
def test_load_monitor_rejects_bad_cleanup_scripts(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=bad)))
    with pytest.raises(ValueError, match="cleanup_scripts"):
        status.load_monitor(path)


# D15: the optional run_files list.

def test_load_monitor_reads_run_files(tmp_path):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=["runs/", "primer.fa"])))
    assert status.load_monitor(path)["run_files"] == ["runs/", "primer.fa"]
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=[])))
    assert status.load_monitor(path)["run_files"] == []
    path.write_text(yaml.safe_dump(MONITOR))
    assert status.load_monitor(path)["run_files"] is None


@pytest.mark.parametrize("bad", [["/abs"], ["../x"], [""]])
def test_load_monitor_rejects_bad_run_files(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=bad)))
    with pytest.raises(ValueError, match="run_files must list repository paths"):
        status.load_monitor(path)


def test_a_filled_0_1_0_monitor_still_loads():
    loaded = status.load_monitor(Path(__file__).parent / "fixtures" / "monitor_0_1_0.yaml")
    assert loaded["cleanup_scripts"] is None and loaded["run_files"] is None


# D16: a stage's optional `when` condition, checked against the run config.

def _conditional(when=None):
    stage = {"name": "shotgun step", "done_when": "s.txt", "finished_rule": None}
    if when is not None:
        stage["when"] = when
    return dict(MONITOR, stages=[MONITOR["stages"][0], stage])


SHOTGUN = {"key": "mode", "in": ["shotgun"]}


def _summarize_with(tmp_path, monkeypatch, config_text, monitor, attempt_configs=()):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    if config_text is not None:
        (record / "config.yaml").write_text(config_text)
    for n, text in attempt_configs:
        (record / f"config-attempt-{n}.yaml").write_text(text)
    return status.summarize(record, out, tmp_path, monitor)


def _names(payload):
    return [stage["name"] for stage in payload["stages"]]


def test_a_stage_for_another_mode_is_left_out(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: amplicon\n", _conditional(SHOTGUN))
    assert "shotgun step" not in _names(payload) and "first step" in _names(payload)


def test_a_stage_for_this_mode_is_kept(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: shotgun\n", _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert not [note for note in payload["cannot_see"] if "stage" in note]


def test_without_a_record_conditional_stages_stay_and_cannot_see_says_so(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(FINISHED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert "the run config, so monitor.yaml's stage conditions are not checked" in payload["cannot_see"]


def test_a_missing_condition_key_keeps_the_stage(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "other: 1\n", _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert "mode in the run config, so the stages that depend on it are shown" in payload["cannot_see"]


def test_the_last_attempts_config_decides(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: amplicon\n", _conditional(SHOTGUN),
                              attempt_configs=[(2, "mode: shotgun\n")])
    assert "shotgun step" in _names(payload)


def test_dotted_keys_numbers_and_booleans_compare_natively():
    monitor = _conditional({"key": "a.paired", "in": [True]})
    kept, notes = status.applicable_stages(monitor, {"a": {"paired": True}})
    assert len(kept) == 2 and notes == []
    kept, _ = status.applicable_stages(monitor, {"a": {"paired": False}})
    assert len(kept) == 1
    assert len(monitor["stages"]) == 2  # the caller's monitor is untouched


@pytest.mark.parametrize("bad", ["shotgun", {"key": "mode"}, {"key": "mode", "in": []}, {"key": "", "in": ["a"]}])
def test_load_monitor_rejects_a_bad_when(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(_conditional(bad)))
    with pytest.raises(ValueError, match=r"stages\[1\]\.when must be \{key: <dotted config key>, in: \[values\]\}"):
        status.load_monitor(path)


def test_newest_record_orders_by_start_then_numeric_suffix(tmp_path):
    runs = tmp_path / "bioflux/runs"
    names = ["20261116-090507-toy-10", "20261116-090507-toy-2", "20261116-090507-toy",
             "20261115-235959-toy-3", "20261116-090506-toy-12"]
    for name in names:
        (runs / name).mkdir(parents=True)
    assert status._newest_record(tmp_path).name == "20261116-090507-toy-10"
    (runs / "20261116-090508-toy").mkdir()
    assert status._newest_record(tmp_path).name == "20261116-090508-toy"
    (runs / "notes.txt").write_text("")
    (runs / "stray").mkdir()
    assert status._newest_record(tmp_path).name == "20261116-090508-toy"
    assert status._newest_record(tmp_path / "missing") is None


# Task 8: pinning tests and small fixes.

def test_a_stopped_row_overrides_a_known_failure_signature(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n",
                              False, monkeypatch)
    (tmp_path / "out/logs").mkdir(parents=True, exist_ok=True)
    (tmp_path / "out/logs/b.log").write_text("OSError: AF_UNIX path too long\n")  # the rule log, found from the console
    control = status.summarize(record, None, None, MONITOR)  # no outcome row yet: the signature matches
    assert control["problem"] is not None
    assert (control["state"], control["problem"]["kind"]) == ("failed", "known_failure")
    write_outcome(out, ("2026-11-16T09:00:10", "stopped", "b", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_degraded_run_with_a_deliberate_stop_is_stopped(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(STOPPED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_ended_before_compares_wall_clock_and_drops_the_offset():
    # 09:30 at -08:00 is 17:30 UTC; the comparison reads it as 09:30 local, so it is before 10:00.
    assert status._ended_before({"finished": "2026-11-16T09:30:00-08:00"}, "2026-11-16 10:00:00") is True
    assert status._ended_before({"finished": "2026-11-16T10:30:00-08:00"}, "2026-11-16 10:00:00") is False


def test_parse_console_reads_an_error_in_group():
    lines = """[Mon Nov 16 09:00:05 2026]
Error in group grp1:
    message: None
    jobs:
        jobid: 4
        jobid: 5
    log: out/logs/g.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages""".splitlines()
    summary = status.parse_console(lines)
    assert summary.exiting_failed
    assert [(e.rule, e.logs) for e in summary.errors] == [("grp1", ["out/logs/g.log"])]


def test_record_config_ignores_non_ascii_digit_attempts(tmp_path):
    (tmp_path / "config.yaml").write_text("a: 1\n")
    (tmp_path / "config-attempt-\u0663.yaml").write_text("a: 3\n")  # Arabic-Indic digit three
    assert status._record_config(tmp_path) == {"a": 1}


# Final review I2: without a record, a live Snakemake process of yours in the launch folder means running.

def fake_proc(tmp_path, folder, name="fakeproc"):
    """A stand-in for /proc with one Snakemake process of yours, PID 4242, working in folder."""
    proc = tmp_path / name
    (proc / "4242").mkdir(parents=True)
    (proc / "4242/cmdline").write_bytes(b"python\x00-u\x00-m\x00snakemake\x00--cores\x001")
    (proc / "4242/cwd").symlink_to(folder)
    return proc


def _launch_dir(tmp_path, console):
    launch_dir = tmp_path / "repo"
    (launch_dir / ".snakemake/log").mkdir(parents=True)
    if console is not None:
        (launch_dir / ".snakemake/log/2026-11-16T090000.000000.snakemake.log").write_text(console)
    return launch_dir


DEGRADED_STATES = [(None, "unknown"), (FINISHED, "finished"), (FAILED, "failed"), (STOPPED, "stopped")]


@pytest.mark.parametrize("console,state", DEGRADED_STATES, ids=["no log", "finished", "failed", "stopped"])
def test_degraded_mode_without_a_live_process_keeps_its_states(tmp_path, monkeypatch, console, state):
    launch_dir = _launch_dir(tmp_path, console)
    for proc in (tmp_path / "no-proc", fake_proc(tmp_path, tmp_path)):  # no /proc; a process elsewhere
        monkeypatch.setattr(status, "PROC", proc)
        payload = status.summarize(None, None, launch_dir, MONITOR)
        assert (payload["state"], payload["snakemake_pids"]) == (state, [])


@pytest.mark.parametrize("console,state", DEGRADED_STATES, ids=["no log", "finished", "failed", "stopped"])
def test_degraded_mode_with_a_live_process_is_running(tmp_path, monkeypatch, console, state):
    launch_dir = _launch_dir(tmp_path, console)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    payload = status.summarize(None, None, launch_dir, MONITOR)
    assert (payload["state"], payload["snakemake_pids"]) == ("running", [4242])
    assert "a run started on another host or by another user (only your own Snakemake processes on this " \
           "machine are seen)" in payload["cannot_see"]


EARLIER = """Building DAG of jobs...
Job stats:
job      count
-----  -------
a            1
b            1
total        2

[Mon Nov 16 09:00:01 2026]
localrule a:
    jobid: 1
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 2 steps (50%) done
[Mon Nov 16 09:00:05 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages
"""


def test_a_live_process_takes_nothing_from_an_earlier_runs_log(tmp_path, monkeypatch):
    # Final fix re-review, Minor 2: the newest log can be an earlier run's while a process runs (a dry run or an unlock
    # writes none, and a new run writes its own only once it has started), so running carries no problem, no step
    # counts, no finished jobs and no stage state from it. Task 10c, fix round 2: nor the log's name, nor the outcome
    # row, which the run in progress cannot have written: here an earlier run's, written after that log started.
    launch_dir = _launch_dir(tmp_path, EARLIER)
    log = launch_dir / ".snakemake/log/2026-11-16T090000.000000.snakemake.log"
    out = tmp_path / "out"
    out.mkdir()
    (out / "a.txt").write_text("lines=3\n")
    write_outcome(out, ("2026-11-16T09:00:06", "failure", "b", "-", str(log)))
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    ended = status.summarize(None, out, launch_dir, MONITOR)
    assert (ended["state"], ended["problem"]["rule"], ended["steps"]["done"]) == ("failed", "b", 1)
    assert [job["rule"] for job in ended["last_finished"]] == ["a"]
    assert [stage["state"] for stage in ended["stages"]] == ["done", "failed"]
    assert (ended["console"], ended["outcome"]["finished"]) == (str(log), "2026-11-16T09:00:06")
    lines = status.render_text(ended).splitlines()
    assert {"degraded: no run record, so this comes from Snakemake's own log", f"console: {log}",
            "outcome file: failure, finished 2026-11-16T09:00:06"} <= set(lines)
    proc = fake_proc(tmp_path, launch_dir)
    (proc / "4242/cmdline").write_bytes(b"python\x00-m\x00snakemake\x00-n")  # a live dry run
    monkeypatch.setattr(status, "PROC", proc)
    running = status.summarize(None, out, launch_dir, MONITOR)
    assert (running["state"], running["snakemake_pids"], running["problem"]) == ("running", [4242], None)
    assert running["steps"] == {"done": None, "total": None, "percent": None} and running["last_finished"] == []
    assert [(stage["state"], stage["evidence"]) for stage in running["stages"]] == [
        ("done", "a.txt exists"), ("pending", "nothing matches {sample}/b.txt yet")]
    assert (running["console"], running["outcome"]) == (None, None)
    text = status.render_text(running)
    assert "console:" not in text and "outcome file:" not in text and "own log" not in text, text
    assert "degraded: no run record, so the state comes from the live Snakemake process, and no log is read" in text


def test_a_live_process_outranks_the_outcome_row_without_a_record(tmp_path, monkeypatch):
    launch_dir = _launch_dir(tmp_path, None)
    (tmp_path / "out").mkdir()
    write_outcome(tmp_path / "out", ("2026-11-16T09:05:00", "success", "-", "-", "-"))
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    assert status.summarize(None, tmp_path / "out", launch_dir, MONITOR)["state"] == "finished"
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    assert status.summarize(None, tmp_path / "out", launch_dir, MONITOR)["state"] == "running"


def test_a_record_is_read_as_before_while_a_process_runs(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, tmp_path))  # launch.json's launch_dir
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["snakemake_pids"]) == ("finished", [])


def test_the_launch_dir_check_reports_a_live_run(tmp_path, monkeypatch, capsys):
    # The configure skill's step 7: python tools/status.py --launch-dir <launch folder> --json
    launch_dir = _launch_dir(tmp_path, FINISHED)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    command = ["--launch-dir", str(launch_dir), "--monitor", str(tmp_path / "monitor.yaml")]
    assert status.main([*command, "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert (payload["state"], payload["snakemake_pids"]) == ("running", [4242])
    assert status.main(command) == 0
    text = capsys.readouterr().out
    assert text.startswith("toy run: running\n") and "live Snakemake process in the launch folder: PID 4242" in text


def test_without_a_config_the_conditional_stages_are_named():
    _, notes = status.applicable_stages(_conditional(SHOTGUN), None)
    assert "shotgun step" in notes[-1] and "first step" not in notes[-1]

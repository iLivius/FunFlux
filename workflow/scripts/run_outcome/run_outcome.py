"""Record how a FunFlux run ended: one row in logs/run_outcome.tsv and one line on the console.

Why this is needed
------------------
Snakemake ends a run with lines of its own and an exit status (0 when every job worked, 1
otherwise). After a failure, the jobs that failed are named in "Error in rule ..." blocks
somewhere above, often hundreds of lines up, between the lines of the jobs that went on, and
nothing about the outcome is kept in the output folder. This module (a file of functions that
the Snakefile calls) gives every run that ran jobs:
  * one line at the end, on the console, that says whether the run succeeded, failed or was
    stopped, and after a failure which jobs failed and where their logs are;
  * one row in <output_dir>/logs/run_outcome.tsv with the same facts, so that the outcome
    of the latest run, and of the runs before it, can be read later without the console.
After a run that failed or was stopped it may print one more line. The MultiQC report waits for
every sample, so a run in which a sample did not finish does not make it, even if the others did. A
"[FunFlux] NOTE: ..." line then gives the command that makes a report of the samples that have
every file the report reads (rule multiqc_partial; see suggest_partial_report()).

Who calls it
------------
The onsuccess: and onerror: handlers at the end of workflow/Snakefile, the code Snakemake
runs once when a run ends, in the main Snakemake process. They call report_run_end() with:
  * "success" or "failure" (Snakemake has no handler of its own for a run that was stopped: it
    calls onerror, and report_run_end() then tells a stopped run from a failed one);
  * `log`, which Snakemake hands every handler: the path of its own log of this start,
    <launch folder>/.snakemake/log/<date and time>.snakemake.log;
  * the path of the table (RUN_OUTCOME_TSV, set in workflow/rules/shared/00_common.smk).
The onerror handler then calls suggest_partial_report() with `log` and four names from
workflow/rules/shared/90_report.smk and 00_common.smk: the path of the report, the files it reads
for each sample, the path of the partial report and the command that makes it.
The Snakefile loads this file as a module; no rule runs it.

The table
---------
Tab-separated, one header line, then one row per run that ran jobs, the latest last:
    finished       when the run ended: the local date and time, to the second
                   (2026-11-23T14:05:09)
    outcome        success, failure (a job failed) or stopped (Snakemake was told to stop, with
                   Ctrl-C or a kill signal, and no job had failed before that)
    failed_jobs    the jobs that ended with an error, each as "rule (wildcards)", separated by
                   ";" (funannotate_prediction (sample=B0510)); "-" when there are none.
                   Wildcards are what tells the jobs of one rule apart, here the sample. The
                   jobs that ended with an error after a stop are listed as well
    job_logs       the log files of those jobs, separated by ";"; "-" when there are none
    snakemake_log  Snakemake's own log of this start; "-" when there is none
Rows are only ever added, never changed. FunFlux 2.2.0 wrote failure for a stopped run.

How a stop is told from a failure
---------------------------------
Snakemake writes a line to its log when it is told to stop (STOP_LINES). A job reported as failed
above that line failed by itself, and the run counts as a failure, because there is something to
put right. Without such a job, the run counts as stopped. A job reported below the line is named
as well, and what that means depends on how the run was stopped:
  * Ctrl-C in a terminal reaches Snakemake and the tools of the running jobs at the same moment.
    The tools end at once, and Snakemake reports their jobs as failed, although nothing is wrong
    with them. When several jobs run, some of these reports can even stand just above the line.
    Two signs tell them from the report of a job that failed by itself: the report names Ctrl-C as
    its cause (ENDED_BY_CTRL_C), or it has the same time, to the second, as the first report below
    the line (REPORT_TIME). The stop is taken to begin at the first report with one of these signs:
    a report above that one counts as a failed job, and every report after it as an effect of the
    stop.
  * A plain kill reaches Snakemake alone, which lets the running jobs finish. A job reported as
    failed in that time failed by itself. The run still counts as stopped, and the line on the
    console says that the log of the job should be read.
Snakemake started with --quiet names no job in its log, so a job that failed before the stop cannot
be seen. The run then counts as stopped, and the line on the console says that FunFlux cannot tell
whether a job had failed. With --quiet all, not even the stop is in the log, and the run is recorded
as a failure without a failed job. A run killed outright (kill -9, a power cut, a terminal window
that is closed) ends before any row is written.

How the failed jobs are found
-----------------------------
By reading Snakemake's own log of the start; find_failed_jobs() describes the lines it
reads. Snakemake 9.14.6, the oldest version FunFlux runs with, and 9.27.1 write them the same
way (their code was compared). Should a later version write them differently, the failed jobs
would be missing from the row and the line, and a stopped run would be recorded as a failure.
Whether the run succeeded would still be right, because the handler Snakemake calls tells it.
suggest_partial_report() also reads the "Job stats:" table and the "Finished jobid" lines of the
same log, which both versions write the same way too; without them, only the files on disk decide
whether its NOTE comes.

Uses only the Python standard library. Tests: test_run_outcome.py (same folder).
"""

import datetime
import os
import re
import sys

# The columns of the table, in their order. The text at the top says what each one holds.
TABLE_COLUMNS = ["finished", "outcome", "failed_jobs", "job_logs", "snakemake_log"]

# What a cell holds when there is nothing to put in it.
NOTHING = "-"


# ── The lines of Snakemake's log that tell which jobs failed ──
#
# When a job starts, Snakemake writes a block that describes it. The first line names the
# rule: "rule <name>:", or "localrule <name>:" for a job that runs on the computer that runs
# Snakemake itself (without a cluster every job does; on a cluster, FunFlux's download steps,
# for example), or the same with "checkpoint" in place of "rule". The items under it are
# indented:
#     localrule funannotate_prediction:
#         input: ...
#         output: ...
#         log: /data/out/logs/funannotate_prediction_B0510.log
#         jobid: 44
#         reason: ...
#         wildcards: sample=B0510
#         threads: 22
#         resources: ...
# The job id is unique within one start of Snakemake. A rule that runs once per run (a
# download, for example) has no wildcards line.
# The header may stand after four spaces: Snakemake indents the blocks of the jobs of a
# group job (several jobs sent to a cluster as one) by four spaces. A deeper line that looks
# the same is not a header: the summary Snakemake writes when a group job fails lists its
# jobs as "rule <name>:" lines eight spaces deep, without their wildcards.
# The pattern in words: four spaces or none, "local" or nothing, "rule" or "checkpoint", a
# space, the rule's name, a colon, and then the end of the line. The code takes the rule's name
# from it with group(1), the first part in brackets: (\S+), a run of characters without a space.
# (Brackets that begin with "?:" only hold a part of the pattern together and are not counted.)
JOB_START = re.compile(r"^(?: {4})?(?:local)?(?:rule|checkpoint) (\S+):$")

# For a rule with a message of its own (`message:`, as rule multiqc_partial has), Snakemake writes
# that message when the job starts, with the job id, in place of the block above:
#     Job 0: [FunFlux] NOTE multiqc_partial: the partial report holds 2 of 3 samples ...
# The code takes the job id from it with group(1).
JOB_MESSAGE = re.compile(r"^Job (\d+): ")

# The beginning of the line Snakemake writes each time it starts jobs. The line is also there when
# Snakemake was started with --quiet and leaves out the blocks:
#     Execute 2 jobs...
JOBS_STARTED = "Execute "

# When a job fails, Snakemake writes a second block. It repeats the job id and the log, but
# not the wildcards, which are therefore taken from the start block with the same job id:
#     Error in rule funannotate_prediction:
#         message: None
#         jobid: 44
#         input: ...
#         output: ...
#         log: /data/out/logs/funannotate_prediction_B0510.log (check log file(s) for error details)
#         conda-env: ...
#         shell:
#             <the job's command, over many lines>
#             (command exited with non-zero exit code)
# On a cluster, the log item can also name the cluster's own log of the job. As for the
# start block, the header may stand after four spaces (a job of a group job).
JOB_ERROR = re.compile(r"^(?: {4})?Error in rule (\S+):$")

# The indented items of either block that are needed here: the job id, the log or logs, the
# wildcards, and "shell:", after which the job's command follows. The command can hold any
# text, so nothing after "shell:" is read as an item. The code takes two parts from such a
# line: the name of the item, group(1), and what stands after the colon, its value, group(2).
BLOCK_ITEM = re.compile(r"^\s+(jobid|log|wildcards|shell):\s?(.*)$")

# What Snakemake writes after the log paths in an error block.
LOG_PATHS_SUFFIX = " (check log file(s) for error details)"

# A job whose command ended without an error but did not make every file it should have
# made. Snakemake writes no error block for it, only these two lines:
#     MissingOutputException in rule <name> in file "<rule file>", line <n>:
#     Job <job id>  completed successfully, but some output files are missing. ...
MISSING_OUTPUT_RULE = re.compile(r"^MissingOutputException in rule (\S+) in file ")
MISSING_OUTPUT_JOB = re.compile(r"^Job (\d+)\s+completed successfully, but some output files are missing")

# The beginning of the line Snakemake writes when it is told to stop. The first is for Ctrl-C, the
# second for a plain kill, after which Snakemake lets the running jobs finish and starts no more.
STOP_LINES = (
    "Terminating processes on user request",
    "Will exit after finishing currently running jobs",
)

# The report of a failed job begins with the cause and the time; its "Error in rule ..." block
# (JOB_ERROR above) follows:
#     Command 'set -euo pipefail;  blastn ...' died with <Signals.SIGINT: 2>.
#     [Thu Dec 31 02:02:44 2026]
#     Error in rule blast_contigs:
# ENDED_BY_CTRL_C is the end of the first line when Ctrl-C was the cause: SIGINT is the signal that
# Ctrl-C sends. Tools that catch the signal and end with an exit status of their own, as BUSCO
# does, give another cause ("returned non-zero exit status 1.").
# REPORT_TIME is the second line. In words: a bracket, the weekday, the month, the day (with a
# space before a day of one digit), the time, the year, a bracket and the end of the line.
ENDED_BY_CTRL_C = "died with <Signals.SIGINT: 2>."
REPORT_TIME = re.compile(r"^\[\w{3} \w{3} [ \d]\d \d\d:\d\d:\d\d \d{4}\]$")


def lines_before_stop(log_lines):
    """The part of Snakemake's log that was written before the run was told to stop.

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns these lines as a list, or None when the log does not say that the run was stopped.
    Called by report_run_end(), which looks for failed jobs in this part alone to find those
    that failed by themselves.
    """
    # The line that says so (startswith() tries both beginnings of STOP_LINES).
    stop_number = None
    for number, line in enumerate(log_lines):
        if line.startswith(STOP_LINES):
            stop_number = number
            break
    if stop_number is None:
        return None

    # The time of the first report below that line; it stays None when there is no report.
    time_of_stop = None
    for line in log_lines[stop_number:]:
        if REPORT_TIME.match(line):
            time_of_stop = line.rstrip()
            break

    # The reports of jobs that the stop ended can stand above that line. The part before the stop
    # then ends at the first line that shows one of the two signs explained at the top.
    lines_above = log_lines[:stop_number]
    for number, line in enumerate(lines_above):
        text = line.rstrip()
        if text.endswith(ENDED_BY_CTRL_C) or text == time_of_stop:
            return lines_above[:number]
    return lines_above


def log_names_jobs(log_lines):
    """Whether Snakemake's log names the jobs that ran. It does not when Snakemake was started
    with --quiet: the blocks of the jobs that started or failed are then left out.

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns True or False. It also returns True when no job had started yet: the log then leaves no
    job out. Called by report_run_end() for a run that was stopped.
    """
    jobs_started = False
    for raw_line in log_lines:
        line = raw_line.rstrip("\r\n")
        if JOB_START.match(line) or JOB_MESSAGE.match(line) or JOB_ERROR.match(line):
            return True
        # Jobs started, and no line so far names one of them.
        if line.startswith(JOBS_STARTED):
            jobs_started = True
    return not jobs_started


def find_failed_jobs(log_lines):
    """The jobs that Snakemake's log reports as failed, in the order in which they failed.

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns a list with one dictionary per failed job:
        rule       the rule's name
        wildcards  the job's wildcards as Snakemake writes them ("sample=B0510"), or ""
                   for a job without wildcards (or when the log does not say)
        logs       a list of the job's log files; empty when its rule has none
    for example
        [{"rule": "funannotate_prediction", "wildcards": "sample=B0510",
          "logs": ["/data/out/logs/funannotate_prediction_B0510.log"]}]
    A job that failed and was then started again counts only if it failed again (_file_block()).
    When Snakemake was started with --quiet, its log holds none of these blocks, and the list
    is empty.
    Called by report_run_end() (the failed jobs for the row and the line) and
    suggest_partial_report() (to stay quiet after a failed multiqc_partial job).
    """
    # Two dictionaries collect what is read. A dictionary keeps its entries in the order in which
    # they were added, so failed holds the jobs in the order in which they failed.
    started = {}   # job id -> the start block of that job: its rule, wildcards and logs
    failed = {}    # job id -> the error of that job: its rule and logs
    block = None   # the block being read, while its indented items follow
    missing_output_rule = ""   # the rule named by the last MissingOutputException line

    for raw_line in log_lines:
        line = raw_line.rstrip("\r\n")

        # A block header (a job starts, or a job failed) begins a new block; the block read
        # until now is complete.
        start_header = JOB_START.match(line)
        error_header = JOB_ERROR.match(line)
        if start_header or error_header:
            _file_block(block, started, failed)
            if start_header:
                block = {"kind": "start", "rule": start_header.group(1)}
            else:
                block = {"kind": "error", "rule": error_header.group(1)}
            block["jobid"] = ""
            block["wildcards"] = ""
            block["logs"] = []
            continue

        # An indented line (one that starts with a space or a tab) belongs to the block being
        # read. Only the items listed in BLOCK_ITEM matter; the others (input, output,
        # reason, ...) are passed over.
        if block is not None and line[:1] in (" ", "\t"):
            item = BLOCK_ITEM.match(line)
            if item is None:
                continue
            # The item's name and its value. "shell:" ends the block, because the job's command
            # follows it; the other three are kept in the block.
            key = item.group(1)
            value = item.group(2).strip()
            if key == "shell":
                _file_block(block, started, failed)
                block = None
            elif key == "jobid":
                block["jobid"] = value
            elif key == "wildcards":
                block["wildcards"] = value
            elif key == "log":
                block["logs"] = split_log_paths(value)
            continue

        # Any other line ends the block being read, and may itself be one of the single
        # lines that matter: a job that starts with a message, or a job that left a file missing.
        _file_block(block, started, failed)
        block = None

        # A job of a rule with a message of its own starts. If it had failed before, this is its
        # next attempt, and its failure no longer counts (see _file_block()).
        job_message = JOB_MESSAGE.match(line)
        if job_message:
            failed.pop(job_message.group(1), None)
            continue
        # A job that left a file missing: the first of its two lines names the rule, which is
        # remembered until the second line gives the job id. Neither line names a log.
        missing_rule = MISSING_OUTPUT_RULE.match(line)
        if missing_rule:
            missing_output_rule = missing_rule.group(1)
            continue
        missing_job = MISSING_OUTPUT_JOB.match(line)
        if missing_job:
            failed[missing_job.group(1)] = {"rule": missing_output_rule, "logs": []}

    # The log may end inside a block.
    _file_block(block, started, failed)

    # Each failure, completed from the start block of the same job: the wildcards always come
    # from there, and the rule and the logs when the failure did not name them (a missing
    # output names no log; a MissingOutputException line cut off from the log, no rule). A job
    # whose rule neither of them names is called by its number, for example "job 44".
    failed_jobs = []
    for jobid, failure in failed.items():
        start = started.get(jobid, {})
        rule = failure["rule"]
        if not rule:
            rule = start.get("rule", f"job {jobid}")
        logs = failure["logs"]
        if not logs:
            logs = start.get("logs", [])
        failed_jobs.append({"rule": rule, "wildcards": start.get("wildcards", ""), "logs": logs})
    return failed_jobs


def _file_block(block, started, failed):
    """Store a block that has been read to its end: a start block in `started`, an error block
    in `failed`, both under the job's id.

    block:            the block, a dictionary with kind ("start" or "error"), rule, jobid,
                      wildcards and logs, or None when no block was being read
    started, failed:  the two dictionaries of find_failed_jobs(), job id -> block. They are
                      changed in place, so nothing is returned.
    A block without a job id is dropped; Snakemake always writes one, so this happens only if
    the log was cut off. Called by find_failed_jobs() only.
    """
    if block is None or not block["jobid"]:
        return
    if block["kind"] == "start":
        started[block["jobid"]] = block
        # A job can start a second time after it failed, when its rule allows a second attempt
        # (`retries:`, as rule iprscan_annotation has). Its first failure then no longer counts, and
        # pop() takes it out of failed (None: do nothing when the job is not in there). If the second
        # attempt fails as well, a new error block follows. The line "Trying to restart job 4." right
        # after a failure does not count as a new start: Snakemake also writes it when the run is
        # ending and no job starts again.
        failed.pop(block["jobid"], None)
    else:
        failed[block["jobid"]] = block


def split_log_paths(text):
    """The log paths of one log item of a Snakemake block, as a list.

    Snakemake joins several paths with ", ", and an error block ends the item with
    LOG_PATHS_SUFFIX, which is removed first. For example,
        "/data/a.log, /data/b.log (check log file(s) for error details)"
    gives ["/data/a.log", "/data/b.log"]. An empty item gives an empty list.
    Called by find_failed_jobs().
    """
    text = text.removesuffix(LOG_PATHS_SUFFIX)
    paths = []
    for path in text.split(", "):
        path = path.strip()
        if path:
            paths.append(path)
    return paths


def describe_job(job):
    """A failed job as one text: "rule (wildcards)", or the rule alone for a job without
    wildcards. For example "funannotate_prediction (sample=B0510)" or "funannotate_db".
    Called by append_outcome_row() (the table), outcome_message() (the line) and report_run_end()
    (to tell the jobs that failed before a stop from the others)."""
    if job["wildcards"]:
        return f"{job['rule']} ({job['wildcards']})"
    return job["rule"]


def snakemake_own_log(log_paths):
    """Snakemake's own log of this start, from the value `log` of a handler, or "" if none.

    Snakemake 9 hands the handlers a list: its own log, plus the file of any logger plugin
    the user added. A single path given as text is accepted too. Snakemake's own log is the
    one whose name ends in ".snakemake.log" (it is named after the time the start began).
    Called by report_run_end() and suggest_partial_report(), which read that log.
    """
    if not log_paths:
        return ""
    # A single path as text becomes a list of one, so that the loop works for both.
    if isinstance(log_paths, str):
        log_paths = [log_paths]
    for path in log_paths:
        if str(path).endswith(".snakemake.log"):
            return str(path)
    return ""


def read_log_lines(path):
    """The lines of a log file, as a list of text lines. A byte that is not valid text (output
    of a tool that was copied into a message) becomes a placeholder character instead of
    stopping the reading.
    Called by report_run_end() and suggest_partial_report(), for Snakemake's own log."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        return handle.readlines()


def _one_line(text):
    """The text of one cell, with a space for every tab and line break.

    A cell of the table must hold neither, or the row would break apart. File names never hold
    them in practice; this is a safeguard. Called by append_outcome_row() only.
    """
    return str(text).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def append_outcome_row(table_path, finished, outcome, failed_jobs, snakemake_log):
    """Add one row to the outcome table, with a header line first if the table is new.

    table_path:     the table (RUN_OUTCOME_TSV); its folder is created when it is missing
    finished:       the date and time the run ended, as text
    outcome:        "success", "failure" or "stopped"
    failed_jobs:    the list find_failed_jobs() returned (empty after a success)
    snakemake_log:  the path of Snakemake's own log of this start, or ""
    The cells are separated by tabs. A run without a failed job gets "-" in the cells
    failed_jobs and job_logs. A table that cannot be written raises an OSError, which
    report_run_end() answers with a NOTE.
    Called by report_run_end().
    """
    # The failed jobs in words, and all their logs in one list.
    job_descriptions = []
    log_paths = []
    for job in failed_jobs:
        job_descriptions.append(describe_job(job))
        log_paths.extend(job["logs"])

    # The five cells, in the order of TABLE_COLUMNS. An empty list joins to "", and `or` then
    # puts NOTHING ("-") in its place, as it does for a missing Snakemake log.
    row = [
        finished,
        outcome,
        ";".join(job_descriptions) or NOTHING,
        ";".join(log_paths) or NOTHING,
        snakemake_log or NOTHING,
    ]

    # Make the folder when it is missing. A table that does not exist yet, or is empty, gets
    # the header line first. "a" opens the file to add at its end, so the rows of the earlier
    # runs stay as they are.
    table_folder = os.path.dirname(table_path)
    if table_folder:
        os.makedirs(table_folder, exist_ok=True)
    table_is_new = not os.path.exists(table_path) or os.path.getsize(table_path) == 0
    with open(table_path, "a", encoding="utf-8") as table:
        if table_is_new:
            table.write("\t".join(TABLE_COLUMNS) + "\n")
        cells = []
        for value in row:
            cells.append(_one_line(value))
        table.write("\t".join(cells) + "\n")


def outcome_message(outcome, failed_jobs, jobs_after_stop, snakemake_log, table_path,
                    table_written=True, jobs_in_log=True):
    """The one line printed at the end of the run: what happened, and what to do next. The line
    names the table, unless the row could not be written (table_written False);
    report_run_end() then prints a NOTE after it.

    outcome:         "success", "failure" or "stopped"
    failed_jobs:     the jobs that failed by themselves (empty after a success or a stop)
    jobs_after_stop: the jobs that ended with an error after Snakemake was told to stop (empty
                     when it was not)
    snakemake_log:   the path of Snakemake's own log of this start, or ""
    table_path:      the outcome table, to name it in the line
    table_written:   whether the row could be written
    jobs_in_log:     for a stopped run, whether Snakemake's log names the jobs (log_names_jobs())
    Returns the text of the line, one of four:
        "[FunFlux] RUN SUCCEEDED: every requested file is complete ..."
        "[FunFlux] RUN STOPPED: Snakemake was told to stop ..."
        "[FunFlux] ERROR run: 2 job(s) failed, so the run is incomplete: ...", with the failed
            jobs and their logs
        "[FunFlux] ERROR run: the run ended before every requested file was made, ...", when
            the log names no failed job
    The second and the third end by naming the jobs in jobs_after_stop, if there are any.
    Called by report_run_end().
    """
    # For each of the four lines: where the outcome was written.
    if table_written:
        where_written = f" (outcome written to {table_path})"
    else:
        where_written = ""

    if outcome == "success":
        return f"[FunFlux] RUN SUCCEEDED: every requested file is complete{where_written}."

    # The jobs that ended with an error after the stop, if there are any: a last sentence for the
    # line of a stopped run and for the line of a run in which jobs failed, both below. The log
    # does not always say which signal stopped the run, but the user knows it.
    after_stop_text = ""
    if jobs_after_stop:
        names_after_stop = ", ".join(describe_job(job) for job in jobs_after_stop)
        after_stop_text = (
            f" After Snakemake was told to stop, these jobs ended with an error: {names_after_stop}. "
            f"Ctrl-C causes such errors; after a kill signal, read the logs of these jobs."
        )

    # The user, or the batch system, stopped the run before any job had failed. Ctrl-C usually leaves
    # half-written files; Snakemake then accepts the same command only with --rerun-incomplete, which
    # makes these files again. When the log names no job, the line does not claim that none had failed.
    if outcome == "stopped":
        if jobs_in_log:
            failed_before = "; no job had failed before that"
        else:
            failed_before = (
                ". Its log names no job, as usual with --quiet, so FunFlux cannot tell whether a job "
                "had failed before that"
            )
        return (
            f"[FunFlux] RUN STOPPED: Snakemake was told to stop (Ctrl-C or a kill signal)"
            f"{failed_before}. To go on, start the same command again, with --rerun-incomplete if "
            f"Snakemake asks for it; the jobs that finished are not repeated{where_written}."
            f"{after_stop_text}"
        )

    # A failure. Without the path of Snakemake's log, the line says where to look for it.
    if not snakemake_log:
        snakemake_log = "in .snakemake/log/ of the launch folder"

    # Jobs failed: name each one and its logs, and say what to do.
    if failed_jobs:
        job_descriptions = []
        log_paths = []
        for job in failed_jobs:
            job_descriptions.append(describe_job(job))
            log_paths.extend(job["logs"])
        # When none of the failed jobs has a log file, the line points to Snakemake's own log.
        if log_paths:
            logs_text = ", ".join(log_paths)
        else:
            logs_text = f"none named; see Snakemake's log, {snakemake_log}"
        return (
            f"[FunFlux] ERROR run: {len(failed_jobs)} job(s) failed, so the run is incomplete: "
            f"{', '.join(job_descriptions)}. Their logs: {logs_text}. Fix the cause and start the same "
            f"command again; the jobs that finished are not repeated{where_written}.{after_stop_text}"
        )

    # A failure without a failed job and without a stop line. Usually Snakemake was started with
    # --quiet, and its log names neither the failed jobs nor, with --quiet all, a stop. On a cluster,
    # Snakemake itself may have failed, for example because it could not ask for the state of a job.
    return (
        f"[FunFlux] ERROR run: the run ended before every requested file was made, and "
        f"Snakemake's log names no failed job (the run may have been stopped with Ctrl-C or a "
        f"kill signal, or Snakemake started with --quiet). Read the end of Snakemake's log, "
        f"{snakemake_log}, then start the same command again{where_written}."
    )


def print_line(text):
    """Print one line to standard error, where Snakemake writes its own lines during a run.

    A line that cannot be written is left out. This happens when the terminal window was closed and
    the run went on without it; the row in the table then still says how the run ended.
    Called by report_run_end() and suggest_partial_report(), which must never raise an error.
    """
    try:
        print(text, file=sys.stderr)
    except OSError:
        pass


def report_run_end(outcome, log_paths, table_path):
    """Record the outcome of the run that has just ended, and print it in one line.

    outcome:     "success" (from the onsuccess handler) or "failure" (from onerror)
    log_paths:   the value `log` that Snakemake hands the handler
    table_path:  the outcome table (RUN_OUTCOME_TSV)
    After a failure, the failed jobs are read from Snakemake's own log, and the outcome becomes
    "stopped" when the run was told to stop and no job had failed before. Then one row is added
    to the table and one line is printed (print_line()). Called by the onsuccess: and onerror:
    handlers at the end of workflow/Snakefile.

    It never raises an error. An error inside a handler would make Snakemake report it and
    end with exit status 1, even after a run in which every job worked. So:
      * a table that cannot be written (a full disk, a folder without write permission)
        still gets the line, without "outcome written to", and a "[FunFlux] NOTE: ..." line
        after it;
      * anything else that goes wrong (it should not happen) is reported in one
        "[FunFlux] NOTE: ..." line.
    Either way, Snakemake ends the run as it would have without this module.
    """
    try:
        # The time, such as 2026-11-23T14:05:09, and Snakemake's log of this start. The log is
        # read only after a failure: after a success there is no failed job to look for.
        finished = datetime.datetime.now().isoformat(timespec="seconds")
        snakemake_log = snakemake_own_log(log_paths)
        jobs_with_error = []   # every job that ended with an error, for the table
        failed_jobs = []       # those that failed by themselves, for the line
        jobs_after_stop = []   # those that ended with an error after a stop, for the line
        jobs_in_log = True     # False when the log of a stopped run names no job (--quiet)
        if outcome == "failure" and snakemake_log and os.path.isfile(snakemake_log):
            log_lines = read_log_lines(snakemake_log)
            jobs_with_error = find_failed_jobs(log_lines)
            failed_jobs = jobs_with_error
            log_before_stop = lines_before_stop(log_lines)
            if log_before_stop is not None:
                # The run was told to stop. The jobs reported before that failed by themselves;
                # the others ended with an error after it.
                failed_jobs = find_failed_jobs(log_before_stop)
                failed_names = [describe_job(job) for job in failed_jobs]
                for job in jobs_with_error:
                    if describe_job(job) not in failed_names:
                        jobs_after_stop.append(job)
                if not failed_jobs:
                    outcome = "stopped"
                    jobs_in_log = log_names_jobs(log_lines)

        # The row first, so that the line can say where the outcome was written. An error is
        # kept in table_error, not raised, because the line must come in any case.
        table_error = None
        try:
            append_outcome_row(table_path, finished, outcome, jobs_with_error, snakemake_log)
        except OSError as error:
            table_error = error

        # The line, and after it the NOTE when the row could not be written.
        table_written = table_error is None
        message = outcome_message(
            outcome, failed_jobs, jobs_after_stop, snakemake_log, table_path, table_written, jobs_in_log
        )
        print_line(message)
        if not table_written:
            print_line(
                f"[FunFlux] NOTE: FunFlux could not add this outcome to {table_path} ({table_error}). "
                f"The line above and Snakemake's exit status still say how the run ended; check that "
                f"this folder can be written before the next run."
            )
    except Exception as error:
        # Anything unforeseen: say at least how the run ended, and what went wrong here.
        if outcome == "success":
            ended = "succeeded"
        elif outcome == "stopped":
            ended = "was stopped"
        else:
            ended = "failed"
        print_line(
            f"[FunFlux] NOTE: the run {ended}, but FunFlux could not report its outcome ({error}). "
            f"Snakemake's own last lines and its exit status say how the run ended."
        )


# ── After a run that failed or was stopped: the NOTE about the partial MultiQC report ──
#
# The MultiQC report (06.report/multiqc_report.html, rule multiqc) waits for every sample, so a
# run in which a sample failed does not make it, even when Snakemake's --keep-going let the other
# samples finish. Rule multiqc_partial (workflow/rules/shared/90_report.smk) makes a report of the
# samples that have every file the report reads, but only when it is named on the command line.
# suggest_partial_report() says so, with the command, in one NOTE after the last line of the run
# ("[FunFlux] ERROR run: ..." or "[FunFlux] RUN STOPPED: ..."), when all three of these hold:
#   1. this run did not ask for the partial report. (When it did, the user has just typed the
#      command the NOTE would give, and typing it again would not help);
#   2. this run has no up-to-date report: the file is missing, or this run planned to make it and
#      did not finish it. A report on disk is then from an earlier run, and the NOTE says so;
#   3. at least one sample, but not every sample, has every file. With none there is nothing to
#      report. With every sample no sample would be left out, and starting the same command again
#      makes the full report, or shows again why MultiQC failed.
# What the run planned is read from the "Job stats:" table near the top of Snakemake's log
# (planned_rules()), and what it finished from the "Finished jobid" lines (finished_rules()).
# Snakemake started with --quiet progress writes neither, but still writes the error blocks, so
# the failed jobs are looked at too.

# The rules that make the partial report and the full report (workflow/rules/shared/90_report.smk),
# as Snakemake's log names them: in its "Job stats:" table, in its "Finished jobid" lines and when
# a job fails.
PARTIAL_REPORT_RULE = "multiqc_partial"
REPORT_RULE = "multiqc"

# The table of the jobs a run plans, which Snakemake writes to its log before the first job
# starts. Each row holds a rule and its number of jobs, and the last row the total:
#     Job stats:
#     job            count
#     -----------  -------
#     multiqc            1
#     total              1
JOB_STATS_TITLE = "Job stats:"

# The line Snakemake writes when a job has finished without error:
#     Finished jobid: 1 (Rule: multiqc)
JOB_FINISHED = re.compile(r"^Finished jobid: \d+ \(Rule: (\S+)\)")


def planned_rules(log_lines):
    """The rules of the jobs this start planned, read from the "Job stats:" table of Snakemake's
    log (JOB_STATS_TITLE above).

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns a set of rule names (each name once), such as {"multiqc", "all"}, empty when the log
    holds no such table (Snakemake started with --quiet leaves it out).
    Called by suggest_partial_report().
    """
    rules = set()
    in_table = False   # True while the lines of the table are read
    for raw_line in log_lines:
        line = raw_line.strip()
        if line == JOB_STATS_TITLE:
            in_table = True
            continue
        if not in_table:
            continue
        fields = line.split()
        # The table ends with its "total" row, or, should that be missing, at an empty line.
        if len(fields) == 0 or fields[0] == "total":
            in_table = False
            continue
        # A row of the table: a rule name, then a number. The header line ("job count") and the
        # line of dashes under it have no number in second place, and are passed over.
        if len(fields) == 2 and fields[1].isdigit():
            rules.add(fields[0])
    return rules


def finished_rules(log_lines):
    """The rules of the jobs that finished without error in this start, read from the lines
    "Finished jobid: <n> (Rule: <name>)" of Snakemake's log (JOB_FINISHED above).

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns a set of rule names, empty when the log holds no such line (Snakemake started with
    --quiet leaves them out). Called by suggest_partial_report().
    """
    rules = set()
    for raw_line in log_lines:
        finished = JOB_FINISHED.match(raw_line.strip())
        if finished:
            rules.add(finished.group(1))
    return rules


def samples_with_every_file(inputs_by_sample):
    """The samples whose files all exist on disk, in the order of inputs_by_sample.

    inputs_by_sample: {sample name: [the paths of the files and folders the report reads for
                      that sample]} (MULTIQC_INPUTS_BY_SAMPLE in 90_report.smk). A folder counts
                      like a file.
    90_report.smk chooses the samples of the partial report with the same test
    (_samples_with_report_inputs()), so the NOTE and the report agree on them.
    Called by suggest_partial_report().
    """
    ready_samples = []
    for sample, paths in inputs_by_sample.items():
        # One missing file is enough to leave the sample out, so the check stops there.
        every_file_exists = True
        for path in paths:
            if not os.path.exists(path):
                every_file_exists = False
                break
        if every_file_exists:
            ready_samples.append(sample)
    return ready_samples


def partial_report_note(report_path, report_on_disk, ready_count, sample_count, partial_report_path,
                        command):
    """The NOTE that suggests the partial report: what is missing and why, how many samples have
    every file, and the command that makes a report of them.

    report_path:          the normal report, which this run did not make
    report_on_disk:       True when a report from an earlier run is at report_path; the NOTE then
                          says so, instead of saying that there is no report
    ready_count:          how many samples have every file the report reads
    sample_count:         how many samples there are in all
    partial_report_path:  the report that the command makes
    command:              that command, for the user to type
    Returns the text of the NOTE, on one line. Called by suggest_partial_report(), which prints
    it.
    """
    # The beginning of the NOTE: an older report is there, or there is none.
    if report_on_disk:
        opening = (
            f"[FunFlux] NOTE: the MultiQC report ({report_path}) is from an earlier run: this run "
            f"did not make it again, because it waits for every sample."
        )
    else:
        opening = (
            f"[FunFlux] NOTE: there is no MultiQC report ({report_path}), because it waits for every "
            f"sample."
        )
    # The rest is the same for both: how many samples are ready, and how to get their report.
    return (
        f"{opening} {ready_count} of {sample_count} samples have every file it reads; to see them in "
        f"a report now, run from the launch folder (add --conda-prefix if you use one): {command}. "
        f"It writes {partial_report_path}; the full report is made once every sample has finished."
    )


def suggest_partial_report(log_paths, report_path, inputs_by_sample, partial_report_path, command):
    """After a run that failed or was stopped, print the NOTE about the partial MultiQC report,
    when it helps.

    log_paths:           the value `log` that Snakemake hands the handler (see report_run_end())
    report_path:         the normal report (MULTIQC_REPORT, 00_common.smk)
    inputs_by_sample:    the files the report reads, for each sample (MULTIQC_INPUTS_BY_SAMPLE,
                         90_report.smk)
    partial_report_path: the partial report (MULTIQC_REPORT_PARTIAL, 90_report.smk)
    command:             the command that makes it (MULTIQC_PARTIAL_COMMAND, 90_report.smk)
    When it helps is listed above PARTIAL_REPORT_RULE. The NOTE comes after the line of
    report_run_end(). Called by the onerror: handler at the end of workflow/Snakefile.

    Like report_run_end(), it never raises an error: anything that goes wrong (it should not
    happen) is reported in one "[FunFlux] NOTE: ..." line instead, and Snakemake ends the run as
    it would have without it.
    """
    try:
        # What this run planned, which of its jobs finished and which failed, all read from
        # Snakemake's own log. Without the log (it should always be there) the three stay empty,
        # and only the files on disk decide.
        log_lines = []
        snakemake_log = snakemake_own_log(log_paths)
        if snakemake_log and os.path.isfile(snakemake_log):
            log_lines = read_log_lines(snakemake_log)
        planned = planned_rules(log_lines)
        finished = finished_rules(log_lines)
        failed = set()
        for job in find_failed_jobs(log_lines):
            failed.add(job["rule"])

        # 1. This run asked for the partial report: no NOTE (the first condition above).
        if PARTIAL_REPORT_RULE in planned or PARTIAL_REPORT_RULE in failed:
            return

        # 2. This run has an up-to-date report: the file is there, and this run did not plan
        #    rule multiqc and leave it unfinished. No NOTE.
        report_on_disk = os.path.exists(report_path)
        report_left_unmade = REPORT_RULE in planned and REPORT_RULE not in finished
        if report_on_disk and not report_left_unmade:
            return

        # 3. No sample, or every sample, has every file the report reads: no NOTE.
        ready_samples = samples_with_every_file(inputs_by_sample)
        sample_count = len(inputs_by_sample)
        if len(ready_samples) == 0 or len(ready_samples) == sample_count:
            return

        # Some samples are ready and others are not, and there is no up-to-date report: the NOTE
        # helps.
        note = partial_report_note(report_path, report_on_disk, len(ready_samples), sample_count,
                                   partial_report_path, command)
        print_line(note)
    except Exception as error:
        # Anything unforeseen is told in one line; the run ends as it would have.
        print_line(
            f"[FunFlux] NOTE: FunFlux could not check whether a MultiQC report of the samples that "
            f"finished can be made ({error}). The Report page of the documentation says how to make one."
        )

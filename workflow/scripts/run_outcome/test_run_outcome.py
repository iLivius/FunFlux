"""Tests for run_outcome.py.

What the module does, in one sentence: when a run ends, it reads which jobs failed from
Snakemake's own log, adds one row to logs/run_outcome.tsv and prints one line that says how
the run ended.

The promises these tests pin down:
  * a failed job is found with its rule, its wildcards (taken from the block Snakemake wrote
    when the job started, because the error block does not repeat them) and its log;
  * a job that finished is not reported; a job that left an output missing is (Snakemake
    writes no error block for it); a job that failed once and then worked on its second
    attempt is not, but one that failed twice is, once, and so is one that had a second attempt
    left and was not started again, because the run was ending;
  * the job of a failed group job (cluster only) keeps the wildcards of its start block;
  * a log without job blocks (Snakemake started with --quiet) gives no failed job;
  * a run that Snakemake was told to stop (Ctrl-C or a plain kill) is recorded as "stopped", with
    the jobs that ended with an error after the stop, and prints "[FunFlux] RUN STOPPED: ...";
    when a job had failed before the stop, it stays a failure, and the line tells that job from
    the others; when the log leaves out the names of the jobs that ran (--quiet), the line says that
    FunFlux cannot tell whether a job had failed before the stop;
  * the report of a job that the stop ended can stand above Snakemake's line about the stop. The
    stop is taken to begin at the first report that names Ctrl-C or has the same time as the first
    report below the line: the jobs reported from there on were ended by the stop, those reported
    earlier had failed. When the log has no line about a stop, a job ended by Ctrl-C's signal is a
    failed job as well;
  * the table gets its header line once, then one row per call, with "-" in empty cells;
  * report_run_end() prints "[FunFlux] RUN SUCCEEDED: ..." or "[FunFlux] ERROR run: ..." and
    never raises: when the table cannot be written, the line still comes, without "outcome
    written to", followed by a "[FunFlux] NOTE: ..." line; any other error gives one NOTE; when
    the terminal is gone and nothing can be printed, the row is still written;
  * the rules a run planned are read from the "Job stats:" table of Snakemake's log, and the
    rules of the jobs that finished from its "Finished jobid" lines;
  * suggest_partial_report() prints its NOTE, with the command that makes the partial MultiQC
    report, only when the run has no up-to-date report and some, but not all, samples have
    every file it reads. The report is not up to date when it is missing, or when the run
    planned rule multiqc and did not finish it; the NOTE then says that the report on disk is
    from an earlier run. A report on disk that the run did not plan to make again needs no
    NOTE. The NOTE never comes after a run that asked for the partial report, whether the
    partial report itself failed or a step before it; and it never raises.

The log excerpts below are copied from real Snakemake 9.27.1 logs, trimmed to the lines that
matter, with long lines shortened and the folders replaced by short neutral ones (/data/...):
  * REAL_FAILURE_LOG, from a hybrid-mode run on the public Botrytis cinerea B05.10 data in
    which funannotate predict failed;
  * MISSING_AND_RETRY_LOG, from a three-rule test workflow made to fail in three ways: a
    command that fails (rule make, wildcard s=B), a command that ends without error but makes
    no output (rule missing), and a command that fails on its first attempt only (rule
    retry_ok, which allows a second attempt);
  * FAILED_THEN_CTRL_C_LOG, from a small test workflow run with --keep-going in a terminal: rule
    bad failed, and Ctrl-C was then pressed while rule long was running;
  * QUIET_STOP_LOG, from the same workflow, stopped in the same way but started with --quiet;
  * PLAIN_KILL_LOG, from the same workflow without rule bad, after a plain kill;
  * ERROR_BEFORE_STOP_LINE_LOG, from the same workflow with jobs that keep their cores busy, stopped
    with Ctrl-C: the error of the first job reached the log before the line about the stop;
  * FAILED_AFTER_KILL_LOG, from the same workflow after a plain kill: rule latebad failed by itself
    while Snakemake waited for the running jobs;
  * MESSAGE_STOP_LOG, from a rule with a message of its own (as rule multiqc_partial has), after a
    plain kill: the message stands where other rules have their start block;
  * PARTIAL_REPORT_FAILURE_LOG, from a run of rule multiqc_partial on two contigs-mode samples
    made of the B05.10 results, which failed because MultiQC was not installed;
  * TELOMERE_DB_FAILURE_LOG, from a run of rule telomere_db alone on the same samples, which
    failed because its download link was made to point at a file that does not exist;
  * PARTIAL_RUN_STEP_FAILS_LOG and SECOND_BATCH_FAILURE_LOG, from a small test workflow that
    copies the shape of FunFlux's report stage: per sample an assembly, a QUAST folder, a
    prediction (rule pred) and a contig summary, then rule multiqc, or rule multiqc_partial
    when it is named. The first is a run of multiqc_partial in which the prediction of a sample,
    planned again after a setting changed, failed; the second a second batch of samples (S3,
    S4) run into the output folder of a finished first batch, in which S4's prediction failed,
    so rule multiqc was planned but never ran.
Every file the tests write goes into pytest's temporary folder (tmp_path).

Run: pytest workflow/scripts/run_outcome/test_run_outcome.py
"""

import os
import re
import sys

# The module sits in the same folder as this test file. Putting that folder first on the
# list of places where Python looks for modules makes "import run_outcome" work wherever
# pytest is started from.
TEST_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TEST_DIR)

import run_outcome  # noqa: E402  (this import must come after the line above)


REAL_FAILURE_LOG = """\
[Sun Nov 15 04:07:51 2026]
localrule tiberius_gff3:
    input: /data/funflux_out/04.annotation/B0510/tiberius/tiberius.gtf
    output: /data/funflux_out/04.annotation/B0510/tiberius/tiberius.evm.gff3
    log: /data/funflux_out/logs/tiberius_gff3_B0510.log
    jobid: 48
    reason: Missing output files: /data/funflux_out/04.annotation/B0510/tiberius/tiberius.evm.gff3
    wildcards: sample=B0510
    resources: tmpdir=/data/tmp
Activating conda environment: /data/conda/db47257253be1963831282c764cdbd79_
[Sun Nov 15 04:07:54 2026]
Finished jobid: 48 (Rule: tiberius_gff3)
58 of 69 steps (84%) done
Select jobs to execute...
[Sun Nov 15 04:07:58 2026]
Finished jobid: 63 (Rule: its_classification)
59 of 69 steps (86%) done
Execute 1 jobs...
[Sun Nov 15 04:07:58 2026]
localrule funannotate_prediction:
    input: /data/funflux_out/04.annotation/B0510/contigs_mask.fasta, /data/funflux_out/04.annotation/B0510/augustus_model.txt
    output: /data/funflux_out/04.annotation/B0510/funannotate
    log: /data/funflux_out/logs/funannotate_prediction_B0510.log
    jobid: 44
    reason: Missing output files: /data/funflux_out/04.annotation/B0510/funannotate
    wildcards: sample=B0510
    threads: 22
    resources: tmpdir=/data/tmp, runtime=2880, mem_mb=262144, mem=262.14 GB, mem_mib=250000
Activating conda environment: /data/conda/db47257253be1963831282c764cdbd79_
RuleException:
CalledProcessError in file "/data/FunFlux/workflow/rules/shared/40_annotation.smk", line 666:
Command 'source /opt/miniconda3/bin/activate '/data/conda/db47257253be1963831282c764cdbd79_'; set -euo pipefail;
        export FUNANNOTATE_DB="/data/funannotate_db"
        # What AUGUSTUS does for this sample (stored model or training), first in the log.
        cat /data/funflux_out/04.annotation/B0510/augustus_model.txt >> /data/funflux_out/logs/funannotate_prediction_B0510.log
        funannotate predict             -i /data/funflux_out/04.annotation/B0510/contigs_mask.fasta             -s 'Botrytis cinerea'
[Sun Nov 15 04:08:10 2026]
Error in rule funannotate_prediction:
    message: None
    jobid: 44
    input: /data/funflux_out/04.annotation/B0510/contigs_mask.fasta, /data/funflux_out/04.annotation/B0510/augustus_model.txt
    output: /data/funflux_out/04.annotation/B0510/funannotate
    log: /data/funflux_out/logs/funannotate_prediction_B0510.log (check log file(s) for error details)
    conda-env: /data/conda/db47257253be1963831282c764cdbd79_
    shell:

        export FUNANNOTATE_DB="/data/funannotate_db"
        # What AUGUSTUS does for this sample (stored model or training), first in the log.
        cat /data/funflux_out/04.annotation/B0510/augustus_model.txt >> /data/funflux_out/logs/funannotate_prediction_B0510.log

        funannotate predict             -i /data/funflux_out/04.annotation/B0510/contigs_mask.fasta             -s 'Botrytis cinerea'

        (command exited with non-zero exit code)
Removing output files of failed job funannotate_prediction since they might be corrupted:
/data/funflux_out/04.annotation/B0510/funannotate
Exiting because a job execution failed. Look above for error messages
Complete log(s): /data/launch/.snakemake/log/2026-11-14T224753.306457.snakemake.log
Elapsed time: 5:20:16.955334
WorkflowError:
At least one job did not complete successfully.
"""

FAILED_THEN_CTRL_C_LOG = """\
localrule bad:
    output: out/bad_X.txt
    log: out/logs/bad_X.log
    jobid: 3
    reason: Missing output files: out/bad_X.txt
    wildcards: sample=X
    resources: tmpdir=/tmp
[Thu Dec 31 01:07:14 2026]
localrule long:
    output: out/long_A.txt
    log: out/logs/long_A.log
    jobid: 2
    reason: Missing output files: out/long_A.txt
    wildcards: sample=A
    resources: tmpdir=/tmp
[Thu Dec 31 01:07:15 2026]
Error in rule bad:
    message: None
    jobid: 3
    output: out/bad_X.txt
    log: out/logs/bad_X.log (check log file(s) for error details)
    shell:
        set -euo pipefail; sleep 1; echo broken > out/logs/bad_X.log; exit 1
        (command exited with non-zero exit code)
Terminating processes on user request, this might take some time.
[Thu Dec 31 01:07:17 2026]
Error in rule long:
    message: None
    jobid: 2
    output: out/long_A.txt
    log: out/logs/long_A.log (check log file(s) for error details)
    shell:
        set -euo pipefail; sleep 25 2> out/logs/long_A.log; echo ok > out/long_A.txt
        (command exited with non-zero exit code)
"""

QUIET_STOP_LOG = """\
Execute 2 jobs...
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 23:
Command 'set -euo pipefail;  sleep 1; echo broken > out/logs/bad_X.log; exit 1' returned non-zero exit status 1.
Terminating processes on user request, this might take some time.
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 13:
Command 'set -euo pipefail;  sleep 25 2> out/logs/long_A.log; echo ok > out/long_A.txt' died with <Signals.SIGINT: 2>.
Complete log(s): /data/launch/.snakemake/log/2026-12-31T015212.533920.snakemake.log
"""

PLAIN_KILL_LOG = """\
localrule long:
    output: out/long_A.txt
    log: out/logs/long_A.log
    jobid: 2
    reason: Missing output files: out/long_A.txt
    wildcards: sample=A
    resources: tmpdir=/tmp
Will exit after finishing currently running jobs (scheduler).
[Thu Dec 31 01:07:21 2026]
Finished jobid: 2 (Rule: long)
1 of 3 steps (33%) done
Will exit after finishing currently running jobs (scheduler).
Shutting down, this might take some time.
"""

ERROR_BEFORE_STOP_LINE_LOG = """\
localrule busy:
    output: out/busy_1.txt
    log: out/logs/busy_1.log
    jobid: 2
    reason: Missing output files: out/busy_1.txt
    wildcards: sample=1
    resources: tmpdir=/tmp
[Thu Dec 31 02:02:43 2026]
localrule busy:
    output: out/busy_0.txt
    log: out/logs/busy_0.log
    jobid: 1
    reason: Missing output files: out/busy_0.txt
    wildcards: sample=0
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 47:
Command 'set -euo pipefail;  echo half > out/busy_1.txt; md5sum /dev/zero > out/logs/busy_1.log' died with <Signals.SIGINT: 2>.
[Thu Dec 31 02:02:44 2026]
Error in rule busy:
    message: None
    jobid: 2
    output: out/busy_1.txt
    log: out/logs/busy_1.log (check log file(s) for error details)
    shell:
        echo half > out/busy_1.txt; md5sum /dev/zero > out/logs/busy_1.log
        (command exited with non-zero exit code)
Terminating processes on user request, this might take some time.
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 47:
Command 'set -euo pipefail;  echo half > out/busy_0.txt; md5sum /dev/zero > out/logs/busy_0.log' died with <Signals.SIGINT: 2>.
[Thu Dec 31 02:02:44 2026]
Error in rule busy:
    message: None
    jobid: 1
    output: out/busy_0.txt
    log: out/logs/busy_0.log (check log file(s) for error details)
    shell:
        echo half > out/busy_0.txt; md5sum /dev/zero > out/logs/busy_0.log
        (command exited with non-zero exit code)
"""

FAILED_AFTER_KILL_LOG = """\
localrule latebad:
    output: out/latebad_X.txt
    log: out/logs/latebad_X.log
    jobid: 1
    reason: Missing output files: out/latebad_X.txt
    wildcards: sample=X
    resources: tmpdir=/tmp
Will exit after finishing currently running jobs (scheduler).
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 28:
Command 'set -euo pipefail;  sleep 5; echo broken > out/logs/latebad_X.log; exit 1' returned non-zero exit status 1.
[Thu Dec 31 01:53:02 2026]
Error in rule latebad:
    message: None
    jobid: 1
    output: out/latebad_X.txt
    log: out/logs/latebad_X.log (check log file(s) for error details)
    shell:
        sleep 5; echo broken > out/logs/latebad_X.log; exit 1
        (command exited with non-zero exit code)
Will exit after finishing currently running jobs (scheduler).
Shutting down, this might take some time.
"""

MESSAGE_STOP_LOG = """\
Select jobs to execute...
Execute 1 jobs...
[Thu Dec 31 22:22:47 2026]
Job 0: Partial report of 2 of 3 samples
Reason: Missing output files: out/partial.html
Will exit after finishing currently running jobs (scheduler).
[Thu Dec 31 22:22:59 2026]
Finished jobid: 0 (Rule: partial)
1 of 1 steps (100%) done
Will exit after finishing currently running jobs (scheduler).
Shutting down, this might take some time.
"""

MISSING_AND_RETRY_LOG = """\
Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 13:17:55 2026]
localrule missing:
    output: out/missing.txt
    log: logs/missing.log
    jobid: 3
    reason: Missing output files: out/missing.txt
    resources: tmpdir=/tmp
Waiting at most 1 seconds for missing files:
out/missing.txt (missing locally)
MissingOutputException in rule missing in file "/data/test/Snakefile", line 19:
Job 3  completed successfully, but some output files are missing. Missing files after 1 seconds. This might be due to filesystem latency.
out/missing.txt (missing locally, parent dir contents: )
Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 13:17:56 2026]
localrule make:
    output: out/B.txt
    log: logs/make_B.log
    jobid: 2
    reason: Missing output files: out/B.txt
    wildcards: s=B
    resources: tmpdir=/tmp
Select jobs to execute...
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 13:
Command 'set -euo pipefail;
        echo "making B" > logs/make_B.log
        if [ "B" = "B" ]; then echo "failing on purpose" >> logs/make_B.log; exit 1; fi
        echo ok > out/B.txt' returned non-zero exit status 1.
[Mon Nov 23 13:17:56 2026]
Error in rule make:
    message: None
    jobid: 2
    output: out/B.txt
    log: logs/make_B.log (check log file(s) for error details)
    shell:

        echo "making B" > logs/make_B.log
        if [ "B" = "B" ]; then echo "failing on purpose" >> logs/make_B.log; exit 1; fi
        echo ok > out/B.txt

        (command exited with non-zero exit code)
Execute 1 jobs...
[Mon Nov 23 13:17:56 2026]
localrule make:
    output: out/A.txt
    log: logs/make_A.log
    jobid: 1
    reason: Missing output files: out/A.txt
    wildcards: s=A
    resources: tmpdir=/tmp
[Mon Nov 23 13:17:56 2026]
Finished jobid: 1 (Rule: make)
1 of 5 steps (20%) done
Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 13:17:56 2026]
localrule retry_ok:
    output: out/retry_ok.txt
    log: logs/retry_ok.log
    jobid: 4
    reason: Missing output files: out/retry_ok.txt
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 29:
Command 'set -euo pipefail;
        if [ ! -e first_attempt_done ]; then touch first_attempt_done; echo fail1 > logs/retry_ok.log; exit 1; fi
        echo ok > out/retry_ok.txt' returned non-zero exit status 1.
[Mon Nov 23 13:17:56 2026]
Error in rule retry_ok:
    message: None
    jobid: 4
    output: out/retry_ok.txt
    log: logs/retry_ok.log (check log file(s) for error details)
    shell:

        if [ ! -e first_attempt_done ]; then touch first_attempt_done; echo fail1 > logs/retry_ok.log; exit 1; fi
        echo ok > out/retry_ok.txt

        (command exited with non-zero exit code)
Trying to restart job 4.
Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 13:17:56 2026]
localrule retry_ok:
    output: out/retry_ok.txt
    log: logs/retry_ok.log
    jobid: 4
    reason: Missing output files: out/retry_ok.txt
    resources: tmpdir=/tmp
[Mon Nov 23 13:17:56 2026]
Finished jobid: 4 (Rule: retry_ok)
2 of 5 steps (40%) done
Exiting because a job execution failed. Look above for error messages
"""

# The lines Snakemake writes when the second attempt of job 4 fails too: a new error block.
# Appended to the end of MISSING_AND_RETRY_LOG in place of its successful second attempt.
SECOND_ATTEMPT_FAILS = """\
[Mon Nov 23 13:17:57 2026]
Error in rule retry_ok:
    message: None
    jobid: 4
    output: out/retry_ok.txt
    log: logs/retry_ok.log (check log file(s) for error details)
    shell:
        echo ok > out/retry_ok.txt
        (command exited with non-zero exit code)
Exiting because a job execution failed. Look above for error messages
"""

# A job of a group job (several jobs sent to a cluster as one) that failed. Group jobs run only
# on a cluster, so this excerpt was made with Snakemake 9.27.1's own log formatter for a
# made-up job, not taken from a run. The blocks of the job are indented by four spaces, and
# the summary of the failed group lists the job as "rule completeness:" eight spaces deep,
# without its wildcards: that line must not be taken for the start of the job.
GROUP_FAILURE_LOG = """\
[Mon Nov 23 13:20:00 2026] Group job 5c1f (jobs in lexicogr. order):
    [Mon Nov 23 13:27:54 2026]
    rule completeness:
        input: /data/out/02.assembly/SAMPLE1/contigs_final.fasta
        output: /data/out/02.assembly/SAMPLE1/eval/busco
        log: /data/out/logs/completeness_SAMPLE1.log
        jobid: 7
        reason: Missing output files: /data/out/02.assembly/SAMPLE1/eval/busco
        wildcards: sample=SAMPLE1
        threads: 8
        resources: tmpdir=/tmp
[Mon Nov 23 13:27:54 2026]
    message: SLURM-job '123' failed.
    log: /data/launch/.snakemake/slurm_logs/group_qc/123.log (check log file(s) for error details)
    jobs:
        rule completeness:
            jobid: 7
            output: /data/out/02.assembly/SAMPLE1/eval/busco
            log: /data/out/logs/completeness_SAMPLE1.log (check log file(s) for error details)
    [Mon Nov 23 13:27:54 2026]
    Error in rule completeness:
        message: None
        jobid: 7
        input: /data/out/02.assembly/SAMPLE1/contigs_final.fasta
        output: /data/out/02.assembly/SAMPLE1/eval/busco
        log: /data/out/logs/completeness_SAMPLE1.log (check log file(s) for error details)
        conda-env: /data/conda/abc_
        shell:
            busco -i contigs_final.fasta -m genome
            (command exited with non-zero exit code)
"""

# A Snakemake log of a failed run started with --quiet: no job blocks at all.
QUIET_LOG = """\
Building DAG of jobs...
Exiting because a job execution failed. Look above for error messages
Complete log(s): /data/launch/.snakemake/log/2026-11-23T131755.432371.snakemake.log
"""

# The partial report itself failed. Its job starts with the rule's message ("Job 0: [FunFlux]
# NOTE multiqc_partial: ...") in place of a "rule multiqc_partial:" block, so only the error block
# names the rule.
PARTIAL_REPORT_FAILURE_LOG = """\
Execute 1 jobs...
[Mon Nov 23 18:08:33 2026]
Job 0: [FunFlux] NOTE multiqc_partial: the partial report holds 1 of 2 samples (B0510); left out, because a file the report reads is missing: B0510x.
Reason: Forced execution
RuleException:
CalledProcessError in file "/data/FunFlux/workflow/rules/shared/90_report.smk", line 449:
Command 'set -euo pipefail;
        mkdir -p "/data/out/06.report"
          --outdir "/data/out/06.report" > "/data/out/logs/multiqc_partial.log" 2>&1' returned non-zero exit status 127.
[Mon Nov 23 18:08:33 2026]
Error in rule multiqc_partial:
    message: None
    jobid: 0
    input: /data/out/02.assembly/B0510/eval/quast, /data/out/02.assembly/B0510/eval/busco
    output: /data/out/06.report/multiqc_report_partial.html, /data/out/06.report/multiqc_config_partial.yaml, /data/out/06.report/multiqc_data_partial
    log: /data/out/logs/multiqc_partial.log (check log file(s) for error details)
    shell:

        mkdir -p "/data/out/06.report"
        multiqc --config "/data/out/06.report/multiqc_config_partial.yaml" --force -d

        (command exited with non-zero exit code)
Removing output files of failed job multiqc_partial since they might be corrupted:
/data/out/06.report/multiqc_config_partial.yaml
Shutting down, this might take some time.
Exiting because a job execution failed. Look above for error messages
"""

# A run of rule telomere_db alone failed. Its "Job stats:" table lists that one rule: the run did
# not plan the MultiQC report.
TELOMERE_DB_FAILURE_LOG = """\
Building DAG of jobs...
Job stats:
job            count
-----------  -------
telomere_db        1
total              1

Select jobs to execute...
Execute 1 jobs...

[Mon Nov 23 18:08:57 2026]
localrule telomere_db:
    output: /data/out/00.resources/telomeres/telo_database_v2.tsv, /data/out/00.resources/telomeres/PROVENANCE.txt
    log: /data/out/logs/telomere_db.log
    jobid: 0
    reason: Missing output files: /data/out/00.resources/telomeres/PROVENANCE.txt, /data/out/00.resources/telomeres/telo_database_v2.tsv
    resources: tmpdir=/tmp
[Mon Nov 23 18:08:57 2026]
Error in rule telomere_db:
    message: None
    jobid: 0
    output: /data/out/00.resources/telomeres/telo_database_v2.tsv, /data/out/00.resources/telomeres/PROVENANCE.txt
    log: /data/out/logs/telomere_db.log (check log file(s) for error details)
    shell:
        curl -L --fail -o "/data/out/00.resources/telomeres/telo_database_v2.tsv" "file:///nonexistent/telo_database_v2.tsv"
        (command exited with non-zero exit code)
Shutting down, this might take some time.
Exiting because a job execution failed. Look above for error messages
"""

# A run of rule multiqc_partial whose prediction step, planned again for sample A after a setting
# changed, failed. The table lists multiqc_partial; the only failed job is the prediction.
PARTIAL_RUN_STEP_FAILS_LOG = """\
Building DAG of jobs...
Job stats:
job                count
---------------  -------
pred                   1
summary                1
multiqc_partial        1
total                  3

Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 19:53:57 2026]
localrule pred:
    input: /data/out/02.assembly/A/contigs.fasta
    output: /data/out/04.annotation/A/pred.gff3
    log: /data/out/logs/pred_A.log
    jobid: 4
    reason: Params have changed since last execution
    wildcards: sample=A
    resources: tmpdir=/tmp
[Mon Nov 23 19:53:57 2026]
Error in rule pred:
    message: None
    jobid: 4
    input: /data/out/02.assembly/A/contigs.fasta
    output: /data/out/04.annotation/A/pred.gff3
    log: /data/out/logs/pred_A.log (check log file(s) for error details)
    shell:
        if [ 1 = 1 ]; then echo failing > /data/out/logs/pred_A.log; exit 1; fi; echo v2 > /data/out/04.annotation/A/pred.gff3
        (command exited with non-zero exit code)
Shutting down, this might take some time.
Exiting because a job execution failed. Look above for error messages
"""

# A second batch (S3, S4) run with --keep-going into the output folder of a finished first batch.
# S3 finished (its contig summary among the last jobs), S4's prediction failed, and rule multiqc,
# planned in the table, has no "Finished jobid ... (Rule: multiqc)" line: it never ran, so the
# report on disk is still the one of the first batch.
SECOND_BATCH_FAILURE_LOG = """\
Building DAG of jobs...
Job stats:
job         count
--------  -------
assembly        2
pred            2
quast           2
summary         2
multiqc         1
all             1
total          10

Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 19:54:07 2026]
localrule pred:
    output: /data/out/04.annotation/S4/pred.gff3
    log: /data/out/logs/pred_S4.log
    jobid: 9
    wildcards: sample=S4
[Mon Nov 23 19:54:07 2026]
Finished jobid: 6 (Rule: quast)
5 of 10 steps (50%) done
Select jobs to execute...
Execute 1 jobs...
[Mon Nov 23 19:54:07 2026]
localrule summary:
    output: /data/out/02.assembly/S3/eval/contig_summary_mqc.tsv
    jobid: 4
    wildcards: sample=S3
[Mon Nov 23 19:54:07 2026]
Finished jobid: 4 (Rule: summary)
6 of 10 steps (60%) done
[Mon Nov 23 19:54:07 2026]
Error in rule pred:
    message: None
    jobid: 9
    output: /data/out/04.annotation/S4/pred.gff3
    log: /data/out/logs/pred_S4.log (check log file(s) for error details)
    shell:
        if [ 1 = 1 ]; then echo failing > /data/out/logs/pred_S4.log; exit 1; fi; echo v1 > /data/out/04.annotation/S4/pred.gff3
        (command exited with non-zero exit code)
Exiting because a job execution failed. Look above for error messages
"""

# The line Snakemake writes when rule multiqc has finished. Added to the end of
# SECOND_BATCH_FAILURE_LOG, it makes a run that did make the report.
REPORT_FINISHED_LINE = "Finished jobid: 1 (Rule: multiqc)\n"

# The command that makes the partial report, as 90_report.smk builds it for a run started with
# --configfile /data/config.yaml.
PARTIAL_REPORT_COMMAND = "snakemake multiqc_partial --sdm conda --cores 1 --configfile /data/config.yaml"


def lines_of(text):
    # The text cut into lines that keep their line ends, as read_log_lines() returns them.
    return text.splitlines(keepends=True)


def read_table(table_path):
    # The outcome table as a list of rows, each a list of its tab-separated cells.
    with open(table_path, encoding="utf-8") as table:
        return [line.rstrip("\n").split("\t") for line in table]


def make_report_inputs(tmp_path, complete_samples):
    # Two samples' report files, the way MULTIQC_INPUTS_BY_SAMPLE lists them, shortened to two
    # per sample: the QUAST folder and the contig summary. Every sample gets its QUAST folder;
    # only the samples in complete_samples also get their contig summary, like a sample that
    # failed later, in its annotation. Returns {sample: [its two paths]}.
    inputs_by_sample = {}
    for sample in ("SAMPLE1", "SAMPLE2"):
        eval_folder = tmp_path / "out" / "02.assembly" / sample / "eval"
        quast_folder = eval_folder / "quast"
        contig_summary = eval_folder / "contig_summary_mqc.tsv"
        quast_folder.mkdir(parents=True)
        if sample in complete_samples:
            contig_summary.write_text("table\n", encoding="utf-8")
        inputs_by_sample[sample] = [str(quast_folder), str(contig_summary)]
    return inputs_by_sample


def write_snakemake_log(tmp_path, text):
    # Snakemake's own log of a start, in a list as the handlers get it (`log`).
    own_log = tmp_path / "2026-11-23T180832.704794.snakemake.log"
    own_log.write_text(text, encoding="utf-8")
    return [str(own_log)]


# ── find_failed_jobs: which jobs failed, read from Snakemake's log ──

def test_a_failed_job_is_found_with_its_wildcards_and_log():
    failed = run_outcome.find_failed_jobs(lines_of(REAL_FAILURE_LOG))
    assert failed == [{
        "rule": "funannotate_prediction",
        "wildcards": "sample=B0510",
        "logs": ["/data/funflux_out/logs/funannotate_prediction_B0510.log"],
    }]


def test_a_finished_job_is_not_reported():
    # tiberius_gff3 (job 48) started and finished in the same excerpt.
    failed = run_outcome.find_failed_jobs(lines_of(REAL_FAILURE_LOG))
    assert [job["rule"] for job in failed] == ["funannotate_prediction"]


def test_missing_output_and_failed_command_are_found_in_order():
    # Job 3 (rule missing) failed first, without an error block; job 2 (make, s=B) next.
    # Job 1 finished, and job 4 worked on its second attempt.
    failed = run_outcome.find_failed_jobs(lines_of(MISSING_AND_RETRY_LOG))
    assert failed == [
        {"rule": "missing", "wildcards": "", "logs": ["logs/missing.log"]},
        {"rule": "make", "wildcards": "s=B", "logs": ["logs/make_B.log"]},
    ]


def test_a_job_that_fails_its_second_attempt_too_is_reported_once():
    # The excerpt up to the start of the second attempt of job 4, which then fails as well.
    second_attempt_ends = MISSING_AND_RETRY_LOG.index("[Mon Nov 23 13:17:56 2026]\nFinished jobid: 4")
    log_text = MISSING_AND_RETRY_LOG[:second_attempt_ends] + SECOND_ATTEMPT_FAILS
    failed = run_outcome.find_failed_jobs(lines_of(log_text))
    rules = [job["rule"] for job in failed]
    assert rules == ["missing", "make", "retry_ok"]
    assert failed[2]["logs"] == ["logs/retry_ok.log"]


def test_a_job_that_is_not_started_again_stays_a_failed_job():
    # Without --keep-going, no job starts once another has failed. Snakemake writes its line about
    # the restart of job 4 all the same, and the run ends there.
    restart_line = "Trying to restart job 4.\n"
    restart_line_end = MISSING_AND_RETRY_LOG.index(restart_line) + len(restart_line)
    failed = run_outcome.find_failed_jobs(lines_of(MISSING_AND_RETRY_LOG[:restart_line_end]))
    assert [job["rule"] for job in failed] == ["missing", "make", "retry_ok"]


def test_the_second_attempt_of_a_rule_with_a_message_clears_its_first_failure():
    # Job 0 fails, and its message then says that it starts again.
    first_failure = "Error in rule partial:\n    jobid: 0\n    log: out/logs/partial.log\n"
    assert len(run_outcome.find_failed_jobs(lines_of(first_failure))) == 1
    assert run_outcome.find_failed_jobs(lines_of(first_failure + MESSAGE_STOP_LOG)) == []


def test_a_log_without_job_blocks_gives_no_failed_job():
    assert run_outcome.find_failed_jobs(lines_of(QUIET_LOG)) == []


def test_the_job_of_a_failed_group_job_keeps_its_wildcards():
    failed = run_outcome.find_failed_jobs(lines_of(GROUP_FAILURE_LOG))
    assert failed == [{
        "rule": "completeness",
        "wildcards": "sample=SAMPLE1",
        "logs": ["/data/out/logs/completeness_SAMPLE1.log"],
    }]


# ── the small helpers ──

def test_log_paths_lose_snakemakes_suffix_and_are_split():
    text = "/data/a.log, /data/b.log (check log file(s) for error details)"
    assert run_outcome.split_log_paths(text) == ["/data/a.log", "/data/b.log"]
    assert run_outcome.split_log_paths("/data/a.log") == ["/data/a.log"]


def test_a_job_is_described_with_or_without_wildcards():
    with_sample = {"rule": "completeness", "wildcards": "sample=SAMPLE1", "logs": []}
    once_per_run = {"rule": "telomere_db", "wildcards": "", "logs": []}
    assert run_outcome.describe_job(with_sample) == "completeness (sample=SAMPLE1)"
    assert run_outcome.describe_job(once_per_run) == "telomere_db"


def test_snakemakes_own_log_is_picked_from_what_the_handler_gets():
    own_log = "/data/launch/.snakemake/log/2026-11-23T131755.432371.snakemake.log"
    assert run_outcome.snakemake_own_log([own_log]) == own_log
    assert run_outcome.snakemake_own_log(["/data/plugin_log.txt", own_log]) == own_log
    assert run_outcome.snakemake_own_log(own_log) == own_log
    assert run_outcome.snakemake_own_log([]) == ""
    assert run_outcome.snakemake_own_log(None) == ""


def test_planned_and_finished_rules_are_read_from_the_log():
    # The "Job stats:" table gives the rules the run planned (not its header, its dashes or its
    # total); the "Finished jobid" lines give the rules of the jobs that finished.
    second_batch = lines_of(SECOND_BATCH_FAILURE_LOG)
    assert run_outcome.planned_rules(second_batch) == {"assembly", "pred", "quast", "summary", "multiqc", "all"}
    assert run_outcome.finished_rules(second_batch) == {"quast", "summary"}
    assert run_outcome.planned_rules(lines_of(TELOMERE_DB_FAILURE_LOG)) == {"telomere_db"}
    assert run_outcome.finished_rules(lines_of(REAL_FAILURE_LOG)) == {"tiberius_gff3", "its_classification"}
    # A log without the table and those lines (Snakemake started with --quiet) gives neither.
    assert run_outcome.planned_rules(lines_of(QUIET_LOG)) == set()
    assert run_outcome.finished_rules(lines_of(QUIET_LOG)) == set()


# ── append_outcome_row: the table ──

def test_the_table_gets_its_header_once_and_one_row_per_run(tmp_path):
    table_path = str(tmp_path / "out" / "logs" / "run_outcome.tsv")   # logs/ does not exist yet
    failed = [
        {"rule": "funannotate_prediction", "wildcards": "sample=B0510", "logs": ["/data/a.log"]},
        {"rule": "telomere_db", "wildcards": "", "logs": ["/data/b.log", "/data/c.log"]},
    ]
    run_outcome.append_outcome_row(table_path, "2026-11-23T14:05:09", "failure", failed, "/data/s.snakemake.log")
    run_outcome.append_outcome_row(table_path, "2026-11-23T15:00:00", "success", [], "")
    rows = read_table(table_path)
    assert rows == [
        ["finished", "outcome", "failed_jobs", "job_logs", "snakemake_log"],
        ["2026-11-23T14:05:09", "failure", "funannotate_prediction (sample=B0510);telomere_db",
         "/data/a.log;/data/b.log;/data/c.log", "/data/s.snakemake.log"],
        ["2026-11-23T15:00:00", "success", "-", "-", "-"],
    ]


# ── report_run_end: what the handlers call ──

def test_a_success_adds_a_row_and_prints_run_succeeded(tmp_path, capsys):
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    own_log = str(tmp_path / "2026-11-23T131755.432371.snakemake.log")
    run_outcome.report_run_end("success", [own_log], table_path)
    rows = read_table(table_path)
    assert len(rows) == 2
    finished, outcome, failed_jobs, job_logs, snakemake_log = rows[1]
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", finished)
    assert (outcome, failed_jobs, job_logs, snakemake_log) == ("success", "-", "-", own_log)
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] RUN SUCCEEDED: every requested file is complete")
    assert table_path in printed


def test_a_failure_reads_the_failed_jobs_from_snakemakes_log(tmp_path, capsys):
    own_log = tmp_path / "2026-11-14T224753.306457.snakemake.log"
    own_log.write_text(REAL_FAILURE_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    row = read_table(table_path)[1]
    assert row[1:] == [
        "failure",
        "funannotate_prediction (sample=B0510)",
        "/data/funflux_out/logs/funannotate_prediction_B0510.log",
        str(own_log),
    ]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] ERROR run: 1 job(s) failed, so the run is incomplete: "
                              "funannotate_prediction (sample=B0510).")
    assert "Their logs: /data/funflux_out/logs/funannotate_prediction_B0510.log." in printed
    assert "start the same command again" in printed


def test_a_failure_without_a_failed_job_says_so(tmp_path, capsys):
    own_log = tmp_path / "2026-11-23T131755.432371.snakemake.log"
    own_log.write_text(QUIET_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    assert read_table(table_path)[1][1:4] == ["failure", "-", "-"]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] ERROR run: the run ended before every requested file was made")
    assert str(own_log) in printed


def test_ctrl_c_is_recorded_as_stopped_with_the_job_it_cut_short(tmp_path, capsys):
    # The same log without the error block of rule bad: nothing had failed before Ctrl-C.
    start_of_block = FAILED_THEN_CTRL_C_LOG.index("Error in rule bad:")
    stop_line = FAILED_THEN_CTRL_C_LOG.index("Terminating processes")
    log_text = FAILED_THEN_CTRL_C_LOG[:start_of_block] + FAILED_THEN_CTRL_C_LOG[stop_line:]
    own_log = write_snakemake_log(tmp_path, log_text)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:4] == ["stopped", "long (sample=A)", "out/logs/long_A.log"]
    printed = capsys.readouterr().err
    assert printed == (
        "[FunFlux] RUN STOPPED: Snakemake was told to stop (Ctrl-C or a kill signal); no job had failed "
        "before that. To go on, start the same command again, with --rerun-incomplete if Snakemake asks "
        f"for it; the jobs that finished are not repeated (outcome written to {table_path}). After "
        "Snakemake was told to stop, these jobs ended with an error: long (sample=A). Ctrl-C causes such "
        "errors; after a kill signal, read the logs of these jobs.\n"
    )


def test_a_job_ended_by_ctrl_c_counts_as_stopped_also_above_the_stop_line(tmp_path, capsys):
    own_log = write_snakemake_log(tmp_path, ERROR_BEFORE_STOP_LINE_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:3] == ["stopped", "busy (sample=1);busy (sample=0)"]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] RUN STOPPED: ")
    assert "these jobs ended with an error: busy (sample=1), busy (sample=0)." in printed


def test_the_time_of_a_report_tells_a_stopped_job_from_a_failed_one(tmp_path):
    # The tool of the job above the stop line catches Ctrl-C and ends with exit status 1, as BUSCO
    # does. Its report has the time of the first report below the line: the stop ended both jobs.
    ctrl_c = "died with <Signals.SIGINT: 2>."
    log_text = ERROR_BEFORE_STOP_LINE_LOG.replace(ctrl_c, "returned non-zero exit status 1.", 1)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", write_snakemake_log(tmp_path, log_text), table_path)
    assert read_table(table_path)[1][1] == "stopped"
    # The same report three seconds earlier: the job failed by itself, and Ctrl-C came later.
    log_text = log_text.replace("[Thu Dec 31 02:02:44 2026]", "[Thu Dec 31 02:02:41 2026]", 1)
    run_outcome.report_run_end("failure", write_snakemake_log(tmp_path, log_text), table_path)
    assert read_table(table_path)[2][1] == "failure"


def test_a_job_that_failed_by_itself_is_found_above_a_job_ended_by_ctrl_c(tmp_path, capsys):
    # Rule bad failed, and Ctrl-C then ended the busy jobs, one of them above the stop line.
    log_of_bad = FAILED_THEN_CTRL_C_LOG[:FAILED_THEN_CTRL_C_LOG.index("Terminating processes")]
    log_of_bad = log_of_bad.replace("jobid: 3", "jobid: 7")
    own_log = write_snakemake_log(tmp_path, log_of_bad + ERROR_BEFORE_STOP_LINE_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:3] == ["failure", "bad (sample=X);busy (sample=1);busy (sample=0)"]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] ERROR run: 1 job(s) failed, so the run is incomplete: bad (sample=X).")


def test_a_job_ended_by_ctrl_c_is_a_failed_job_when_the_run_was_not_stopped(tmp_path, capsys):
    # The same log up to the stop line: the signal reached the tool of one job, not the run.
    stop_line = ERROR_BEFORE_STOP_LINE_LOG.index("Terminating processes")
    own_log = write_snakemake_log(tmp_path, ERROR_BEFORE_STOP_LINE_LOG[:stop_line])
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:3] == ["failure", "busy (sample=1)"]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] ERROR run: 1 job(s) failed")
    assert "told to stop" not in printed


def test_without_a_report_below_the_stop_line_only_ctrl_c_as_the_cause_counts():
    finished_line = "Finished jobid: 2 (Rule: long)\n"
    stop_line = "Terminating processes on user request, this might take some time.\n"
    # Ctrl-C ended every running job before Snakemake wrote its line.
    log_lines = [finished_line, "Command 'tool' died with <Signals.SIGINT: 2>.\n", stop_line]
    assert run_outcome.lines_before_stop(log_lines) == [finished_line]
    # A tool that ends a moment later with an error of its own belongs to the stop as well.
    log_lines.insert(2, "Command 'busco' returned non-zero exit status 1.\n")
    assert run_outcome.lines_before_stop(log_lines) == [finished_line]
    # An error of the tool's own, and a tool that was ended alone (SIGTERM: by a memory guard or a
    # user; SIGKILL: by the system when the memory is full). These jobs had failed before the stop.
    for cause in ("returned non-zero exit status 1.", "died with <Signals.SIGTERM: 15>.",
                  "died with <Signals.SIGKILL: 9>."):
        log_lines = [finished_line, f"Command 'tool' {cause}\n", stop_line]
        assert run_outcome.lines_before_stop(log_lines) == log_lines[:2]


def test_a_plain_kill_is_recorded_as_stopped_without_a_job(tmp_path, capsys):
    own_log = write_snakemake_log(tmp_path, PLAIN_KILL_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:4] == ["stopped", "-", "-"]
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] RUN STOPPED: ")
    assert "; no job had failed before that." in printed
    assert "ended with an error" not in printed


def test_with_quiet_a_stop_does_not_claim_that_no_job_had_failed(tmp_path, capsys):
    # Rule bad had failed before Ctrl-C, but the log names neither rule bad nor rule long.
    own_log = write_snakemake_log(tmp_path, QUIET_STOP_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:4] == ["stopped", "-", "-"]
    printed = capsys.readouterr().err
    assert printed.startswith(
        "[FunFlux] RUN STOPPED: Snakemake was told to stop (Ctrl-C or a kill signal). Its log names no "
        "job, as usual with --quiet, so FunFlux cannot tell whether a job had failed before that. To go on, "
    )


def test_the_sentence_about_quiet_comes_only_when_the_log_leaves_out_jobs(tmp_path, capsys):
    # A rule with a message of its own has no start block, but its message stands for the job.
    # In the second log, the stop came before the first job started: there was no job to name.
    stop_before_the_first_job = (
        "Select jobs to execute...\n"
        "Will exit after finishing currently running jobs (scheduler).\n"
        "Shutting down, this might take some time.\n"
    )
    for log_text in (MESSAGE_STOP_LOG, stop_before_the_first_job):
        own_log = write_snakemake_log(tmp_path, log_text)
        run_outcome.report_run_end("failure", own_log, str(tmp_path / "logs" / "run_outcome.tsv"))
        printed = capsys.readouterr().err
        assert printed.startswith("[FunFlux] RUN STOPPED: ")
        assert "; no job had failed before that." in printed
        assert "--quiet" not in printed


def test_a_first_attempt_that_fails_after_a_plain_kill_is_named(tmp_path, capsys):
    # The job had a second attempt left, but a run that was told to stop starts no job again.
    end_of_report = "        (command exited with non-zero exit code)\n"
    log_text = FAILED_AFTER_KILL_LOG.replace(end_of_report, end_of_report + "Trying to restart job 1.\n")
    assert log_text != FAILED_AFTER_KILL_LOG
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", write_snakemake_log(tmp_path, log_text), table_path)
    assert read_table(table_path)[1][1:3] == ["stopped", "latebad (sample=X)"]
    assert "these jobs ended with an error: latebad (sample=X)." in capsys.readouterr().err


def test_a_job_that_fails_after_a_plain_kill_is_named_with_the_advice_to_read_its_log(tmp_path, capsys):
    own_log = write_snakemake_log(tmp_path, FAILED_AFTER_KILL_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    assert read_table(table_path)[1][1:4] == ["stopped", "latebad (sample=X)", "out/logs/latebad_X.log"]
    printed = capsys.readouterr().err
    assert "these jobs ended with an error: latebad (sample=X)." in printed
    assert "after a kill signal, read the logs of these jobs." in printed


def test_a_job_that_failed_before_the_stop_keeps_the_run_a_failure(tmp_path, capsys):
    own_log = write_snakemake_log(tmp_path, FAILED_THEN_CTRL_C_LOG)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", own_log, table_path)
    # The table lists both jobs; the line says which one there is something to do about.
    assert read_table(table_path)[1][1:3] == ["failure", "bad (sample=X);long (sample=A)"]
    printed = capsys.readouterr().err
    assert printed.startswith(
        "[FunFlux] ERROR run: 1 job(s) failed, so the run is incomplete: bad (sample=X). Their logs: "
        "out/logs/bad_X.log. Fix the cause"
    )
    assert "After Snakemake was told to stop, these jobs ended with an error: long (sample=A)." in printed


def test_a_table_that_cannot_be_written_keeps_the_line_and_adds_a_note(tmp_path, capsys):
    # A plain file stands where the logs folder should be, so the folder cannot be made.
    blocker = tmp_path / "logs"
    blocker.write_text("not a folder", encoding="utf-8")
    table_path = str(blocker / "run_outcome.tsv")
    own_log = tmp_path / "2026-11-14T224753.306457.snakemake.log"
    own_log.write_text(REAL_FAILURE_LOG, encoding="utf-8")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)   # must not raise
    printed_lines = capsys.readouterr().err.splitlines()
    assert len(printed_lines) == 2
    # The failed jobs are still named, but the line no longer claims the table was written.
    assert printed_lines[0].startswith("[FunFlux] ERROR run: 1 job(s) failed")
    assert "funannotate_prediction (sample=B0510)" in printed_lines[0]
    assert "outcome written to" not in printed_lines[0]
    assert printed_lines[1].startswith(f"[FunFlux] NOTE: FunFlux could not add this outcome to {table_path}")


def test_an_unexpected_error_gives_a_note_and_no_error(capsys):
    # A value no handler gets (a number instead of a list of paths) makes the work fail
    # somewhere inside; report_run_end() must still return quietly, with a NOTE.
    run_outcome.report_run_end("success", 12345, "/nonexistent/logs/run_outcome.tsv")
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] NOTE: the run succeeded, but FunFlux could not report its outcome")


class ClosedTerminal:
    # Stands in for standard error after the terminal window was closed: writing to it fails.
    def write(self, text):
        raise OSError(5, "Input/output error")

    def flush(self):
        pass


def test_a_closed_terminal_keeps_the_row_and_raises_no_error(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "stderr", ClosedTerminal())
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    own_log = write_snakemake_log(tmp_path, REAL_FAILURE_LOG)
    run_outcome.report_run_end("failure", own_log, table_path)   # must not raise
    assert read_table(table_path)[1][1:3] == ["failure", "funannotate_prediction (sample=B0510)"]
    # The NOTE about the partial report, which one sample out of two would get, must not raise either.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    run_outcome.suggest_partial_report(
        own_log, str(tmp_path / "multiqc_report.html"), inputs_by_sample,
        str(tmp_path / "multiqc_report_partial.html"), PARTIAL_REPORT_COMMAND
    )


# ── suggest_partial_report: the NOTE about the partial MultiQC report ──

def test_samples_with_every_file_keeps_the_order_and_counts_a_folder(tmp_path):
    # SAMPLE1 has its QUAST folder and its contig summary; SAMPLE2 only the folder.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    assert run_outcome.samples_with_every_file(inputs_by_sample) == ["SAMPLE1"]
    inputs_by_sample = make_report_inputs(tmp_path / "both", ["SAMPLE1", "SAMPLE2"])
    assert run_outcome.samples_with_every_file(inputs_by_sample) == ["SAMPLE1", "SAMPLE2"]


def test_the_partial_report_is_suggested_when_some_samples_have_every_file(tmp_path, capsys):
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    report_path = str(tmp_path / "out" / "06.report" / "multiqc_report.html")   # not there
    partial_path = str(tmp_path / "out" / "06.report" / "multiqc_report_partial.html")
    log_paths = write_snakemake_log(tmp_path, REAL_FAILURE_LOG)   # funannotate predict failed
    run_outcome.suggest_partial_report(log_paths, report_path, inputs_by_sample, partial_path,
                                       PARTIAL_REPORT_COMMAND)
    printed_lines = capsys.readouterr().err.splitlines()
    assert len(printed_lines) == 1
    note = printed_lines[0]
    assert note.startswith(f"[FunFlux] NOTE: there is no MultiQC report ({report_path}), "
                           "because it waits for every sample.")
    assert "1 of 2 samples have every file it reads" in note
    assert PARTIAL_REPORT_COMMAND in note
    assert f"It writes {partial_path};" in note


def test_no_partial_report_note_when_the_report_on_disk_was_not_planned_again(tmp_path, capsys):
    # A report on disk that the run did not plan to make again counts as up to date: here the run
    # planned telomere_db alone. The excerpt of REAL_FAILURE_LOG holds no "Job stats:" table (as
    # after --quiet progress), so there the file on disk alone decides, the same way.
    report_path = tmp_path / "out" / "06.report" / "multiqc_report.html"
    report_path.parent.mkdir(parents=True)
    report_path.write_text("<html></html>\n", encoding="utf-8")
    for name, log_text in (("telomere", TELOMERE_DB_FAILURE_LOG), ("real", REAL_FAILURE_LOG)):
        folder = tmp_path / name
        folder.mkdir()
        inputs_by_sample = make_report_inputs(folder, ["SAMPLE1"])
        log_paths = write_snakemake_log(folder, log_text)
        run_outcome.suggest_partial_report(log_paths, str(report_path), inputs_by_sample,
                                           str(folder / "partial.html"), PARTIAL_REPORT_COMMAND)
    assert capsys.readouterr().err == ""


def test_the_partial_report_is_suggested_when_the_run_left_an_older_report_unmade(tmp_path, capsys):
    # A second batch shares the output folder: the report on disk is the first batch's, and the run
    # planned rule multiqc but did not finish it. The NOTE says that the report is from an earlier
    # run, instead of saying that there is none.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    report_path = tmp_path / "out" / "06.report" / "multiqc_report.html"
    report_path.parent.mkdir(parents=True)
    report_path.write_text("<html></html>\n", encoding="utf-8")
    log_paths = write_snakemake_log(tmp_path, SECOND_BATCH_FAILURE_LOG)
    run_outcome.suggest_partial_report(log_paths, str(report_path), inputs_by_sample,
                                       str(tmp_path / "partial.html"), PARTIAL_REPORT_COMMAND)
    printed_lines = capsys.readouterr().err.splitlines()
    assert len(printed_lines) == 1
    note = printed_lines[0]
    assert note.startswith(f"[FunFlux] NOTE: the MultiQC report ({report_path}) is from an earlier "
                           "run: this run did not make it again, because it waits for every sample.")
    assert "1 of 2 samples have every file it reads" in note
    assert PARTIAL_REPORT_COMMAND in note


def test_no_partial_report_note_when_the_run_made_the_report(tmp_path, capsys):
    # The same run, had rule multiqc finished: the report on disk is this run's own.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    report_path = tmp_path / "out" / "06.report" / "multiqc_report.html"
    report_path.parent.mkdir(parents=True)
    report_path.write_text("<html></html>\n", encoding="utf-8")
    log_paths = write_snakemake_log(tmp_path, SECOND_BATCH_FAILURE_LOG + REPORT_FINISHED_LINE)
    run_outcome.suggest_partial_report(log_paths, str(report_path), inputs_by_sample,
                                       str(tmp_path / "partial.html"), PARTIAL_REPORT_COMMAND)
    assert capsys.readouterr().err == ""


def test_no_partial_report_note_when_no_sample_or_every_sample_is_ready(tmp_path, capsys):
    # No sample with every file: nothing to report. Every sample: none would be left out, and
    # the same command makes the full report.
    log_paths = write_snakemake_log(tmp_path, REAL_FAILURE_LOG)
    report_path = str(tmp_path / "multiqc_report.html")
    for complete_samples in ([], ["SAMPLE1", "SAMPLE2"]):
        folder = tmp_path / f"complete_{len(complete_samples)}"
        inputs_by_sample = make_report_inputs(folder, complete_samples)
        run_outcome.suggest_partial_report(log_paths, report_path, inputs_by_sample,
                                           str(folder / "partial.html"), PARTIAL_REPORT_COMMAND)
    assert capsys.readouterr().err == ""


def test_no_partial_report_note_after_a_partial_report_run_whose_earlier_step_failed(tmp_path, capsys):
    # The run asked for the partial report (multiqc_partial is in its table), and a step before it
    # failed. The report is missing and SAMPLE1 has every file, yet suggesting the command that
    # was just run would not help.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    log_paths = write_snakemake_log(tmp_path, PARTIAL_RUN_STEP_FAILS_LOG)
    failed_jobs = run_outcome.find_failed_jobs(lines_of(PARTIAL_RUN_STEP_FAILS_LOG))
    assert [job["rule"] for job in failed_jobs] == ["pred"]
    run_outcome.suggest_partial_report(log_paths, str(tmp_path / "multiqc_report.html"),
                                       inputs_by_sample, str(tmp_path / "partial.html"),
                                       PARTIAL_REPORT_COMMAND)
    assert capsys.readouterr().err == ""


def test_no_partial_report_note_after_the_partial_report_itself_failed(tmp_path, capsys):
    # This excerpt holds no "Job stats:" table (as after --quiet progress), so the failed job
    # alone shows that the run asked for the partial report.
    inputs_by_sample = make_report_inputs(tmp_path, ["SAMPLE1"])
    log_paths = write_snakemake_log(tmp_path, PARTIAL_REPORT_FAILURE_LOG)
    # The excerpt is read as one failed job of rule multiqc_partial, with its log.
    assert run_outcome.find_failed_jobs(lines_of(PARTIAL_REPORT_FAILURE_LOG)) == [{
        "rule": "multiqc_partial",
        "wildcards": "",
        "logs": ["/data/out/logs/multiqc_partial.log"],
    }]
    run_outcome.suggest_partial_report(log_paths, str(tmp_path / "multiqc_report.html"),
                                       inputs_by_sample, str(tmp_path / "partial.html"),
                                       PARTIAL_REPORT_COMMAND)
    assert capsys.readouterr().err == ""


def test_the_partial_report_note_never_raises(tmp_path, capsys):
    # A value no handler gets (a number instead of the files of each sample) makes the work fail
    # inside; suggest_partial_report() must still return quietly, with one NOTE.
    run_outcome.suggest_partial_report([], str(tmp_path / "multiqc_report.html"), 12345,
                                       str(tmp_path / "partial.html"), PARTIAL_REPORT_COMMAND)
    printed = capsys.readouterr().err
    assert printed.startswith("[FunFlux] NOTE: FunFlux could not check whether a MultiQC report of "
                              "the samples that finished can be made")

---
name: monitor
description: "Reports where a FunFlux run stands: stages done, steps, the last finished stage, a deliberate stop with its reason and the way on, or a failure with its rule log and likely cause, through tools/status.py. Use it whenever the user asks how a run is going, why it stopped, or how to resume."
allowed-tools: Bash(python tools/status.py *)
---

# monitor

## When to use

- The user asks how a run is going, whether it is finished, why it stopped or how to resume.
- After the `run` skill has started a run.

## Steps

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` or `--launch-dir <folder>` instead of `--record`.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`. Report it with the steps done and the stages finished, naming the last finished stage and its numbers. Stages that do not apply to this run's config (monitor.yaml `when`) are not listed.
4. If there is a `problem`, read its `kind`:
   - `deliberate_stop`: the workflow stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: Snakemake was told to stop (Ctrl-C, or a kill signal). The jobs it cut short show as failed, but nothing is known to be wrong with them. After a plain `kill`, though, the running jobs finish first, and one that fails then failed by itself: read its log. Ask the user whether the stop was intended before suggesting anything.
   - `known_failure`: a known signature. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule` and the log file. Read the end of that log, and say only what it shows.

   Tables written before a workflow adopted `stopped` record a stopped run as `failure`; Snakemake's stop lines decide.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console file if the user kept one.
6. Offer a resume only when the cause is clear and fixed. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change goes through `configure`, after the user agrees.
7. If the state is `finished`, say so, and offer the `summarize` skill.

For FunFlux:

- **The finish signal** is the line `[FunFlux] RUN SUCCEEDED: ...` at the end of the console and a last row `success` in `logs/run_outcome.tsv` of the output folder. A start that ran no job (a dry run, a wrong setting, nothing to do) adds no row, so the last row can belong to an earlier run.
- **`stopped` in that table** means Ctrl-C or a kill signal, with no job failed before it. A table written by FunFlux 2.2.0 says `failure` for such a run; `status.py` tells the two apart. In a table of 2.3.0 or later, `failure` means that a job had failed before any stop. When `status.py` says `interrupted` all the same, name that job, the first in `failed_jobs`, and read its log in `job_logs`.
- **The long steps**, in order: assembly, BLAST against `core_nt`, Tiberius, gene prediction, InterProScan, functional annotation. A console that is quiet for an hour or two during InterProScan is normal.
- **With several samples**, a stage reads `done` as soon as the first sample reached it. The number of files in its `evidence` and the steps done show how far the others are.
- **Lines that look like errors and are not**: `[FunFlux] NOTE`, `[FunFlux] WARNING` and the one-line summaries without either word, such as `[FunFlux] telomere_units ...`. Report a WARNING as something to check after the run.
- **A `failure` with an unknown cause**: look for a `[FunFlux] ERROR` line near the end of the rule's log. It says what FunFlux found. On the console, Snakemake prints the whole shell script of a failed job, with every message it could have given: indented `echo "[FunFlux] ERROR ..."` lines there are code, not messages.
- **A genome without an antiSMASH gene cluster** finishes, with a NOTE from `funannotate_annotation`.
- **Before a resume**, the log of the failed job matters: Snakemake deletes it when it starts that job again. `launch.py --resume` copies it into the run record first.
- **If one sample keeps failing**, the others can still get a report: `snakemake multiqc_partial` with the same options (`docs/analysis/report.md`, "When a sample fails"). It is a run, so it needs the user's yes.

## Confirm with the user

- Any resume it proposes, and any config change.

## Never

- Never start, stop, resume or kill a run from this skill.
- Never guess a cause the status output and the logs do not show. Say "the cause is not known yet".
- Never edit or delete a log, a record or an output.
- Never call a run finished because the console went quiet. Use `state`.

## References

- `tools/status.py`: the options are in its header. `tools/monitor.yaml`: the stages, stops and known failures.
- `.claude/skills/monitor/references/stops.md`: the deliberate stops and the known failures in detail.


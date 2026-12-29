---
name: run
description: "Launches a FunFlux run the safe way: checks first, shows the exact command, cores and expected duration, and after the user agrees starts it in a detached screen session with the console captured and a run record written, through tools/launch.py. Use it whenever the user asks to start, restart or resume a run."
---

# run

## When to use

- The user asks to start, restart or resume a run.

## Steps

1. Run the `check-setup` skill first, with the run config. Do not go on while a FAIL stands. For a WARN, tell the user and let them decide. Before a first launch on this machine, a `conda_prefix` WARN means the run would build every conda environment anew: go to the machine-folder step of `check-setup` first.
2. Pick a short run name with the user (letters, digits and dashes). Choose the number of cores with the user. If you do not know the machine's free cores, ask.
3. Show the plan without starting anything:
   `python tools/launch.py --config <config file> --name <name> --cores <N> --dry-run`
   Add `-- <extra Snakemake arguments>` at the end only when the user asked for them.
4. Read the exit code of the dry run. Exit 2 means refused: tell the user the reason from the output, and do not work around it. Exit 1 means the checks gave warnings and the warnings are not accepted yet: the plan is shown all the same. Tell the user the warnings and let them decide.
5. Show the user the exact command from the output, the cores, the memory the run needs and the expected duration. Say where the run record will be.
6. Wait for the user's yes. A yes to the dry run is not a yes to the launch.
7. Start the run: the same command without `--dry-run`. If the dry run exited 1 because of warnings and the user accepted them, add `--accept-warnings`.
8. A resume of a stopped or failed run uses the same command with `--resume`. It continues the newest run record and copies the failed rule logs first. Show the plan with `--dry-run --resume` and ask first.
9. A restart is either `--resume` (continue the newest run record) or a new launch under a new name. Ask the user which one, show the plan with `--dry-run`, and start it only after the user agrees. Never restart with `--forceall`, `--delete-all-output` or by deleting outputs.
10. Give the user what the command printed: the run record folder, the screen session and how to attach to it (`screen -r <session>`). Detach with Ctrl-A then D. Never close it with Ctrl-C.
11. Check how it began: `python tools/status.py --record <record>`. Later checks belong to the `monitor` skill.

For FunFlux:

- **Cores**: `resources.threads` in the config is the most one step uses (24 in the template), and `--cores` should be the same number. With 22 cores or more, eggNOG-mapper runs beside InterProScan.
- **Memory**: 32 GB for one sample at a time, 64 GB to be comfortable. `resources.ram_gb` limits only SPAdes and Qualimap.
- **Expected duration** for one genome of 33 to 43 Mb: 6.6 to 11 hours from reads on 16 to 32 cores, and several hours in `contigs` mode. InterProScan alone usually takes a few hours. The first run on a machine also builds 15 to 30 conda environments. These are measured on two public genomes on a shared server (`docs/reference/running.md`, "Run time"): say so.
- **Several samples**: suggest `-- --keep-going`, so that one failed sample does not hold up the others. Without it, Snakemake starts no new job after a failure.
- **Never add `--jobs`** on a single computer: with it, Snakemake stops counting the steps' threads against `--cores`.
- **A new funannotate database**: start one run only, and the next after `normalize_funannotate_db` has finished in the first.
- **The first minutes**: FunFlux prints its banner, the settings it read and its NOTE lines, then builds missing conda environments and downloads what the output folder lacks. A wrong setting or TMPDIR stops it here within seconds. After that, look again in about ten minutes.
- **On a cluster**, `launch.py` does not submit jobs to a scheduler. Point the user to `docs/reference/running.md`, "On a cluster".

## Confirm with the user

- The launch: the exact command, the cores, the memory and the expected duration.
- A resume, after the user has seen the reason the run stopped.
- `--summarize-at-end`, only when the user asks for it.

## Never

- Never start a run without the user's yes to the exact command.
- Never run Snakemake directly. Always use `tools/launch.py`.
- Never start a second run on the same output folder.
- Never delete the run record, the `.snakemake` folder or any output to make a launch pass. Never run a clean-up script.
- Never change the workflow's code to get past a refusal.

## References

- `tools/launch.py`: the options are in its header.
- `.claude/skills/monitor/SKILL.md`: what to do after the start.

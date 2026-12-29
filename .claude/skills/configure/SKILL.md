---
name: configure
description: "Writes a FunFlux run config through a short interview: infers what the input files reveal, asks only what it cannot infer, writes a new config from the template with its comments kept, and checks it with a dry run. Use it when the user wants to set up a new run or change settings."
allowed-tools: Bash(snakemake -n *), Bash(python tools/status.py *)
---

# configure

## When to use

- The user wants to set up a new run.
- The user wants to change settings of an existing config.

## Steps

1. Find the template config in this repository. A new config is always made from it. Never write one from scratch.
2. List the input folder (file names only). Infer what the names reveal: the mode, the samples, the read file extension and the pairing. Do not open read files.
3. Ask the user only what you cannot infer. Ask few questions at a time, and state your inference so the user can correct it.
4. Leave the settings alone that the references list as not to be touched.
5. Show the user the planned values for the config: each changed key and its value.
6. After the user agrees, write a new config file: a copy of the template with every comment kept, and only the agreed keys changed. Never overwrite an existing config. Pick a new file name.
7. Check that no run is going in the launch folder: `python tools/status.py --launch-dir <launch folder> --json`. If a run is `running` there, stop and tell the user. Make no dry run.
8. Run the dry run: `snakemake -n --directory <launch folder> -s <Snakefile> --configfile <new config> --sdm <sdm> --conda-prefix <conda prefix>`, with `<sdm>` from `launch.sdm` in `tools/monitor.yaml` (null: leave `--sdm` out) and `<conda prefix>` from `conda_prefix` in `machine.json` (none recorded: leave that option out). Without these two options Snakemake can list finished steps of an existing output folder as changed. Write `<launch folder>`, `<Snakefile>` and `<new config>` as absolute paths, so the command means the same from any folder. It needs no `cd`. Read the result. A dry run catches many errors before any real work starts.
9. Report the dry run: what would run, and every NOTE or error. Fix the config and run it again if the user agrees.
10. Next, suggest the `check-setup` skill, then `run`.

For FunFlux:

- The template is `config/config.yaml`, the Snakefile `workflow/Snakefile`, and the launch folder is this repository. Run configs go into `configs/`, for example `configs/<run name>.yaml`, and the run's annotation table beside it, `configs/<run name>_annotation.tsv`. Both are git-ignored.
- The mode follows from the file names: `_R1`/`_R2` pairs mean `illumina`, `_ont` or `_pacbio` files mean `longread`, both kinds for the same samples mean `hybrid`, and FASTA files mean `contigs`. `_pacbio` must be HiFi reads. Ask when the names do not fit, and never rename a file yourself.
- Ask in this order: the mode you inferred, the output folder, the species and a protein FASTA of related fungi for each sample, the database folders, then the optional steps (contamination screen in `contigs` mode, GeneMark-ES, SignalP 6, resistance screen), the BUSCO lineage and the cores. The full interview is in the references.
- The annotation table has one row per sample and three or four columns separated by tabs: sample, species, protein FASTA, AUGUSTUS model. Leave the fourth column empty unless the user names a model: AUGUSTUS is then trained on the genome itself.
- Write database, archive and input folders as absolute paths. FunFlux does not expand `~` or `$HOME`.
- In the dry run, FunFlux stops at the first wrong setting with a `[FunFlux] ERROR <config key>: ...` line that says what the key accepts. Correct that one and repeat. A dry run changes nothing.

## Confirm with the user

- Writing the config file: show the keys and values first, then the file name.
- Any later change to the config: the same.

## Never

- Never overwrite an existing config. Never edit the template.
- Never write a secret into the config.
- Never open read files or print sequence or quality lines.
- Never start a real run from this skill.

## References

- The template config in this repository: its comments explain every key.
- `.claude/skills/configure/references/questions.md`: the interview questions and the settings to leave alone.


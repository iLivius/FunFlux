# Deliberate stops and known failures

`tools/monitor.yaml` holds the patterns that `tools/status.py` looks for. This page groups them and says what to tell the user. `docs/troubleshooting.md` has the full message, cause and fix for each.

## How FunFlux speaks

| Line | Meaning |
|---|---|
| `[FunFlux] ERROR <key or rule>: ...` | FunFlux stopped, and the line says why and what to change |
| `[FunFlux] ERROR run: ...` | the last lines of a failed run: a list of the failed jobs and their logs, not a cause |
| `[FunFlux] WARNING ...` | the run goes on, and one result is missing or needs a look. Most are only in the step's log |
| `[FunFlux] NOTE ...` | information. Before the first job it can announce a later failure, such as a missing InterProScan |
| `[FunFlux] <rule> <sample>: ...` | the one-line summary of a step that worked |
| `[FunFlux] RUN SUCCEEDED: ...` | the run finished |
| `[FunFlux] RUN STOPPED: ...` | Ctrl-C or a kill signal ended the run, and no job had failed before it |

One stop lacks the word ERROR: `[FunFlux] funannotate_db: ... does not match its checksum file ...`.

## Stops before any job

A wrong setting, a missing folder, an input name that does not fit, a table with a wrong row, or a `TMPDIR` that is too long, missing or not writable. The line names the config key. Only the first problem is shown, so correct it and make the dry run again. No row is added to `logs/run_outcome.tsv`.

## Stops while the run works

| Rule | What FunFlux found | What helps |
|---|---|---|
| `genemark_check` | the GeneMark-ES key is missing, damaged or expired | the user gets a new key and copies it to `~/.gm_key`, or sets `parameters.genemark.mode: off`; then resume. On a cluster, `not found` can also mean that the compute node does not see the home folder |
| `genemark_check` | a message of the operating system about a key | the login to a network drive ended: the user logs in again; then resume. It is not GeneMark's licence |
| `genemark_check` | GeneMark-ES could not start | its Perl line or an incomplete installation (`check-setup`, `references/checks.md`) |
| `install_signalp6` | the archive has the wrong model, checksum or content | the archive must fit `parameters.signalp6.mode`. The user gets the right one from DTU |
| `signalp6_annotation` | the copy in the output folder is incomplete | the user deletes `00.resources/signalp6/installation.json`; then resume |
| `funannotate_db`, `tiberius_model`, `telomere_db`, `univec_illumina`, `chroquetas_db`, `mitochondrion_reference_data` | a download did not match its checksum | resume for a fresh download. For `funannotate_db` the user first deletes the archive and its `.sha256` file. A second mismatch means that the file on the server changed |
| `busco_data` | the lineage was not found, or the server did not answer | correct the name, or resume later |
| `normalize_funannotate_db` | the gene set in `parameters.prediction.busco_db` is not in the database | set it back to `dikarya` |
| `augustus_model_check` | column 4 names a model that does not exist | empty the column, or use a name the message offers |
| `check_medaka_model` | the ONT reads do not name their basecalling model, or the named model is unknown | ask the user for flow cell, chemistry and accuracy (`docs/methods/medaka-model.md`) |
| `filter_contigs`, `long_read_assembly` | no contig is left, or none was built | look at the read depth, or at the input FASTA |
| `select_contigs` | the decontamination settings removed every contig | correct `parameters.decontamination` |
| `separate_mitochondria` | every contig is mitochondrial | is the input a whole genome? |
| `funannotate_annotation` | the antiSMASH result file is missing or empty | the user deletes that sample's `antismash/` folder; then resume |

"The user deletes" means just that: show the path, say why, and leave the deletion to them.

## Failures of a tool or the computer

`status.py` recognises these in the rule's log: a full disk, too little memory, an expired GeneMark key, a socket path that is too long, fewer than 200 genes to train AUGUSTUS on, an incomplete InterProScan result, a BUSCO or Zenodo server that does not answer, no internet, a database folder that cannot be written to, a RepeatModeler library that is empty, missing taxonomy files and a conda environment that could not be built.

For anything else, read the end of the log named in the report and look the rule up in `docs/troubleshooting.md`, "Failures while the workflow runs". Say "the cause is not known yet" if neither explains it.

## No failure at all

- **No antiSMASH gene cluster**: the annotation finishes without cluster entries, with a NOTE. Small or reduced genomes can have none.
- **No telomere repeat found, no ITS found, no mitochondrial contig**: the run goes on. The result says so.
- **`remaining in the license period`**: the GeneMark key still works. Tell the user to renew it soon, without naming a date of your own.
- **A run the user stopped** is written as `stopped` in `run_outcome.tsv`, with the jobs that ended with an error after the stop. After Ctrl-C, nothing is known to be wrong with them. After a plain `kill`, the running jobs finish first, so a job listed there failed by itself: read its log.

## Resuming

`launch.py --resume` starts the same command again, and Snakemake continues with what is missing. It repeats the job that failed or was cut short. After a kill or a power cut, Snakemake may report a lock: check that no other run uses this repository before the user unlocks it (`docs/reference/running.md`, "Resuming after an interruption").

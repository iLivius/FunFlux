---
name: check-setup
description: "Checks whether this machine is ready to run FunFlux: databases present and complete, disk space, memory, TMPDIR, licence keys and the run config, by running tools/preflight.py and explaining each failure and warning with its fix. Use it before any launch, when the user asks whether databases are missing, or when a run failed for a reason that looks like setup."
allowed-tools: Bash(python tools/preflight.py *)
---

# check-setup

## When to use

- Before every launch. The `run` skill calls this first.
- When the user asks whether the machine is ready or whether databases are missing.
- When a run failed for a reason that looks like setup: a missing path, a full disk, memory, a too long TMPDIR.

## Steps

1. Find the run config. If the user has not named one, ask which file. If there is none yet, use the `configure` skill first.
2. Run `python tools/preflight.py --config <config file>`. Add `--json` if you need to parse the result.
3. Read the report. Each check is PASS, WARN or FAIL, and WARN and FAIL come with a fix line. The exit code is 0 (all pass), 1 (warnings) or 2 (failures).
4. For every FAIL and WARN, tell the user in plain words what it means, why it matters for this workflow and the fix. Do not list the PASS lines.
5. If the report shows the `protected roots` WARN or an `input folder` WARN, the guard does not keep those folders read-only yet:
   1. Show the user the database folders and the input folders, from the run config and the report. Never guess a path.
   2. After the user's yes, add them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.add_protected_roots(['<folder>', '<folder>'], repo='.'))"`
   3. Never hand-edit or replace `machine.json`.
6. If the report says a protected root is or contains the repository, show the user that entry and, after their yes, remove it in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.remove_protected_roots(['<folder>']))"`
7. Machine folders. Show the user, read-only, `conda_prefix`, `tmpdir` and `downloads_dir` from `machine.json`, and the conda prefixes earlier runs used (the `conda_prefix` column of `$BIOFLUX_CONFIG_DIR/runs.tsv`). Ask which folders to use; the `conda_prefix` WARN means none is recorded. After the user's yes, record them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.set_machine_facts({'conda_prefix': '<folder>'}))"`. Add `'tmpdir'` or `'downloads_dir'` to the dictionary for those folders. Never guess a folder.
8. If a database is missing or incomplete, offer the `get-databases` skill.
9. After the user fixes something, run the preflight again and report the new result.
10. Then make the dry run of the `configure` skill, if this config has not had one: FunFlux checks every setting, input name and annotation table row itself in the first seconds. The preflight does not repeat those checks. Read each `[FunFlux] NOTE` line.

What the FunFlux checks mean in practice:

- **BLAST database**: `core_nt` with every volume, plus `taxdb.btd`, `taxdb.bti`, `nodes.dmp` and `names.dmp` in the same folder. Checked only when the contamination screen runs: always with reads, in `contigs` mode with `parameters.contigs.screen: true`.
- **funannotate database**: a WARN that it is missing is no error. FunFlux downloads it (2.1 GB) at the start of the run. A WARN about stored paths means: start one run only.
- **antiSMASH databases**: a WARN means 9.4 GB are downloaded into every new output folder. A local copy avoids it.
- **memory**: at least 32 GB for one sample, 64 GB to be comfortable. hifiasm needs 17 GB, Tiberius about 16 GB, SPAdes about 15 GB.
- **output folder**: room for the samples still to do, 15 GB (`contigs`) to 42 GB (`hybrid`) each. A FAIL that says "was cleaned" is final: use a new output folder.
- **files on the output disk**: gene prediction writes about 650,000 small temporary files per sample.
- **TMPDIR**: at most 75 characters, existing and writable. FunFlux keeps its large temporary files in the output folder, so TMPDIR needs little room.
- **GeneMark-ES licence key**: tested with GeneMark's own key check, `gmhmme3 -v`. PASS means accepted now. Never say when the key ends: nobody can tell until GeneMark-ES itself announces it.
- **SignalP 6 archive**: checked only when `parameters.signalp6.mode` is not `off`. The user gets it from DTU with their own licence.

## Confirm with the user

- Nothing for the checks themselves: they only read.
- Adding or removing folders in `protected_roots`, and recording `conda_prefix`, `tmpdir` or `downloads_dir`: show the folders and ask first.

## Never

- Never fix a failure yourself by deleting, moving or editing a database, an input or an output.
- Never print the value of a licence key or token. Report whether it is present.
- Never say the machine is ready while a FAIL stands. A WARN needs the user's decision.
- Never write `machine.json` by hand or replace it. It is changed only through `add_protected_roots`, `remove_protected_roots` and `set_machine_facts`, which keep every other key.

## References

- `tools/preflight.py` and `tools/preflight_lib.py`: the checks.
- `machine.json`, in the user's BioFlux config folder (`$BIOFLUX_CONFIG_DIR`, default `~/.config/bioflux`), has these keys:
  - `protected_roots`: the database and input folders the guard keeps read-only;
  - `downloads_dir`: the shared downloads folder;
  - `tmpdir`: the TMPDIR for runs;
  - `conda_prefix`: the shared conda environments.
- `.claude/skills/check-setup/references/checks.md`: the checks and their fixes in detail.


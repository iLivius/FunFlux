# The checks and their fixes

`tools/preflight.py` makes these checks. It reads the config, looks at files and folders, and runs one small program (GeneMark's key check). It changes nothing.

## General checks

| Check | What it looks at | Fix |
|---|---|---|
| Snakemake, conda | Snakemake 9.14.6 or newer; a conda that Snakemake can call | Activate the environment described in `docs/getting-started/installation.md` before starting Claude Code |
| memory | the machine's memory: FAIL below 30 GB, WARN below 62 GB (32 GB and 64 GB machines report a little less) | Use a larger machine, or start with fewer cores so that fewer steps run at once. `parameters.tiberius.mode: off` saves about 16 GB |
| input folder | the folder for the mode in the config, and the sample names in it | Correct `input.*`. FunFlux itself reports every naming problem in the dry run |
| samples, sample names | file names that fit the mode; WARN when a name cannot be a GenBank locus tag (3 to 12 letters or digits, starting with a letter) | The run works with such a name. If the genome will be submitted to GenBank, the user renames the input files before the run |
| protected roots | whether the guard keeps the database and input folders read-only | Add them, step 5 of the skill |
| conda_prefix | whether a shared folder for conda environments is recorded | Record it, step 7 of the skill. Without one, the environments (about 28 GB) are built inside this repository |

## TMPDIR

FunFlux refuses to start when the full path has more than 75 characters, does not exist or cannot be written to. Gene prediction makes a socket file (a file through which programs talk to each other) in it, and Linux limits the path of a socket file to 107 characters. A relative `TMPDIR` counts from this repository. An unset `TMPDIR` means `/tmp`, which is fine.

Fix: a folder with a short path, passed as `launch.py --tmpdir <folder>`. Source: `docs/troubleshooting.md`, "The folder for temporary files (TMPDIR)".

## Databases

| Check | FAIL or WARN | Fix |
|---|---|---|
| BLAST database | FAIL when a volume named in `<nt_version>.nal`, a taxonomy file or the folder is missing | `get-databases`. A download that was cut off continues with the same `update_blastdb.pl` command |
| eggNOG | FAIL when `eggnog.db`, `eggnog.taxa.db` or `eggnog_proteins.dmnd` is missing | `get-databases`. Use the data for eggNOG-mapper 2.1.13, not those for version 3 |
| InterProScan | FAIL when `files.iprscan` cannot be started, or its folder lacks `interproscan-5.jar` or `data` | `get-databases`. FunFlux itself only prints a NOTE and then fails after gene prediction |
| funannotate database | WARN when the folder holds none yet: FunFlux downloads it. WARN when the stored paths point to another folder: the first run repairs them. FAIL when they need repair and the folder cannot be written to | Start one run and wait until `normalize_funannotate_db` has finished before starting another |
| antiSMASH | WARN when no local copy is named: 9.4 GB for every new output folder. FAIL when the folder named has no `clusterblast` | `directories.antismash_db` names the folder that holds `clusterblast/`, `pfam/` and the rest |
| UNITE | FAIL when the folder named lacks an uncompressed `unite_its_sintax.fasta` | Unpack the file, or leave `directories.unite_db` empty for the 36 MB download |

## Licensed tools

- **SignalP 6**: FAIL when `parameters.signalp6.mode` is not `off` and `files.signalp6_archive` is missing. Only the user can download it from DTU. Do not offer to do it.
- **GeneMark-ES**: the preflight runs `gmhmme3 -v`, about a second. The program checks its key before it reads any input.
  - Accepted: `error, sequence file's name is not provided`. This looks like an error and is the expected answer.
  - Refused: `License key ...` or `license period has ended`. FAIL. The user gets a new key from the GeneMark site and copies it to `~/.gm_key`, or sets `parameters.genemark.mode: off`.
  - `... remaining in the license period`: the key still works, WARN. The user should renew it soon.
  - The key lasts one year from its download. The date of the file does not tell when that was, so never work out or state an end date.
  - Report only whether the key is present and accepted. Never open or print it.
- **GeneMark-ES and Perl**: WARN when the first line of `gmes_petap.pl` names the computer's own Perl, which often lacks modules GeneMark-ES needs. The user runs once in the GeneMark folder: `perl change_path_in_perl_scripts.pl "/usr/bin/env perl"`.

## Output folder

- **Space**: the samples that still have to be done, times a size measured on finished runs: 15 GB (`contigs`), 17 GB (`illumina`), 35 GB (`longread`) or 42 GB (`hybrid`). A sample that has started counts 12 GB. The measured genome has 43 Mb: a larger genome or deeper sequencing needs more.
- **Small files**: gene prediction writes about 650,000 temporary files per sample. Some file systems limit the number of files (inodes) and not only their size.
- **Cleaned folder**: `clean_funflux_output.sh` leaves no marker. The preflight recognises a cleaned sample because its annotation is marked as finished while files the clean-up removes are gone. This is final: Snakemake would repeat hours of work and could stop halfway. Start again in a new output folder.

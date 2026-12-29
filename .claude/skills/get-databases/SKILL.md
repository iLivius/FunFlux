---
name: get-databases
description: "Helps get the databases FunFlux needs: lists what is missing or incomplete with size, source and config key, proposes where to put each one and how to fetch it, and fetches only after the user agrees to each download. Use it when check-setup reports a missing database or the user asks how to install databases."
---

# get-databases

## When to use

- `check-setup` reports a missing or incomplete database.
- The user asks which databases are needed, how big they are or how to install them.

## Steps

1. Run `python tools/preflight.py --config <config file> --databases-only`. Use the config the user has named.
2. List each database that is missing or incomplete: its name, size, source and the config key that points to it.
3. Ask where it should go. Propose one downloads folder per machine, outside every output folder and every checkout, and reuse it for all databases. If a database already exists elsewhere on this machine, propose the config key that reuses it instead of a second copy.
4. Check the free space on that disk against the size. If the space is short, say so and stop.
5. For each download, say what it is, where it goes, how big it is and the exact command or step. Wait for the user's yes to that download.
6. After the yes, run the command. Run only the downloads the user agreed to.
7. Run the `databases-only` check again and report the result.

The databases, in three groups:

- **The user provides them before the first run**: NCBI `core_nt` with its taxonomy files (264 GB, `directories.blast_db`; only for the contamination screen), eggNOG 5.0.2 (48 GB, `directories.eggnog_db`), InterProScan 5.78-109.0 (7 GB download, 50 GB installed, `files.iprscan`).
- **FunFlux fetches them itself when a run starts**: the funannotate database (2.1 GB, once per machine, into `directories.funannotate_db`), and into each output folder antiSMASH (9.4 GB), UNITE (36 MB), the Tiberius model (30 MB) and a few small files. `directories.antismash_db` and `directories.unite_db` reuse a local copy instead.
- **Licensed, only the user can get them**: SignalP 6 (DTU) and GeneMark-ES (Georgia Tech). Give the address and the config key from the references. Do not download them, not even when the user agrees: the licence is personal, and the user has to accept its terms.

To fetch everything of the second group before a run, for example on a machine whose jobs have no internet, use FunFlux's own download step: `snakemake --sdm conda --cores <N> --configfile <config file> download_all`. It downloads and also builds the conda environments, so it needs the same yes as a download. It is the one Snakemake command that does not go through `launch.py`.

## Confirm with the user

- Every download: what, where, how big. One yes per download.
- The folder the databases go into.

## Never

- Never download without a yes to that download.
- Never write into, change or delete an existing database folder.
- Never copy a licensed tool or its key. Tell the user where to get it.
- Never print a token or key value.
- Never run a clean-up script. It deletes the databases that other runs link to.

## References

- `.claude/skills/get-databases/references/databases.md`: sources, sizes and reuse keys.


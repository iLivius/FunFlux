# Running FunFlux

This page describes how to launch FunFlux and how to manage a run. It covers the dry run, CPU
cores and memory, conda environments and run times. It also explains how to tell whether a run
succeeded, what to do when a run stops or a step must run again, how to run several batches or use
a cluster, and what to remove before you share an output folder. Read it before the first run.

A run starts from the repository root, with a dry run first:

```bash
cd /path/to/FunFlux
cp config/config.yaml config/config_custom.yaml     # once; edit the copy

# check the configuration and list the jobs, without running anything
snakemake --sdm conda --cores 24 --configfile config/config_custom.yaml -n

# run
snakemake --sdm conda --cores 24 --configfile config/config_custom.yaml
```

The configuration must be named with `--configfile`, and without it the run stops with
`[FunFlux] ERROR --configfile: no configuration supplied.` FunFlux has no default configuration, so
nothing missing from your copy is filled in from the template. `config/config_custom.yaml` is
ignored by git, so a `git pull` leaves it alone. Every key is described on
[Configuration](configuration.md).

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **launch folder** | the folder Snakemake is started from, normally the FunFlux repository; relative paths are read from it, and `.snakemake/` is created there |
    | **dry run** | a Snakemake run with `-n`: FunFlux checks the configuration and the inputs, and Snakemake lists the jobs it plans without running any |
    | **rule** | one step of the workflow as Snakemake defines it, such as `select_contigs`; the console and the log files in `logs/` use its name |
    | **job** | one run of a rule, for one sample or once for the whole run |
    | **lock** | the record, in `.snakemake/`, of the files a run in progress reads and writes; a killed run leaves it behind, and `--unlock` removes it |
    | **batch** | the samples one run finds in its mode's input folder; files of one kind share one extension |
    | **heavy step, long step, light step** | on a cluster, heavy steps ask the scheduler for `ram_gb` and `runtime_hours`, long steps for `runtime_hours` only, and light steps for neither |
    | **login node, compute node** | on a cluster, the computer you log in to, which usually has internet, and the machines the scheduler runs the jobs on, which may have none |

Launch from the repository root every time, because three things depend on the launch folder:

- `workflow/Snakefile` is found there without `--snakefile`.
- `.snakemake/` is created there. It holds Snakemake's record of how each output was made, its
  locks, the markers of unfinished jobs, its run logs and, by default, the conda environments.
- Relative paths in the configuration are read from there, by Snakemake and by every job.

FunFlux treats the paths in the configuration in three ways:

| Paths | A relative path is |
|---|---|
| `directories.output_dir`, the database folders, `files.iprscan`, `files.annotation_params`, the protein paths in the annotation parameter table | turned into an absolute path when FunFlux starts |
| the `input.*_dir` folders, the decontamination tables | used as given |
| `directories.genemark_dir`, `files.signalp6_archive` | not allowed: these must be absolute |

With absolute paths throughout, a configuration works from any launch folder.

## Dry run

A dry run shows whether a configuration is ready, without running anything. `-n` (`--dry-run`)
runs every FunFlux check, builds the job list and stops. FunFlux checks the configuration before
Snakemake plans any job, so a dry run takes seconds:

| Problem | What the dry run does |
|---|---|
| a wrong mode, a missing input folder, a bad sample name, a missing row in the annotation table, a mistyped key; when the contamination and mitochondrion screen runs, a decontamination table that is missing or malformed, or a sample in `include` mode without a genus | the first failed check prints a `[FunFlux] ERROR` message and stops ([Troubleshooting](../troubleshooting.md#stops-before-any-job-runs)) |
| a missing eggNOG or InterProScan path (these are only tested for existence) | prints a `[FunFlux] NOTE:`; the run fails later, in that rule |
| a missing `directories.blast_db`, with the screen on | prints the same NOTE, then stops with `MissingInputException in rule blob_json` (`blob_guide_json` in `hybrid` mode): the screen needs `nodes.dmp` and `names.dmp` from that folder |

The word after `[FunFlux]` tells the kind of line
([Where to look](../troubleshooting.md#where-to-look) gives examples):

| Word | Meaning |
|---|---|
| `ERROR` | the run stops |
| `WARNING` | the run goes on, but a step failed or was skipped, or something needs a look. Most warnings go only to the step's log. A few steps print theirs on the console too: `genemark_check`, when the GeneMark-ES licence key nears its end; `cut_mitochondria_to_one_copy` and `choose_mitochondrion`, when the mitochondrion needs checking; `mitochondrial_genetic_code`, when its genetic code is only the default or the sources disagree; the steps of the second assembly of the mitochondrion, when Flye, Medaka or Polypolish failed on it; `open_mitochondrion_at_cox1`, when the search for `cox1` failed; `annotate_mitochondrion`, when a tool of its annotation failed; `draw_mitochondrion_map`, when there is no map for that reason or because gbdraw failed; and `mitochondrion_reference_data`, when a Pfam family is missing from the funannotate database |
| `NOTE` | something worth knowing |
| none of these | a routine summary |

!!! warning "A missing eggNOG or InterProScan path does not stop the dry run"

    Most configuration mistakes stop the dry run. These two paths only get a NOTE, and the run
    fails when the rule that reads them starts.

A dry run first prints the FunFlux banner and the settings FunFlux read, with any
`[FunFlux] NOTE:` lines among them:

```text
Mode: contigs — Annotation of fungal genome assemblies you already have.
[FunFlux] NOTE: contigs mode without parameters.contigs.screen: your FASTA gets no contamination or mitochondrion screen. ...
Decontamination mode: off (discard_no_hit=false).
GeneMark-ES: off (funannotate runs its no-GeneMark branch).
Tiberius: on (its gene models join the others in EVidenceModeler, weight 1).
SignalP 6: off.
Contig summary: telomere motif auto (the repeat unit is chosen from the data), a telomere from 5 tandem copies within 25000 bp of a contig end, an rDNA array from 3 rDNA unit(s).
AMR screen: off.
Sample SAMPLE1 will be processed.
AUGUSTUS: SAMPLE1 is trained on its BUSCO genes (checked once the database is unpacked).
```

Other settings add or change some of these lines:

| Setting | Line |
|---|---|
| `directories.antismash_db` set | `Using the local antiSMASH database at '<folder>'. Nothing will be downloaded.` ([antiSMASH databases](../getting-started/databases.md#antismash)) |
| `directories.unite_db` set | `Using the local UNITE database at '<folder>'. Nothing will be downloaded.`, and, while `links.unite_its_link` is filled in too (the template fills it in), `[FunFlux] NOTE: directories.unite_db is set, so links.unite_its_link is not used.` ([UNITE](../getting-started/databases.md#unite)) |
| the screen on | `Mitochondrion screen: <mode> (...)`, after the decontamination line ([Mitochondria](../analysis/mitochondria.md#settings)) |
| GeneMark-ES enabled | `[FunFlux] NOTE: GeneMark-ES is enabled and needs a valid, unexpired licence key at <home>/.gm_key ...`, in place of the `GeneMark-ES: off` line ([GeneMark-ES](../getting-started/external-tools.md#genemark-es)) |
| `longread` and `hybrid` mode | `Long-read assembler: hifiasm.` (or `flye`), and for each sample one `[FunFlux] <sample>: <read type> reads -> ...` line that says what is done with its reads ([One technology per sample](../modes/longread.md#one-technology-per-sample)) |
| `longread` and `hybrid` mode, Medaka | one line: `Medaka model: <model>.` when `medaka_model` names a model, `Medaka model will be worked out from the FASTQ headers (checked before assembly).` when it is `auto`, `Medaka disabled in the config. Skipping consensus polishing.` when it is `false`, or `No ONT samples in this batch: any medaka_model setting is ignored.` in a batch without ONT samples ([Medaka model](../getting-started/databases.md#medaka)) |
| samples with a `_pacbio` file | `[FunFlux] NOTE: samples with a _pacbio file are assumed to hold PacBio HiFi (CCS) reads: <samples>. ...` ([One technology per sample](../modes/longread.md#one-technology-per-sample)) |

Then comes Snakemake's plan:

- `Conda environment workflow/envs/<name>.yaml will be created.` for each environment not built
  yet
- the `Job stats` table
- one block per job, with its `reason:`
- `Would remove temporary output <path>` for each temporary file
- last, `This was a dry-run (flag -n). The order of jobs does not reflect the order of execution.`

The lines keep this order when you save the output to a file, for example with
`> dryrun.log 2>&1`, and so do the lines of a real run.

Check the `Job stats`. With Tiberius on, and GeneMark-ES, SignalP 6 and the AMR screen (the
resistance-mutation screen) off, the first run of one sample plans:

| Mode | Per sample | Once per run | First run, one sample |
|---|---|---|---|
| `illumina` | 40 | 13 | 53 |
| `longread` | 44, plus `find_ont_adapter`, `trim_ont_adapters` and `check_ont_trimming` for an ONT sample (unless `ont_adapter` is `off`), and `check_medaka_model`, `long_read_consensus` and `polish_mitochondrion_medaka` for an ONT sample with Medaka | 11 | 55 (PacBio HiFi) or 61 (ONT with Medaka) |
| `hybrid` | 60, plus the same six for an ONT sample | 13 | 73 (PacBio HiFi) or 79 (ONT with Medaka) |
| `contigs` | 21; the screen adds 13 | 10; 11 with the screen | 31; 45 with the screen |

`illumina` and `hybrid` add `download_phix` and `build_phix` to the jobs that run once per run.
The other once-per-run jobs are `normalize_funannotate_db`, `antismash_db` or
`antismash_db_local`, `unite_db` or `unite_db_local`, `telomere_db`, `univec_illumina`, `multiqc`
and `all`, and with the screen `mitochondrion_reference_data`. Six
more are added only when their condition holds. The counts in the table include the first three,
which hold on a first run with the default settings; with the funannotate database already in
place, `funannotate_db` drops out and every count is one lower:

- `funannotate_db`, only while the database is missing
- `unite_identified`, unless `parameters.its.unite_identified_only` is `false`
- `tiberius_model`, with Tiberius on
- `install_signalp6`, with SignalP 6 on
- `chroquetas_db`, with the AMR screen on
- `busco_data`, for a named BUSCO lineage

The optional steps change these counts in every mode:

| Setting | Jobs per sample | Once per run |
|---|---|---|
| Tiberius off | 2 fewer (a `contigs` sample without the screen: 19 instead of 21) | `tiberius_model` left out |
| GeneMark-ES on | 1 more | |
| SignalP 6 on | 1 more | `install_signalp6` added |
| AMR screen on | 1 more (`amr_chroquetas`) | `chroquetas_db` added |
| `parameters.its.unite_identified_only: false` | | `unite_identified` left out |
| `parameters.busco.lineage` names a lineage | | `busco_data` added |
| `parameters.contigs.screen: true` (`contigs` mode only) | 13 more | `mitochondrion_reference_data` added |
| `parameters.<mode>.ont_adapter: off` (ONT samples in `longread` and `hybrid`) | 3 fewer | |

For example, the first run of one `contigs` sample without the screen plans 31 jobs, and 33 with
the AMR screen on. A batch of one ONT sample, with Medaka, and one PacBio sample plans 105 jobs in
`longread` mode and 139 in `hybrid` mode, and 108 and 142 with the AMR screen on. On a finished output folder, a dry run prints
`Nothing to be done (all requested files are present and up to date).`

## CPU cores and threads

`--cores N` is the only CPU setting. Give it the same number as `resources.threads`.

Snakemake starts a job only when the threads it asks for fit into what is left of N, and keeps
them reserved until the job ends. Each step asks for what its tool can use. The assemblers, the
read mappings, Tiberius and funannotate predict take every thread, while the other multi-threaded
tools are capped, so that several run side by side. In the table, "up to 12" means 12, or
`resources.threads` when that is smaller:

| Threads asked for | Steps (rule names as in the console) |
|---|---|
| `resources.threads` | SPAdes (`illumina_assembly`), hifiasm or Flye (`long_read_assembly`), Tiberius (`tiberius_prediction`), funannotate predict (`funannotate_prediction`); the read mappings: PhiX removal (`map_phix`), the coverage track (`map_contigs`) and, in `hybrid`, the guide mapping and the read selection (`map_guide_contigs`, `map_sel_contigs`) |
| up to 24 | BLAST (`blast_contigs`, `blast_guide_contigs`), QUAST (`genome_assembly_evaluation`), BUSCO (`completeness`), Qualimap (`map_evaluation`, `map_guide_evaluation`), bwa mem before Polypolish (`short_read_correction`, and `polish_mitochondrion_polypolish` for the second assembly of the mitochondrion; Polypolish itself runs on one thread) |
| up to 16 | fastp (`trim_adapters`), fastplong (`trim_ont_adapters`) |
| up to 12 | Medaka (`long_read_consensus`), repeat masking with RepeatModeler and RepeatMasker (`repeat_masking`; with tantan it asks for one), antiSMASH (`antismash_annotation`), eggNOG-mapper (`eggnog_annotation`), funannotate annotate (`funannotate_annotation`) |
| up to 10 | InterProScan (`iprscan_annotation`) |
| up to 8 | nhmmer (`its_windows`), ITSx (`its_extraction`), NanoPlot (`raw_long_read_qc`, `filtered_long_read_qc`), Flye for the second assembly of the mitochondrion (`assemble_mitochondrion`) |
| `parameters.signalp6.torch_num_threads` (default 8), at most `resources.threads` | SignalP 6 (`signalp6_annotation`) |
| up to 4 | ChroQueTas, which hands them to miniprot and MAFFT (`amr_chroquetas`); Medaka for the second assembly of the mitochondrion (`polish_mitochondrion_medaka`); miniprot, tRNAscan-SE, cmsearch and hmmsearch in the annotation of the mitochondrial genome (`annotate_mitochondrion`) |
| up to 2 | funannotate clean (`funannotate_preprocess`) |
| 1 | every other step, among them SINTAX (`its_classification`), Filtlong (`filter_long_reads`), the bowtie2 indexes (`build_phix`, `index_contigs`, `index_guide_contigs`, `index_selected_contigs`), the Medaka model check (`check_medaka_model`) and the GeneMark-ES licence test (`genemark_check`) |

- With `--cores` equal to `resources.threads`, a step that asks for every thread runs alone.
  InterProScan holds its 10 threads for hours, and eggNOG-mapper (12) and the ITS steps (8, 8, 1)
  are capped so that they can run beside it.
- In `hybrid`, the guide BLAST and the long-read BLAST of a sample each ask for 24 threads, so
  with `--cores 24` they run one after the other.
- At the start, Snakemake prints `Provided cores: N` and
  `Rules claiming more threads will be scaled down.`, which means that a step asking for more
  than N gets N.
- Two steps use a little more than they ask for. RepeatMasker's `-pa` counts parallel batches,
  and each batch can run several RMBlast threads. `funannotate clean` runs 2 minimap2 searches at
  a time, and each starts 3 threads.
- A `parameters.signalp6.torch_num_threads` above `resources.threads` is lowered to
  `resources.threads`, with a NOTE.

!!! warning "Do not add `--jobs` on a single computer"

    For a local run, Snakemake treats `--jobs` (`-j`) as another name for `--cores`. Passing both
    can let the rules use more CPUs than the machine has, so use `--cores` alone. On a cluster it
    is the other way round: `--executor slurm` needs `--jobs` (see [On a cluster](#on-a-cluster)).

Snakemake does not limit memory on its own. `resources.ram_gb` reaches two steps:

| Step | Gets `resources.ram_gb` as | To cap how many run at once |
|---|---|---|
| SPAdes (`illumina_assembly`) | its memory limit, `-m` | `--resources mem_gb=N` |
| Qualimap (`map_evaluation`; in `hybrid` also `map_guide_evaluation`) | its Java heap: the smaller of `ram_gb` and 64 GB | `--resources java_mem=N` |

Snakemake passes the value on but limits nothing unless you ask it to. With
`--resources mem_gb=N`, it starts only as many SPAdes jobs as fit into N GB at the same time.
Changing `ram_gb` re-runs nothing. On a cluster, `ram_gb` is also the memory every heavy step asks
the scheduler for, as described under [How the settings reach Slurm](#cluster-resources).
InterProScan's Java heap is set in its own `interproscan.sh` (see
[Troubleshooting](../troubleshooting.md#interproscan)).

How much memory a run needs is given under [Memory](../getting-started/installation.md#memory): at
least 32 GB for one sample at a time with the default settings, and 64 GB to be comfortable. Each
run also measures its main heavy steps. Snakemake writes the time, the peak memory and the CPU time
of each into `logs/benchmarks/` of the output folder ([Output files](output.md#benchmarks)), so after
a first run you can see what your genomes need.

## Conda environments

`--sdm conda`, short for `--software-deployment-method conda`, makes Snakemake build one conda
environment per tool from `workflow/envs/<name>.yaml` the first time a rule needs it, and run the
rule inside it. The exact package builds come from `workflow/envs/<name>.linux-64.pin.txt` next to
each file, captured from tested environments. Besides Snakemake, only InterProScan and the
licensed tools are installed by hand, as described on
[Installation](../getting-started/installation.md) and
[Licensed and external tools](../getting-started/external-tools.md).

Building needs network access, once per environment. A `contigs` run builds 15 environments by
default and a `hybrid` run up to 30. The full list is on
[Installation](../getting-started/installation.md#sdm-conda).

The environments are stored in `.snakemake/conda/` of the launch folder. `--conda-prefix` stores
them elsewhere, so that several clones or launch folders share one set:

```bash
snakemake --sdm conda --conda-prefix /path/to/funflux_envs --cores 24 \
    --configfile config/config_custom.yaml
```

The environments are built once and reused. The table lists two options that act on them, and
what happens when they move or are deleted:

| Option or event | Effect |
|---|---|
| `--conda-create-envs-only` | builds the environments and exits ([Building the environments in advance](../getting-started/installation.md#build-in-advance)) |
| `--list-conda-envs` (with `--sdm conda --configfile ...`) | prints the folder of each environment, for example to run `funannotate setup` inside the funannotate one with `conda activate <folder>` |
| another `--conda-prefix`, or the prefix moved, for runs from the same launch folder | new environments, and the finished steps run again: Snakemake records where each step's environment was, and a step whose environment now sits elsewhere runs again (`Software environment definition has changed since last execution`), with every step after it |
| a deleted `.snakemake/conda/` or prefix folder | new environments in the same place; finished steps are kept |

SignalP 6 is not affected by any of these: it is installed into the output folder, not into an
environment ([SignalP 6](../getting-started/external-tools.md#signalp-6)).

!!! warning "Keep one `--conda-prefix` for an output folder"

    A new place for the environments means building them again. From the same launch folder, it
    also re-runs every finished step.

Every job runs with `PYTHONNOUSERSITE=1`, so packages installed with `pip install --user` cannot
be used instead of those of an environment.

## Run time

One fungal genome in `contigs` mode takes several hours:

| Step | Time for one fungal genome |
|---|---|
| InterProScan | usually a few hours for a fungal proteome |
| Tiberius | about half an hour for a 40 Mb genome, with about 16 GB of memory |
| GeneMark-ES licence test | about one minute |
| repeat masking with tantan | seconds |
| repeat masking with `masking_method: repeatmodeler_repeatmasker` | far longer than with tantan ([Repeat masking](../analysis/repeat-masking.md)) |
| most other steps | minutes |

Tiberius, gene prediction, InterProScan and funannotate annotate run one after the other, so
these steps set the length of a run. Because eggNOG-mapper is capped at 12 threads, it can run
beside InterProScan with `--cores` 22 or more. With fewer, one of the two waits for the other. The
read-based modes add read processing and assembly before this chain, and polishing where it runs
(`hybrid`, and ONT samples with Medaka in `longread`).

Whole runs from reads, one sample each, took 6.6 to 11.1 hours on 16 to 32 cores, on two public
genomes ([Validation on public genomes](../about/validation.md)). The four runs with ONT reads were
made with FunFlux 2.1.0, the other four with FunFlux 2.0.0:

| Genome | Mode and reads | Assembler | Cores | Run time (h) |
|---|---|---|---|---|
| *Botrytis cinerea* B05.10, 42.6 Mb | `illumina`, Illumina 79x | SPAdes | 24 | 7.9 |
| | `longread`, ONT 136x | hifiasm | 28 | 10.6 |
| | `longread`, ONT 136x | Flye | 20 | 9.8 |
| | `longread`, ONT 42x, with Medaka | hifiasm | 16 | 9.2 |
| | `hybrid`, ONT 136x plus Illumina 79x | hifiasm | 32 | 11.1 |
| *Cordyceps cateniannulata* GXU-8616, 32.7 Mb | `longread`, PacBio HiFi 85x | hifiasm | 24 | 6.6 |
| | `longread`, PacBio HiFi 85x | Flye | 20 | 7.3 |
| | `hybrid`, PacBio HiFi 85x plus MGISEQ short reads 2 x 150 bp, 151x | hifiasm | 24 | 7.8 |

The runs shared one server with other runs going on at the same time, so the times are indicative
only.

- **Run time** is that of the main Snakemake run, from the first to the last time stamp of its log.
- **The Flye run on GXU-8616** took two attempts, because InterProScan failed once and the run was
  started again by hand. Its run time, 7.3 h, is the sum of the two attempts, 3.7 and 3.6 h
  ([Validation](../about/validation.md#hifi-assembly)).

## Whether a run succeeded

A run that runs jobs ends with one `[FunFlux]` line that says how it went, among Snakemake's last
lines:

| Outcome | The `[FunFlux]` line | Exit status |
|---|---|---|
| every job worked | `[FunFlux] RUN SUCCEEDED: every requested file is complete (outcome written to <output_dir>/logs/run_outcome.tsv).` | 0 |
| a job failed | `[FunFlux] ERROR run: 1 job(s) failed, so the run is incomplete: funannotate_prediction (sample=SAMPLE1). Their logs: <output_dir>/logs/funannotate_prediction_SAMPLE1.log. Fix the cause and start the same command again; the jobs that finished are not repeated (outcome written to <output_dir>/logs/run_outcome.tsv).` | 1 |
| the run was stopped with Ctrl-C or a plain `kill`, and no job had failed before | `[FunFlux] RUN STOPPED: Snakemake was told to stop (Ctrl-C or a kill signal); no job had failed before that. To go on, start the same command again, with --rerun-incomplete if Snakemake asks for it; the jobs that finished are not repeated (outcome written to <output_dir>/logs/run_outcome.tsv). After Snakemake was told to stop, these jobs ended with an error: blast_contigs (sample=SAMPLE1). Ctrl-C causes such errors; after a kill signal, read the logs of these jobs.` | 1 |

The exit status is the number Snakemake hands back when it ends: `echo $?` right after the run
prints it, and a batch script can test it. With `--keep-going`, the line comes once the other
jobs have finished, and it lists every job that failed.

How to read the end of a stopped run:

- **Ctrl-C** ends the running jobs at once. Snakemake reports them as failed, although nothing is
  wrong with them.
- **A plain `kill`** of Snakemake lets the running jobs finish first, which can take hours. A job
  that fails in that time failed by itself, although the run is recorded as stopped: read its log.
- **A job that had already failed before the stop** makes the run a failure. The line names the
  failed job first and, at its end, the jobs that ended with an error after the stop.
- **With `--quiet`**, Snakemake's log names no job, so FunFlux cannot tell whether one had failed
  before the stop. The outcome is then `stopped`, and the line says that this is not known. With
  `--quiet all`, the log does not hold the stop either: the line reads
  `[FunFlux] ERROR run: the run ended before every requested file was made ...`, and the outcome is
  `failure`.

Snakemake's own last lines, such as `At least one job did not complete successfully.`, are the same
after a stop and after a failure.

After a run that failed or was stopped, one more line may follow. The MultiQC report waits for
every sample, so a run in which a sample did not finish does not make it. If other samples have
every file the report reads, a `[FunFlux] NOTE: there is no MultiQC report ...` line gives the
command that makes a report of those samples, `snakemake multiqc_partial ...`
([Report](../analysis/report.md#partial-report)).
When the output folder holds a report from an earlier run, for example of another batch, the line
starts `[FunFlux] NOTE: the MultiQC report (...) is from an earlier run ...` instead. A run of
`multiqc_partial` itself is not followed by this line.

The same outcome is kept in `logs/run_outcome.tsv` in the output folder, one row per run that ran
jobs, the latest last. Its columns are listed on [Output files](output.md#run-outcome). These
starts add no row and print no such line, because Snakemake ends them before its end-of-run step:

| Start | What Snakemake prints | Exit status |
|---|---|---|
| a dry run, `--unlock`, `--list-conda-envs` | its usual output | 0 |
| a run that finds nothing to do | `Nothing to be done (all requested files are present and up to date).` | 0 |
| a run that stops before any job starts: a `[FunFlux] ERROR` at start-up, a missing input file, a locked folder | the error | 1 |
| a run stopped with Ctrl-C or a plain `kill` before its first job, for example while Snakemake builds the conda environments | after Ctrl-C, several lines that end with `KeyboardInterrupt` | 130 after Ctrl-C, 143 after `kill` |

After such a start, the last row still describes the run before it. More cases:

- A run killed outright adds no row: `kill -9`, a power cut, the closing of the terminal window it
  runs in (a run in `tmux` or `screen` goes on), and usually a batch job that reaches its time limit.
  The row can also be missing when Ctrl-C was pressed a second time before the run had ended.
- Ctrl-C also ends `tee` when the console output goes through it (`2>&1 | tee run.log`). The line
  is then lost, and the row can be missing or name no job. `tee -i` ignores Ctrl-C and keeps both.
- An error of Snakemake itself, after jobs have run, leaves no row and no line: for example when a
  cluster refuses a job, or when the folder of an output cannot be made. The error is then the
  last thing on the console.
- If the table cannot be written, for example on a full disk, the line comes without
  `outcome written to`, and a `[FunFlux] NOTE:` line follows it. The exit status is the same.

## Resuming after an interruption

Start the same command again from the same launch folder. Snakemake skips every job whose outputs
exist and are up to date and runs the rest. The launch folder matters, because its `.snakemake/`
records which outputs were being written when the run stopped.

| Snakemake prints | What to do |
|---|---|
| `Error: Directory cannot be locked. ...` | A run killed outright (`kill -9`, a power cut, a closed terminal window), or stopped with a plain `kill` before its first job, left its lock. Ctrl-C leaves none. If no other Snakemake process runs from this folder, run the same command with `--unlock`, then the command again. |
| `The files below seem to be incomplete. ...` | Jobs were running when the run stopped, and their outputs may be half-written; this is common after Ctrl-C. Add `--rerun-incomplete` (`--ri`): those jobs start again from the beginning. |
| `Exiting because a job execution failed. Look above for error messages` (`Look below` in some earlier Snakemake 9 releases) | A job failed and Snakemake deleted its outputs (`Removing output files of failed job ...`). Most steps that stop on purpose print their reason first, in a `[FunFlux] ERROR <rule> <sample>: ...` line. The block `Error in rule <rule>:` names the log, and the `[FunFlux] ERROR run: ...` line that follows lists every failed job with its log ([Whether a run succeeded](#whether-a-run-succeeded)); fix the cause and run again ([Troubleshooting](../troubleshooting.md)). |

Run the same command again, and add `--unlock` or `--rerun-incomplete` only when Snakemake prints
the matching message:

```bash
snakemake --sdm conda --cores 24 --configfile config/config_custom.yaml --unlock
snakemake --sdm conda --cores 24 --configfile config/config_custom.yaml --rerun-incomplete
```

- `--unlock` needs `--configfile` as well, because FunFlux reads the configuration before
  Snakemake removes the lock, and stops without one.
- `--keep-going` (`-k`) lets the jobs that do not depend on a failed job carry on, so the other
  samples of a batch finish. It covers failures of running jobs, the `[FunFlux] ERROR` stops of
  single steps among them, but not the checks that stop a run before any job starts. The MultiQC
  report still waits for every sample; `snakemake multiqc_partial` makes a report of the samples
  that finished ([Report](../analysis/report.md#partial-report)).
- A resumed run does not download or install again what is already in `00.resources/`. That
  covers the UNITE reference, the antiSMASH database, the telomere repeat database, the SignalP 6
  installation, ChroQueTas and its database, the data of a named BUSCO lineage and the repaired
  funannotate database paths. The funannotate database is not downloaded again either: it is
  downloaded only while `funannotate-db-info.txt` is missing from `directories.funannotate_db`.
  With `parameters.busco.lineage: auto`, BUSCO downloads its lineage datasets again in every
  BUSCO job.
- Snakemake deletes the log of a job when it starts that job again, so copy the log of a failed
  job before you resume if you need it.

## What makes Snakemake re-run a rule

A dry run lists every job Snakemake plans to run again, each with its reason. With its default
`--rerun-triggers code input mtime params software-env`, Snakemake runs a job again when:

| What happened | The `reason:` a dry run prints |
|---|---|
| an output is missing | `Missing output files` |
| an input file is newer than the output; for an input of at most 1,000,000 bytes only if its content changed as well, so touching a small file triggers nothing | `Updated input files` |
| a job before it runs again; a re-run spreads to every later step of that sample | `Input files updated by another job` |
| a value FunFlux passes to the rule changed | `Params have changed since last execution` |
| the rule's command changed, for example after updating FunFlux | `Code has changed since last execution` |
| its environment file changed, or its environment now sits in another folder (another `--conda-prefix`) | `Software environment definition has changed since last execution` |
| its list of input files changed, for example `multiqc` when the samples of the batch change | `Set of input files has changed since last execution` |

**Update FunFlux in place**, with `git pull` in the folder you cloned. The values FunFlux passes to
the rules include the paths of its scripts, so a new clone in another folder repeats nearly every
step of a finished output folder, gene prediction included. With SignalP 6 on, a new clone in the
place of the old one repeats the installation of SignalP 6, the final annotation and the report,
because the files of the clone are newer than the results.

A changed setting re-runs the first rule that reads it, and every later step follows. The
settings FunFlux passes to rules, and the first rule each one re-runs:

| Changed in the configuration | First rule that runs again |
|---|---|
| `directories.blast_db`, `parameters.nt_version`, `blast_max_target_seqs`, `blast_max_hsps` | `blast_contigs`; in `hybrid` also `blast_guide_contigs` |
| `parameters.decontamination.*` | `select_contigs` |
| `parameters.mitochondria.*`, except `genetic_code` and `reference_data_sha256` | `screen_mitochondria` |
| `parameters.mitochondria.genetic_code` (or its old name, `parameters.amr.mito_genetic_code`) | `mitochondrial_genetic_code`, then `open_mitochondrion_at_cox1`, `annotate_mitochondrion` and `draw_mitochondrion_map` (all with the screen), and `amr_chroquetas` (AMR screen on) and `multiqc` |
| `links.mitos2_refdata_link`, `parameters.mitochondria.reference_data_sha256` | `mitochondrion_reference_data`, then `open_mitochondrion_at_cox1`, `annotate_mitochondrion` and `draw_mitochondrion_map` of every sample, and `amr_chroquetas` (AMR screen on) and `multiqc` |
| `parameters.busco.lineage` | `busco_data` when a named lineage is not in `00.resources/busco/` yet, then `completeness` |
| `links.busco_data_link` | with `lineage: auto`, `completeness`; with a named lineage, `busco_data`, then `completeness` |
| `parameters.contig_summary.telomere_motif`, `telomere_window`, `min_telomere_copies` | `telomere_units`, then `contig_summary` and `multiqc`; nothing else |
| `parameters.contig_summary.min_rdna_units` | `contig_summary`, then `multiqc`; nothing else |
| `links.telomere_db_link`, `parameters.contig_summary.telomere_db_sha256` | `telomere_db`, then `telomere_units` of every sample, `contig_summary` and `multiqc` |
| `links.univec_link`, `parameters.contig_summary.univec_sha256` | `univec_illumina`, then `blast_adapters` and `screen_adapters` of every sample, `contig_summary` and `multiqc` |
| `parameters.its.window_flank` | `its_windows` |
| `parameters.its.max_full_length`, `parameters.its_taxonomy_cutoff` | `its_classification` |
| `parameters.its.unite_identified_only` | `its_classification` (its UNITE input changes); switched on, `unite_identified` runs first if its files are missing |
| `directories.unite_db`, `links.unite_its_link` | `unite_db_local` or `unite_db` |
| `links.funannotate_link` | `funannotate_db`, if a run from this launch folder downloaded the database: the archive the new link names is downloaded unless present, checked and unpacked into `directories.funannotate_db` |
| `directories.funannotate_db` | `normalize_funannotate_db` |
| `directories.antismash_db` | `antismash_db_local` or `antismash_db` |
| `parameters.masking_method`, `repeatmodeler_quick`, `repeatmodeler_ltrstruct`, `repeatmodeler_seed` | `repeat_masking` |
| `directories.genemark_dir`, `parameters.genemark.mode` | `genemark_check` when GeneMark-ES is on after the change, otherwise `funannotate_prediction` |
| `parameters.prediction.busco_db`, column 3 (proteins) of a sample's row in the annotation table | `funannotate_prediction` |
| column 2 (species) or 4 (AUGUSTUS model) of a sample's row in the annotation table | `augustus_model_check`, then `funannotate_prediction`; for column 2 also `mitochondrial_genetic_code`, `open_mitochondrion_at_cox1`, `annotate_mitochondrion` and `draw_mitochondrion_map` (with the screen) and `amr_chroquetas` (AMR screen on) |
| `parameters.prediction.augustus_optimize` | `augustus_model_check` of the samples whose column 4 is empty, then their `funannotate_prediction` |
| `parameters.tiberius.mode` | from `off` to `on`: `tiberius_model` (when the model is not there yet), then `tiberius_prediction`; from `on` to `off`: `funannotate_prediction` |
| `links.tiberius_model_link`, `parameters.tiberius.model_sha256` | `tiberius_model`, then `tiberius_prediction` of every sample |
| `files.iprscan` | `iprscan_annotation` |
| `directories.eggnog_db` | `eggnog_annotation` |
| `parameters.signalp6.mode` | `install_signalp6` when SignalP 6 is on after the change, otherwise `funannotate_annotation` |
| `parameters.signalp6.archive_sha256`, `files.signalp6_archive` | `install_signalp6` |
| `parameters.signalp6.batch_size` | `signalp6_annotation` |
| `parameters.amr.chroquetas` | from `off` to `on`: `chroquetas_db` (when its files are not there yet), then `amr_chroquetas` of every sample and `multiqc`; from `on` to `off`: `multiqc` only, and `05.amr/` stays on disk |
| `links.chroquetas_link`, `parameters.amr.chroquetas_script_sha256`, `parameters.amr.chroquetas_db_sha256` | `chroquetas_db`, then `amr_chroquetas` of every sample and `multiqc` |
| `links.phix_link` | `download_phix`, then `build_phix` and every `map_phix` |
| `parameters.spades_kmers` | `illumina_assembly` (in `hybrid`: the guide assembly) |
| `parameters.<mode>.ont_adapter` | `find_ont_adapter` of every ONT sample, then the trimming, Filtlong and the whole assembly; switched off, `filter_long_reads` reads the raw reads, which re-runs the same chain |
| `parameters.<mode>.filtlong.*`, `parameters.hybrid.short_read_guidance`, `parameters.hybrid.filtlong_split` | `filter_long_reads` |
| `parameters.<mode>.assembler`, `flye_input_mode`, `hifiasm.*` | `long_read_assembly` |
| `parameters.<mode>.medaka_model`, `medaka_model_fallback_auto` | `check_medaka_model`; `long_read_assembly` of every ONT sample waits for its file and runs again too. Switching Medaka off or on also changes which file `finalize_assembly` (`longread`) or `short_read_correction` (`hybrid`) copies or corrects |

A new BUSCO lineage, for example, re-runs BUSCO, the contig summary and the report, and a new
`directories.funannotate_db` re-runs the whole annotation of every sample.

Other changes re-run nothing, except where a changed file is itself an input of a step:

| Changed | Re-runs |
|---|---|
| `resources.threads`, `resources.ram_gb`, `resources.runtime_hours`, `--cores`, `parameters.signalp6.torch_num_threads` | nothing |
| the content of the databases and of the protein evidence files (only their paths are passed) | nothing, except for the files in the next row |
| a newer copy of `nodes.dmp` or `names.dmp` in `directories.blast_db`, `funannotate-db-info.txt`, the SignalP 6 archive, the folder named in `directories.antismash_db` (its own modification time, which changes when an entry is added or removed), the `unite_its_sintax.fasta` that `directories.unite_db` points to (Snakemake follows the link) | the steps that read it |

!!! note "Updating a database in place re-runs nothing, unless a file in the last row becomes newer"

    Only the paths of the databases and of the protein evidence files are passed to the rules. A
    change to their content therefore re-runs nothing, unless one of the files in the last row of
    the table becomes newer.

To redo a step anyway:

```bash
# this rule for every sample, and every step after it
snakemake --sdm conda --cores 24 --configfile config/config_custom.yaml \
    --forcerun iprscan_annotation
```

To redo a step for one sample only, delete that step's output, for example
`04.annotation/{sample}/iprscan/interproscan_out.xml`. A deleted final result is rebuilt on the
next run, with every step after it. A deleted intermediate file that no pending job needs is not
rebuilt. The final results are the files every run makes sure exist:

| Mode | Final results |
|---|---|
| every mode | `eval/quast/`, `eval/busco/`, `eval/contig_summary.tsv`, `eval/adapter_screen.tsv`, the seven ITS files, `contigs_clean.fasta`, `contigs_sort.fasta`, `contigs_mask.fasta`, `funannotate/`, `iprscan/interproscan_out.xml`, `eggnog/`, `antismash/`, `signalp6/prediction_results.txt` (SignalP 6 on) and `.cleanup_complete.txt` of every sample, `05.amr/{sample}/amr_summary.tsv` (AMR screen on), plus `00.resources/funannotate_db_paths.normalized.json` and `06.report/multiqc_report.html` |
| `contigs` | also `contigs_final.fasta`; with the screen also `contigs_mitochondrial.fasta`, `mitochondria/mitochondrial_screen.tsv`, `mitochondria/mitochondrial_copies.tsv`, `mitochondria/mitochondrial_opening.tsv`, `mitochondria/mitochondrial_genetic_code.tsv` and the fourteen files of the annotation of the mitochondrial genome in `04.annotation/{sample}/mitochondrion/`, its map among them |
| `illumina` | also the six genome files and tables, always (`contigs_final.fasta`, `contigs_mitochondrial.fasta`, `mitochondria/mitochondrial_screen.tsv`, `mitochondria/mitochondrial_copies.tsv`, `mitochondria/mitochondrial_opening.tsv`, `mitochondria/mitochondrial_genetic_code.tsv`), and the fourteen files of `04.annotation/{sample}/mitochondrion/`; `01.reads/{sample}/illumina/{sample}_fastp.json` and `eval/qualimap/` |
| `longread` | also the six genome files and tables and the fourteen mitochondrion annotation files of `illumina`, with `mitochondria/contigs_mitochondrial_cut.fasta` and `mitochondria/mitochondrial_choice.tsv`; `01.reads/{sample}/long/{sample}_filtered.fastq`, `raw_qc/`, `filtered_qc/`, for ONT samples `adapters/{sample}_adapter_check.tsv` (unless `ont_adapter: off`), `assembly_provenance.tsv`, `eval/qualimap/` and, for ONT samples with Medaka, `medaka/consensus.fasta` |
| `hybrid` | all of the `longread` files plus the fastp JSON, the two selected read files, `polypolish/polished.fasta` and `guide/eval/qualimap/` |

`--list-changes params` (or `code`, `input`) lists the output files whose parameters, code or
inputs changed since they were made.

## Running several batches

A run processes every sample in the input folder of its mode, and those samples form one batch.
All files of one kind in a batch share one file extension, but in `hybrid` the Illumina files and
the long-read files may have different ones. The annotation table may hold rows for samples of
other batches, and FunFlux ignores the rows without a sample in the batch.

- **One output folder per batch** gives each folder its own `00.resources/`. The UNITE reference
  (207 MB), the antiSMASH database and a named BUSCO lineage are downloaded into each, and
  SignalP 6 is installed into each (1.6 GB). Point `directories.unite_db` and
  `directories.antismash_db` at shared copies to download them once, and give every run the same
  `--conda-prefix`.
- **Several batches can share one output folder** when their sample names differ. `00.resources/`
  is reused, and `06.report/multiqc_report.html` is rewritten with the samples of the latest run
  only. A sample name that comes back with another input file is processed again, and its earlier
  results are replaced.
- **Runs at the same time** each count only their own `--cores`, and the sum must fit the machine.
  From one launch folder, Snakemake refuses a second run (`Directory cannot be locked`) only when
  both would write the same file, or one would write a file the other reads. Runs from different
  launch folders are not checked against each other.
- **Runs that name the same `directories.funannotate_db`**: start one, let it pass
  `normalize_funannotate_db`, then start the others. Every run must reach the folder under the
  same real path (see [Reference databases](../getting-started/databases.md#what-the-workflow-does)).

## On a cluster { #on-a-cluster }

FunFlux runs on a Slurm cluster in one of two ways. In run A, Snakemake spreads the samples and
steps over many nodes and keeps every download on the login node. Run B is a single-computer run
inside one batch job:

| | A. Snakemake sends each step to Slurm | B. The whole run in one batch job |
|---|---|---|
| Where Snakemake runs | on the login node, or another node with internet, for the whole run | inside one batch job, on one compute node |
| Where the steps run | each step is a Slurm job of its own, on any compute node; the download steps and `augustus_model_check` run where Snakemake runs | all on that node |
| Command | `--executor slurm --jobs N` ([Run A](#cluster-run-a)) | `--cores N`, as on a single computer ([Run B](#cluster-run-b)) |
| Memory and time | each heavy step asks Slurm for `resources.ram_gb` and `resources.runtime_hours` | the batch job asks once, for the whole run |
| Internet on the compute nodes | not needed, except by BUSCO with `parameters.busco.lineage: auto` | not needed once the [preparation](#cluster-preparation) has run, except by BUSCO with `lineage: auto` |
| Needs | the Slurm executor plugin; a login node on which Snakemake may run for many hours | one node with the cores, memory and time of the whole run |
| Checked | with Snakemake's generic cluster executor and a submit command that only records each job; not yet on a Slurm cluster | as on a single computer |

Both start with the same preparation, and both need the same [shared storage](#cluster-storage).

### Preparation, on a computer with internet { #cluster-preparation }

The preparation builds the environments, fetches what FunFlux downloads itself and checks the
result, from the folder and with the `--conda-prefix` of the real run. Run these commands from the
FunFlux folder on a computer that has internet and sees the same storage as the compute nodes:
the login node or a data-transfer node.

1. Copy the template and fill it in. Put every path on [shared storage](#cluster-storage), and
   set `resources.threads`, `ram_gb` and `runtime_hours` from the limits of the cluster
   ([table below](#cluster-resources)). When the compute nodes have no internet, also name a
   [BUSCO lineage, or a folder with BUSCO's datasets](#cluster-busco). The command that lists the
   lineage names runs in the busco environment, which step 2 builds, so you can name the lineage
   after step 2.

    ```bash
    conda activate snakemake
    cd /path/to/FunFlux
    cp config/config.yaml config/config_custom.yaml
    ```

2. Build the conda environments of every step of the run. To build them, conda first downloads
   every package into its package cache, by default inside the conda installation. If that sits
   in a home folder with a small quota, move the cache to project space first, as in the first
   line:

    ```bash
    export CONDA_PKGS_DIRS=/path/to/project_space/conda_pkgs
    snakemake --sdm conda --conda-prefix /path/to/project_space/funflux_envs \
        --conda-create-envs-only --configfile config/config_custom.yaml
    ```

3. Fetch everything FunFlux downloads itself, and nothing else. Add `-n` first to see the plan.

    ```bash
    snakemake download_all --sdm conda --conda-prefix /path/to/project_space/funflux_envs \
        --cores 4 --configfile config/config_custom.yaml
    ```

4. Check. The dry run must print
   `Nothing to be done (all requested files are present and up to date).`

    ```bash
    snakemake download_all -n --sdm conda --conda-prefix /path/to/project_space/funflux_envs \
        --configfile config/config_custom.yaml
    ```

    Two more lines can follow it, `1 jobs have missing provenance/metadata ...` and
    `Rules with missing metadata: funannotate_db`. Both are harmless: the funannotate database
    was already in its folder, downloaded by hand or by a run from another launch folder, so
    Snakemake holds no record of downloading it.

5. With GeneMark-ES on, look for its licence key from a compute node, with the command under
   [The GeneMark-ES key](#cluster-genemark). A key that the node does not see stops the run only
   after repeat masking, hours into a run that starts from reads.

Four points about these commands, each with its reason:

| Point | Why |
|---|---|
| Write `download_all` right after `snakemake`. | `--configfile` and `--sdm` take one or more values. At the end of the line `download_all` is read as a second configuration file, and Snakemake stops with `No such file or directory: 'download_all'`. |
| Run steps 2 to 4 and the real run from the same folder, with the same configuration and the same `--conda-prefix`. | Relative paths in the configuration are read from the launch folder, and Snakemake keeps its records in `.snakemake/` there. Without `--conda-prefix` the environments are in that `.snakemake/conda/` too, and Medaka keeps the model weights the check downloads inside its environment. From another folder, the real run builds the environments again, without the weights. With another prefix it also runs every download step again: Snakemake records where each step's environment was (reason `Software environment definition has changed since last execution`), and step 4 plans the downloads instead of printing `Nothing to be done`. |
| Run steps 2 to 4 again after any change to the configuration or to the input folders. | A new sample, another Medaka model, the AMR screen switched on or a lineage named each add a download. |
| If step 3 stops at `normalize_funannotate_db`, add the BUSCO set it names, on the same computer. | FunFlux checks `parameters.prediction.busco_db` against the funannotate database as soon as the database is on disk: right after step 3 has downloaded it, and before any job of every later command. A set the database lacks stops the command with a message that gives the command adding the set, and that command needs internet too ([Troubleshooting](../troubleshooting.md#funannotate-database)). |

`download_all` covers every download of the run except BUSCO with `lineage: auto`. With that setting
it prints a note that every BUSCO job will need internet, unless `links.busco_data_link` names
[a folder of your own](../getting-started/databases.md#busco-copy). What it fetches depends on the
configuration:

| Download | Rule | When | Where it lands |
|---|---|---|---|
| PhiX genome | `download_phix` | `illumina`, `hybrid` | `00.resources/phix/` |
| funannotate database, then the repair of the paths stored in it | `funannotate_db`, `normalize_funannotate_db` | the download only while `directories.funannotate_db` holds no database | `directories.funannotate_db` |
| UNITE reference | `unite_db` | unless `directories.unite_db` names your copy | `00.resources/unite/` |
| telomere repeat database | `telomere_db` | always | `00.resources/telomeres/` |
| Illumina adapter records of NCBI UniVec | `univec_illumina` | always | `00.resources/adapters/` |
| reference data of the mitochondrion annotation, from MITOS2 | `mitochondrion_reference_data` | with the screen | `00.resources/mitochondrion/` |
| Tiberius `fungi` model | `tiberius_model` | Tiberius on, the default | `00.resources/tiberius/` |
| ChroQueTas and its FungAMR database | `chroquetas_db` | AMR screen on | `00.resources/chroquetas/` |
| antiSMASH databases (9.4 GB) | `antismash_db` | unless `directories.antismash_db` names your copy | `00.resources/antismash/` |
| BUSCO lineage data | `busco_data` | `parameters.busco.lineage` names a lineage | `00.resources/busco/` |
| Medaka model weights | `check_medaka_model`, which reads the first reads of each sample, so the reads must be in place | ONT samples polished with Medaka | inside the `medaka` environment, or `~/.medaka/data` when that cannot be written |

The large databases and the licensed tools stay yours to install. You provide them yourself and
name them by path, as described on [Reference databases](../getting-started/databases.md) and
[Licensed and external tools](../getting-started/external-tools.md):

| What | Key | Needed |
|---|---|---|
| NCBI `core_nt` and its taxonomy files | `directories.blast_db` | with the screen on |
| eggNOG-mapper data | `directories.eggnog_db` | always |
| InterProScan | `files.iprscan` | always |
| GeneMark-ES and its key | `directories.genemark_dir`, `~/.gm_key` | GeneMark-ES on |
| SignalP 6 archive | `files.signalp6_archive` | SignalP 6 on |

### Run A: Snakemake sends each step to Slurm { #cluster-run-a }

Install the Slurm executor plugin once into the launcher environment, Snakemake's own conda
environment:

```bash
conda activate snakemake
conda install -c conda-forge -c bioconda snakemake-executor-plugin-slurm
```

Then, on the login node, start Snakemake inside `tmux` or `screen`, so that it keeps running when
you log out:

```bash
snakemake --executor slurm --jobs 20 --latency-wait 60 --sdm conda \
    --conda-prefix /path/to/project_space/funflux_envs \
    --default-resources slurm_account=<account> slurm_partition=<partition> mem_mb=8000 runtime=240 \
    --configfile config/config_custom.yaml
```

| Option | What it does |
|---|---|
| `--executor slurm` | submits every step to Slurm with `sbatch`, except the local ones: the download steps and `augustus_model_check` run on the login node |
| `--jobs 20` | the most jobs Snakemake keeps queued or running at once; it refuses to start without `--jobs` |
| `--latency-wait 60` | after a job ends, Snakemake waits up to 60 seconds for its files to appear on the login node. Shared storage can show a file written on a compute node only some seconds later, and the default wait, 5 seconds, is often too short |
| `--default-resources` | the values for every job that does not set its own: the account and partition for every job (leave them out if your cluster needs none), memory (MB) and time (minutes) for the light steps. A rule's own value wins over it |

`--cores` is not needed, because `resources.threads` already caps the CPUs of each job. Given
together with `--executor`, it lowers the threads of every job to at most that number, and so what
each job asks Slurm for.

Each Slurm job writes a log of its own, `<Slurm job id>.log`, under
`.snakemake/slurm_logs/rule_<rule>/` in the launch folder. For the steps that run per sample, the
log is one folder further down, in a folder named after the sample. When a job fails, the
`Error in rule` block names that file. The plugin deletes the logs of jobs that succeeded, and any
log older than 10 days. The messages of the tool itself are in `logs/` of the output folder, as on
a single computer. So are the lines that a step prints on the console of a single computer, such
as the flags of the mitochondrial cut. In this run they go to the job's Slurm log, so once a job
has succeeded, only `logs/` still has them.

#### How the settings reach Slurm { #cluster-resources }

What each job asks Slurm for comes from three settings of the configuration and from
`--default-resources`:

| Setting | Each job asks Slurm for | Must not exceed | Shown by |
|---|---|---|---|
| `resources.threads` | `--cpus-per-task`: the threads of its step, at most this number ([CPU cores and threads](#cpu-cores-and-threads)) | the CPUs of one compute node | `sinfo -o "%n %c"` |
| `resources.ram_gb` | `--mem`: `ram_gb` × 1024 MB for every heavy step (table below) | the memory Slurm offers one compute node | `sinfo -o "%n %m"`, in MB: divide by 1024 and round down; it is often a little less than the size the node is sold with |
| `resources.runtime_hours` | `-t`: `runtime_hours` × 60 minutes for every heavy and every long step | the time limit of the partition | `sinfo -o "%P %l"` |
| `--default-resources mem_mb=... runtime=...` | `--mem` and `-t` for the light steps | the same limits | the same commands |

The memory and time a step asks for depend on the kind of step:

| Steps | Memory asked for | Time asked for |
|---|---|---|
| the heavy steps: SPAdes (`illumina_assembly`), hifiasm or Flye (`long_read_assembly`), Medaka (`long_read_consensus`), Polypolish (`short_read_correction`), the read mappings with BAM sorting (`map_contigs`, `map_guide_contigs`), BLAST (`blast_contigs`, `blast_guide_contigs`), BUSCO (`completeness`), `repeat_masking`, Tiberius (`tiberius_prediction`), funannotate predict and annotate, InterProScan, eggNOG-mapper, antiSMASH, SignalP 6, and in `hybrid` Filtlong (`filter_long_reads`), guided or not | `ram_gb` | `runtime_hours` |
| Qualimap (`map_evaluation`, `map_guide_evaluation`) | its Java heap (`ram_gb`, at most 64 GB) plus 4 GB, never more than `ram_gb` | `runtime_hours` |
| the long steps that hold little in memory: the PhiX filter (`map_phix`), the read selection of `hybrid` (`map_sel_contigs`), Filtlong in `longread` (`filter_long_reads`), the ONT adapter scan, trimming and check (`find_ont_adapter`, `trim_ont_adapters`, `check_ont_trimming`) | nothing | `runtime_hours` |
| every other step (seconds to minutes, a few GB at most) | nothing | nothing |

Set `threads`, `ram_gb` and `runtime_hours` so that one job fits one node and one partition. The
largest memory peaks measured on the 42.6 Mb genome of B05.10 were about 19 GB for SPAdes with 32
threads (about 15 GB with 24), 17 GB for hifiasm, about 16 GB for Tiberius and 12 GB for Flye.
[Memory](../getting-started/installation.md#memory) lists the other steps that were measured, and
says which were not. Your own runs measure most of the heavy steps: the benchmark files in
`logs/benchmarks/` hold the peak memory (`max_rss`, in MB) and the time of the main heavy steps
([Output files](output.md#benchmarks) lists them). The BLAST steps can show up to about 230,000 MB
there, most of it the cached database rather than memory BLAST needs
([Memory](../getting-started/installation.md#memory)).
A `ram_gb` well below the node's memory lets several heavy jobs share a node.

- A step that asks for nothing gets Slurm's defaults, often a GB or two per CPU and the
  partition's default time. The Slurm plugin then warns `No wall time information given` and
  `No job memory information ('mem_mb' or 'mem_mb_per_cpu') is given - submitting without`. If
  the defaults are smaller than a few GB or an hour, give
  `--default-resources mem_mb=8000 runtime=240` as above.
- Changing `threads`, `ram_gb` or `runtime_hours` re-runs nothing.

### Run B: the whole run in one batch job { #cluster-run-b }

Run B treats the allocated node like a single computer:

| Step | What to do |
|---|---|
| Request | one node with N cores and enough memory: at least 32 GB for one sample at a time with the default settings (64 GB to be comfortable), `resources.ram_gb` (default 128) for SPAdes in `illumina` and `hybrid` mode, and up to 64 GB for Qualimap in the read-based modes ([Memory](../getting-started/installation.md#memory)) |
| Configure | `resources.threads: N`, the number of cores you request |
| Prepare | when the node has no internet: the [preparation](#cluster-preparation) above, on the login node, with the folder and `--conda-prefix` of the batch script |
| Launch | inside the job, from the same folder, the usual command with `--cores N` ([script below](#a-batch-script)) |
| Time limit | allow for the run times [above](#run-time), 6.6 to 11.1 hours from reads, plus the building of the environments and the downloads when they were not prepared. After a job is stopped at its time limit, submit the same script again ([Resuming after an interruption](#resuming-after-an-interruption)); if Snakemake asks for `--unlock`, run the command once with it first |

On one node, Snakemake counts only threads, so `resources.ram_gb` is only the memory cap of SPAdes
and the heap of Qualimap, and `runtime_hours` is ignored.

#### A batch script { #a-batch-script }

The script below is for Slurm, and other schedulers take the same commands with their own
resource lines. Save it as `funflux.sbatch` and submit it with `sbatch funflux.sbatch`.

```bash
#!/bin/bash
#SBATCH --job-name=funflux
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24      # N: the same number as resources.threads
#SBATCH --mem=160G              # more than resources.ram_gb (Request row above)
#SBATCH --time=24:00:00         # Time limit row above

# Make "conda activate" work inside a batch job, then activate Snakemake.
eval "$(conda shell.bash hook)"
conda activate snakemake

cd /path/to/FunFlux
snakemake --sdm conda --conda-prefix /path/to/project_space/funflux_envs \
    --cores "$SLURM_CPUS_PER_TASK" --configfile config/config_custom.yaml
```

`$SLURM_CPUS_PER_TASK` holds the number of cores Slurm gave the job, so `--cores` always matches
the request.

### Shared storage { #cluster-storage }

Both runs need shared storage, which on most clusters means project space plus the home folder:

| Must be on storage every compute node sees, under the same path | Why |
|---|---|
| the FunFlux folder and the launch folder, with its `.snakemake/` | every job reads the workflow and Snakemake's records |
| the conda installation, with the launcher environment (Snakemake's conda environment) in it | in A, each job starts Snakemake again with the same Python, and Snakemake switches to each step's environment with that installation's `activate` script; in B, the batch script activates it |
| the `--conda-prefix` folder | every step runs in its environment from there |
| the output folder | every step reads and writes it |
| every path in the configuration: the input folders, the annotation table and its protein files, the BLAST, eggNOG, funannotate, antiSMASH and UNITE folders, a BUSCO folder named in `links.busco_data_link`, the InterProScan installation, the GeneMark-ES folder, the SignalP 6 archive | the steps read them |
| your home folder: `~/.gm_key` with GeneMark-ES on, and `~/.medaka/data` when Medaka could not write into its environment | GeneMark-ES and Medaka look there, in the home folder of the account the job runs under |

- Put the environments on project space with one `--conda-prefix`, not on a home folder with a
  small quota. A `contigs` run needs 20 to 25 GB, and the read-based modes more
  ([Sharing environments](../getting-started/installation.md#conda-prefix)).
  `export CONDA_PKGS_DIRS=/path/to/project_space/conda_pkgs` moves conda's package cache there too.
- A compute node can have other base commands than the login node, so run the check under
  [Commands outside the conda environments](../getting-started/installation.md#host-commands)
  inside a job on a compute node.

### BUSCO on compute nodes without internet { #cluster-busco }

BUSCO is the one step that can need internet on the compute nodes. Where its lineage data come
from depends on `parameters.busco.lineage`:

| `parameters.busco.lineage` | Where the lineage data come from | Needs internet |
|---|---|---|
| `auto`, the default | downloaded inside every BUSCO job, on the compute node, because BUSCO picks the lineage only after it has looked at the genome | on the compute nodes |
| `auto`, with [a folder of your own](../getting-started/databases.md#busco-copy) in `links.busco_data_link` | read from that folder by every BUSCO job, on the compute node; the folder must be on [shared storage](#cluster-storage) | nowhere |
| a lineage, for example `hypocreales_odb12` | downloaded once per output folder by `busco_data` into `00.resources/busco/`, where Snakemake runs; every BUSCO job reads it with `--offline` | only where Snakemake runs |

!!! warning "Name a BUSCO lineage when the compute nodes have no internet"

    Choose one that holds every sample of the batch. The report then shows one BUSCO row per
    sample, without the generic eukaryota row (see
    [Assembly QC](../analysis/assembly-qc.md#busco)). To keep `auto`, give BUSCO the folder in the
    second row of the table.

BUSCO itself lists the names. Run this on the login node, in FunFlux's `busco` environment, after
step 2 of the [preparation](#cluster-preparation):

```bash
# Print the folder of each environment; the busco one is on the line workflow/envs/busco.yaml.
snakemake --sdm conda --conda-prefix /path/to/project_space/funflux_envs --list-conda-envs \
    --configfile config/config_custom.yaml
conda activate /path/to/project_space/funflux_envs/<the folder on that line>
# Needs internet; leaves a small busco_downloads/ folder here. The address has to come first.
busco --download_base_url https://busco-data.s3.amazonaws.com/ --list-datasets
rm -r busco_downloads
conda activate snakemake
```

The list prints each name with its version after a dot, for example `hypocreales_odb12.2`. Write
the name without the dot and the number after it, as in `lineage: hypocreales_odb12`. BUSCO then
downloads the newest version.

### The GeneMark-ES key { #cluster-genemark }

GeneMark-ES reads its licence key from `~/.gm_key` in the home folder of the account the job runs
under, so the key must be there on every compute node. On clusters whose home folder is shared,
copying the key once is enough (see [GeneMark-ES](../getting-started/external-tools.md#genemark-es)).

Before any job starts, FunFlux checks that the file exists on the computer that runs Snakemake, in
run A the login node. A compute node that does not see the key stops `genemark_check`, after repeat
masking, with
`[FunFlux] ERROR genemark_check <sample>: GeneMark-ES refused to run because of its licence key (<home>/.gm_key): 'License key ".gm_key" not found'. ...`.
The message advises a new key, but the key itself is fine when it is there on the login node. Copy
it to the home folder the compute node sees and start the same command again; the finished steps
are not repeated.

To find out before the run, look for the file from a compute node, with the account and partition
of the run:

```bash
srun --account=<account> --partition=<partition> ls ~/.gm_key
```

The command prints the path of the key when the node sees it, and `No such file or directory` when
it does not. Slurm chooses the node. If every node has a home folder of its own, test each node the
run can use (add `--nodelist=<node>`), and copy the key to those that lack it.

## Cleaning up

During the run, FunFlux removes the temporary files and the scratch folders of the rules. As the
last step of each sample, rule `cleanup` also removes the `clean_*` folders, `*.log` files and
`genome.fixedproducts` left in `04.annotation/{sample}/`, and lists them in
`logs/cleanup_{sample}.log`. The full list of what FunFlux removes is on
[Output files](output.md#temporary-files-and-folders-a-re-run-replaces).

Before you share or archive an output folder, see [Disk use](output.md#disk-use) for its largest
items and for `workflow/scripts/clean_funflux_output.sh`, which deletes the bulky working files of
a finished folder that FunFlux will not run on again. Deleting a final result makes the next run
on that folder rebuild it, with every step after it.

!!! warning "Remove the SignalP 6 package from a copy you share"

    `00.resources/signalp6/package/` (1.6 GB) holds SignalP 6 with DTU's licensed model weights.
    The run does not remove it; `clean_funflux_output.sh --run` does. In a folder you keep
    running, a missing package stops the next SignalP job with a message that asks you to delete
    `00.resources/signalp6/installation.json`, so that SignalP 6 is installed again
    ([Troubleshooting](../troubleshooting.md#signalp-6)).

The environments are in `.snakemake/conda/` or in the `--conda-prefix` folder. After deleting that
folder, they are built again on the next run (see [Conda environments](#conda-environments)).

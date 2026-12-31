# Troubleshooting

This page lists the messages that stop a FunFlux run or leave a result missing, with the cause of
each and what to change. It follows a run from start to end: the checks of the configuration
before any job starts, the failures of single steps while the workflow runs, and the stops
particular to a cluster.

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **dry run** | a Snakemake run with `-n`: FunFlux checks the configuration and the inputs, and Snakemake lists the jobs it plans without running any |
    | **rule** | one step of the workflow as Snakemake defines it, such as `select_contigs`; the console and the log files in `logs/` use its name |
    | **launch folder** | the folder Snakemake is started from, normally the FunFlux repository; relative paths are read from it, and `.snakemake/` is created there |
    | **lock** | the record, in `.snakemake/`, of the files a run in progress reads and writes; a killed run leaves it behind, and `--unlock` removes it |
    | **the screen** | the contamination and mitochondrion screen of the draft: BLAST against core_nt, BlobTools, the mitochondrion screen and the contig selector; in `contigs` mode only with `parameters.contigs.screen: true` |
    | **contig selector** | rule `select_contigs`, the last step of the screen: it keeps or removes each contig by genus, as `parameters.decontamination` says; the default, `off`, keeps every contig |
    | **annotation parameter table** | the tab-separated file named by `files.annotation_params`, one row per sample: name, species, a protein FASTA of related fungi and, optionally, an AUGUSTUS model |
    | **heavy step, long step, light step** | on a cluster, heavy steps ask the scheduler for `ram_gb` and `runtime_hours`, long steps for `runtime_hours` only, and light steps for neither |

## Where to look

What you see, and when it appears, tells you where the cause is and which part of this page to
read.

FunFlux's own lines start with `[FunFlux]`, and their form tells a stop from a warning, a note, a
routine summary or the end of a run that worked or was stopped:

| Line | What it means |
|---|---|
| `[FunFlux] ERROR <where>: ...` | FunFlux stops the run, and the line says why and what to change. Before any job starts, `<where>` is the setting to fix, for example `[FunFlux] ERROR parameters.busco.lineage: ...` (the rule `multiqc_partial` also stops here, while Snakemake plans the partial report). While the workflow runs, it is the rule, followed by the sample when the rule runs once per sample, for example `[FunFlux] ERROR filter_contigs SAMPLE1: ...`. At the end of a run in which a job failed, it is `run`, and the line lists every failed job with its log. One stop keeps its earlier wording, without `ERROR`: `[FunFlux] funannotate_db: <archive> does not match its checksum file ...` ([funannotate database](#funannotate-database)). |
| `[FunFlux] WARNING <rule> <sample>: ...` | The run goes on, but a step failed or was skipped, so one result is missing (for example the QUAST table of that sample), or a step found something to check. These lines are written to the step's log only. A few steps are the exception, and their warnings also appear on the console: `genemark_check` says that the GeneMark-ES licence key nears its end; `cut_mitochondria_to_one_copy` and `choose_mitochondrion` flag the mitochondrion to check by eye ([Flags](analysis/mitochondria.md#flags), [The flag](analysis/mitochondria.md#reassembly-flag)); `mitochondrial_genetic_code` says that the genetic code of the mitochondrion is only the default, or that its sources disagree, and still writes its table ([Messages](analysis/mitochondria.md#genetic-code-messages)); the steps of the second assembly of the mitochondrion say that Flye, Medaka or Polypolish failed on it ([When Flye or a polisher fails](analysis/mitochondria.md#reassembly-failures)); `open_mitochondrion_at_cox1` says that the search for `cox1` failed, so a circle keeps its beginning ([When a contig keeps its beginning](analysis/mitochondria.md#opening-not)); `annotate_mitochondrion` says that a tool of the annotation of the mitochondrial genome failed, so that part is missing from its tables and files ([Messages](analysis/mitochondria.md#annotation-messages)); `draw_mitochondrion_map` says why there is no map of it ([The map](analysis/mitochondria.md#annotation-map)); and `mitochondrion_reference_data` says that one of the 15 Pfam families of homing endonucleases, maturases and plasmid polymerases is missing from the funannotate database ([The reference data](analysis/mitochondria.md#annotation-reference-data)). |
| `[FunFlux] NOTE: ...`, or `[FunFlux] NOTE <rule> <sample>: ...` from a step (the rule alone for a step that runs once per run) | Something worth knowing. The run goes on. |
| `[FunFlux] <rule> <sample>: ...` | A routine one-line summary of a step that worked, for example the telomere unit it chose. At start-up, lines such as `[FunFlux] SAMPLE1: ont reads -> ...` say what FunFlux does with each sample. |
| `[FunFlux] RUN SUCCEEDED: ...` | Among the last lines of a run in which every job worked ([Whether a run succeeded](reference/running.md#whether-a-run-succeeded)). |
| `[FunFlux] RUN STOPPED: ...` | Among the last lines of a run that was stopped with Ctrl-C or a kill signal before any job had failed ([Whether a run succeeded](reference/running.md#whether-a-run-succeeded)). |

Where to look next depends on what you see:

| What you see | Where the cause is |
|---|---|
| A `[FunFlux] ERROR` line after the banner, and the run ends before Snakemake prints `Building DAG of jobs...` | A configuration check failed and nothing ran. The message names the key. See [Stops before any job runs](#stops-before-any-job-runs). |
| A `[FunFlux] ERROR <rule> ...` line after jobs have started, for example `[FunFlux] ERROR telomere_db: ...` | That step stopped the run on purpose. Look the rule up under [Failures while the workflow runs](#failures-while-the-workflow-runs). Its log is `logs/<rule>.log` or `logs/<rule>_{sample}.log`. |
| `Error in rule <rule>:` while the workflow runs | The block names the job's `log:`, the file that holds the tool's own messages. See [Failures while the workflow runs](#failures-while-the-workflow-runs). |
| `[FunFlux] RUN STOPPED: ...` among the last lines | The run was stopped with Ctrl-C or a kill signal, and no job had failed before. Start the same command again ([Resuming after an interruption](reference/running.md#resuming-after-an-interruption)). |
| `[FunFlux] ERROR run: ...` among the last lines | The run did not finish. The line lists every job that failed, with its log; look each rule up under [Failures while the workflow runs](#failures-while-the-workflow-runs). If it names no job, Snakemake was usually started with `--quiet`, and its log names neither a failed job nor, with `--quiet all`, a stop. On a cluster, Snakemake may also have failed to read the state of its jobs; the end of its own log then says so. `logs/run_outcome.tsv` keeps the same record ([Whether a run succeeded](reference/running.md#whether-a-run-succeeded)). |
| No `06.report/multiqc_report.html`, or only one from an earlier run, after a run in which a sample failed | The report waits for every sample. If other samples have every file it reads, the run's last lines include `[FunFlux] NOTE: there is no MultiQC report ...` (or `... is from an earlier run ...`), with the command that makes a report of them. See [When a sample fails](analysis/report.md#partial-report). |
| `Error: Directory cannot be locked.` or `The files below seem to be incomplete.` | A previous run was killed (both messages), or stopped with Ctrl-C while a job was writing its files (the second message). `Directory cannot be locked` has another cause: another run from the same launch folder would write the same files, or one of the two runs would write a file the other reads. Use `--unlock` only when no other Snakemake process runs from that folder. See [Resuming after an interruption](reference/running.md#resuming-after-an-interruption). |
| A finished run with an empty or missing result | Some messages, most `[FunFlux] WARNING` lines among them, go only to the logs and never stop the run. See [Messages that do not stop the run](#messages-that-do-not-stop-the-run). |
| A message from Slurm, a job killed for memory or time, `SSL certificate problem`, or a step that works on one computer but not on the cluster | See [On a cluster](#on-a-cluster). |

Four kinds of log are kept:

| Log of | Where |
|---|---|
| how each run ended | `<output_dir>/logs/run_outcome.tsv`, one row per run that ran jobs, with the failed jobs and their logs ([Output files](reference/output.md#run-outcome)) |
| every per-sample rule | `<output_dir>/logs/<rule>_{sample}.log` |
| the rules that run once for all samples | `<output_dir>/logs/`, without a sample name: `funannotate_db.log`, `normalize_funannotate_db.log`, `unite_db.log`, `unite_identified.log`, `antismash_db.log` or `antismash_db_local.log`, `tiberius_model.log`, `telomere_db.log`, `univec_illumina.log`, `busco_data.log` (a named BUSCO lineage), `download_phix.log`, `build_phix.log`, `install_signalp6.log`, `chroquetas_db.log`, `mitochondrion_reference_data.log`, `multiqc.log`, `multiqc_partial.log` (the partial report, made only on request) |
| Snakemake itself | `.snakemake/log/` in the launch folder, one file per run, named after its start time |

`--show-failed-logs` makes Snakemake print the log of every failed job at the end of the run.

An empty log alone does not mean that a step failed. Several steps, BLAST and antiSMASH among
them, write to their log only when something goes wrong; [Output files](reference/output.md#logs)
lists them.

## Stops before any job runs

FunFlux checks the whole configuration before any job starts, on every run and every dry run. A
failed check prints one `[FunFlux] ERROR` line and exits with status 1. Only the first failed check
is reported, so fix it and run `-n` again. Lines that start with `[FunFlux] NOTE:` do not stop the
run.

Placeholders in the messages below are in angle brackets. An empty cell means that the message
itself already says what is wrong or what to change.

### Configuration file and mode

These checks concern the configuration file itself and its `mode` key.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR --configfile: no configuration supplied. Pass one explicitly, e.g.:` | No `--configfile` on the command line. FunFlux has no default configuration. | Add `--configfile config/config_custom.yaml`. |
| `[FunFlux] ERROR mode: this configuration has no 'mode' key. ...` | A v1 configuration (FunFlux 1.x, FunFluxL, FunFluxL+), or an empty `mode:`. | Start from the v2 template. [Coming from v1](getting-started/from-v1.md) lists what moved. |
| `[FunFlux] ERROR mode: must be one of illumina | longread | hybrid | contigs (got: '<value>')` | Another word in `mode`. | Use one of the four. |

### Keys and values

These messages name a key that is missing, unknown or in the wrong block, or whose value has the
wrong form or is out of range.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR <block>: must be a block of 'key: value' lines.` | `input`, `directories`, `files`, `links`, `resources`, `parameters` or a block inside `parameters` holds a single value or a list. | Indent the keys under the block name. |
| `[FunFlux] ERROR <section>.<key>: required, but it is missing or empty in the config.` | A required entry is empty: `directories.output_dir`, `eggnog_db`, `funannotate_db`, `blast_db` (when the screen runs), `files.iprscan`, `files.annotation_params`, `links.funannotate_link`, `links.phix_link` (in `illumina` and `hybrid` mode). The template leaves them empty on purpose. | Fill it in. |
| `[FunFlux] ERROR <key>: expected true or false (got <value>).` | A yes/no key holds another word, or an empty value in quotes (`key: ""`). `parameters.contigs.screen` is checked in every mode, although only `contigs` mode uses it. | Write `true` or `false`, or leave the value out (`key:`) to get the default. |
| `[FunFlux] ERROR <key>: expected a whole number (got <value>).`, `... must be at least N (got M).`, `... must be at most N (got M).` | The value is not an integer, or it is out of range. | The allowed values are listed on [Configuration](reference/configuration.md). |
| `[FunFlux] ERROR <key>: expected a number (got <value>).`, `... must be above 0 (got X).`, `... must be at most N (got X).` | The same for decimal keys, for example `min_direct_blast_qcov: 150`. `nan` and `inf`, and YAML's `.nan` and `.inf`, count as not a number. | As above. |
| `[FunFlux] ERROR parameters.<block>: unsupported key(s): <keys>. Supported keys: <list>.` | A misspelled key inside a block of `parameters`. | Use a key from the list. |
| `[FunFlux] ERROR parameters.<key>: unknown setting (a typo?). Known settings: ...` | A misspelled key directly under `parameters`. | Use a name from the list. |
| `[FunFlux] ERROR parameters.<key>: this setting moved into the block named after your mode: ...` | `long_read_assembler`, `flye_input_mode`, `medaka_model`, `filtlong` or `hifiasm` at the top of `parameters`, as in FunFluxL. | Move it into `parameters.longread` or `parameters.hybrid`. `long_read_assembler` is now called `assembler`. |

!!! warning "A misspelled optional key outside `parameters` is ignored without a message"

    Only `parameters` and its blocks are checked for unknown keys. A misspelled optional key in
    `directories`, `files`, `links`, `input` or `resources` is ignored, and the default applies.
    For example, `antismash:` instead of `antismash_db:` in `directories` means that the antiSMASH
    database is downloaded, and `resources.thread:` means 24 threads.

### Input files and sample names

These checks look for the input files of the active mode and take the sample names from the file
names.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR input.<key>: required in mode <mode>, but it is missing or empty in the config.` | The key for the input folder of the active mode is missing or empty. | Set `input.contigs_dir`, `input.illumina_dir` or `input.longread_dir` or, in `hybrid` mode, the last two. |
| `[FunFlux] ERROR input.<key>: '<value>' is not an existing directory.` | Wrong path. A relative path is read from the launch folder, not from `output_dir`. | Use an absolute path. |
| `[FunFlux] ERROR input.<key>: no input files found. Expected names like <example>.` | No file follows the naming pattern. | Name the files as the mode expects: `{sample}.fasta` (or `.fa`, `.fna`) for assemblies, `{sample}_R1.fastq.gz` and `{sample}_R2.fastq.gz` for Illumina pairs, and `{sample}_ont.fastq.gz` or `{sample}_pacbio.fastq.gz` for long reads. |
| `[FunFlux] ERROR input.<key>: more than one file extension in this folder (<a>, <b>). ...` | Mixed extensions, or other files in the folder. In `contigs` mode every file whose name contains a dot is taken as a sample, so a `README.txt` gives `(fasta, txt)`. | Use one extension for all files of one kind. In `hybrid` mode the Illumina files and the long-read files may have different ones. Keep other files elsewhere. |
| `[FunFlux] ERROR input.<key>: file extension '<ext>' is not recognised (expected one of: ...).` | An extension FunFlux does not recognise, for example `.fas`. | Use `fasta`, `fa` or `fna` for assemblies, and `fastq`, `fq`, `fastq.gz` or `fq.gz` for reads. |
| `[FunFlux] ERROR input: sample name '<name>' contains characters that are not allowed (...). Rename the input files.` | The name holds a space or one of `* # @ % ^ / ! ? & : ; | < >`. A FASTA in a subfolder of `contigs_dir` becomes the sample `subfolder/name` and stops here. | Rename the files. Underscores and dots are allowed. Keep the input folder flat. |
| `[FunFlux] ERROR input.illumina_dir: sample '<name>' has an R1 file but no R2 mate: <path>` | The R2 file is missing or named differently. | Name the pair `{sample}_R1.<ext>` and `{sample}_R2.<ext>`. |
| `[FunFlux] ERROR input.longread_dir: sample '<name>' has both _ont and _pacbio files in <dir>. ...` | One sample has files of both long-read technologies. | Keep one long-read file per sample. |
| `[FunFlux] ERROR input: hybrid mode needs Illumina and long reads for every sample.` | Some samples have reads of one kind only. The message goes on with `No _ont or _pacbio file for:`, `No Illumina _R1 file for:` or both, each followed by the sample names. | Supply both kinds of reads, or run the sample in another batch. |

### Annotation parameter table

These messages concern the annotation parameter table, its rows and its columns.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR files.annotation_params: '<path>' not found.` | Wrong path in `files.annotation_params`. | |
| `[FunFlux] ERROR files.annotation_params: line N has K tab-separated columns; expected 3 or 4 (sample, species, proteins and, optionally, augustus_species).` | Spaces instead of tabs, or a missing or extra column. A species name with a space is still one column. | Separate the columns with tabs. |
| `[FunFlux] ERROR files.annotation_params: sample '<name>' names the AUGUSTUS model '<model>', which is not a trained species of the funannotate database at '<db>'. Did you mean '<model>'? Leave column 4 of the annotation table empty, or write '-', to train AUGUSTUS on this genome instead. ...` | Column 4 names a model that the database does not hold, for example through a typo, or with capitals where the folder name has none. The message appears at start-up when the database is already on disk. Otherwise rule `augustus_model_check` stops with the same text right after the database is unpacked, in a line that starts `[FunFlux] ERROR augustus_model_check <name>:`, which is also written to `logs/augustus_model_check_{sample}.log`. | Use one of the suggested names, which are the folder names in `<db>/trained_species/`, or leave column 4 empty to train AUGUSTUS on the genome. |
| `[FunFlux] ERROR files.annotation_params: sample '<name>' names the AUGUSTUS model '<model>', which is not a possible model name (letters, digits, '_', '-' and '.' only). ...` | Column 4 holds a path, a space or another character that no model name has. | Write the model's folder name only, or leave column 4 empty. |
| `[FunFlux] ERROR files.annotation_params: sample '<name>' appears more than once (line N).` | A duplicate row. | Keep one row per sample. |
| `[FunFlux] ERROR files.annotation_params: sample '<name>' has no row in '<path>'.` | Every sample of the batch needs a row. Rows for samples outside the batch are ignored. | Add the row. |
| `[FunFlux] ERROR files.annotation_params: protein file '<path>' of sample '<name>' does not exist.` (or `... is empty.`) | A relative path in the table is read from the launch folder. | Give an absolute path to a non-empty protein FASTA. |

A sample whose column 4 is empty can also stop later, during gene prediction, with
`Not enough gene models <N> to train Augustus`; see
[Other stops in the shared stages](#other-stops-in-the-shared-stages).

### Databases and links

These messages concern the reference databases and the download links of the configuration.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR directories.antismash_db: '<path>' is not a directory. ...` (or `... has no 'clusterblast'. ...`) | The key must name the antiSMASH databases folder itself, the one that holds `clusterblast/`, `pfam/` and the rest. | Point it there, or leave it empty to download the database. |
| `[FunFlux] ERROR directories.unite_db: '<path>' is not a directory. ...` (or `... has no 'unite_its_sintax.fasta'. ...`) | The folder must hold the UNITE SINTAX reference as an uncompressed `unite_its_sintax.fasta`. | Unpack or rename the file, or leave the key empty to download it. |
| `[FunFlux] ERROR links.unite_its_link: required, unless directories.unite_db names a local UNITE copy.` | Both are empty. | Set one of them. |
| `[FunFlux] ERROR links.funannotate_link: expected a Zenodo URL of the form https://zenodo.org/records/<id>/files/<archive>, got: <url>` | FunFlux finds the checksum file in the same Zenodo record, so the link must be a Zenodo record URL. | Use a Zenodo record URL, as the template does. |
| `[FunFlux] ERROR links.funannotate_link: cannot read a file name from the URL: <url>` | The URL ends without a file name. | As above. |
| `[FunFlux] ERROR links.telomere_db_link: required, but it is missing or empty in the config.` | The link to tidk's telomere repeat database is required in every mode. A configuration written before the contig summary existed lacks it. | Copy the line from `config/config.yaml`. |
| `[FunFlux] ERROR links.busco_data_link: must be a web address (https://...) or a folder on this computer, written file:///full/path/ ... (got: '<value>')` | A folder written without `file://` in front, or a space or another special character in the address. | Write the folder as `file:///data/busco_copy/`, with three slashes and no space in its path (see [BUSCO datasets from a folder of your own](getting-started/databases.md#busco-copy)). |
| `[FunFlux] ERROR links.busco_data_link: the folder <path> does not exist or does not hold file_versions.tsv, BUSCO's list of datasets. ...` | The path is wrong, or the folder was made without the list. | Correct the path, or add `file_versions.tsv` (see [BUSCO datasets from a folder of your own](getting-started/databases.md#busco-copy)). |
| `[FunFlux] ERROR parameters.prediction.busco_db: '<name>' is not in the funannotate database at '<db>'. Add it with FunFlux's funannotate conda environment activated ('Other BUSCO sets for gene prediction' in the documentation shows how to find it): funannotate setup -i busco -b <name> -d <db> -w` | The funannotate database ships only `dikarya`. This check needs the database on disk. On a run that downloads the database, the same message comes from `normalize_funannotate_db` right after the download (see [funannotate database](#funannotate-database)). | Run the command shown, in the activated environment (see [Other BUSCO sets for gene prediction](getting-started/databases.md#busco-sets)), or use `dikarya`. |
| `[FunFlux] ERROR parameters.prediction.busco_db: expected a plain dataset name such as dikarya (got: '<value>')` | The name holds characters other than letters, digits and underscores. | |
| `MissingInputException in rule blob_json ...`, in `hybrid` mode `blob_guide_json` (from Snakemake) | The screen runs, and `nodes.dmp` or `names.dmp` is missing from `directories.blast_db`. When the folder itself is missing, `[FunFlux] NOTE: directories.blast_db '<path>' does not exist on this machine; ...` comes first. | Correct the path, or unpack the NCBI taxonomy dump into that folder (see [Reference databases](getting-started/databases.md)). |

### The folder for temporary files (TMPDIR) { #tmpdir }

These messages concern the environment variable `TMPDIR`, which FunFlux checks only when it is
set. The rules and their reasons are explained under
[Temporary files and TMPDIR](getting-started/installation.md#tmpdir).

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR TMPDIR: '<path>' is <N> characters long, but gene prediction needs it to have at most 75: ...` | The full path of `TMPDIR` is longer than 75 characters. A relative `TMPDIR` is counted from the launch folder, and a letter with an accent counts as two. funannotate predict would stop with `AF_UNIX path too long`. | Point `TMPDIR` to a folder with a shorter path, or unset it (`unset TMPDIR`) to use `/tmp`. |
| `[FunFlux] ERROR TMPDIR: '<path>' does not exist, ...` | A typo, a folder not created yet, or a folder that exists only on another computer. | Create the folder, point `TMPDIR` to an existing one, or unset it. |
| `[FunFlux] ERROR TMPDIR: '<path>' is not a folder, ...` | `TMPDIR` names a file. | Point `TMPDIR` to a folder, or unset it. |
| `[FunFlux] ERROR TMPDIR: '<path>' is a folder you cannot write in, ...` | You lack write permission there, or its disk is read-only. | Point `TMPDIR` to a folder of your own, or unset it. |

### Screen, masking and BUSCO settings

These messages concern the settings of the screen, of repeat masking, of BUSCO and of the contig
summary.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.decontamination.mode: must be one of off | include | exclude (got: <value>)` | Another word. | Use one of the three. |
| `[FunFlux] ERROR parameters.decontamination.mode: 'auto' is not available in FunFlux. BLAST genus labels are unreliable for poorly sequenced fungi, so auto can remove most of the genome. Use off (the default), read contig_taxonomy_decisions.tsv, then exclude the contaminant genera or include the genera that BLAST assigned to the isolate's own contigs.` | `mode: auto`, which FunFlux 1.x, FunFluxL and FunFluxL+ had, is removed, for the reasons given on [Configuration](reference/configuration.md#decontamination). | Use `off`. To filter, use `exclude` or `include` as the message says. |
| `[FunFlux] ERROR parameters.mitochondria.mode: must be one of off | report | separate_confirmed (got: <value>)` | Another word, or `true` or `yes`, which YAML reads as true. An unquoted `off` is accepted. | Use one of the three. |
| `[FunFlux] ERROR parameters.mitochondria.genetic_code: must be auto or the number of an NCBI genetic code: 1-6, 9-16 or 21-33 (got: <value>)` | Another word, or a number that is not an NCBI genetic code (7, 8 and 17-20 are none, and the programs that translate refuse them). An unquoted `yes`, `no`, `on` or `off` fails too, because YAML reads it as true or false. | Write `auto`, or the number of the code (see [The genetic code](analysis/mitochondria.md#genetic-code)). |
| `[FunFlux] ERROR parameters.mitochondria.genetic_code: it sets code <N>, but parameters.amr.mito_genetic_code, the old name of the same setting, sets code <M>. Remove the amr key, or give both the same code.` | A configuration written for FunFlux 2.1.0 or older still has `mito_genetic_code` in its `amr` block, with another number. A mitochondrial genome has one code. | Decide which code is right, keep it in `parameters.mitochondria.genetic_code`, and remove `mito_genetic_code` from the `amr` block. |
| `[FunFlux] ERROR parameters.masking_method: must be tantan | repeatmodeler_repeatmasker (got: <value>)` | Another word. | Use one of the two. |
| `[FunFlux] ERROR parameters.busco.lineage: must be 'auto' or a BUSCO lineage name such as hypocreales_odb12 (got: <value>). ...` | A lineage name must end in `_odb` and a number. BUSCO's list of datasets ([how to print it](getting-started/databases.md#busco)) gives each name with its version after a dot, such as `hypocreales_odb12.2`, and the dot and the number after it are not part of the name. | Write `auto`, or a name such as `hypocreales_odb12`. |
| `[FunFlux] ERROR parameters.contig_summary.telomere_motif: must be auto (the unit is chosen from the data) or the telomere repeat unit of the species, 4 to 30 letters A, C, G and T, such as TTAGGG (got: <value>)` | A value that is neither `auto` nor a plain unit. It may hold a character other than A, C, G and T, for example an IUPAC code such as N, a bracket or a digit. It may also be shorter than 4 or longer than 30 letters. | Write `auto`, or the unit in plain letters. The known units are listed on [Contig summary](analysis/contig-summary.md#which-fungi-carry-which-repeat). |
| `[FunFlux] ERROR parameters.contig_summary.telomere_db_sha256: must be the SHA-256 checksum of the telomere database file, 64 hexadecimal characters (got: <value>)` | A shortened or mistyped checksum. | Copy the 64 characters from `config/config.yaml` or, for another version of the database, the ones `sha256sum` prints for that file (see [Telomere repeat database](getting-started/databases.md#telomere-db)). |
| `[FunFlux] ERROR parameters.decontamination.sample_overrides: sample '<sample>' has mode 'auto' in '<path>'. Mode auto is not available in FunFlux. BLAST genus labels are unreliable ...` (the rest as in the `auto` message above) | `auto` in the `mode` column of the override table. | Write `off`, `include`, `exclude` or nothing in that cell. |
| `[FunFlux] ERROR parameters.decontamination.sample_overrides: sample '<sample>' has mode '<mode>' in '<path>'; the mode column must be off, include, exclude or blank (blank keeps the run-wide mode).` | Another word in the `mode` column. Every row is checked, including the rows of samples outside the batch. | |
| `[FunFlux] ERROR parameters.decontamination.sample_overrides: sample '<sample>' has discard_no_hit '<value>' in '<path>'; the discard_no_hit column must be true or false (also yes/no, on/off, 1/0) or blank (blank keeps the run-wide setting).` | Another word in the `discard_no_hit` column of a sample of the batch. | |
| `[FunFlux] ERROR parameters.decontamination.<key>: '<path>' is not an existing file.` | `include_genera_by_sample`, `exclude_genera_file` or `sample_overrides` names a file that does not exist. A relative path is read from the launch folder. | Correct the path, or use an absolute one. |
| `[FunFlux] ERROR parameters.decontamination.<key>: '<path>' is not UTF-8 text. Save it again as plain text with UTF-8 encoding.` | The file has another encoding, for example a table that a spreadsheet program saved as UTF-16. | |
| `[FunFlux] ERROR parameters.decontamination.<key>: '<path>' must start with a tab-separated header line that has the columns sample and genus (missing: <columns>).` (`sample and mode` for `sample_overrides`) | The first line lacks a column name, or the columns are separated by spaces. | Start the table with the column names, separated by tabs. |
| `[FunFlux] ERROR parameters.decontamination: mode include keeps only the genera you name, but no genus is given for sample(s) <samples>. Name the genus in include_genera, in include_genera_by_sample (one row per sample) or in the include_genera column of sample_overrides.` | `include` is set, run-wide or in `sample_overrides`, for samples without a genus. | |

The two `decontamination.mode` messages can stop any run. The checks of the decontamination files
and of `include` without a genus run only when the screen runs, after the checks of the input
folder and of the annotation table.

### GeneMark-ES settings

These messages concern GeneMark-ES and its licence key.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.genemark.mode: must be auto | off (got: <value>)` | Another word. An empty value (`mode:` or `mode: ""`) means `auto`. | Write `auto` or `off`. |
| `[FunFlux] ERROR directories.genemark_dir: must be an absolute path when GeneMark is enabled.` | A relative path. | Use an absolute path. |
| `[FunFlux] ERROR directories.genemark_dir: '<dir>' has no executable gmes_petap.pl.` | Wrong folder, or the script lacks execute permission. | Point at the folder that holds `gmes_petap.pl`, or make it executable (`chmod u+x`). |
| `[FunFlux] ERROR directories.genemark_dir: GeneMark is enabled but there is no licence key at <home>/.gm_key. ...` | GeneMark-ES is on (`directories.genemark_dir` set, `genemark.mode: auto`), but the user running Snakemake has no `~/.gm_key`. | Install the key (see [Licensed and external tools](getting-started/external-tools.md)), or set `parameters.genemark.mode: off`. |

### Tiberius settings

These messages concern Tiberius, which is on by default, and the download of its model.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.tiberius.mode: must be on | off (got: <value>)` | Another word. An empty value means `on`. | Write `on` or `off`. |
| `[FunFlux] ERROR parameters.tiberius.model_sha256: expected the SHA-256 checksum of the model archive, 64 characters 0-9 and a-f (got: <value>)` | A shortened or mistyped checksum. | Copy the 64 characters `sha256sum` prints, or leave the key out for the default. |
| `[FunFlux] ERROR links.tiberius_model_link: required, but it is missing or empty in the config.` | Tiberius is on (the default) and the link is not in the configuration, for example in a configuration written before Tiberius was added. | Copy the line from `config/config.yaml`, or set `parameters.tiberius.mode: off`. |

### SignalP 6 settings

These messages concern SignalP 6 and the DTU archive it is installed from.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.signalp6.mode: must be off | fast | slow | slow-sequential (got: <value>)` | Another word. | Use one of the four. |
| `[FunFlux] ERROR files.signalp6_archive: required when parameters.signalp6.mode is not off.` | SignalP 6 is on without an archive. | Name the DTU archive, or set `mode: off`. |
| `[FunFlux] ERROR files.signalp6_archive: must be an absolute path to the official DTU archive.` | A relative path. | Use an absolute path. |
| `[FunFlux] ERROR files.signalp6_archive: '<path>' is not a readable file.` | Wrong path or permissions. | |
| `[FunFlux] ERROR parameters.signalp6.archive_sha256: must be empty or the SHA-256 checksum of the SignalP 6 archive, 64 hexadecimal characters, the first field that sha256sum <archive> prints (got: <value>)` | A shortened or mistyped checksum. It is checked with every `mode`, `off` included. | Copy the 64 characters that `sha256sum <archive>` prints, or leave the key empty. |

### AMR screen settings { #amr-screen-settings }

These messages concern the AMR screen (the resistance-mutation screen), which runs ChroQueTas
against the FungAMR database.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.amr.chroquetas: must be on | off (got: <value>)` | Another word. An empty value means `off`. | Write `on` or `off`. |
| `[FunFlux] ERROR parameters.amr.mito_genetic_code: must be auto or the number of an NCBI genetic code: 1-6, 9-16 or 21-33 (got: <value>)` | `mito_genetic_code`, the old name of `parameters.mitochondria.genetic_code`, holds another word or a number that is not an NCBI genetic code (7, 8 and 17-20 are none, and miniprot refuses them). An unquoted `yes`, `no`, `on` or `off` fails too, because YAML reads it as true or false. | Remove the key from the `amr` block, and set `parameters.mitochondria.genetic_code` instead (see [The genetic code](analysis/mitochondria.md#genetic-code)). |
| `[FunFlux] ERROR parameters.amr.chroquetas_script_sha256: must be the SHA-256 checksum of ChroQueTas.sh, 64 hexadecimal characters (got: <value>)` (or `chroquetas_db_sha256: must be the SHA-256 checksum of the FungAMR database archive, ...`) | A shortened or mistyped checksum. | Copy the 64 characters from `config/config.yaml`, or leave the key out for the default. |
| `[FunFlux] ERROR links.chroquetas_link: required, but it is missing or empty in the config.` | The AMR screen is on and the link is not in the configuration. | Copy the line from `config/config.yaml`, or set `parameters.amr.chroquetas: off`. |

### Read-based modes

These messages concern the read and assembly settings of the read-based modes. `<mode>` is
`longread` or `hybrid`, and each of these blocks is checked only in its own mode. `spades_kmers`
is checked in `illumina` and `hybrid` mode.

| Message | Cause | Fix |
|---|---|---|
| `[FunFlux] ERROR parameters.spades_kmers: expected auto, or whole numbers separated by commas (got: <value>).` | A word other than `auto`, or a list with another separator. | Write `auto`, or for example `"21,33,55,77,99,127"`. |
| `[FunFlux] ERROR parameters.spades_kmers: every k must be odd and below 128, and the list ascending (got: <value>).` | An even k, a k below 1 or above 127, a k given twice, or a list out of order. | |
| `[FunFlux] ERROR parameters.<mode>.assembler: must be hifiasm | flye (got: <value>)` | Another word. | |
| `[FunFlux] ERROR parameters.<mode>.flye_input_mode: 'pacbio-hifi' is not a value any more. ...` | PacBio HiFi reads are recognised from the file name. | Name the reads `{sample}_pacbio.fastq.gz` and set `flye_input_mode: auto`. |
| `[FunFlux] ERROR parameters.<mode>.flye_input_mode: must be auto | nano-raw | nano-hq (got: <value>)` | Another word. | |
| `[FunFlux] ERROR parameters.<mode>.filtlong.target_bases: must be empty or a size such as 1500000000 or 1.5g (got: <value>)` | | |
| `[FunFlux] ERROR parameters.<mode>.hifiasm.genome_size: must be empty or a size such as 40000000 or 40m (got: <value>)` | | |
| `[FunFlux] ERROR parameters.<mode>.hifiasm.telomere_motif: must be empty or a DNA/IUPAC motif (got: <value>)` | | |
| `[FunFlux] ERROR parameters.<mode>.ont_adapter: write detect, off, or the sequence to trim (20 to 200 bases of A, C, G and T; got: <value>)` | Another word, a sequence with other letters, or one shorter than 20 or longer than 200 bases. | Write `detect`, `off` or the sequence. |
| `[FunFlux] ERROR parameters.<mode>.ont_adapter: <sequence> is a short unit repeated end to end (a telomere repeat, for example), not an adapter. ...` | The sequence repeats a unit of 10 bp or less, as a telomere does. Trimming it would cut real genome from the read ends. | Write the adapter sequence, or `detect`. |

### Notes that announce a later failure

These NOTE lines do not stop the run. Each one warns of a problem that shows later, in a step or in
the result.

| Note | What follows |
|---|---|
| `[FunFlux] NOTE: directories.eggnog_db '<path>' does not exist on this machine; ...` | `eggnog_annotation` fails. |
| `[FunFlux] NOTE: files.iprscan '<path>' does not exist on this machine; ...` | `iprscan_annotation` fails. |
| `[FunFlux] NOTE: GeneMark-ES is enabled and needs a valid, unexpired licence key at <home>/.gm_key (a key is valid for one year from its download). ...` | An expired key stops the run at `genemark_check`, before gene prediction starts. So does a key that the compute nodes of a cluster do not see ([The GeneMark-ES key](reference/running.md#cluster-genemark)). |
| `[FunFlux] NOTE: sample name '<name>' is not a valid NCBI locus-tag prefix ...` | The run finishes, but the gene IDs cannot be submitted to GenBank as they are. A valid prefix is 3 to 12 letters or digits, starting with a letter. |

!!! warning "`directories.eggnog_db` and `files.iprscan` are only tested for existence"

    An eggNOG folder without the data, or an InterProScan installation that does not start,
    passes these checks and fails when its rule runs.

## Failures while the workflow runs

These messages come from single steps after the jobs have started. Each entry gives the message
and its cause, and most also say what to do. The step's log holds the tool's own messages. Most
steps that stop on purpose print their reason in a `[FunFlux] ERROR <rule> <sample>: ...` line, on
the console and in their log; a step that runs once for the whole run has no sample in that line.
The others stop with a message of their own, quoted below as it appears.

### GeneMark-ES licence

```text
[FunFlux] ERROR genemark_check <sample>: GeneMark-ES refused to run because of its licence key (<home>/.gm_key): '<GeneMark's line>'. The key is missing, damaged or expired (a key is valid for one year from its download), and gene prediction cannot use GeneMark-ES without a valid one. Download a new key from the GeneMark site and copy it to <home>/.gm_key (gunzip gm_key.gz, then cp gm_key ~/.gm_key), then run the same command again; or set parameters.genemark.mode: off. See <log>.
```

**Cause.** Rule `genemark_check` tested the licence key with `gmhmme3 -v`, or ran GeneMark-ES on a
slice of the masked genome, and GeneMark printed one of its licence messages (see
[The licence check before gene prediction](getting-started/external-tools.md#the-licence-check-before-gene-prediction)).
The quoted line says which:

| GeneMark's line | Meaning |
|---|---|
| `License key ".gm_key" not found.` | `gmhmme3` found no key file in the home folder of the account the job runs under, or could not read it. On a cluster, see [The GeneMark-ES key](reference/running.md#cluster-genemark) |
| `License key "<file>" has been altered.` | the key file is damaged |
| `Your license period has ended. ...` | the key has expired |

**Fix.** Download a new key from the GeneMark site and copy it to `~/.gm_key` of the user who runs
Snakemake. GeneMark's INSTALL file gives the two commands: `gunzip gm_key.gz`, then
`cp gm_key ~/.gm_key`. Then run the same Snakemake command again.

To run without GeneMark-ES, set `parameters.genemark.mode: off`. Gene prediction, and every step
after it, then runs again for the samples already predicted with GeneMark-ES.

```text
[FunFlux] ERROR genemark_check <sample>: GeneMark-ES stopped with the message '<GeneMark's line>'. This is the operating system's message for a security key that is missing, expired, revoked or rejected, not GeneMark's licence check: the system refused GeneMark-ES a file or a service, for example because the login ticket of a network drive has expired or an encrypted folder is locked. Gene prediction would stop the same way. Renew that access (log in again, or ask the administrators of the computer), then run the same command again; or set parameters.genemark.mode: off. See <log>.
```

**Cause.** The quoted line is `Key has expired`, `Key has been revoked`,
`Key was rejected by service` or `Required key not available`. These are the operating system's
standard messages for security keys, and GeneMark's own key check never prints them. The computer
refused GeneMark-ES a file or a service, for example because the login ticket (a Kerberos ticket)
that gives access to a network drive has expired, or because an encrypted folder is locked. Your
GeneMark-ES licence key may still be valid.

**Fix.** Renew that access, for example by logging in again, or ask the administrators of the
computer. Then run the same Snakemake command again.

```text
[FunFlux] ERROR genemark_check <sample>: GeneMark-ES could not start from <dir>: the Perl named in the first line of gmes_petap.pl (GeneMark ships it as /usr/bin/perl, the computer's own) is missing or lacks a Perl module GeneMark needs. funannotate starts GeneMark the same way, so its gene prediction would fail too. Fix it once, in that folder: perl change_path_in_perl_scripts.pl '/usr/bin/env perl' (GeneMark's scripts then use the Perl of FunFlux's funannotate environment, which has the modules), or install the missing modules into that Perl, or set parameters.genemark.mode: off. See <log>.
```

**Cause.** The test output contained `Can't locate`, which means a missing Perl module, or
`bad interpreter`, which means that the Perl named in the script's first line does not exist. The
check starts `gmes_petap.pl` the way funannotate predict does, so the first line of the script
chooses the Perl. GeneMark ships it as `#!/usr/bin/perl`, which often lacks GeneMark's modules. On
a cluster, the compute nodes can have another `/usr/bin/perl` than the login node.

**Fix.** Run `perl change_path_in_perl_scripts.pl "/usr/bin/env perl"` once in the GeneMark
folder. The scripts then use the Perl of the funannotate environment, which holds the modules.

```text
[FunFlux] ERROR genemark_check <sample>: GeneMark-ES could not start from <dir> (a program or a file is missing). See <log>.
```

**Cause.** The test output contained `command not found` or `No such file`.
`logs/genemark_check_{sample}.log` holds GeneMark's output and names what is missing.

Any other failure on the test slice, for example too little sequence to train on, is logged and
the run continues.

### SignalP 6

```text
[FunFlux] ERROR signalp6_annotation <sample>: the SignalP 6 installation in this output folder is missing or incomplete (<what is wrong>). Delete the file <output_dir>/00.resources/signalp6/installation.json and run the workflow again, so that install_signalp6 installs SignalP 6 again from your archive.
```

**Cause.** SignalP 6 is installed into the output folder, in `00.resources/signalp6/package/`, and
`installation.json` is the record of that installation. The text in brackets names what is wrong:

| In brackets | Typical cause |
|---|---|
| `<package folder> holds no SignalP package` | `00.resources/signalp6/package/` was removed, for example before the output folder was shared, or by `clean_funflux_output.sh` |
| `the model folder <folder> is missing` | part of the package folder was removed |
| `<output_dir>/00.resources/signalp6/installation.json cannot be read; ...` | `installation.json` was changed or cut short |
| `Python could not load SignalP from <package folder>; ...` | SignalP 6 does not load with the Python and PyTorch of the signalp6 environment; Python's error message is in the log of the job |

The record still keeps `install_signalp6` from running again.

**Fix.** Delete `00.resources/signalp6/installation.json` and run again. SignalP 6 is installed
again from your archive, and SignalP 6 and funannotate annotate then run again for every sample of
the run.

```text
[FunFlux] ERROR signalp6_annotation <sample>: Python loaded SignalP from <file> instead of from <output_dir>/00.resources/signalp6/package, because a folder or file named signalp in the folder FunFlux was started from (<folder>) is found first. Start FunFlux from another folder.
```

**Cause.** Python looks for a package in the folder it was started in before it looks in
`00.resources/signalp6/package/`, so a folder or file named `signalp` in the launch folder is
loaded instead of the SignalP 6 of the output folder.

**Fix.** Start FunFlux from another folder, or move the folder or file named `signalp` elsewhere.

When the installation itself fails, `install_signalp6` stops with
`SignalP 6 installation failed: ...` in `logs/install_signalp6.log`. The rest of the message names
the cause:

| The message continues with | Cause and fix |
|---|---|
| `the supplied archive does not contain the '<mode>' model (...). Download the DTU archive for the selected mode.` | The archive holds the model of another mode. A fast archive such as `signalp-6.0i.fast.tar.gz` works only with `mode: fast`. Get the archive for the mode, or change the mode. |
| `configured archive_sha256 does not match the supplied archive (expected ..., observed ...)` | `files.signalp6_archive` names another file than the one the checksum was taken from. Check the path, or update `parameters.signalp6.archive_sha256` with what `sha256sum <archive>` prints. |
| `expected exactly one SignalP Python package ...`, `archive member has an unsafe path: ...`, `archive contains an unsupported link or special file: ...` | The file is not the archive as DTU distributes it. Use the downloaded file unchanged. |
| `Python could not run SignalP 6 from <package folder> (its error message is printed above)` | SignalP 6 does not load or run with the Python and PyTorch of the signalp6 environment. Python's error message is above this line in the same log. Use the downloaded archive unchanged. |
| `Python loaded SignalP 6 from <file> instead of from <package folder>: a folder or file named signalp in the folder FunFlux was started from (<folder>) is found first. ...` | Start FunFlux from another folder, or move the folder or file named `signalp` elsewhere. |

### InterProScan

A failed InterProScan job is started once more before the run stops, and
`logs/iprscan_annotation_{sample}.log` keeps the last attempt only.

InterProScan is a Java program, and the memory it may use, its heap, is the `-Xmx` value on the
`java` line at the end of `interproscan.sh` in your InterProScan installation. FunFlux does not
change it, and `resources.ram_gb` does not reach it. If `logs/iprscan_annotation_{sample}.log`
shows `java.lang.OutOfMemoryError`, raise `-Xmx` there. Keep it below the memory the machine can
spare while eggNOG-mapper, antiSMASH and SignalP 6 run beside InterProScan.

After InterProScan ends, the rule checks that `iprscan/interproscan_out.xml` is complete and is an
InterProScan result, and stops otherwise:

```text
InterProScan XML validation failed for <path>: <reason>
```

**Cause.** InterProScan exited without an error but left a file that does not parse, or that is
not an InterProScan result. Its own messages are above this line in the same log. A full disk is
one cause to rule out, as the XML can be a few GB.

**Fix.** Run again. The rule deletes the old XML before it starts, so a stale file is never taken
for a new result.

`Could not find a *.proteins.fa file in <dir>/predict_results or update_results.` means that
funannotate predict wrote no protein file. Its messages are in
`logs/funannotate_prediction_{sample}.log`.

### Tiberius

Rule `tiberius_model` downloads the Tiberius model, and `tiberius_prediction` runs Tiberius on
each sample.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR tiberius_model: the file downloaded from <link> does not match parameters.tiberius.model_sha256, so it was NOT unpacked ...` | `tiberius_model.log` | The download was cut short, or the authors replaced the model at the same address. Run again for a fresh download. If the checksum still differs, the model has changed, so check it and put its checksum into `parameters.tiberius.model_sha256`, or set `parameters.tiberius.mode: off` (see [Tiberius model](getting-started/databases.md#tiberius-model)). |
| `curl: (6) Could not resolve host` or another `curl` error | `tiberius_model.log` | No network access to `bioinf.uni-greifswald.de` (see [Network access](getting-started/installation.md#network)). |
| the job ends with `Killed`, or Snakemake reports that `tiberius_prediction` was terminated without a Python error | `tiberius_prediction_{sample}.log` | The job ran out of memory, as Tiberius needs about 16 GB. Free memory, run fewer jobs at once, or set `parameters.tiberius.mode: off`. |

### Telomere repeat database and tidk

Rule `telomere_db` downloads tidk's telomere repeat database, and `telomere_units` reads it when it
chooses the telomere unit of each sample.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR telomere_db: the file downloaded from <link> does not match parameters.contig_summary.telomere_db_sha256, so it was NOT used ...` | `telomere_db.log` | The download was cut short, or the link and the checksum do not belong together. The template address names one commit of the database repository, so the file behind it does not change. The download is kept as `00.resources/telomeres/telo_database_v2.tsv.failed`. Run again for a fresh download. To accept a file you have looked at, put its checksum, which `sha256sum <file>` prints, into `parameters.contig_summary.telomere_db_sha256`. For another version of the database, set the link and its checksum together (see [Telomere repeat database](getting-started/databases.md#telomere-db)). |
| `curl: (6) Could not resolve host` or another `curl` error | `telomere_db.log` | No network access to `raw.githubusercontent.com` (see [Network access](getting-started/installation.md#network)). |
| `[FunFlux] ERROR telomere_units <sample>: ...` | `telomere_units_{sample}.log` | The script stopped on a missing input, a malformed database file or a tidk failure, and tidk's own message follows. A database file that does not parse means that the file at the link has changed. Delete `00.resources/telomeres/telo_database_v2.tsv` and run again, and the checksum then says whether it is still the expected file. |

### UniVec and the adapter screen

Rule `univec_illumina` downloads NCBI's UniVec for the contig adapter screen; rules `blast_adapters`
and `screen_adapters` run the screen for every sample.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR univec_illumina: the file downloaded from <link> does not match parameters.contig_summary.univec_sha256, so it was NOT used ...` | `univec_illumina.log` | The download was cut short, or the link and the checksum do not belong together. The download is kept as `00.resources/adapters/univec_illumina.fasta.download.failed`. Run again for a fresh download, or set the link and its checksum together (see [UniVec](getting-started/databases.md#univec)). |
| `curl: (6) Could not resolve host` or another `curl` error | `univec_illumina.log` | No network access to `ftp.ncbi.nlm.nih.gov` (see [Network access](getting-started/installation.md#network)). |

### ChroQueTas (AMR screen)

With the AMR screen on, rule `chroquetas_db` downloads ChroQueTas and the FungAMR database, and
`amr_chroquetas` runs for each sample.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR chroquetas_db: the file downloaded from <link> does not match parameters.amr.chroquetas_script_sha256, so it was NOT used ...` (or `... parameters.amr.chroquetas_db_sha256, so it was NOT unpacked ...`) | `chroquetas_db.log` | The download was cut short, or the link and the checksums do not belong together. The template address names one commit, so the files behind it do not change. The download is kept as `00.resources/chroquetas/ChroQueTas.sh.failed` or `db-v20250811.tgz.failed`. Run again for a fresh download. For another version of ChroQueTas, set the link and both checksums together (see [ChroQueTas and the FungAMR database](getting-started/databases.md#chroquetas)). |
| `[FunFlux] ERROR chroquetas_db: the database archive from <link> holds no species folder ...` | `chroquetas_db.log` | The link names a commit whose `FungAMR_db/db-v20250811.tgz` is not the database ChroQueTas expects. Use the template link. |
| `curl: (6) Could not resolve host` or another `curl` error | `chroquetas_db.log` | No network access to `raw.githubusercontent.com` (see [Network access](getting-started/installation.md#network)). |
| `[FunFlux] ERROR amr_chroquetas <sample>: ...` | `amr_chroquetas_{sample}.log` | The script stopped on a missing input file, a database folder without species folders, a genetic code table (`mitochondria/mitochondrial_genetic_code.tsv`) that is not the one-row table of rule `mitochondrial_genetic_code`, or a position list of the database (`<target>.txt`) that does not look like the one of ChroQueTas 1.0.1. It also stops on a path with a space, or when a ChroQueTas run left neither its summary file nor the message that no target could be extracted. The last 20 lines of ChroQueTas's log follow the message. A position list unlike that of ChroQueTas 1.0.1 means another version of the database, so use the template link and checksums. ChroQueTas cannot handle a path with a space, so move the output folder to a path without spaces. ChroQueTas also takes `bash`, `grep -P` and other shell commands from the machine, so check them as shown under [Commands outside the conda environments](getting-started/installation.md#host-commands). |

### MITOS2 reference data (mitochondrion annotation)

With the screen on, rule `mitochondrion_reference_data` downloads MITOS2's reference data for the
annotation of the mitochondrial genome and copies 15 Pfam families from the funannotate database;
`open_mitochondrion_at_cox1` and `annotate_mitochondrion` then run for each sample. Without these
data a run gets no `contigs_mitochondrial.fasta`, no annotation of it and, with the AMR screen on, no
resistance table, and so no report either.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR mitochondrion_reference_data: the file downloaded from <link> does not match parameters.mitochondria.reference_data_sha256, so it was NOT used ...` | `mitochondrion_reference_data.log` | The download was cut short, or the link serves other data, such as an error page. The checksum is that of MITOS2's refseq89f archive, a Zenodo record whose files never change, so it stays as it is. The download is kept as `00.resources/mitochondrion/refseq89f.download.tar.bz2.failed`, only for you to look at: FunFlux never uses it. Run again for a fresh download. If it fails the same way, look at the kept file (`head` shows whether it is a web page) and at `links.mitos2_refdata_link` (see [MITOS2 reference data](getting-started/databases.md#mitos2-refdata)). |
| `[FunFlux] ERROR mitochondrion_reference_data: the archive has no file <name>; is it MITOS2's refseq89f?` (or `... the archive holds no <gene> protein`, `... is not an Infernal model`) | `mitochondrion_reference_data.log` | The link and its checksum name an archive other than MITOS2's set refseq89f, whose files FunFlux reads by name. Use the template link and checksum. |
| `[FunFlux] ERROR mitochondrion_reference_data: none of the Pfam families of .../orf_families.txt could be fetched from <db>/Pfam-A.hmm ...`, after 15 WARNING lines, one per family | `mitochondrion_reference_data.log` | The funannotate database in `directories.funannotate_db` lacks its Pfam file, `Pfam-A.hmm`, or the file is damaged; hmmfetch's messages are in the log. A database that rule `funannotate_db` downloaded has the file: if it is missing, follow the rows of [funannotate database](#funannotate-database) below. |
| `curl: (22) The requested URL returned error: 403` | `mitochondrion_reference_data.log` | Zenodo refused the download (403 means "forbidden"), as it sometimes does for a while, for some network addresses or download programs. Try again later. If the refusal persists, download `refseq89f.tar.bz2` from the [Zenodo record](https://doi.org/10.5281/zenodo.4284483) with a web browser or `wget`, and point `links.mitos2_refdata_link` at the copy: `file:///full/path/to/refseq89f.tar.bz2`, with three slashes and any space in the path written `%20`. The checksum stays as it is. |
| `curl: (6) Could not resolve host` or another `curl` error | `mitochondrion_reference_data.log` | No network access to `zenodo.org` (see [Network access](getting-started/installation.md#network)). The data are needed once per output folder, wherever the screen runs. Run `snakemake download_all` with the same configuration on a computer with internet that sees the same output folder, on a cluster the login node ([Preparation, on a computer with internet](reference/running.md#cluster-preparation)), and then the run itself. Or copy `refseq89f.tar.bz2` onto the computer and point `links.mitos2_refdata_link` at it, as in the row above. With such a `file://` link, `curl: (3) URL rejected` means that the link is not written right (it needs three slashes after `file:`, the full path, and `%20` for each space), and `curl: (37) Could not open file` that there is no file at that path that you may read: check the path, and the permissions of the file and of the folders above it. |

### funannotate database

Rule `funannotate_db` downloads the funannotate database and unpacks it into
`directories.funannotate_db`, and `normalize_funannotate_db` repairs the paths stored in it and
checks that it holds the BUSCO set named by `parameters.prediction.busco_db`.

| Message | Log | Cause and fix |
|---|---|---|
| `[FunFlux] funannotate_db: <archive> does not match its checksum file <sha256>, so it was NOT unpacked ...` | `funannotate_db.log` | The download was cut short or damaged. Delete both files from `directories.funannotate_db` and run again. Both are then downloaded afresh. |
| `curl: (22) The requested URL returned error: 403` | `funannotate_db.log` | Zenodo refused the download (403 means "forbidden"). Zenodo blocks some network addresses and some download programs for a while, for example the `curl` of Ubuntu 22.04 in November 2026. Try again later. If the refusal persists, download the database by hand with `wget` and unpack it into `directories.funannotate_db`, as described under [Downloading it by hand](getting-started/databases.md#downloading-it-by-hand), or point `directories.funannotate_db` at a copy you already have; then run again. If neither works, write to Zenodo's support (support@zenodo.org). |
| `curl: (6) Could not resolve host` or another `curl` error | `funannotate_db.log` | No network access to `zenodo.org` (see [Network access](getting-started/installation.md#network)). Download the funannotate database by hand on a machine with network access and unpack it into `directories.funannotate_db`, as described under [Downloading it by hand](getting-started/databases.md#downloading-it-by-hand). Then run again. A folder that holds `funannotate-db-info.txt` is not downloaded again. |
| `ERROR: Funannotate trained-species directory is missing: ...`, `ERROR: Funannotate database index is missing: ...` | `normalize_funannotate_db.log` | `directories.funannotate_db` does not hold a complete, unpacked funannotate database. Point it at the folder that holds `trained_species/` and `funannotate-db-info.txt`. If the path is right but the database is incomplete, delete `funannotate-db-info.txt` and run again, as in the next row. |
| `ERROR: Trained-species asset is missing after extraction: ...`, `ERROR: Database asset is missing after extraction for archived path: ...` | `normalize_funannotate_db.log` | The unpacked database lacks files. Delete `funannotate-db-info.txt` from the database folder and run again. The archive kept there is then checked against its checksum and unpacked again, without a new download. |
| `ERROR: [Errno 13] Permission denied: ...` | `normalize_funannotate_db.log` | The database folder is read-only and its stored paths still need repair. Make it writable for one run. Once the paths are right, this step only reads it. |
| `[FunFlux] ERROR normalize_funannotate_db: parameters.prediction.busco_db '<name>' is not in the funannotate database at '<db>'. Add it with FunFlux's funannotate conda environment activated ('Other BUSCO sets for gene prediction' in the documentation shows how to find it): funannotate setup -i busco -b <name> -d <db> -w` | `normalize_funannotate_db.log`, and on the screen | The run has just downloaded the database, and it lacks the BUSCO set that `busco_db` names: the database ships only `dikarya`. With the database already on disk, the same message stops the run before any job starts (see [Databases and links](#databases-and-links)). This check comes right after the download, before any step that uses the database. Run the command shown, in the activated environment (see [Other BUSCO sets for gene prediction](getting-started/databases.md#busco-sets)), or use `dikarya`, and run again. |

!!! warning "Two runs repairing one funannotate database at once can damage it"

    Two runs repairing one database at the same time, or one database reached under two different
    paths, cause damage or repeated work. See
    [Reference databases](getting-started/databases.md#what-the-workflow-does).

### BUSCO downloads

BUSCO fetches its lineage data from the address in `links.busco_data_link`. When it does so depends
on `parameters.busco.lineage`: with `auto`, every BUSCO job needs network access, while a named
lineage needs it once, on the computer that runs Snakemake (see
[BUSCO on compute nodes without internet](reference/running.md#cluster-busco)). With
[a folder of your own](getting-started/databases.md#busco-copy), neither needs it.

| Setting | Download | Without network access |
|---|---|---|
| `auto`, the default | every BUSCO job downloads the datasets for its sample into `02.assembly/{sample}/eval/busco/busco_tmp/`, which is deleted when the job ends, and samples do not share the download. A hypocrealean fungus fetches `eukaryota_odb12` (29.1 MB), six placement files (8.3 MB) and `hypocreales_odb12` (274.6 MB) | the BUSCO job fails and the run stops, but `--keep-going` lets the other jobs finish. BUSCO's messages are in `logs/completeness_{sample}.log` |
| a lineage, such as `hypocreales_odb12` | rule `busco_data` downloads it once per output folder into `00.resources/busco/`, on the computer that runs Snakemake, and every BUSCO job reads it offline | `busco_data` fails, and its messages are in `logs/busco_data.log`. The BUSCO jobs themselves need no network |

Look for these messages at the end of the log, which is `busco_data.log` with a named lineage and
`completeness_{sample}.log` with `auto`:

| Message | Cause and fix |
|---|---|
| `[FunFlux] ERROR busco_data: BUSCO did not download the lineage <lineage> (details in <log>). Check parameters.busco.lineage against the names in <folder>/file_versions.tsv, the list of datasets that BUSCO has just downloaded, or set it to auto.` | A name that is not in BUSCO's list. The line above it says `<lineage> is not a recognized option`. Correct the name; the first column of that file holds all names. |
| `Cannot reach https://busco-data2.ezlab.org/v5/data/file_versions.tsv` | Neither the address in `links.busco_data_link` (by default `busco-data.s3.amazonaws.com`) nor the BUSCO team's server in Geneva answered. Check that the computer that ran the job has network access, and start the run again later. Or give another address, which can also be [a folder of your own](getting-started/databases.md#busco-copy). With `auto` on a cluster, that folder must be on storage that the compute nodes see. |
| `File download unsuccessful. Check the download url or consider running in offline mode` | BUSCO read its list of datasets, but not the file that the lines above name. In a folder of your own, that file is missing. |

BUSCO tries each address three times. When the first one does not answer, the log says
`Cannot reach <address>. Retrying with backup url https://busco-data2.ezlab.org/v5/data/`, and BUSCO
turns to its server in Geneva: with `auto` for all files, with a named lineage only for the list, so
that rule `busco_data` still stops. Without any network it gives up after about four minutes. When the
requests get no answer at all, from a silent server or a firewall that drops them, it waits about a
quarter of an hour before it gives up.

When BUSCO publishes a newer dataset, a run with `auto` uses it, and its completeness figures can
differ from an earlier run of the same genome. A named lineage stays at the release in
`00.resources/busco/` for every later run into the same output folder.

### Medaka model

These messages apply to ONT samples in `longread` and `hybrid` mode. Rule `check_medaka_model`
checks the Medaka model before the assembler starts. When the check fails, it prints its log, with
the table of available models, to the console as well.

```text
ERROR: Medaka could not infer a model from the reads: their FASTQ headers carry no basecaller tag, or one this Medaka version does not recognise. Set parameters.<mode>.medaka_model to one of the consensus models below (pick by your flowcell / device / accuracy), or to FALSE to skip Medaka.
```

```text
ERROR: Configured medaka_model '<model>' is not available in this Medaka version.
```

**Fix.** Use one of these settings:

| To | Set |
|---|---|
| name the model | `parameters.<mode>.medaka_model`, for example `parameters.longread.medaka_model: r1041_e82_400bps_sup_v4.3.0` |
| skip Medaka | `parameters.<mode>.medaka_model: false` |
| fall back to the inferred model when a named one is not available | `parameters.<mode>.medaka_model_fallback_auto: true` |

```text
ERROR: Medaka model '<model>' exists, but its weights are not stored on this computer and could not be downloaded (Medaka downloads them from GitHub). ...
```

**Cause.** The check downloads the weights of a model Medaka does not ship, so that polishing
needs no network, and it runs on the computer that runs Snakemake.

**Fix.** Start Snakemake on a computer with internet, which on a cluster is the login node.
Otherwise name a model whose weights come with Medaka 2.2.2, `r1041_e82_400bps_hac_v6.0.0` or
`r1041_e82_400bps_sup_v5.2.0`, or set `parameters.<mode>.medaka_model: false`.

[The Medaka model](methods/medaka-model.md#what-can-fail) describes the other messages of the
check, what `auto` needs in the read headers and how to look at them.

### Other stops in the shared stages

The steps below run in more than one mode, and each can stop the run. Where a row mentions the
log, it is the log of the rule in the Rule column.

| Message | Rule | Cause and fix |
|---|---|---|
| `[FunFlux] ERROR filter_contigs <sample>: no contig is left (kept 0 of M records). ...` | `filter_contigs` | In `contigs` mode, the FASTA is empty, or its headers are SPAdes-style and no contig reaches 500 bp and 2x coverage. The log says which filter ran. In `illumina` and `hybrid` mode, no SPAdes contig reached 500 bp and 2x coverage, so check `spades/spades.log` and the reads. |
| `[FunFlux] ERROR filter_contigs <sample>: N record(s) have no contig name: the header has a space or a tab right after '>', or nothing after it (the first is on line L of <FASTA>). ...` | `filter_contigs` | `contigs` mode only. Every later step uses the first word of a header as the contig name, and it must follow `>` directly: `> contig_1` has none. The log lists every such header with its line number. Write each name right after `>`; for headers like `> contig_1`, removing the blanks after `>` is enough, for example with `sed 's/^>[[:space:]]*/>/' S1.fasta > S1_fixed.fasta`. A header that holds only `>` needs a name. See [The contig filter](modes/contigs.md#the-contig-filter). |
| `[FunFlux] ERROR filter_contigs <sample>: N contig name(s) occur more than once in the input FASTA, counting only the first word of each header (first of them: <names>). ...` | `filter_contigs` | `contigs` mode only. Two or more records share their first word, which every later step uses as the contig name: headers that differ only after the first space, such as `>contig_1 chromosome` and `>contig_1 plasmid`, or a file that holds the same record twice. The log lists every repeated name. Remove a record that is there twice, and give the others names of their own, for example with `seqkit rename`, which adds `_2`, `_3`, ... to a repeated first word. See [The contig filter](modes/contigs.md#the-contig-filter). |
| `[FunFlux] ERROR long_read_consensus <sample>: Medaka failed with model '<model>' ...` | `long_read_consensus` | Medaka itself failed, for example for lack of memory or on a damaged read file, after the model had passed `check_medaka_model`. Medaka's messages are in the same log. `parameters.<mode>.medaka_model: false` runs without polishing. |
| `[FunFlux] ERROR long_read_assembly <sample>: hifiasm assembled no contig, so there is no draft genome to screen and annotate. ...` (with Flye: `... Flye assembled no contig, ...`) | `long_read_assembly` | The assembler built nothing from the filtered reads. hifiasm then ends normally with an empty graph; Flye stops with its own error, `No disjointigs were assembled` or `No contigs were assembled`, just above the message in the log. The usual causes are too few reads, or reads too short or too noisy to overlap; with Flye, also reads several hundred times deeper than the genome size. Compare the NanoPlot reports of the raw and the filtered reads, in `01.reads/{sample}/long/raw_qc/` and `filtered_qc/`, if their steps have run (with `--keep-going` they run despite the stop): few raw reads point to the sequencing, few filtered reads to `parameters.<mode>.filtlong`. Cap very deep reads with `filtlong.target_bases` at about 100 times the genome size ([Flye](modes/longread.md#flye)). With Flye and ONT reads, also check `flye_input_mode`. |
| `No contigs were kept for sample '<sample>' with mode '<mode>'. ...` | `select_contigs` | The decontamination policy removed every contig, for example `include` with a genus that BLAST never assigned. Snakemake deletes the outputs of the failed job, the decision table included. `contaminants/bestscore.blob.blobDB.table.txt` still shows the genus of every contig, and `--keep-incomplete` keeps the failed job's files. See [Decontamination](analysis/decontamination.md). |
| `Mode 'include' requires at least one genus.` | `select_contigs` | `decontamination.mode: include` is set without a genus for the sample. The dry run stops on this first, with `[FunFlux] ERROR parameters.decontamination: mode include keeps only the genera you name, ...` (above), so the rule meets it only when a table was changed after the run started. |
| `ERROR: Mitochondrial split would leave an empty nuclear assembly.` | `separate_mitochondria` | Every contig was confirmed mitochondrial, for example in a FASTA that holds only a mitogenome. Run it without the screen, or with `mitochondria.mode: report`. |
| `[FunFlux] ERROR cut_mitochondria_to_one_copy <sample>: ...` | `cut_mitochondria_to_one_copy` | The cut of the mitochondrial contigs to one copy stopped on an input it could not use, and the message names the file and the reason: a file that cannot be read, a BLAST line with fewer than 9 columns or with text where a number belongs, a screen table without its columns, or a BLAST table that names a contig missing from `mitochondria/contigs_mitochondrial_uncut.fasta`. These files come from the steps just before it, so the usual cause is a full disk or a file changed by hand: free space, or delete the changed file so that its step runs again, and run again. A message that ends with `This is a fault in mito_copies.py; please report it.` is a fault in FunFlux itself: report it with the log. |
| `[FunFlux] ERROR mitochondrial_genetic_code <sample>: ...` | `mitochondrial_genetic_code` | The look-up of the genetic code stopped on an input it could not use, and the message names the file and the reason: a screen table without its columns, or with a length that is not a whole number, or a taxonomy file that cannot be read. The screen table comes from the step before it, so the usual cause is a full disk or a file changed by hand: free space, or delete the changed file so that its step runs again, and run again. A damaged `nodes.dmp` or `names.dmp` needs a fresh copy from `taxdump.tar.gz` ([NCBI core_nt and taxonomy files](getting-started/databases.md#core-nt)). |
| `[FunFlux] ERROR choose_mitochondrion <sample>: ...` | `choose_mitochondrion` | `longread` and `hybrid` only. The choice between the second assembly of the mitochondrion and the cut stopped on an input it could not use, and the message names the file and the reason: a file that cannot be read, a BLAST line with fewer than 9 columns or with text where a number belongs, a copy table or Flye's `assembly_info.txt` without its columns, a copy table and a cut FASTA file that name different contigs, or a BLAST table that names a contig in neither the second assembly nor the cut. These files come from the steps just before it, so the usual cause is a full disk or a file changed by hand: free space, or delete the changed file so that its step runs again, and run again. |
| `[FunFlux] ERROR open_mitochondrion_at_cox1 <sample>: ...` | `open_mitochondrion_at_cox1` | The opening of the mitochondrial genome at `cox1` stopped on an input it could not use, and the message names the file and the reason: a table without the columns it reads, a genetic code table without a code, or a file of reference proteins without `cox1`. These files come from the steps just before it, so the usual cause is a full disk or a file changed by hand: free space, or delete the changed file so that its step runs again, and run again. |
| `[FunFlux] ERROR annotate_mitochondrion <sample>: <file>: <problem>` | `annotate_mitochondrion` | The annotation of the mitochondrial genome stopped on an input it could not use, and the message names the file and the reason: a table without the columns it reads (for example `mitochondria/mitochondrial_copies.tsv`), a genetic code table without a code, a depth table that is not that of samtools coverage, or a FASTA file that names a contig twice. These files come from the steps just before it, so the usual cause is a full disk or a file changed by hand: free space, or delete the changed file so that its step runs again, and run again. A tool of the annotation that fails does not stop the run (see [Messages that do not stop the run](#messages-that-do-not-stop-the-run)). |
| `[FunFlux] ERROR its_windows <sample>: ITSx's fungal profile file .../ITSx_db/HMMs/F.hmm is missing or empty. Is the job running in its itsx conda environment (--sdm conda), with the pinned ITSx 1.1.3?` | `its_windows` | The job did not run in the itsx environment, or that environment has no intact ITSx 1.1.3. Run with `--sdm conda`. If the run already does, delete that environment's folder, which `--list-conda-envs` shows, so that Snakemake builds it again from the pin file. |
| `[FunFlux] ERROR its_windows <sample>: no 5.8S profile found in .../ITSx_db/HMMs/F.hmm (no NAME line contains 58S). Does this ITSx version name its 5.8S profiles differently?` | `its_windows` | The ITSx in the itsx environment is not the pinned 1.1.3. Delete that environment's folder, which `--list-conda-envs` shows, so that Snakemake builds it again from the pin file. |
| `RepeatModeler did not produce a usable repeat library.` | `repeat_masking` | Neither `{sample}_rm-families.fa` nor `consensi.fa.classified` exists or holds sequence. RepeatModeler's messages are in the same log. `masking_method: tantan` does not use RepeatModeler. |
| `Not enough gene models <N> to train Augustus (200 required), exiting` (in `logs/funannotate_prediction_{sample}.log`) | `funannotate_prediction` | Column 4 of the sample is empty, so funannotate trains AUGUSTUS, and BUSCO found fewer than 200 usable training genes. The assembly may be fragmented, or the fungus far from the BUSCO set (`fungi` has 290 genes). Name a stored AUGUSTUS model in column 4 (see [The AUGUSTUS model](analysis/gene-prediction.md#augustus-model)), or use a BUSCO set closer to the fungus. |
| `[FunFlux] ERROR funannotate_prediction <sample>: the temporary folder this job got, TMPDIR '<path>', is <N> characters long, but funannotate predict needs it to have at most 75: ...` | `funannotate_prediction` | The folder has a path longer than 75 characters, and funannotate predict would stop with `OSError: AF_UNIX path too long` ([Temporary files and TMPDIR](getting-started/installation.md#tmpdir)). FunFlux refuses such a `TMPDIR` before any job starts, so the folder came from `--default-resources tmpdir=<folder>`, or, on a cluster, from the compute node. Name a folder with a path of at most 75 characters with `--default-resources tmpdir=<folder>`, and run again. |
| `[FunFlux] ERROR funannotate_annotation <sample>: antiSMASH's result file <path> is missing or empty, ...` | `funannotate_annotation` | antiSMASH writes `antismash/antismash.gbk` in every run that finishes, also when it finds no cluster, so the file was removed or cut short after antiSMASH ran. Delete `04.annotation/{sample}/antismash/` and run again: antiSMASH then runs again for the sample. |
| `Funannotate did not create annotations.secretome.txt from the supplied SignalP 6 results.` | `funannotate_annotation` | funannotate annotate did not use the SignalP 6 table. Its messages are in the same log. |
| any MultiQC error | `multiqc`, `multiqc_partial` | Unlike a failed QUAST report, a failed MultiQC report stops the run. See `logs/multiqc.log`, or `logs/multiqc_partial.log` for the partial report. |
| `[FunFlux] ERROR multiqc_partial: no sample has every file the MultiQC report reads yet, so there is nothing to report (sample <sample> has no <path>, for example). ...` | `multiqc_partial` | Printed while Snakemake plans the partial report, before any job starts. No sample has reached the end of the steps the report reads; the contig summary, written after the annotation, is usually the last of them. Run FunFlux until at least one sample has finished, then make the partial report again ([When a sample fails](analysis/report.md#partial-report)). |

### Messages that do not stop the run

After these messages the run goes on, so a finished run can still lack a result. The Log column
says where each message is written. A `[FunFlux] WARNING` line means that a step failed or was
skipped; it is written to the step's log only. A few steps are the exception, and their warnings
also appear on the console: `genemark_check` warns of a licence key that nears its end,
`cut_mitochondria_to_one_copy` and `choose_mitochondrion` flag the mitochondrion to check by eye,
`mitochondrial_genetic_code` says that the genetic code of the mitochondrion is only the default,
or that its sources disagree, the steps of the second assembly of the mitochondrion say that
Flye, Medaka or Polypolish failed on it, `open_mitochondrion_at_cox1` says that the search for `cox1`
failed, `annotate_mitochondrion` says that a tool of the annotation of the mitochondrial genome
failed, `draw_mitochondrion_map` says why there is no map of it, and
`mitochondrion_reference_data` says that a Pfam family is missing from the funannotate database.

"The console" is that of a single computer. On a cluster, when Snakemake sends each step to Slurm,
these lines go to the job's Slurm log, which the plugin deletes when the job succeeds
([Run A](reference/running.md#cluster-run-a)), so read them in the step's log in `logs/`.

| Message | Log | Meaning |
|---|---|---|
| `[FunFlux] WARNING genome_assembly_evaluation <sample>: QUAST exited with an error. ...` | `genome_assembly_evaluation_{sample}.log` | QUAST is a report that no other step reads, so the run continues and the MultiQC page lacks the QUAST table for this sample. After fixing the cause, delete `02.assembly/{sample}/eval/quast/` and run again. |
| `[FunFlux] WARNING map_evaluation <sample>: Qualimap exited with an error. ...` (in `hybrid` also `map_guide_evaluation`) | `map_evaluation_{sample}.log`, `map_guide_evaluation_{sample}.log` | Qualimap is a report, so the run continues and the MultiQC page lacks the mapping table for this sample. After fixing the cause, delete `02.assembly/{sample}/eval/qualimap/` (or `guide/eval/qualimap/`) and run again. |
| `[FunFlux] WARNING raw_long_read_qc <sample>: NanoPlot exited with an error. ...` (or `filtered_long_read_qc`) | `raw_long_read_qc_{sample}.log`, `filtered_long_read_qc_{sample}.log` | NanoPlot is a report, so the run continues and the MultiQC page lacks the read-QC row for this sample. After fixing the cause, delete `01.reads/{sample}/long/raw_qc/` (or `filtered_qc/`) and run again. |
| `[FunFlux] WARNING its_extraction <sample>: no 5.8S window was found in the genome ...` | `its_extraction_{sample}.log` | No 5.8S gene matched the 358 anchor profiles of ITSx. The ITS files are empty and `{sample}_ITS_copies.txt` holds only a comment line. A fungus whose 5.8S differs from all of them gives this result. |
| `No ITS1 sequence to classify for sample <sample> ...` (or ITS2) | `its_classification_{sample}.log` | ITSx found none, or every record failed the length guard, which accepts ITS1 and ITS2 of 50-600 bp. `{sample}_ITS_copies.txt` lists the rejected records. |
| `[FunFlux] telomere_units <sample>: no telomere repeat identified (best candidate <UNIT>: <n> ends in the telomere orientation, <m> opposite)` | `telomere_units_{sample}.log`, and the console | No unit reached 2 contig ends in the telomere orientation with more than twice as many as in the opposite one. `telomere_unit.txt` reads `none`, the telomere columns of the contig summary read `0`, and chromosomes come out as `nuclear_contig`. This is usual in a fragmented assembly or in a yeast with irregular telomeres. Set `parameters.contig_summary.telomere_motif` when the repeat is known (see [Telomeres](analysis/contig-summary.md#telomeres)). |
| `[FunFlux] NOTE telomere_units <sample>: ...` | `telomere_units_{sample}.log`, and the console | The chosen telomere unit is unknown to the literature and to the tidk database, or the unit set in `parameters.contig_summary.telomere_motif` is not the unit the data favour. `eval/telomere_candidates.tsv` shows every unit with its score. |
| `[FunFlux] NOTE amr_chroquetas <sample>: ...` | `amr_chroquetas_{sample}.log`, and the console | The species in column 2 of the annotation table matches no folder of the FungAMR database, so the sample is not screened. The NOTE names the folders of the same genus, if any. Correct the name when it is misspelt (see [The species](analysis/amr.md#species)). `00.resources/chroquetas/species.txt` lists the folders. Column 2 is also funannotate's species. A corrected name re-runs `augustus_model_check`, `funannotate_prediction` and everything after them, and it goes into the GenBank and GFF files and their names. Change it only when the new name is the right one for the annotation as well. |
| `[FunFlux] NOTE find_ont_adapter <sample>: the reads carry <n> barcodes in at least 10% of the reads with the adapter (...); all of them are trimmed. ...` | `find_ont_adapter_{sample}.log`, and the console | The ONT reads of the sample carry two or more of ONT's published barcodes in quantity, and every one of them was trimmed. If they belong to different samples, demultiplex the reads and run each sample on its own (see [Adapter trimming](methods/adapter-trimming.md)). |
| `[FunFlux] NOTE find_ont_adapter <sample>: the reads carry <n> barcodes with no adapter in front, each in at least 10% of the reads that start with a barcode block (...); all of them are trimmed. ...` | `find_ont_adapter_{sample}.log`, and the console | The reads start with a barcode block and show no adapter, as those of the rapid barcoding kits do ([Rapid barcoding kits](methods/adapter-trimming.md#rapid-barcoding-kits)), and two or more barcodes are common among them. Every one of them was trimmed. If they belong to different samples, demultiplex the reads and run each sample on its own. |
| `[FunFlux] NOTE find_ont_adapter <sample>: <n> reads (...) start with a barcode block and no adapter, but no single block is in at least 10 reads and 1% of the reads, so none is trimmed ...` | `find_ont_adapter_{sample}.log`, and the console | Reads start with barcode blocks, but the blocks are spread over several barcodes, or too few reads carry one, and the reads are left as they are. Reads that were trimmed before can give this result. The NOTE names the most common published barcodes, three at most. If the sample carries one of them, write its block into `parameters.<mode>.ont_adapter` ([Limits](methods/adapter-trimming.md#limits)). |
| `[FunFlux] NOTE find_ont_adapter <sample>: the barcode after the adapter is not in ONT's published list; it is trimmed as found in the reads.` | `find_ont_adapter_{sample}.log`, and the console | The reads carry barcode flanks around a barcode ONT does not publish (a custom or new kit). It is trimmed as found; nothing needs fixing unless the barcode should be known. |
| `[FunFlux] NOTE find_ont_adapter <sample>: the reads continue with several different sequences after the adapter that are not published ONT barcodes ...` | `find_ont_adapter_{sample}.log`, and the console | Only the part the sequences share was trimmed, so they stay in the reads, and the adapter screen reports them. Write the whole sequence into `parameters.<mode>.ont_adapter` to trim it. |
| `[FunFlux] NOTE check_ont_trimming <sample>: more than 1% of the reads kept after trimming still start with the ONT adapter. ...` | `check_ont_trimming_{sample}.log`, and the console | The adapter of these reads may differ from the one FunFlux looks for. The Adapters table of the report and the `adapter` column of the contig summary show whether adapter reached the assembly. |
| `[FunFlux] NOTE check_ont_trimming <sample>: more than 1% of the reads kept after trimming still start with the last 20 bp of the trimmed sequence, ...` | `check_ont_trimming_{sample}.log`, and the console | fastplong did not remove the trimmed sequence from these reads. In reads of a rapid barcoding kit, which show no adapter, this is the barcode block. The Adapters table of the report and the `adapter` column of the contig summary show whether it reached the assembly. |
| `[FunFlux] screen_adapters <sample>: adapter at <n> contig ends ...` | `screen_adapters_{sample}.log`, and the console | Adapter or barcode sequence lies within 100 bp of these contig ends. `02.assembly/{sample}/eval/adapter_screen.tsv` gives the positions. For ONT reads, check that `ont_adapter` is not `off`. `01.reads/{sample}/long/adapters/{sample}_adapter_choice.tsv` says what was trimmed: a barcode found in fewer than 1 % of the reads stays in the reads ([Limits](methods/adapter-trimming.md#limits)). For an assembly made elsewhere, trim the contig ends before submission. NCBI's FCS-adaptor gives the final check before a GenBank submission. |
| `WARNING: N genera each hold at least 5% of this assembly (...)` | `select_contigs_{sample}.log` | A mixed culture, or one genome split across related genera by BLAST. Read `contig_taxonomy_decisions.tsv` before trusting the assembly. |
| `WARNING: decontamination is discarding X% of the assembly (...)` | `select_contigs_{sample}.log` | More than 20 % of the bases were removed. If the kept assembly looks incomplete but not contaminated, the contig selector most likely removed genome. |
| `[FunFlux] NOTE cut_mitochondria_to_one_copy <sample>: <contig> (<length> bp): <what was found>; <what was done>.` | `cut_mitochondria_to_one_copy_{sample}.log`, and the console | One line per mitochondrial contig: whether it held more than one copy of the genome, and whether it was cut. `mitochondria/mitochondrial_copies.tsv` has the same in its `note` column ([One copy per contig](analysis/mitochondria.md#one-copy)). |
| `[FunFlux] WARNING cut_mitochondria_to_one_copy <sample>: <contig>: <flag>: ...` | `cut_mitochondria_to_one_copy_{sample}.log`, and the console | A flag: something about a mitochondrial contig to check by eye, such as copies that differ or a contig left uncut. The contig is in `contigs_mitochondrial.fasta` all the same, cut or as it came, unless the second assembly replaced it (`longread`, `hybrid`). What each flag means, and what to do, is under [Flags](analysis/mitochondria.md#flags). |
| `[FunFlux] WARNING assemble_mitochondrion <sample>: Flye could not assemble the mitochondrial reads ...` (likewise `polish_mitochondrion_medaka` and `polish_mitochondrion_polypolish`: `... could not polish the new assembly of the mitochondrion ...`) | the step's own log, for example `assemble_mitochondrion_{sample}.log`, and the console | `longread` and `hybrid` only. The second assembly of the mitochondrion failed, so the mitochondrion stays as the cut left it. The tool's messages are in the same log; Flye stops, for example, when the reads are too few. See [When Flye or a polisher fails](analysis/mitochondria.md#reassembly-failures). |
| `[FunFlux] NOTE choose_mitochondrion <sample>: kept the new assembly, ...` or `... kept the cut file ...` | `choose_mitochondrion_{sample}.log`, and the console | `longread` and `hybrid` only. Which of the two went into `contigs_mitochondrial.fasta`, the second assembly or the cut, and why. `mitochondria/mitochondrial_choice.tsv` has the same in its `note` column ([The five checks](analysis/mitochondria.md#reassembly-checks)). |
| `[FunFlux] WARNING choose_mitochondrion <sample>: reassembly_differs: ...` | `choose_mitochondrion_{sample}.log`, and the console | The second assembly is one clean circle, but it differs from the cut in its sequence or its length, so one of the two is wrong somewhere; the cut was kept. See [The flag](analysis/mitochondria.md#reassembly-flag). |
| `[FunFlux] NOTE mitochondrial_genetic_code <sample>: code <N> (<name>). ...` | `mitochondrial_genetic_code_{sample}.log`, and the console | The genetic code of the mitochondrion, and where it came from: the best mitochondrial BLAST hit, the species or genus of the annotation table, or `parameters.mitochondria.genetic_code`. For a number set there, the line also says which code the NCBI taxonomy gives; if that is another, check the number. `mitochondria/mitochondrial_genetic_code.tsv` has the same ([The genetic code](analysis/mitochondria.md#genetic-code)). |
| `[FunFlux] NOTE mitochondrial_genetic_code <sample>: the screen table has no best_mito_taxids column ...` | `mitochondrial_genetic_code_{sample}.log`, and the console | The screen table was made by FunFlux 2.1.0 or older, so the code comes from the species name, not from the best hit. Nothing to do if the species name is right ([Messages](analysis/mitochondria.md#genetic-code-messages)). |
| `[FunFlux] WARNING mitochondrial_genetic_code <sample>: code 4 (Mold Mitochondrial) is used, the code of most fungi, because the mitochondrial genetic code could not be worked out: ...` | `mitochondrial_genetic_code_{sample}.log`, and the console | No confirmed mitochondrial contig and no name from the annotation table gave a code, so code 4 is a guess. A misspelt or unknown species name in column 2 of the annotation table is the usual cause: correct it first. If the name is right and your fungus uses another code, set `parameters.mitochondria.genetic_code` to its number, which applies to every sample of the run. |
| `[FunFlux] WARNING mitochondrial_genetic_code <sample>: the best mitochondrial BLAST match, <organism>, uses code <N>, but the species in the annotation table, <name>, uses code <M>. ...` (or `... the confirmed mitochondrial contigs match organisms with different codes ...`) | `mitochondrial_genetic_code_{sample}.log`, and the console | The sources of the code disagree. The sample may be misnamed, or the mitochondrial contig, or one of them, may be another organism's. The code of the best hit is used, that of the longest contig when the contigs disagree. See [Messages](analysis/mitochondria.md#genetic-code-messages) for what to check. |
| `[FunFlux] NOTE open_mitochondrion_at_cox1 <sample>: contig <name> opened 50 bases before cox1: ...` (or `... left as it is: ...`, `... no contig is shown to be a circle ...`, `... no mitochondrial contig ...`) | `open_mitochondrion_at_cox1_{sample}.log`, and the console | Where the circular mitochondrial genome begins now, or why it keeps its beginning. `mitochondria/mitochondrial_opening.tsv` has the same ([Where a circle begins](analysis/mitochondria.md#opening)). |
| `[FunFlux] WARNING open_mitochondrion_at_cox1 <sample>: miniprot failed (exit status <N>; ...), so the circular contig(s) keep the beginning the assembler gave them.` (or `... miniprot could not be started ...`) | `open_mitochondrion_at_cox1_{sample}.log`, and the console | The genome itself is complete, but it does not begin at `cox1`. Read the log for the cause, then run again with `--forcerun open_mitochondrion_at_cox1`. |
| `[FunFlux] NOTE annotate_mitochondrion <sample>: <N> of 15 protein genes, <N> introns, <N> ORFs with a domain, <N> tRNAs, rRNA genes: ...` (or `... no mitochondrial contig, so nothing was annotated.`) | `annotate_mitochondrion_{sample}.log`, and the console | What the annotation of the mitochondrial genome found, and where its files are. `{sample}_mito_summary.txt` says more, and what to check ([The annotation of the mitochondrial genome](analysis/mitochondria.md#annotation)). |
| `[FunFlux] WARNING annotate_mitochondrion <sample>: <tool> failed (exit status <N>); its messages are in <log>. ...` (or `... could not be started ...`) | `annotate_mitochondrion_{sample}.log`, the summary, and the console | One tool of the annotation failed, and the line says what is missing. For most tools, that tool's table keeps its header line only and the summary says `not searched` for it. The GenBank and GFF3 files then say `INCOMPLETE` at their top, and no map is drawn. When a tool could not be started, delete the folder of the mitochondrion environment, which `--list-conda-envs` shows, so that Snakemake builds it again from its [pin file](getting-started/installation.md#sdm-conda), the list of exact package versions. Otherwise read the tool's log in `04.annotation/{sample}/mitochondrion/tools/` and fix the cause. Then run again with `--forcerun annotate_mitochondrion`: the job ended without an error, so Snakemake does not repeat it on its own ([Messages](analysis/mitochondria.md#annotation-messages)). |
| `[FunFlux] WARNING annotate_mitochondrion <sample>: <N> ORF(s) in .../tools/orfs.faa name no known contig (the first: <name>), so they were left out.` | `annotate_mitochondrion_{sample}.log`, the summary, and the console | Those ORFs and their domains are missing from the ORF table. It should not happen, as getorf is told to keep the contig names as written: report it, with the log and `tools/orfs.faa` ([Messages](analysis/mitochondria.md#annotation-messages)). |
| `[FunFlux] WARNING draw_mitochondrion_map <sample>: no map of the mitochondrial genome, because ...` | `draw_mitochondrion_map_{sample}.log`, `{sample}_mito_map.svg`, and the console | `the annotation is incomplete`: see the line of `annotate_mitochondrion` above; once the annotation is complete, the map is drawn too. `gbdraw failed`: read the log and fix the cause, then run again with `--forcerun draw_mitochondrion_map`, as Snakemake does not repeat a job that ended without an error ([The map](analysis/mitochondria.md#annotation-map)). |
| `[FunFlux] WARNING mitochondrion_reference_data: the Pfam family <name> is not in <db>/Pfam-A.hmm, so ORFs with only its domain will not be reported.` | `mitochondrion_reference_data.log`, and the console | The Pfam release of the funannotate database lacks one of the 15 families, for example because a later release renamed it. The annotation runs without it. When all 15 are missing, the run stops (see [MITOS2 reference data](#mitos2-reference-data-mitochondrion-annotation) above; [The reference data](analysis/mitochondria.md#annotation-reference-data)). |
| `[FunFlux] NOTE mitochondrion_reference_data: <N> reference proteins of 15 genes from <N> fungal mitochondrial genomes, and the rRNA models rrnS-bact and rrnL-bact, taken from MITOS2's refseq89f data. Proteins left out because they are not the gene whose name they carry: <N>.` | `mitochondrion_reference_data.log`, and the console | What the reference data of the mitochondrion annotation hold: 3,882 proteins from 295 genomes with the template link, and 9 left out ([The reference data](analysis/mitochondria.md#annotation-reference-data)). Nothing to do. |
| `[FunFlux] WARNING genemark_check <sample>: GeneMark-ES accepted its licence key (<home>/.gm_key) but says '<time left> remaining in the license period'. ...` | `genemark_check_{sample}.log`, and the console | The key still works, but its licence period ends soon. Download a new key from the GeneMark site before then and copy it to `~/.gm_key`, as described under [GeneMark-ES licence](#genemark-es-licence): an expired key stops the run at `genemark_check`. |
| `GeneMark-ES stopped on the test slice (exit status N) but not because of its licence or installation; ...` | `genemark_check_{sample}.log` | Gene prediction itself then decides whether GeneMark-ES suits the genome. |
| `Licence key: gmhmme3 -v did not give its usual answer (see the log), so only the test run on the slice checked GeneMark-ES.` | `genemark_check_{sample}.log` and `genemark_check.txt` | The key test printed neither `gmhmme3`'s usual answer nor a known licence message, for example because a newer GeneMark-ES words its answer differently. The test run on the slice still checks GeneMark-ES and stops the run if it finds a problem. |
| `[FunFlux] NOTE funannotate_annotation <sample>: antiSMASH found no gene cluster, ...` | `funannotate_annotation_{sample}.log`, and the console | funannotate annotate ran without the antiSMASH results, because it stops with an error when given a result without clusters. The annotation is complete, but it has no cluster entries and no `<stem>.clusters.txt`. Small or reduced genomes can have no clusters. If you expected some, look at `04.annotation/{sample}/antismash/index.html` (see [antiSMASH](analysis/functional-annotation.md#antismash)). |

## On a cluster { #on-a-cluster }

Most stops on a cluster come from a value larger than a node or a partition allows, or from a
compute node that cannot see a file or the internet. The step's log in `logs/` and its Slurm log
say which. How to run FunFlux on a cluster is described under
[On a cluster](reference/running.md#on-a-cluster).

| Message | Cause | Fix |
|---|---|---|
| `maximum number of parallel jobs/used nodes has to be specified for remote execution (use --jobs N with N being a number >= 1)` | `--executor slurm` without `--jobs`. | Add `--jobs N`, the number of jobs Snakemake may keep queued at once. |
| `SLURM job submission failed. The error message was sbatch: error: Batch job submission failed: Requested node configuration is not available` | A job asks for more CPUs (`resources.threads`) or more memory (`resources.ram_gb`) than any node of the partition has. | Lower the value to what `sinfo -o "%n %c"` shows for CPUs, or `sinfo -o "%n %m"` for memory in MB (see [How the settings reach Slurm](reference/running.md#cluster-resources)). |
| `sbatch: error: Batch job submission failed: Requested time limit is invalid (missing or exceeds some limit)`, or jobs that stay pending with the reason `PartitionTimeLimit` in `squeue` | `resources.runtime_hours` is longer than the time limit of the partition. | Lower it to what `sinfo -o "%P %l"` shows, or choose a partition with a longer limit through `slurm_partition` in `--default-resources`. |
| `SLURM-job '<id>' failed, SLURM status is: 'OUT_OF_MEMORY'` | The step used more memory than it asked for. | The `Error in rule <rule>:` block names the step. For a heavy step, raise `resources.ram_gb`. The heavy steps are listed under [How the settings reach Slurm](reference/running.md#cluster-resources). For a light step, raise `mem_mb` in `--default-resources`. |
| `SLURM-job '<id>' failed, SLURM status is: 'TIMEOUT'` | The step ran past its time limit. | For a heavy or long step, raise `resources.runtime_hours`. For a light step, raise `runtime` in `--default-resources`. |
| `No wall time information given. ...` and `No job memory information ('mem_mb' or 'mem_mb_per_cpu') is given - submitting without. ...` (warnings) | The light steps ask for no time and no memory, so Slurm's defaults apply. | Nothing, if those defaults are a few GB and an hour or more. Otherwise add `--default-resources mem_mb=8000 runtime=240`. |
| `MissingOutputException ... Missing files after 5 seconds. This might be due to filesystem latency.` (or after 60 seconds) | The shared storage shows a file on the login node a while after a compute node wrote it. | Add `--latency-wait 60`, as in the [Run A command](reference/running.md#cluster-run-a). If it is already there, raise it, for example to 120. |
| a dry run plans finished steps, or `download_all -n` plans downloads again, with the reason `Software environment definition has changed since last execution` | The run uses another `--conda-prefix` than the one the steps ran with. | Use the same `--conda-prefix` as before, from the same launch folder. |
| BUSCO (`completeness`) fails on the compute nodes and `logs/completeness_{sample}.log` shows a failed download | `parameters.busco.lineage: auto` needs internet in every BUSCO job. | Name a lineage, and run `download_all` on the login node, or give BUSCO [a folder with the datasets](getting-started/databases.md#busco-copy) (see [BUSCO on compute nodes without internet](reference/running.md#cluster-busco)). |
| `[FunFlux] ERROR genemark_check <sample>: GeneMark-ES refused to run because of its licence key (<home>/.gm_key): 'License key ".gm_key" not found'. ...`, although the key is there on the login node | The compute node does not see the key in the home folder. | Copy `~/.gm_key` to the home folder the compute nodes see (see [The GeneMark-ES key](reference/running.md#cluster-genemark)), or set `parameters.genemark.mode: off`. |
| `[FunFlux] ERROR funannotate_prediction <sample>: the temporary folder this job got, TMPDIR '<path>', is <N> characters long, ...` in a job's log | Gene prediction got a temporary folder with a path longer than 75 characters: the compute node's own `TMPDIR`, which some clusters set for each job, or the folder named with `--default-resources tmpdir=<folder>`. | Name a folder that every node has, with a path of at most 75 characters, with `--default-resources tmpdir=<folder>` (see [Temporary files and TMPDIR](getting-started/installation.md#tmpdir)). |
| `SSL certificate problem` (curl) or `CERTIFICATE_VERIFY_FAILED` (BUSCO, antiSMASH) in a download log | A network proxy re-signs HTTPS with an in-house certificate, and the conda environments trust only their own list. | Export `CURL_CA_BUNDLE` and `SSL_CERT_FILE` before starting Snakemake (see [Behind a proxy that re-signs HTTPS](getting-started/installation.md#proxy)). |

# The interview

Ask in this order, and skip what the file names or an earlier answer already settle. The comment beside each key in `config/config.yaml` and `docs/reference/configuration.md` say more.

| # | Settle | Config key | How to infer it, and what to ask |
|---|---|---|---|
| 1 | the mode | `mode` | From the file names. Tell the user what you inferred. For `_pacbio` files ask whether they are HiFi reads: other PacBio reads do not work |
| 2 | the input folder | `input.illumina_dir`, `input.longread_dir`, `input.contigs_dir` | The folder the user named, as an absolute path. `hybrid` needs the first two. The folder must hold only the input files, all with the same extension |
| 3 | the output folder | `directories.output_dir` | Ask. Propose a new folder on a disk with enough space. Never one that was cleaned |
| 4 | species of each sample | annotation table, column 2 | Ask. Genus alone with `sp.` is fine, such as `Botrytis sp.` Never guess a species from a file name |
| 5 | proteins of related fungi | annotation table, column 3 | Ask for a protein FASTA of the same genus or family, not empty, as an absolute path. It is evidence for the gene models |
| 6 | AUGUSTUS model | annotation table, column 4 | Leave it empty: AUGUSTUS is trained on the genome. Fill it only when the user names a model |
| 7 | database folders | `directories.blast_db`, `eggnog_db`, `funannotate_db`, `files.iprscan` | Offer the paths of an earlier config of this machine if the user has one. `blast_db` is not needed in `contigs` mode without the screen |
| 8 | local antiSMASH copy | `directories.antismash_db` | Ask whether one exists. It saves 9.4 GB per output folder |
| 9 | contamination screen | `parameters.contigs.screen` | Only in `contigs` mode: ask whether the assembly was already screened. `true` needs `core_nt` |
| 10 | GeneMark-ES | `directories.genemark_dir` | Ask whether it is installed. Optional |
| 11 | secreted proteins | `parameters.signalp6.mode`, `files.signalp6_archive` | Ask only whether the user wants them and has the SignalP 6 archive. Otherwise keep `off` |
| 12 | resistance screen | `parameters.amr.chroquetas` | Offer it when the species or genus is a plant or human pathogen. ChroQueTas is licensed for non-commercial use only: say so |
| 13 | completeness check | `parameters.busco.lineage` | Keep `auto`, or a named set such as `hypocreales_odb12` when the user knows the order of the fungus |
| 14 | Medaka model | `parameters.longread.medaka_model` or `parameters.hybrid.medaka_model` | Only for ONT reads. Keep `auto`: FunFlux reads the model from the read headers, and stops early if it is not there |
| 15 | cores and memory | `resources.threads`, `resources.ram_gb` | Ask how much of the machine the run may use. The template has 24 threads and 128 GB |

## The annotation table

A text file with tabs between the columns and one row per sample. No header line is needed. Example:

```text
SAMPLE1	Botrytis cinerea	/path/to/proteins.faa
```

- The sample name must equal the part of the file name before `_R1`, `_ont`, `_pacbio` or `.fasta`.
- Every sample in the input folder needs a row. Extra rows do no harm.
- Write it with real tabs, and show it to the user before the dry run.

## Settings to leave alone

Change these only when the user asks for it by name, and then read the section of `docs/reference/configuration.md` first:

- everything under `links`, and every key that ends in `_sha256`: the addresses and checksums belong together;
- `parameters.decontamination`: stays `off` in a first run. Read `contig_taxonomy_decisions.tsv` first, then decide with the user which genera to keep or drop. BLAST can name the wrong genus for poorly sequenced fungi, and a wrong filter removes real genome;
- `parameters.mitochondria`, `parameters.contig_summary` and `parameters.its`: thresholds that were tested as they are;
- `parameters.blast_max_target_seqs`, `parameters.blast_max_hsps`, `parameters.spades_kmers`;
- `parameters.prediction.busco_db`: `dikarya` fits all Ascomycota and Basidiomycota. Another set has to be added to the funannotate database first;
- `parameters.prediction.augustus_optimize`, `parameters.tiberius.mode`, `parameters.masking_method`;
- `filtlong`, `hifiasm`, `ont_adapter`, `assembler` and `short_read_guidance` in the blocks `longread` and `hybrid`;
- `parameters.signalp6.torch_num_threads` and `batch_size`.

FunFlux checks the names of the keys only inside `parameters`. A misspelled key in `input`, `directories`, `files`, `links` or `resources` is ignored without a message, so copy the template and change values only.

# Where each result is, and how to read it

Paths are inside the output folder. `docs/reference/output.md` describes every file. Print chosen columns, not whole files: some tables are wide, and a few hold sequences.

"Screen" means that the file exists only when the contamination and mitochondrion screen ran: always with reads, in `contigs` mode only with `parameters.contigs.screen: true`. Without it, contamination and the mitochondrial genome are "not analysed".

## Did it finish

| File | Read | Notes |
|---|---|---|
| `logs/run_outcome.tsv` | `finished`, `outcome`, `failed_jobs` | one row per run, the latest last |
| `logs/<rule>_<sample>.log` | the end, and lines with `WARNING` | QUAST, Qualimap, NanoPlot and the mitochondrion tools do not stop the run when they fail |
| `logs/benchmarks/` | `h:m:s`, `max_rss` (MB) | time and memory of each step |

## Assembly: `02.assembly/<sample>/`

| File | Columns or lines | Notes |
|---|---|---|
| `eval/quast/report.tsv` | one row per statistic, one column per assembly | `# contigs`, `Total length`, `N50`, `GC (%)` |
| `eval/busco/short_summary.specific.<lineage>.<sample>.txt` | the line that starts `C:` | C complete, S single, D duplicated, F fragmented, M missing. Compare only runs with the same lineage set |
| `eval/contig_summary.tsv` | `contig`, `length`, `depth_x_median`, `circular`, `telomere_start`, `telomere_end`, `genus`, `annotated_as`, `verdict`, `reason` | every contig of the draft. `reason` says in words why. In `contigs` mode there is no read depth |
| `eval/telomere_unit.txt` | one line | the telomere repeat of this genome, or `none` |
| `eval/adapter_screen.tsv` | `contig`, `start`, `end`, `distance_to_end`, `adapters` | adapter left in the assembly. Only a header means none was found |
| `contaminants/contig_taxonomy_decisions.tsv` (screen) | `contig`, `assigned_genus`, `action`, `reason` | with `parameters.decontamination.mode: off` every contig is kept, whatever its genus |
| `contaminants/<sample>_composition.txt` (screen) | the genera and their share | BLAST often names a related genus for a poorly sequenced fungus. That is no contamination by itself |
| `assembly_provenance.tsv` (long reads) | assembler, version, settings | |

Verdicts in `contig_summary.tsv`: `chromosome` (telomeres at both ends), `chromosome_arm` (at one end), `nuclear_contig`, `nuclear_fragment`, `rDNA_array`, `repeat`, `low_depth`, `mitochondrion`, `foreign_mitochondrion`, `contaminant`, `unclassified`. The rules behind them are in `docs/analysis/contig-summary.md`.

## Mitochondrial genome (screen)

| File | Read | Notes |
|---|---|---|
| `04.annotation/<sample>/mitochondrion/<sample>_mito_summary.txt` | all of it | plain sentences: genes found and missing, introns, tRNA and rRNA genes, what to check |
| `04.annotation/<sample>/mitochondrion/<sample>_mito_genes.tsv` | gene table | the details behind the summary |
| `02.assembly/<sample>/mitochondria/mitochondrial_screen.tsv` | `contig`, `classification`, `reason` | why each contig was or was not called mitochondrial |
| `02.assembly/<sample>/mitochondria/mitochondrial_copies.tsv` | `contig`, `copies`, `action`, `final_length`, `flags`, `note` | a flag is something to check by eye |
| `02.assembly/<sample>/mitochondria/mitochondrial_choice.tsv` (long reads) | `kept`, `reason`, `flags`, `note` | whether the second assembly or the cut contig was used |
| `02.assembly/<sample>/mitochondria/mitochondrial_genetic_code.tsv` | `genetic_code`, `code_name`, `source` | a code from the default is a guess, and the file says so |

## Species: `03.taxonomy/<sample>/`

| File | Read | Notes |
|---|---|---|
| `<sample>_ITS1_taxonomy.txt`, `<sample>_ITS2_taxonomy.txt` | no header. Column 2: every rank with its confidence. Column 4: the ranks that reach the cutoff | the cutoff is `parameters.its_taxonomy_cutoff`, 0.8 unless changed |
| `<sample>_ITS_copies.txt` | `region`, `length`, `copies`, `status` | how many rDNA units were found |

An ITS name is the nearest reference in UNITE, and it is limited by what UNITE holds. Related species can have the same or nearly the same ITS, so genus is often as far as it goes. When ITS1 and ITS2, or the ITS and the user's species name, disagree, report both and do not choose.

## Genes and functions: `04.annotation/<sample>/`

| File | Read | Notes |
|---|---|---|
| `funannotate/annotate_results/*.stats.json` | gene, mRNA and tRNA counts, and how many have each kind of annotation | |
| `funannotate/annotate_results/*.annotations.txt` | `GeneID`, `Contig`, `Name`, `Product`, `PFAM`, `InterPro`, `EggNog`, `GO Terms`, `Secreted`, `Protease`, `CAZyme`, `antiSMASH` | one row per transcript, so count `GeneID`, not rows. The columns `gDNA`, `mRNA`, `CDS-transcript` and `Translation` hold sequences: never print them |
| `antismash/index.html` | for the user's browser | no regions means that none were found, if the step ran |
| `signalp6/prediction_results.txt` | only when SignalP 6 was on | without it `Secreted` is empty for every gene: "not analysed" |
| `augustus_model.txt` | which gene model was used | |
| `genemark_check.txt` | only with GeneMark-ES | |

Contigs are called `scaffold_1`, `scaffold_2` and so on here, longest first. Link them to the assembly with the `annotated_as` column of `eval/contig_summary.tsv`.

## Resistance screen: `05.amr/<sample>/`, only when it was on

| File | Read | Notes |
|---|---|---|
| `amr_summary.tsv` | `target`, `status`, `verdict`, `fungamr_mutations`, `new_mutations`, `resistance_to`, `no_resistance_to`, `note` | one row per target protein |
| `amr_positions.tsv` | the single positions | |

A verdict sums up published evidence for the mutations found. It does not prove resistance and does not replace a susceptibility test. No known mutation does not prove that the strain is sensitive. A species that FungAMR does not hold is not screened: "not analysed".

## Report: `06.report/`

`multiqc_report.html` shows all samples on one page, for the user's browser. The same numbers are in `multiqc_data/*.txt`. A partial report, made when one sample failed, covers only the finished samples.

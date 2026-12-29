---
name: summarize
description: "Summarizes FunFlux results and answers questions about them from the files to read first, naming the file and columns behind each statement and the documented caveats; a stage that was off or degraded is reported as not analysed. Use it when a run has finished or the user asks about results."
---

# summarize

## When to use

- A run has finished and the user wants the results.
- The user asks a question about results, samples or a table.

## Steps

1. Find the output folder, and the run record if there is one. Run the `monitor` skill's status check first. If the run did not finish, say so before you summarize.
2. Read the files listed under "Files to read first". Read tables, logs and reports only. Never read sequence files.
3. For each stage, decide whether it ran and finished. Use the config and the status output. A stage that was switched off, did not finish or ran degraded is "not analysed".
4. Answer the question. For every statement, name the file and the columns it comes from.
5. Add the documented caveats that apply to the numbers you report.
6. Keep it short: the answer first, then the evidence, then the caveats.

For FunFlux, read these first, in this order (paths in the output folder):

1. `logs/run_outcome.tsv`: the last row says whether the run succeeded.
2. `02.assembly/<sample>/eval/quast/report.tsv`: contigs, total length, N50, GC. In `hybrid` mode the column `<sample>_guide` is the Illumina guide assembly, not the result.
3. `02.assembly/<sample>/eval/busco/short_summary.specific.*.txt`: completeness, with the gene set it was measured against.
4. `02.assembly/<sample>/eval/contig_summary.tsv`: `verdict` and `reason` for every contig of the draft.
5. `02.assembly/<sample>/contaminants/contig_taxonomy_decisions.tsv` and `<sample>_composition.txt`: which genera were found and what was removed.
6. `04.annotation/<sample>/mitochondrion/<sample>_mito_summary.txt`: the mitochondrial genome in plain sentences, with what to check.
7. `03.taxonomy/<sample>/<sample>_ITS1_taxonomy.txt` and `_ITS2_taxonomy.txt`: the barcode classification, with a confidence per rank.
8. `04.annotation/<sample>/funannotate/annotate_results/*.stats.json` and `*.annotations.txt`: gene counts and the functions, one row per transcript. The last columns of `annotations.txt` hold sequences: print chosen columns, never whole rows.
9. `05.amr/<sample>/amr_summary.tsv`, only when the resistance screen was on.

Easy to get wrong:

- **Contig names differ** between the assembly and the annotation. The `annotated_as` column of `contig_summary.tsv` links them. Never join by order or length.
- **`decontamination.mode: off`** is the default: contigs of another genus are listed but kept. "Nothing was removed" is not "nothing was found".
- **An ITS name is a hint, not an identification.** The species comes from the nearest record in UNITE, and related species can share the barcode. Report the confidence and the rank it still supports.
- **The resistance screen finds mutations, not resistance.** Its verdicts sum up published evidence and do not replace a susceptibility test.
- **A finished run can lack a result**: QUAST, Qualimap, NanoPlot and the mitochondrion tools only leave a WARNING in their log when they fail. An empty or missing file there is "not analysed".

## Confirm with the user

- Nothing: this skill only reads. Ask before writing a summary to a file, and say where it goes.

## Never

- Never state a result without naming the file and columns behind it.
- "Not analysed" is never a negative result. Do not write "none found" for a stage that was off, failed or degraded.
- Never join tables by row position when a file links them by name.
- Never print sequence or quality lines.
- Never go beyond what the files and the documented caveats support.

## References

- `.claude/skills/summarize/references/outputs.md`: where each result lives, its format and the caveats.


# Files for the annotation and the map of the mitochondrial genome

Three rules of `workflow/rules/shared/15_mitochondria.smk` read the files in this folder. Rule
mitochondrion_reference_data reads `orf_families.txt` and copies those Pfam families from the Pfam
file of the funannotate database into `00.resources/mitochondrion/orf_families.hmm`, once per
output folder, next to the reference proteins and the two rRNA models it takes from MITOS2's
reference data. Rule annotate_mitochondrion reads `rfam_group_I_II_introns.cm`, together with those
three files that are not shipped. Rule draw_mitochondrion_map hands `map_colours.tsv` and
`map_names.tsv` to gbdraw, which draws the map.

| File | Content | Source |
|---|---|---|
| `rfam_group_I_II_introns.cm` | Two Infernal covariance models: the group I catalytic intron (RF00028, Intron_gpI) and the group II catalytic intron (RF00029, Intron_gpII), one after the other | Rfam 15.1 (January 2026), downloaded on 2026-12-21 from <https://rfam.org/family/RF00028/cm> and <https://rfam.org/family/RF00029/cm>; both models were built in July 2024. Rfam's data are free of copyright restrictions (Creative Commons Zero, CC0). SHA-256 checksums: RF00028.cm `56ebbe09d6851e28aa9d963bbb1979ae9cbf2fccf5020404bbd759168b7ffc2d`, RF00029.cm `0681e653be471b1993237a404ec704b4d500f4f39c80f6c0124d10961ae1653f`, this file `05481c8e7bae558133c9de41a99ae0423b70d7adbb61b37ef1e0b44e4320ac8a`. |
| `orf_families.txt` | The names of 15 Pfam families, one per line, that rule mitochondrion_reference_data fetches from the Pfam file of the funannotate database (Pfam is CC0 too) | Chosen for the protein domains found in the ORFs of fungal mitochondrial introns: the homing endonucleases (LAGLIDADG_1, LAGLIDADG_2, LAGLIDADG_3, GIY-YIG, HNH, HNH_3, Hom_end, and NUMOD1 and NUMOD3, DNA-binding domains that come with them), the reverse transcriptases and maturases of group II introns (RVT_1, RVT_N, GIIM, Intron_maturas2), and the DNA and RNA polymerases of mitochondrial plasmids that have joined the genome (DNA_pol_B_2, RNA_pol). |
| `map_colours.tsv` | The colours of the map, one line per group of genes, and the words of its legend | Written for FunFlux. The colour families are the usual ones of organelle maps, in shades that were tested for the common forms of colour blindness |
| `map_names.tsv` | Which name the map writes next to a gene: its short name, such as cox1 | Written for FunFlux |

rfam.org serves only the models of its current release, so a download pinned by its checksum would
stop the run at Rfam's next release. FunFlux ships Rfam's two models instead; to use newer ones,
replace `rfam_group_I_II_introns.cm` and its checksum here. MITOS2's reference data hold intron
models too (`refseq89f/ncRNA/Intron_gpI.cm` and `Intron_gpII.cm`, built in August 2018 from 681 and
247 sequences, where Rfam's were built from 12 and 92); FunFlux uses Rfam's.

An output folder made before a change to either of the first two files keeps its annotation. The
two rules that read them mark them ancient(), Snakemake's mark for an input whose date must not
count, so that a fresh copy of the workflow does not run the download and every annotation again.
Because the date does not count, a new file on its own makes no rule run again. Run again with
`--forcerun annotate_mitochondrion` after a new `rfam_group_I_II_introns.cm`, or with
`--forcerun mitochondrion_reference_data` after a new `orf_families.txt` (the annotation of every
sample then runs again too, as its input has changed). The two tables of the map are not marked so:
after a change to either, the next run draws every map again, which takes a second per sample.

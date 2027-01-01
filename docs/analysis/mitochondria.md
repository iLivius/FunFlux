# Mitochondria

A fungal mitochondrial genome, usually some tens of kb and present in many copies per cell,
assembles as one more contig, or sometimes as two or more. This page describes how FunFlux
recognises these contigs, sets them apart from the nuclear genome, cuts a contig that holds the
genome more than once down to one copy, assembles the mitochondrion a second time from its own
reads in the long-read modes, works out its genetic code, lets a circular genome begin just before
the gene `cox1`, annotates its genes, and reports each call. Read it to interpret
`mitochondria/mitochondrial_screen.tsv`, `mitochondria/mitochondrial_copies.tsv`,
`mitochondria/mitochondrial_choice.tsv`, `mitochondria/mitochondrial_genetic_code.tsv`,
`mitochondria/mitochondrial_opening.tsv` and the annotation in
`04.annotation/{sample}/mitochondrion/`, or to find out why no mitochondrion was split off.

With the default `parameters.mitochondria.mode: separate_confirmed`, FunFlux finds the
mitochondrial contig with BLAST, protects it from removal by the contig selector, cuts it down to
one copy of the genome when it holds more and the evidence is clear, and writes it to
`contigs_mitochondrial.fasta`. In `longread` and `hybrid` mode, FunFlux also assembles the reads
of the mitochondrion again, on their own, and writes that assembly instead when it is one
closed circle of the same genome. A closed circle then begins just before the gene `cox1`, where
the beginning of that gene is found, so that samples can be compared. QUAST, BUSCO, the ITS
search and funannotate read only the
nuclear genome, `contigs_final.fasta`, and the mitochondrial genome gets an annotation of its own
([The annotation of the mitochondrial genome](#annotation)).

The mitochondrion is kept apart because of the genetic code. The mitochondria of most fungi use
genetic code 4, in which UGA codes for tryptophan. The mitochondria of *Saccharomyces cerevisiae*
and related yeasts use code 3, which changes AUA and CUN too. The nuclear gene predictor reads UGA
as a stop codon and calls false genes on a mitochondrial contig. Wherever the screen runs, FunFlux
also looks up in the NCBI taxonomy which code the sample's mitochondrion uses
([The genetic code](#genetic-code)). The annotation of the mitochondrial genome translates its
genes with that code, and so does the optional AMR screen for the mitochondrial gene for
cytochrome *b*.

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **the screen** | the contamination and mitochondrion screen of the draft: BLAST against NCBI core_nt, BlobTools, the mitochondrion screen and the contig selector |
    | **mitochondrion screen** | rule `screen_mitochondria`, part of the screen: it confirms mitochondrial contigs from BLAST hits to mitochondrial genomes that are not an animal's or a plant's and, in the long-read modes, the assembler evidence |
    | **draft assembly (the draft)** | the assembly the screen examines, before any contig is removed: `contigs_filt.fasta` in `illumina` mode and in `contigs` mode with the screen, `assembly.fasta` in `longread` and `hybrid` |
    | **contig selector** | rule `select_contigs`, the last step of the screen: it keeps or removes each contig by genus, as `parameters.decontamination` says; the default, `off`, keeps every contig |
    | **genus filter** | the setting `parameters.decontamination.mode: include` or `exclude`, under which the contig selector keeps or removes contigs by the genus BlobTools gave them |
    | **direct hit** | a BLAST hit to a database sequence whose title says it is a mitochondrial genome; only such hits count as BLAST evidence for the mitochondrion |
    | **qcovs** | the BLAST query coverage per subject: the percentage of a contig covered by all kept alignments to one database sequence |
    | **coverage ratio** | a contig's depth as the assembler reported it, divided by the median depth of all contigs |
    | **copy** | one whole mitochondrial genome inside a contig: a contig of 1.5 copies holds the genome once and half of it a second time |
    | **fold-back** | a piece at one end of a contig that is the reverse complement of the stretch right next to it, as if the assembler had turned round at the end |
    | **version** | where two copies differ, the bases that one copy holds there; a copy's version is empty when the other copy holds extra bases that this one lacks. A contig is another version of the genome when nearly all of it matches longer contigs of the cut, with at most a few differences ([Pieces or versions](#pieces-or-versions)) |
    | **the cut** | rule `cut_mitochondria_to_one_copy`, and the contigs it writes: it compares each mitochondrial contig with itself and cuts it down to one copy of the genome where the evidence is clear |
    | **the second assembly** | `longread` and `hybrid` only: the reads of the mitochondrion assembled again, on their own, with Flye, and polished with the same tools as the whole genome ([A second assembly from the reads](#reassembly)) |
    | **the choice** | rule `choose_mitochondrion`, after the second assembly: it keeps the second assembly when it passes five checks, and the cut otherwise |
    | **the opening** | rule `open_mitochondrion_at_cox1`, which writes `contigs_mitochondrial.fasta`: a closed circle has no first base, so the rule lets it begin just before the gene `cox1` ([Where a circle begins](#opening)) |
    | **flag** | a word in the `flags` column of `mitochondrial_copies.tsv` or `mitochondrial_choice.tsv` that marks a finding to check by eye; each flag also prints a `[FunFlux] WARNING` line |
    | **genetic code** | the table that says which amino acid each codon stands for; NCBI numbers the codes in use, code 1 being the standard code, which the nuclear genes of most fungi use |
    | **the annotation** | rule `annotate_mitochondrion`, and the files it writes in `04.annotation/{sample}/mitochondrion/`: the genes of the mitochondrial genome, found by comparison with the same genes of other fungi ([The annotation of the mitochondrial genome](#annotation)) |
    | **AMR screen** | the optional screen for mutations that make a fungus resistant to antifungal drugs, off by default: ChroQueTas translates the target genes, among them the mitochondrial gene for cytochrome *b*, and looks for known resistance mutations ([Antifungal resistance mutations](amr.md)) |

## Where it runs

The mitochondrion screen is one step of the contamination and mitochondrion screen, called the
screen on this page. It runs wherever the screen runs, as listed under
[When the screen runs](decontamination.md#when-the-screen-runs).

| Mode | Mitochondrion screen |
|---|---|
| `illumina`, `longread`, `hybrid` | always |
| `hybrid`, Illumina guide assembly | its own mitochondrion screen, rule `screen_guide_mitochondria`, which decides from BLAST alone ([Hybrid](../modes/hybrid.md)) |
| `contigs` with `parameters.contigs.screen: true` | yes |
| `contigs` without the screen | none: nothing is split off, a mitochondrial genome in the input FASTA is annotated as nuclear, and the dry run prints a NOTE saying so |

The mitochondrion screen decides on the draft, before the contig selector runs, so that a genus
filter cannot remove the mitochondrion before it is set apart. The split and the cut follow the
polishing, and in the long-read modes the second assembly and the choice come after them. The
genetic code needs only the screen table, so it is worked out any time after
`screen_mitochondria`. The opening then finishes the file of the mitochondrial genome. The
annotation comes last, and the map of the genome is drawn from it. The steps, in order:

| Step | Rule | Reads | Writes, in `02.assembly/{sample}/` |
|---|---|---|---|
| 1 | `blast_contigs` | the draft contigs | `contaminants/blastout` |
| 2 | `screen_mitochondria` | `blastout`, the draft contigs, the NCBI taxonomy file `nodes.dmp` of the BLAST database folder; in `longread` and `hybrid` also `assembly_evidence.tsv`, from `assembly_evidence` ([below](#with-assembler-evidence-longread-hybrid)) | `mitochondria/mitochondrial_screen.tsv`, `mitochondria/confirmed_mitochondrial.ids` |
| 3 | `select_contigs` | the confirmed IDs, among others | `contaminants/contigs_decontam.fasta`, with the confirmed contigs kept whatever their genus |
| 4 | polishing (long-read modes, where it runs), then `finalize_assembly` | the kept contigs | `contigs_all.fasta` |
| 5 | `separate_mitochondria` | `contigs_all.fasta`, the confirmed IDs | `contigs_final.fasta`, `mitochondria/contigs_mitochondrial_uncut.fasta` |
| 6 | `cut_mitochondria_to_one_copy` | `mitochondria/contigs_mitochondrial_uncut.fasta`; `contigs_final.fasta`, to look for nuclear DNA in the mitochondrial contigs; `mitochondria/mitochondrial_screen.tsv`, for the assembler's mark of a circle | `mitochondria/contigs_mitochondrial_cut.fasta`, `mitochondria/mitochondrial_copies.tsv`, `mitochondria/mitochondrial_self_hits.tsv`, `mitochondria/mitochondrial_nuclear_hits.tsv` |
| 7 | `longread` and `hybrid` only: `collect_mitochondrial_reads`, `subsample_mitochondrial_reads`, `assemble_mitochondrion`, the polishing of the second assembly where it runs, `choose_mitochondrion` | the long reads aligned to the draft, `contaminants/{sample}_map.bam` (the screen's [coverage track](decontamination.md#coverage-track)); the confirmed IDs; the cut's FASTA and table | `mitochondria/contigs_mitochondrial_chosen.fasta`, `mitochondria/mitochondrial_choice.tsv`, `mitochondria/reassembly/` ([A second assembly from the reads](#reassembly)) |
| any time after 2 | `mitochondrial_genetic_code` | `mitochondria/mitochondrial_screen.tsv`; the NCBI taxonomy files `nodes.dmp` and `names.dmp` of the BLAST database folder; the species in the annotation table | `mitochondria/mitochondrial_genetic_code.tsv` ([The genetic code](#genetic-code)) |
| once per output folder | `mitochondrion_reference_data` | MITOS2's reference data for fungi, downloaded; the Pfam file of the funannotate database | none here: `00.resources/mitochondrion/` ([The reference data](#annotation-reference-data)) |
| 8 | `open_mitochondrion_at_cox1` | the contigs of step 7 in `longread` and `hybrid`, of step 6 in the other modes; the copy table, in `longread` and `hybrid` the choice table, and the genetic code table; the `cox1` proteins of the reference data | `contigs_mitochondrial.fasta`, `mitochondria/mitochondrial_opening.tsv` ([Where a circle begins](#opening)) |
| 9 | `annotate_mitochondrion` | `contigs_mitochondrial.fasta`; the opening table, the copy table, in `longread` and `hybrid` the choice table, and the genetic code table; the species in the annotation table; in the modes with reads, the read depth of each draft contig, `contaminants/{sample}_depth.tsv`; the reference data | none here: `04.annotation/{sample}/mitochondrion/` ([The annotation of the mitochondrial genome](#annotation)) |
| 10 | `draw_mitochondrion_map` | the GenBank file of step 9 | none here: the map, in the same folder ([The map](#annotation-map)) |

In the long-read modes, `longread` and `hybrid`, Medaka (ONT samples, unless
`medaka_model: false`) and Polypolish (`hybrid`) polish the kept contigs before
`finalize_assembly`. PacBio HiFi samples in `longread` are not polished.

## Classification

The mitochondrion screen gives every contig of the draft a class and a reason. BLAST is the
evidence in every mode, and the long-read modes add the assembler's evidence. A last check, on the
organism of the best direct hit, keeps the mitochondrial DNA of other organisms from being
confirmed ([below](#foreign-mitochondrial)).

### BLAST evidence

The mitochondrion screen reads `contaminants/blastout`, the BLAST table of the screen described
under [BLAST against core_nt](decontamination.md#blast-against-core_nt), and uses only direct
organelle hits. In BLAST's terms, each database sequence that a contig matches is a subject. A
direct hit is a hit whose subject title says that the subject is a mitochondrial genome. The title
must contain one of these phrases, in upper or lower case:

- `mitochondrion, complete genome`
- `mitochondrion, complete sequence`
- `mitochondrion, partial genome`
- `mitochondrion, partial sequence`
- `mitochondrial DNA` or `mitochondrial genome`, but not followed by a hyphen
- `organelle: mitochondrion`, NCBI's wording for the mitochondrial sequence of a genome assembly

A title with the word `mRNA` or `protein` never counts, because it describes a nuclear gene, its
transcript or its protein, even when the gene's name contains one of the phrases. For example,
`mitochondrial DNA-directed RNA polymerase, putative, partial mRNA` and `Increased loss of
mitochondrial DNA protein 1` are nuclear genes and do not count, nor does `mitochondrial ribosomal
protein L5 mRNA`.

For each contig, the mitochondrion screen takes the direct hit with the highest `qcovs`, the
percentage of the contig covered by all kept alignments to that subject.
`parameters.blast_max_hsps` sets how many alignments per subject BLAST keeps. With 1, BLAST keeps
only the single best local alignment per database sequence. A complete mitochondrial genome that
aligns in several blocks can then look only half covered, and a mitogenome rearranged relative to
its closest reference can fall below the threshold. In a run with the screen and with
`parameters.mitochondria.mode` other than `off`, the dry run prints a NOTE when `blast_max_hsps`
is below 5. `parameters.blast_max_target_seqs` (default 10) sets how many subjects BLAST keeps per
contig. BLAST applies that limit during the search, so it can miss a mitochondrial genome even when
that genome scores higher than the subjects it kept.

### Without assembler evidence (contigs, illumina)

In `contigs` and `illumina` mode, and on the `hybrid` guide, BLAST is the only evidence, so a
direct hit covering at least 35 % of the contig confirms it.

| Best direct hit | Class | Reason |
|---|---|---|
| `qcovs` ≥ `min_direct_blast_qcov` (35) | `confirmed_mitochondrial` | `strong_direct_blast` |
| `qcovs` below 35 | `mitochondrial_candidate` | `weak_direct_blast` |
| none | `not_mitochondrial` | `no_mitochondrial_evidence` |

`very_strong_qcov` and `min_assembler_coverage_ratio` change nothing in these modes, and the
coverage that SPAdes writes into its contig names is not used.

### With assembler evidence (longread, hybrid)

In the long-read modes, rule `assembly_evidence`, a short step right after the assembly, writes
`assembly_evidence.tsv` beside the assembly. It holds the read depth and the circularity of each
contig as the assembler reported them.

| Assembler | Depth | Circularity | Also reports |
|---|---|---|---|
| hifiasm | `rd:i` tag of the primary contig graph | the contig name ends with `c` (`ptg000001c`) | |
| Flye | `assembly_info.txt` | `assembly_info.txt` | repeat status, alternative-haplotype group |

The coverage ratio of a contig is its depth divided by the median depth of all contigs. A clean
circle is circular, not a repeat and in no alternative group. In these modes a direct hit of at
least 35 % needs the support of a high depth or a clean circle, unless it covers 70 % or more. The
tests run in this order:

| Evidence | Class | Reason |
|---|---|---|
| `qcovs` ≥ 35 and coverage ratio ≥ `min_assembler_coverage_ratio` (3.0) | `confirmed_mitochondrial` | `direct_blast_plus_high_coverage` |
| `qcovs` ≥ 35 and a clean circle | `confirmed_mitochondrial` | `direct_blast_plus_clean_circularity` |
| `qcovs` ≥ `very_strong_qcov` (70) | `confirmed_mitochondrial` | `very_strong_direct_blast` |
| any other direct hit | `mitochondrial_candidate` | `direct_blast_without_support` |
| no direct hit, circular and coverage ratio ≥ 3.0 | `mitochondrial_candidate` | `circular_and_high_coverage_without_blast` |
| no direct hit, circular | `circular_unclassified` | `circularity_only` |
| no direct hit, coverage ratio ≥ 3.0 | `high_coverage_unclassified` | `coverage_only` |
| none of the above | `not_mitochondrial` | `no_mitochondrial_evidence` |

Circularity or depth alone never confirms a contig. Only `confirmed_mitochondrial` contigs are
protected and split off, and the other classes change nothing in the assembly.

### Mitochondrial DNA of another organism { #foreign-mitochondrial }

A direct hit shows that a contig matches a mitochondrial genome, but not whose. A few human reads
in an Illumina library, for example, can assemble into short contigs of human mitochondrial DNA,
which match human mitochondrial genomes over their whole length and pass the tests above. Wherever
the screen runs, the guide's screen of `hybrid` mode included, the mitochondrion screen therefore
checks the organism of the best direct hit. It takes the hit's taxonomy ID from `blastout` and
works out from `nodes.dmp`, the NCBI taxonomy file in the BLAST database folder that BlobTools also
reads, whether that organism is a fungus, an animal or a plant. A contig whose best direct hit is
an animal's or a plant's mitochondrial genome gets this class instead of `confirmed_mitochondrial`
or `mitochondrial_candidate`:

| Best direct hit | Class | Reason |
|---|---|---|
| an animal (Metazoa) or a plant (Viridiplantae) | `foreign_mitochondrial` | `best_direct_hit_animal_or_plant` |

Such a contig is not confirmed, not split off and not protected from the genus filter. It stays in
the assembly, where the contig selector treats it like any other contig, so with the default
`parameters.decontamination.mode: off` it is kept
([Protected mitochondrial contigs](decontamination.md#protected-mitochondrial-contigs)), and the
[contig summary](contig-summary.md) gives it the verdict `foreign_mitochondrion`. Any other answer
leaves the class as the tables above give it: a fungus, but also an organism that the taxonomy
places in none of the three kingdoms, such as an environmental record filed under Eukaryota only,
or an oomycete, which NCBI does not count among the fungi. So does a hit without a usable taxonomy
ID (`0`, when the BLAST database carries none). The column `best_mito_kingdom` of the screen table
records the answer.

FunFlux 2.0.0 had no such check. In the `illumina` run of the
[validation page](../about/validation.md#other-results), it confirmed three contigs of human
mitochondrial DNA, of 572 to 1,139 bp, and put them in `contigs_mitochondrial.fasta` beside the
fungal mitochondrion. The `hybrid` run assembles the same three contigs from the same Illumina
reads, in its guide assembly, and there the screen of FunFlux 2.1.0 calls them
`foreign_mitochondrial`. The check left the fungal mitochondria of the four runs with ONT reads
confirmed as before.

## Settings

The mitochondrion screen has four settings, under `parameters.mitochondria`. Two act wherever the
screen runs, and two only where the assembler reports depth and circularity. A fifth,
`genetic_code`, sets the genetic code of the mitochondrion ([The genetic code](#genetic-code)), and
a sixth, `reference_data_sha256`, is the checksum of the reference data of the annotation
([The reference data](#annotation-reference-data)), which stays as it is.

```yaml
parameters:
  mitochondria:
    mode: separate_confirmed          # off | report | separate_confirmed
    min_direct_blast_qcov: 35
    min_assembler_coverage_ratio: 3.0
    very_strong_qcov: 70
    genetic_code: auto                # auto, or the number of an NCBI genetic code
    reference_data_sha256: 4264d4933e6ddc754e30a5283a5ccc1733423b35c4ad70b1c5854a9941f739f6
```

| Key | Default | Allowed | Used in |
|---|---|---|---|
| `mode` | `separate_confirmed` | `off`, `report`, `separate_confirmed` | every mode with the screen |
| `min_direct_blast_qcov` | 35 | number > 0 and ≤ 100 | every mode with the screen |
| `min_assembler_coverage_ratio` | 3.0 | number > 0 | `longread`, `hybrid` |
| `very_strong_qcov` | 70 | number > 0 and ≤ 100 | `longread`, `hybrid` |
| `genetic_code` | `auto` | `auto` (any case; an empty value too), or the number of an NCBI genetic code: 1-6, 9-16 or 21-33 | every mode: with the screen, rule `mitochondrial_genetic_code` reads it; without the screen, only the AMR screen does |
| `reference_data_sha256` | the checksum of MITOS2's archive `refseq89f.tar.bz2` | 64 hexadecimal characters | every mode with the screen: rule `mitochondrion_reference_data` checks the download against it |

With the screen on, the dry run prints the settings in use:

```text
Mitochondrion screen: separate_confirmed (direct BLAST coverage >= 35%, assembler coverage ratio >= 3, near-complete hit >= 70%).
```

The cut to one copy and the second assembly have no setting of their own
([One copy per contig](#one-copy), [A second assembly from the reads](#reassembly)).

Up to FunFlux 2.1.0 this setting was called `parameters.amr.mito_genetic_code`, and only the AMR
screen read it. The old name is still read: a number there is used, and the dry run prints a NOTE
that the setting has moved; `auto` there changes nothing. When both keys give a number and the
numbers differ, the run stops
([Troubleshooting](../troubleshooting.md#screen-masking-and-busco-settings)).

## Modes

`parameters.mitochondria.mode` decides what FunFlux does with the findings of the mitochondrion
screen.

| `mode` | Screen table | `confirmed_mitochondrial.ids` | Protected from the contig selector | `contigs_mitochondrial.fasta` |
|---|---|---|---|---|
| `off` | every row `not_screened`, reason `screening_disabled` | empty | no | empty file |
| `report` | classes and reasons | empty | no | empty file |
| `separate_confirmed` (default) | classes and reasons | the confirmed contigs | yes | the confirmed contigs, each cut to one copy where the evidence is clear; in `longread` and `hybrid`, the second assembly instead when it passes its checks |

!!! warning "Only `separate_confirmed` protects the mitochondrion and sets it apart"

    `report` shows the calls without changing the assembly. With `off` and `report`,
    `contigs_final.fasta` holds every contig, a mitochondrion included, and it goes through gene
    prediction. `report` also leaves the mitochondrion exposed to `include`, `exclude` and
    `discard_no_hit`.

Every step of the mitochondrion runs with every setting of `mitochondria.mode`, so a finished
sample always has the same set of files. With `off` and `report`,
`confirmed_mitochondrial.ids`, the mitochondrial FASTA files and the BLAST tables of the cut and
the choice are empty, no read is assembled, and the copy table, the choice table, the opening
table and the tables of the annotation hold their header lines only.
`mitochondria.mode: off` does not switch BLAST off, because the rest of the screen still needs it.

The log of `screen_mitochondria` counts confirmed and selected contigs:
`Mitochondrial screen: N confirmed call(s); M selected for separation (mode=...).` When the screen
finds mitochondrial DNA of another organism, a second line names those contigs:
`Mitochondrial screen: N contig(s) of another organism's mitochondrial DNA (foreign_mitochondrial), not set apart: ...`

## The screen table

`mitochondria/mitochondrial_screen.tsv` has one row per draft contig, in FASTA order.
`classification` and `reason` give the call, and the other columns are the evidence behind it.

| Column | Content |
|---|---|
| `contig` | contig name, the first word of the FASTA header |
| `length` | contig length (bp) |
| `classification` | the class, see the tables above |
| `reason` | the test that decided |
| `best_mito_qcovs` | `qcovs` of the best direct hit (%); empty without a direct hit |
| `direct_mito_hits` | number of BLAST alignments to mitochondrial-genome subjects |
| `best_mito_title` | subject title of the best direct hit |
| `assembler_source` | `hifiasm` or `flye` |
| `assembler_circular` | `Y` or `N` |
| `assembler_coverage` | read depth reported by the assembler |
| `assembler_coverage_ratio` | depth divided by the median depth of all contigs |
| `assembler_repeat` | `Y` or `N` (Flye) |
| `assembler_alt_group` | alternative-haplotype group (Flye); `*` for none |
| `best_mito_slen` | length of the best hit's subject, the reference mitochondrial genome (bp) |
| `best_mito_kingdom` | `Fungi`, `Metazoa` or `Viridiplantae`: the kingdom of the organism of the best direct hit ([Mitochondrial DNA of another organism](#foreign-mitochondrial)); empty without a direct hit, when the hit has no usable taxonomy ID (`0`, or an ID missing from `nodes.dmp`), or when the taxonomy places it in none of the three |
| `best_mito_taxids` | the NCBI taxonomy ID of the organism of the best direct hit, as BLAST gives it: several IDs joined by `;` when the sequence is filed under more than one, `0` when the BLAST database has none; empty without a direct hit. The genetic code is looked up from it ([The genetic code](#genetic-code)) |

The six `assembler_*` columns are empty in `contigs` and `illumina` mode.

Up to FunFlux 2.1.0 the table had two more columns, between `best_mito_slen` and
`best_mito_kingdom`: `length_ratio`, the contig length divided by `best_mito_slen`, and
`concatemer_flag`, `Y` for a contig more than 1.5 times as long as that reference and not marked
circular by the assembler, as a sign that it might hold more than one copy of the genome. FunFlux
2.2.0 dropped both, because the cut now answers that question from the sequence itself
([One copy per contig](#one-copy)). A script that read either column, or that reads the
table by column position, must be changed.

## The split

`separate_mitochondria` reads `contigs_all.fasta` and the confirmed IDs and writes each contig to
one of two files. Order and headers are kept, and sequences are written 80 bases per line.
`contigs_all.fasta` keeps the layout of the file it was copied from: one line per sequence in
`hybrid` mode and after Medaka, otherwise 80 bases per line. In those two cases
`contigs_final.fasta` can be the larger file although it lacks the mitochondrion, so compare the
sequences of the two files, not their sizes.

| File, in `02.assembly/{sample}/` | Content | Read by |
|---|---|---|
| `contigs_all.fasta` | the decontaminated assembly (polished, where polishing runs), mitochondrion included | `separate_mitochondria` |
| `contigs_final.fasta` | the nuclear genome | QUAST, BUSCO, ITS extraction, funannotate; the AMR screen when it is on; the cut, to look for nuclear DNA in the mitochondrial contigs |
| `mitochondria/contigs_mitochondrial_uncut.fasta` | the confirmed mitochondrial contigs as they are in `contigs_all.fasta` (polished, where polishing runs), before the cut; an empty file when there are none | the cut ([One copy per contig](#one-copy)) |

The [contig summary](contig-summary.md) reads the draft and the annotated genome,
`04.annotation/{sample}/contigs_sort.fasta`, instead of `contigs_final.fasta`.

The IDs are contig names, the first word of the FASTA header, so every step between the
mitochondrion screen and the split must keep them. `separate_mitochondria` stops before writing
anything in two cases:

| The rule stops when | Message |
|---|---|
| a confirmed ID is missing from `contigs_all.fasta` | `ERROR: Confirmed mitochondrial contig(s) are absent from final assembly: ...` |
| no nuclear contig would remain | `ERROR: Mitochondrial split would leave an empty nuclear assembly.` |

Otherwise the log ends with `Mitochondrial split: X mitochondrial and Y nuclear contig(s).`

## One copy per contig { #one-copy }

The mitochondrial genome is a small circle, and its reads are far deeper than those of the nuclear
genome. On such a circle a long-read assembler often goes round more than once. The contig then
holds the genome one and a half or two times, or one copy with its start repeated at its end,
sometimes followed by a reversed piece. Such a contig is also called a concatemer, and every gene
in the repeated part is there twice. SPAdes, in `illumina` mode, does not go round twice, but it
closes a circle with a short overlap of its two ends.

The cut, rule `cut_mitochondria_to_one_copy`, runs right after the split, in every mode with the
screen. It compares each mitochondrial contig with itself and cuts it down to one copy of the
genome, but only where the evidence is clear. A contig is either cut down to one copy or left
exactly as it came, never anything in between, and whatever needs a person's eye is flagged. The
cut writes four files:

| File, in `02.assembly/{sample}/` | Content | Read by |
|---|---|---|
| `mitochondria/contigs_mitochondrial_cut.fasta` | the confirmed mitochondrial contigs, each cut to one copy or as it came; an empty file when there are none | in `longread` and `hybrid` the second assembly and the choice ([A second assembly from the reads](#reassembly)); in the other modes the opening ([Where a circle begins](#opening)) and the [contig summary](contig-summary.md), for the contig names |
| `mitochondria/mitochondrial_copies.tsv` | one row per mitochondrial contig: what was found, what was done and why ([The copy table](#the-copy-table)) | you; the opening and the annotation, to know which contigs are circles; in `longread` and `hybrid` also the choice, which reads the length of one copy and the flags from it |
| `mitochondria/mitochondrial_self_hits.tsv` | BLAST of each mitochondrial contig against itself | the cut |
| `mitochondria/mitochondrial_nuclear_hits.tsv` | BLAST of each mitochondrial contig against `contigs_final.fasta` | the cut |

The cut's FASTA file is not yet the final one: the mitochondrial genome that the later steps read
is `contigs_mitochondrial.fasta`, which the opening writes.

The two BLAST tables have no header line. Their columns are `qseqid sseqid qstart qend sstart
send length pident qlen`: the mitochondrial contig, the contig it matches, where the match lies
in each, its length, its identity (%) and the length of the mitochondrial contig.

The cut keeps contig names and FASTA headers, so a contig name that contains a length, as SPAdes
names do, still gives the length before the cut: the SPAdes contig of the
[validation page](../about/validation.md#other-results), cut from 82,466 to 82,339 bp, is still
called `NODE_146_length_82466_cov_41.689394`. No setting turns the cut off, and the contigs as
they came stay in `mitochondria/contigs_mitochondrial_uncut.fasta`.

### What the self-comparison finds

BLAST compares each mitochondrial contig with itself. Besides the match of every base with itself,
a contig that holds its genome more than once matches itself a second time, on the same strand,
shifted by the length of one copy:

```text
contig:  |=========== copy 1 ===========|====== copy 2 (part) ======|
         1                              C                           L
match:   bases 1 to L-C are the same as bases C+1 to L
```

The shift, C, is the length of one copy, and L is the length of the contig. The match must reach
both ends of the contig, to within 500 bp, and cover at least 90 % of bases 1 to L-C, the part
that the contig holds twice. A repeat inside the genome also matches itself, but never from one
end of the contig to the other, so it is reported and never cut. A match shifted by less than
5,000 bp never counts as a copy either: fungal mitochondrial genomes are longer than that.

A reversed piece at one end, a fold-back, matches the stretch right next to it on the opposite
strand: a piece at the end mirrors the stretch just before it, and a piece at the start the
stretch just after it. The piece must reach the end of the contig, to within 500 bp, and its
mirror image must lie within 1,000 bp of it; a reversed repeat with a partner further away is a
repeat of the genome. Where the contig turns round at once, or within about 200 bp, BLAST can
report the piece and its mirror image as one match; such a match counts when it is at least
5,000 bp long, because a shorter one can be part of the genome. When the whole contig is the
genome followed by the same genome reversed, the second half is the reversed piece. The cut sets
the piece aside first and then looks for copies in the rest of the contig. Each contig gets one
of four verdicts:

| `verdict` | What the contig holds |
|---|---|
| `one_copy` | one copy of the genome, or a part of it |
| `overlapping_ends` | one copy whose two ends overlap, by less than 5 % of a copy |
| `more_than_one_copy` | more than one copy: the part beyond the first copy is at least 5 % of a copy long |
| `fold_back` | one copy with a reversed piece at one end |

A contig with both an extra copy and a reversed piece is `more_than_one_copy`, and its `fold_back`
column gives the piece.

!!! warning "When the genome itself ends in an inverted repeat"

    A few mitochondrial genomes hold an inverted repeat whose two halves lie close together. When
    the contig happens to begin or end at its border, the cut takes one half for a reversed piece
    and drops it: this is so for 9 of 773 published genomes of fungi, mostly for less than
    1,000 bp, once for 15,078 bp. The other half stays in the contig. So look at the column
    `fold_back` when you give FunFlux a finished genome in `contigs` mode; the contig as it came is
    in `mitochondria/contigs_mitochondrial_uncut.fasta`.

The copies of one genome can differ, through the assembler's errors or through a stretch that one
copy holds and the other does not. BLAST then reports several pieces with nearly the same shift,
with gaps between them. The cut joins pieces whose shifts differ by at most 1 % of a copy, or
100 bp when that is more, so that an insertion or a deletion between the copies does not hide
the copies, and it reports the gaps as differing stretches. The joined pieces together must cover
the 90 % above.

### Which copy is kept { #which-copy-is-kept }

The cut keeps one whole copy and drops the rest: the extra copy, the repeated end, the reversed
piece. Where the copies differ, each copy has its own version of the differing stretch, the bases
it holds there. Which copy the cut keeps depends on whether the copies differ over a stretch of at
least 100 bp, in either copy:

| The copies | Kept |
|---|---|
| differ over no stretch of 100 bp or more | the first copy, from the first base of the contig |
| differ over such stretches, and only the first copy's version of them matches the nuclear genome | the last copy, which ends at the last base of the contig and starts one copy's length before it (in a contig of 1.5 copies, half-way through the first copy): the first copy's version is nuclear DNA that the assembler joined into the mitochondrial contig |
| differ over such stretches, and only the later copy's version matches the nuclear genome | the first copy |
| differ over such stretches in any other way, for example when both versions match the nuclear genome, or neither does | none: the contig is not cut ([below](#when-nothing-is-cut)) |

With a reversed piece, the first and the last base are those of the contig without the piece. A
version of a stretch matches the nuclear genome when BLAST matches at least 80 % of its bases to
`contigs_final.fasta` at 95 % identity or more. A difference shorter than 100 bp is not tested,
because under the e-value cut-off of the cut, 1e-20, BLAST cannot be relied on to report matches
that short. (The e-value is the number of matches as good as this one that BLAST expects to find
by chance, so the lower the cut-off, the stricter it is.) Such a difference counts among the
scattered differences that the flag `copies_not_identical` reports ([Flags](#flags)).

!!! example "Nuclear DNA in one copy: *Cordyceps cateniannulata* GXU-8616"

    hifiasm assembled the PacBio HiFi reads of the
    [validation page](../about/validation.md#hifi-assembly) into a circular mitochondrial contig
    of 49,194 bp: two copies of 24,597 bp. The copies differ over one stretch of 558 bp: bases
    16,639 to 17,196 of the contig, in the first copy, and bases 41,236 to 41,793, in the second.
    The first copy's version matches a nuclear contig over 557 of its 558 bp at 100 % identity,
    and the second copy's version matches nothing in the nuclear genome. The cut keeps the second
    copy, bases 24,598 to 49,194. Flye, on the same reads, assembled the mitochondrion as one
    circular contig of 24,597 bp, and the kept copy is the same sequence, base for base, started
    at another point of the circle.

### When nothing is cut { #when-nothing-is-cut }

The cut leaves a contig exactly as it came, and flags it, in three cases:

| Case | Reason |
|---|---|
| the copies are less than 99 % identical | an assembler's errors do not make two copies of one genome that different, so the "copies" may be something else |
| the copies differ over a stretch of at least 100 bp, and the nuclear matches do not settle which copy to keep: for example, both versions match the nuclear genome, or neither does | the nuclear genome does not show which version is right |
| `illumina` mode, and anything but two ends that overlap exactly | SPAdes does not go round a circle twice (next paragraph) |

The identity is measured over the joined pieces, so it leaves the differing stretches out: the two
copies of the GXU-8616 contig are 100 % identical outside their one differing stretch.

In `illumina` mode the cut removes only an exact overlap of the two ends. SPAdes builds contigs
from overlapping words of k bases, the largest k being 127 by default
([`spades_kmers`](../reference/configuration.md#spades_kmers)). At the two ends of a closed circle
SPAdes leaves an overlap whose length is the largest k: the B05.10 contig of the validation page,
assembled with the default, overlaps by exactly 127 bp. Exact means one BLAST match at 100 %
identity from the first base of the contig to its last. SPAdes does not go round a circle twice,
so anything else on a SPAdes contig is left as it came, for a person to look at. In `contigs`
mode, where FunFlux does not know the assembler, the cut works as in the long-read modes.

The flags of a contig that was not cut say what is still in it (`extra_copy_not_removed`,
`end_overlap_not_removed`, `reversed_piece_not_removed`), and its note gives the reason and the
bases that one copy would be. To take those bases yourself, cut them out of the uncut file with
samtools, which FunFlux's `minimap` environment holds (in `illumina` mode its `bowtie`
environment): `--list-conda-envs` prints the environment's folder, for `conda activate <folder>`
([Conda environments](../reference/running.md#conda-environments)). In the sample's folder,
`02.assembly/{sample}/`:

```bash
samtools faidx mitochondria/contigs_mitochondrial_uncut.fasta '<contig>:<start>-<end>' > one_copy.fasta
```

samtools first writes an index beside the FASTA file, `contigs_mitochondrial_uncut.fasta.fai`, so
the folder must be writable.

### Flags { #flags }

The checks are not proof, so the cut flags whatever needs a person's eye. Each flag shows in three
places: as a word in the `flags` column of the copy table, as a sentence in its `note` column, and
as a `[FunFlux] WARNING` line, written to `logs/cut_mitochondria_to_one_copy_{sample}.log` and
copied to the console. A flag does not stop the run, and a contig can have several.

On a cluster, when Snakemake sends each step to Slurm, what a step prints on the console goes to
that job's Slurm log instead, and the plugin deletes the logs of jobs that succeeded
([Run A](../reference/running.md#cluster-run-a)). There, read the flags in the copy table or in
the step's log in `logs/`.

| Flag | Meaning | What to do |
|---|---|---|
| `copies_differ` | the copies differ over a stretch of at least 100 bp; the note gives the stretch, which version matches the nuclear genome, and which copy was kept, or that nothing was cut. The cut weighs such stretches only when the copies are at least 99 % identical and the mode is not `illumina`; a contig left uncut for one of those reasons gets no `copies_differ`, but its stretches are in `differing_stretches` all the same | check the stretch: the nuclear matches are in `mitochondria/mitochondrial_nuclear_hits.tsv` |
| `copies_not_identical` | the contig was cut, but the copies differ at some scattered bases, so at those places the kept copy may hold the wrong base | the note gives about how many bases differ. Where the exact sequence matters, map the reads to the one-copy sequence and polish it again, for example with Medaka for ONT reads or Polypolish for Illumina reads: with one copy, the reads of the part that was doubled all map to the same place |
| `extra_copy_not_removed` | the contig still holds more than one copy; the note says why and which bases one copy would be | compare those bases with a published mitochondrial genome of the species, if there is one, and take them yourself ([above](#when-nothing-is-cut)) |
| `end_overlap_not_removed` | the two ends still overlap; the note gives the overlap, why it was not removed, and which bases one copy would be | as for `extra_copy_not_removed` |
| `reversed_piece_not_removed` | the reversed piece at one end is still in the contig; the note gives the piece, why it was not removed and, for a contig without an extra copy, which bases the contig would be without it | as for `extra_copy_not_removed` |
| `long_repeat` | a repeat of at least 5,000 bp that is neither a whole copy nor a reversed end piece: an extra copy that differs too much to be recognised, such as two copies that differ by an insertion longer than 1 % of a copy, or a real repeat of the genome | compare the contig's length with a published mitochondrial genome of the species: about twice as long points to an extra copy; the `longest_internal_repeat` column gives the repeat's place |
| `circle_not_shown` | neither the assembler nor the sequence shows that the contig closes into a circle, so the genome in it may be incomplete | compare the length with a published mitochondrial genome of the species. In `illumina` and `contigs` mode the assembler gives no circle mark, so every contig with the verdict `one_copy` or `fold_back` gets this flag |
| `several_mitochondrial_contigs` | the sample has more than one mitochondrial contig: the genome may be in pieces, or one contig may be another version of the same genome | add up the lengths and compare them with a published mitochondrial genome: on the B05.10 reads of the validation page, Flye gave the genome as two contigs, of 79,494 and 2,842 bp. In `longread` and `hybrid`, the choice tells pieces from versions: the `version_contigs` column of the [choice table](#the-choice-table) names a contig that is another version of a longer one. When versions stay in the file, keep only one of them by hand ([Pieces or versions](#pieces-or-versions)) |

In `longread` and `hybrid`, the second assembly often settles what these flags point to
([A second assembly from the reads](#reassembly)). When the choice keeps it, `kept` is
`reassembly` in the [choice table](#the-choice-table), and the contigs the cut flagged are no
longer in `contigs_mitochondrial.fasta`. Six of the cut's flags then need no action, because the
second assembly is one circular contig with one copy, assembled afresh from the reads:
`several_mitochondrial_contigs`, `circle_not_shown`, `copies_not_identical`,
`extra_copy_not_removed`, `end_overlap_not_removed` and `reversed_piece_not_removed`. A
`copies_differ` or `long_repeat` flag is still worth a look: the five checks do not show which
version of a differing stretch the second assembly holds, or whether a long repeat is real. When
the choice keeps the cut, every flag stands as this table says. Either way, the copy table and
the cut's WARNING lines show what the cut found, and the choice's NOTE line names the cut's flags.

### The copy table { #the-copy-table }

`mitochondria/mitochondrial_copies.tsv` has one row per mitochondrial contig, in FASTA order, and
only its header line when there is none.

| Column | Content |
|---|---|
| `contig` | contig name, the same in both FASTA files |
| `length` | contig length as it came, in the uncut file (bp) |
| `verdict` | `one_copy`, `overlapping_ends`, `more_than_one_copy` or `fold_back` ([above](#what-the-self-comparison-finds)) |
| `copies` | how many copies the contig holds: its length without a reversed end piece, divided by `copy_length`; two decimals |
| `copy_length` | the length of one copy (bp): the shift of the longest of the joined self-matches, or, for a contig of one copy, its length without a reversed end piece. When an insertion makes the copies differ in length, the kept copy, `final_length`, can be that much longer or shorter |
| `duplicated_bp` | bases beyond one copy, a reversed end piece not counted |
| `copy_identity` | identity between the copies over the joined pieces (%), three decimals; empty for one copy |
| `joined_pieces` | how many self-matches with the same shift were joined; `0` for one copy |
| `differing_stretches` | the stretches where the copies differ, separated by `;`, each written as copy 1's bases `=` the later copy's bases, for example `16639-17196=41236-41793`. `none` on one side means that this copy has no bases there, because the other copy carries an insertion, for example `none=50001-50060`. Empty when the copies differ over no stretch, and for one copy |
| `nuclear_match` | for each differing stretch, in the same order, which version matches the nuclear genome: `copy1` (only the first copy's), `copy2` (only the later copy's), `both`, `neither`, or `not_tested` for a stretch shorter than 100 bp |
| `fold_back` | the reversed end piece, for example `end 123369-139240 (15872 bp)`, or `start 1-5000 (5000 bp)` for a piece at the start; with a piece at each end, both pieces, joined by `and`; empty without one |
| `longest_internal_repeat` | the longest repeat that is neither a copy nor a reversed piece, with its two places, for example `480 bp direct, 1188-1667 = 27670-28149`; `inverted` for a repeat on the opposite strand |
| `circle` | `closed_by_assembler` (hifiasm or Flye marked the contig as circular), `shown_by_repeat` (overlapping ends or a second copy show that the sequence runs on from its end into its start) or `not_shown` |
| `action` | `unchanged` (one copy, nothing to cut), `cut_to_one_copy`, or `not_cut` (something to cut, but the evidence is not clear) |
| `kept_start`, `kept_end` | where, in the uncut contig, the bases written to the cut's FASTA file start and end |
| `final_length` | the length written to the cut's FASTA file (bp) |
| `flags` | the flags, separated by commas; empty when there is none |
| `note` | in sentences: what was found, what was done, and each flag |

The log has one NOTE line per contig and one WARNING line per flag, and the rule copies both to
the console. For the GXU-8616 contig above:

```text
[FunFlux] NOTE cut_mitochondria_to_one_copy GXU8616: ptg000011c (49194 bp): 2.00 copies of 24597 bp (100.000 % identical, 2 piece(s) joined); cut to one copy, bases 24598-49194 (24597 bp).
[FunFlux] WARNING cut_mitochondria_to_one_copy GXU8616: ptg000011c: copies_differ: the copies differ at 16639-17196=41236-41793 (each written as copy 1's bases = the later copy's bases), and only copy 1's version matches the nuclear genome: it is nuclear DNA joined into the contig, so the last copy (bases 24598-49194) was kept. The matches are in mitochondrial_nuclear_hits.tsv.
```

A sample without a mitochondrial contig gets one line,
`[FunFlux] NOTE cut_mitochondria_to_one_copy <sample>: no mitochondrial contig was set apart, so the one-copy FASTA is empty and the table holds its header only.`
With `mitochondria.mode: off` or `report` every sample gets this line, because nothing is set
apart, even when the screen table shows a confirmed contig. When an input cannot be used, the cut
stops with one
`[FunFlux] ERROR cut_mitochondria_to_one_copy <sample>: ...` line that names the file and the
reason ([Troubleshooting](../troubleshooting.md#other-stops-in-the-shared-stages)).

### On the public test data { #one-copy-test-data }

The cut was run on the fungal mitochondrial contigs that the runs of the
[validation page](../about/validation.md) had written to `contigs_mitochondrial.fasta`, all but
the contig of the GXU-8616 `hybrid` run, which was no longer available. The three contigs of
human mitochondrial DNA of the `illumina` run were left out, because FunFlux 2.1.0 and later do
not confirm them ([above](#foreign-mitochondrial)).

| Run | Contig as it came | Found | Done | Flags |
|---|---|---|---|---|
| B05.10, `longread` 136x, hifiasm | 139,240 bp | 1.50 copies of 82,349 bp and a reversed piece of 15,872 bp at the end | cut to bases 1 to 82,349 | `copies_not_identical` (about 6 bases) |
| B05.10, `longread` 136x, Flye | 79,494 and 2,842 bp | one copy each, no circle shown | kept as they are | `circle_not_shown` and `several_mitochondrial_contigs`, on both |
| B05.10, `longread` 42x + Medaka | 116,252 bp | 1.41 copies of 82,370 bp | cut to bases 1 to 82,370 | `copies_not_identical` (about 18 bases) |
| B05.10, `illumina` | 82,466 bp | the two ends overlap by 127 bp | cut to bases 1 to 82,339 | none |
| B05.10, `hybrid` | 122,980 bp | 1.49 copies of 82,369 bp | cut to bases 1 to 82,369 | `copies_not_identical` (about 1 base) |
| GXU-8616, `longread`, hifiasm | 49,194 bp, circular | 2.00 copies of 24,597 bp; one stretch of 558 bp differs, nuclear in the first copy | cut to bases 24,598 to 49,194, the second copy | `copies_differ` |
| GXU-8616, `longread`, Flye | 24,597 bp, circular | one copy | kept as it is | none |

The three B05.10 cuts from long reads cover the strain's published mitochondrial genome, KC832409
(82,212 bp), over its whole length, and no cut holds any part of it twice beyond the genome's own
repeats. The four cuts, 82,339 to 82,370 bp long, are 127 to 158 bp longer than KC832409, because
all four hold a stretch of 163 bp that KC832409 lacks, next to its base 1,152. Apart from that
stretch, the SPAdes cut lacks 39 bp of KC832409 in one place, where SPAdes closed the circle, and
the other three cuts are 5 to 26 bp shorter, through small differences spread along the genome.
The cuts are close to the one-copy circles that FunFlux 2.0.0 assembled from the ONT reads:
82,351 bp with hifiasm and 82,338 bp with Flye. None of the B05.10 contigs has a differing
stretch of 100 bp or more, so the first copy was kept each time. Flye's two B05.10 contigs make one
complete copy together, but the cut does not join contigs, so it flags them instead. The second
assembly then replaces them with one circle ([below](#reassembly-test-data)).

## A second assembly from the reads (longread, hybrid) { #reassembly }

The cut can only work with the contig that the assembler of the whole genome made. It cannot
join a circle that the assembler left in pieces, fill in a part of the circle that is missing,
or tell which copy is right where two copies differ and the nuclear genome does not say. Where
the copies differ at scattered bases, the copy it keeps may hold the wrong base at those places.
In `longread` and `hybrid` mode the reads of the mitochondrion are at hand, so FunFlux assembles
them again, on their own, and keeps that assembly when it passes five checks. On a small circle
whose reads are evenly deep, Flye usually closes the genome into one circular contig. Which of
the two was kept is in the `kept` column of the [choice table](#the-choice-table) and in the
choice's NOTE line.

!!! abstract "Terms used in this section"

    | | |
    |---|---|
    | **the second assembly** | the reads of the mitochondrion assembled again, on their own, by Flye, and polished with the same tools as the whole genome; the messages of FunFlux call it "the new assembly", and the choice table `reassembly` |
    | **main alignment** | the one place in the draft where the aligner puts a read best; a read can also have secondary alignments (other places it fits nearly as well) and supplementary ones (parts of the read aligned elsewhere) |
    | **NUMT** | a piece of mitochondrial DNA inserted into the nuclear genome |

### The steps { #reassembly-steps }

| Step | Rule | Does | Writes, in `02.assembly/{sample}/` |
|---|---|---|---|
| 1 | `collect_mitochondrial_reads` | takes every read whose main alignment lies on a confirmed mitochondrial contig, in the long reads' alignment to the draft (`contaminants/{sample}_map.bam`, the screen's [coverage track](decontamination.md#coverage-track)) | a temporary FASTQ file, deleted once step 2 has read it |
| 2 | `subsample_mitochondrial_reads` | Filtlong keeps the best of those reads, up to 100 times the total length of the cut's contigs in bases, with the same `min_length` and `length_weight` as for the whole genome ([Filtlong settings](../reference/configuration.md#longread-and-hybrid)) | `mitochondria/reassembly/reads_for_assembly.fastq` |
| 3 | `assemble_mitochondrion` | Flye assembles them, with the sample's read type (`--pacbio-hifi`, `--nano-hq` or `--nano-raw`, as for a whole-genome assembly with Flye) and 5 rounds of Flye's own polishing (`--iterations 5`) | `mitochondria/reassembly/flye/`, with `assembly.fasta` and `assembly_info.txt`, Flye's table of contigs |
| 4 | `polish_mitochondrion_medaka` | only for ONT samples whose whole genome Medaka polishes: Medaka, with the same model | `mitochondria/reassembly/medaka/consensus.fasta` |
| 5 | `polish_mitochondrion_polypolish` | `hybrid` only: Polypolish, with the same Illumina pairs as the whole genome | `mitochondria/reassembly/polypolish/polished.fasta` |
| 6 | `choose_mitochondrion` | BLAST of the cut's file against itself, which tells pieces of the genome from versions of it ([below](#pieces-or-versions)), and of the second assembly against itself and against the cut's file; then the five checks below | `mitochondria/contigs_mitochondrial_chosen.fasta` (the second assembly, or the cut's file unchanged), `mitochondria/mitochondrial_choice.tsv`, `mitochondria/reassembly/hits_between_cut_contigs.tsv`, `mitochondria/reassembly/self_hits.tsv`, `mitochondria/reassembly/hits_against_cut.tsv` |

Only main alignments count, so a nuclear read that carries a short piece of mitochondrial DNA, a
NUMT, has its main alignment on its nuclear contig and stays out. Filtlong ranks the reads by
length and quality. Long reads matter most here, because a read longer than a repeat of the
genome lets Flye tell the repeat's copies apart. When there are fewer bases than the target,
Filtlong keeps them all. In `longread`, a PacBio HiFi sample is not polished, as its whole genome
is not. The choice judges the last file of steps 3 to 5 that the sample has: Polypolish's in
`hybrid`, Medaka's when Medaka polishes the sample, and Flye's `assembly.fasta` otherwise. On the
B05.10 reads of the validation page, Flye took about two minutes on 8 threads.

### The five checks { #reassembly-checks }

The choice keeps the second assembly when all five checks pass. They are made in this order, and
the first one that fails gives the `reason` in the choice table:

| Check | Passes when | `reason` when it fails |
|---|---|---|
| 1. one contig | Flye made exactly one contig | `no_new_assembly` (no contig at all) or `several_contigs` |
| 2. a circle | Flye marked the contig as closed: `Y` in the column `circ.` of `assembly_info.txt` | `not_circular` |
| 3. one copy | the cut's copy check ([What the self-comparison finds](#what-the-self-comparison-finds)) finds one copy: no extra copy, no overlapping ends and no reversed piece | `not_one_copy` |
| 4. the same genome | at least 99 % of its bases lie in BLAST matches of at least 99 % identity to the cut's file | `differs_from_cut` |
| 5. the same length | its length differs from one copy of the genome, as the cut measured it, by at most 1 % of one copy or 100 bp, whichever is larger. One copy is the `copy_length` column of the copy table, added up over the cut's contigs, since the genome may be in more than one, but without a contig that is another version of a longer one ([Pieces or versions](#pieces-or-versions)) | `differs_from_cut` |

When all five pass, the `reason` is `passes_every_check`. Checks 4 and 5 give the same `reason`:
to see which failed, read `match_cover` and `length_difference` in the choice table, or the
WARNING line, which says what failed.

Checks 4 and 5 compare the second assembly with the cut, not with a published genome. The cut
comes from contigs that the screen confirmed as mitochondrial, so a second assembly that matches
it is the same genome. Two assemblies of the same reads should agree almost base for base: on the
four B05.10 runs [below](#reassembly-test-data), the second assembly and the cut were 99.977 to
99.988 % identical. A second assembly that passes checks 1 to 3, one circular contig with one
copy, but fails 4 or 5 thus means that one of the two assemblies is wrong somewhere, and the
choice cannot tell which. It keeps the cut and flags `reassembly_differs`. The other reasons are
ordinary outcomes of an assembly from a few hundred reads, so they give a NOTE line only (a step
that fails also writes a WARNING line, [below](#reassembly-failures)), and the cut's flags stand
as they are.

A second assembly that passes is written to `mitochondria/contigs_mitochondrial_chosen.fasta` under
the name of the cut's longest contig, followed by the words `reassembled_from_reads`:

```text
>ptg000029l reassembled_from_reads
```

The name is the cut's because the contig summary and the AMR screen know the mitochondrial
contigs by their names in the draft; the added words show that the sequence is new. When the cut
had more than one contig, the names of the others are no longer in the file, though the contig
summary still marks those contigs as mitochondrial. When a check fails, the cut's file is copied to
`mitochondria/contigs_mitochondrial_chosen.fasta` unchanged. Flye starts the circle at a point of
its own, so the second assembly can start at another place in the genome than the cut. The next
step, the [opening](#opening), lets either of them begin at the same place.

### Pieces or versions { #pieces-or-versions }

When the cut holds more than one contig, they can be pieces of one genome or versions of it.
Flye's assembly of the whole B05.10 genome left the mitochondrial circle in two pieces, of 79,494
and 2,842 bp, which make one copy together. An assembler can also give the same circle twice,
the second time with a few differences: two versions of the same genome. Pieces must be added up
to give one copy for check 5. Versions must not: one copy would come out about twice too long,
and a second assembly that is right would fail check 5 and be flagged `reassembly_differs`.

The choice tells them apart with a BLAST of the cut's file against itself, every contig against
every other, and goes through the contigs from the longest to the shortest. The longest counts
towards one copy (of two contigs of the same length, the first in the file). Each next contig is
a version when at least 99 % of its bases lie in BLAST matches of at least 99 % identity to the
contigs already counted, the same test as check 4, and counts towards one copy otherwise. Pieces
of one genome share only short stretches, such as a repeat or the bases where they meet: the two
B05.10 pieces match each other only over stretches of 86 to 109 bp, at 95.5 to 97.9 % identity,
so both count. A version is named in the
`version_contigs` column of the [choice table](#the-choice-table), and the NOTE line says:

```text
One copy by the cut leaves out <contig> (within <longer contig>): at least 99 % of its bases match the cut's longer contig(s) at 99 % identity or more, so it is another version of the same genome, not another piece of it.
```

Only whole contigs are left out, never parts of one. If the choice left out the matching parts
of a contig instead, two pieces that share a real repeat of the genome, one copy of the repeat in
each piece, would count the repeat only once, and a second assembly that wrongly holds the repeat
only once would pass check 5. Two versions
that are both in pieces, broken at different places, are therefore not fully recognised: a piece
of one version can overlap a counted piece of the other without lying within it, so both count,
and the stretch they share is in one copy twice. When that stretch is longer than check 5
allows, the choice keeps the cut and flags `reassembly_differs`.

When the choice keeps the cut, a version stays in `contigs_mitochondrial.fasta` next to the longer
contig. To keep the genome only once, delete the version by hand from
`mitochondria/contigs_mitochondrial_chosen.fasta` and run the workflow again, as described under
[Using the second assembly yourself](#reassembly-by-hand). Do this before you use the annotation:
FunFlux annotates every contig of the file, so each version adds its own tRNA genes and ORFs to the
tables, and the [copy number](#annotation-copy-number) comes out too low. Keep a contig with
`closed_by_assembler` in the `circle` column of the [copy table](#the-copy-table) or, when there is
none, one with `shown_by_repeat`.

!!! example "One genome in 34 contigs: a yeast with very many mitochondrial reads"

    From the ONT reads of *Diutina catenulata* (ERR17348184), hifiasm made 34 mitochondrial
    contigs: 25 whole copies of a genome of 22.0 kb and 9 parts of it. The reads cover this genome
    about 4,000 times. Flye could not assemble them, so the choice kept the cut. All contigs but the
    one that hifiasm had closed into a circle were then deleted from the file, and FunFlux repeated
    six steps, in about one minute:

    | | 34 contigs | one circle |
    |---|---|---|
    | length | 710,352 bp | 22,000 bp |
    | protein genes found | 14 of 15 | 14 of 15 |
    | tRNA genes | 808 | 25 |
    | copies per nuclear genome | 2 | 67 |

### When Flye or a polisher fails { #reassembly-failures }

A failed step of the second assembly does not stop the run. The step writes an empty result and
one `[FunFlux] WARNING` line to its log and the console, and the choice then keeps the cut, with
the reason `no_new_assembly`:

```text
[FunFlux] WARNING assemble_mitochondrion <sample>: Flye could not assemble the mitochondrial reads (exit status <N>; its messages are in <log>). The mitochondrion stays as the cut to one copy left it.
[FunFlux] WARNING polish_mitochondrion_medaka <sample>: Medaka could not polish the new assembly of the mitochondrion (exit status <N>, model '<model>'; its messages are in <log>). The mitochondrion stays as the cut to one copy left it.
[FunFlux] WARNING polish_mitochondrion_polypolish <sample>: Polypolish could not polish the new assembly of the mitochondrion (exit status <N>; the messages are in <log>). The mitochondrion stays as the cut to one copy left it.
```

A Medaka or Polypolish failure gives no second assembly at all, rather than an unpolished one.
Flye stops with an error, for example, when the reads are too few to assemble. Far too many reads
can have the same effect: when the cut holds many versions of the genome, reads are taken for the
length of all of them ([The steps](#reassembly-steps)). On the yeast reads of the example above,
Flye stopped after 75 minutes.

### The flag { #reassembly-flag }

The choice has one flag. Like the cut's flags, it shows as a word in the `flags` column of the
choice table, as a sentence in its `note` column, and as a `[FunFlux] WARNING` line, written to
`logs/choose_mitochondrion_{sample}.log` and copied to the console.

| Flag | Meaning | What to do |
|---|---|---|
| `reassembly_differs` | the second assembly is one circular contig with one copy of the genome, but less than 99 % of it matches the cut at 99 % identity (check 4), or its length differs from one copy, as the cut measured it, by more than 1 % or 100 bp, whichever is larger (check 5); one of the two assemblies is wrong somewhere, so the cut is kept | compare the two: the second assembly is the file the choice judged ([The steps](#reassembly-steps)), the cut is `mitochondria/contigs_mitochondrial_cut.fasta`. A published mitochondrial genome of the species, if there is one, shows which is right. When the cut holds more than one contig and the second assembly is much shorter than one copy by the cut, the cut's contigs may hold two versions of the genome that are both in pieces, which the choice does not fully recognise ([Pieces or versions](#pieces-or-versions)), and the second assembly is then the likelier to be right: `mitochondria/reassembly/hits_between_cut_contigs.tsv` shows where the cut's contigs match each other. To use the second assembly, see [Using the second assembly yourself](#reassembly-by-hand) |

### Using the second assembly yourself { #reassembly-by-hand }

No setting makes FunFlux keep the second assembly against the choice. After you have compared the
two, you can put it in place by hand: copy the file the choice judged
([The steps](#reassembly-steps)) over `mitochondria/contigs_mitochondrial_chosen.fasta`, and give
its contig the header line the choice would have written, the name of the cut's longest contig
followed by `reassembled_from_reads`. If Flye closed it into a circle (`reassembly_circular` is `Y`
in `mitochondria/mitochondrial_choice.tsv`), also write `reassembly` in the column `kept` of that
table: the opening and the annotation read there that the contig is a circle. Then run the workflow
again with the same command: Snakemake
re-runs the contig summary, the opening and the steps that follow it, the annotation and the AMR
screen among them. A later run that repeats the choice, for
example after a change to the screen's settings, writes both files again.

To assemble the kept reads again yourself, for example with other settings, run Flye as FunFlux
does, with the sample's read type ([Flye](../modes/longread.md#flye)) in place of `--nano-hq`:

```bash
flye --nano-hq 02.assembly/<sample>/mitochondria/reassembly/reads_for_assembly.fastq \
    --out-dir flye_by_hand --threads 8 --iterations 5
```

### The choice table { #the-choice-table }

`mitochondria/mitochondrial_choice.tsv` has one row per sample, and only its header line when the
sample has no mitochondrial contig.

| Column | Content |
|---|---|
| `sample` | the sample name |
| `kept` | `reassembly` (the second assembly) or `cut` (the cut's file, unchanged) |
| `reason` | the check that decided, in one word ([The five checks](#reassembly-checks)) |
| `cut_contigs`, `cut_length` | how many contigs the cut's file holds, and their total length (bp) |
| `one_copy_length` | one copy of the genome by the cut: the `copy_length` column of the copy table, added up over the cut's contigs that are not versions of a longer one (bp) |
| `version_contigs` | the cut's contigs that one copy leaves out as versions of a longer contig ([Pieces or versions](#pieces-or-versions)), separated by commas, or empty |
| `reads_used`, `bases_used` | how many reads Flye assembled, and their total length in bases |
| `polishing` | what polished Flye's assembly: `medaka`, `polypolish`, `medaka,polypolish` or `none` |
| `reassembly_contigs`, `reassembly_length` | how many contigs the second assembly holds (`0` when there is none), and their total length (bp) |
| `reassembly_circular` | `Y` when Flye closed the contig into a circle, `N` when not |
| `reassembly_verdict` | the copy check's verdict on the contig: `one_copy`, `overlapping_ends`, `more_than_one_copy` or `fold_back` |
| `match_cover` | the share of its bases that lie in BLAST matches of at least 99 % identity to the cut's file (%), two decimals |
| `match_identity` | the identity of those matches, weighted by their length (%), three decimals |
| `length_difference` | its length minus `one_copy_length` (bp) |
| `flags` | `reassembly_differs`, or empty |
| `note` | in sentences: what was kept and why, the cut's contigs left out as versions, from how many reads, and the cut's flags |

The columns from `reassembly_circular` to `length_difference` are filled only when the second
assembly is one contig.

The log has one NOTE line, and one WARNING line when the flag is raised, and the rule copies both
to the console. For the B05.10 `hybrid` run of the validation page:

```text
[FunFlux] NOTE choose_mitochondrion B0510: kept the new assembly, written as ptg000029l: one circular contig of 82377 bp with one copy of the genome, 99.988 % identical to the cut over 100.00 % of its length, and 8 bp longer than one copy by the cut (82369 bp). The new assembly was made from 160 reads (8253508 bases, about 100 times one copy) by Flye, then polished with Polypolish. The cut's flags (copies_not_identical) describe the contig(s) the new assembly replaces.
```

A sample without a mitochondrial contig gets one line,
`[FunFlux] NOTE choose_mitochondrion <sample>: no mitochondrial contig was set apart, so the mitochondrial genome file is empty and the table holds its header only.`
When an input cannot be used, the choice stops with one
`[FunFlux] ERROR choose_mitochondrion <sample>: ...` line that names the file and the reason
([Troubleshooting](../troubleshooting.md#other-stops-in-the-shared-stages)).

### On the public test data { #reassembly-test-data }

On the reads of the four B05.10 runs with ONT reads of the validation page, the second assembly
passed every check and was kept:

| Run | The cut | Reads assembled | Second assembly | Identical to the cut |
|---|---|---|---|---|
| B05.10, `longread` 136x, hifiasm | one contig, 82,349 bp | 160 | one circle, 82,350 bp | 99.984 %, over 100 % of its length |
| B05.10, `longread` 136x, Flye | two contigs, 79,494 and 2,842 bp | 160 | one circle, 82,349 bp | 99.982 %, over 100 % |
| B05.10, `longread` 42x + Medaka | one contig, 82,370 bp | 232 | one circle, 82,371 bp, polished with Medaka | 99.977 %, over 100 % |
| B05.10, `hybrid` | one contig, 82,369 bp | 160 | one circle, 82,377 bp, polished with Polypolish (the run skips Medaka) | 99.988 %, over 100 % |

The whole `longread` 136x run was later made again with FunFlux 2.2.0, from the same reads. Its
second assembly, from 160 reads, was one circle of 82,348 bp, 99.986 % identical to the cut.

In the Flye run, the second assembly closes the circle that Flye's whole-genome assembly had left
in two pieces, which the cut could only flag. Both the cut and the second assembly of every run
cover the strain's published mitochondrial genome, KC832409 (82,212 bp), over its whole length.
Over the BLAST matches of at least 1 kb, each of them has one mismatch against KC832409 (one base
that differs), except the cut of the 42x run, which has five. They also differ from KC832409 by
gap openings: places where one sequence holds bases that the other lacks. All but two of the gap
openings lie in runs of the same base, where ONT reads make most of their errors, and Polypolish,
which corrects with Illumina reads, leaves the fewest.

| Run | Gap openings against KC832409: the cut | The second assembly |
|---|---|---|
| `longread` 136x, hifiasm | 20 | 22 |
| `longread` 136x, Flye | 31 | 22 |
| `longread` 42x + Medaka | 15 | 8 |
| `hybrid` | 7 | 2 |

In three of the four runs the second assembly is closer to KC832409 than the cut, and in the
fourth it has two gap openings more. The second assembly is not yet tested on PacBio HiFi reads.

## The genetic code { #genetic-code }

Rule `mitochondrial_genetic_code` works out which genetic code the sample's mitochondrion uses,
and writes it to `mitochondria/mitochondrial_genetic_code.tsv`. Three steps read that table: the
opening, which finds the gene `cox1` with the code ([Where a circle begins](#opening)); the
annotation of the mitochondrial genome, which finds and translates its genes with it
([The annotation of the mitochondrial genome](#annotation)); and, when it is on, the AMR screen,
which translates the mitochondrial gene for cytochrome *b* with it
([Two runs](amr.md#two-runs)).

The rule runs only where the screen runs, because it reads the screen table
([Where it runs](#where-it-runs)). Without the screen, as in `contigs` mode by default, there is
no `mitochondrial_genetic_code.tsv`, and with `genetic_code: auto` the AMR screen uses code 3 for
the four species of the family Saccharomycetaceae in its database and code 4 for every other
species.

Two codes cover the mitochondria of nearly all fungi. NCBI records which one each taxon uses:

| Code | NCBI name | Differs from the standard code, code 1 | Used by, as NCBI records it |
|---|---|---|---|
| 4 | Mold Mitochondrial | UGA is tryptophan instead of a stop | most fungi: nearly all filamentous fungi, and many yeasts, among them *Candida albicans*, *Yarrowia lipolytica*, *Komagataella pastoris* and *Schizosaccharomyces pombe* |
| 3 | Yeast Mitochondrial | UGA is tryptophan, AUA methionine and CUN threonine | *Saccharomyces* and every other species of the family Saccharomycetaceae except *Kluyveromyces lactis*, among them *Nakaseomyces glabratus* and *Kluyveromyces marxianus*; also some other budding yeasts, such as *Hanseniaspora*, *Wickerhamomyces* and *Saccharomycopsis* |

NCBI records other codes for a few fungi: code 1, the standard code, for *Rhizopus* (and for the
Microsporidia, which have no mitochondrial genome), and code 16 for a few chytrids, such as
*Synchytrium endobioticum* and *Spizellomyces punctatus*. The look-up follows NCBI, so it gives
these codes too, where the default, code 4, would be wrong. In the NCBI taxonomy of July 2026,
195,888 of the 200,316 fungal species (97.8 %) have code 4, and 2,566 (1.3 %) code 3.

### Where the code comes from { #genetic-code-source }

With the default, `genetic_code: auto`, the look-up tries four sources in turn and takes the
first one that gives a code:

| Order | Source | `source` in the table | Gives a code when |
|---|---|---|---|
| 1 | the organism of the best direct hit of a confirmed mitochondrial contig (the screen table's `best_mito_taxids`), the longest contig first | `best_hit` | the taxonomy gives a code for that organism. When BLAST lists several taxonomy IDs for the hit, those with a code in the taxonomy must all give the same one; if not, the next contig is tried |
| 2 | the species in column 2 of the [annotation parameter table](../reference/configuration.md#annotation-parameter-table): the name as written, then its first two words, for a name with a strain after it. Each is looked for among the scientific names of the taxonomy first, then among its synonyms | `species` | the taxonomy holds the name, with a code |
| 3 | the genus of that species, its first word | `genus` | the species itself is not in the taxonomy, for example because it was described after the taxonomy was made |
| 4 | code 4, the code of most fungi | `default` | none of the above gives a code; the console line is then a WARNING |

The best hit comes first because it is a published mitochondrial genome, usually of the same
species or a close relative, and NCBI records its code. The species name comes second, because it
gives the wrong code when the sample is misnamed, and none when the taxonomy does not know the
name. When the two give different codes, the best hit's is used and a WARNING says so.

Only contigs of the class `confirmed_mitochondrial` count. With `mitochondria.mode: report`, the
screen table still classes contigs `confirmed_mitochondrial`, though `confirmed_mitochondrial.ids`
stays empty, so their best hits are used. With `off`, every contig is `not_screened`, and the
code comes from the species.

The species name is looked up without regard to capitals, and an underscore is read as a space,
so `Botrytis_cinerea` works too. Synonyms count, so an older name finds the species under its
current name: `Candida glabrata` finds *Nakaseomyces glabratus*, code 3, whereas its old genus,
*Candida*, has code 4. The `note` column then gives the current name. A name that NCBI uses in two
kingdoms, as some genus names are, is read as the fungus; a name that belongs to several fungi
gives a code only when they all have the same one.

A number in `genetic_code` is used as it is, for every sample of the run, and `source` reads
`setting`. The look-up still runs, and the console line and the `note` column say what it found,
so that a slip in the number shows ([Messages](#genetic-code-messages)). With `auto`, each sample
gets its own code, but a number cannot be set per sample: to give one sample of a mixed batch a
number of its own, run it on its own, with its own configuration and output folder. A changed
`genetic_code` runs the look-up again, then `open_mitochondrion_at_cox1`, `annotate_mitochondrion`,
`draw_mitochondrion_map` and the MultiQC report and, when the AMR screen is on, `amr_chroquetas`;
nothing else.

The look-up reads `nodes.dmp` and `names.dmp`, the NCBI taxonomy files beside `core_nt`
([NCBI core_nt and taxonomy files](../getting-started/databases.md#core-nt)), so it needs nothing
that the screen does not already need. It takes about 5 s and 0.4 GB of memory per sample; 7 s
when the species name is found as a synonym, because the current name is then read in a second
pass.

### The genetic code table { #the-genetic-code-table }

`mitochondria/mitochondrial_genetic_code.tsv` has a header line and one row:

| Column | Content |
|---|---|
| `sample` | the sample name |
| `genetic_code` | the number of the NCBI genetic code |
| `code_name` | its NCBI name, in full: for code 4, `Mold Mitochondrial; Protozoan Mitochondrial; Coelenterate Mitochondrial; Mycoplasma; Spiroplasma` |
| `source` | `best_hit`, `species`, `genus`, `default` or `setting` ([Where the code comes from](#genetic-code-source)) |
| `organism` | what gave the code: the scientific name of the best hit's organism, or the name from the annotation table that matched, as written there; empty for `default` and `setting` |
| `taxid` | the NCBI taxonomy ID of that organism or name; empty for `default` and `setting` |
| `note` | in a sentence or two: where the code came from (for a synonym, also the current name), and what the checks below found |

### Messages { #genetic-code-messages }

The log has one line with the code and where it came from, and the rule copies it to the console.
It is a NOTE when the code was worked out or set. For the B05.10 `hybrid` run of the validation
page ([On the public test data](#genetic-code-test-data)):

```text
[FunFlux] NOTE mitochondrial_genetic_code B0510: code 4 (Mold Mitochondrial). From the best mitochondrial BLAST match of contig ptg000029l: Botrytis cinerea B05.10 (taxid 332648).
```

With a number in `genetic_code`, the NOTE says that the code was set, and which code the taxonomy
gives. When the two differ, check the number: the line stays a NOTE, because the code is then
yours. With `genetic_code: 3` for the same run:

```text
[FunFlux] NOTE mitochondrial_genetic_code B0510: code 3 (Yeast Mitochondrial). Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives code 4 for this sample. From the best mitochondrial BLAST match of contig ptg000029l: Botrytis cinerea B05.10 (taxid 332648).
```

When nothing gives a code, the line is a WARNING, because code 4 is then only a guess. A
misspelt or unknown species name is the usual cause. Here the name is misspelt, and no contig was
confirmed:

```text
[FunFlux] WARNING mitochondrial_genetic_code B0510: code 4 (Mold Mitochondrial) is used, the code of most fungi, because the mitochondrial genetic code could not be worked out: no contig was confirmed as mitochondrial, and the NCBI taxonomy has no code for 'Botritis cinerea' or its genus. Check the species name in the annotation table; if it is right and your fungus uses another code, set parameters.mitochondria.genetic_code.
```

Correct the name in the annotation table first: the same name goes into the GenBank files and,
with the AMR screen on, chooses the species of the resistance database. If the name is right and
your fungus uses another code, set `genetic_code` to its number.

With `genetic_code: auto`, more lines can follow the first one. They flag a finding to check, but
do not change the code. A number in `genetic_code` gives that code to every sample of the run
([Where the code comes from](#genetic-code-source)).

| Line | Meaning | What to do |
|---|---|---|
| `[FunFlux] WARNING mitochondrial_genetic_code <sample>: the best mitochondrial BLAST match, <organism>, uses code <N>, but the species in the annotation table, <name>, uses code <M>. ...` | the best hit and the species name disagree: the sample may be misnamed, or the contig may be another organism's mitochondrion. The best hit's code, `<N>`, is used | read `best_mito_title` in the screen table, and check the species name. If the hit is the sample's own mitochondrion, correct the name; if it is not, set `genetic_code` |
| `[FunFlux] WARNING mitochondrial_genetic_code <sample>: the confirmed mitochondrial contigs match organisms with different codes (...). ...` | the sample may hold the mitochondria of two organisms. The code of the best hit of the longest confirmed contig is used | read `best_mito_title` of each confirmed contig in the screen table; if the longest one is another organism's, set `genetic_code` |
| `[FunFlux] NOTE mitochondrial_genetic_code <sample>: the screen table has no best_mito_taxids column ...` | the screen table was made by FunFlux 2.1.0 or older, and the run did not make it again, so the code comes from the species name, not from the best hit | nothing, if the species name is right. Making the screen table again would give the best hit's code, but it runs every step after the screen again, the annotation among them; setting `genetic_code` is quicker |

When an input cannot be used, the rule stops with one
`[FunFlux] ERROR mitochondrial_genetic_code <sample>: ...` line that names the file and the reason,
for example a screen table without its columns
([Troubleshooting](../troubleshooting.md#other-stops-in-the-shared-stages)).

### On the public test data { #genetic-code-test-data }

These tests check that FunFlux finds the right genetic code, on real runs and from species names
alone.

The look-up was tried on the screen tables of six runs of *Botrytis cinerea* B05.10 and one of
*Cordyceps cateniannulata* GXU-8616, all from the public data of the
[validation page](../about/validation.md). All seven were made before this step existed, so their
screen tables had no `best_mito_taxids` column. Each table was made again by the screen of FunFlux
2.2.0, from the run's own BLAST table and draft assembly, and its calls matched the stored ones.
The look-up then gave code 4 every time, the code NCBI records for both species:

| Run | Made with | Confirmed mitochondrial contigs | Code | From |
|---|---|---|---|---|
| B05.10, the four runs with ONT reads of the validation page: `longread` 136x, `longread` 136x with Flye, `longread` 42x with Medaka, and `hybrid` | FunFlux 2.1.0 | one per run; two in the run with Flye, of 79,494 and 2,842 bp | 4 | the best hit, *Botrytis cinerea* B05.10 (taxid 332648); with Flye, that of the longer contig |
| B05.10, `illumina`, with the Illumina reads of the validation page | FunFlux 2.1.0, in a run of its own, not on the validation page | one | 4 | the best hit, *B. cinerea* B05.10 |
| B05.10, `contigs` with the screen on, on the published assembly GCF_000143535.2, which holds the 18 chromosomes but no mitochondrion | FunFlux 2.1.0, in a run of its own, not on the validation page | none | 4 | the species, *Botrytis cinerea* (taxid 40559) |
| GXU-8616, `longread` with the PacBio HiFi reads | a development version of FunFlux 2.2.0, from before this step | one | 4 | the best hit, *C. cateniannulata* (taxid 983339): the published mitochondrial genome of the same isolate |

None of these fungi uses code 3. With no confirmed contig, on the species name alone and the
NCBI taxonomy of July 2026, the look-up gives:

| Species in the annotation table | Code | `source` | Comment |
|---|---|---|---|
| `Saccharomyces cerevisiae` | 3 | `species` | |
| `Candida glabrata` | 3 | `species` | a synonym of *Nakaseomyces glabratus* (taxid 5478); its old genus, *Candida*, has code 4 |
| `Kluyveromyces lactis` | 4 | `species` | the one species of the Saccharomycetaceae with code 4 |
| `Hanseniaspora uvarum` | 3 | `species` | a budding yeast outside the Saccharomycetaceae |
| `Candida albicans` | 4 | `species` | |
| `Rhizopus oryzae` | 1 | `species` | a synonym of *Rhizopus arrhizus* (taxid 64495) |
| `Synchytrium endobioticum` | 16 | `species` | a chytrid |
| `Botritis cinerea`, misspelt | 4 | `default` | with the WARNING above |

Each look-up took 5 s, or 7 s for a synonym.

## Where a circle begins { #opening }

A circle has no first base, but a FASTA file needs one. An assembler writes a circular genome from
wherever it happened to open the circle, and on either strand. The genome can then begin inside a
gene, which is cut in two, one piece at each end of the contig: opened at a random place, about two
of three fungal mitochondrial genomes have a gene cut like this
([below](#opening-test-data)). And two samples of one species begin at different genes and may run in
opposite directions, so their sequences and maps cannot be compared side by side.

The opening, rule `open_mitochondrion_at_cox1`, therefore lets a closed circle begin at the same
place in every sample: 50 bases before `cox1`, the gene of subunit 1 of the cytochrome *c* oxidase,
which nearly every fungal mitochondrial genome has. A circle on which the beginning of that gene is
not found stays as it is ([below](#opening-not)). The step runs in every mode with the screen:

1. miniprot, a program that aligns proteins to a genome, searches each circle with the `cox1`
   proteins of about 300 fungi, from the [reference data](#annotation-reference-data) of the
   annotation. The position of the gene is worked out as in the annotation
   ([What is found, and how](#annotation-how)).
2. The circle is written again from 50 bases before the gene on, in the direction of the gene. When
   `cox1` lies on the − strand, the contig is written as its reverse complement. `cox1`, as the
   annotation places it, then begins at position 51 and reads from left to right.

No base is added, removed or changed: it is the same circle, written from another starting point.
Contig names and FASTA headers stay as they were. There is no setting for this step, and it takes a
few seconds per sample.

This starting point is FunFlux's own choice, not a convention: published mitochondrial genomes of
fungi begin at different genes. In about a quarter of the circular ones in RefSeq (December 2026),
the first gene is that of the large rRNA, `rnl`, and in about as many it is `cox1`, so bring your
genome and a published one to the same start and strand before you compare positions.

The 50 bases leave room for an error: the gene is found by comparison with other fungi, so its first
base is not always found exactly. In the tests [below](#opening-test-data) it lay more than 10
codons from that of the published record in 16 % of the genomes, mostly too early, which cuts
nothing off. A larger distance would cut other genes more often: in most *Aspergillus* species, for
example, a tRNA gene ends 76 to 89 bases before `cox1`.

### When a contig keeps its beginning { #opening-not }

| The contig keeps its beginning when | Because |
|---|---|
| it is not shown to be a circle | its two ends are real ends, or not known, and joining them would invent sequence |
| no `cox1` is found on it, or only a weak match | there is no place to open it at |
| the beginning of `cox1` is not found: the best reference protein matches the gene only from its amino acid 11 or later | the first exon may be missing from the match, and the circle could then be opened inside the gene |
| miniprot fails | the run goes on, with a `[FunFlux] WARNING` line: where a circle begins changes nothing in the genome |

For a circle, nothing has to be done: the genome is complete. A gene can still run across
position 1, and the annotation finds it whole all the same
([Circular contigs](#annotation-circular)).

### The files { #the-opening-table }

| File, in `02.assembly/{sample}/` | Content |
|---|---|
| `contigs_mitochondrial.fasta` | the mitochondrial genome that the later steps read: the annotation and, when it is on, the AMR screen, for cytochrome *b* ([Two runs](amr.md#two-runs)); an empty file when there is no mitochondrial contig |
| `mitochondria/mitochondrial_opening.tsv` | one row per contig: what was done, and why |

The columns of the table:

| Column | Content |
|---|---|
| `contig`, `length` | the contig and its length (bp) |
| `circular` | `yes` for a closed circle, otherwise `no` |
| `opened` | `at_cox1`, or `as_it_was` when the contig keeps its beginning |
| `first_base` | the position, in the file before the opening, of the base that is position 1 now; `1` when nothing changed |
| `direction` | `same`, or `reversed` when `cox1` lay on the − strand |
| `note` | in a sentence, what was done and why. The annotation's summary repeats it |

The file before the opening is `mitochondria/contigs_mitochondrial_chosen.fasta` in `longread` and
`hybrid`, and `mitochondria/contigs_mitochondrial_cut.fasta` in the other modes. To find a position
of that file in `contigs_mitochondrial.fasta`, take the old position minus `first_base`, or
`first_base` minus the old position when the direction is `reversed`. Add the contig's length when
the result is negative, and then add 1. The other way round, the old position is `first_base` plus
the new one minus 1, or `first_base` minus the new one plus 1 when `reversed`; add or subtract the
contig's length when the result lies outside the contig.

For example, with a contig of 80,000 bp, `first_base` 45501 and the direction `same`, the old
position 50000 is now 50000 − 45501 + 1 = 4500, and the old position 1000 is now 1000 − 45501 +
80000 + 1 = 35500.

### Tests { #opening-test-data }

The step was tried on the 745 circular mitochondrial genomes of fungi on which the annotation was
tested ([below](#annotation-test-genomes)). The proteins of a species were never used to find its
own `cox1`:

| | Genomes |
|---|---|
| Opened before `cox1` | 682 of 745 (92 %) |
| Left as they were, as the beginning of `cox1` was not found | 61 |
| Left as they were, without a `cox1` | 2 |

Each opened genome was compared with the genes of its RefSeq record, introns included:

| Opened before `cox1`, 682 genomes | Genomes |
|---|---|
| No gene of the record is cut | 661 (97 %) |
| `cox1` is cut: the record lets it begin more than 50 bases earlier | 12 (2 %) |
| Only another gene is cut, a tRNA gene in 6 of them | 9 (1 %) |

Opened at a random place, 65 % of the genomes would have a gene cut. The distance of 50 bases is a
compromise between the two errors in the table. Another gene of the record ends within 50 bases
before `cox1` in 2 % of the species, but within 100 bases in 12 %.

Each genome was then opened a second time, written from half-way round its circle. The result was
the same both times: the same file, or the circle left as it was.

In the [two runs of the whole workflow](#annotation-test-runs), the annotation found the same genes,
introns and proteins, at the same bases, before and after the opening; only the approximate end of
one rRNA gene moved, by one base. In *Botrytis cinerea* B05.10 the contig kept its direction; in
*Cordyceps cateniannulata*, `cox1` lay on the − strand, and the contig was reversed. In other
genomes details can differ: the group of an intron, the pieces of an rRNA gene or the end of a tRNA
gene, because the filters of cmsearch and tRNAscan-SE, the programs that find them, depend on the
sequence around a match. A poor gene model can change as well.

## The annotation of the mitochondrial genome { #annotation }

The nuclear gene predictors cannot annotate a mitochondrial genome: they know neither its genetic
code nor its introns, which belong to group I or group II and splice by rules of their own. A
fungal mitochondrial genome carries a well-known set of genes, though: up to 15 protein genes, the
two rRNA genes and about 25 tRNA genes. FunFlux therefore finds them by comparison with the same
genes of other fungi, with tools made to search for known genes. The result goes to
`04.annotation/{sample}/mitochondrion/`, next to the annotation of the nuclear genome but made
apart from it: a summary, tables, the genes in GenBank, GFF3 and FASTA format for other programs,
and a map of the genome.

The result is an automatic draft. It shows what the genome holds, how its genes are split by
introns and in which order they lie, but check it by hand before you publish it or submit it to a
database; the summary file says so too. The annotation runs wherever the screen runs
([Where it runs](#where-it-runs)), and no setting switches it off.

!!! abstract "Terms used in this section"

    | | |
    |---|---|
    | **protein genes** | the 15 genes the annotation looks for: `atp6`, `atp8` and `atp9` (subunits of ATP synthase), `cob` (cytochrome *b*), `cox1`, `cox2` and `cox3` (cytochrome *c* oxidase), `nad1` to `nad6` and `nad4L` (NADH dehydrogenase) and `rps3` (a protein of the ribosome) |
    | **group I and group II introns** | the two kinds of intron in fungal mitochondrial genes. Both splice themselves out of the RNA, by rules unlike those of nuclear introns (GT…AG): before a group I intron the exon ends in T, and the intron ends in G; a group II intron starts with GTG, and its last two bases are AC or AT |
    | **MITOS2** | a program and web server that annotates mitochondrial genomes ([Donath et al. 2019](../about/citation.md)). FunFlux uses only its reference data for fungi, the set called refseq89f, made from the fungal mitochondrial genomes of NCBI RefSeq release 89 |
    | **Rfam, Pfam** | the databases of RNA families and of protein families. A model of a family describes what its members share, and cmsearch (for RNA) and hmmsearch (for proteins) find the members in a sequence |
    | **ORF** | open reading frame: here, a stretch of at least 240 bases (80 codons) between two stop codons, in any of the six frames. Of an ORF that begins before its intron, the tables leave out the part before the intron ([The files](#annotation-files), tab ORFs) |
    | **homing endonuclease, maturase** | proteins that many introns encode in an ORF of their own. A homing endonuclease cuts a copy of the gene that lacks the intron, so that the intron spreads into it; a maturase helps the intron to splice |
    | **reference proteins** | the proteins of the 15 genes from 295 fungal mitochondrial genomes, from MITOS2's reference data ([The reference data](#annotation-reference-data)) |
    | **gene model** | the exons of one protein gene, from its start codon to its stop codon, as the annotation places them |
    | **mini-exon** | an exon of at most 30 bp, too short for the alignment of a protein to find on its own |
    | **search sequence** | a circular contig followed by a copy of its first 50 kb, which the tools read so that a gene across position 1 is found whole ([Circular contigs](#annotation-circular)) |

### What is found, and how { #annotation-how }

| What | Tool | How |
|---|---|---|
| the protein genes, with their exons and introns | miniprot 0.14 | aligns the reference proteins to the contigs with the sample's genetic code. Its splice model, made for nuclear introns, is switched off; it is told instead where the group I and group II rules allow an intron to start or end. It looks for introns of up to 5 kb, or of up to 15 kb in a genome of 100 kb or more, where most introns longer than 5 kb lie. The best alignment of each gene becomes a gene model: the intron borders are moved to a nearby place that fits a splice rule, a first or last exon that matches the reference poorly is dropped, and the start is moved to a start codon and the end to a stop codon ([What to check](#annotation-checks)). miniprot runs twice. The first run gives the gene models, but folds a mini-exon into one long intron with the introns on either side of it. The second run, with a smaller penalty for an intron, finds these mini-exons, and only they are taken from it |
| the tRNA genes | tRNAscan-SE 2.0.13, in its mode for organelles | each tRNA is named after the amino acid its anticodon stands for in the sample's genetic code: in code 4, `trnW(uca)` reads UGA, which stands for tryptophan |
| the rRNA genes, `rns` and `rnl` (the RNAs of the small and the large subunit of the ribosome) | cmsearch (Infernal 1.1.5), with MITOS2's two rRNA models | cmsearch searches by the sequence that the rRNAs share, not by the folding of the RNA (its option `--hmmonly`): the full search wants the whole gene in one stretch, and so it often misses an `rnl` that introns cut into pieces. A gene with introns is found as several matches, one per piece. The matches of one model on one strand that lie at most 6 kb apart are joined into one gene. A gap of 250 bp or more between them is listed as an intron; a shorter one is most often a stretch in which the gene differs from the model |
| the group of each intron | cmsearch, with Rfam's models of the group I intron (RF00028) and the group II intron (RF00029) | one cmsearch run searches both the contigs and each intron as a sequence of its own, read on the strand of its gene ([Circular contigs](#annotation-circular) says why it searches both). An intron is group I or group II when that model matches it with an E-value of 0.01 or less: in its own sequence, or in the contig on its strand with at least half of the match inside it. Of several such matches, the one with the lowest E-value counts. Without one, the intron is `unknown`. The models find the conserved core of an intron, so `unknown` does not mean that the intron belongs to neither group |
| the ORFs of homing endonucleases, maturases and plasmid polymerases | getorf (EMBOSS 6.6.0), then hmmsearch (HMMER 3.4) | getorf lists every ORF, and hmmsearch looks in them for the domains of 15 Pfam families, with Pfam's own thresholds. Only the ORFs with such a domain are reported, each with the intron that holds the domain |

From these, the annotation works out after which codon each intron of a protein gene lies, what
each intron holds, the base composition, the codon usage and the order of the genes and, in the
modes with reads, the copy number of the genome ([Copy number](#annotation-copy-number)). The
tools run one after the other, each with up to 4 threads.

### The reference data { #annotation-reference-data }

Rule `mitochondrion_reference_data` prepares the reference data once per output folder, in
`00.resources/mitochondrion/`; later runs into the same folder use them again.

| File | Content | Comes from |
|---|---|---|
| `proteins.faa` | 3,882 proteins of the 15 protein genes from 295 fungal mitochondrial genomes, each named by gene, record and species: `>atp6|NC_037773:atp6-1-10784-11554|Russula_compacta` | MITOS2's reference data for fungi, set refseq89f ([Donath et al. 2019](../about/citation.md)): an archive of about 2 MB, downloaded from Zenodo (`links.mitos2_refdata_link`), checked against `parameters.mitochondria.reference_data_sha256` and deleted once the files are taken out |
| `rrna.cm` | the two rRNA models, `rrnS-bact` and `rrnL-bact` | the same archive |
| `orf_families.hmm` | the 15 Pfam families of homing endonucleases, maturases and plasmid polymerases | the Pfam file of the funannotate database, `Pfam-A.hmm`, from which hmmfetch copies them: nothing is downloaded for them |
| `PROVENANCE.txt` | the address, the date of the download, the checksum, the licence, the number of proteins, the Pfam release and the families copied | written last, so it marks the data as complete |

The 15 Pfam families are those of the homing endonucleases (LAGLIDADG_1, LAGLIDADG_2,
LAGLIDADG_3, GIY-YIG, HNH, HNH_3 and Hom_end, with NUMOD1 and NUMOD3, DNA-binding parts that come
with them), of the reverse transcriptases and maturases of group II introns (RVT_1, RVT_N, GIIM and
Intron_maturas2) and of the DNA and RNA polymerases of mitochondrial plasmids that have joined the
genome (DNA_pol_B_2 and RNA_pol). Rfam's two intron models are small and ship with FunFlux, in
`workflow/data/mitochondrion/` (Rfam 15.1). FunFlux uses MITOS2's reference data, not the MITOS2
program.

Nine proteins of the archive are left out, because they are not the gene whose name they carry. Most
of them are the homing endonuclease or the maturase of an intron inside that gene, such as the
archive's `cob` of *Fusarium graminearum*. In the genome of a related species, such a protein
matches better than the real gene with its introns, and it would be reported in the gene's place.
The script `workflow/scripts/15_mitochondria/mito_reference_data.py` lists the nine, each with what
it is.

The download needs internet once per output folder; `download_all` fetches it with the other
downloads ([Preparation, on a computer with internet](../reference/running.md#cluster-preparation)).
On a computer that never has internet, download `refseq89f.tar.bz2` elsewhere from
[Zenodo record 4284483](https://doi.org/10.5281/zenodo.4284483), copy it onto the computer, and
point the link at the copy, with three slashes after `file:`, the full path, and any space in it
written `%20`: `links.mitos2_refdata_link: file:///data/refseq89f.tar.bz2`. The checksum stays as
it is, and your copy is only read, never changed or deleted.
When the data are ready, one line on the console says what they hold:

```text
[FunFlux] NOTE mitochondrion_reference_data: 3882 reference proteins of 15 genes from 295 fungal mitochondrial genomes, and the rRNA models rrnS-bact and rrnL-bact, taken from MITOS2's refseq89f data. Proteins left out because they are not the gene whose name they carry: 9.
```

A download that does not match the checksum stops the run, and the file is kept, renamed with
`.failed`:

```text
[FunFlux] ERROR mitochondrion_reference_data: the file downloaded from <address> does not match parameters.mitochondria.reference_data_sha256, so it was NOT used (details in <log>; the file is kept as <archive>.failed). The checksum is that of MITOS2's refseq89f archive, a Zenodo record whose files never change, so a mismatch means a cut-off download or an address that serves other data (an error page, another file). Run again to download it again; if it fails the same way, look at the kept file and at links.mitos2_refdata_link.
```

After a failed check, the next run downloads the file afresh; the `.failed` file is only kept for
you to look at. FunFlux reads no MITOS2 set other than refseq89f: another archive stops the run
with an ERROR line that asks whether it is MITOS2's refseq89f.

A Pfam family that the funannotate database's Pfam file lacks, as a later Pfam release could
rename one, gives a WARNING, and the ORFs with only that family's domain go unreported:
`[FunFlux] WARNING mitochondrion_reference_data: the Pfam family <name> is not in <Pfam file>, so ORFs with only its domain will not be reported.`
When none of the 15 is found, these 15 WARNING lines are followed by an ERROR line, and the run
stops.

### Circular contigs { #annotation-circular }

A closed circle begins 50 bases before `cox1`, where a gene is rarely cut, but some circles keep the
beginning the assembler gave them ([Where a circle begins](#opening)). So a gene can still run
across it. The tools read a contig as a straight line and would see such a gene as two pieces, one
at each end. Each circular contig is therefore searched as its sequence followed by a copy of its
first 50 kb, or of the whole contig when it is shorter: the search sequence. Every gene up to 50 kb
long lies whole somewhere in it. In the records of the [test genomes](#annotation-test-genomes),
only two protein genes are longer, both a `cox1` with many introns. Then:

- a gene that starts in the copy repeats one at the start of the contig, and is left out;
- a gene that starts before the contig's end and runs into the copy crosses position 1. It is
  reported once, with the positions beyond the end written as the positions they copy: its `end`
  is smaller than its `start`, its exons or pieces are listed as stretches at both ends of the
  contig, and its `check` or `note` column says `crosses position 1 of the circular contig`.

Each intron is searched for Rfam's intron models twice, in one cmsearch run: within the search
sequence, and as a sequence of its own. cmsearch first screens a sequence with quick filters, and
whether a moderate match passes them depends on the sequence around it. In the tests, a group I
match in an intron of `cox1` of B05.10 (E = 5e-08) was missed in the genome as the `hybrid` run
assembled it ([below](#annotation-test-runs)), but found when that circle was opened elsewhere and
in the intron on its own: an intron's own sequence is the same wherever the circle was opened.
Searched on its own, on the other hand, an intron can lose a match that lies near one of its ends or
that the filters let through only within the genome. In a separate test with 11 published genomes,
19 introns had a match only within the genome, 9 only on their own, and 123 both ways, always to the
same model, so each intron takes the best match of the two searches.

The E-values of cmsearch grow with the length of the sequence searched, and those of hmmsearch
with the number of ORFs. cmsearch is told the total length of the contigs, and hmmsearch the
number of ORFs that start in them, so neither the copy added to a circular contig nor the introns
added to the search as sequences of their own change the scale: the same score always gives the
same E-value. A match at either end of an intron can still score lower when the intron is
searched on its own, as the exon bases next to it are missing.

Which contigs are circular comes from the earlier steps:

| Contig | Read as circular when |
|---|---|
| the second assembly, kept by the choice (`kept` is `reassembly` in the [choice table](#the-choice-table)) | always: Flye closed it ([check 2](#reassembly-checks)) |
| any other contig | its `circle` column in the [copy table](#the-copy-table) says `closed_by_assembler` or `shown_by_repeat`, and the cut left no extra copy, reversed piece or overlap of the ends in it: none of the flags `extra_copy_not_removed`, `reversed_piece_not_removed` and `end_overlap_not_removed` |

Every other contig is read as linear: nothing is added to it, and a gene model that may be cut by
one of its ends gets the status `partial` ([What to check](#annotation-checks)). A contig with one
of these three flags, which the cut left holding more than one copy of part of the genome, is read
as linear too. Its tRNA genes, rRNA matches and ORFs may then be listed twice, while each protein
gene is listed once, at its best copy, and the summary says so in a note. The summary gives each
contig's reading in a sentence, such as
`ptg000019l (82376 bp): circular: it is the new assembly of the mitochondrial reads, which Flye closed into a circle.`

A circular contig shorter than about 10 kb, such as a small plasmid, is a case the annotation does
not handle well: two matches of an rRNA model up to 6 kb apart are joined into one gene, so a match
near the contig's end can be joined to the copy of a match near its start.

### The files { #annotation-files }

| File, in `04.annotation/{sample}/mitochondrion/` | Content |
|---|---|
| `{sample}_mito_summary.txt` | the annotation in plain sentences: the genome, its copy number and genetic code, the genes found and those missing, the introns, ORFs, tRNA and rRNA genes, notes and warnings. Read it first |
| `{sample}_mito_genes.tsv` | the 15 protein genes, one row each, found or not, with their exons and what to check |
| `{sample}_mito_introns.tsv` | the introns of the protein genes and of the rRNA genes: where each lies, its group and what it holds |
| `{sample}_mito_orfs.tsv` | the ORFs with a domain of the 15 Pfam families |
| `{sample}_mito_trnas.tsv` | the tRNA genes |
| `{sample}_mito_rrnas.tsv` | the rRNA genes |
| `{sample}_mito_composition.tsv` | the GC content and the strand skews of the whole genome and of its parts |
| `{sample}_mito_codon_usage.tsv` | how often each codon is used in the complete protein genes |
| `{sample}_mito_gene_order.txt` | the order of the genes along each contig |
| `{sample}_mito.gbk`, `{sample}_mito.gff3` | the genes, ORFs and introns in GenBank format, with the sequence, and in GFF3 format, without it ([The GenBank, GFF3 and FASTA files](#annotation-gene-files)) |
| `{sample}_mito_proteins.faa`, `{sample}_mito_cds.fna` | the proteins of the protein genes and the ORFs, and their coding sequences, in FASTA format |
| `{sample}_mito_map.svg` | the map of the genome, a picture ([The map](#annotation-map)) |
| `{sample}_mito_mqc.tsv` | the sample's row of the table **Mitochondrial genome** in the MultiQC report, which shows all samples of a run side by side ([Report](report.md#what-the-report-shows)) |
| `tools/` | the tools' own files: the search sequences (`search.fasta`), miniprot's alignments (`miniprot_base.gff`, `miniprot_sensitive.gff`), tRNAscan-SE's table and the structures of the tRNAs (`trnascan.txt`, `trnascan.ss`) and the file that tells it which codons the genetic code reads differently from the standard code (`trnascan_code.txt`; none for code 1), cmsearch's tables (`rrna.tbl`, `introns.tbl`) and the file of the intron search, the search sequences followed by each intron on its gene's strand (`introns.fasta`), every ORF as getorf gives it, from stop codon to stop codon (`orfs.faa`), and the domains found (`orfs.domtbl`), and one log per tool run |

Positions count from 1, on the + strand of the contig, and `start` is the smaller of the two,
except for a feature that crosses position 1 of a circular contig. With no mitochondrial contig,
because none was confirmed or `parameters.mitochondria.mode` is `off` or `report`, the tables hold
their header line only, the GenBank and FASTA files are empty, the GFF3 file holds no gene, the map
is one sentence that says so, and the summary says why. The row of the report then counts 0 contigs.

The summary of a B05.10 `hybrid` run made with FunFlux 2.2.0, from the Illumina pairs and the 42x
ONT reads of the [validation page](../about/validation.md), corrected with Medaka:

```text
Mitochondrial genome of B0510: automatic annotation by FunFlux.
This is a draft, made by comparison with the genes of other fungi: check it by hand before you publish it or submit it to a database.

Genome: 1 contig, 82376 bp in total, GC 29.9 %.
  ptg000019l (82376 bp): circular: it is the new assembly of the mitochondrial reads, which Flye closed into a circle.
    Its beginning: opened 50 bases before cox1: position 78481 of contigs_mitochondrial_chosen.fasta is now position 1, and the contig runs in the other direction, because cox1 lay on the - strand.
Copy number: about 7 copies per nuclear genome (read depth 248x on the mitochondrial genome, against 36x, the median of the other contigs of the draft). A rough figure: the library preparation and, for long reads, the selection of long fragments change it.
Genetic code: 4 (Mold Mitochondrial; Protozoan Mitochondrial; Coelenterate Mitochondrial; Mycoplasma; Spiroplasma), source: best_hit (Botrytis cinerea B05.10).

Protein genes: 15 of the 15 looked for (atp6, atp8, atp9, cob, cox1, cox2, cox3, nad1, nad2, nad3, nad4, nad4L, nad5, nad6 and rps3).
  With something to check (column check of the genes table): cob, cox1, nad5 and rps3.
Introns: 22 in 9 protein genes (atp6, atp9, cob, cox1, cox2, cox3, nad1, nad2 and nad4L), and 1 in the rRNA genes (borders approximate). Group I: 19; group II: 0; unknown: 4 (no Rfam match inside them).
ORFs with a homing-endonuclease, maturase or polymerase domain: 25 (16 LAGLIDADG endonuclease and 9 GIY-YIG endonuclease); 20 of them inside introns.
tRNA genes: 30, for 19 of the 20 amino acids (none for Cys).
rRNA genes: rns and rnl found. Their ends are approximate.

Notes:
  cob intron 3 (after codon 143): right after codon 143 (glycine): the G143A change, which gives resistance to QoI fungicides (strobilurins), is not expected, as it would disrupt the splicing of this intron.
```

The columns of the tables:

=== "Genes"

    | Column | Content |
    |---|---|
    | `gene`, `product` | the gene's name and what it encodes |
    | `status` | `complete`, a model that no contig end cuts and that is not a weak match: it can still lack a start or a stop codon, or hold a stop codon inside, as the `check` column then says; `partial`, a model that may be cut by the end of a linear contig; `weak_match`, a model that is probably not a gene and is not counted as one; `not_found`, no reference protein of the gene aligned, and the other columns are empty ([What to check](#annotation-checks)) |
    | `contig`, `strand`, `start`, `end` | where the gene lies, from its first base to its last, introns included |
    | `exons`, `introns` | how many |
    | `exon_coordinates` | the exons as start-end, in the order of the + strand, separated by commas |
    | `cds_length` | the coding sequence, the exons joined, in bases, with the stop codon |
    | `protein_length` | in amino acids, without the stop |
    | `start_codon`, `stop_codon` | the first and the last codon of the coding sequence |
    | `closest_reference`, `reference_record` | the species and the GenBank record of the reference protein that aligned best |
    | `identity_percent` | the share of identical amino acids in the whole alignment (%) |
    | `reference_aligned` | the part of the reference protein that aligned to the exons of the model, without the exons that were dropped (column `check`): `1-256 of 256 aa (100 %)` |
    | `check` | what was changed or found on the model, in phrases separated by semicolons, or `ok` ([What to check](#annotation-checks)) |

=== "Introns"

    | Column | Content |
    |---|---|
    | `gene`, `intron` | the gene that holds it, and its number in that gene, counted from the gene's start |
    | `contig`, `strand`, `start`, `end`, `length` | where it lies |
    | `position_in_gene` | for a protein gene, the codon the intron follows, `after codon 143`, with `(+1)` or `(+2)` when it falls one or two bases into the next codon; for an rRNA gene, the pieces it lies between, `between pieces 1 and 2` |
    | `group` | `group I`, `group II` or `unknown`; `not searched` when cmsearch failed ([Messages](#annotation-messages)) |
    | `group_evidence` | the Rfam match that gave the group, the best of the two searches, with its E-value: `Rfam RF00028 (group I intron), E = 6.5e-11`, or `-` |
    | `borders_fit` | for a protein gene, the splice rule its borders fit: `group I rule`, `group II rule`, `both rules` or `neither rule: check by hand`; `-` for an rRNA gene |
    | `contents` | the ORFs whose protein domain lies in it, on its strand (tab ORFs), and the protein genes that lie mostly inside it on either strand, one on the other strand marked `(on the other strand)`; `none found`; `ORFs not searched` is added when getorf or hmmsearch failed, and `protein genes not searched` when miniprot's main run failed |
    | `note` | for an rRNA gene, that its borders are approximate; for an intron of `cob` right after codon 143, a note on QoI fungicides ([What to check](#annotation-checks)); otherwise `-` |

=== "ORFs"

    | Column | Content |
    |---|---|
    | `orf` | its name, `ORF1`, `ORF2` and so on, in the order of the contigs and of the positions |
    | `contig`, `strand`, `start`, `end` | where it lies, from its first codon to its stop codon, the stop codon included. The first codon is the one after the stop codon before the ORF or, when that stop codon lies before the intron, the first whole codon of the intron. On the − strand, the first codon lies at `end` |
    | `length_aa` | its length in amino acids, without the stop |
    | `family` | one name, from its domains: `LAGLIDADG endonuclease`, `GIY-YIG endonuclease`, `reverse transcriptase or maturase`, `HNH endonuclease`, `homing endonuclease`, `endonuclease DNA-binding domain (NUMOD)`, `DNA polymerase (plasmid type)` or `RNA polymerase (plasmid type)` |
    | `pfam_domains` | each Pfam family found in it, with the best E-value of its domains |
    | `location` | the intron that holds its best protein domain (lowest E-value), `cox1 intron 3`, or `outside the introns of the genes found`; when the search for the protein or the rRNA genes failed, `not in an intron found (protein genes not searched)`, `not in an intron found (rRNA genes not searched)` or, when both failed, `not in an intron found (protein genes and rRNA genes not searched)`, as the ORF may lie in an intron of the genes not searched, and then begin before that intron |
    | `note` | `in frame with the exon before the intron, no stop codon between them` (see below); `may be cut by the contig end: no stop codon before it` or `cut by the contig end: no stop codon at its end`, for an ORF that reaches an end of a linear contig; `crosses position 1 of the circular contig`; or `-`, for none of these |

    getorf gives an ORF as the whole stretch between two stop codons. In many introns this
    stretch begins in the exon before the intron, or even before the gene, when none of the codons
    there is a stop in this reading frame. FunFlux leaves out the part before the intron, as most
    public records do: in those of 11 published genomes, 149 of the 167
    genes in introns of protein genes begin inside the intron. An ORF ends at its stop codon, in
    a few cases just after the intron.

    For example, in the B05.10 `hybrid` run of the summary above, the stretch with the ORF in the
    `nad2` intron runs from 43268 to 45211, across two tRNA genes and the first exon of `nad2`. The
    intron begins at 43853, so the table gives the ORF from 43853 to 45214, its stop codon included.
    The file `tools/orfs.faa` holds the whole stretches, without the stop codon and under getorf's
    own names.

    The true start codon of an ORF is not known. The first ATG inside the intron is not taken for
    it: in about 4 of 10 intron ORFs of the same genomes, there was none, or it lay inside or
    after the protein domain, so that starting there would cut the domain.

    An ORF with the note `in frame with the exon before the intron, no stop codon between them`
    can be read on from the codons of that exon. Its protein can then be made in one piece with
    the exon, without a start codon of its own, as found for a maturase of *Saccharomyces
    cerevisiae* ([Lazowska et al. 1980](https://doi.org/10.1016/0092-8674(80)90344-X)); the public
    records of *S. cerevisiae* and *Neurospora crassa* write most of these genes together with the
    exons before them. In the B05.10 run, 16 of the 20 ORFs inside introns have this note. It is
    left out after a stop codon inside the gene (column `check` of the genes table), because the
    reading frame of the exons is then not known.

=== "tRNAs"

    | Column | Content |
    |---|---|
    | `gene` | `trn`, the one-letter code of the amino acid and the anticodon in RNA letters: `trnW(uca)`; `X` in place of the letter when the amino acid is not known |
    | `amino_acid` | as tRNAscan-SE gives it: `Trp`, `Leu` and so on; `Ile2`, an isoleucine tRNA with the anticodon CAU; `Undet` when tRNAscan-SE could not tell; `Sup` when the anticodon reads a stop codon of the genetic code |
    | `anticodon` | as tRNAscan-SE writes it, in DNA letters |
    | `contig`, `strand`, `start`, `end`, `length` | where it lies |
    | `intron` | start-end of an intron inside the tRNA, or `-` |
    | `score` | tRNAscan-SE's score |
    | `note` | `tRNAscan-SE could not tell which amino acid it carries`, `its anticodon reads a stop codon of this genetic code`, `possibly a pseudogene (tRNAscan-SE)`, `crosses position 1 of the circular contig`, or `-` |

=== "rRNAs"

    | Column | Content |
    |---|---|
    | `gene`, `product` | `rns` (small subunit ribosomal RNA) or `rnl` (large subunit ribosomal RNA) |
    | `status` | `gene`, the best set of matches of the model; `extra_match`, another set of matches of the same model elsewhere: a second copy, a piece, the rest of a gene behind an intron longer than 6 kb, or a false match, to check by hand; `not_found`, no match with an E-value of 0.01 or less |
    | `contig`, `strand`, `start`, `end` | where it lies, from its first piece to its last |
    | `pieces`, `piece_coordinates` | how many pieces the gene was found in (matches less than 250 bp apart count as one), and where each lies; for a `gene` row, the gaps between the pieces are in the introns table |
    | `score`, `evalue` | cmsearch's score, added up over the pieces, and the best E-value among them |
    | `model_positions` | the part of the rRNA model the pieces cover, `1-1531` for the whole small subunit model |
    | `note` | that the ends are approximate, how many pieces there are, and `crosses position 1 of the circular contig` where it applies |

=== "Composition"

    | Column | Content |
    |---|---|
    | `part` | `whole genome`, `protein-coding exons`, `introns`, `rRNA genes`, `tRNA genes`, `between the genes` and, with more than one contig, `contig <name>` for each |
    | `length` | in bases |
    | `gc_percent` | the GC content (%) |
    | `at_skew`, `gc_skew` | (A − T) / (A + T) and (G − C) / (G + C): above 0, the strand read holds more A than T, or more G than C |

    The whole genome and the stretches between the genes are read on the + strand of the
    contigs; each gene, exon and intron on its own strand, as it is transcribed. A gene inside an
    intron, such as `rps3` in an intron of `rnl`, counts in both parts. When the search for
    some genes failed, their part is left out; so is `introns` when the protein or the rRNA genes
    were not searched, as it would hold only some of the introns, and so is `between the genes`,
    which would then hold the genes not searched for.

=== "Codon usage"

    | Column | Content |
    |---|---|
    | `codon` | the codon |
    | `amino_acid` | what it stands for in the sample's genetic code: `Trp` for TGA in code 4; `Stop` for the stop codons |
    | `count` | how often it is used |
    | `per_thousand` | per thousand codons; `-` for the stop codons |
    | `rscu` | relative synonymous codon usage: the count divided by the count expected if every codon of the amino acid were used equally; 1 means no preference, above 1 a codon used more than its synonyms |

    Only the genes with the status `complete` that are a whole number of codons, end in a stop
    codon and hold no stop codon inside are counted. Their start codons are left out, because an
    alternative start codon such as TTG stands for methionine there, and their stop codons are
    counted apart. With no such gene, the table holds its header line only.

=== "Gene order"

    One line per contig, with the protein, rRNA and tRNA genes in their order along it; a minus
    sign marks a gene on the other strand. On a circular contig that holds `cox1`, the line starts
    at `cox1` and follows the strand `cox1` lies on, so that genomes opened at different places,
    or assembled on the other strand, give the same line. On any other contig it runs from the
    contig's start along its + strand. When the search for some genes failed, a line at the top of
    the file says which were not searched. B05.10:

    ```text
    ptg000019l (circular, 82376 bp; from cox1, on the strand of cox1):
    cox1 nad4 cob atp9 trnR(ucu) nad1 atp8 atp6 trnK(uuu) trnG(ucc) trnD(guc) trnS(gcu) trnW(uca) nad2 nad3 cox2 nad4L nad5 rns trnY(gua) trnN(guu) trnR(ucg) nad6 trnV(uac) cox3 trnR(ucu) trnK(uuu) trnG(ucc) trnD(guc) trnS(gcu) trnW(uca) trnI(gau) trnS(uga) trnP(ugg) rnl rps3 trnT(ugu) trnE(uuc) trnM(cau) trnM(cau) trnL(uaa) trnA(ugc) trnF(gaa) trnL(uag) trnQ(uug) trnH(gug) trnM(cau)
    ```

### The GenBank, GFF3 and FASTA files { #annotation-gene-files }

These four files hold the genes of the tables in formats that other programs open. One job writes
the tables and the files from the same genes, so they agree.

| File | Holds | Use it for |
|---|---|---|
| `{sample}_mito.gbk`, GenBank | the sequence with its genes, exons, introns and proteins | looking at the genome, or correcting it, in a program that shows annotated sequences |
| `{sample}_mito.gff3`, GFF3 | the same genes, without the sequence | a genome browser, with `02.assembly/{sample}/contigs_mitochondrial.fasta` as the genome; counting RNA-seq reads per gene |
| `{sample}_mito_proteins.faa`, FASTA | the proteins of the protein genes, then of the ORFs | BLAST, alignments, trees |
| `{sample}_mito_cds.fna`, FASTA | their coding sequences: the exons joined, with the stop codon | codon alignments; set the program to the genetic code given in each header, such as `[transl_table=4]` |

What the summary does not count as a gene is left out: the weak matches and the extra rRNA matches.
Gaps shorter than 150 bp inside a protein gene are not written as introns; the introns table numbers
them, so a number can be missing here. In the GFF3 file, an intron has the type `group_I_intron`,
`group_II_intron` or, when its group is not known, `intron`. The remarks of the tables, such as
those of the `check` column, stand in the notes of each gene.

Each gene has an ID (`locus_tag` in the GenBank file): `mito_` and its name, such as `mito_cox1` and
`mito_ORF3`. A tRNA gene has a number instead, `mito_tRNA1` for the first one in the tRNA table,
because several can have the same name. In the FASTA files the sample's name comes first,
`>B0510_mito_cox1`, so that the files of several samples can be joined. ORFs and tRNA genes are
numbered by position, so `ORF3` of one sample is not `ORF3` of another.

#### How to read the marks { #annotation-marks }

| What you see | Meaning |
|---|---|
| Unknown start: GenBank `<365..1390`; GFF3 `partial=true` with `start_range`; FASTA `[partial=5']` | the first codon is not ATG, or the end of a linear contig has probably cut the gene there. The true start can lie before or after this position. The start of an ORF is never known (tab ORFs above) |
| Unknown end: GenBank `365..>1390`; GFF3 `partial=true` with `end_range`; FASTA `[partial=3']` | there is no stop codon, or the end of a linear contig has probably cut the gene there |
| The same on the − strand: `complement(365..>1390)` and `end_range` for an unknown start, `complement(<365..1390)` and `start_range` for an unknown end | a gene on the − strand starts at its highest position |
| GenBank `/pseudo`; GFF3 `pseudo=true`; FASTA `[pseudo=true]` | the gene cannot be translated from end to end: a stop codon lies inside it, or its bases are not a whole number of codons. It is in the CDS file, but not in the protein file. The cause is often an error in the sequence or in the gene model, so the mark does not mean that the gene is dead |
| GenBank `join(82300..82376,1..200)`; GFF3 `82300` to `82576` | the gene runs across position 1 of a circular contig, here one of 82,376 bp. GenBank joins the two stretches. The GFF3 format asks for positions that count on past the contig's end, and some programs refuse such a gene or cut it off: use the GenBank file with them |
| `INCOMPLETE` at the top of the GenBank and GFF3 files | a tool failed, so something is missing. The summary says what ([Messages](#annotation-messages)) |

On a linear contig, a protein gene counts as cut where the contig ends close by and the reference
protein goes on, an rRNA gene within 100 bp of the contig's end, and a tRNA gene within 5 bp. A gene
with an unknown start or end can still be `complete` in the genes table, where `partial` means only
that a contig end may have cut the gene.

#### Before you use them { #annotation-files-use }

- **The proteins are a draft.** On the [test genomes](#annotation-test-genomes), 77 % of the
  proteins equal the published ones, 8 % differ only at the start, and 15 % differ elsewhere. The
  `check` column helps to find these: of the proteins with `ok` there, 89 % equal the published
  ones, of the others 63 %. The marks in the files show fewer of them. Check a protein before you
  build on it, marked or not.
- **Correct a copy.** When you edit the GenBank file, save it under another name or in another
  folder: a later run can write the original again.
- **Use them with `contigs_mitochondrial.fasta` only.** Other files hold the mitochondrial contig
  from before the cut, the second assembly or the opening: `contigs_all.fasta`, the BAM file
  `contaminants/{sample}_map.bam`, and the cut's and the choice's file in `mitochondria/`,
  `contigs_mitochondrial_cut.fasta` and `contigs_mitochondrial_chosen.fasta`. The contig often has
  the same name there, and even the same length, but other positions, and no program notices. To
  align RNA-seq reads to the whole genome, join `contigs_mitochondrial.fasta` and
  `04.annotation/{sample}/contigs_sort.fasta`, the genome of the nuclear genes.
- **Counting RNA-seq reads.** Count the reads on the `CDS` lines and add them up by the attribute
  `gene`. Do not count on the `gene` lines: an ORF inside an intron lies within another gene, so its
  reads would count for both, or for neither. The rRNA and tRNA genes have `exon` lines instead. A
  gene across position 1 loses its reads after position 1, without a message: first give its `CDS`
  lines the positions of its header line in the CDS file, `[exons=...]`.
- **They are not made for submission.** A database wants a checked annotation in its own format. The
  sequence to submit is `contigs_mitochondrial.fasta`.

The files of 12 annotations, those of the [ten genomes kept aside](#annotation-held-out) and of the
[two runs](#annotation-test-runs), were tested with other programs. NCBI's tbl2asn, which checks
annotations for GenBank, found no error, only warnings, most of them about the unknown starts, and
gave the same 332 proteins. GenomeTools found the GFF3 files valid, and EMBOSS read the GenBank
files. The files were not opened in Artemis, SnapGene, Geneious or IGV.

### The map { #annotation-map }

`{sample}_mito_map.svg` shows the whole genome in one picture. Rule `draw_mitochondrion_map` makes
it from the GenBank file with gbdraw 0.14.5, a program that draws annotated genomes to scale. This
is the map of the B05.10 `hybrid` run whose summary is shown [above](#annotation-files). Select it
to open it larger:

![Circular map of the mitochondrial genome of Botrytis cinerea B05.10, 82,376 bp, with all genes outside the circle, on the + strand. cox1, in ten exons with eight ORFs beside it, starts at the top. Clockwise follow nad4, cob in five exons, atp9, nad1, atp8, atp6, five tRNA genes, nad2, nad3, cox2, nad4L, nad5, the rRNA gene rns, nad6, cox3 in four exons, a cluster of nine tRNA genes, the rRNA gene rnl with rps3 in its intron, and eleven more tRNA genes. A grey ring inside shows the GC content, and a legend explains the colours.](../assets/mito_map_b0510.svg)

| What you see | Meaning |
|---|---|
| A circle | the genome is one contig, read as circular ([Circular contigs](#annotation-circular)). Position 1 is at the top and `cox1` right after it, so that the maps of several samples can be compared. A circle that keeps the beginning the assembler gave it has another gene there ([When a contig keeps its beginning](#opening-not)) |
| Rows instead of a circle | the genome is in several contigs, or in one without evidence that it closes into a circle: the summary says how each contig was read, and why. All rows have the same scale, and a long contig goes on in the next row |
| The numbers | positions on the contig, in thousands of bases: `50 kbp` is position 50,000 in the tables. On a circle, the mark without a number is position 1 |
| A coloured block | a gene, or one exon of a gene with introns; a thin grey line joins the exons, and the name stands once, at the longest exon. The colours stand for the groups of genes in the legend |
| The point of a block | the end of the gene, so it shows the direction in which the gene is read. In a gene with introns, only the last exon has one. A gene whose end is not known has none |
| Blocks outside or inside the circle | the strand: genes on the + strand stand outside and point clockwise, genes on the − strand stand inside and point anticlockwise. In rows, only the point shows the strand: to the right for +, to the left for − |
| Blocks on two or three rings, or on several levels in rows | genes that overlap by more than 10 bases, such as an ORF and the gene whose intron holds it. Which of them stands further out has no meaning |
| The grey ring inside a circle | the GC content, in windows of 1,000 bases: outwards where it is above the average of the genome, inwards where it is below. The largest bump is equally high in every map, so compare the bumps of one map only with each other |

The map is a draft like the annotation, and it does not show everything the files say: a gene that
cannot be translated, or whose start is not known, looks like any other.

The picture is one sentence when there is no map:

| The sentence | What to do |
|---|---|
| `<sample>: no map of the mitochondrial genome, because no mitochondrial contig was set apart.` | see [When no mitochondrion is confirmed](#when-no-mitochondrion-is-confirmed). With `parameters.mitochondria.mode: off` or `report`, no contig is ever set apart ([Modes](#modes)) |
| `... because the annotation is incomplete (see the summary).` | a tool of the annotation failed, and the summary says which. Run the annotation again once the tool works ([Messages](#annotation-messages)); the map is then drawn too. Until then there is none, because a gene missing from a map would look like a gene that the genome does not have |
| `... because gbdraw failed (its messages are in logs/draw_mitochondrion_map_<sample>.log).` | read that log and fix the cause, such as a mistyped colour in `map_colours.tsv`. Then run the workflow again with `--forcerun draw_mitochondrion_map`: the job ended without an error, so Snakemake does not repeat it on its own |

#### Using the map { #annotation-map-use }

- **In a figure.** A web browser shows an SVG drawing, and it stays sharp at any size. Inkscape and
  other drawing programs open it too: there you can move a name that is in the way, and save the
  drawing as PDF or PNG. Save your version under another name, because a later run can draw the map
  again. You may publish the map: gbdraw's licence (MIT) sets no condition on the pictures it
  draws. Cite gbdraw ([Kawato 2026](https://doi.org/10.64898/2026.04.07.716863)) and FunFlux
  ([Citation and references](../about/citation.md)).
- **In other colours.** Change the colours in column 4 of
  `workflow/data/mitochondrion/map_colours.tsv`, in the FunFlux folder, to a code such as `#e55160`
  or a name such as `tomato`, and run the workflow again. Only the maps are drawn again.
- **After a correction by hand.** gbdraw draws any GenBank file, so give it your corrected copy.
  Install it in an environment of its own, and run it from the FunFlux folder with the options that
  FunFlux uses.

```bash
conda create -n gbdraw -c conda-forge -c bioconda gbdraw=0.14.5
conda activate gbdraw
```

=== "A circle"

    ```bash
    gbdraw circular --gbk corrected.gbk --output corrected_map --overwrite \
        --table workflow/data/mitochondrion/map_colours.tsv \
        --qualifier_priority workflow/data/mitochondrion/map_names.tsv \
        --resolve_overlaps --feature_overlap_tolerance_bp 10 \
        --block_stroke_width 0 --label_font_size 12 \
        --separate_strands --track_type middle \
        --labels out --label_placement radial \
        --circular_track_slot features:features --circular_track_slot ticks:ticks \
        --circular_track_slot gc_content:dinucleotide_content@outer_gap_px=40
    ```

=== "Rows"

    ```bash
    gbdraw linear --gbk corrected.gbk --output corrected_map --overwrite \
        --table workflow/data/mitochondrion/map_colours.tsv \
        --qualifier_priority workflow/data/mitochondrion/map_names.tsv \
        --resolve_overlaps --feature_overlap_tolerance_bp 10 \
        --block_stroke_width 0 --label_font_size 12 \
        --plot_title "Botrytis cinerea B0510, mitochondrion" --plot_title_position top \
        --plot_title_font_size 22 --definition_font_size 14 \
        --show_labels all --feature_height 24 --track_layout above \
        --wrap_length auto --scale_style ruler --legend bottom
    ```

    `--plot_title` is the line above the rows: put your species and sample there.

Both write `corrected_map.svg`. Its background is empty, where FunFlux adds a white one.

### What to check { #annotation-checks }

The `check` column of the genes table lists what was changed or found on each gene model. Some
phrases only report what FunFlux did; others ask for a look.

**How to check a gene by hand.** Compare its protein, from `{sample}_mito_proteins.faa`, with the
same protein of two or three close relatives, for example with blastp on the website of NCBI; the
columns `closest_reference` and `reference_record` name one to begin with. Look whether the proteins
begin and end at the same place, and whether a stretch is missing or added in between. A gene with a
stop codon inside or a shifted frame is not in the protein file: take its sequence from
`{sample}_mito_cds.fna` and use blastx, set to the genetic code of the sample. Correct the gene in a
copy of the GenBank file.

| Phrase in `check` | Meaning | What to do |
|---|---|---|
| `ok` | none of the phrases below applies: the model starts with ATG and ends with a stop codon, with no stop codon in between, and its bases are a whole number of codons. One change leaves no phrase: an intron border moved to a nearby place that fits a splice rule | nothing |
| `weak match only (the whole alignment: identity <x>, <y> % of the reference): probably not a real gene, or a poor model of a divergent one` | the identity times the share of the reference that aligned is below 0.25, or below 0.31 for a `nad` gene that no contig end may have cut. The status is `weak_match`: the summary does not count the model as a gene, and its introns are not listed. Its numbers are those of the whole alignment; the column `reference_aligned` gives less when exons were dropped | check whether the fungus has the gene. *Saccharomyces* and its close relatives and the fission yeasts have no `nad` genes, but chance matches to them are found: on the test genomes these scored up to 0.30, and all but one of the more than 4,600 real `nad` genes more than 0.31. A real gene can be a weak match too, when it is little conserved, as 5 of the 377 `rps3`, one `nad6` and one `cox3` were |
| `may be cut by the contig end (partial gene):` and the reason: `it reaches the end of the contig`, `the first <N> amino acids of the reference did not align`, `the last <N> amino acids of the reference did not align` | linear contigs only: the model reaches within 100 bp of an end of the contig, or more than 10 % of the reference protein is missing at the side of the model that faces a contig end less than 5 kb away. The status is `partial`, or `weak_match` when the row above applies as well | the rest of the gene may lie on another contig. A circle closed by the assembler, or by the second assembly in the long-read modes, avoids this |
| `start moved to a start codon`, `end extended to the next stop codon` | the model did not start with ATG, or did not end with a stop codon. For the start, FunFlux looks for ATG up to 30 codons upstream, never past a stop codon or a gap of N, and then up to 20 codons downstream, within the first exon: in the records of the test genomes, 93 % of the genes start with ATG (of `cox1`, 76 %). When there is none and the model's first codon is no start codon of the genetic code at all, it looks upstream for another start codon. Where the gene begins within 100 bp of a contig end and may go on beyond it, FunFlux does not look downstream, as this would cut off real amino acids. For the end, it extends the model to the next stop codon, up to 100 codons downstream and never past a gap of N | usually right, because the reference proteins differ in length at their ends. Where the start matters, compare it with a close relative |
| `start moved to the first ATG of the reading frame` | `rps3` only. The first part of this gene is so little conserved that the match often begins well inside it, so the model starts at the first ATG of its open reading frame, however far upstream that lies. A first exon that an earlier phrase calls dropped can then lie in the gene again | compare the start with a close relative, where it matters |
| `starts with <codon>, not ATG: the true start may lie elsewhere` | the first codon is another start codon of the genetic code, such as TTG or ATA. More than 9 in 10 fungal mitochondrial genes start with ATG, and on the test genomes, 6 of 10 genes with this phrase start elsewhere in their published record | compare the start with a close relative. At the cut start of a `partial` gene (next row), nothing: the codon only looks like a start codon by chance |
| `no start codon at the start of the model`, `no stop codon at the end of the model` | none was found within the reach given above for `start moved to a start codon`. Where a contig end may have cut off the start of the gene (more than 10 % of the reference protein is missing there), FunFlux looks for no start codon; where it may have cut off the end, it looks for a stop codon only within 5 codons. The real one then most likely lies on another contig, and the bases next to the model are those of an intron | nothing, on the cut side of a `partial` gene. Otherwise check the start or the end by hand: a sequencing error that shifts the frame, a missed exon, a gap of N next to the gene, or a gene with an unusual start |
| `stop codon inside the gene (a frameshift, a missed exon, or a pseudogene)` | a stop codon in frame within the model | check by hand. A frameshift from a sequencing error is likelier in an assembly polished with long reads only |
| `not a whole number of codons (a frameshift)` | the number of bases in the joined exons is not a multiple of 3, and no stop codon lies inside. The gene has no protein in the protein file | check by hand, as in the row above |
| `cut at its first stop codon in frame: check the end` | the alignment went on past a stop codon in the last fifth of the gene, and the model was cut there. When only 1 or 2 bases of the last exon would have been left, that exon was dropped, and the end looked for after the exon before it | check the end by hand. One base too many or too few, usually a sequencing error, gives this picture, and the end of the protein is then wrong. A false last exon gives it too |
| `<N> bp gap between two exons joined (too short for an intron)` | the alignment left a gap of less than 150 bp between two exons, and joining them keeps the reading frame and adds no stop codon | nothing |
| `<N> bp gap between two exons joined (it can be read through, so probably not an intron: check by hand)` | the same with a gap of 150 bp or more. An intron nearly always holds a stop codon or shifts the reading frame, so the gene most likely has more codons here than the reference | compare the protein with those of close relatives: on the test genomes, about 1 in 6 of these stretches is not part of the gene in the record |
| `<N> bp gap between two exons kept: check by hand` | a gap of less than 150 bp that could not be joined: joining it would shift the reading frame or add a stop codon, or the gap holds 10 N or more in a row, a gap of the assembly | with N in the gap, nothing: the bases are not known. Otherwise it is most likely a frameshift; check the bases there |
| `first exon <start>-<end> dropped (inside <gene>)`, `last exon ... dropped (inside <gene>)` | a first or last exon shorter than 60 bp that lay mostly inside an exon of another gene (at least half of its bases), so the alignment had borrowed it from that gene; an exon that only touches another gene is kept (the stop codon of `nad4L`, for example, often shares a base with the start codon of `nad5`). When two genes each have such an exon mostly inside the other's, only the shorter of the two is dropped, and neither when both have the same length | nothing, unless the two genes really overlap |
| `first exon ... dropped (only <N> % of its amino acids are identical to the reference)`, `last exon ...` | a first or last exon, behind an intron of 150 bp or more, that matches the reference poorly: it matches fewer than 50 amino acids with less than 60 % of them identical, or fewer than 150 with less than 30 % identical, or fewer than 8 with less than 90 % identical. The alignment had added it to reach the end of the reference. An exon that holds more than half of the identical amino acids of the gene is always kept | nothing, as a rule: of the exons dropped for this on the test genomes, 545 are not in the records, 32 are part of a recorded exon, and 6 are in the records. On a linear contig, when the model also has no start or stop codon at that end, the rest of the gene may lie on another contig, although the status is `complete` |
| `first exon ... dropped (its intron fits no splice rule)`, `last exon ...` | a first or last exon shorter than 100 bp, cut off from the rest of the model by an intron of 150 bp or more that fits neither splice rule, so the alignment had added it. It is kept when it matches the reference well, with at least 15 amino acids, 70 % of them identical | nothing, as a rule: of the exons dropped for this on the test genomes, 51 are not in the records, and 2 are |
| `exon <start>-<end> dropped with it (<N> bp, part of a codon begun in the dropped exon)` | follows a `first exon ... dropped` phrase of the rows above: the next exon had only 1 or 2 bases, all part of a codon begun in the dropped exon, so it was dropped too, and the model starts at the exon after it | nothing |
| `<N> mini-exon(s) of at most 30 bp added from the sensitive alignment` | the second miniprot run found one or two mini-exons inside an intron of the model; the new introns fit a splice rule, and the reading frame is kept | nothing |
| `crosses position 1 of the circular contig` | the gene runs across the point where the circle was opened | nothing: it is reported whole |
| `no reference protein of this gene aligned` | status `not_found` | see below |

A missing gene is not always an error. Some filamentous fungi carry `atp9` in the nucleus instead,
*Podospora anserina* for example; *Saccharomyces*, its close relatives and the fission yeasts have
no `nad` genes; and `rps3` is missing in some lineages. The summary repeats this under the genes
not found.

In the introns table:

- **`borders_fit` is `neither rule: check by hand`**: the borders of the intron fit neither the
  group I nor the group II rule, so one of them may be off by a few bases.
- **`group` is `unknown`**: neither search found a significant Rfam match in the intron, in its
  own sequence or in the contig. It may still be a group I or II intron: Rfam's models find the
  conserved core, which an intron that has lost parts of it no longer matches.
- **The introns of the rRNA genes** are the gaps between the pieces cmsearch found. Their borders
  are approximate, and a gap can also be a part of the gene that cmsearch did not match.
- **An intron of `cob` right after codon 143** gets a note. The G143A change in cytochrome *b*
  makes plant pathogens resistant to the QoI fungicides (strobilurins). Where an intron follows
  codon 143 directly, the change would hinder the splicing of the intron, and it has not been
  found in fungi with such an intron (Grasso et al. 2006; Vallières et al. 2011 showed the effect
  on splicing in *Saccharomyces cerevisiae*). B05.10 carries such an intron, as the
  [worked example of the AMR page](amr.md#worked-example) explains. When codon 143 of the model is
  not glycine, the note says that the codon numbering may be off.

In the rRNA and tRNA tables:

- **The ends of the rRNA genes are approximate.** On the [test genomes](#annotation-test-genomes), 9
  of 10 ends of `rns` and 3 of 4 of `rnl` lay within 100 bp of the recorded ones.
- **A missing tRNA gene is not always an error.** The summary names the amino acids without a tRNA
  gene. In 9 % of the [test genomes](#annotation-test-genomes) FunFlux found none for at least one
  amino acid, most often cysteine, and the published records mostly have none for it either.
- **A tRNA with the anticodon CAU** can carry methionine or, after a change to its anticodon,
  isoleucine. tRNAscan-SE calls the second `Ile2`, but sometimes `Met`: it did so for one tRNA in
  each of *P. anserina* and *Schizosaccharomyces pombe*.
- **In *Saccharomyces* and its relatives**, the tRNA that reads the CUN codons as threonine has an
  anticodon loop of 8 bases instead of 7. tRNAscan-SE misreads its anticodon and calls it `Sup`.

### Copy number { #annotation-copy-number }

In the modes with reads, the summary gives the copy number of the mitochondrial genome: about
how many copies of it there are per copy of the nuclear genome. It comes from the read depth that
`contig_depth` measured on the draft ([Coverage track](decontamination.md#coverage-track)):

- the depth of the mitochondrial genome is the number of read bases that fell on its contigs in
  the draft, divided by the length of one copy of the genome, `contigs_mitochondrial.fasta`.
  Dividing by one copy matters: a draft contig that holds the genome twice gets each read on one
  of its two copies, so its own mean depth is half the genome's;
- the depth of the nuclear genome is the median depth of the other contigs of the draft, weighted
  by their length, so that a few short contigs of contaminants or repeats hardly move it.

The first of the two is right only when `contigs_mitochondrial.fasta` holds the genome once. When
several versions of it are in the file, the read bases are divided by the length of all of them, and
the copy number comes out too low ([Pieces or versions](#pieces-or-versions)).

It is a rough figure: the library preparation changes it and, for long reads, so does the
selection of long fragments. In `contigs` mode there are no reads, and the summary says
`Copy number: not worked out (...)`.

### Messages { #annotation-messages }

The log, `logs/annotate_mitochondrion_{sample}.log`, ends with one NOTE line, and the rule copies
it to the console. For the B05.10 `hybrid` run:

```text
[FunFlux] NOTE annotate_mitochondrion B0510: 15 of 15 protein genes, 23 introns, 25 ORFs with a domain, 30 tRNAs, rRNA genes: rns and rnl (genetic code 4; <output folder>/04.annotation/B0510/mitochondrion).
```

A sample without a mitochondrial contig gets
`[FunFlux] NOTE annotate_mitochondrion <sample>: no mitochondrial contig, so nothing was annotated.`

A tool that fails does not stop the run, because no later step needs the annotation, except the
map. A WARNING line names the tool and its log in `tools/`, and says what is missing; the summary
repeats it under `Warnings:`. What the tool would have found is left out, so that a search that
failed is not mistaken for one that found nothing. When miniprot's main run, tRNAscan-SE, the rRNA
search, getorf or hmmsearch fails:

- a table that only this tool fills holds its header line only; in a table it shares with other
  tools, its rows are left out or a column says so (the table below gives each case);
- the summary says `not searched` for that part, and so does the NOTE line, as in
  `protein genes not searched`;
- when genes were not searched, the composition table leaves out their part (and `introns` when
  they are the protein or the rRNA genes) and `between the genes`, and the gene order file says
  at its top which genes were not searched; a failed ORF search changes neither file;
- the GenBank, GFF3 and FASTA files lack these genes too, and the first two say `INCOMPLETE` at
  their top;
- no map is drawn ([The map](#annotation-map)).

When the sensitive miniprot run or the intron search fails, only what its row below says is
missing. The GenBank and GFF3 files say `INCOMPLETE` then as well, and no map is drawn.

| Line | What is missing |
|---|---|
| `[FunFlux] WARNING annotate_mitochondrion <sample>: miniprot_base failed (exit status <N>); its messages are in <log>. The genes and codon usage tables keep their header line only, and the introns table lacks the introns of the protein genes.` | the protein genes, their introns and the codon usage; the `contents` of each rRNA intron add `protein genes not searched`, and the ORFs outside the rRNA introns read `not in an intron found (protein genes not searched)`. Those that lie in an intron of a protein gene are given whole, from stop codon to stop codon, and can begin before it |
| `... miniprot_sensitive failed ... The protein genes lack the very short exons that only this run finds.` | the mini-exons. The introns on either side of a mini-exon are then listed as one longer intron, whose borders may fit no splice rule; so that gene has fewer introns, and its later introns get lower numbers, also in the `location` of the ORFs they hold |
| `... trnascan failed ... The tRNA table keeps its header line only.` | the tRNA genes |
| `... rrna failed ... The rRNA table keeps its header line only, and the introns table lacks the introns of the rRNA genes.` | the rRNA genes and their introns; the ORFs outside the protein-gene introns read `not in an intron found (rRNA genes not searched)` |
| `... introns failed ... The group of every intron reads 'not searched'.` | the groups of the introns |
| `... getorf failed ... The ORF table keeps its header line only.` | the ORFs; the `contents` of each intron add `ORFs not searched` |
| `... hmmsearch failed ... The ORF table keeps its header line only.` | the same |
| `... getorf does not know genetic code <N>, so no ORF was searched for; the ORF table keeps its header line only.` | the same. getorf knows the codes 1 to 6, 9 to 16 and 21 to 23, which include every code of fungal mitochondria |
| `[FunFlux] WARNING annotate_mitochondrion <sample>: <N> ORF(s) in <output folder>/04.annotation/<sample>/mitochondrion/tools/orfs.faa name no known contig (the first: <name>), so they were left out.` | those ORFs and their domains. It should not happen, as getorf is told to keep the contig names as written: report it, with the log and `tools/orfs.faa` |

`could not be started` takes the place of `failed (exit status <N>)` when the program is missing
from the environment. Then delete the folder of the mitochondrion environment, which
`--list-conda-envs` shows, so that Snakemake builds it again from its
[pin file](../getting-started/installation.md#sdm-conda), the list of exact package versions.
Otherwise read the tool's log and fix the cause. Either way, run the workflow again with
`--forcerun annotate_mitochondrion`: the job ended without an error, so Snakemake does not repeat
it on its own.

The map has a line of its own, `[FunFlux] WARNING draw_mitochondrion_map <sample>: no map of the
mitochondrial genome, because ...`, when the annotation is incomplete or gbdraw failed
([The map](#annotation-map)).

A table of an earlier step that cannot be read stops the job with one line,
`[FunFlux] ERROR annotate_mitochondrion <sample>: <file>: <problem>`, for example
`the column(s) circle, flags are missing`. It means a table cut short, for example on a full disk,
or changed by hand ([Troubleshooting](../troubleshooting.md#other-stops-in-the-shared-stages)).

### Time, memory and disk { #annotation-resources }

| Step | Time | Memory | Disk |
|---|---|---|---|
| `mitochondrion_reference_data`, once per output folder | 15 to 20 seconds in the tests, most of it the download of about 2 MB | small | 5.2 MB in `00.resources/mitochondrion/` |
| `annotate_mitochondrion`, per sample | about 5.5 minutes for the 82 kb genome of B05.10 and 1.5 minutes for a 25 kb genome, with 4 threads on a busy computer. Most of it goes to the search with Rfam's intron models | at most about 1.3 GB, for the same search | about 17 MB per sample, nearly all of it miniprot's two alignment files in `tools/` |
| `draw_mitochondrion_map`, per sample | about 1 second | about 120 MB | 0.1 to 0.2 MB |

On a cluster, these are light steps: they ask for no memory, and
`--default-resources mem_mb=8000` covers them
([How the settings reach Slurm](../reference/running.md#cluster-resources)).

### On the public test data { #annotation-test-data }

The annotation was tested in three ways: on 745 published mitochondrial genomes, which also served
to set its rules; on ten more, kept aside until the rules were final; and within two runs of the
whole workflow on public reads.

#### 745 published genomes { #annotation-test-genomes }

These are the circular mitochondrial genomes of fungi that NCBI's RefSeq held in December 2026 as a
`complete genome` or a `complete sequence`, except for the ten of the [next
section](#annotation-held-out). Each was searched with the genetic code of its record and without
the reference proteins of its own species, so that no gene could be found by its own protein. The
genes and introns were then compared with the record:

| Group (genomes) | Genes in the records | Found | As in the record | Introns in the records | Placed exactly | Within 6 bases | Not in the record |
|---|---|---|---|---|---|---|---|
| Filamentous Ascomycota (357) | 4,862 | 99 % | 75 % | 4,431 | 63 % | 18 % | 495 |
| Budding yeasts (130) | 1,455 | 99 % | 90 % | 1,254 | 55 % | 31 % | 37 |
| Fission yeasts and relatives (9) | 95 | 95 % | 79 % | 21 | 71 % | 5 % | 1 |
| Basidiomycota (210) | 2,987 | 98 % | 85 % | 2,246 | 73 % | 15 % | 188 |
| Other phyla (39) | 507 | 94 % | 77 % | 463 | 78 % | 13 % | 28 |
| **All (745)** | **9,906** | **98 %** | **80 %** | **8,415** | **65 %** | **19 %** | **749** |

Together, 9,715 of the 9,906 genes were found, and 7,969 came out as in the record. A gene counts as
found when the model shares at least half of the gene's coding bases, and as `as in the record` when
its start, its end and the number of its introns are the recorded ones. A gene that a record lists
more than once is left out (126 cases). The last column counts introns that FunFlux places in a gene
and the record does not have.

![Horizontal bars, one per protein gene, splitting the genes of the records into those FunFlux annotates as in the record (blue), those it finds with a difference (green) and those it does not find at the recorded place (grey). The bars run from atp8, 95 % as in the record, to rps3, 62 %, and cox1, 54 %.](../assets/benchmark/mito_genes_light.svg#only-light)
![Horizontal bars, one per protein gene, splitting the genes of the records into those FunFlux annotates as in the record (blue), those it finds with a difference (green) and those it does not find at the recorded place (grey). The bars run from atp8, 95 % as in the record, to rps3, 62 %, and cox1, 54 %.](../assets/benchmark/mito_genes_dark.svg#only-dark)

- **Which genes to look at first.** `cox1`, the gene with the most introns: it holds up to 24 of
  them, some separated by exons of 3 to 30 bp, too short for an alignment to find. And `rps3`, of
  which only a part is conserved. The other genes agree with the record in 76 to 95 % of the cases.
- **A difference is not always an error of FunFlux.** The records were made with different programs
  and by different people. Of the 1,593 introns placed within 6 bases of the recorded place, 1,086
  fit the group I or the group II rule where FunFlux places them, but not where the record does.
  Some records let a gene run on into its intron, so that the gene seems longer; `nad4L` is the most
  frequent case.
- **Long introns are easily missed.** Of the 97 introns longer than 5 kb in the records, 31 were
  placed within 6 bases. The part of the gene behind a missed intron is often missing too.
- **Fragmented genomes.** 320 of the genomes were also cut at random places, three times each, into
  3, 5 and 8 linear pieces, as a fragmented assembly gives them. 97 % of the genes that lay whole on
  a piece were found, and 89 % of those that a cut went through; of another 9 %, less than half of
  the gene was found. 96 % of the cut genes that were found got the status `partial`, and 3 % of the
  whole ones.
- **tRNA genes.** The records list 17,681 of them, and FunFlux found 17,459 (98.7 %). It also listed
  998 that are not in the records. Some records leave tRNA genes out, but 309 of these have a score
  below 25 or the amino acid `Undet`: take such a tRNA gene with care.
- **rRNA genes.** `rns` and `rnl` were found in every genome whose record has them, 99 % of them at
  the recorded place, but for the short `rns` of *Rozella allomycis*. Where the record holds the
  whole gene, 95 % of the starts and 92 % of the ends of `rns` lay within 100 bp of the recorded
  ones, and 77 % of both of `rnl`. Of the 805 introns that the records list in `rnl`, 666 were
  found. In the genes whose record lists introns, FunFlux listed 114 more. In 126 of the 263 `rnl`
  genes whose record lists none, it listed 279 introns: many records seem to leave them out, but
  some of these gaps are only a stretch that differs from the model.

The rules of the annotation were set on these genomes, so it may do a little better here than on a
genome it has not seen. The next section shows how much.

#### Ten genomes kept aside { #annotation-held-out }

Ten genomes were drawn at random, one from each of ten groups of fungi, and set aside before the
rules were changed. They were not looked at until the rules were final; only the opening before
`cox1` had been tried on them. Then they were annotated once, in the same way as the 745:

| Species, record and length | Genes in the record | Found | As in the record | Introns in the record | Placed exactly | Within 6 bases | Not in the record |
|---|---|---|---|---|---|---|---|
| *Aureoboletus raphanaceus*, NC_079662, 42 kb | 15 | 15 | 12 | 0 | 0 | 0 | 0 |
| *Backusella lamprospora*, NC_085239, 45 kb | 14 | 14 | 9 | 2 | 2 | 0 | 1 |
| *Cladosporium anthropophilum*, NC_061970, 36 kb | 14 | 14 | 13 | 0 | 0 | 0 | 0 |
| *Conidiobolus chlamydosporus*, NC_058636, 29 kb | 13 | 13 | 9 | 9 | 9 | 0 | 0 |
| *Emmonsia crescens*, NC_082316, 32 kb | 14 | 14 | 13 | 1 | 0 | 0 | 1 |
| *Erysiphe necator*, NC_056146, 189 kb | 15 | 15 | 12 | 61 | 48 | 6 | 0 |
| *Leptographium terebrantis*, NC_072635, 69 kb | 15 | 15 | 14 | 18 | 18 | 0 | 1 |
| *Lodderomyces beijingensis*, NC_087871, 56 kb | 14 | 14 | 11 | 4 | 3 | 1 | 1 |
| *Metschnikowia drakensbergensis*, NC_050338, 113 kb | 14 | 14 | 12 | 31 | 11 | 13 | 2 |
| *Rhodotorula toruloides*, NC_052704, 126 kb | 15 | 14 | 9 | 21 | 17 | 3 | 2 |
| **All** | **143** | **142** | **114** | **147** | **108** | **23** | **8** |

FunFlux found 99 % of the genes and annotated 80 % as in the record; on the 745 genomes it was 98 %
and 80 %. It placed 73 % of the introns exactly and 16 % within 6 bases, against 65 % and 19 %. It
found 253 of the 255 tRNA genes and all 20 rRNA genes of the records. With ten genomes, these
percentages are rough.

#### Two runs of the whole workflow { #annotation-test-runs }

The annotation also ran at the end of two runs on public reads, and each result was compared with
the published mitochondrial genome of the same strain:

| | *Botrytis cinerea* B05.10, `hybrid` | *Cordyceps cateniannulata* GXU-8616, `longread` |
|---|---|---|
| Reads | the ONT and Illumina reads of the [validation page](../about/validation.md) | PacBio HiFi reads |
| Mitochondrial genome | the second assembly: one circle of 82,375 bp | the second assembly: one circle of 24,597 bp |
| Compared with | KC832409: its protein genes and introns as MFannot annotates them (see below), its tRNA genes as the GenBank record has them | PV936515, from the same isolate |
| Protein genes | 15: the 14 of MFannot's annotation and `rps3` | 15, all in the record; 14 with exactly the record's exons |
| Introns of the protein genes | 22: 17 of MFannot's 18 placed exactly; MFannot's last `cox1` intron read as two, around an exon of 19 bp; and 3 that MFannot's annotation lacks, in `nad2`, `nad4L` and `atp9` | none; the record has one, in `rps3` |
| tRNA genes | 30 of the GenBank record's 31 | the record's 25, each within 2 bp |
| Time of the annotation | 5.5 minutes | 1.5 minutes |

For B05.10, the introns were compared with an annotation of the same sequence by
[MFannot](https://doi.org/10.3389/fpls.2023.1222186), a program made for the genomes of organelles,
because those of the GenBank record are not reliable: 19 of its 20 introns start with GT and end
with AG, the rule of nuclear introns, and only 4 fit the group I or II rule. Of MFannot's 18
introns, 17 do.

In B05.10, 13 of the 14 genes of MFannot's annotation start where MFannot's do: `cox1` starts 41
codons earlier, at a codon that is not a start codon, and its `check` column says so. 10 of the 14
end where MFannot's do. Three of the other four, `nad2`, `nad4L` and `atp9`, hold an intron that
MFannot's annotation lacks, and MFannot's models end inside it; the fourth, `cox1`, ends 13 codons
earlier. The last intron of MFannot's `cox1`, whose borders fit neither rule, FunFlux reads as two
group I introns around an exon of 19 bp. These two and the introns of `nad2`, `nad4L` and `atp9`
all match Rfam's group I model and have borders that fit the group I rule, and the GenBank record
has the one of `nad2`. FunFlux's `nad4L`, 89 amino acids, has exons of the same lengths as the
recorded `nad4L` of *P. anserina* and *N. crassa*, while MFannot's runs on into the intron as one
exon of 143 amino acids. The tRNA gene not found is an isoleucine tRNA.

In *C. cateniannulata*, only `rps3` differs from the record. It is one exon of 435 amino acids,
which aligns with the whole `rps3` of *Cordyceps militaris* (86.7 % identity), where the record
splits it into two exons with 224 amino acids in all. The record's two rRNA features are pieces of
121 and 112 bp. FunFlux finds `rns` whole, 1,485 bp, and `rnl` in two pieces, with a group I intron
of 1,693 bp that holds `rps3`. The comparison went by position, because several of the record's
names do not fit the gene at that position: the product names of five protein genes and the gene
names of two tRNAs. The record is 24,712 bp long because its last 115 bp repeat its first ones: the
circle is 24,597 bp, as FunFlux has it.

## When no mitochondrion is confirmed

`contigs_mitochondrial.fasta` is then empty, and a mitochondrion that was assembled stays in
`contigs_final.fasta` and is annotated as nuclear. The annotation of the mitochondrial genome has
nothing to annotate: its tables hold their header line only, its GenBank, GFF3 and FASTA files
hold no gene, and there is no map. The screen table shows why:

| Finding | Meaning | What to do |
|---|---|---|
| a `mitochondrial_candidate` row with reason `weak_direct_blast` | a direct hit covers less than `min_direct_blast_qcov` of the contig | if the length (usually some tens of kb) and the title fit, set `min_direct_blast_qcov` to the row's `best_mito_qcovs` or lower and run again. Or set `blast_max_target_seqs: 50`: BLAST applies that limit during the search, so 10 subjects can miss mitochondrial genomes that score higher and cover more of the contig |
| a `foreign_mitochondrial` row | the best direct hit is the mitochondrial genome of an animal or a plant (`best_mito_kingdom` is `Metazoa` or `Viridiplantae`) | read `best_mito_title`: a contig of another organism's mitochondrial DNA, such as human DNA from the library, is rightly left out of `contigs_mitochondrial.fasta`; no setting changes this check |
| no row with a direct hit | core_nt holds no mitochondrial genome close enough; or the subjects BLAST kept for the contig (10 by default) are records of single mitochondrial genes, such as cox1, which do not count; or a mitochondrial genome's title uses none of the wordings above | read the titles of the contig's hits, the last column of `contaminants/blastout` (a table without a header line). If they are single-gene records, set `blast_max_target_seqs: 50` and run again. Otherwise nothing can be set in `contigs` and `illumina` mode; in the long-read modes depth and circularity can only give a candidate or `..._unclassified` row |
| `blast_max_hsps` below 5 | `qcovs` counts only the alignments BLAST kept per subject, with 1 the best one alone | set `blast_max_hsps: 5` |

A weak hit, a low `blast_max_hsps` or too few subjects can be fixed with a setting, but a missing
reference genome cannot. A changed threshold re-runs the mitochondrion screen and every step after
it. A changed `blast_max_hsps` or `blast_max_target_seqs` re-runs BLAST first (in `hybrid` also the
guide's BLAST), and with a genus filter it can change the genus calls too
([BLAST hit depth](../methods/blast-hit-depth.md#ten-subjects-what-the-genus-calls-need)). Both are
described under [Changing the policy after a run](decontamination.md#changing-the-policy-after-a-run).

## Output files

Each sample keeps these files after the run:

| File | Kept | Content |
|---|---|---|
| `02.assembly/{sample}/mitochondria/mitochondrial_screen.tsv` | yes | one row per draft contig |
| `02.assembly/{sample}/mitochondria/confirmed_mitochondrial.ids` | yes | confirmed contig names, one per line; empty unless `separate_confirmed` |
| `02.assembly/{sample}/mitochondria/contigs_mitochondrial_uncut.fasta` | yes | the mitochondrial contigs before the cut, as in `contigs_all.fasta` |
| `02.assembly/{sample}/mitochondria/mitochondrial_copies.tsv` | yes | one row per mitochondrial contig: what the cut found and did |
| `02.assembly/{sample}/mitochondria/mitochondrial_self_hits.tsv`, `mitochondrial_nuclear_hits.tsv` | yes | the cut's two BLAST tables |
| `02.assembly/{sample}/mitochondria/mitochondrial_genetic_code.tsv` | yes | one row: the genetic code of the mitochondrion, and where it came from ([The genetic code table](#the-genetic-code-table)) |
| `02.assembly/{sample}/mitochondria/contigs_mitochondrial_cut.fasta` | yes | the cut's mitochondrial contigs, each cut to one copy or as it came |
| `02.assembly/{sample}/mitochondria/contigs_mitochondrial_chosen.fasta` | yes, in `longread` and `hybrid` | what the choice kept, before the opening |
| `02.assembly/{sample}/mitochondria/mitochondrial_choice.tsv` | yes, in `longread` and `hybrid` | one row: what the choice kept, and why |
| `02.assembly/{sample}/mitochondria/mitochondrial_opening.tsv` | yes | one row per mitochondrial contig: where it begins now, and why ([The files](#the-opening-table)) |
| `02.assembly/{sample}/mitochondria/reassembly/reads_for_assembly.fastq` | yes, in `longread` and `hybrid` | the reads Flye assembled (16 MB for the 82 kb genome of B05.10), so that the second assembly can be repeated by hand ([Using the second assembly yourself](#reassembly-by-hand)) |
| `02.assembly/{sample}/mitochondria/reassembly/flye/`, `medaka/`, `polypolish/` | yes, in `longread` and `hybrid` | the second assembly: Flye's folder, and the polished assembly where polishing runs |
| `02.assembly/{sample}/mitochondria/reassembly/hits_between_cut_contigs.tsv`, `self_hits.tsv`, `hits_against_cut.tsv` | yes, in `longread` and `hybrid` | the choice's three BLAST tables, with the columns of the cut's: the cut's file against itself, the second assembly against itself, and the second assembly against the cut's file |
| `02.assembly/{sample}/contigs_all.fasta` | yes | assembly with the mitochondrion |
| `02.assembly/{sample}/contigs_final.fasta` | yes | nuclear genome |
| `02.assembly/{sample}/contigs_mitochondrial.fasta` | yes | the mitochondrial genome: the contigs, each cut to one copy or as it came, or, in `longread` and `hybrid`, the second assembly when it passed its checks; a closed circle begins just before `cox1`, where the beginning of that gene is found |
| `logs/screen_mitochondria_{sample}.log`, `logs/separate_mitochondria_{sample}.log` | yes | counts and errors |
| `logs/cut_mitochondria_to_one_copy_{sample}.log` | yes | one NOTE line per mitochondrial contig and one WARNING line per flag |
| `logs/mitochondrial_genetic_code_{sample}.log` | yes | the line with the code, and the WARNING lines of the checks ([Messages](#genetic-code-messages)) |
| `logs/collect_mitochondrial_reads_{sample}.log`, `logs/subsample_mitochondrial_reads_{sample}.log`, `logs/assemble_mitochondrion_{sample}.log`, `logs/polish_mitochondrion_medaka_{sample}.log`, `logs/polish_mitochondrion_polypolish_{sample}.log` | yes, in `longread` and `hybrid`, where the step runs | read counts, and the tools' own messages |
| `logs/choose_mitochondrion_{sample}.log` | yes, in `longread` and `hybrid` | the NOTE line, and the WARNING line of the flag |
| `04.annotation/{sample}/mitochondrion/` | yes | the annotation of the mitochondrial genome: the summary, seven tables, the gene order, the genes in GenBank, GFF3 and FASTA format, the map, and the tools' own files ([The files](#annotation-files)) |
| `logs/open_mitochondrion_at_cox1_{sample}.log` | yes | the NOTE line of each circle, and miniprot's messages |
| `logs/annotate_mitochondrion_{sample}.log` | yes | the NOTE line, and a WARNING line for each tool that failed ([Messages](#annotation-messages)) |
| `logs/draw_mitochondrion_map_{sample}.log` | yes | gbdraw's messages, or why there is no map ([The map](#annotation-map)) |

The reference data of the annotation are in `00.resources/mitochondrion/`, once per output
folder ([The reference data](#annotation-reference-data)), and their log is
`logs/mitochondrion_reference_data.log`. Without the screen (`contigs` mode by default), only
`contigs_final.fasta` exists of these. The full output tree is on
[Output files](../reference/output.md).

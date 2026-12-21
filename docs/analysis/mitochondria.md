# Mitochondria

A fungal mitochondrial genome, usually some tens of kb and present in many copies per cell,
assembles as one more contig, or sometimes as two or more. This page describes how FunFlux
recognises these contigs, sets them apart from the nuclear genome, cuts a contig that holds the
genome more than once down to one copy, assembles the mitochondrion a second time from its own
reads in the long-read modes, works out its genetic code, and reports each call. Read it to
interpret `mitochondria/mitochondrial_screen.tsv`, `mitochondria/mitochondrial_copies.tsv`,
`mitochondria/mitochondrial_choice.tsv` and `mitochondria/mitochondrial_genetic_code.tsv`, or to
find out why no mitochondrion was split off.

With the default `parameters.mitochondria.mode: separate_confirmed`, FunFlux finds the
mitochondrial contig with BLAST, protects it from removal by the contig selector, cuts it down to
one copy of the genome when it holds more and the evidence is clear, and writes it to
`contigs_mitochondrial.fasta`. In `longread` and `hybrid` mode, FunFlux also assembles the reads
of the mitochondrion again, on their own, and writes that assembly instead when it is one
closed circle of the same genome. QUAST, BUSCO, the ITS search and funannotate then read only the
nuclear genome, `contigs_final.fasta`.

The mitochondrion is kept apart because of the genetic code. The mitochondria of most fungi use
genetic code 4, in which UGA codes for tryptophan. The mitochondria of *Saccharomyces cerevisiae*
and related yeasts use code 3, which changes AUA and CUN too. The nuclear gene predictor reads UGA
as a stop codon and calls false genes on a mitochondrial contig. Wherever the screen runs, FunFlux
also looks up in the NCBI taxonomy which code the sample's mitochondrion uses, and the optional AMR
screen translates the mitochondrial gene for cytochrome *b* with that code
([The genetic code](#genetic-code)).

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
    | **flag** | a word in the `flags` column of `mitochondrial_copies.tsv` or `mitochondrial_choice.tsv` that marks a finding to check by eye; each flag also prints a `[FunFlux] WARNING` line |
    | **genetic code** | the table that says which amino acid each codon stands for; NCBI numbers the codes in use, code 1 being the standard code, which the nuclear genes of most fungi use |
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
filter cannot remove the mitochondrion before it is set apart. The split and the cut come last,
after polishing, and in the long-read modes the second assembly and the choice follow them. The
genetic code needs only the screen table, so it is worked out any time after
`screen_mitochondria`. The steps, in order:

| Step | Rule | Reads | Writes, in `02.assembly/{sample}/` |
|---|---|---|---|
| 1 | `blast_contigs` | the draft contigs | `contaminants/blastout` |
| 2 | `screen_mitochondria` | `blastout`, the draft contigs, the NCBI taxonomy file `nodes.dmp` of the BLAST database folder; in `longread` and `hybrid` also `assembly_evidence.tsv`, from `assembly_evidence` ([below](#with-assembler-evidence-longread-hybrid)) | `mitochondria/mitochondrial_screen.tsv`, `mitochondria/confirmed_mitochondrial.ids` |
| 3 | `select_contigs` | the confirmed IDs, among others | `contaminants/contigs_decontam.fasta`, with the confirmed contigs kept whatever their genus |
| 4 | polishing (long-read modes, where it runs), then `finalize_assembly` | the kept contigs | `contigs_all.fasta` |
| 5 | `separate_mitochondria` | `contigs_all.fasta`, the confirmed IDs | `contigs_final.fasta`, `mitochondria/contigs_mitochondrial_uncut.fasta` |
| 6 | `cut_mitochondria_to_one_copy` | `mitochondria/contigs_mitochondrial_uncut.fasta`; `contigs_final.fasta`, to look for nuclear DNA in the mitochondrial contigs; `mitochondria/mitochondrial_screen.tsv`, for the assembler's mark of a circle | `contigs_mitochondrial.fasta` (in `longread` and `hybrid`: `mitochondria/contigs_mitochondrial_cut.fasta`), `mitochondria/mitochondrial_copies.tsv`, `mitochondria/mitochondrial_self_hits.tsv`, `mitochondria/mitochondrial_nuclear_hits.tsv` |
| 7 | `longread` and `hybrid` only: `collect_mitochondrial_reads`, `subsample_mitochondrial_reads`, `assemble_mitochondrion`, the polishing of the second assembly where it runs, `choose_mitochondrion` | the long reads aligned to the draft, `contaminants/{sample}_map.bam` (the screen's [coverage track](decontamination.md#coverage-track)); the confirmed IDs; the cut's FASTA and table | `contigs_mitochondrial.fasta`, `mitochondria/mitochondrial_choice.tsv`, `mitochondria/reassembly/` ([A second assembly from the reads](#reassembly)) |
| any time after 2 | `mitochondrial_genetic_code` | `mitochondria/mitochondrial_screen.tsv`; the NCBI taxonomy files `nodes.dmp` and `names.dmp` of the BLAST database folder; the species in the annotation table | `mitochondria/mitochondrial_genetic_code.tsv` ([The genetic code](#genetic-code)) |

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
`genetic_code`, sets the genetic code of the mitochondrion ([The genetic code](#genetic-code)).

```yaml
parameters:
  mitochondria:
    mode: separate_confirmed          # off | report | separate_confirmed
    min_direct_blast_qcov: 35
    min_assembler_coverage_ratio: 3.0
    very_strong_qcov: 70
    genetic_code: auto                # auto, or the number of an NCBI genetic code
```

| Key | Default | Allowed | Used in |
|---|---|---|---|
| `mode` | `separate_confirmed` | `off`, `report`, `separate_confirmed` | every mode with the screen |
| `min_direct_blast_qcov` | 35 | number > 0 and ≤ 100 | every mode with the screen |
| `min_assembler_coverage_ratio` | 3.0 | number > 0 | `longread`, `hybrid` |
| `very_strong_qcov` | 70 | number > 0 and ≤ 100 | `longread`, `hybrid` |
| `genetic_code` | `auto` | `auto` (any case; an empty value too), or the number of an NCBI genetic code: 1-6, 9-16 or 21-33 | every mode: with the screen, rule `mitochondrial_genetic_code` reads it; without the screen, only the AMR screen does |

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

`screen_mitochondria`, `separate_mitochondria`, `cut_mitochondria_to_one_copy` and
`mitochondrial_genetic_code` run with every setting of `mitochondria.mode`, and so do the steps
of the second assembly in the long-read modes, so a finished sample has the same set of files.
With `off` and `report`,
`confirmed_mitochondrial.ids`, the mitochondrial FASTA files and the BLAST tables of the cut and
the choice are empty, no read is assembled, and the copy table and the choice table hold their
header lines only.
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

FunFlux does not annotate the mitochondrial genome.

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
cut writes four files, and its FASTA file has another name in the long-read modes:

| File, in `02.assembly/{sample}/` | Content | Read by |
|---|---|---|
| `contigs_mitochondrial.fasta` (`contigs`, `illumina`) | the confirmed mitochondrial contigs, each cut to one copy or as it came; an empty file when there are none | the AMR screen when it is on, for cytochrome b ([Two runs](amr.md#two-runs)), and the contig summary, for the contig names |
| `mitochondria/contigs_mitochondrial_cut.fasta` (`longread`, `hybrid`) | the same | the second assembly and the choice ([A second assembly from the reads](#reassembly)) |
| `mitochondria/mitochondrial_copies.tsv` | one row per mitochondrial contig: what was found, what was done and why ([The copy table](#the-copy-table)) | you; in `longread` and `hybrid` also the choice, which reads the length of one copy and the flags from it |
| `mitochondria/mitochondrial_self_hits.tsv` | BLAST of each mitochondrial contig against itself | the cut |
| `mitochondria/mitochondrial_nuclear_hits.tsv` | BLAST of each mitochondrial contig against `contigs_final.fasta` | the cut |

In `longread` and `hybrid` the cut's FASTA file is not yet the final one: the choice writes
`contigs_mitochondrial.fasta`, either the second assembly or the cut's file unchanged.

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
repeat of the genome. The cut sets the piece aside first and then looks for copies in the rest of
the contig. Each contig gets one of four verdicts:

| `verdict` | What the contig holds |
|---|---|
| `one_copy` | one copy of the genome, or a part of it |
| `overlapping_ends` | one copy whose two ends overlap, by less than 5 % of a copy |
| `more_than_one_copy` | more than one copy: the part beyond the first copy is at least 5 % of a copy long |
| `fold_back` | one copy with a reversed piece at one end |

A contig with both an extra copy and a reversed piece is `more_than_one_copy`, and its `fold_back`
column gives the piece.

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
| `several_mitochondrial_contigs` | the sample has more than one mitochondrial contig: the genome may be in pieces, or one contig may be another version of the same genome | add up the lengths and compare them with a published mitochondrial genome: on the B05.10 reads of the validation page, Flye gave the genome as two contigs, of 79,494 and 2,842 bp. In `longread` and `hybrid`, the choice tells pieces from versions: the `version_contigs` column of the [choice table](#the-choice-table) names a contig that is another version of a longer one ([Pieces or versions](#pieces-or-versions)) |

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
| 6 | `choose_mitochondrion` | BLAST of the cut's file against itself, which tells pieces of the genome from versions of it ([below](#pieces-or-versions)), and of the second assembly against itself and against the cut's file; then the five checks below | `contigs_mitochondrial.fasta`, `mitochondria/mitochondrial_choice.tsv`, `mitochondria/reassembly/hits_between_cut_contigs.tsv`, `mitochondria/reassembly/self_hits.tsv`, `mitochondria/reassembly/hits_against_cut.tsv` |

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

A second assembly that passes is written to `contigs_mitochondrial.fasta` under the name of the
cut's longest contig, followed by the words `reassembled_from_reads`:

```text
>ptg000029l reassembled_from_reads
```

The name is the cut's because the contig summary and the AMR screen know the mitochondrial
contigs by their names in the draft; the added words show that the sequence is new. When the cut
had more than one contig, the names of the others are no longer in the file, though the contig
summary still marks those contigs as mitochondrial. Flye starts the circle at a point of its own,
so the second assembly can start at another place in the genome than the cut. When a check
fails, the cut's file is copied to `contigs_mitochondrial.fasta` unchanged.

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

When the choice keeps the cut, `contigs_mitochondrial.fasta` is the cut's file unchanged, so a
version stays in it next to the longer contig. To keep the genome only once, delete the version
from the file by hand and run the workflow again, as described under
[Using the second assembly yourself](#reassembly-by-hand).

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
Flye stops with an error, for example, when the reads are too few to assemble.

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
([The steps](#reassembly-steps)) over `contigs_mitochondrial.fasta`, and give its contig the header line the choice would have written,
the name of the cut's longest contig followed by `reassembled_from_reads`. Then run the workflow
again with the same command: Snakemake re-runs the steps that read the file, the contig summary
and the AMR screen, and the steps that follow them. A later run that repeats the choice, for
example after a change to the screen's settings, writes the file again.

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
and writes it to `mitochondria/mitochondrial_genetic_code.tsv`. In FunFlux 2.2.0 one step reads
that table: the AMR screen, which translates the mitochondrial gene for cytochrome *b* with the
code ([Two runs](amr.md#two-runs)). FunFlux does not annotate the mitochondrial genome, so with
the AMR screen off, the default, the code is only recorded.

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
| 1 | the organism of the best direct hit of a confirmed mitochondrial contig (the screen table's `best_mito_taxids`), the longest contig first | `best_hit` | the taxonomy gives a code for that organism. When BLAST lists several taxonomy IDs for the hit, they must all give the same code; if not, the next contig is tried |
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
number of its own, run it on its own, with its own configuration and output folder. A changed `genetic_code` runs the look-up again and, when the
AMR screen is on, `amr_chroquetas` and the MultiQC report; nothing else.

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

## When no mitochondrion is confirmed

`contigs_mitochondrial.fasta` is then empty, and a mitochondrion that was assembled stays in
`contigs_final.fasta` and is annotated as nuclear. The screen table shows why:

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
| `02.assembly/{sample}/mitochondria/contigs_mitochondrial_cut.fasta` | yes, in `longread` and `hybrid` | the cut's mitochondrial contigs, each cut to one copy or as it came |
| `02.assembly/{sample}/mitochondria/mitochondrial_choice.tsv` | yes, in `longread` and `hybrid` | one row: what the choice kept, and why |
| `02.assembly/{sample}/mitochondria/reassembly/reads_for_assembly.fastq` | yes, in `longread` and `hybrid` | the reads Flye assembled (16 MB for the 82 kb genome of B05.10), so that the second assembly can be repeated by hand ([Using the second assembly yourself](#reassembly-by-hand)) |
| `02.assembly/{sample}/mitochondria/reassembly/flye/`, `medaka/`, `polypolish/` | yes, in `longread` and `hybrid` | the second assembly: Flye's folder, and the polished assembly where polishing runs |
| `02.assembly/{sample}/mitochondria/reassembly/hits_between_cut_contigs.tsv`, `self_hits.tsv`, `hits_against_cut.tsv` | yes, in `longread` and `hybrid` | the choice's three BLAST tables, with the columns of the cut's: the cut's file against itself, the second assembly against itself, and the second assembly against the cut's file |
| `02.assembly/{sample}/contigs_all.fasta` | yes | assembly with the mitochondrion |
| `02.assembly/{sample}/contigs_final.fasta` | yes | nuclear genome |
| `02.assembly/{sample}/contigs_mitochondrial.fasta` | yes | the mitochondrial genome: the contigs, each cut to one copy or as it came, or, in `longread` and `hybrid`, the second assembly when it passed its checks |
| `logs/screen_mitochondria_{sample}.log`, `logs/separate_mitochondria_{sample}.log` | yes | counts and errors |
| `logs/cut_mitochondria_to_one_copy_{sample}.log` | yes | one NOTE line per mitochondrial contig and one WARNING line per flag |
| `logs/mitochondrial_genetic_code_{sample}.log` | yes | the line with the code, and the WARNING lines of the checks ([Messages](#genetic-code-messages)) |
| `logs/collect_mitochondrial_reads_{sample}.log`, `logs/subsample_mitochondrial_reads_{sample}.log`, `logs/assemble_mitochondrion_{sample}.log`, `logs/polish_mitochondrion_medaka_{sample}.log`, `logs/polish_mitochondrion_polypolish_{sample}.log` | yes, in `longread` and `hybrid`, where the step runs | read counts, and the tools' own messages |
| `logs/choose_mitochondrion_{sample}.log` | yes, in `longread` and `hybrid` | the NOTE line, and the WARNING line of the flag |

Without the screen (`contigs` mode by default), only `contigs_final.fasta` exists of these. The
full output tree is on [Output files](../reference/output.md).

# Adapter trimming and the adapter screen

An Oxford Nanopore (ONT) read starts with the sequencing adapter, with the barcode of a barcoded
library, or with both. Left in the reads, they can end up at the ends of the assembled contigs,
most often just outside the telomere. FunFlux therefore removes them from ONT reads before
assembly, with fastplong, and searches every assembly for adapter sequence afterwards, in every
mode.

Dorado removes adapters and barcodes when it is run by hand (`dorado basecaller`, kit14 kits), but
reads basecalled live in MinKNOW, or with `dorado duplex`, usually keep them. A FASTQ file does not
say which, so FunFlux looks at the reads themselves. PacBio HiFi reads are not trimmed: the PacBio
software that makes them moves reads with adapter sequence to a separate file of failed reads.

```mermaid
---
config:
  themeVariables:
    fontSize: 14px
  flowchart:
    nodeSpacing: 35
    rankSpacing: 35
---
flowchart TD
    R([raw ONT reads]) --> S[find the adapter and the barcode block<br/>find_ont_adapter<br/>all reads]
    S --> T[fastplong removes exactly that sequence<br/>trim_ont_adapters]
    T --> F[Filtlong]
    F --> C[count the adapters left<br/>check_ont_trimming]
    F --> H[hifiasm or Flye]
    H --> A([draft assembly])
    A --> B[search the contigs for adapters and barcodes<br/>blast_adapters, screen_adapters]
    S -.->|the trimmed sequence| B
    B --> Q([adapter column of the contig summary<br/>Adapters table of the MultiQC report])
```

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **adapter** | the short synthetic DNA that brings a molecule to the nanopore. ONT gives its ligation, native and rapid adapters the same top strand, `CCTGTACTTCGTTCAGTTACGTATTGCT`; the reads of the rapid barcoding kits examined so far show only its first part ([Rapid barcoding kits](#rapid-barcoding-kits)) |
    | **barcode block** | in a barcoded library, the 24 bp barcode between two fixed sequences, its flanks. Native barcoding: `AAGGTTAA`, the barcode and `CAGCACCT`, after the adapter. Rapid barcoding: `GCTTGGGTGTTTAACC`, the barcode and a fixed sequence of 50 bp |
    | **trimmed sequence** | what fastplong removes from the reads of one sample: the adapter, the adapter and its barcode block, a barcode block alone, or a sequence you set |
    | **chimeric read** | one read that holds two molecules joined end to end, with an adapter between them |
    | **end hit** | adapter sequence within 100 bp of a contig end |
    | **telomere** | the tandem repeat (TTAGGG in most filamentous fungi) at the end of every chromosome |
    | **rule** | one step of the workflow as Snakemake defines it, such as `trim_ont_adapters`; the console and the log files in `logs/` use its name |

## Settings

The key goes in the block named after the mode, `parameters.longread` or `parameters.hybrid`:

| `ont_adapter` | Effect |
|---|---|
| `detect` (the default; also empty, an unquoted `null`, `true`, `yes` or `on`) | FunFlux works the sequence out from the reads, and leaves the reads as they are when it finds neither the adapter nor a barcode block in them |
| a sequence of 20 to 200 bases of A, C, G and T | that sequence is trimmed, as written |
| `off` (also `false`, `no`, `none`, or `null` in quotes) | no trimming: Filtlong reads the raw reads, as in FunFlux v2.0.0 |

A sequence that is a short unit repeated end to end, such as a telomere repeat, is refused when the
workflow starts. A sequence shorter than 50 bp gets a NOTE, because fastplong then trims it only at
the read ends (see below). A sequence that lacks the 20 bp core of the adapter (next section) gets
a NOTE too, and is still trimmed as written; the barcode block of a rapid barcoding kit never
holds the core, so for it the NOTE is expected. The contig adapter screen has no thresholds to set.

## How the sequence is found

Rule `find_ont_adapter` reads every read of the sample once; on the 5.8 Gb *Botrytis cinerea*
B05.10 file this took about two minutes.

1. **The adapter.** The first 150 bp of every read are searched for the 20 bp core of the adapter
   top strand, `TTCGTTCAGTTACGTATTGC`. The core must match exactly, so reads whose adapter carries
   a basecalling error there are not counted: the share of reads with the adapter is a lower
   bound. The reads of the rapid barcoding kits examined so far never show the whole core; their
   barcode block is found on its own
   ([A barcode block with no adapter](#a-barcode-block-with-no-adapter)).
2. **The block after it.** In a barcoded library most reads continue after the adapter with the
   same barcode block, while in a library without barcodes they continue into the genome, which
   differs from read to read. FunFlux takes the longest block, up to 120 bp, that at least 60 % of
   the reads with the adapter share. In B05.10 the 40 bp native barcode block was shared by 87 %
   of them; the most common 44 bp sequence, by 1 %.
3. **ONT's published barcodes.** The sequence after the adapter is compared with the 96 native
   and 96 rapid barcodes that ONT publishes in its Chemistry Technical Document
   ([References](#references)); a read counts for a barcode when at most 3 of the 24 barcode
   bases differ. In B05.10, 92.9 % of the reads with
   the adapter carry native barcode NB24, and no other barcode reaches 1 %. Behind the adapter,
   the list names the barcode and sorts the reads of a file that holds several barcodes; the
   sequence trimmed for each barcode is still the block found in its own reads. ONT publishes the
   rapid barcodes only in part, so the reads are the safer source, and a kit or barcode the list
   lacks is trimmed all the same. Reads with no adapter in front are the exception: their flank
   differs from read to read, so they share no single block, and the block as ONT publishes it is
   trimmed ([A barcode block with no adapter](#a-barcode-block-with-no-adapter)).
4. **The decision.**
    - When fewer than 1 % of reads start with the adapter, and fewer than 1 % start with a barcode
      block, nothing is trimmed and the reads pass through unchanged. Either they were trimmed
      before, or they carry a sequence the scan does not know.
    - When published barcodes are found, each in at least 1 % of the reads with the adapter, the
      adapter followed by each barcode's block is trimmed. Two or more barcodes above 10 % get a
      NOTE, because such a file may hold several samples; a barcode below 10 % is usually a few
      reads of a neighbouring sample assigned to this one, and it is trimmed without a note.
    - Otherwise the trimmed sequence is the adapter followed by the block, if there is one, or the
      adapter alone (a library without barcodes).
    - When the adapter is not found but at least 1 % of reads start with a native or rapid
      barcode block, each block found in at least 1 % of the reads is trimmed
      ([A barcode block with no adapter](#a-barcode-block-with-no-adapter)). Two or more
      trimmed blocks, each in at least 10 % of the reads that start with a block, get the same
      NOTE. When no block is found in enough reads, nothing is trimmed, and a NOTE names the
      most common published barcodes, three at most ([Limits](#limits)).

    Besides its 1 %, a barcode needs at least 10 reads to be trimmed. A block that is a short
    tandem repeat is never added. Behind the adapter, a block with barcode flanks around a barcode
    that ONT does not publish is trimmed as found, with a NOTE. When the reads continue with two
    or more different blocks that are not published barcodes, only the part they share is
    trimmed, with a NOTE: those sequences then stay in the reads, and the adapter screen reports
    them. Write the whole sequence into `ont_adapter` to trim it.

The file `01.reads/{sample}/long/adapters/{sample}_adapter_scan.tsv`
([Output files](../reference/output.md#01reads)) counts, for every 10,000 reads of the file, the
reads with the adapter and the reads with a barcode block and no adapter. A batch of
already-trimmed reads in an otherwise untrimmed file shows up there: in the public B05.10 file,
reads 1 to about 95,000 carry almost no adapter, and most of the reads after them do.

### A barcode block with no adapter

Reads can start with a barcode block while the search of step 1 finds no adapter in front of it:

- **Reads of the rapid barcoding kits.** They show the adapter only in part, and never its whole
  core ([Rapid barcoding kits](#rapid-barcoding-kits)).
- **Reads whose adapter carries a read error in its core.** In a native-barcoded file that was
  not trimmed, these are most of the reads counted here. Of the 315,306 B05.10 reads, 83,315 are
  counted (76,346 with FunFlux 2.1.0 and 2.2.0, which asked for exact flanks). They do not
  change the decision, which is taken on the reads with the adapter.
- **Reads whose adapter was removed at basecalling while the barcode stayed** would count in the
  same way.

Such a read counts when one of ONT's published barcodes lies in its first 150 bp, with at most 3
of its 24 bases differing, directly behind the flank of its kit: `AAGGTTAA` for a native barcode,
`GCTTGGGTGTTTAACC` for a rapid one. What follows the barcode is not compared.

- **The flank need not be exact.** In rapid-kit reads its first four bases are read at low
  quality, and in most reads at least one of them differs from the published sequence
  ([Rapid barcoding kits](#rapid-barcoding-kits)). Up to a quarter of the flank may therefore
  differ, in both kits: 2 of the 8 native bases, 4 of the 16 rapid ones.
- **A read that begins inside the flank** counts when it holds at least half of it; at most a
  quarter of the bases it holds may then differ.
- **The sequence trimmed is the block as ONT publishes it**: the barcode between its two fixed
  sequences, 40 bp for a native barcode and 90 bp for a rapid one.
- **A barcode that ONT does not publish** counts only between flanks that match exactly, because
  the flanks are then all there is to go by. Its block is trimmed as found, and the summary line
  on the console says that the barcode is not in ONT's list.

The count is a lower bound, and it can be several times too low: in four of the five rapid-kit
runs examined it held 18 to 66 % of the reads that carry a published barcode in their first
150 bp (the fifth, DRR1079440, has almost no reads with a barcode). The reads it misses have a
flank that differs in more than a quarter of its bases, or a missing or an extra base, which a
comparison base by base does not follow. The count only has to show which barcode the reads
carry: fastplong, given the block, searches every read for it.

## What fastplong does with it

Rule `trim_ont_adapters` runs fastplong 0.7.1 with the most common sequence (`-s`), and with a
FASTA file of every sequence to trim, in both orientations (`-a`). fastplong searches the first
200 bp of every read for the `-s` sequence and the last 200 bp for its reverse complement, which
is how the barcode and adapter sit at the end of a native-barcoded read; the `-a` sequences are
searched at both ends as written, which is how every barcode of a file that holds several is
trimmed. fastplong allows a quarter of the bases to differ and removes the sequence together with
everything outside it. FunFlux adds:

| Option | Why |
|---|---|
| `--trimming_extension 0` | fastplong's default cuts 10 more bases past the sequence, which after a whole adapter and barcode are genome: on B05.10 it shortened every read that starts in a telomere |
| `-Q -L` | fastplong's quality and length filters stay off: Filtlong, the next step, is the read filter of the workflow |
| `--disable_chimera_splitting`, when a sequence to trim is shorter than 50 bp | fastplong also cuts a read where it finds the sequence in the middle (a chimeric read). With the 28 bp adapter alone, that split 1,041 B05.10 reads, and 1,001 of them were not chimeric; with the 68 bp adapter and barcode it split 72, and the 57 of them that could be checked were all genuine joins |

Rule `check_ont_trimming` then counts, among the reads kept after fastplong and Filtlong (the
reads the assembler gets), those that still start with the adapter and, when a barcode block was
trimmed, those that still hold the last 20 bases of the most common trimmed sequence in their
first 150 bp. The console line gives both counts, and either of them above 1 % prints a NOTE;
the run goes on. Reads in which no adapter was found before trimming, such as those of the rapid
barcoding kits, show none after it either: for them the second count
(`reads_with_end_of_trimmed_sequence` in `{sample}_adapter_check.tsv`) is the one that tells.
The 20 bases must match exactly, so this count is a lower bound too.

fastplong's own guess of the adapter is never used. fastplong guesses from the first reads of the
file only, and takes the most common sequence at the read ends. In fungal reads that can be the
telomere repeat: on B05.10 it chose `CCCTAA…` and `TTAGGG…`, trimmed the telomeres from the reads,
and the assembly kept a telomere at 2 contig ends instead of 34.

## The contig adapter screen

Rule `blast_adapters` searches the draft contigs of every sample, in every mode, with BLAST
(`blastn -task blastn-short`) for:

| Sequences | Source |
|---|---|
| ONT adapters, the 96 native barcodes and the 96 rapid barcodes with their flanks | ONT Chemistry Technical Document (shipped with FunFlux) |
| PacBio and MGI adapters | NCBI UniVec (shipped with FunFlux) |
| Illumina adapters and primers | NCBI UniVec build 10.1, downloaded into the run, because Illumina's sequences are copyrighted |
| the sequence trimmed from the sample's reads | rule `find_ont_adapter` (trimmed ONT samples) |

Rule `screen_adapters` keeps a hit when at least 90 % of its aligned bases are identical and it
is at least 20 bp long within 100 bp of a contig end, or at least 28 bp long, a whole adapter,
inside a contig. Overlapping hits form one locus. The end rule does not ask how much of an adapter
record is covered, because adapter is often cut short at the very end of a contig, and a barcode
whose adapter was trimmed must still count.

The result goes into the `adapter` column of the contig summary (`none`, `at_end`, `internal` or
`at_end+internal`), into `02.assembly/{sample}/eval/adapter_screen.tsv` with one row per locus,
and into the Adapters table of the MultiQC report. The screen changes no contig and no verdict.

The `adapters` column of `adapter_screen.tsv` names the records that matched a locus, the one
with the longest match first, and `longest_hit` is the length of that match. The order matters
for a rapid barcode block, which matches every rapid record over the sequences they all share,
and only the record of its own barcode over the whole 90 bp:

- When `longest_hit` is 60 or more and the first barcode named is a rapid one, it is the barcode
  in the contig. The rapid barcodes named after it match in part only and are not there.
- The names that begin with `{sample}_trim_` are the sequences trimmed from the sample's reads.
  They too can match a rapid block in part, so they do not show which block is in the contig:
  the first barcode named does.
- Where a contig end cuts a rapid block to fewer than 60 bp, too little of its barcode may be
  left, and the first barcode named can be another one.

!!! note "Before a GenBank submission"

    The lists cover the common adapters only. NCBI screens every genome submitted to GenBank with
    its own tool, FCS-adaptor, which is distributed as a container; run it on the genome before you
    submit.

## What it did on *Botrytis cinerea* B05.10

The public B05.10 ONT reads (SRR40741277) are native-barcoded, and about 70 % of them were not
trimmed at basecalling. FunFlux `longread` mode assembled them with hifiasm, as delivered and after
trimming:

| Reads given to hifiasm | Chromosomes in one contig | Contig ends with a telomere | Contigs with a telomere at both ends | Median distance from the telomere to the contig end | Contig ends with adapter or barcode |
|---|---|---|---|---|---|
| as delivered | 18 of 18 | 34 | 15 | 78 bp | 28 |
| adapter only trimmed (28 bp) | 18 of 18 | 35 | 17 | 72 bp | 27 |
| adapter and barcode trimmed (68 bp, the sequence FunFlux finds) | 18 of 18 | 34 | 15 | 0 bp | 0 |

Trimming the adapter and barcode removed them from every contig end and brought most telomeres to
the very end of their contig. The telomere counts changed by no more than two. The last row is the
FunFlux 2.1.0 validation run
([Validation on public genomes](../about/validation.md#adapter-trimming)). The first two are FunFlux
2.0.0 runs, on the reads as delivered and on reads trimmed beforehand with fastplong. Trimming also
changed the mitochondrion: from the trimmed reads, hifiasm assembled it as a longer contig of more
than one copy instead of the circle of 82,351 bp
([Other results](../about/validation.md#other-results)).

With Flye, the reads as delivered left adapter or barcode at 17 of 54 contig ends, and the trimmed
reads at none. The public reference genome of B05.10 (ASM14353v4) gives no hit in the screen.

These numbers come from one strain, one native-barcoding kit and one barcode.

## Rapid barcoding kits

Reads of ONT's rapid barcoding kits show the adapter only in part, and never the 20 bp core by
which FunFlux recognises it: in five public runs, none of 248,106 reads holds the core. The
schematic compares the start of a native-barcoded read with that of a rapid-kit read.

![Schematic of the first bases of two Oxford Nanopore reads, drawn to scale. Native barcoding: a few bases (median 6), the adapter of 28 bp, then the barcode block of 40 bp, made of a flank of 8 bp, the barcode of 24 bp and a second flank of 8 bp, then the DNA of the organism. Rapid barcoding: the first part of the adapter, poorly read, 22 to 29 bp, then the barcode block of 90 bp, made of a flank of 16 bp, the barcode of 24 bp and a fixed sequence of 50 bp, then the DNA of the organism.](../assets/benchmark/ont_read_start_light.svg#only-light)
![Schematic of the first bases of two Oxford Nanopore reads, drawn to scale. Native barcoding: a few bases (median 6), the adapter of 28 bp, then the barcode block of 40 bp, made of a flank of 8 bp, the barcode of 24 bp and a second flank of 8 bp, then the DNA of the organism. Rapid barcoding: the first part of the adapter, poorly read, 22 to 29 bp, then the barcode block of 90 bp, made of a flank of 16 bp, the barcode of 24 bp and a fixed sequence of 50 bp, then the DNA of the organism.](../assets/benchmark/ont_read_start_dark.svg#only-dark)

- **Each bar is the start of one read**, from its first base, drawn to scale. The lengths are
  in base pairs.
- **The bracket marks the barcode block**: the barcode between the two fixed sequences of its
  kit. FunFlux names the block from the reads, and fastplong removes it together with everything
  in front of it.
- **The pale segment with the dashed outline is the adapter as a rapid-kit read shows it**: its
  first part only, poorly read. Its length differs from read to read; it is drawn at 26 bases,
  and its median is 22 to 29 in the four runs whose reads carry barcodes.

The table lists the same parts with their sequences.

| Library | Start of the read, in order |
|---|---|
| native barcoding (B05.10) | a few bases (median 6); the adapter, 28 bp; the barcode block, 40 bp (`AAGGTTAA`, the barcode, `CAGCACCT`); the genome |
| rapid barcoding | 22 to 29 poorly read bases (the median of each run), which hold the first part of the adapter; the barcode block, 90 bp (`GCTTGGGTGTTTAACC`, the barcode, a fixed sequence of 50 bp); the genome |

The bases in front of the block of a rapid-kit read are the start of the adapter, read at low
quality. In 20 to 64 % of the reads that start with a block, they hold ten or more bases in a
row of the adapter (fewer than 0.3 % would by chance), and their mean base quality is 5 to 10,
against 23 to 28 in the barcode. The adapter stops at about base 20 of its 28: of the 7,445
reads with such a stretch, 10 show any of its last seven bases, which hold the end of the core.
In the native-barcoded B05.10 reads the adapter runs to its last base. ONT gives the rapid
adapter the same top strand as the others, and its basecaller Dorado searches the reads of the
current rapid barcoding kits for it; Porechop's adapter list has the shortened form for kit
SQK-RBK004, 21 bases followed directly by the flank ([References](#references)). fastplong
removes these bases together with the block. The block sits at the start of the read: fewer
than 1 % of the reads of at least 1 kb hold kit sequence at their end.

The low quality reaches into the flank. In reads whose last eight flank bases are exact, each of
the first four agrees with the published sequence in 4 to 64 % of the reads, depending on the
base and the run, at a mean base quality of 3 to 6; the sixth to eighth agree in at least 94 %.
FunFlux 2.1.0 and 2.2.0 counted a barcode block with no adapter only when both of its flanks
matched to the base, and missed nearly all of them. Since FunFlux 2.3.0, a quarter of the flank
may differ ([A barcode block with no adapter](#a-barcode-block-with-no-adapter)). The table
gives, for each run, the reads that start with the barcode block each version finds most often.
A block is trimmed when it is found in at least 1 % of the reads.

| Run | Organism | Kit | Reads | FunFlux 2.2.0 | FunFlux 2.3.0 |
|---|---|---|---|---|---|
| SRR30870266 | *Klebsiella pneumoniae* | SQK-RBK004 | 19,091 | 6 (0.03 %): nothing trimmed | 6,285 (32.9 %): RB11 trimmed |
| DRR1062093 | a bacterium, not named | SQK-RBK114.96 | 29,715 | 28 (0.09 %): nothing trimmed | 3,263 (11.0 %): RB44 trimmed |
| ERR16717241 | *Bacillus cereus* | SQK-RBK114, 24 or 96 barcodes (not stated) | 70,147 | 872 (1.2 %): RB10 trimmed | 6,208 (8.8 %): RB10 trimmed |
| ERR17348184 | *Diutina catenulata*, a yeast | SQK-RBK114.96 | 106,395 | 7 (0.01 %): nothing trimmed | 1,442 (1.4 %), and 1,294 (1.2 %) of a second barcode: RB95 and RB96 trimmed |
| DRR1079440 | *Corynebacterium* sp. | SQK-RBK114.96 | 22,758 | 0: nothing trimmed | 2 (0.01 %): nothing trimmed |
| SRR40741277, the control | *Botrytis cinerea* B05.10 | native barcoding | 315,379 | 2 (<0.01 %): nothing trimmed | 145 (0.05 %): nothing trimmed |

The control is the B05.10 file after fastplong had removed its adapter and native barcode:
properly trimmed reads stay far below 1 % with FunFlux 2.3.0 too.

The chart shows the same shares on a logarithmic axis.

![Dot chart on a logarithmic axis with one row per public read set, showing the share of reads that start with the barcode block that FunFlux 2.2.0 finds most often (hollow blue circle) and with the one that FunFlux 2.3.0 finds most often (filled red circle). A dashed line at 1 % separates reads left as they are from reads whose block is trimmed. Klebsiella pneumoniae rises from 0.03 to 32.9 %, the unnamed bacterium from 0.09 to 11.0 %, Bacillus cereus from 1.2 to 8.8 % and the yeast Diutina catenulata from 0.01 to 1.4 %; the Corynebacterium run and the Botrytis cinerea control stay below 0.1 %.](../assets/benchmark/rapid_barcode_blocks_light.svg#only-light)
![Dot chart on a logarithmic axis with one row per public read set, showing the share of reads that start with the barcode block that FunFlux 2.2.0 finds most often (hollow blue circle) and with the one that FunFlux 2.3.0 finds most often (filled red circle). A dashed line at 1 % separates reads left as they are from reads whose block is trimmed. Klebsiella pneumoniae rises from 0.03 to 32.9 %, the unnamed bacterium from 0.09 to 11.0 %, Bacillus cereus from 1.2 to 8.8 % and the yeast Diutina catenulata from 0.01 to 1.4 %; the Corynebacterium run and the Botrytis cinerea control stay below 0.1 %.](../assets/benchmark/rapid_barcode_blocks_dark.svg#only-dark)

- **Each row is one read set.** The hollow circle is the share of its reads that start with the
  barcode block FunFlux 2.2.0 finds most often; the filled circle is that share for FunFlux
  2.3.0, with the name of its barcode beside it.
- **The dashed line is the 1 % threshold.** To its right, in the shaded area, the block is
  trimmed; to its left, the reads are left as they are. Three runs cross the line with FunFlux
  2.3.0. *Bacillus cereus* was above it already and rises from 1.2 to 8.8 %.
- **The axis is logarithmic.** Each tick is ten times the one before, so that shares from 0.01 %
  to 33 % fit in one chart.
- **Four of the five rapid-kit runs are bacterial.** The barcode block is part of the kit, not of
  the genome, and is the same whatever organism is sequenced, so these runs test the search as a
  fungal run would. The effect on a fungal assembly is shown with the yeast
  ([The yeast, assembled three ways](#the-yeast-assembled-three-ways)).

### What reaches the assembler

With the default settings, Filtlong discards reads shorter than 1 kb, so only longer reads reach
the assembler. Among the reads of at least 1 kb, the table counts those with a 12 bp piece of the
kit's fixed sequence (the rapid flank, or the 50 bp after the barcode) within 150 bp of either
end, before and after fastplong removed the block chosen by FunFlux 2.3.0.

| Run | Reads of at least 1 kb | With kit sequence, as delivered | With kit sequence, after trimming |
|---|---|---|---|
| SRR30870266 | 16,481 | 16,433 (99.7 %) | 432 of 16,275 (2.7 %) |
| DRR1062093 | 9,105 | 9,084 (99.8 %) | 172 of 8,861 (1.9 %) |
| ERR16717241 | 8,865 | 143 (1.6 %) | 99 of 8,864 (1.1 %) |
| ERR17348184 | 81,456 | 866 (1.1 %) | 444 of 81,452 (0.5 %) |

The runs fall into two groups:

- **Runs that still carry the kit's sequence** (SRR30870266, DRR1062093). Nearly every read of at
  least 1 kb holds it. FunFlux 2.2.0 left it in the reads; after trimming with FunFlux 2.3.0,
  2.7 % and 1.9 % of the reads still hold it.
- **Runs that appear to have been trimmed at basecalling** (ERR16717241, ERR17348184). Of the
  reads of at least 1 kb, 1.6 % and 1.1 % hold kit sequence. The reads that start with a barcode
  block are mostly fragments of about 100 bp (median 103 and 106 bp), little more than the kit's
  own sequence, and Filtlong discards them whether they are trimmed or not. Trimming changes
  little in such a file.

### The yeast, assembled three ways

The yeast reads (ERR17348184) were assembled three times with FunFlux `longread` mode and
hifiasm: as FunFlux 2.2.0 treats them, with the RB95 block written into `ont_adapter`, and with
FunFlux 2.3.0 on `detect`.

| Reads given to hifiasm | Reads trimmed by fastplong | Nuclear contigs | Nuclear genome size | BUSCO complete (debaryomycetaceae_odb12) | rDNA units | Contigs with adapter or barcode |
|---|---|---|---|---|---|---|
| FunFlux 2.2.0, `detect`: nothing trimmed | 0 | 12 | 14,801,053 bp | 81.2 % | 100 | 0 |
| the RB95 block given in `ont_adapter` | 3,881 | 12 | 14,737,579 bp | 81.2 % | 90 | 0 |
| FunFlux 2.3.0, `detect`: RB95 and RB96 trimmed | 4,430 | 12 | 14,737,579 bp | 81.2 % | 90 | 0 |

The nuclear genomes of the last two assemblies, twelve contigs each (`contigs_final.fasta`), are
identical, base for base: FunFlux 2.3.0 finds by itself the sequence that had to be given by
hand before. Both differ from the first assembly in three of the twelve contigs: by one base in
one contig, and by the number of ribosomal DNA (rDNA) units in two others. The rDNA units,
counted as copies of the end of the 18S gene, lie in tandem, and an assembler does not resolve
such an array reliably: a small change in the reads can move the count. Here the reads given to
hifiasm differed in 275 reads that trimming had shortened by about 70 bp, and in about a hundred
reads at the edge of Filtlong's selection. No assembly holds adapter or barcode.

hifiasm's draft also holds mitochondrial contigs, 32, 31 and 34 in the three assemblies, so the
drafts differ in all three. The runs ended with the assembly, before the mitochondrial genome is
finished, and it was not compared.

### Limits

- **The 1 % threshold applies to each barcode, and the count is a lower bound.** In the yeast
  file the two barcodes reached 1.4 % and 1.2 %. When the barcode reads of a file are spread over
  several barcodes, each can stay below 1 %, and the file is left as it is. When these reads
  are together at least 1 % of all reads, a NOTE on the console gives their number and the
  most common published barcodes, three at most, and `{sample}_adapter_choice.tsv` and the
  report list those barcodes as `not trimmed`. Below 1 % there is no NOTE and no such entry;
  `reads_with_barcode_block_only` in `{sample}_adapter_choice.tsv` still gives their number. To
  trim such a file, write the block of the sample's barcode into `ont_adapter`: the 90 bp of its
  record in `workflow/data/adapters/ont_chtd.fasta`, for example `ONT_rapid_barcode_RB95` for
  barcode 95.
- **fastplong does not find every block.** In the two runs that carried the kit's sequence, 2 to
  3 % of the reads of at least 1 kb still hold some of it after trimming. The contig adapter
  screen shows whether it reached the assembly.
- **No fungal rapid-kit run that carries the kit's sequence on nearly every read was tested.**
  The two runs that do are bacterial; their reads were scanned and trimmed, not assembled.
  Untrimmed reads of a ligation kit were not tested either, nor reads of a rapid kit without
  barcodes: with neither the whole core nor a barcode block to find, the scan is expected to
  leave them as they are.

!!! note "Samples assembled with FunFlux 2.2.0 or older"

    **Output folders of 2.2.0.** An update does not scan the reads of a finished folder again. To
    have a rapid-kit sample trimmed, run it in a new output folder, or add
    `--forcerun find_ont_adapter` to the command: this repeats the trimming, Filtlong, the
    assembly and every later step of each ONT sample of the run, and replaces their finished
    results. Two annotations of the same genome differ at about 1 % of the gene models
    ([Run-to-run differences](run-to-run-differences.md)), so use a new output folder to keep
    the old results.

    **Output folders of 2.0.0 and 2.1.0.** Started from the same launch folder as before, the
    usual command repeats all these steps by itself and replaces the finished results. To keep
    them, use a new output folder. A dry run (`-n`) lists the steps beforehand.

    A folder cleaned with `clean_funflux_output.sh` cannot be run again and needs a new output
    folder in any case.

## References

- Oxford Nanopore Technologies. Chemistry Technical Document, version
  CHTD_500_v1_revAV_24July2026, sections 14 (barcodes) and 15 (adapters).
  <https://nanoporetech.com/document/chemistry-technical-document>
- Oxford Nanopore Technologies. Dorado, the basecaller: the barcode flanks of each kit in
  `dorado/utils/barcode_kits.cpp`, and the adapter searched for each kit in
  `dorado/demux/adapter_primer_kits.cpp`, as read on 30 December 2026.
  <https://github.com/nanoporetech/dorado>
- Wick R.R. Porechop: the adapter list `porechop/adapters.py`, as read on 30 December 2026.
  <https://github.com/rrwick/Porechop>

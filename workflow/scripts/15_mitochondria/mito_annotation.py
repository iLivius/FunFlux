#!/usr/bin/env python3
"""Annotate the mitochondrial genome of one sample.

NEW in FunFlux 2.2.0. Rule annotate_mitochondrion (15_mitochondria.smk) runs it once
per sample, in every mode that has the contamination and mitochondrion screen.

What goes in:    the mitochondrial contigs that the screen set apart from the nuclear
                 genome, in their final form: cut to one copy of the genome, in the
                 long-read modes replaced by a new assembly when that passed its checks,
                 and a circle opened just before the gene cox1.
What it finds:   the protein genes with their exons and introns, the tRNA and rRNA genes,
                 the group of each intron, and the ORFs of homing endonucleases and
                 maturases, proteins that many of these introns encode.
What comes out:  thirteen files in 04.annotation/{sample}/mitochondrion/: a summary, seven
                 tables, the gene order and, through mito_files.py, the same genes as
                 GenBank, GFF3 and two FASTA files. Also the sample's row of the MultiQC
                 report, and the tools' own outputs in the folder tools/.
Who uses them:   people. In the workflow, only two rules read them: draw_mitochondrion_map
                 draws the map from the GenBank file, and multiqc shows the row.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# FunFlux sets the mitochondrial genome apart from the nuclear genome, so that
# funannotate never sees it: the nuclear gene predictors know neither the
# mitochondrial genetic code (code 4 in most fungi, where TGA means tryptophan)
# nor the group I and group II introns of mitochondrial genes. Up to and including
# FunFlux 2.1.0, the mitochondrial genome was therefore delivered without any annotation.
#
# A fungal mitochondrial genome carries a well-known set of genes: up to 15
# protein genes, the two rRNA genes (rns and rnl, for the small and the large
# subunit of the mitochondrial ribosome) and about 25 tRNA genes, often split by
# introns that carry genes of their own. Known genes can be found by comparison
# with the same genes of other fungi, which is what this script does, with tools
# FunFlux already pins. The result is an automatic draft: good enough to see what
# the genome holds, how its genes are split and in which order they lie, but to
# be checked by hand before it is published or submitted to a database.
#
# Words used all through this file:
#   the copy check       the step that checks whether a mitochondrial contig holds its
#                        genome more than once, and cuts it down to one copy (rule
#                        cut_mitochondria_to_one_copy, mito_copies.py)
#   the choice           in the long-read modes, the step that keeps either the cut
#                        contigs or a new assembly of the mitochondrial reads (rule
#                        choose_mitochondrion, mito_choice.py)
#   search sequence      what the tools read: a contig or, for a circle, the contig
#                        followed by "the copy", its first bases once more (CIRCULAR
#                        CONTIGS, below)
#   gene model           the exons of one protein gene, as this script places them
#   mini-exon            an exon of 3 to 30 bases, which miniprot's base run skips
#   homing endonuclease  a protein that many introns encode. It cuts a copy of the gene
#                        that lacks the intron, and so helps the intron to spread into it
#   maturase             a protein, also encoded in an intron, that helps the intron to
#                        splice
#
# =============================================================================
# DATA FLOW
# =============================================================================
# main(), at the end of this file, takes these steps from top to bottom; its docstring
# numbers them.
#
#   contigs + circular or not (copy check, choice) + genetic code
#        |
#        +--> search.fasta (circular contigs with a copy of their start)
#               |
#               +--> miniprot x 2 + mito_gene_models.py --> protein gene models
#               +--> tRNAscan-SE -O ----------------------> tRNAs
#               +--> cmsearch, rRNA models ---------------> rRNA genes (pieces joined)
#               +--> getorf + hmmsearch ------------------> ORFs with their domains
#        |
#        +--> the search sequences + the introns of the protein and rRNA genes
#               |                                         --> introns.fasta
#               +--> cmsearch, Rfam intron models --------> group I / II
#        |
#        +--> positions mapped back to the contigs --> seven tables, the gene
#        |                                             order and the summary
#        +--> file_features() + mito_files.py -------> the GenBank, GFF3 and FASTA
#        |                                             files, from the same genes
#        +--> report_cells() ------------------------> the sample's row of the report
#
# =============================================================================
# WHAT IS FOUND, AND HOW
# =============================================================================
#   protein genes   miniprot aligns the proteins of the 15 genes from 295 fungal
#                   mitochondrial genomes (MITOS2's reference data, refseq89f) to
#                   the contigs, with the genetic code of the sample, and
#                   mito_gene_models.py (next to this script) turns the best
#                   alignment of each gene into a gene model: its exons, with the
#                   intron borders moved to the group I or group II splice sites,
#                   its start and stop codons, and flags for what needs a check.
#                   miniprot runs twice (mito_gene_models.py says why); the base
#                   run gives the models, the sensitive run only the very short
#                   exons that the base run skips.
#   tRNA genes      tRNAscan-SE in its organelle mode (-O), with a file that
#                   lists the codons the sample's genetic code reads differently
#                   from the standard code, so that each tRNA is named after the
#                   amino acid its anticodon stands for in this code.
#   rRNA genes      Infernal's cmsearch with MITOS2's two rRNA models, of which only
#                   the sequence profile is used (RRNA_SEARCH says why). An rRNA
#                   gene split by introns is found as several matches, one per
#                   piece; the matches of one model on one strand that lie at most
#                   RRNA_MAX_GAP apart are joined into one gene, and the gaps of at
#                   least RRNA_MIN_INTRON bases between them are reported as introns.
#                   In 745 public genomes, one recorded rRNA gene was missed (the short
#                   rns of Rozella allomycis), and 99 % of them were found at the recorded
#                   place. The ends are approximate: 95 % of the starts and 92 % of the
#                   ends of rns, and 77 % of both of rnl, lay within 100 bp of the
#                   recorded ones.
#   intron groups   cmsearch with Rfam's models of the group I (RF00028) and the
#                   group II (RF00029) intron, run once on the search sequences
#                   and on each intron on its own (its sequence, read on its
#                   gene's strand); the next section says why both. An intron
#                   takes the group of its best significant match: in its own
#                   sequence, or in the search sequence on its strand with at
#                   least half of the match inside it. Without such a match its
#                   group is unknown. These models find the conserved core of an
#                   intron, so a missing match does not mean that the intron is
#                   not of either group.
#   ORFs            getorf (EMBOSS) lists every stretch between two stop codons
#                   of at least MIN_ORF_BP bases, in all six frames, and hmmsearch
#                   looks in them for the protein domains of homing endonucleases
#                   (LAGLIDADG, GIY-YIG, HNH), of reverse transcriptases and
#                   maturases (group II introns) and of the polymerases of
#                   mitochondrial plasmids: 15 Pfam families, each with the
#                   threshold that Pfam sets for it. Only the ORFs with such a domain
#                   are reported, with the intron that holds them, if any. An ORF in
#                   an intron is reported from its first whole codon inside the
#                   intron (place_orfs() says why).
# From these, the script writes the tables, works out each intron's place in its
# gene's coding sequence ("after codon 143"), the base composition, the codon
# usage, the gene order and a summary in plain sentences. mito_files.py (next to
# this script) writes the same genes into files that other programs open: GenBank,
# GFF3, and the proteins and coding sequences as FASTA.
#
# =============================================================================
# CIRCULAR CONTIGS: THE SEARCH SEQUENCE
# =============================================================================
# A mitochondrial genome is usually a circle. Rule open_mitochondrion_at_cox1
# (mito_opening.py) lets it begin 50 bases before cox1, where a gene is rarely cut;
# a circle on which the beginning of cox1 was not found still begins where the
# assembler opened it. So a gene can still run across position 1. The tools read
# a contig as a straight line, so they would see such a gene as two pieces at
# the two ends of the contig. Each circular contig is therefore searched as its
# sequence followed by a copy of its first EXTENSION bases (the whole contig, when
# it is shorter): every feature up to EXTENSION bases long lies whole somewhere in
# this "search sequence". (Of the 10,213 protein genes in the records of 745 public
# genomes, two are longer: the cox1 of Tuber calosporum, 66 kb, and of Exserohilum
# turcicum, 60 kb.) Then:
#   * a feature that starts in the copy (beyond the contig's end) repeats one at
#     the start of the contig, and is left out;
#   * a feature that starts before the contig's end and runs into the copy crosses
#     position 1. Its positions beyond the end are written as the positions they
#     copy (minus the contig length), so in the tables its end is smaller than its
#     start, and its exons or pieces are listed as two stretches, one at each end;
#   * a feature near the start of the contig that is only a part of a feature
#     crossing position 1 (an ORF cut short at position 1, for example) is left
#     out, as the crossing feature holds it whole.
# cmsearch's E-values grow with the length of the sequence searched; it is told
# the length of the contigs themselves (-Z), so neither the copy nor the introns
# written out again for the intron search (below) change the scale: the same
# score always gives the same E-value. hmmsearch is told
# the number of ORFs that start within the contigs (-Z) for the same reason: its
# E-values grow with the number of ORFs searched, and the copy adds ORFs.
#
# Each intron is searched for Rfam's intron models twice: within the search
# sequence, and as a sequence of its own. cmsearch first screens a sequence with
# quick filters, and whether a moderate match passes them depends on the
# sequence around it. In the tests, a group I match in an intron of cox1 of
# Botrytis cinerea B05.10 (E = 5e-08) was missed in the genome as assembled,
# but found when the circle was opened elsewhere and in the intron on its own.
# Searched on its own, on the other hand, an intron can lose a match that lies
# near one of its ends or that the filters let through only within the genome.
# On 11 public genomes, 19 introns had a significant match only within the
# genome, 9 only on their own, and 123 both ways, always to the same model; so
# an intron takes the best match of the two. Both searches are one cmsearch run
# on one file: cmsearch screens and scores each sequence of a file on its own,
# and -Z makes the E-values those of a search of the contigs.
#
# Which contigs are circular is read from two tables of earlier steps:
#   * in the long-read modes, when rule choose_mitochondrion kept the new assembly
#     of the mitochondrial reads: Flye closed it into a circle (check 2 of mito_choice.py);
#   * otherwise, the copy check (mitochondrial_copies.tsv): its circle column says
#     closed_by_assembler or shown_by_repeat, and its flags show no extra copy,
#     reversed piece or overlap of the ends left in the contig (each of these
#     would make the contig's end run on into something other than its start).
# Every other contig is treated as linear: no copy is added, and a gene within
# reach of one of its ends is reported as possibly partial.
#
# =============================================================================
# THE FILES
# =============================================================================
#   in  --contigs              contigs_mitochondrial.fasta: the mitochondrial
#                              genome (empty when no contig was confirmed)
#   in  --opening-table        mitochondrial_opening.tsv (rule
#                              open_mitochondrion_at_cox1): its note says where each
#                              circle begins and why, for the summary; its column
#                              opened says whether that is just before cox1 (at_cox1),
#                              for the row of the report
#   in  --copies-table         mitochondrial_copies.tsv (rule
#                              cut_mitochondria_to_one_copy): the columns contig,
#                              circle and flags are read
#   in  --choice-table         mitochondrial_choice.tsv (rule choose_mitochondrion,
#                              long-read modes): the column kept is read; empty in
#                              the other modes
#   in  --genetic-code-table   mitochondrial_genetic_code.tsv (rule
#                              mitochondrial_genetic_code): the code and its source
#   in  --depth-table          {sample}_depth.tsv (rule contig_depth): the read
#                              depth of every contig of the draft, for the copy
#                              number of the mitochondrial genome; empty in contigs
#                              mode, which has no reads
#   in  --proteins, --rrna-models, --orf-families
#                              the reference data (rule
#                              mitochondrion_reference_data, 00.resources/mitochondrion/)
#   in  --intron-models        Rfam's two intron models (shipped with FunFlux in
#                              workflow/data/mitochondrion/)
#   in  --species              the species of the sample (column 2 of the annotation
#                              table), for the GenBank and GFF3 files
#   out --summary, --genes, --introns, --orfs, --trnas, --rrnas, --composition,
#       --codon-usage, --gene-order
#                              the summary, the seven tables and the gene order; the
#                              columns of the tables are listed below, under THE
#                              TABLES' COLUMNS
#   out --genbank, --gff3, --proteins-fasta, --cds-fasta
#                              the genes in the four file formats of mito_files.py
#   out --mqc                  the sample's row of the table "Mitochondrial genome" of
#                              the MultiQC report (rule multiqc reads it)
#   out --tools-dir            the tools' own files: the search sequences
#                              (search.fasta), miniprot's alignments
#                              (miniprot_base.gff, miniprot_sensitive.gff),
#                              tRNAscan-SE's table and structures (trnascan.txt,
#                              trnascan.ss), cmsearch's tables (rrna.tbl,
#                              introns.tbl) and what its intron search read
#                              (introns.fasta: the search sequences, then each
#                              intron on its own), the ORFs (orfs.faa) and
#                              their domains (orfs.domtbl), the genetic-code
#                              file of tRNAscan-SE (trnascan_code.txt), and one
#                              log per tool run
#
# =============================================================================
# WHEN SOMETHING FAILS
# =============================================================================
# The annotation only reports: nothing later in the workflow reads its files but the
# map of the genome (rule draw_mitochondrion_map) and the report (rule multiqc, which
# shows the sample's row). So a tool that fails gives a
# "[FunFlux] WARNING" line (in the log, on the console and in the summary) that
# names the tool and its log and says what is missing, and the job still ends
# normally, so the rest of the run goes on. What is missing is left out rather
# than shown as "none found":
#   * miniprot's base run, tRNAscan-SE, the rRNA search, getorf or hmmsearch:
#     the table that only that tool fills keeps its header line alone (for miniprot
#     two tables: the genes and the codon usage), and the summary says "not searched"
#     for that part;
#   * the intron search: the introns stay listed, with the group "not searched";
#   * miniprot's sensitive run: the mini-exons it would add are missing, so the
#     introns on either side of each are listed as one, and the later introns of
#     that gene get lower numbers.
# When the search for the protein genes or for the rRNA genes failed, the introns of
# those genes are missing too. This shows in two places:
#   * an ORF that lies in none of the introns found may lie in a missing one. Its
#     location then reads, for example, "not in an intron found (protein genes not
#     searched)", and the ORF is given whole, from stop codon to stop codon, so it can
#     begin before its intron;
#   * an intron of an rRNA gene may hold a protein gene that nobody looked for. Its
#     contents then say "protein genes not searched".
# What is missing from the tables is missing from the GenBank, GFF3 and FASTA files too;
# the first two then say INCOMPLETE at their top, and rule draw_mitochondrion_map draws
# no map.
# A table from an earlier FunFlux step that cannot be read is a different matter (a
# fault of FunFlux itself, or a file changed by hand): the job stops with a
# "[FunFlux] ERROR" line.
#
# Every other message starts with "[FunFlux] NOTE"; the rule copies all these
# lines from the log to the console.
#
# The script needs Biopython (for the genetic codes and the GenBank file) and the five
# programs it runs (miniprot, tRNAscan-SE, cmsearch, getorf and hmmsearch); rule
# annotate_mitochondrion runs it in envs/mitochondrion.yaml, which holds them all.

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field

# From Biopython: CodonTable holds NCBI's genetic codes by their number (the amino acid of each
# codon, and the stop codons); protein_letters_1to3 turns an amino acid's letter into its
# three-letter name (W into Trp).
from Bio.Data import CodonTable
from Bio.Data.IUPACData import protein_letters_1to3

# mito_files.py and mito_gene_models.py sit in the same folder as this script. Python
# puts the folder of the script it runs at the front of its search path, so these
# imports find them without any setting. In the code, mito_gene_models.py goes by the
# name models_module; gene_models are the genes found.
import mito_files
import mito_gene_models as models_module


# =============================================================================
# SETTINGS, WITH THE REASONS FOR THEIR VALUES
# =============================================================================

# How many bases of its start are copied after a circular contig (CIRCULAR CONTIGS, at
# the top of this file, says why, and how long the genes are).
EXTENSION = 50000

# The shortest stretch searched for protein domains: 240 bases between two stop
# codons, 80 codons. The homing endonucleases and maturases of fungal mitochondrial
# introns are longer (about 200 to 800 amino acids); a shorter limit would only add
# noise. (An ORF in the ORF table can still be shorter: when its stretch begins before
# the intron, the table gives only the part inside the intron.)
MIN_ORF_BP = 240

# A cmsearch match counts when its E-value is at most this: Infernal's own
# threshold for a significant ("included") match.
SIGNIFICANT_EVALUE = 0.01

# Two matches of one rRNA model on one strand belong to the same gene when the
# gap between them is at most this long (an intron of the rRNA gene). In the records
# of 745 public genomes, 6 of the 805 introns of rnl are longer, up to 10.2 kb; the part
# of the gene behind such an intron can then be listed as an extra match. This assumes that a
# circular contig is much longer than the gap, as a whole mitochondrial genome
# is: on a circular contig shorter than about 10 kb, a match could be joined to
# its own repeat in the copy of the contig's start.
RRNA_MAX_GAP = 6000

# A gap shorter than this between two matches of one rRNA model is not reported
# as an intron: the matches are joined into one piece. Some stretches of an rRNA
# gene differ so much between fungi that the model does not match them; the gap is
# then a part of the gene. In the 745 test genomes, at the genes whose record lists introns
# and whose two ends agree with ours within 200 bases, 192 of the 222 gaps of 60 to 249
# bases are no introns, and 607 of the 650 longer ones are. Limits of 200 and 300 bases
# make more errors.
RRNA_MIN_INTRON = 250

# How cmsearch looks for the rRNA genes: with the sequence profile of each model alone
# (--hmmonly), not with the folding of the RNA. The full search compares the folding only
# where a row of quick filters lets the sequence through. One of them wants the whole gene in
# one stretch, so an rnl that introns cut into many pieces scores low there, and the check for
# biased composition that follows takes what is left for a chance match. Of 487 public
# genomes, 90 lost their rnl that way: 1 of 219 with an rnl in one or two pieces, 48 of 67
# with six or more. The two rRNAs are conserved enough to be found by their sequence: the
# profile found all 90. In the 349 rnl genes that both searches found, it also found more of
# the recorded introns: 369 of 442 (the full search 235). The price: it left 202 gaps that the
# records do not list as introns (the full search 95).
RRNA_SEARCH = ["--hmmonly"]

# On a linear contig, a tRNA gene this close to a contig end may go on beyond it.
# tRNAscan-SE still finds most tRNA genes that lack up to 8 bases at one end, and does
# not say so. In a test, 110 tRNA genes of public genomes were each cut short by 1, 2, 4, 6
# and 8 bases, at the start and at the end. 1,012 of these 1,100 shortened genes were found,
# and 1,011 of them ended within 5 bases of the contig's end.
TRNA_EDGE = 5

# A match, a gene or the protein domain of an ORF lies "inside" an intron when at least
# this share of it lies within the intron's borders.
INSIDE_SHARE = 0.5

# The two rRNA models of MITOS2's reference data (their names inside the model
# file), with the gene name and the product written in the tables.
RRNA_MODELS = {
    "rrnS-bact": ("rns", "small subunit ribosomal RNA"),
    "rrnL-bact": ("rnl", "large subunit ribosomal RNA"),
}

# The same products by gene name, {"rns": "small subunit ribosomal RNA", "rnl": ...}, for the
# code that knows the gene but not the model: the rRNA table, the GenBank and GFF3 files, and the
# sample's row of the report. values() gives the (gene, product) pairs of RRNA_MODELS.
RRNA_PRODUCTS = {gene: product for gene, product in RRNA_MODELS.values()}

# Rfam's two intron models (their names inside the model file), with the group
# and the Rfam accession written in the tables.
INTRON_MODELS = {
    "Intron_gpI": ("group I", "RF00028"),
    "Intron_gpII": ("group II", "RF00029"),
}

# The genetic codes getorf knows. EMBOSS numbers its tables like NCBI, except for
# its table 0 (the standard code with ATG as the only start codon); for a search
# between stop codons only the stops matter, so NCBI's number can be given as it
# is. The codes of fungal mitochondria (4, 3, 1, 16, 23) are all among them.
GETORF_CODES = {1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23}

# Why a gene may be missing, for the summary: absences that are normal biology.
MISSING_GENES_NOTE = (
    "A missing gene is not always an error: some filamentous fungi carry atp9 in the nucleus "
    "instead (Podospora anserina, for example), Saccharomyces and its close relatives and the "
    "fission yeasts have no nad genes, and rps3 is missing in some lineages."
)

# The place where an intron matters for fungicide resistance. The G143A change in
# cytochrome b (cob) gives resistance to the QoI fungicides (strobilurins). In
# fungi whose cob gene holds a group I intron right after codon 143, that change
# would break the splicing of the intron, so it is not expected to arise
# (Grasso et al. 2006, Pest Management Science 62: 465, from the cob genes of
# plant pathogens; Vallieres et al. 2011, Applied and Environmental Microbiology
# 77: 2088, who showed in Saccharomyces cerevisiae that the change hinders the
# splicing of that intron).
QOI_GENE = "cob"
QOI_CODON = 143


# =============================================================================
# THE TABLES' COLUMNS
# =============================================================================
# The columns of the seven tables and of the sample's row of the report, in the order in which
# they are written. The functions gene_rows(), intron_rows(), orf_rows(), trna_rows(),
# rrna_rows(), composition_rows(), codon_usage_rows() and report_cells() make the rows;
# write_table() and write_mqc_row() write them.

# The protein genes, one row per gene: first those found, then those not found.
#   status             complete;
#                      partial (the end of a linear contig may have cut the gene);
#                      weak_match (too little of the reference protein aligned, or too poorly:
#                      probably not a gene; see WEAK_MATCH in mito_gene_models.py);
#                      not_found (only the columns gene, product, status and check are filled in)
#   start, end         the gene's first and last base on the contig's + strand
#                      (on a circular contig, end < start for a gene that crosses
#                      position 1)
#   exons, introns     how many of each the gene has
#   exon_coordinates   the exons as start-end, in the order of the + strand
#   cds_length         the joined exons, in bases, stop codon included
#   protein_length     amino acids, without the stop
#   start_codon, stop_codon   the first and the last three bases of the joined exons, also when
#                      they are no start or stop codon; the check column then says so
#   closest_reference  the species of the reference protein that aligned best
#   reference_record   the genome record that this protein comes from (NC_037773)
#   identity_percent   the share of identical amino acids in the whole alignment
#   reference_aligned  the stretch of the reference that aligned to the exons of the
#                      model; exons that the clean-up of the model dropped (clean_up() in
#                      mito_gene_models.py) do not count (the status weak_match goes by the
#                      whole alignment)
#   check              what needs a look, in plain sentences, or ok
GENES_COLUMNS = ["gene", "product", "status", "contig", "strand", "start", "end", "exons", "introns",
                 "exon_coordinates", "cds_length", "protein_length", "start_codon", "stop_codon",
                 "closest_reference", "reference_record", "identity_percent", "reference_aligned",
                 "check"]
# The introns of the protein genes and of the rRNA genes, one row per intron.
#   intron             its number in its gene, from the gene's start
#   position_in_gene   for a protein gene, the codon the intron follows: "after
#                      codon 143"; "(+1)" or "(+2)" when it falls one or two
#                      bases into the next codon. For an rRNA gene, the pieces it
#                      lies between (its borders are then approximate).
#   group, group_evidence   group I, group II or unknown, and the Rfam match
#                      ("not searched" when the intron search failed)
#   borders_fit        which splice rule the borders fit (protein genes only)
#   contents           the ORFs with a domain and the protein genes it holds
#   note               for cob, what an intron right after codon 143 means for fungicide
#                      resistance (see QOI_GENE above); for an rRNA gene, that the borders are
#                      approximate; otherwise -
INTRONS_COLUMNS = ["gene", "intron", "contig", "strand", "start", "end", "length", "position_in_gene",
                   "group", "group_evidence", "borders_fit", "contents", "note"]
# The ORFs with a domain of the 15 Pfam families, one row per ORF.
#   start, end         from its first codon to its stop codon, the stop codon included
#                      (on the - strand, the first codon is at end). The first codon is
#                      the one after the stop codon before the ORF or, when that stop
#                      codon lies before the intron, the first whole codon of the intron.
#                      The true start codon is not known
#   length_aa          amino acids, without the stop
#   family             one name for the ORF (LAGLIDADG endonuclease, ...)
#   pfam_domains       each family found, with its best domain E-value
#   location           the intron that holds its best protein domain ("cob intron 3"), or
#                      "outside the introns of the genes found". When a gene search failed, the
#                      introns of those genes are missing, and it reads, for example, "not in an
#                      intron found (protein genes not searched)"
#   note               that it can be read on from the exon before its intron, that the
#                      end of a linear contig may cut it, or that it crosses position 1;
#                      otherwise -
ORFS_COLUMNS = ["orf", "contig", "strand", "start", "end", "length_aa", "family", "pfam_domains",
                "location", "note"]
# The tRNA genes, one row per gene.
#   gene               trn + the amino acid's letter + the anticodon in RNA
#                      letters, the usual form for mitochondrial genomes:
#                      trnW(uca)
#   amino_acid         as tRNAscan-SE names it (Trp); Undet when it could not tell, Sup when the
#                      anticodon reads a stop codon
#   anticodon          as tRNAscan-SE writes it (DNA letters)
#   length             in bases, an intron included
#   intron             start-end of an intron inside the tRNA, or -
#   score              tRNAscan-SE's score; higher is better
#   note               an unclear amino acid, an anticodon that reads a stop codon, a possible
#                      pseudogene, or a gene that crosses position 1; otherwise -
TRNAS_COLUMNS = ["gene", "amino_acid", "anticodon", "contig", "strand", "start", "end", "length",
                 "intron", "score", "note"]
# The rRNA genes, one row per joined set of matches: status gene for the best
# set of each model, extra_match for another set of the same model elsewhere,
# not_found when the model matched nowhere.
#   pieces             how many pieces the gene is in: 1 for a gene without an intron
#   piece_coordinates  the pieces as start-end, in the order of the + strand
#   score, evalue      the scores of the set's matches added up, and the E-value of the best one
#   model_positions    the first and the last position of the rRNA model that the matches reach
#   note               how exact the ends are and, where it applies, the number of pieces, what an
#                      extra match can be, or that the gene crosses position 1
RRNAS_COLUMNS = ["gene", "product", "status", "contig", "strand", "start", "end", "pieces",
                 "piece_coordinates", "score", "evalue", "model_positions", "note"]
# The base composition of the genome and its parts, one row each: the whole genome, the
# protein-coding exons, the introns, the rRNA genes, the tRNA genes and the stretches between the
# genes; also each contig, when the genome is in several.
#   at_skew, gc_skew   (A - T) / (A + T) and (G - C) / (G + C): above 0, the strand read holds
#                      more A than T, or more G than C
COMPOSITION_COLUMNS = ["part", "length", "gc_percent", "at_skew", "gc_skew"]
# The codon usage of the complete protein genes, one row per codon.
#   count              how often the genes use it; their start codons are not counted
#   per_thousand       its count per 1,000 codons, the stop codons left out (- for a stop codon)
#   rscu               relative synonymous codon usage: the count divided by the count expected
#                      if all codons of the amino acid were used equally; 1 means no preference
CODON_USAGE_COLUMNS = ["codon", "amino_acid", "count", "per_thousand", "rscu"]
# The sample's row of the table "Mitochondrial genome" in the MultiQC report: the summary in
# figures. The names are short, so that the whole table fits on a screen. NA: does not apply, or
# is not known (a search that failed, no read depth).
#   Circle             yes or no; "1 of 2" when the genome is in several contigs
#   Begins at cox1     the same, but asked of the circles only; NA without a circle
#   Code               the number of the genetic code
#   Genes              the protein genes found
#   Introns            those of the protein genes and of the rRNA genes together
#   Copies             copies of the genome per nuclear genome, from the read depth
#   To check           what needs a look: genes not found or possibly cut, genes with a remark
#                      in the genes table, a copy left in the contig, searches that failed, and a
#                      pointer to the Warnings of the summary when there are any; otherwise
#                      "nothing"
MQC_COLUMNS = ["Contigs", "Length (bp)", "GC (%)", "Circle", "Begins at cox1", "Code",
               f"Genes (of {len(models_module.CORE_GENES)})", "Introns", f"rRNAs (of {len(RRNA_MODELS)})",
               "tRNAs", "Copies", "To check"]


class InputError(Exception):
    """A problem with an input file; main() turns it into a [FunFlux] ERROR line.

    The functions that read the contigs and the tables of earlier steps raise it: they stop at
    once, and the problem goes up to main(). Its text names the file and what is wrong with it.
    main() prints that text and ends with exit status 1, so that the rule fails. mito_opening.py,
    which uses these functions too, does the same.
    """


# =============================================================================
# THE CONTIGS AND THEIR COORDINATES
# =============================================================================
# Positions are counted in two ways, both from 1 and along the + strand:
#   * in the search sequence: this is what the tools report, and what every gene, intron and ORF
#     keeps while the script works on it. Up to the contig's length, it is the contig's own
#     position. A higher one lies in the copy of the contig's start: it is the contig's own
#     position plus the contig's length;
#   * in the contig itself: this is what the tables give. contig_position() and to_contig() of
#     mito_gene_models.py turn the first into the second.
# Example, on a circular contig of 1,000 bases: a gene at 950-1100 of the search sequence crosses
# position 1. It covers the contig's bases 950-1000 and 1-100, so the tables give it the start
# 950 and the end 100.
# In the search sequence, start is always the lower position and end the higher one, also for a
# gene on the - strand, which is read from its end to its start.

@dataclass
class Contig:
    """One mitochondrial contig and the sequence the tools search.

    A dataclass is a record with named fields; Python writes the code that fills them in. main()
    makes one Contig for each sequence of contigs_mitochondrial.fasta (mito_opening.py makes them
    too, for its search for cox1). The fields with a value after "=" have that value until main()
    sets them: search on every contig, beginning and opened_at_cox1 on the circles. The tools
    read search, which on a circle is longer than the contig; length is always the contig's own.
    """
    name: str
    sequence: str             # the contig itself (in this script in upper case)
    circular: bool
    topology_reason: str      # why it counts as circular or linear, for the summary
    search: str = ""          # the contig, or (circular) the contig + a copy of its start
    beginning: str = ""       # where a circle begins and why, for the summary
    opened_at_cox1: bool = False   # rule open_mitochondrion_at_cox1 let it begin before cox1

    @property
    def length(self):
        """The contig's own length in bases, without the copy. As a property, it is read like a
        field: contig.length."""
        return len(self.sequence)


def read_fasta(path):
    """The records of a FASTA file as (name, sequence) pairs, in file order.

    Takes in:  contigs_mitochondrial.fasta, the mitochondrial contigs of the sample (--contigs).
    Does:      takes the first word of a header line as the name, as every tool here uses it,
               and joins the lines of the sequence in upper case, because the script looks up
               codons, splice sites and single bases in upper case. Two records with the same
               name would be mixed up by the tools, so they stop the job with an InputError. A
               header line without a name does too.
    Gives back a list of pairs, such as [("ctg1", "ACGTAC"), ("ctg2", "GG")]. An empty file gives
    an empty list: the sample has no confirmed mitochondrial contig.
    Called by main(). mito_opening.py calls it as well, on the contigs as they are before the
    opening, but only for the check of their names.
    """
    records = []
    names = set()
    name = None               # the record being read; None before the first header line
    parts = []                # the lines of its sequence
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                # A new record begins, so the one before it is complete and can be stored.
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                # The name of the new one: the first word after the ">".
                words = line[1:].split()
                if not words:
                    raise InputError(f"{path}: a header line without a name")
                name = words[0]
                if name in names:
                    raise InputError(f"{path}: the contig name {name} occurs twice")
                names.add(name)
                parts = []
            elif line:
                parts.append(line)
    # No header line follows the last record, so it is stored here.
    if name is not None:
        records.append((name, "".join(parts).upper()))
    return records


def pieces_text(stretches, length):
    """Stretches of a search sequence written as the contig's own start-end pieces,
    joined with commas, in the order of the + strand of the search sequence.

    stretches are (start, end) pairs in search-sequence positions: the exons of a protein gene,
    the pieces of an rRNA gene, or the intron of a tRNA gene. length is the contig's own length.
    A stretch that crosses position 1 is written as two pieces. Example, on a circular contig of
    1,000 bases: [(800, 850), (950, 1100)] gives "800-850,950-1000,1-100".
    Called by gene_rows(), trna_rows() and rrna_rows(), for a column of their tables.
    """
    pieces = []
    for start, end in stretches:
        # to_contig() gives one (start, end) pair, or two when the stretch crosses position 1.
        pieces.extend(models_module.to_contig(start, end, length))
    return ",".join(f"{start}-{end}" for start, end in pieces)


def bases_shared(first, second, length):
    """How many bases two stretches of the same search sequence share, counted on
    the contig itself: a stretch in the copy counts at the place it copies.

    first and second are (start, end) pairs in search-sequence positions; length is the contig's
    own length. On a circular contig, a match can be reported in the copy while the intron that
    holds it is listed at the contig's start (or the other way round), so the positions are
    compared only after both are turned into the contig's own. Example, on 1,000 bases: 1050-1100
    is 50-100 of the contig, and shares 31 bases with 1-80.
    Called by is_inside() and intron_of_orf().
    """
    shared = 0
    # Each stretch is one piece of the contig, or two when it crosses position 1. Every piece of
    # the first is compared with every piece of the second.
    for a_start, a_end in models_module.to_contig(first[0], first[1], length):
        for b_start, b_end in models_module.to_contig(second[0], second[1], length):
            # Two pieces overlap from the later of their starts to the earlier of their ends. When
            # that end comes before that start, they do not meet.
            overlap_start = max(a_start, b_start)
            overlap_end = min(a_end, b_end)
            if overlap_end >= overlap_start:
                shared += overlap_end - overlap_start + 1
    return shared


def is_inside(item, container, length):
    """True when at least INSIDE_SHARE of the stretch item lies within container.

    Both are (start, end) pairs in search-sequence positions; length is the contig's own length.
    The share is taken of the item alone, so the container (an intron) may be much longer.
    Called by intron_of_orf() for a protein domain, assign_intron_groups() for a match to an
    intron model, and describe_introns() for a protein gene.
    """
    item_length = item[1] - item[0] + 1
    return bases_shared(item, container, length) >= INSIDE_SHARE * item_length


def drop_copies(items, contigs):
    """Leave out what the copy at the end of a circular contig adds twice.

    Takes in:  items, a list of TRNA, RRNAGene or ORF records (each has a contig, a strand, a
               start and an end, in search-sequence positions), and the Contig records.
    Does:      leaves out an item that starts beyond its contig's end: it lies wholly in the
               copy, and repeats an item at the contig's start. Then leaves out an item near the
               start of a circular contig that, moved by the contig's length, lies within an
               item that crosses position 1 on the same strand: it is a part of that item, cut
               short at position 1.
    Gives back the items kept, in their order. On a linear contig, these are all of them.

    Example, four ORFs on the + strand of a circular contig of 1,000 bases: 100-200 is kept;
    1100-1200 is the same ORF in the copy, and is left out; 950-1050 crosses position 1, and is
    kept; 1-50 is the end of that one (it is 1001-1050 in the copy), and is left out.
    Called by find_trnas(), join_rrna_matches() and find_orfs(). The protein genes do not need
    it: choose_alignments() of mito_gene_models.py keeps one alignment per gene, and none that
    starts in the copy.
    """
    # The Contig record of each name, to look up the length of the contig that an item lies on.
    by_name = {contig.name: contig for contig in contigs}
    # First, what starts in the copy goes.
    kept = [item for item in items if item.start <= by_name[item.contig].length]
    # Of the rest, those that cross position 1: they start in the contig and end in the copy.
    crossing = [item for item in kept
                if by_name[item.contig].circular and item.end > by_name[item.contig].length]
    # Then each item is compared with the others that cross position 1 on its contig and strand.
    result = []
    for item in kept:
        length = by_name[item.contig].length
        is_part = False
        for other in crossing:
            if other is item or other.contig != item.contig or other.strand != item.strand:
                continue
            # The place of the item in the copy is its own plus the contig's length. When the
            # other item covers that place, this one is a part of it.
            if other.start <= item.start + length and item.end + length <= other.end:
                is_part = True
                break
        if not is_part:
            result.append(item)
    return result


# =============================================================================
# READING THE TABLES OF EARLIER STEPS
# =============================================================================
# read_table_rows() reads the four tables that FunFlux's own scripts wrote (the copy check, the
# choice of the assembly, the opening of the circle and the genetic code). read_depths() reads the
# table of samtools coverage, whose header line begins with a #. A table that lacks what this
# script needs stops the job (see WHEN SOMETHING FAILS above).

def read_table_rows(path, needed_columns):
    """The rows of a tab-separated table with a header line, as dictionaries.

    Takes in:  the path of a table that an earlier step wrote, and the names of the columns that
               the caller will use.
    Does:      stops with an InputError when a needed column is missing, or a row ends before
               it, as in a file cut short by a full disk (a table of an earlier step that this
               script cannot use).
    Gives back one dictionary per row, {column name: the cell as text}, with all the columns of
    the table. A row of the copy check's table holds, for example, {"contig": "ctg1", "circle":
    "closed_by_assembler", "flags": "", ...}. A table with a header line only gives an empty list.
    Called by read_genetic_code() and by main(), here and in mito_opening.py.
    """
    with open(path, encoding="utf-8", newline="") as handle:
        # DictReader takes the column names from the first line, and gives every later line as a
        # dictionary with these names.
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []        # an empty file has no names (None)
        missing = [column for column in needed_columns if column not in columns]
        if missing:
            raise InputError(f"{path}: the column(s) {', '.join(missing)} are missing")
        rows = list(reader)
    # An empty cell is read as "", but a cell that the line does not reach as None. The rows are
    # counted from 2, as in the file, where the header is line 1.
    for number, row in enumerate(rows, start=2):
        if any(row[column] is None for column in needed_columns):
            raise InputError(f"{path}: line {number} is cut short")
    return rows


def read_genetic_code(path):
    """Read the sample's genetic code from mitochondrial_genetic_code.tsv: a dictionary
    with the number (int), its name, its source and the organism it came from.

    Takes in:  the table of rule mitochondrial_genetic_code: a header line and one row for the
               sample, with the columns sample, genetic_code, code_name, source, organism, taxid
               and note.
    Does:      checks that genetic_code is the number of one of NCBI's codes (the numbering has
               gaps: there is no code 7, for example). The searches read the codons with this
               code, so without a valid number the job stops with an InputError.
    Gives back, for example, {"number": 4, "name": "Mold Mitochondrial; ...", "source":
    "best_hit", "organism": "Botrytis cinerea"}, for a code taken from the best BLAST match, a
    mitochondrial sequence of Botrytis cinerea. main() uses the number for the searches, and
    summary_text() writes all four.
    Called by main(), here and in mito_opening.py.
    """
    rows = read_table_rows(path, ["genetic_code", "code_name", "source", "organism"])
    if not rows:
        raise InputError(f"{path}: the table has no row")
    row = rows[0]                                # the table is that of one sample
    text = row["genetic_code"].strip()
    # unambiguous_dna_by_id holds NCBI's codes, by their numbers.
    if not text.isdigit() or int(text) not in CodonTable.unambiguous_dna_by_id:
        raise InputError(f"{path}: {text!r} is not the number of a genetic code")
    return {"number": int(text), "name": row["code_name"], "source": row["source"],
            "organism": row["organism"]}


# The copy check's flags that leave something in the contig other than one copy
# of the genome: its end then runs on into an extra copy, a reversed piece or a
# repeat of its start, not into its start, and the contig is treated as linear.
NOT_ONE_COPY_FLAGS = ("extra_copy_not_removed", "reversed_piece_not_removed", "end_overlap_not_removed")


def decide_topology(names, copies_rows, choice_rows):
    """Decide which contigs are circles, and say why, from the table of the copy check and,
    in the long-read modes, that of the choice (see CIRCULAR CONTIGS at the top of this file).

    Takes in:  names, the contigs of contigs_mitochondrial.fasta; copies_rows, the rows of
               mitochondrial_copies.tsv, one per contig (the columns contig, circle and flags are
               used); choice_rows, the one row of mitochondrial_choice.tsv (its column kept is
               used), or an empty list in the modes without that table.
    Does:      decides which contigs are searched as circles. A wrong yes would join two ends
               that do not belong together, so a contig counts as a circle only when one of the
               two tables shows it; every other contig is linear.
    Gives back one entry per contig, such as {"ctg1": (True, "circular: the assembler closed it
    into a circle")}. The reason goes to the summary.
    Called by main(), here and in mito_opening.py.
    """
    # The new assembly of the mitochondrial reads was kept, which happens only when it is a closed
    # circle. The copy check's row describes the contig that it replaced, so it is not read.
    if choice_rows and choice_rows[0].get("kept", "") == "reassembly":
        reason = ("circular: it is the new assembly of the mitochondrial reads, which Flye closed "
                  "into a circle")
        return {name: (True, reason) for name in names}
    # Otherwise the copy check decides: its row for each contig, found by the contig's name.
    copies = {row["contig"]: row for row in copies_rows}
    result = {}
    for name in names:
        row = copies.get(name)
        if row is None:
            result[name] = (False, "linear: the contig is not in the copy check's table")
            continue
        # The flags cell is empty, or holds words joined by commas. The flags that say that more
        # than one copy is left in the contig are looked at first: whatever the circle column
        # says, the end of such a contig does not run on into its start.
        flags = [flag for flag in row["flags"].split(",") if flag]
        left_in = [flag for flag in flags if flag in NOT_ONE_COPY_FLAGS]
        # The circle column holds closed_by_assembler, shown_by_repeat or not_shown.
        circle = row["circle"]
        if left_in:
            result[name] = (False, "linear: the copy check left more than one copy of some of the "
                                   f"genome in it ({', '.join(left_in)})")
        elif circle == "closed_by_assembler":
            result[name] = (True, "circular: the assembler closed it into a circle")
        elif circle == "shown_by_repeat":
            result[name] = (True, "circular: its ends overlapped or repeated, and the copy check "
                                  "cut it to one copy")
        else:                                    # not_shown
            result[name] = (False, "linear: neither the assembler nor the sequence shows that it "
                                   "closes into a circle, so genes at its ends may be cut")
    return result


def read_depths(path):
    """Read the length and the mean read depth of every contig from samtools coverage's table
    (the columns rname, endpos and meandepth; the header line starts with "#").

    Takes in:  {sample}_depth.tsv of rule contig_depth: the reads aligned to the draft assembly,
               one line per contig, nuclear and mitochondrial. The columns are separated by tabs:
                 #rname startpos endpos numreads covbases coverage meandepth meanbaseq meanmapq
                 ctg1   1        20000  1250     20000    100      500.2     32.7      59.8
    Gives back, for this line, {"ctg1": (20000, 500.2)}: samtools reports on whole contigs here,
    so endpos, the last base, is the contig's length. A table without the three columns, or a
    line that cannot be read, stops the job with an InputError.
    Called by main(). copy_number() works with the result.
    """
    depths = {}
    columns = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            text = line.rstrip("\n")
            if not text.strip():
                continue
            # The header line: the column names, after the "#" that [1:] cuts off.
            if text.startswith("#"):
                columns = text[1:].split("\t")
                continue
            # A contig's line needs a header with the three columns above it.
            missing = [name for name in ("rname", "endpos", "meandepth") if name not in columns]
            if missing:
                raise InputError(f"{path}: expected samtools coverage's table, with the columns "
                                 "rname, endpos and meandepth")
            # zip() pairs each column name with its value, so that the values can be taken by name.
            fields = dict(zip(columns, text.split("\t")))
            try:
                depths[fields["rname"]] = (int(fields["endpos"]), float(fields["meandepth"]))
            except (KeyError, ValueError):
                # The line ends before one of the three columns, or holds something else where a
                # number belongs.
                raise InputError(f"{path}: a line that cannot be read: {text}")
    return depths


def copy_number(depths, mito_names, genome_length):
    """The read depth of the mitochondrial genome against that of the nuclear
    genome: (copies per nuclear genome, mitochondrial depth, nuclear depth), or
    None when it cannot be worked out.

    depths, from read_depths(), holds the draft's contigs (the reads were aligned to
    the draft), so mito_names are the names of the mitochondrial contigs of the draft: those of
    the copy check's table, which keep their draft names. The mitochondrial depth
    is the number of sequenced bases that fell on them (mean depth times length,
    added up) divided by genome_length, the length of one copy of the genome (the
    mitochondrial genome file). Dividing by one copy, not by the contigs' own
    length, matters: a draft contig that holds the genome twice gets each read on
    one of its two copies, so its own mean depth is half the depth of the genome.
    The nuclear depth is the median of the other contigs of the draft, weighted by
    length: the depth at which half of their bases lie in shallower contigs, so
    that a few short contigs of contaminants or repeats hardly move it.

    Example: a draft contig of 20,000 bases at 500x holds a genome of 10,000 bases twice. That is
    20,000 x 500 / 10,000 = 1,000x on the genome; against a nuclear depth of 20x, there are about
    50 copies. The number cannot be worked out when the depth table has no mitochondrial contig or
    no other contig, or when the nuclear depth is 0.
    Called by main(). The summary and the sample's row of the report give the result.
    """
    # The (length, mean depth) of the mitochondrial contigs, and of all the others.
    mito = [depths[name] for name in mito_names if name in depths]
    others = [value for name, value in depths.items() if name not in mito_names]
    if not mito or not others or genome_length <= 0:
        return None
    # The bases sequenced from the mitochondrial genome, spread over one copy of it.
    mito_depth = sum(length * depth for length, depth in mito) / genome_length
    # The weighted median of the others: go through them from the lowest depth to the highest and
    # add up their lengths. The contig at which the sum reaches half of the total gives the depth.
    # (The key tells sorted() what to go by: value is one (length, depth) pair, and value[1] its
    # depth.)
    total = sum(length for length, depth in others)
    running = 0
    nuclear_depth = 0.0
    for length, depth in sorted(others, key=lambda value: value[1]):
        running += length
        if running >= total / 2:
            nuclear_depth = depth
            break
    # Contigs without a single read hold at least half of these bases: nothing to divide by.
    if nuclear_depth <= 0:
        return None
    return mito_depth / nuclear_depth, mito_depth, nuclear_depth


# =============================================================================
# RUNNING THE TOOLS
# =============================================================================

def warn(sample, text, warnings):
    """Print a [FunFlux] WARNING line and keep the sentence for the summary.

    The printed line goes to the job's log, and the rule copies it to the console. warnings is
    the one list that main() makes and hands to every search, so each sentence added here reaches
    the summary (under "Warnings:"). When the list is not empty at the end, main() also has the
    GenBank and GFF3 files marked as INCOMPLETE.
    Called by run_tool() and find_orfs().
    """
    print(f"[FunFlux] WARNING annotate_mitochondrion {sample}: {text}")
    warnings.append(text)


def run_tool(label, command, tools_dir, sample, warnings, consequence, output_path=None, env=None):
    """Run one program; True when it ended without an error.

    Takes in:  label, the name of the run in the messages and of its log (miniprot_base,
               trnascan, rrna, ...); command, the program and its options as a list of words
               (they go to the program as they are, without a shell, so a path with a space in it
               does no harm); consequence, the sentence that says what is missing when this run
               fails; output_path, the file for the main output of a program that writes it to
               the screen (miniprot); env, the environment variables for the program (None: those
               of this script).
    Does:      runs the program and waits until it ends. Its messages go to tools/<label>.log.
               When it fails or cannot be started, a WARNING names it, its log and the
               consequence.
    Gives back True or False. After False, the caller goes on without the results of this run
    (WHEN SOMETHING FAILS, at the top of this file, says what is then missing).
    Called by find_protein_genes(), find_trnas(), run_cmsearch() and find_orfs().
    """
    log_path = os.path.join(tools_dir, label + ".log")
    status = None                                # stays None when the program cannot be started
    with open(log_path, "w", encoding="utf-8") as log:
        # What the program writes to the screen: its output (stdout) goes to output_path or, when
        # none is given, to the log; its messages (stderr) always go to the log.
        output = open(output_path, "w", encoding="utf-8") if output_path else log
        try:
            completed = subprocess.run(command, stdout=output, stderr=log, env=env)
            status = completed.returncode
        except OSError as problem:
            # The program is not there, or is not one that this computer can run.
            log.write(f"could not start {command[0]}: {problem}\n")
        finally:
            # This part runs in both cases. The log is closed by the "with" above.
            if output_path:
                output.close()
    # Exit status 0 is a program's way to say that it ended without an error.
    if status == 0:
        return True
    # Otherwise, the WARNING: what happened, where the messages are, and what will be missing.
    reason = "could not be started" if status is None else f"failed (exit status {status})"
    warn(sample, f"{label} {reason}; its messages are in {log_path}. {consequence}", warnings)
    return False


def write_search_fasta(contigs, path):
    """Write each contig's search sequence, 80 bases per line.

    The search sequence is the contig or, for a circle, the contig and the copy of its start (see
    CIRCULAR CONTIGS above). main() makes tools/search.fasta with this function: the file that
    miniprot, tRNAscan-SE, getorf and, for the rRNA genes, cmsearch read. (For the introns, it is
    the first part of introns.fasta.) In mito_opening.py, find_cox1() makes the file of each
    circle that it searches for cox1.
    Called by main() and find_cox1().
    """
    with open(path, "w", encoding="utf-8") as out:
        for contig in contigs:
            out.write(f">{contig.name}\n")
            # [i:i + 80] takes the 80 bases from i on, or what is left of them at the end.
            for i in range(0, len(contig.search), 80):
                out.write(contig.search[i:i + 80] + "\n")


def reference_lengths(path):
    """Count the amino acids of each reference protein: {protein name: length}. (miniprot's
    GFF3 gives the aligned stretch of a protein, not its length.)

    Takes in:  the FASTA file of rule mitochondrion_reference_data (--proteins): the proteins of
               the 15 genes from other fungi, each named gene|record|species, for example
               atp6|NC_037773:atp6-1-10784-11554|Russula_compacta.
    Gives back the number of amino acids of each. mito_gene_models.py needs them for two things:
    to leave out the reference proteins of an unusual length (LENGTH_FILTER there), and to work
    out which share of a reference protein aligned.
    Called by find_protein_genes().
    """
    lengths = {}
    name = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                # A new protein: its name is the first word, and its length starts at 0. Each
                # line of its sequence then adds the letters it holds.
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line)
    return lengths


# =============================================================================
# PROTEIN GENES
# =============================================================================

def find_protein_genes(contigs, args, code, tools_dir, warnings):
    """The protein gene models, {gene: GeneModel} (mito_gene_models.py), and
    whether the search ran.

    Takes in:  the Contig records; args, the command-line options (the reference proteins, the
               threads and the sample are used); code, the sample's GeneticCode; tools_dir, the
               tools/ folder; and warnings, the list to which warn() adds its sentences.
    Does:      writes the splice-site file (tools/sites.spsc), runs miniprot twice on
               tools/search.fasta with it, and turns the alignments of each run into gene
               models. The models of the base run then get the very short exons that only the
               sensitive run finds, and their final checks. The splice-site file is deleted after
               the runs: it has more lines than the search sequences have bases.
    Gives back ({"cox1": GeneModel, "cob": GeneModel, ...}, True). A failed base run gives no
    model and False (the protein genes were not searched); a failed sensitive run leaves the
    models without their mini-exons.
    Called by main().
    """
    search_fasta = os.path.join(tools_dir, "search.fasta")
    sites = os.path.join(tools_dir, "sites.spsc")
    # The splice-site file tells miniprot where an intron is likely to begin and end. Each line is
    # one place in a search sequence that fits the group I or the group II splice rule; a border
    # at any other place costs the alignment a penalty (--spsc0 in mito_gene_models.py). The
    # columns, separated by tabs: the contig, the number of bases to the left of the border (on
    # the + strand), the strand, D (donor: an intron begins there) or A (acceptor: an intron ends
    # there), and the score 0. For example:
    #   ctg1  1520  +  D  0
    with open(sites, "w", encoding="utf-8") as out:
        for contig in contigs:
            out.writelines(models_module.splice_sites(contig.name, contig.search))
    # What the functions of mito_gene_models.py look up by name: the length of each reference
    # protein; and each contig's own length, its search sequence and whether it is a circle.
    lengths = reference_lengths(args.proteins)
    contig_lengths = {contig.name: contig.length for contig in contigs}
    searches = {contig.name: contig.search for contig in contigs}
    circular = {contig.name: contig.circular for contig in contigs}
    # The longest intron that miniprot looks for depends on the length of the whole genome (see
    # LONGEST_INTRON in mito_gene_models.py).
    longest_intron = models_module.longest_intron_option(sum(contig_lengths.values()))

    # The two runs. {run: its gene models, or None when the run failed}
    built = {}
    for label, options in (("miniprot_base", models_module.BASE_RUN_OPTIONS),
                           ("miniprot_sensitive", models_module.SENSITIVE_RUN_OPTIONS)):
        gff = os.path.join(tools_dir, label + ".gff")
        # -t: threads; -T: the genetic code; the options of this run and the longest intron (-G),
        # both explained in mito_gene_models.py; --spsc: the splice sites; --gff: write GFF3.
        # The * in front of a list puts its items into this one.
        command = ["miniprot", "-t", str(args.threads), "-T", str(code.number),
                   *options, *longest_intron,
                   f"--spsc={sites}", "--gff", search_fasta, args.proteins]
        # What is missing when this run fails, for the WARNING.
        if label == "miniprot_base":
            consequence = ("The genes and codon usage tables keep their header line only, and the "
                           "introns table lacks the introns of the protein genes.")
        else:
            consequence = "The protein genes lack the very short exons that only this run finds."
        if not run_tool(label, command, tools_dir, args.sample, warnings, consequence, output_path=gff):
            built[label] = None
            continue
        # Read miniprot's alignments (of many reference proteins per gene), keep the best one of
        # each gene over all contigs, and turn it into a gene model: its exons, with the intron
        # borders moved to the splice sites, then cleaned up (clean_up() there says how).
        alignments = models_module.read_miniprot_gff(gff, lengths)
        chosen = models_module.choose_alignments(alignments, contig_lengths, lengths)
        built[label] = models_module.build_models(chosen, searches, code, contig_lengths)
    os.remove(sites)

    # The base run gives the genes. The sensitive run only lends them its very short exons.
    gene_models = built["miniprot_base"]
    if gene_models is None:
        return {}, False
    if built["miniprot_sensitive"] is not None:
        models_module.borrow_mini_exons(gene_models, built["miniprot_sensitive"], searches, code)
    # The final checks: start and stop codons, genes that a contig end may have cut, weak matches.
    models_module.finish_models(gene_models, searches, contig_lengths, circular, code)
    return gene_models, True


# =============================================================================
# tRNA GENES
# =============================================================================

@dataclass
class TRNA:
    """One tRNA gene as tRNAscan-SE reports it, in search-sequence positions.

    read_trnascan() makes one for each line of the tool's table. The tRNA table, the composition
    table, the gene order, the GenBank and GFF3 files, the summary and the row of the report are
    made from these records.
    """
    contig: str
    strand: str
    start: int                # the lower position, also for a tRNA gene on the - strand
    end: int
    amino_acid: str           # tRNAscan-SE's type: Trp, Leu, ... or Undet, Sup
    anticodon: str            # in DNA letters: TCA
    intron: tuple             # (start, end) of an intron inside the tRNA, or ()
    score: float              # how well it fits tRNAscan-SE's model of a tRNA; higher is better
    note: str                 # tRNAscan-SE's own remark, such as pseudo; empty when it has none


def trnascan_code_lines(number):
    """The lines of tRNAscan-SE's genetic-code file for an NCBI code: one line per
    codon that the code reads differently from the standard code (codon, the
    amino acid in three letters and in one letter, or Stp and * for a stop).
    tRNAscan-SE uses them to name a tRNA after the amino acid its anticodon stands
    for. The standard code itself gives no line.

    number is the sample's code, from mitochondrial_genetic_code.tsv. Code 4 gives the single line
    "TGA Trp W", with tabs between the words: TGA is a stop codon in the standard code and
    tryptophan here.
    Called by find_trnas().
    """
    standard = CodonTable.unambiguous_dna_by_id[1]
    table = CodonTable.unambiguous_dna_by_id[number]
    lines = []
    # All 64 codons (each of the four bases at each of the three places), read with both codes.
    # Biopython's forward_table holds the amino acid of every codon but the stop codons; for
    # these, get() gives the "*" named after the comma.
    for first in "TCAG":
        for second in "TCAG":
            for third in "TCAG":
                codon = first + second + third
                usual = standard.forward_table.get(codon, "*")
                here = table.forward_table.get(codon, "*")
                # Only a codon that means something else here gets a line.
                if here == usual:
                    continue
                if here == "*":
                    lines.append(f"{codon}\tStp\t*")
                else:
                    lines.append(f"{codon}\t{protein_letters_1to3[here]}\t{here}")
    return lines


def find_trnas(contigs, args, code, tools_dir, warnings):
    """The tRNA genes, from tRNAscan-SE -O (organelle mode) on the search
    sequences, and whether the search ran (an empty list and False when
    tRNAscan-SE failed).

    Takes in:  the same as find_protein_genes(). tRNAscan-SE reads tools/search.fasta.
    Does:      writes the genetic-code file (tools/trnascan_code.txt), unless the sample uses the
               standard code; runs tRNAscan-SE; reads its table; and leaves out the tRNA genes
               that the copy of a circle's start adds twice (drop_copies()).
    Gives back a list of TRNA records and True. The list is empty when no tRNA gene was found.
    Called by main().
    """
    output = os.path.join(tools_dir, "trnascan.txt")
    structures = os.path.join(tools_dir, "trnascan.ss")
    # -Q: write over the files of an earlier run without asking; -q: no opening message;
    # -o: the table; -f: each tRNA's sequence and how it folds, for a check by eye.
    command = ["tRNAscan-SE", "-O", "-Q", "-q", "--thread", str(args.threads),
               "-o", output, "-f", structures]
    # Without a genetic-code file (-g), tRNAscan-SE reads the anticodons with the standard code.
    # In a genome with code 4, it would then give the tRNA for tryptophan, whose anticodon TCA
    # reads TGA, the type Sup: a tRNA that reads a stop codon.
    code_lines = trnascan_code_lines(code.number)
    if code_lines:
        code_file = os.path.join(tools_dir, "trnascan_code.txt")
        with open(code_file, "w", encoding="utf-8") as out:
            out.write(f"# NCBI genetic code {code.number}: the codons it reads differently from "
                      "the standard code\n")
            out.write("# Format:  <Codon> <3-letter AA abbreviation> <One letter AA abbreviation>\n\n")
            out.write("\n".join(code_lines) + "\n")
        command += ["-g", code_file]
    command.append(os.path.join(tools_dir, "search.fasta"))
    # tRNAscan-SE writes its temporary files into the folder that TMPDIR names;
    # a folder of its own inside tools/ keeps them out of the computer's /tmp. It is
    # deleted after the run. (TMPDIR is an environment variable, a setting that a
    # program takes over from the one that starts it. env holds the variables of this
    # script, with TMPDIR changed.)
    temporary = os.path.join(tools_dir, "trnascan_tmp")
    os.makedirs(temporary, exist_ok=True)
    env = dict(os.environ, TMPDIR=temporary)
    done = run_tool("trnascan", command, tools_dir, args.sample, warnings,
                    "The tRNA table keeps its header line only.", env=env)
    shutil.rmtree(temporary, ignore_errors=True)
    if not done:
        return [], False
    # Read the table, and leave out what the copy of a circle's start adds twice.
    return drop_copies(read_trnascan(output), contigs), True


def read_trnascan(path):
    """Read the tRNA genes from tRNAscan-SE's table: three header lines, then one line per tRNA
    with the columns name, number, begin, end, type, anticodon, intron begin, intron end,
    score and note (begin > end for a tRNA on the - strand).

    Takes in:  tools/trnascan.txt. The columns are separated by tabs, with spaces before some of
               them. Two example lines: a tRNA with an intron, then one on the - strand without:
                 ctg1  1  300  372  Tyr  GTA  330  340  52.2
                 ctg1  2  600  529  Trp  TCA  0    0    58.0
    Gives back a list of TRNA records, in the order of the table. When tRNAscan-SE finds no tRNA
    it writes an empty file, and the list is empty.
    Called by find_trnas().
    """
    trnas = []
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    # [3:] leaves out the three header lines. (Python counts from 0, so column 3, begin, is
    # fields[2].)
    for line in lines[3:]:
        fields = [field.strip() for field in line.split("\t")]
        if len(fields) < 9 or not fields[2].isdigit():
            continue                             # not the line of a tRNA
        begin, end = int(fields[2]), int(fields[3])
        # The bounds of the intron are 0 and 0 when there is none. On the - strand they come with
        # the higher one first, as begin and end do, so they are sorted.
        intron = ()
        if fields[6] != "0":
            intron = tuple(sorted((int(fields[6]), int(fields[7]))))
        # A tRNA that begins at the higher position lies on the - strand.
        trnas.append(TRNA(
            contig=fields[0],
            strand="+" if begin <= end else "-",
            start=min(begin, end),
            end=max(begin, end),
            amino_acid=fields[4],
            anticodon=fields[5],
            intron=intron,
            score=float(fields[8]),
            note=fields[9] if len(fields) > 9 else "",
        ))
    return trnas


def trna_amino_acid(trna):
    """The amino acid a tRNA carries, in three letters (Trp, Leu, ...), or "" when
    tRNAscan-SE could not tell it (Undet), when the anticodon reads a stop codon
    (Sup) or for any other type. The type tRNAscan-SE gives is an amino acid in
    three letters, sometimes with a mark: Ile2 (an isoleucine tRNA with the anticodon
    CAT, which otherwise belongs to methionine), iMet or fMet (the initiator tRNA);
    the mark is dropped.
    Called by trna_name(), trna_feature() and summary_text()."""
    amino_acid = trna.amino_acid
    if amino_acid in ("iMet", "fMet"):
        amino_acid = "Met"
    # [:3] takes the first three letters: Ile2 becomes Ile. Undet becomes Und and Sup stays Sup;
    # neither is one of the 20 amino acids, so both give "" below.
    amino_acid = amino_acid[:3]
    if amino_acid in protein_letters_1to3.values():
        return amino_acid
    return ""


def trna_name(trna):
    """Make the usual name of a tRNA gene: trn, the amino acid's one-letter code and the
    anticodon in RNA letters, as in trnW(uca). A tRNA without a known amino acid (see
    trna_amino_acid) gets X.
    Called by trna_rows(), gene_order_text() and trna_feature()."""
    # Biopython's table the other way round: {"Trp": "W", ...}.
    three_to_one = {three: one for one, three in protein_letters_1to3.items()}
    letter = three_to_one.get(trna_amino_acid(trna), "X")
    anticodon = trna.anticodon.lower().replace("t", "u")
    return f"trn{letter}({anticodon})"


# =============================================================================
# cmsearch: rRNA GENES AND INTRON GROUPS
# =============================================================================

@dataclass
class Match:
    """One significant cmsearch match, in search-sequence positions.

    read_cmsearch_table() makes them. In the search for the intron groups, a match can also lie
    in the record of a single intron (intron1, intron2, ...): contig is then the name of that
    record, and the positions are counted in the intron. join_rrna_matches() joins the matches to
    the rRNA models into genes; assign_intron_groups() reads the group of each intron from the
    matches to the intron models.
    """
    contig: str
    model: str                # rrnS-bact, rrnL-bact, Intron_gpI or Intron_gpII
    model_from: int           # the stretch of the model that matched
    model_to: int
    start: int                # the lower position, also for a match on the - strand
    end: int
    strand: str
    score: float              # how well it fits the model; higher is better
    evalue: float             # how many matches this good chance alone would give in such a search


def run_cmsearch(label, models_path, fasta_path, contigs, args, tools_dir, warnings, consequence,
                 options=()):
    """Run cmsearch with one model file on one FASTA file; give back the
    significant matches and whether cmsearch ran (an empty list and False when
    it failed). options: more options of cmsearch (RRNA_SEARCH for the rRNA genes).

    label names the run and its files, tools/<label>.tbl and tools/<label>.log: rrna (the two
    rRNA models on tools/search.fasta) or introns (Rfam's two intron models on
    tools/introns.fasta). consequence is the sentence for the WARNING when the run fails. The
    matches come back as a list of Match records.

    -Z tells cmsearch how much it searches, in millions of bases on both strands: twice the
    length of the contigs, without the copies and the introns that the file holds as well, so
    that these do not change the E-values (CIRCULAR CONTIGS, at the top of this file, says more).
    Called by main() for the rRNA genes and find_intron_groups() for the introns.
    """
    table = os.path.join(tools_dir, label + ".tbl")
    # Contigs of 80,000 bases in total, on both strands, give 0.16 million bases.
    search_size = 2 * sum(contig.length for contig in contigs) / 1e6
    # --cpu: threads; --tblout: the table, one line per match; -o: the long report with every
    # alignment, which is not kept (os.devnull is a place that throws away what is written to it).
    command = ["cmsearch", *options, "--cpu", str(args.threads), "-Z", f"{search_size:.6f}",
               "--tblout", table, "-o", os.devnull, models_path, fasta_path]
    if not run_tool(label, command, tools_dir, args.sample, warnings, consequence):
        return [], False
    return read_cmsearch_table(table), True


def read_cmsearch_table(path):
    """Read the significant matches from cmsearch's --tblout table: one line per match, columns
    separated by spaces
    (target, its accession, the model, its accession, the model type, model from,
    model to, sequence from, sequence to, strand, truncation, pass, GC, bias,
    score, E-value, ...). Only matches with E-value <= SIGNIFICANT_EVALUE.

    Example of a line, a match of model positions 28-2389 to the bases 5000-2511 of the - strand:
      ctg1 - rrnL-bact - hmm 28 2389 5000 2511 - - 6 0.34 132.8 885.8 4.7e-268 ! -
    Gives back a list of Match records, in the order of the table.
    Called by run_cmsearch().
    """
    matches = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            # Lines that start with # are the header and the remarks at the end of the table.
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            # Column 16 (fields[15], as Python counts from 0) is the E-value. cmsearch also lists
            # weak matches that it does not count as significant; they are passed over here.
            evalue = float(fields[15])
            if evalue > SIGNIFICANT_EVALUE:
                continue
            # Columns 8 and 9, the place on the sequence: on the - strand, the first is the
            # higher one. The others used are 1 (the contig), 3 (the model), 6 and 7 (the stretch
            # of the model), 10 (the strand) and 15 (the score).
            seq_from, seq_to = int(fields[7]), int(fields[8])
            matches.append(Match(
                contig=fields[0],
                model=fields[2],
                model_from=int(fields[5]),
                model_to=int(fields[6]),
                start=min(seq_from, seq_to),
                end=max(seq_from, seq_to),
                strand=fields[9],
                score=float(fields[14]),
                evalue=evalue,
            ))
    return matches


@dataclass
class RRNAGene:
    """One rRNA gene: the matches of one model joined, in search-sequence positions.

    join_rrna_matches() makes them: the gene itself and, with the status extra_match, any other
    set of matches of the same model. rrna_introns() reads the introns from the gaps between the
    pieces of the gene.
    """
    gene: str                 # rns or rnl
    contig: str
    strand: str
    pieces: list              # [(start, end)] along the + strand
    score: float              # the matches' scores added up
    evalue: float             # the best match's E-value
    model_from: int           # the first and the last position of the model that the matches reach
    model_to: int
    status: str = "gene"      # gene, or extra_match for a second set of matches

    @property
    def start(self):
        """The first base of the first piece: the lower end of the gene, on either strand."""
        return self.pieces[0][0]

    @property
    def end(self):
        """The last base of the last piece: the higher end of the gene, on either strand."""
        return self.pieces[-1][1]


def split_at_long_gaps(matches):
    """Split the matches of one rRNA model on one strand of one contig into sets, one for each
    place that the model matches: a new set begins after every gap longer than RRNA_MAX_GAP.

    A gene with introns comes as several matches with gaps between them. A gap longer than
    RRNA_MAX_GAP counts as too long for an intron, so the match behind it is taken for another
    place: a second copy, a piece, or a false match.

    matches are sorted by their start. A gap is counted from the highest end in the set so far, in
    case a match ends before an earlier one does. Matches at 1000-2000, 4000-4500 and 12000-12500
    give two sets, as the last gap (7,499 bases) is longer than RRNA_MAX_GAP. Gives back a list of
    lists of Match records. Called by join_rrna_matches().
    """
    sets = []
    current = []                         # the set that is being filled
    for match in matches:
        if current:
            set_end = max(member.end for member in current)
            gap = match.start - set_end - 1
            if gap > RRNA_MAX_GAP:
                sets.append(current)
                current = []
        current.append(match)
    # No match follows the last set, so it is stored here.
    if current:
        sets.append(current)
    return sets


def join_rrna_matches(matches, contigs):
    """Join the matches of each rRNA model into genes: a list of RRNAGene.

    matches are the Match records that run_cmsearch() found with the two rRNA models; contigs
    are the Contig records. An intron in an rRNA gene interrupts the match to the model, so a
    gene with introns comes as several matches. For each model, three steps put them together:
      1. split_at_long_gaps() sorts the matches into sets: a set holds matches on one strand of
         one contig, without a gap longer than RRNA_MAX_GAP between them;
      2. join the matches of a set that lie less than RRNA_MIN_INTRON apart into one piece. The
         gaps left between the pieces are the introns;
      3. leave out the sets that only repeat another one in the copy of a circle's start. The set
         with the highest total score is the gene, any other set is listed as extra_match.
    (The order of the matches along the model is not used: in about 3 of 10 rnl genes, a match
    begins before the one in front of it on the model.)

    Example, four matches of rrnL-bact on one strand: 1000-2000, 4000-4500, 4600-4700 and
    12000-12500. The first three are one set, as no gap between them is longer than RRNA_MAX_GAP.
    The gap of 1,999 bases is an intron, the one of 99 bases is not, so the pieces of rnl are
    1000-2000 and 4000-4700. The last match comes after a gap of 7,299 bases, so it is a set of
    its own: an extra_match, if its score is the lower one.
    Called by main().
    """
    genes = []
    # One model after the other. (A name that begins with _, such as _product, stands for a value
    # that comes along and is not used, here and further on.)
    for model, (gene_name, _product) in RRNA_MODELS.items():
        # Step 1: the sets. The matches of this model on one strand of one contig, sorted by their
        # start, are split at every gap longer than RRNA_MAX_GAP.
        sets = []
        for contig in contigs:
            for strand in ("+", "-"):
                on_strand = []
                for match in matches:
                    if (match.model == model and match.contig == contig.name
                            and match.strand == strand):
                        on_strand.append(match)
                on_strand.sort(key=lambda match: match.start)
                sets.extend(split_at_long_gaps(on_strand))
        # Step 2: the pieces of each set. The first match begins the first piece. pieces[-1] is the
        # last piece so far, as (start, end). A match less than RRNA_MIN_INTRON after it (or
        # overlapping it) belongs to it: the piece keeps its start and takes the higher of the two
        # ends. Any other match begins a new piece.
        candidates = []
        for members in sets:
            pieces = [(members[0].start, members[0].end)]
            for match in members[1:]:
                piece_start, piece_end = pieces[-1]
                gap = match.start - piece_end - 1            # below 0 when the two overlap
                if gap < RRNA_MIN_INTRON:
                    pieces[-1] = (piece_start, max(piece_end, match.end))
                else:
                    pieces.append((match.start, match.end))
            # One record per set: the scores added up, the lowest (best) E-value, and the lowest
            # and the highest position of the model that the matches reach.
            candidates.append(RRNAGene(
                gene=gene_name,
                contig=members[0].contig,
                strand=members[0].strand,
                pieces=pieces,
                score=sum(match.score for match in members),
                evalue=min(match.evalue for match in members),
                model_from=min(match.model_from for match in members),
                model_to=max(match.model_to for match in members),
            ))
        # Step 3: leave out the repeats from the copy of a circle's start, then put the highest
        # score first. That set is the gene. A mitochondrial genome normally has one of each, so
        # the choice is made over all contigs together.
        candidates = drop_copies(candidates, contigs)
        candidates.sort(key=lambda item: -item.score)
        for number, candidate in enumerate(candidates):
            if number > 0:
                candidate.status = "extra_match"
            genes.append(candidate)
    return genes


# =============================================================================
# ORFs AND THEIR DOMAINS
# =============================================================================

@dataclass
class ORF:
    """One ORF, in search-sequence positions: as getorf gives it, the stretch between
    two stop codons; place_orfs() then sets its final start and end.

    The fields are filled in three steps: read_getorf() sets the first six, find_orfs() adds the
    protein domains, and place_orfs() the rest. (default_factory gives each ORF an empty
    dictionary or list of its own. A plain {} or [] would be shared by all ORFs, so Python does
    not accept it there.)
    """
    orf_id: str               # getorf's name: <contig>_<number>
    contig: str
    strand: str
    start: int                # the lower position, also for an ORF on the - strand
    end: int
    length_aa: int            # amino acids, without the stop
    domains: dict = field(default_factory=dict)   # {Pfam family: best domain E-value}
    domain_place: tuple = (0, 0)    # first and last base of its best domain (lowest E-value)
    name: str = ""            # ORF1, ORF2, ... in the table
    location: str = ""        # the intron that holds it ("cob intron 3"), or empty
    has_stop: bool = True     # False when it runs off the end of a linear contig
    notes: list = field(default_factory=list)     # for the note column of the ORF table


def find_orfs(contigs, args, code, tools_dir, warnings):
    """The ORFs with a domain of the 15 Pfam families (getorf, then hmmsearch),
    and whether the search ran (an empty list and False when a tool failed).

    Takes in:  the same as find_protein_genes(). getorf reads tools/search.fasta; hmmsearch reads
               the ORFs and the Pfam families (--orf-families, from rule
               mitochondrion_reference_data).
    Does:      1. getorf lists every stretch of at least MIN_ORF_BP bases between two stop
                  codons, in all six reading frames, as proteins (tools/orfs.faa). An end of the
                  search sequence counts as a stop codon here;
               2. hmmsearch looks for the protein domains in them (tools/orfs.domtbl);
               3. the ORFs with a domain are kept, each with its domains and with the bases that
                  its best domain covers;
               4. what the copy of a circle's start adds twice is left out (drop_copies()).
    Gives back a list of ORF records and True. Their start and end are still those of getorf;
    place_orfs() sets the final ones, once the introns are known.
    Called by main().
    """
    # A genetic code that getorf does not have: no search, and a WARNING.
    if code.number not in GETORF_CODES:
        warn(args.sample, f"getorf does not know genetic code {code.number}, so no ORF was "
                          "searched for; the ORF table keeps its header line only.", warnings)
        return [], False
    orfs_fasta = os.path.join(tools_dir, "orfs.faa")
    # Step 1: the ORFs.
    # -find 0: the translation of every stretch between two stop codons;
    # -circular N: the copy added to a circular contig already joins its ends;
    # -sformat1 pearson: read each header as a plain name. Without it, getorf reads
    # a name with | or : in it as a database reference and shortens it (contig|1
    # becomes EMBOSS_001, contig_1:1-500 becomes 1-500), and its ORFs could not be
    # placed on their contig;
    # -table: the genetic code; -minsize: the shortest stretch to list, in bases; -auto: ask
    # nothing on the screen.
    command = ["getorf", "-sequence", os.path.join(tools_dir, "search.fasta"), "-sformat1", "pearson",
               "-outseq", orfs_fasta, "-table", str(code.number), "-find", "0",
               "-minsize", str(MIN_ORF_BP), "-circular", "N", "-auto"]
    if not run_tool("getorf", command, tools_dir, args.sample, warnings,
                    "The ORF table keeps its header line only."):
        return [], False
    # Read getorf's file. An ORF that cannot be placed on a contig cannot go into the tables: a
    # WARNING says how many there are, and names the first.
    contig_lengths = {contig.name: contig.length for contig in contigs}
    orfs, unplaced = read_getorf(orfs_fasta, contig_lengths)
    if unplaced:
        warn(args.sample, f"{len(unplaced)} ORF(s) in {orfs_fasta} name no known contig (the first: "
                          f"{unplaced[0]}), so they were left out.", warnings)
    # No ORF of that length: there is nothing for hmmsearch to read, but the search did run.
    if not orfs:
        return [], True
    # Step 2: the protein domains.
    # hmmsearch's E-values grow with the number of sequences searched; -Z gives
    # the number of ORFs that start within their contig, so that the ORFs of the
    # copy added to a circular contig do not change them (see CIRCULAR CONTIGS at the
    # top of this file).
    # hmmsearch wants a number above 0 there, hence the max(). --cut_ga: only the matches above
    # the threshold that Pfam sets for each family; --domtblout: the table with one line per
    # domain; -o: the long report, which is not kept.
    in_contigs = sum(1 for orf in orfs if orf.start <= contig_lengths[orf.contig])
    domains_table = os.path.join(tools_dir, "orfs.domtbl")
    command = ["hmmsearch", "--cpu", str(args.threads), "--cut_ga", "-Z", str(max(1, in_contigs)),
               "--domtblout", domains_table, "-o", os.devnull, args.orf_families, orfs_fasta]
    if not run_tool("hmmsearch", command, tools_dir, args.sample, warnings,
                    "The ORF table keeps its header line only."):
        return [], False
    # Step 3: keep the ORFs with a domain. hmmsearch gives the place of a domain in amino acids
    # of the ORF; domain_bases() turns it into bases of the search sequence, which place_orfs()
    # compares with the introns.
    domains, best_places = read_domains(domains_table)
    with_domains = []
    for orf in orfs:
        if orf.orf_id in domains:
            orf.domains = domains[orf.orf_id]
            first, last = best_places[orf.orf_id]
            orf.domain_place = domain_bases(orf, first, last)
            with_domains.append(orf)
    # Step 4: leave out what the copy of a circle's start adds twice.
    return drop_copies(with_domains, contigs), True


# The place of an ORF in getorf's header line, right after its name: [from - to].
# In the pattern, \d+ stands for a number and \[ and \] for the two brackets; the round brackets
# mark what is read out. "[678 - 1163]" gives the two numbers 678 and 1163.
GETORF_PLACE = re.compile(r"\[(\d+) - (\d+)\]")


def read_getorf(path, contig_names):
    """Read the ORFs from getorf's protein FASTA, and the names of those that cannot be
    placed. Each header line reads
       ><contig>_<number> [<from> - <to>]
    with " (REVERSE SENSE)" added for an ORF on the - strand (then from > to).
    An ORF whose contig is not among contig_names, or whose header has no place,
    is not read; its name is listed instead.

    path is tools/orfs.faa. Two example headers, the second of an ORF on the - strand:
       >ctg1_1 [678 - 1163]
       >ctg1_2 [8187 - 7483] (REVERSE SENSE)
    Gives back (orfs, unplaced): a list of ORF records with the name, the contig, the strand, the
    place and the length in amino acids, and a list of names.
    Called by find_orfs().
    """
    orfs = []
    unplaced = []
    current = None            # the ORF whose sequence is being read; None for one left out
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                # The header in two parts: the ORF's name, and the rest, "[678 - 1163]".
                words = line[1:].split(None, 1)
                orf_id = words[0]
                rest = words[1] if len(words) > 1 else ""
                # The contig is the name up to its last "_", as a contig's name can hold a "_"
                # too: contig_12_3 is ORF 3 of contig_12.
                contig = orf_id.rsplit("_", 1)[0]
                place = GETORF_PLACE.match(rest)
                if place is None or contig not in contig_names:
                    unplaced.append(orf_id)
                    current = None
                    continue
                # On the - strand the first number is the higher one; start takes the lower.
                first, second = int(place.group(1)), int(place.group(2))
                current = ORF(orf_id=orf_id, contig=contig,
                              strand="-" if "(REVERSE SENSE)" in rest else "+",
                              start=min(first, second), end=max(first, second), length_aa=0)
                orfs.append(current)
            elif current is not None:
                # A line of the protein: add its amino acids. A * at its end would be a stop.
                current.length_aa += len(line.rstrip("*"))
    return orfs, unplaced


def domain_bases(orf, first, last):
    """The first and last base of a protein domain that covers the amino acids first to
    last of an ORF as getorf gives it. An ORF on the - strand is read from its end.

    Example, amino acids 1 to 10 of an ORF at 101-400: the bases 101-130 on the + strand, and
    371-400 on the - strand. The result is in search-sequence positions, the lower one first.
    Called by find_orfs().
    """
    # Amino acid n is made from the bases 3 x (n - 1) + 1 to 3 x n of the ORF.
    if orf.strand == "+":
        return orf.start + 3 * (first - 1), orf.start + 3 * last - 1
    return orf.end - 3 * last + 1, orf.end - 3 * (first - 1)


def read_domains(path):
    """Read hmmsearch's --domtblout table into two dictionaries: the families of each ORF,
    {ORF: {family: best domain E-value}}, and the place of its best domain of all,
    {ORF: (first amino acid, last amino acid)}. The columns used are the ORF (1), the
    family (4), the domain's independent E-value (13) and its place on the ORF (18 and
    19); with --cut_ga only domains above Pfam's own threshold are in the table.

    path is tools/orfs.domtbl. Example of a line, the first of two LAGLIDADG_1 domains of an ORF:
      ctg1_1 - 371 LAGLIDADG_1 PF00961.25 102 1.2e-59 192.4 1.1 1 2 4.1e-34 1.8e-33 108.3 0.1
      2 102 67 167 66 167 0.98 [65925 - 67037]
    (here on two lines). This line alone gives {"ctg1_1": {"LAGLIDADG_1": 1.8e-33}} and
    {"ctg1_1": (67, 167)}.
    Called by find_orfs().
    """
    domains = {}
    best_places = {}
    lowest_evalues = {}       # {ORF: the E-value of its best domain so far}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            # Python counts from 0, so column 1 is fields[0], and column 13 fields[12].
            fields = line.split()
            orf_id, family, evalue = fields[0], fields[3], float(fields[12])
            # The families of this ORF; setdefault() starts an empty dictionary at its first line.
            families = domains.setdefault(orf_id, {})
            # A family can match an ORF more than once: its lowest E-value is kept.
            if family not in families or evalue < families[family]:
                families[family] = evalue
            # The best domain of the ORF, whatever its family: its place is kept.
            if orf_id not in lowest_evalues or evalue < lowest_evalues[orf_id]:
                lowest_evalues[orf_id] = evalue
                best_places[orf_id] = (int(fields[17]), int(fields[18]))
    return domains, best_places


def family_label(families):
    """One readable name for an ORF from the Pfam families of its domains (the
    first rule that applies; workflow/data/mitochondrion/README.md lists the
    families).

    families is a set of names, such as {"GIY-YIG", "NUMOD1"}, which gives "GIY-YIG endonuclease".
    (The callers make it from the domains of an ORF, {family: E-value}: set() takes the names.)
    An ORF can have domains of several families. The enzyme then gives the name: the NUMOD
    domains, which bind DNA and come with homing endonucleases, name an ORF only when it has no
    endonuclease or maturase domain. All 15 families have a rule; one added to the list later
    would be named as Pfam names it.
    Called by describe_introns(), orf_rows(), orf_feature() and summary_text().
    """
    if any(family.startswith("LAGLIDADG") for family in families):
        return "LAGLIDADG endonuclease"
    if "GIY-YIG" in families:
        return "GIY-YIG endonuclease"
    # The enzymes of group II introns. & keeps the names that are in both sets; when there are
    # none, the set is empty, and "if" takes an empty set as no.
    if families & {"RVT_1", "RVT_N", "Intron_maturas2", "GIIM"}:
        return "reverse transcriptase or maturase"
    if families & {"HNH", "HNH_3"}:
        return "HNH endonuclease"
    if "Hom_end" in families:
        return "homing endonuclease"
    if families & {"NUMOD1", "NUMOD3"}:
        return "endonuclease DNA-binding domain (NUMOD)"
    # The polymerases of mitochondrial plasmids that have joined the genome.
    if "DNA_pol_B_2" in families:
        return "DNA polymerase (plasmid type)"
    if "RNA_pol" in families:
        return "RNA polymerase (plasmid type)"
    return ", ".join(sorted(families))


def place_orfs(orfs, introns, contigs_by_name):
    """Give each ORF its intron and its final start and end, then number the ORFs.

    orfs is the list of find_orfs(). introns are the Intron records of the protein genes (those
    of weak matches left out) and of the rRNA genes; contigs_by_name gives the Contig record of
    each name. Nothing comes back: the function changes the ORF records in the list, and sorts it.

    getorf gives the whole stretch between two stop codons. For an ORF in an intron,
    that stretch often begins in the exon before the intron, or even before the gene,
    when none of the codons there is a stop in this reading frame. The endonuclease or
    maturase itself is the part inside the intron, so the ORF is reported from there on.
    (In the records of 11 public genomes, 149 of the 167 genes in introns of
    protein genes begin inside the intron too.) Every ORF then gets the stop codon that
    ends it, so that its end is given in the same way as the end of a protein gene.
    Called by main(), once the introns are known.
    """
    for orf in orfs:
        contig = contigs_by_name[orf.contig]
        # The intron that holds the best protein domain of the ORF. When there is one, its name
        # becomes the ORF's location, and an ORF that begins before the intron is cut back to its
        # first whole codon inside it.
        intron = intron_of_orf(orf, introns, contig.length)
        if intron is not None:
            orf.location = intron.name
            start_inside_intron(orf, intron, contig.length)
        # Fewer than 3 bases of a linear contig lie before the first codon of the ORF: no stop
        # codon fits there, so the end of the contig may have cut off the first part of the ORF.
        # (On the - strand, what comes before an ORF lies to its right.)
        bases_left = orf.start - 1 if orf.strand == "+" else contig.length - orf.end
        if not contig.circular and bases_left < 3:
            orf.notes.append("may be cut by the contig end: no stop codon before it")
        add_stop_codon(orf, contig)
        if orf.end > contig.length:
            orf.notes.append("crosses position 1 of the circular contig")
    # The numbers follow the contigs, by name, and on each contig the positions of the ORFs.
    orfs.sort(key=lambda orf: (orf.contig, orf.start))
    for number, orf in enumerate(orfs, start=1):
        orf.name = f"ORF{number}"


def intron_of_orf(orf, introns, contig_length):
    """The intron that holds the best protein domain of an ORF, or None.

    It lies on the strand of the ORF and holds at least INSIDE_SHARE of the domain. The
    whole stretch of the ORF would be a poor guide: after a long exon, most of it can lie
    outside the intron. Two introns can hold the domain. When a wrong gene model stretches
    over a neighbouring gene, the intron that holds more of the domain is taken. When one
    intron lies inside another (a gene with an intron inside another gene's intron), both
    hold it whole, and the shorter is taken.

    find_orfs() put the bases that the domain covers into orf.domain_place; contig_length is the
    length of the ORF's contig. The Intron record itself comes back.
    Called by place_orfs().
    """
    best = None
    best_shared = 0
    for intron in introns:
        if (intron.contig, intron.strand) != (orf.contig, orf.strand):
            continue
        place = (intron.start, intron.end)
        if not is_inside(orf.domain_place, place, contig_length):
            continue
        # This intron holds the domain. It is better than the best one so far when it holds more
        # bases of the domain, or as many and is shorter.
        shared = bases_shared(orf.domain_place, place, contig_length)
        shorter = best is not None and intron.end - intron.start < best.end - best.start
        if shared > best_shared or (shared == best_shared and shorter):
            best = intron
            best_shared = shared
    return best


def start_inside_intron(orf, intron, contig_length):
    """Move the beginning of an ORF that begins before its intron to its first whole
    codon inside the intron, and note whether it can be read on from the exon before.

    The first ATG inside the intron would be the obvious start. But in about 4 of 10
    intron ORFs of 11 public genomes (those of place_orfs()), there was no ATG, or it lay
    inside or after the protein domain, so that starting there would cut the domain. The
    start codon therefore counts as not known, and the whole part inside the intron is kept.

    The note is for an ORF in the reading frame of the exon before the intron, with no
    stop codon between them. Its protein can be made in one piece with the exon, without
    a start codon of its own, as found for a maturase of Saccharomyces cerevisiae
    (Lazowska et al. 1980, Cell 22: 333).

    Example, on the + strand: the ORF starts at 1499 and its intron at 2001. Of the ORF, 502 bases
    lie before the intron: 167 codons and 1 base of the next one, which is not whole inside the
    intron. So 168 codons are left out, and the ORF starts at 1499 + 504 = 2003. The record is
    changed directly; an ORF that begins inside its intron stays as it is.
    Called by place_orfs().
    """
    # How many bases of the ORF lie before the intron. On a circular contig, the ORF and
    # the intron can be written one turn of the circle apart; the remainder of the division
    # by the contig's length (%) takes whole turns out. When the ORF begins inside the
    # intron, the difference is negative and % adds one contig length to it, so that the
    # number is larger than the ORF itself: there is then nothing to move.
    if orf.strand == "+":
        bases_before = (intron.start - orf.start) % contig_length
    else:
        bases_before = (orf.end - intron.end) % contig_length
    # The ORF begins with the first base of the intron, or further inside it.
    if bases_before == 0 or bases_before > orf.end - orf.start:
        return
    # Leave out the codons that are not wholly in the intron. The first codon is at the start of
    # an ORF on the + strand, and at the end of one on the - strand.
    codons_to_skip = (bases_before + 2) // 3           # rounded up: whole codons only
    if orf.strand == "+":
        orf.start += 3 * codons_to_skip
    else:
        orf.end -= 3 * codons_to_skip
    if intron.phase is None:                           # the exon's reading frame is not known
        return
    # Read on past its end, the exon would first complete its unfinished codon with 1 or 2
    # bases of the intron (none when it ends with a whole codon). When its next codon then
    # begins at the same base as the first codon of the ORF, both are in the same frame. So count
    # the bases of the intron before the first codon of the ORF (orf_offset) and before the next
    # codon of the exon (exon_offset), and compare the two.
    orf_offset = 3 * codons_to_skip - bases_before
    exon_offset = models_module.bases_to_complete_codon(intron.phase)
    if orf_offset == exon_offset:
        orf.notes.append("in frame with the exon before the intron, no stop codon between them")


def add_stop_codon(orf, contig):
    """Extend an ORF by the stop codon that ends it, and work out its length. getorf's
    stretch stops right before that codon. Only an ORF that runs off a linear contig has
    none: it then stays as it is, and a note says so.

    orf is changed directly: its start and end, its length_aa (without the stop) and, when it has
    no stop codon, has_stop and its notes. contig is the Contig record it lies on.
    Called by place_orfs(), once the first codon of the ORF is set.
    """
    if orf.strand == "+":
        # The stop codon is the next 3 bases, unless the search sequence ends before them.
        if orf.end + 3 <= len(contig.search):
            orf.end += 3
        else:
            orf.has_stop = False
    else:
        # On the - strand, the stop codon lies to the left of the ORF. At the start of a
        # circular contig, that is across position 1: the ORF is then read in the copy of
        # the contig's start, one contig length further on.
        if orf.start <= 3 and contig.circular:
            orf.start += contig.length
            orf.end += contig.length
        if orf.start > 3:
            orf.start -= 3
        else:
            orf.has_stop = False
    # start_inside_intron() can move the first codon of an ORF past position 1 of a circular
    # contig. The ORF then lies wholly in the copy, and is written at the contig's start.
    if orf.start > contig.length:
        orf.start -= contig.length
        orf.end -= contig.length
    # Three bases per amino acid, less the stop codon.
    orf.length_aa = (orf.end - orf.start + 1) // 3
    if orf.has_stop:
        orf.length_aa -= 1
    else:
        orf.notes.append("cut by the contig end: no stop codon at its end")


# =============================================================================
# FROM THE RESULTS TO THE TABLES AND FILES
# =============================================================================
# From here on, what the searches above found is worked out and written down: first the rows
# of the seven tables (THE TABLES' COLUMNS, near the top, explains the columns), then the
# gene order, the genes for the GenBank, GFF3 and FASTA files, the summary, and the sample's
# row of the report. main(), at the end, calls these functions one after the other. A row of a
# table is a dictionary, {column: value}, and write_table() writes a list of them:
#   {"gene": "atp6", "product": "ATP synthase subunit 6", "status": "complete", ...}
#
# These names come back in nearly all of them. main() makes them:
#   contigs                 the mitochondrial contigs, a list of Contig; contigs_by_name holds
#                           the same ones by their names, {"ctg1": Contig, ...}
#   gene_models             the protein genes, {"cox1": GeneModel, ...}: their exons, their
#                           status and their flags (mito_gene_models.py)
#   trnas, rrnas, orfs      lists of TRNA, RRNAGene and ORF (above)
#   introns                 a list of Intron (next section)
#   code                    the sample's genetic code, a GeneticCode (mito_gene_models.py)
#   copies                  the copy number of the genome with the two read depths behind it,
#                           from copy_number(), or None. (copies_rows, copies_flags and
#                           copies_notes in main() are something else: the table of the copy
#                           check, and what it flagged)
#   searched                which searches ran: {"protein genes": True, "tRNA genes": False,
#                           ...}. The composition table, the summary and the report get all of
#                           it. The other functions get only what they need: the True or False
#                           of single searches (genes_searched, rrnas_searched, orfs_searched),
#                           or the names of the gene searches that failed (not_searched,
#                           genes_not_searched)
# (models_module, in the code, is mito_gene_models.py, under the name it is imported with.)
#
# Two things to keep in mind:
#   * Positions. The records of genes, ORFs and introns hold positions of the search sequence,
#     which on a circle can run on past the contig's last base: on a contig of 82,375 bases,
#     position 82,575 is base 200. For the tables, contig_position() and to_contig() turn them
#     into the contig's own (THE CONTIGS AND THEIR COORDINATES, above, explains both kinds).
#   * Searches that failed. "Looked for and not found" must not look like "never looked
#     for", so the part of a failed search is left out, or it says "not searched".


# =============================================================================
# THE GENES TABLE
# =============================================================================
# This section makes the rows of {sample}_mito_genes.tsv, one for each of the 15 protein genes.

def gene_checks(model, contig_length):
    """What was changed or found on one protein gene, as a list of short phrases.

    model is the gene's GeneModel. The steps of mito_gene_models.py that built it left a phrase
    in its flags for whatever needs a word, such as "end extended to the next stop codon". One
    more is added here, for a gene that runs on past the last base of a circular contig
    (contig_length bases long) and so crosses position 1. The list is empty when there is
    nothing to say. Called by gene_rows(), for the column check of the genes table, and by
    protein_gene_feature(), for the gene's note in the GenBank and GFF3 files.
    """
    # A copy of the flags. The phrase added below must not get into the model itself: the
    # summary and the report read its flags to name the genes that need a look, and crossing
    # position 1 is no reason for one.
    checks = list(model.flags)
    if model.end > contig_length:
        checks.append("crosses position 1 of the circular contig")
    return checks


def gene_rows(gene_models, contigs_by_name, code, genes_searched=True):
    """The rows of the genes table: the genes found, by contig name and position, then those
    not found.

    Takes in:    gene_models, from find_protein_genes(); contigs_by_name; code, to translate
                 the genes; genes_searched, False when miniprot's base run failed.
    Does:        joins the exons of each model into its coding sequence, translates it, and
                 gives the positions as the contig's own. A weak match gets a row too, with the
                 status weak_match. A gene without a model gets a row with the status
                 not_found. When the search did not run there is no row at all, so that no gene
                 is reported as not found.
    Gives back:  a list of dictionaries, {column: value}, with the columns of GENES_COLUMNS.
    Called by main().
    """
    rows = []
    if not genes_searched:
        return rows
    # Sorted by contig name, then by first base.
    found = sorted(gene_models.values(), key=lambda model: (model.contig, model.start))
    for model in found:
        contig = contigs_by_name[model.contig]
        # The exons joined and read on the gene's strand, from its first codon to its last, and
        # the protein they give, with a * for the stop codon.
        coding = models_module.coding_sequence(contig.search, model.exons, model.strand)
        protein = code.translate(coding)
        checks = gene_checks(model, contig.length)
        # Which part of the closest reference protein the exons match, and how much of it that
        # is: "1-489 of 489 aa (100 %)".
        reference_aligned = (f"{model.reference_from}-{model.reference_to} of {model.reference_length} aa "
                             f"({100 * model.coverage:.0f} %)")
        rows.append({
            "gene": model.gene,
            "product": models_module.PRODUCTS[model.gene],
            "status": model.status,
            "contig": model.contig,
            "strand": model.strand,
            # The contig's own positions: for a gene that crosses position 1, end is smaller than
            # start, and exon_coordinates lists a stretch at each end of the contig.
            "start": models_module.contig_position(model.start, contig.length),
            "end": models_module.contig_position(model.end, contig.length),
            "exons": len(model.exons),
            "introns": len(model.exons) - 1,
            "exon_coordinates": pieces_text(model.exons, contig.length),
            "cds_length": len(coding),
            # The amino acids, without the * of the stop codon.
            "protein_length": len(protein.rstrip("*")),
            # The first and the last three bases, also when they are no start or stop codon; the
            # column check then says so.
            "start_codon": coding[:3],
            "stop_codon": coding[-3:],
            # The species and the record are parts of the reference protein's name, such as
            # atp6|NC_037773:atp6-1-10784-11554|Russula_compacta (gene|record|species).
            "closest_reference": models_module.reference_species(model.reference),
            "reference_record": models_module.reference_record(model.reference),
            "identity_percent": f"{100 * model.identity:.1f}",
            "reference_aligned": reference_aligned,
            "check": "; ".join(checks) if checks else "ok",
        })
    # The genes of the list of 15 without a model: no reference protein of normal length
    # (choose_alignments() in mito_gene_models.py) aligned to a contig. Only four columns are
    # filled in; the others stay empty.
    for gene in models_module.CORE_GENES:
        if gene in gene_models:
            continue
        row = {column: "" for column in GENES_COLUMNS}
        row.update({"gene": gene, "product": models_module.PRODUCTS[gene], "status": "not_found",
                    "check": "no reference protein of this gene aligned"})
        rows.append(row)
    return rows


# =============================================================================
# THE INTRONS TABLE
# =============================================================================
# This section makes the rows of {sample}_mito_introns.tsv. main() takes the steps in this
# order:
#   protein_gene_introns(), rrna_introns()
#                           list the introns of each gene found, with their places
#   place_orfs()            (above) says which intron each ORF lies in
#   find_intron_groups()    searches the introns for Rfam's models of the group I and the
#                           group II intron; assign_intron_groups() gives each its group
#   describe_introns()      adds the ORFs and the protein genes that lie in each intron
#   intron_rows()           makes the rows of the table

@dataclass
class Intron:
    """One intron of a protein or an rRNA gene, in search-sequence positions.

    protein_gene_introns() and rrna_introns() make it, with its place and its borders. Then
    find_intron_groups() fills in its group, and describe_introns() what lies inside it. The
    finished introns go into the introns table and into the GenBank and GFF3 files, and they
    are counted in the summary, in the composition table and in the row of the report.
    """
    gene: str                 # the gene that it splits: cob, or rnl
    number: int               # 1 for the first intron after the gene's start
    contig: str
    strand: str
    start: int                # its lowest position, whichever strand the gene is on
    end: int                  # its highest position
    position: str             # "after codon 143", or the rRNA pieces it lies between
    borders_fit: str          # the splice rule they fit, in words; "-" for an rRNA gene
    phase: int = None         # how many bases of an unfinished codon the exon before it
                              # ends with (0, 1 or 2); None when the reading frame is not
                              # known, and for an intron of an rRNA gene
    note: str = ""            # a remark for the tables and the files, or empty
    group: str = "unknown"    # "group I", "group II", "unknown" or "not searched"
    evidence: str = "-"       # the Rfam match that gave the group, or "-" without one
    contents: list = field(default_factory=list)     # what lies in it, in words: ["the rps3 gene"]

    @property
    def name(self):
        """The intron's name in the tables, such as "cob intron 3". place_orfs() writes it into the
        location of an ORF, and describe_introns() finds the ORFs of an intron by it.
        """
        return f"{self.gene} intron {self.number}"


def protein_gene_introns(model, contig, code):
    """The introns of one protein gene, in the gene's own order (from its start), each with the
    codon it follows.

    Takes in:    model, the gene's GeneModel; contig, the Contig it lies on; code, to translate
                 the gene.
    Does:        takes the gap between each exon and the next one as an intron, and works out
                   * the codon it follows. The coding bases before the intron, divided by 3,
                     give the codon number; the rest of the division says how far the intron
                     falls into the next codon. After 374 coding bases, for example, an intron
                     lies "after codon 124 (+2)". The count begins at the first base of the
                     model, so the numbers are off when the gene really begins elsewhere;
                   * the splice rule its borders fit: that of group I, of group II, both or
                     neither (the top of mito_gene_models.py gives the rules);
                   * for an intron of cob right after codon 143, a note on the resistance to
                     QoI fungicides (the comment at QOI_GENE says what it rests on).
    Gives back:  a list of Intron, empty for a gene in one exon.
    Called by main() for each protein gene found, weak matches left out.
    """
    # The exons, the one with the gene's start first; and the protein that they give, for two checks
    # below: is amino acid 143 of cob a glycine, and does a stop codon lie before the intron?
    in_order = model.exons_in_reading_order()
    coding = models_module.coding_sequence(contig.search, model.exons, model.strand)
    protein = code.translate(coding)
    introns = []
    # The coding bases in the exons gone through so far.
    coding_before = 0
    # Intron number 1 lies between the first and the second exon of the gene, and so on. A gene in
    # one exon has none. (Python counts from 0, so the first exon is in_order[0].)
    for number in range(1, len(in_order)):
        exon = in_order[number - 1]
        next_exon = in_order[number]
        coding_before += exon[1] - exon[0] + 1
        # The gap between the two exons, from its lowest to its highest position. On the - strand,
        # the next exon of the gene lies to the left of this one.
        if model.strand == "+":
            start, end = exon[1] + 1, next_exon[0] - 1
        else:
            start, end = next_exon[1] + 1, exon[0] - 1
        # The whole codons before the intron (//), and the 0, 1 or 2 bases left over (%).
        codon, phase = coding_before // 3, coding_before % 3
        position = f"after codon {codon}"
        if phase:
            position += f" (+{phase})"
        # A list of the splice rules that the borders fit: ["group I"], ["group II"], both or none.
        rules = models_module.splice_rules_fitted(contig.search, model.strand, start, end)
        if len(rules) == 2:
            borders_fit = "both rules"
        elif rules:
            borders_fit = f"{rules[0]} rule"
        else:
            borders_fit = "neither rule: check by hand"
        # The change G143A puts alanine in the place of glycine 143 of cytochrome b. The note is
        # only for an intron that follows codon 143 directly, not for one that falls a base or two
        # into codon 144.
        note = ""
        if model.gene == QOI_GENE and codon == QOI_CODON and phase == 0:
            # Amino acid 143 is protein[142], as Python counts from 0. When it is not glycine (G),
            # the count of the codons is probably off, as when the model begins at a wrong start
            # codon, and the note says so instead.
            if len(protein) >= QOI_CODON and protein[QOI_CODON - 1] == "G":
                note = ("right after codon 143 (glycine): the G143A change, which gives "
                        "resistance to QoI fungicides (strobilurins), is not expected, as it "
                        "would disrupt the splicing of this intron")
            else:
                note = ("right after codon 143, but codon 143 of the model is not glycine: the "
                        "codon numbering may be off; check the start of cob by hand")
        # A stop codon in the gene before this intron means an error in the model (a
        # frameshift, a missed exon). The count of the bases then no longer gives the
        # reading frame of the exon.
        if "*" in protein[:codon]:
            phase = None
        introns.append(Intron(gene=model.gene, number=number, contig=model.contig,
                              strand=model.strand, start=start, end=end, position=position,
                              borders_fit=borders_fit, phase=phase, note=note))
    return introns


def rrna_introns(rrna):
    """The introns of one rRNA gene, in the gene's own order (from its start): the gaps between
    its pieces.

    rrna is an RRNAGene. Its pieces are the stretches that cmsearch matched, and
    join_rrna_matches() has already joined those less than RRNA_MIN_INTRON bases apart, so every
    gap left is listed as an intron. (It can also be a stretch of the gene that the model did
    not match.) Where a match ends is not exact, so the borders are approximate, as the note
    says, and no splice rule is looked up for them. An rRNA has no codons: the position names
    the two pieces instead, "between pieces 1 and 2", and the phase stays None.
    Gives back a list of Intron, empty for a gene in one piece. Called by main() for each rRNA
    gene, but not for the extra matches.
    """
    # The pieces from the gene's start to its end. On the - strand, the last piece of the list
    # is the first one of the gene.
    in_order = rrna.pieces if rrna.strand == "+" else list(reversed(rrna.pieces))
    introns = []
    # Intron number 1 lies between the first and the second piece, and so on.
    for number in range(1, len(in_order)):
        piece = in_order[number - 1]
        next_piece = in_order[number]
        # The gap between this piece and the next one, from its lowest to its highest position.
        if rrna.strand == "+":
            start, end = piece[1] + 1, next_piece[0] - 1
        else:
            start, end = next_piece[1] + 1, piece[0] - 1
        # "-" in place of a splice rule, and the note says that the borders are approximate.
        introns.append(Intron(gene=rrna.gene, number=number, contig=rrna.contig, strand=rrna.strand,
                              start=start, end=end,
                              position=f"between pieces {number} and {number + 1}",
                              borders_fit="-",
                              note="borders approximate: the gap between two pieces of the rRNA "
                                   "gene that cmsearch found"))
    return introns


def find_intron_groups(introns, contigs, contigs_by_name, args, tools_dir, warnings):
    """Search for Rfam's two intron models and give each intron its group.

    Takes in:    introns, those of all genes; contigs and contigs_by_name; args, for Rfam's
                 models (--intron-models) and the number of threads; tools_dir, the folder that
                 already holds search.fasta; warnings, to which run_tool() adds a sentence when
                 cmsearch fails.
    Does:        writes tools/introns.fasta. It holds the search sequences, as search.fasta
                 does, and then each intron as a record of its own, read on its gene's strand
                 (the strand it is spliced on), named intron1, intron2, ... in the order of the
                 list. One cmsearch run searches all of them, on both strands. CIRCULAR CONTIGS,
                 at the top of this file, says why each intron is searched twice: within the
                 search sequence and as a record of its own. assign_intron_groups() then writes
                 the groups into the introns.
    Gives back:  whether the search ran: True also when there is no intron, and so nothing to
                 search.
    Called by main().
    """
    if not introns:
        return True
    # A contig could in principle be called intron1, which would mix up its matches
    # with those of the first intron: the records of the introns get a name that no
    # contig name starts with.
    prefix = "intron"
    while any(name.startswith(prefix) for name in contigs_by_name):
        prefix = "_" + prefix
    # The file starts as a copy of search.fasta; the introns are added after it (mode "a").
    # intron_records remembers which record stands for which intron, {"intron1": Intron, ...},
    # so that a match can be led back to its intron.
    intron_records = {}
    fasta = os.path.join(tools_dir, "introns.fasta")
    shutil.copyfile(os.path.join(tools_dir, "search.fasta"), fasta)
    with open(fasta, "a", encoding="utf-8") as out:
        for number, intron in enumerate(introns, start=1):
            record = f"{prefix}{number}"
            intron_records[record] = intron
            sequence = strand_sequence(contigs_by_name[intron.contig], intron.start, intron.end,
                                       intron.strand)
            # The header reads ">intron2 atp9 intron 1". cmsearch takes the first word as the name
            # of the record; the rest is for a person who opens the file.
            out.write(f">{record} {intron.gene} intron {intron.number}\n")
            for i in range(0, len(sequence), 80):
                out.write(sequence[i:i + 80] + "\n")
    # No options here, so cmsearch does its full search, which also compares the folding of the
    # RNA. (The rRNA genes are searched by their sequence alone; RRNA_SEARCH says why.)
    matches, ran = run_cmsearch("introns", args.intron_models, fasta, contigs, args, tools_dir, warnings,
                                "The group of every intron reads 'not searched'.")
    # "unknown" would mean that the search found no match, so a failed search has its own word.
    if not ran:
        for intron in introns:
            intron.group = "not searched"
        return False
    assign_intron_groups(intron_records, matches, contigs_by_name)
    return True


def assign_intron_groups(intron_records, matches, contigs_by_name):
    """Give each intron the group of its best significant match (the lowest E-value) to one of
    Rfam's intron models.

    intron_records is {record name: Intron}, the introns that find_intron_groups() wrote as
    records of their own. matches are the significant matches of its cmsearch run
    (read_cmsearch_table()), from either part of the search:
      * in the intron's own record, on the record's + strand, which is the gene's strand;
      * in the search sequence of its contig, on the intron's strand, with at least
        INSIDE_SHARE of the match within the intron (is_inside() counts a match in the copy of
        a circular contig's start at the place it copies).
    Both parts come from one cmsearch run with one -Z, so their E-values can be compared. An
    intron without such a match keeps the group unknown.
    Nothing is given back: the group, and the match behind it, such as "Rfam RF00028 (group I
    intron), E = 4.9e-10", are written into the introns. Called by find_intron_groups().
    """
    for record, intron in intron_records.items():
        length = contigs_by_name[intron.contig].length
        best = None
        # Go through all matches and keep the best one that counts for this intron.
        for match in matches:
            if match.model not in INTRON_MODELS:
                continue
            # match.contig names the record that holds the match: this intron's own, its contig, or
            # any other, which has nothing to do with it.
            if match.contig == record:
                usable = match.strand == "+"
            elif match.contig == intron.contig:
                usable = (match.strand == intron.strand
                          and is_inside((match.start, match.end), (intron.start, intron.end), length))
            else:
                usable = False
            if usable and (best is None or match.evalue < best.evalue):
                best = match
        if best is None:
            continue
        # From the name of the model, such as Intron_gpI, to what the table says: "group I" and
        # the Rfam accession RF00028.
        group, accession = INTRON_MODELS[best.model]
        intron.group = group
        intron.evidence = f"Rfam {accession} ({group} intron), E = {best.evalue:.1e}"


def describe_introns(introns, orfs, gene_models, contigs_by_name):
    """Fill in what each intron holds, in words, for the column contents of the introns table.

    Listed are the ORFs that place_orfs() placed in the intron, all on its own strand (an
    intron's own ORFs are read in its sense): "ORF1 (LAGLIDADG endonuclease, 314 aa)". Then the
    protein genes lying mostly inside it, on either strand: "the rps3 gene", or "the nad3 gene
    (on the other strand)". Weak matches are left out, as they are probably not genes.
    Nothing is given back: the phrases are added to the introns. Called by main().
    """
    for intron in introns:
        length = contigs_by_name[intron.contig].length
        span = (intron.start, intron.end)
        # place_orfs() gave each ORF in an intron the name of that intron as its location.
        for orf in orfs:
            if orf.location == intron.name:
                intron.contents.append(f"{orf.name} ({family_label(set(orf.domains))}, "
                                       f"{orf.length_aa} aa)")
        # The protein genes on the same contig. The gene that the intron itself splits is passed
        # over: it lies around the intron, not in it.
        for model in gene_models.values():
            if model.status == "weak_match" or model.contig != intron.contig or model.gene == intron.gene:
                continue
            # At least INSIDE_SHARE of the gene, from its first to its last base, lies in here.
            if is_inside((model.start, model.end), span, length):
                if model.strand == intron.strand:
                    intron.contents.append(f"the {model.gene} gene")
                else:
                    intron.contents.append(f"the {model.gene} gene (on the other strand)")


def intron_rows(introns, contigs_by_name, orfs_searched=True, genes_searched=True):
    """The rows of the introns table, by contig name and position: a list of dictionaries,
    {column: value}, with the columns of INTRONS_COLUMNS.

    introns are complete by now, with their groups and their contents. orfs_searched and
    genes_searched are False when the search for the ORFs or for the protein genes failed. When
    the ORF search did not run, the contents say so, rather than "none found". They also say so
    when the protein-gene search did not run: the introns then listed are those of the rRNA
    genes, and a protein gene inside one of them could not be found. Called by main().
    """
    rows = []
    # By contig name, then by first base in the search sequence. An intron that lies past
    # position 1, in a gene that crosses it, therefore comes after the others of its contig.
    for intron in sorted(introns, key=lambda item: (item.contig, item.start)):
        length = contigs_by_name[intron.contig].length
        # A copy of the contents, as the words on a failed search are for this table only.
        contents = list(intron.contents)
        if not orfs_searched:
            contents.append("ORFs not searched")
        if not genes_searched:
            contents.append("protein genes not searched")
        rows.append({
            "gene": intron.gene,
            "intron": intron.number,
            "contig": intron.contig,
            "strand": intron.strand,
            "start": models_module.contig_position(intron.start, length),
            "end": models_module.contig_position(intron.end, length),
            # Counted in the search sequence, where start is below end also for an intron that
            # crosses position 1.
            "length": intron.end - intron.start + 1,
            "position_in_gene": intron.position,
            "group": intron.group,
            "group_evidence": intron.evidence,
            "borders_fit": intron.borders_fit,
            "contents": "; ".join(contents) if contents else "none found",
            # The word after "or" takes the place of an empty note.
            "note": intron.note or "-",
        })
    return rows


# =============================================================================
# THE ORF, tRNA AND rRNA TABLES
# =============================================================================
# This section makes the rows of {sample}_mito_orfs.tsv, {sample}_mito_trnas.tsv and
# {sample}_mito_rrnas.tsv, each with a function named after its table: orf_rows(), trna_rows()
# and rrna_rows(). A row is a dictionary, {column: value}, and main() hands the rows to
# write_table(). orf_place() and trna_notes() put into words what the tables and the GenBank and
# GFF3 files say in the same way.

def orf_place(orf, genes_not_searched):
    """Where an ORF lies, in words, for the ORF table and the files: "cob intron 3", "outside
    the introns of the genes found", or "not in an intron found (protein genes not searched)".

    orf.location is the name of its intron, as place_orfs() set it, or empty.
    genes_not_searched names the kinds of genes whose search failed ("protein genes", "rRNA
    genes"): their introns are missing, so an ORF in none of the introns found may still lie in
    one of them, and its place says so. Called by orf_rows() and orf_feature().
    """
    if orf.location:
        return orf.location
    if genes_not_searched:
        return f"not in an intron found ({word_list(genes_not_searched)} not searched)"
    return "outside the introns of the genes found"


def orf_rows(orfs, contigs_by_name, genes_not_searched=()):
    """The rows of the ORF table, a list of dictionaries with the columns of ORFS_COLUMNS.

    orfs are the ORFs with a protein domain (find_orfs()). place_orfs() has already placed them
    in their introns, set their first and last base, numbered them and put them in the order of
    the table. genes_not_searched goes to orf_place(). Without an ORF, because there is none or
    the search failed, there is no row; the summary says which. Called by main().
    """
    rows = []
    for orf in orfs:
        length = contigs_by_name[orf.contig].length
        # Every Pfam family found in the ORF with its best E-value, the best family first:
        # "LAGLIDADG_1 (E = 1.7e-21), NUMOD3 (E = 4.0e-07)".
        domains = ", ".join(f"{family} (E = {evalue:.1e})"
                            for family, evalue in sorted(orf.domains.items(), key=lambda item: item[1]))
        rows.append({
            "orf": orf.name,
            "contig": orf.contig,
            "strand": orf.strand,
            "start": models_module.contig_position(orf.start, length),
            "end": models_module.contig_position(orf.end, length),
            "length_aa": orf.length_aa,
            "family": family_label(set(orf.domains)),
            "pfam_domains": domains,
            # The intron that holds the ORF, or that there is none.
            "location": orf_place(orf, genes_not_searched),
            "note": "; ".join(orf.notes) if orf.notes else "-",
        })
    return rows


def trna_notes(trna, contig_length):
    """What to know about one tRNA gene, as a list of phrases, empty when there is nothing.

    trna is a TRNA, as read_trnascan() read it. In place of an amino acid, tRNAscan-SE's column
    type can say Undet (it could not tell) or Sup (the anticodon reads a stop codon), and its
    column note can say pseudo. contig_length is the contig's own length: a tRNA gene that ends
    beyond it crosses position 1 of a circular contig.
    Called by trna_rows(), for the column note, and by trna_feature(), for the gene's note in the
    GenBank and GFF3 files.
    """
    notes = []
    if trna.amino_acid == "Undet":
        notes.append("tRNAscan-SE could not tell which amino acid it carries")
    if trna.amino_acid == "Sup":
        notes.append("its anticodon reads a stop codon of this genetic code")
    if "pseudo" in trna.note.lower():
        notes.append("possibly a pseudogene (tRNAscan-SE)")
    if trna.end > contig_length:
        notes.append("crosses position 1 of the circular contig")
    return notes


def trna_rows(trnas, contigs_by_name):
    """The rows of the tRNA table, a list of dictionaries with the columns of TRNAS_COLUMNS.

    trnas come from find_trnas(). They are sorted by contig name and first base; file_features()
    sorts them in the same way to number them, so that the tRNA gene with the ID mito_tRNA5 is
    the fifth row here. Without a tRNA gene, because there is none or the search failed, there is
    no row; the summary says which. Called by main().
    """
    rows = []
    for trna in sorted(trnas, key=lambda item: (item.contig, item.start)):
        length = contigs_by_name[trna.contig].length
        notes = trna_notes(trna, length)
        # An intron inside the tRNA gene, as start-end, or "-" without one.
        intron = "-"
        if trna.intron:
            intron = pieces_text([trna.intron], length)
        rows.append({
            # The usual form for mitochondrial genomes: trnW(uca).
            "gene": trna_name(trna),
            "amino_acid": trna.amino_acid,
            "anticodon": trna.anticodon,
            "contig": trna.contig,
            "strand": trna.strand,
            "start": models_module.contig_position(trna.start, length),
            "end": models_module.contig_position(trna.end, length),
            # Counted in the search sequence, so it also holds for a gene across position 1.
            "length": trna.end - trna.start + 1,
            "intron": intron,
            "score": f"{trna.score:.1f}",
            "note": "; ".join(notes) if notes else "-",
        })
    return rows


def rrna_rows(rrnas, contigs_by_name, rrnas_searched=True):
    """The rows of the rRNA table, a list of dictionaries with the columns of RRNAS_COLUMNS.

    Takes in:    rrnas, from join_rrna_matches(): for rns and for rnl the gene itself (status
                 gene) and any other set of matches of the same model (extra_match);
                 contigs_by_name; rrnas_searched, False when cmsearch failed.
    Gives back:  each set of matches, then a not_found row for a model that matched nowhere.
                 No row at all when the search did not run, so that no gene is reported as not
                 found.
    Called by main().
    """
    rows = []
    if not rrnas_searched:
        return rows
    # The order of the rows: rns before rnl; of each, the gene before its extra matches; these by
    # position. (Each comparison with != gives False or True, and False is sorted first.)
    for rrna in sorted(rrnas, key=lambda item: (item.gene != "rns", item.status != "gene", item.start)):
        length = contigs_by_name[rrna.contig].length
        # How many ends lay close to the recorded ones in the tests (WHAT IS FOUND, AND HOW, at the
        # top of this file, has the numbers).
        share = "9 of 10" if rrna.gene == "rns" else "3 of 4"
        notes = [f"ends approximate (in the tests, {share} lay within 100 bp of the recorded ones)"]
        # What an extra match can be is the first thing to know about it: at the front of the notes.
        if rrna.status == "extra_match":
            notes.insert(0, f"another match to the {rrna.gene} model, apart from the main one: a "
                            "second copy, a piece, or a false match; check by hand")
        # The gaps between the pieces of the gene itself are its introns, and main() lists them in the
        # introns table. Those of an extra match are not listed there.
        if len(rrna.pieces) > 1 and rrna.status == "gene":
            notes.append(f"{len(rrna.pieces)} pieces: the gaps between them are listed as introns")
        elif len(rrna.pieces) > 1:
            notes.append(f"{len(rrna.pieces)} pieces: the gaps between them are not listed as introns")
        if rrna.end > length:
            notes.append("crosses position 1 of the circular contig")
        rows.append({
            "gene": rrna.gene,
            "product": RRNA_PRODUCTS[rrna.gene],
            "status": rrna.status,
            "contig": rrna.contig,
            "strand": rrna.strand,
            "start": models_module.contig_position(rrna.start, length),
            "end": models_module.contig_position(rrna.end, length),
            "pieces": len(rrna.pieces),
            "piece_coordinates": pieces_text(rrna.pieces, length),
            # For all pieces together: their scores added up, the best of their E-values, and the
            # stretch of the rRNA model from the first to the last base that they match.
            "score": f"{rrna.score:.1f}",
            "evalue": f"{rrna.evalue:.1e}",
            "model_positions": f"{rrna.model_from}-{rrna.model_to}",
            "note": "; ".join(notes),
        })
    # A model that matched nowhere: only four columns are filled in, the others stay empty.
    # (Without extra matches or missing genes, the table has two rows, rns and rnl.)
    for gene, product in RRNA_MODELS.values():
        if any(rrna.gene == gene for rrna in rrnas):
            continue
        row = {column: "" for column in RRNAS_COLUMNS}
        row.update({"gene": gene, "product": product, "status": "not_found",
                    "note": "the model matched nowhere with E <= 0.01"})
        rows.append(row)
    return rows


# =============================================================================
# COMPOSITION, CODON USAGE AND GENE ORDER
# =============================================================================
# This section works out three more results from the sequence and the genes found: the rows of
# {sample}_mito_composition.tsv and of {sample}_mito_codon_usage.tsv, and the text of
# {sample}_mito_gene_order.txt.

def composition(sequence):
    """The base composition of one sequence: (length, GC %, AT skew, GC skew).

    AT skew = (A - T) / (A + T) and GC skew = (G - C) / (G + C) (Perna and Kocher 1995, Journal of
    Molecular Evolution 41: 353): above 0, the strand read holds more A than T (more G than C).
    The sequence AACG gives (4, 50.0, 1.0, 0.0). Unclear bases such as N count for the length
    only. An empty sequence, such as the introns of a genome that has none, gives zeros.
    Used by composition_rows() for each part of the genome, and by summary_text() and
    report_cells(), which take the GC content of the whole genome from it.
    """
    # How often each letter occurs in the sequence.
    counts = Counter(sequence)
    a, t, g, c = counts["A"], counts["T"], counts["G"], counts["C"]
    # max(1, ...) keeps the division from failing where there is no base to divide by.
    gc_percent = 100 * (g + c) / max(1, a + t + g + c)
    at_skew = (a - t) / max(1, a + t)
    gc_skew = (g - c) / max(1, g + c)
    return len(sequence), gc_percent, at_skew, gc_skew


def strand_sequence(contig, start, end, strand):
    """The bases start to end of a contig's search sequence, read on the given strand: on the -
    strand, their reverse complement.

    Used for whatever is one stretch: by find_intron_groups() for the introns as records of their
    own, by composition_rows() for introns, tRNA genes and the pieces of rRNA genes, and by
    orf_feature() for an ORF. (The exons of a protein gene are joined by coding_sequence() in
    mito_gene_models.py.)
    """
    # Positions count from 1 and include the last base; Python counts from 0 and stops before the
    # last number. So the bases 5 to 8 are [4:8].
    text = contig.search[start - 1:end]
    if strand == "-":
        return models_module.reverse_complement(text)
    return text


def composition_rows(contigs, gene_models, trnas, rrnas, introns, searched):
    """The rows of the composition table: the whole genome, then its parts.

    Takes in:    contigs, for their sequences; the genes and introns found; searched, which says
                 which searches ran.
    Does:        collects the sequence of each part, and marks on the contigs which bases belong
                 to a gene or an intron; the bases left without a mark are the stretch between
                 the genes. The whole genome and the stretch between the genes are read on the +
                 strand of the contigs; each gene, exon and intron on its own strand, as it is
                 transcribed. A gene inside an intron (rps3 in an intron of rnl, for example) counts
                 twice: its bases stand in its own part and in that of the introns. Weak matches,
                 extra rRNA matches and ORFs do not count as genes here, so an ORF outside the
                 introns lies between the genes.
                 A part whose search failed is left out rather than shown as empty, and so is
                 the stretch between the genes, which would then hold the genes not found.
    Gives back:  a list of dictionaries with the columns of COMPOSITION_COLUMNS, such as
                 {"part": "introns", "length": 30000, "gc_percent": "29.50", "at_skew": "0.050",
                 "gc_skew": "0.080"}.
    Called by main().
    """
    # The Contig record of each name, to look up the contig that a gene or an intron lies on.
    by_name = {contig.name: contig for contig in contigs}
    # The sequences of each part, collected gene by gene, and the marks: one per base of each
    # contig, False to begin with and True for a base in a gene or an intron.
    parts = {"protein-coding exons": [], "introns": [], "rRNA genes": [], "tRNA genes": []}
    covered = {contig.name: [False] * contig.length for contig in contigs}

    def note_covered(contig_name, start, end):
        """Mark the bases start to end of a contig, given in search-sequence positions, as part of
        a gene or an intron. A stretch across position 1 is marked at both ends of the contig.
        Called by composition_rows() for every exon, intron, rRNA piece and tRNA gene.
        """
        length = by_name[contig_name].length
        for piece_start, piece_end in models_module.to_contig(start, end, length):
            for position in range(piece_start, piece_end + 1):
                covered[contig_name][position - 1] = True

    # The protein genes: the exons of each, joined. A weak match is probably not a gene.
    for model in gene_models.values():
        if model.status == "weak_match":
            continue
        contig = by_name[model.contig]
        parts["protein-coding exons"].append(models_module.coding_sequence(contig.search, model.exons,
                                                                           model.strand))
        for start, end in model.exons:
            note_covered(model.contig, start, end)
    # The introns of the protein genes and of the rRNA genes.
    for intron in introns:
        contig = by_name[intron.contig]
        parts["introns"].append(strand_sequence(contig, intron.start, intron.end, intron.strand))
        note_covered(intron.contig, intron.start, intron.end)
    # The rRNA genes without their introns, piece by piece.
    for rrna in rrnas:
        if rrna.status != "gene":
            continue
        contig = by_name[rrna.contig]
        for start, end in rrna.pieces:
            parts["rRNA genes"].append(strand_sequence(contig, start, end, rrna.strand))
            note_covered(rrna.contig, start, end)
    # The tRNA genes from their first to their last base, an intron inside them included.
    for trna in trnas:
        contig = by_name[trna.contig]
        parts["tRNA genes"].append(strand_sequence(contig, trna.start, trna.end, trna.strand))
        note_covered(trna.contig, trna.start, trna.end)

    # The rows to leave out because a search failed (|= adds several names to a set). A failed
    # search for protein or rRNA genes takes the row of the introns with it, as only the introns of
    # the other genes would be counted.
    left_out = set()
    if not searched["protein genes"]:
        left_out |= {"protein-coding exons", "introns"}
    if not searched["rRNA genes"]:
        left_out |= {"rRNA genes", "introns"}
    if not searched["tRNA genes"]:
        left_out.add("tRNA genes")
    if left_out:
        left_out.add("between the genes")

    rows = []
    # All contigs one after the other, and what lies between the genes: every base that has no
    # mark (zip() pairs each base of the contig with its mark).
    whole = "".join(contig.sequence for contig in contigs)
    between = []
    for contig in contigs:
        marks = covered[contig.name]
        between.append("".join(base for base, mark in zip(contig.sequence, marks) if not mark))
    # The rows, in their order: the name of each and the sequence it describes. A genome in
    # several contigs gets one more row per contig.
    sections = [("whole genome", whole)]
    for label, sequences in parts.items():
        sections.append((label, "".join(sequences)))
    sections.append(("between the genes", "".join(between)))
    if len(contigs) > 1:
        for contig in contigs:
            sections.append((f"contig {contig.name}", contig.sequence))
    # One row per part, with two decimals for the GC content and three for the skews.
    for label, sequence in sections:
        if label in left_out:
            continue
        length, gc_percent, at_skew, gc_skew = composition(sequence)
        rows.append({"part": label, "length": length, "gc_percent": f"{gc_percent:.2f}",
                     "at_skew": f"{at_skew:.3f}", "gc_skew": f"{gc_skew:.3f}"})
    return rows


def codon_usage_rows(gene_models, contigs_by_name, code):
    """How often each codon is used in the complete protein genes: the rows of the codon usage
    table, a list of dictionaries with the columns of CODON_USAGE_COLUMNS.

    Counted: every codon between the start codon and the stop codon of the genes with status
    complete that are a whole number of codons, end with a stop codon and have none inside (the
    start codon is left out, because an alternative start codon such as TTG is read as methionine
    there; the stop codons are counted on their own).
    RSCU, the relative synonymous codon usage (Sharp, Tuohy and Mosurski 1986, Nucleic Acids
    Research 14: 5125), is the count divided by the count expected if every codon of the amino
    acid were used equally: 1 means no preference, above 1 a preferred codon. No row at all when
    no codon was counted (no such gene, or the protein genes were not searched): 64 rows of zeros
    would say nothing.

    An example: alanine has four codons. Where the genes hold GCT twice, GCC once and neither
    of the other two, each of the four would occur 3 / 4 = 0.75 times without a preference. So the
    RSCU of GCT is 2 / 0.75 = 2.67, that of GCC 1 / 0.75 = 1.33, and that of the others 0.
    code is the sample's genetic code: it says which amino acid each codon stands for and which
    codons are stops. Called by main().
    """
    # Two counts, {codon: how often}: the codons that stand for an amino acid, and the stop codons.
    sense = Counter()
    stops = Counter()
    for model in gene_models.values():
        # Pass over a gene that is not complete.
        if model.status != "complete":
            continue
        coding = models_module.coding_sequence(contigs_by_name[model.contig].search, model.exons,
                                               model.strand)
        # A complete gene can still lack a stop codon or hold a frameshift. Only a whole number of
        # codons that ends with a stop codon can be read codon by codon.
        if len(coding) % 3 != 0 or coding[-3:] not in code.stops:
            continue
        # Pass over a gene with a stop codon inside as well: a * in its protein before the last one.
        if "*" in code.translate(coding)[:-1]:
            continue
        # In steps of 3 from the second codon to the one before the stop codon. A codon with an
        # unclear base, such as N, is not counted.
        for i in range(3, len(coding) - 3, 3):
            codon = coding[i:i + 3]
            if set(codon) <= set("ACGT"):
                sense[codon] += 1
        stops[coding[-3:]] += 1
    if not sense and not stops:
        return []
    # The codons of each amino acid in this genetic code, {"Trp": ["TGA", "TGG"], ...} in code 4,
    # and the stop codons under the name Stop.
    table = CodonTable.unambiguous_dna_by_id[code.number]
    synonyms = {}
    for codon, amino_acid in table.forward_table.items():
        synonyms.setdefault(protein_letters_1to3[amino_acid], []).append(codon)
    synonyms["Stop"] = list(table.stop_codons)
    # All codons counted, without the stop codons: what per_thousand refers to.
    total = sum(sense.values())
    rows = []
    # One row per codon, 64 in all: the amino acids by their three-letter names, with Stop between
    # Ser and Thr, and the codons of each in the order of the alphabet. family holds the codons of
    # one amino acid.
    for amino_acid in sorted(synonyms):
        family = sorted(synonyms[amino_acid])
        counts = stops if amino_acid == "Stop" else sense
        family_total = sum(counts[codon] for codon in family)
        for codon in family:
            # expected is 0 for an amino acid that these genes never use; its codons then get the
            # RSCU 0.00.
            expected = family_total / len(family)
            rscu = counts[codon] / expected if expected else 0.0
            # A stop codon gets a - instead of a number per thousand, because total does not count
            # the stop codons.
            if amino_acid == "Stop":
                per_thousand = "-"
            elif total > 0:
                per_thousand = f"{1000 * counts[codon] / total:.1f}"
            else:
                per_thousand = "0.0"
            rows.append({"codon": codon, "amino_acid": amino_acid, "count": counts[codon],
                         "per_thousand": per_thousand, "rscu": f"{rscu:.2f}"})
    return rows


def gene_order_text(contigs, gene_models, trnas, rrnas, sample, not_searched=()):
    """The gene order, one line per contig: the text of {sample}_mito_gene_order.txt.

    Takes in:    contigs; gene_models, trnas and rrnas; sample, for the heading; not_searched,
                 the kinds of genes whose search failed. A line at the top says that these are
                 missing for that reason.
    Does:        on a circular contig that holds cox1, the order starts at cox1 and follows the
                 strand cox1 lies on, so that genomes opened at different places, or assembled
                 on the other strand, give the same line; elsewhere it runs from the contig's
                 start along its + strand. A minus sign marks a gene on the other strand. Weak
                 matches, extra rRNA matches, introns and ORFs are not part of the order.
    Gives back:  the whole text, with two lines for each contig, such as
                     ctg1 (circular, 5000 bp; from cox1, on the strand of cox1):
                     cox1 -atp6 cob
    Called by main(), also for a sample without a mitochondrial contig.
    """
    # The heading; a # marks each of its lines as a remark.
    lines = [f"# Gene order of the mitochondrial genome of {sample} (FunFlux automatic annotation).",
             "# Protein genes, rRNA genes and tRNA genes, in their order along each contig;",
             "# a minus sign marks a gene on the strand opposite to the one read."]
    if not_searched:
        lines.append(f"# Not searched, as a tool failed (see the summary): {word_list(not_searched)}.")
    lines.append("")
    if not contigs:
        lines.append("No mitochondrial contig was found, so there is no gene order.")
        return "\n".join(lines) + "\n"
    for contig in contigs:
        # Each gene as (first base, last base, name, strand), in the contig's own
        # positions along the + strand (a gene across position 1 of a circular
        # contig has its last base before its first).
        features = []
        # The protein genes, without the weak matches.
        for model in gene_models.values():
            if model.contig == contig.name and model.status != "weak_match":
                features.append((models_module.contig_position(model.start, contig.length),
                                 models_module.contig_position(model.end, contig.length),
                                 model.gene, model.strand))
        # The rRNA genes, without the extra matches.
        for rrna in rrnas:
            if rrna.contig == contig.name and rrna.status == "gene":
                features.append((models_module.contig_position(rrna.start, contig.length),
                                 models_module.contig_position(rrna.end, contig.length),
                                 rrna.gene, rrna.strand))
        # The tRNA genes, by their names in the tRNA table: trnW(uca).
        for trna in trnas:
            if trna.contig == contig.name:
                features.append((models_module.contig_position(trna.start, contig.length),
                                 models_module.contig_position(trna.end, contig.length),
                                 trna_name(trna), trna.strand))
        # Along the + strand, by first base.
        features.sort()
        read_strand = "+"
        description = "from the contig's start"
        # The names alone, to see whether cox1 lies on this contig.
        names = [name for _start, _end, name, _strand in features]
        if contig.circular and "cox1" in names:
            if gene_models["cox1"].strand == "-":
                # Read the circle on the - strand. A gene's first base on that strand
                # is its last base on the + strand, so the genes are taken by their
                # last base, highest first. (Reversing the order of the first bases
                # would not do: a gene that lies inside another one, such as rps3
                # inside the intron of rnl, would come out on the wrong side of it.)
                features.sort(key=lambda feature: (-feature[1], feature[2]))
                read_strand = "-"
            # The names once more, as their order may have changed, to find the place of cox1. Then
            # go round the circle from there: the genes that stand before cox1 in the list come
            # after the last one.
            names = [name for _start, _end, name, _strand in features]
            cox1 = names.index("cox1")
            features = features[cox1:] + features[:cox1]
            description = "from cox1, on the strand of cox1"
        # The line itself, with a minus sign in front of each gene on the strand that is not read.
        words = []
        for _start, _end, name, strand in features:
            words.append(name if strand == read_strand else "-" + name)
        topology = "circular" if contig.circular else "linear"
        lines.append(f"{contig.name} ({topology}, {contig.length} bp; {description}):")
        lines.append(" ".join(words) if words else "(no gene found)")
        lines.append("")
    return "\n".join(lines)


# =============================================================================
# THE GENES FOR THE GENBANK, GFF3 AND FASTA FILES
# =============================================================================
# mito_files.py writes these files from a list of Features, its own simple form of a
# gene (the class Feature there says what each field holds). The functions below turn each
# gene, ORF and intron into one. Their notes are the remarks of the tables (for an rRNA gene
# in short), so that a person who opens only the GenBank file sees them too.

def file_features(contigs, gene_models, introns, orfs, trnas, rrnas, code, genes_not_searched):
    """All genes, ORFs and introns as Features, by contig and position.

    Takes in:    what main() has found: contigs, gene_models, introns, orfs, trnas and rrnas;
                 code, to translate the genes; genes_not_searched, the kinds of genes whose
                 search failed, which orf_place() needs.
    Does:        makes a Feature of each, with the function for its kind (below). They are the
                 genes that the summary counts. Weak matches, which are probably not genes, stay
                 in the tables, and so do extra rRNA matches; the rRNA gene then gets a note,
                 because such a match can be a piece of it that lies on another contig. The
                 introns shorter than MIN_INTRON stay in the tables too: most likely they are
                 gaps that a frameshift left in a gene, which the check column names. The other
                 introns keep their numbers, so a number can be missing in the files.
    Gives back:  a list of Features, in the order in which the GenBank and the GFF3 file list
                 them. main() hands it to write_files() of mito_files.py, which writes the four
                 files, and to file_notes().
    Called by main().
    """
    # The Contig record of each name, for the functions that make a Feature.
    by_name = {contig.name: contig for contig in contigs}
    features = []
    # The protein genes and the ORFs.
    for model in gene_models.values():
        if model.status != "weak_match":
            features.append(protein_gene_feature(model, by_name[model.contig], code))
    for orf in orfs:
        features.append(orf_feature(orf, by_name[orf.contig], code, genes_not_searched))
    # The rRNA genes. genes_with_extra_match holds the names of those whose model matched
    # elsewhere too, such as {"rnl"}: they get the note.
    genes_with_extra_match = {rrna.gene for rrna in rrnas if rrna.status == "extra_match"}
    for rrna in rrnas:
        if rrna.status == "gene":
            feature = rrna_feature(rrna, by_name[rrna.contig])
            if rrna.gene in genes_with_extra_match:
                feature.notes.append(f"another match to the {rrna.gene} model lies elsewhere (see the "
                                     "rRNA table): a piece of this gene, a second copy or a false match")
            features.append(feature)
    # The tRNA genes, numbered from 1 in the order of the rows of the tRNA table (trna_rows()
    # sorts them in the same way): the number goes into the gene's ID, such as mito_tRNA1.
    in_table_order = sorted(trnas, key=lambda trna: (trna.contig, trna.start))
    for number, trna in enumerate(in_table_order, start=1):
        features.append(trna_feature(trna, number, by_name[trna.contig]))
    # The introns, without the gaps that are too short for one.
    for intron in introns:
        if intron.end - intron.start + 1 >= models_module.MIN_INTRON:
            features.append(intron_feature(intron, by_name[intron.contig]))
    # In the order of the contigs, then by first base; of two that begin at the same base,
    # the longer one first (an intron before the ORF that fills it).
    contig_number = {contig.name: number for number, contig in enumerate(contigs)}
    features.sort(key=lambda feature: (contig_number[feature.contig], feature.start, -feature.end))
    return features


def protein_gene_feature(model, contig, code):
    """One protein gene as a Feature.

    model is the gene's GeneModel, contig the Contig it lies on, and code the sample's genetic
    code. The notes are the phrases of the column check in the genes table. start_known and
    end_known were worked out by finish_models() in mito_gene_models.py: whether the gene really
    starts and ends where the model does. A gene that cannot be translated from end to end (a
    stop codon inside, or not a whole number of codons) has no protein, and its last note says so.
    Called by file_features().
    """
    coding = models_module.coding_sequence(contig.search, model.exons, model.strand)
    protein = mito_files.protein_of(coding, code)
    notes = gene_checks(model, contig.length)
    if not protein:
        notes.append("no protein: the coding sequence cannot be translated from end to end")
    return mito_files.Feature(
        kind="protein gene", gene=model.gene, gene_id=f"mito_{model.gene}", contig=contig.name,
        contig_length=contig.length, strand=model.strand, pieces=model.exons, tool="miniprot",
        product=models_module.PRODUCTS[model.gene], notes=notes, start_known=model.start_known,
        end_known=model.end_known, coding=coding, protein=protein)


def orf_feature(orf, contig, code, genes_not_searched):
    """One ORF as a Feature.

    orf has been placed and named by place_orfs(), and contig is the Contig it lies on. Its name
    is its number (ORF1), its product the family of its protein domain. getorf gives it from
    stop codon to stop codon, so its start codon is not known; start_inside_intron() says why
    the first ATG is not taken for it. Its end is known, unless a linear contig ends before its
    stop codon. hmmsearch, which found the domain, stands as its tool. The notes say where the
    ORF lies, that its start codon is not determined, and what the column note of the ORF table
    says. genes_not_searched goes to orf_place().
    Called by file_features().
    """
    coding = strand_sequence(contig, orf.start, orf.end, orf.strand)
    place = orf_place(orf, genes_not_searched)
    # "in cob intron 3". The other two answers of orf_place() ("outside the introns ...", "not in
    # an intron ...") read well as they are.
    if orf.location:
        place = f"in {place}"
    return mito_files.Feature(
        kind="ORF", gene=orf.name, gene_id=f"mito_{orf.name}", contig=contig.name,
        contig_length=contig.length, strand=orf.strand, pieces=[(orf.start, orf.end)],
        tool="hmmsearch", product=family_label(set(orf.domains)),
        notes=[place, "start codon not determined"] + orf.notes,
        start_known=False, end_known=orf.has_stop, coding=coding,
        protein=mito_files.protein_of(coding, code))


def rrna_feature(rrna, contig):
    """One rRNA gene as a Feature.

    rrna is an RRNAGene with the status gene; its pieces are written as the exons. On a linear
    contig, a gene that reaches within EDGE bases of a contig end may go on beyond it, so that
    end counts as not known. Any other end counts as known, although it is approximate, as the
    first note says.
    Called by file_features().
    """
    # Whether the gene's lowest and its highest position count as known. A circle has no contig
    # end that could cut a gene. (EDGE, 100 bases, is a setting of mito_gene_models.py.)
    low_known = contig.circular or rrna.start > models_module.EDGE
    high_known = contig.circular or rrna.end <= contig.length - models_module.EDGE
    notes = ["ends approximate"]
    if rrna.end > contig.length:
        notes.append("crosses position 1 of the circular contig")
    return mito_files.Feature(
        kind="rRNA gene", gene=rrna.gene, gene_id=f"mito_{rrna.gene}", contig=contig.name,
        contig_length=contig.length, strand=rrna.strand, pieces=rrna.pieces, tool="cmsearch",
        product=RRNA_PRODUCTS[rrna.gene], notes=notes,
        # On the - strand, the gene starts at its highest position.
        start_known=low_known if rrna.strand == "+" else high_known,
        end_known=high_known if rrna.strand == "+" else low_known)


def trna_feature(trna, number, contig):
    """One tRNA gene as a Feature.

    trna is a TRNA. Several can have the same name, such as trnM(cau), so its ID is a number
    instead: that of its row in the tRNA table (number). Its product is named after the amino
    acid it carries, "tRNA-Trp", and its notes are those of the tRNA table. On a linear contig,
    an end within TRNA_EDGE bases of the contig's end counts as not known.
    Called by file_features().
    """
    low_known = contig.circular or trna.start > TRNA_EDGE
    high_known = contig.circular or trna.end <= contig.length - TRNA_EDGE
    # One exon, or two when the tRNA gene has an intron: the parts on either side of it.
    pieces = [(trna.start, trna.end)]
    if trna.intron:
        intron_start, intron_end = trna.intron
        pieces = [(trna.start, intron_start - 1), (intron_end + 1, trna.end)]
    amino_acid = trna_amino_acid(trna) or "Xxx"        # Xxx stands for an unknown amino acid
    return mito_files.Feature(
        kind="tRNA gene", gene=trna_name(trna), gene_id=f"mito_tRNA{number}", contig=contig.name,
        contig_length=contig.length, strand=trna.strand, pieces=pieces, tool="tRNAscan-SE",
        product=f"tRNA-{amino_acid}", notes=trna_notes(trna, contig.length),
        # On the - strand, the gene starts at its highest position.
        start_known=low_known if trna.strand == "+" else high_known,
        end_known=high_known if trna.strand == "+" else low_known)


def intron_feature(intron, contig):
    """One intron as a Feature.

    intron is an Intron with its group, contig the Contig it lies on. The notes give its group
    and its place in the gene ("after codon 143"); then, when its borders fit neither splice rule,
    a remark on that, and the note of the introns table, if there is one. It has the name and the
    ID of the gene that it splits; its number tells it from the other introns of that gene. No
    program reports the introns: this script takes them from the gaps between the exons, or
    between the pieces of an rRNA gene, so FunFlux stands as the tool.
    Called by file_features().
    """
    start, end = intron.start, intron.end
    if start > contig.length:
        # The gene crosses position 1 before this intron: written at the contig's start, as
        # in the introns table.
        start, end = start - contig.length, end - contig.length
    if intron.group.startswith("group"):
        notes = [intron.group]                         # group I or group II
    else:
        notes = [f"group {intron.group}"]              # unknown or not searched
    notes.append(intron.position)
    # A remark on the borders only when they fit no splice rule ("neither rule: check by hand").
    if intron.borders_fit.startswith("neither"):
        notes.append("borders fit neither splice rule: check by hand")
    if intron.note:
        notes.append(intron.note)
    return mito_files.Feature(
        kind="intron", gene=intron.gene, gene_id=f"mito_{intron.gene}", contig=contig.name,
        contig_length=contig.length, strand=intron.strand, pieces=[(start, end)], tool="FunFlux",
        notes=notes, intron_number=intron.number, intron_group=intron.group)


# =============================================================================
# THE SUMMARY
# =============================================================================
# This section writes the words of {sample}_mito_summary.txt, the file to read first: the
# annotation in plain sentences. The manual shows a whole one (docs/analysis/mitochondria.md,
# under The files).

def word_list(words):
    """Words joined as in a sentence: 'a', 'a and b', 'a, b and c', or 'none' without any.

    words can be a list, or anything else that gives one word after the other. Called by
    orf_place(), gene_order_text(), file_notes(), summary_text() and main().
    """
    words = list(words)
    if not words:
        return "none"
    if len(words) == 1:
        return words[0]
    return ", ".join(words[:-1]) + " and " + words[-1]


def file_notes(features):
    """Sentences for the summary's notes, about the genes that the GenBank and GFF3 files
    write in a way that needs a word.

    features is the list that file_features() made. Two kinds of genes and ORFs need a word:
    those across position 1 of a circular contig, which the two formats write in different
    ways, and those without a protein. The introns are passed over: one that crosses position 1
    lies in a gene that crosses it too, and that gene is named.
    Gives back a list of sentences: two at most, and none when no gene needs a word. main()
    puts them behind the notes on the copy check. Called by main().
    """
    genes = [feature for feature in features if feature.kind != "intron"]
    # A Feature that ends beyond the contig's own length crosses position 1. A protein gene or
    # an ORF without a protein is one that protein_of() in mito_files.py could not translate from
    # end to end. (rRNA and tRNA genes have no coding sequence.)
    crossing = [feature.gene for feature in genes if feature.end > feature.contig_length]
    untranslated = [feature.gene for feature in genes if feature.coding and not feature.protein]
    notes = []
    if crossing:
        notes.append(f"Across position 1 of the circular contig: {word_list(crossing)}. In the GFF3 file, "
                     "the positions of such a gene count on past the contig's end, as the format asks; "
                     "some programs do not accept that. The GenBank file joins its two stretches.")
    if untranslated:
        notes.append(f"Without a protein: {word_list(untranslated)}. The coding sequence cannot be "
                     "translated from end to end (see the check column of the genes table); the GenBank "
                     "and GFF3 files mark such a gene as pseudo.")
    return notes


def summary_text(sample, contigs, code_info, copies, gene_models, introns, orfs, trnas, rrnas,
                 more_notes, warnings, searched):
    """The summary of one sample, as one text: a few paragraphs of plain sentences.

    Takes in:    contigs, gene_models, introns, orfs, trnas and rrnas, as main() found them;
                 code_info, the dictionary of read_genetic_code(): the number of the genetic
                 code, its name, its source and the organism it came from;
                 copies, from copy_number(): (copies per nuclear genome, depth of the
                 mitochondrial genome, depth of the nuclear genome), or None;
                 more_notes, sentences for the notes at the end: what the copy check flagged, and
                 those of file_notes();
                 warnings, the sentences of the WARNING lines;
                 searched, which searches ran.
    Does:        writes the paragraphs one after the other: the genome with its copy number and
                 genetic code; the protein genes, introns, ORFs, tRNA genes and rRNA genes; the
                 notes; the warnings. The last two are left out when there are none. A search
                 that failed is reported as "not searched", not as a search that found nothing.
    Gives back:  the whole text. main() writes it to {sample}_mito_summary.txt.
    Called by main().
    """
    # The heading. lines collects the lines of the text; an empty one ends a paragraph.
    lines = [f"Mitochondrial genome of {sample}: automatic annotation by FunFlux.",
             "This is a draft, made by comparison with the genes of other fungi: check it by hand "
             "before you publish it or submit it to a database.", ""]
    # The genome: how many contigs, their length and GC content (the second value that
    # composition() gives back, [1]). Then one line per contig, with the reason why it counts as
    # circular or linear, and for a circle where it begins.
    total = sum(contig.length for contig in contigs)
    gc_percent = composition("".join(contig.sequence for contig in contigs))[1]
    word = "contig" if len(contigs) == 1 else "contigs"
    lines.append(f"Genome: {len(contigs)} {word}, {total} bp in total, GC {gc_percent:.1f} %.")
    for contig in contigs:
        lines.append(f"  {contig.name} ({contig.length} bp): {contig.topology_reason}.")
        if contig.beginning:
            lines.append(f"    Its beginning: {contig.beginning}.")
    # The copy number, with the two read depths behind it.
    if copies is None:
        lines.append("Copy number: not worked out (it needs the read depth of the mitochondrial "
                     "contig and of other contigs in the draft).")
    else:
        ratio, mito_depth, nuclear_depth = copies
        lines.append(f"Copy number: about {ratio:.0f} copies per nuclear genome (read depth "
                     f"{mito_depth:.0f}x on the mitochondrial genome, against {nuclear_depth:.0f}x, "
                     "the median of the other contigs of the draft). A rough figure: the library "
                     "preparation and, for long reads, the selection of long fragments change it.")
    # The genetic code: its number, its name, where FunFlux took it from and, when known, the
    # organism: "4 (Mold Mitochondrial; ...), source: species (Botrytis cinerea)."
    code_line = f"Genetic code: {code_info['number']} ({code_info['name']}), source: {code_info['source']}"
    if code_info["organism"]:
        code_line += f" ({code_info['organism']})"
    lines.append(code_line + ".")
    lines.append("")

    # The protein genes. A weak match is not counted as a gene: it is among those not found and
    # has a line of its own below.
    found = [model for model in gene_models.values() if model.status != "weak_match"]
    if not searched["protein genes"]:
        lines.append("Protein genes: not searched (miniprot failed; see Warnings).")
    else:
        # The names of the genes found and of those missing, both in the order of CORE_GENES.
        found_names = [gene for gene in models_module.CORE_GENES
                       if gene in gene_models and gene_models[gene].status != "weak_match"]
        missing = [gene for gene in models_module.CORE_GENES if gene not in found_names]
        lines.append(f"Protein genes: {len(found)} of the {len(models_module.CORE_GENES)} looked for "
                     f"({word_list(found_names)}).")
        if missing:
            lines.append(f"  Not found: {word_list(missing)}. {MISSING_GENES_NOTE}")
        # Three more lines, each only when there is a gene to name in it: the weak matches; the
        # genes found that a contig end may have cut; and the genes found with a flag, whose column
        # check in the genes table says what to look at.
        weak = [model.gene for model in gene_models.values() if model.status == "weak_match"]
        if weak:
            lines.append(f"  Weak matches only, not counted as genes: {word_list(weak)} (in the genes "
                         "table, status weak_match).")
        partial = [model.gene for model in found if model.status == "partial"]
        if partial:
            lines.append(f"  Possibly cut by a contig end (status partial): {word_list(partial)}.")
        checks = [model.gene for model in found if model.flags]
        if checks:
            lines.append(f"  With something to check (column check of the genes table): "
                         f"{word_list(checks)}.")

    # The introns, counted apart for the protein genes (PRODUCTS holds the names of all 15) and
    # for the rRNA genes. hosts are the protein genes with introns, each named once, in the order
    # of CORE_GENES.
    protein_introns = [intron for intron in introns if intron.gene in models_module.PRODUCTS]
    rrna_intron_list = [intron for intron in introns if intron.gene not in models_module.PRODUCTS]
    hosts = sorted({intron.gene for intron in protein_introns},
                   key=lambda gene: models_module.CORE_GENES.index(gene))
    # The words for both: "22 in 9 protein genes (atp6, atp9, ...)", "1 in the rRNA genes ...".
    if searched["protein genes"]:
        protein_text = (f"{len(protein_introns)} in {len(hosts)} protein genes"
                        + (f" ({word_list(hosts)})" if hosts else ""))
    else:
        protein_text = "none listed in the protein genes (not searched)"
    if searched["rRNA genes"]:
        rrna_intron_text = f"{len(rrna_intron_list)} in the rRNA genes (borders approximate)"
    else:
        rrna_intron_text = "none listed in the rRNA genes (not searched)"
    # The groups, when there is at least one intron to give a group to. (A Counter counts how
    # often each word occurs, and gives 0 for one that does not.)
    if not introns:
        group_text = ""
    elif searched["intron groups"]:
        groups = Counter(intron.group for intron in introns)
        group_text = (f" Group I: {groups['group I']}; group II: {groups['group II']}; unknown: "
                      f"{groups['unknown']} (no Rfam match inside them).")
    else:
        group_text = " Their groups: not searched (cmsearch failed; see Warnings)."
    lines.append(f"Introns: {protein_text}, and {rrna_intron_text}.{group_text}")
    # The ORFs: how many of each family, and how many of all lie in an intron.
    families = Counter(family_label(set(orf.domains)) for orf in orfs)
    inside = sum(1 for orf in orfs if orf.location)
    # When a gene search failed, the introns of those genes are missing, so an ORF
    # in none of the introns found may still lie in one of them.
    genes_not_searched = [kind for kind in ("protein genes", "rRNA genes") if not searched[kind]]
    if genes_not_searched:
        inside_text = (f"{inside} of them inside the introns found (the {word_list(genes_not_searched)} "
                       "were not searched, so more may lie in introns)")
    else:
        inside_text = f"{inside} of them inside introns"
    if not searched["ORFs"]:
        lines.append("ORFs with a homing-endonuclease, maturase or polymerase domain: not searched "
                     "(see Warnings).")
    elif orfs:
        # The most frequent family first: "16 LAGLIDADG endonuclease and 9 GIY-YIG endonuclease".
        family_text = word_list(f"{count} {label}" for label, count in families.most_common())
        lines.append(f"ORFs with a homing-endonuclease, maturase or polymerase domain: {len(orfs)} "
                     f"({family_text}); {inside_text}.")
    else:
        lines.append("ORFs with a homing-endonuclease, maturase or polymerase domain: none found.")

    # The tRNA genes, and for how many of the 20 amino acids there is at least one. A set names
    # each amino acid once; - {""} takes out the tRNAs whose amino acid is not known.
    if searched["tRNA genes"]:
        amino_acids = sorted({trna_amino_acid(trna) for trna in trnas} - {""})
        standard = sorted(set(protein_letters_1to3.values()))
        lacking = [amino_acid for amino_acid in standard if amino_acid not in amino_acids]
        lines.append(f"tRNA genes: {len(trnas)}, for {len(amino_acids)} of the 20 amino acids"
                     + (f" (none for {word_list(lacking)})." if lacking else "."))
    else:
        lines.append("tRNA genes: not searched (tRNAscan-SE failed; see Warnings).")
    # The rRNA genes: those found and those missing.
    rrna_found = [rrna.gene for rrna in rrnas if rrna.status == "gene"]
    rrna_missing = [gene for gene, _product in RRNA_MODELS.values() if gene not in rrna_found]
    if searched["rRNA genes"]:
        rrna_text = f"rRNA genes: {word_list(rrna_found)} found" if rrna_found else "rRNA genes: none found"
        if rrna_missing and rrna_found:
            rrna_text += f"; not found: {word_list(rrna_missing)}"
        lines.append(rrna_text + ". Their ends are approximate.")
    else:
        lines.append("rRNA genes: not searched (cmsearch failed; see Warnings).")
    # On a line of its own, any other set of matches to one of the two models; it is not counted
    # as a gene.
    extra = [rrna.gene for rrna in rrnas if rrna.status == "extra_match"]
    if extra:
        lines.append(f"  Extra matches to an rRNA model elsewhere: {word_list(extra)} (status "
                     "extra_match in the rRNA table).")

    # The notes: what the introns table says about an intron of cob after codon 143 (the
    # resistance to QoI fungicides), then the sentences of more_notes. The introns of the rRNA
    # genes have a note too, but all the same one, on their borders: the line on the introns above
    # says it for all of them.
    notes = [intron for intron in introns if intron.note and intron.gene == QOI_GENE]
    if notes or more_notes:
        lines.append("")
        lines.append("Notes:")
        for intron in notes:
            lines.append(f"  {intron.gene} intron {intron.number} ({intron.position}): {intron.note}.")
        for note in more_notes:
            lines.append(f"  {note}")
    # The warnings: which tool failed, where its messages are and what is missing for it.
    if warnings:
        lines.append("")
        lines.append("Warnings:")
        for text in warnings:
            lines.append(f"  {text}")
        lines.append("  What is missing from the tables is missing from the GenBank, GFF3 and FASTA files too, "
                     "and no map is drawn.")
    return "\n".join(lines) + "\n"


def empty_summary(sample):
    """The summary when there is no mitochondrial contig: why there was nothing to annotate, and
    what the other files hold. Called by main().
    """
    return (f"Mitochondrial genome of {sample}: no mitochondrial contig was set apart from the "
            "assembly (none was confirmed by the screen, or parameters.mitochondria.mode is off or "
            "report), so there was nothing to annotate. The tables hold their header line "
            "only, the GenBank, GFF3 and FASTA files hold no gene, and there is no map.\n")


# =============================================================================
# THE ROW OF THE REPORT
# =============================================================================
# The MultiQC report has a table "Mitochondrial genome" with one row per sample, so that a
# whole batch can be looked through at once. This section makes the sample's row,
# {sample}_mito_mqc.tsv: report_cells() or, for a sample without a mitochondrial contig,
# empty_report_cells() gives the cells, and write_mqc_row() writes the file.

def yes_or_share(count, total):
    """How many contigs have a property, in words: yes or no when there is one contig to ask,
    "1 of 2" when there are several, and NA when there is none.

    count says how many of the total have it. Used by report_cells() for two columns: Circle,
    asked of all contigs, and Begins at cox1, asked of the circles only, so that a genome without
    a circle has NA there.
    """
    if total == 0:
        return "NA"
    if total == 1:
        return "yes" if count == 1 else "no"
    return f"{count} of {total}"


def report_cells(contigs, code, copies, gene_models, introns, trnas, rrnas, copy_flags, searched, warnings):
    """The cells of the sample's row in the MultiQC report, in the order of MQC_COLUMNS.

    Takes in:  what main() has worked out for the tables and the summary. copies comes from
               copy_number() and can be None. copy_flags: the flags of the copy check that apply
               to this genome (a copy left in it). warnings: the sentences that warn() collected.
    Does:      counts what the summary counts, with the same rules: a weak match is not a
               gene, and a search that failed gives NA, not 0. What a person should look at
               goes into the last cell, so that the samples of a batch that need a look can be
               found without opening their files.
    Gives back a list of 12 texts, such as ["1", "60000", "27.5", "yes", "yes", "4", "14", "10",
    "2", "25", "40", "not found: atp9"].
    Used by:   main(), which hands the cells to write_mqc_row().
    """
    # The contigs that count as circular, and those of them that begin just before cox1.
    circles = [contig for contig in contigs if contig.circular]
    at_cox1 = [contig for contig in circles if contig.opened_at_cox1]
    sequence = "".join(contig.sequence for contig in contigs)
    # What counts as a gene: the models without the weak matches, and the rRNA genes without the
    # extra matches.
    found = {gene: model for gene, model in gene_models.items() if model.status != "weak_match"}
    rrna_found = [rrna.gene for rrna in rrnas if rrna.status == "gene"]
    genes_searched, rrnas_searched = searched["protein genes"], searched["rRNA genes"]

    # The last cell, To check: one phrase for each thing to look at, joined with semicolons at the
    # end. First the protein genes: those not found, those that a contig end may have cut, and
    # those with a remark in the genes table.
    to_check = []
    if genes_searched:
        missing = [gene for gene in models_module.CORE_GENES if gene not in found]
        cut = [gene for gene in found if found[gene].status == "partial"]
        # A gene that may be cut always has a flag as well, which says so. It is named once, in
        # the phrase on the cut, even when it has other flags too.
        remarks = [gene for gene in found if found[gene].flags and gene not in cut]
        if missing:
            to_check.append(f"not found: {', '.join(missing)}")
        if cut:
            to_check.append(f"possibly cut by a contig end: {', '.join(cut)}")
        if remarks:
            to_check.append(f"remark in the genes table: {', '.join(remarks)}")
    # The rRNA genes not found.
    if rrnas_searched:
        missing = [gene for gene in RRNA_PRODUCTS if gene not in rrna_found]
        if missing:
            to_check.append(f"not found: {', '.join(missing)}")
    # What the copy check left in the genome, each search that failed (searched holds all five),
    # and a pointer to the summary when there was any warning. The pointer matters when only the
    # sensitive run of miniprot failed: the protein genes then count as searched, but their
    # shortest exons are missing, and no other phrase would say so.
    if copy_flags:
        to_check.append(f"copy check: {', '.join(copy_flags)}")
    for kind in searched:
        if not searched[kind]:
            to_check.append(f"{kind} not searched")
    if warnings:
        to_check.append("see Warnings in the summary")

    # The cells, with the column of each behind it. NA stands for what a failed search would have
    # counted, and for a copy number that could not be worked out. The introns are those of the
    # protein and of the rRNA genes, so their number needs both searches. ([1] is the GC content,
    # the second value that composition() gives back. Without a phrase in to_check, the joined text
    # is empty, and the word after "or" takes its place.)
    return [
        str(len(contigs)),                                                  # Contigs
        str(len(sequence)),                                                 # Length (bp)
        f"{composition(sequence)[1]:.1f}",                                  # GC (%)
        yes_or_share(len(circles), len(contigs)),                           # Circle
        yes_or_share(len(at_cox1), len(circles)),                           # Begins at cox1
        str(code.number),                                                   # Code
        str(len(found)) if genes_searched else "NA",                        # Genes
        str(len(introns)) if genes_searched and rrnas_searched else "NA",   # Introns
        str(len(rrna_found)) if rrnas_searched else "NA",                   # rRNAs
        str(len(trnas)) if searched["tRNA genes"] else "NA",                # tRNAs
        "NA" if copies is None else f"{copies[0]:.0f}",                     # Copies
        "; ".join(to_check) or "nothing",                                   # To check
    ]


def empty_report_cells():
    """The cells of a sample without a mitochondrial contig: no contig, 0 bases, NA in the
    columns between, and why in the last one (To check). Called by main().
    """
    cells = {column: "NA" for column in MQC_COLUMNS}
    cells["Contigs"] = "0"
    cells["Length (bp)"] = "0"
    cells["To check"] = "no mitochondrial contig was set apart (see the summary)"
    # The cells alone, in the order of the columns.
    return [cells[column] for column in MQC_COLUMNS]


def write_mqc_row(path, sample, cells):
    """Write the sample's row of the report, behind the header lines that make MultiQC take the
    file as a table of its own ("custom content").

    cells are the 12 texts of report_cells() or of empty_report_cells(), in the order of
    MQC_COLUMNS; the sample's name goes in front of them. The rows of all samples merge into one
    table, because their files share the id below and the row names (the sample names) differ. The
    description stands between single quotes, so it must not hold one itself.
    Used by:   main(). Rule multiqc (90_report.smk) lists the file among its inputs.
    """
    with open(path, "w", encoding="utf-8") as out:
        # The lines with a # are for MultiQC. First the table's id, its heading in the report and
        # the text below the heading.
        out.write("# id: mitochondrial_genome\n")
        out.write("# section_name: 'Mitochondrial genome'\n")
        out.write(
            "# description: 'The mitochondrial genome of each sample, set apart from the nuclear "
            "genome and annotated by FunFlux. An automatic draft: check it by hand before you "
            "publish it. Genes: the protein genes; one that is not found is not always an error, as some "
            "fungi carry atp9 in the nucleus, and Saccharomyces and its close relatives have no nad "
            "genes. Code: the genetic code. Copies: per nuclear genome, from the read depth, a rough "
            "figure. To check: what to look at first in the files of the sample, which are, with a "
            "map, in 04.annotation/(sample)/mitochondrion/.'\n"
        )
        # Then that it is to be shown as a table, and the name (namespace) that the report shows
        # with each column in the window "Configure columns".
        out.write("# plot_type: 'table'\n")
        out.write("# pconfig: {namespace: 'Mitochondrial genome'}\n")
        # The table itself: the names of the columns, and the sample's row.
        out.write("\t".join(["Sample"] + MQC_COLUMNS) + "\n")
        out.write("\t".join([sample] + cells) + "\n")


# =============================================================================
# WRITING
# =============================================================================
# How main() writes the tables and the two text files. (mito_files.py writes the GenBank, GFF3
# and FASTA files, and write_mqc_row() above the row of the report.)

def write_table(path, columns, rows):
    """Write a tab-separated table with a header line.

    columns are the names of the columns in their order, such as GENES_COLUMNS, and rows a list
    of dictionaries, {column: value}, as gene_rows() and the other functions for the tables make
    them. Without a row, the table is its header line alone. A row that lacks a column stops the
    job with an error, so that its cells cannot slip into the wrong columns.
    Called by main() for each of the seven tables.
    """
    with open(path, "w", encoding="utf-8", newline="") as handle:
        # Python's csv module ends a line in the way of Windows unless it is told otherwise.
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row[column] for column in columns])


def write_text(path, text):
    """Write a text to a file as it is. Called by main() for the summary and the gene order."""
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


# =============================================================================
# THE COMMAND LINE
# =============================================================================
# The options that rule annotate_mitochondrion gives, and main(), which calls everything above
# in its order.

def build_parser():
    """The command-line options; rule annotate_mitochondrion gives all of them.

    THE FILES, at the top of this file, says what each file holds and where it comes from. In the
    code, the value of an option carries its name with _ in place of -, so --codon-usage is read
    as args.codon_usage. Called by main().
    """
    parser = argparse.ArgumentParser(description="Annotate the mitochondrial genome of one sample (FunFlux).")
    # The sample, its genome and the tables of the earlier steps.
    parser.add_argument("--sample", required=True, help="the sample name, for the messages and the files")
    parser.add_argument("--species", required=True, help="the species, for the GenBank and GFF3 files")
    parser.add_argument("--contigs", required=True, help="contigs_mitochondrial.fasta")
    parser.add_argument("--opening-table", required=True, help="mitochondrial_opening.tsv")
    parser.add_argument("--copies-table", required=True, help="mitochondrial_copies.tsv")
    # The two optional inputs may be given with nothing after them: the rule hands
    # each its path, or an empty value in the modes without that file, and Snakemake
    # writes an empty value as nothing at all. nargs="?" (zero or one value) with
    # const="" reads "--choice-table" alone as an empty value, "not given".
    parser.add_argument("--choice-table", nargs="?", const="", default="",
                        help="mitochondrial_choice.tsv (long-read modes); empty otherwise")
    parser.add_argument("--genetic-code-table", required=True, help="mitochondrial_genetic_code.tsv")
    parser.add_argument("--depth-table", nargs="?", const="", default="",
                        help="the samtools coverage table of the draft; empty in contigs mode")
    # The reference data of the searches.
    parser.add_argument("--proteins", required=True, help="the reference proteins (FASTA)")
    parser.add_argument("--rrna-models", required=True, help="the two rRNA models (Infernal)")
    parser.add_argument("--intron-models", required=True, help="Rfam's two intron models (Infernal)")
    parser.add_argument("--orf-families", required=True, help="the 15 Pfam families (HMMER)")
    parser.add_argument("--threads", type=int, default=1, help="threads for the tools")
    # The outputs: the summary, the seven tables and the gene order; then the files of
    # mito_files.py, the row of the report, and the folder for the tools' own files.
    for name in ("summary", "genes", "introns", "orfs", "trnas", "rrnas", "composition",
                 "codon-usage", "gene-order"):
        parser.add_argument(f"--{name}", required=True, help=f"the output: {name}")
    parser.add_argument("--genbank", required=True, help="the output: the genome and its genes, GenBank")
    parser.add_argument("--gff3", required=True, help="the output: the genes, GFF3")
    parser.add_argument("--proteins-fasta", required=True, help="the output: the proteins found, FASTA")
    parser.add_argument("--cds-fasta", required=True, help="the output: the coding sequences, FASTA")
    parser.add_argument("--mqc", required=True, help="the output: the sample's row of the MultiQC report")
    parser.add_argument("--tools-dir", required=True, help="the folder for the tools' own files")
    return parser


def main(argv=None):
    """Read the inputs, run the tools, write the tables, the files and the summary.

    Takes in:    argv, the command-line words (None means the real command line; the tests pass
                 their own).
    Does:        1. makes the output folders and reads the genome. Without a mitochondrial
                    contig, it writes tables with their header line only, files without a gene
                    and a summary that says why, and ends;
                 2. reads the tables of the earlier steps: the genetic code, which contigs are
                    circular and where they begin, and the read depths for the copy number;
                 3. writes the search sequences and runs the searches: the protein genes, the
                    tRNA genes, the rRNA genes and the ORFs;
                 4. works out the introns, places the ORFs in them, and gives each intron its
                    group and its contents;
                 5. writes the tables, the gene order, the GenBank, GFF3 and FASTA files, the
                    summary and the row of the report;
                 6. prints a NOTE line with the counts.
    Gives back:  the exit status: 0 when the files were written (also when a tool failed: see
                 WHEN SOMETHING FAILS at the top of this file), 1 when an input from an earlier
                 step could not be used (after one "[FunFlux] ERROR" line).
    """
    args = build_parser().parse_args(argv)
    # The sentences of the WARNING lines; each function that prints one adds it here (warn()).
    warnings = []
    try:
        # Make the folders of the outputs, where they do not exist yet.
        for path in (args.summary, args.genes, args.introns, args.orfs, args.trnas, args.rrnas,
                     args.composition, args.codon_usage, args.gene_order, args.genbank, args.gff3,
                     args.proteins_fasta, args.cds_fasta, args.mqc):
            folder = os.path.dirname(path)
            if folder:
                os.makedirs(folder, exist_ok=True)
        os.makedirs(args.tools_dir, exist_ok=True)

        # The mitochondrial contigs, as (name, sequence) pairs.
        records = read_fasta(args.contigs)
        if not records:
            # No mitochondrial contig: tables with their header line only, files without a
            # gene (so the number of the genetic code, 0 here, is not used), and a summary that
            # says why.
            for path, columns in ((args.genes, GENES_COLUMNS), (args.introns, INTRONS_COLUMNS),
                                  (args.orfs, ORFS_COLUMNS), (args.trnas, TRNAS_COLUMNS),
                                  (args.rrnas, RRNAS_COLUMNS), (args.composition, COMPOSITION_COLUMNS),
                                  (args.codon_usage, CODON_USAGE_COLUMNS)):
                write_table(path, columns, [])
            write_text(args.gene_order, gene_order_text([], {}, [], [], args.sample))
            mito_files.write_files(args, contigs=[], features=[], code_number=0, incomplete=False)
            write_text(args.summary, empty_summary(args.sample))
            write_mqc_row(args.mqc, args.sample, empty_report_cells())
            print(f"[FunFlux] NOTE annotate_mitochondrion {args.sample}: no mitochondrial contig, "
                  "so nothing was annotated.")
            return 0

        # The genetic code: code_info is the row of its table, for the summary; code translates
        # the genes and knows their start and stop codons.
        code_info = read_genetic_code(args.genetic_code_table)
        code = models_module.GeneticCode(code_info["number"])
        # The tables that tell which contigs are circular: the copy check (its columns circle and
        # flags) and, in the long-read modes, the choice between two assemblies (its column kept:
        # reassembly or cut); decide_topology() reads both. Then the opening table: its note says
        # where a circle begins and why, and opened is at_cox1 for one that begins before cox1.
        copies_rows = read_table_rows(args.copies_table, ["contig", "circle", "flags"])
        choice_rows = read_table_rows(args.choice_table, ["kept"]) if args.choice_table else []
        opening_rows = read_table_rows(args.opening_table, ["contig", "opened", "note"])
        beginnings = {row["contig"]: row["note"] for row in opening_rows}
        at_cox1 = {row["contig"] for row in opening_rows if row["opened"] == "at_cox1"}
        names = [name for name, _sequence in records]
        topology = decide_topology(names, copies_rows, choice_rows)
        # The copies of the mitochondrial genome per nuclear genome, from the read depths. It stays
        # None in contigs mode, which has no reads.
        copies = None
        if args.depth_table:
            # The mitochondrial contigs of the draft: those of the copy check's table
            # (the draft names), and the genome file's own names in case a name is
            # missing there.
            draft_names = {row["contig"] for row in copies_rows} | set(names)
            genome_length = sum(len(sequence) for _name, sequence in records)
            copies = copy_number(read_depths(args.depth_table), draft_names, genome_length)

        # The contigs and their search sequences (CIRCULAR CONTIGS, at the top of this file): a
        # circular contig gets a copy of its first EXTENSION bases behind it, or of all its bases
        # when it is shorter.
        contigs = []
        for name, sequence in records:
            circular, reason = topology[name]
            contig = Contig(name=name, sequence=sequence, circular=circular, topology_reason=reason)
            if circular:
                contig.search = sequence + sequence[:min(len(sequence), EXTENSION)]
                contig.beginning = beginnings.get(name, "")
                contig.opened_at_cox1 = name in at_cox1
            else:
                contig.search = sequence
            contigs.append(contig)
        contigs_by_name = {contig.name: contig for contig in contigs}
        write_search_fasta(contigs, os.path.join(args.tools_dir, "search.fasta"))

        # The copy check's flags that matter for reading the annotation. They describe
        # the cut contig. When the new assembly was kept instead (long-read modes), the
        # genome annotated is that assembly, which holds one copy (the choice checks
        # it), so the flags do not apply to it, although it carries the same name.
        copies_notes, copies_flags = [], []
        reassembly_kept = bool(choice_rows) and choice_rows[0].get("kept", "") == "reassembly"
        if not reassembly_kept:
            for row in copies_rows:
                flags = [flag for flag in row["flags"].split(",") if flag in NOT_ONE_COPY_FLAGS]
                if flags and row["contig"] in contigs_by_name:
                    # copies_flags holds each flag once, for the row of the report. copies_notes
                    # holds a sentence for each flagged contig, for the notes of the summary.
                    for flag in flags:
                        if flag not in copies_flags:
                            copies_flags.append(flag)
                    copies_notes.append(
                        f"The copy check flagged contig {row['contig']} ({', '.join(flags)}): its "
                        "tRNAs, rRNA matches and ORFs may be listed twice, while each protein gene "
                        "is listed once, at its best copy.")

        # The searches. Each one that fails leaves its part out (see run_tool), and
        # gives back False, kept in searched for the tables and the summary.
        search_fasta = os.path.join(args.tools_dir, "search.fasta")
        gene_models, genes_searched = find_protein_genes(contigs, args, code, args.tools_dir, warnings)
        trnas, trnas_searched = find_trnas(contigs, args, code, args.tools_dir, warnings)
        rrna_matches, rrnas_searched = run_cmsearch(
            "rrna", args.rrna_models, search_fasta, contigs, args, args.tools_dir, warnings,
            "The rRNA table keeps its header line only, and the introns table lacks the introns "
            "of the rRNA genes.", RRNA_SEARCH)
        rrnas = join_rrna_matches(rrna_matches, contigs)
        orfs, orfs_searched = find_orfs(contigs, args, code, args.tools_dir, warnings)

        # The introns: those of the protein genes found (weak matches left out:
        # they are probably not genes) and those of the rRNA genes. The ORFs can then
        # be placed in them. Last, each intron's group (searched within the genome and
        # on its own) and what it holds.
        introns = []
        for model in gene_models.values():
            if model.status != "weak_match":
                introns.extend(protein_gene_introns(model, contigs_by_name[model.contig], code))
        for rrna in rrnas:
            if rrna.status == "gene":
                introns.extend(rrna_introns(rrna))
        # The order matters: place_orfs() names and numbers the ORFs, and describe_introns() then
        # finds the ORFs of each intron by the name that place_orfs() gave as their location.
        place_orfs(orfs, introns, contigs_by_name)
        groups_searched = find_intron_groups(introns, contigs, contigs_by_name, args, args.tools_dir,
                                             warnings)
        describe_introns(introns, orfs, gene_models, contigs_by_name)
        # Which searches ran, for the summary, the composition and the report; and the names of the
        # gene searches that failed: all three for the gene order, and the two that find introns
        # for the places of the ORFs.
        searched = {"protein genes": genes_searched, "tRNA genes": trnas_searched,
                    "rRNA genes": rrnas_searched, "intron groups": groups_searched,
                    "ORFs": orfs_searched}
        not_searched = [kind for kind in ("protein genes", "rRNA genes", "tRNA genes") if not searched[kind]]
        genes_not_searched = [kind for kind in ("protein genes", "rRNA genes") if not searched[kind]]

        # The seven tables.
        write_table(args.genes, GENES_COLUMNS, gene_rows(gene_models, contigs_by_name, code, genes_searched))
        write_table(args.introns, INTRONS_COLUMNS,
                    intron_rows(introns, contigs_by_name, orfs_searched, genes_searched))
        write_table(args.orfs, ORFS_COLUMNS, orf_rows(orfs, contigs_by_name, genes_not_searched))
        write_table(args.trnas, TRNAS_COLUMNS, trna_rows(trnas, contigs_by_name))
        write_table(args.rrnas, RRNAS_COLUMNS, rrna_rows(rrnas, contigs_by_name, rrnas_searched))
        write_table(args.composition, COMPOSITION_COLUMNS,
                    composition_rows(contigs, gene_models, trnas, rrnas, introns, searched))
        write_table(args.codon_usage, CODON_USAGE_COLUMNS,
                    codon_usage_rows(gene_models, contigs_by_name, code))
        # The gene order, which also names the kinds of genes that were not searched for.
        write_text(args.gene_order, gene_order_text(contigs, gene_models, trnas, rrnas, args.sample,
                                                    not_searched))
        # The same genes in the formats of other programs. Every WARNING of this script means
        # that a search failed or left something out, so the files are then marked incomplete.
        # (A gene that was searched for and not found gives no WARNING.)
        features = file_features(contigs, gene_models, introns, orfs, trnas, rrnas, code,
                                 genes_not_searched)
        mito_files.write_files(args, contigs, features, code.number, incomplete=len(warnings) > 0)
        # The summary and the sample's row of the report.
        write_text(args.summary, summary_text(args.sample, contigs, code_info, copies, gene_models,
                                              introns, orfs, trnas, rrnas,
                                              copies_notes + file_notes(features), warnings, searched))
        write_mqc_row(args.mqc, args.sample,
                      report_cells(contigs, code, copies, gene_models, introns, trnas, rrnas,
                                   copies_flags, searched, warnings))
    except (InputError, OSError) as problem:
        # A table of an earlier step that cannot be used, or a file that cannot be read or written.
        # The rule copies the line to the console, and the exit status 1 makes the job fail.
        print(f"[FunFlux] ERROR annotate_mitochondrion {args.sample}: {problem}")
        return 1

    # One NOTE line with the counts; a search that failed is named as not searched.
    # The introns are those of the genes found, so with neither gene search run
    # there is no intron count to give.
    found = sum(1 for model in gene_models.values() if model.status != "weak_match")
    rrna_found = [rrna.gene for rrna in rrnas if rrna.status == "gene"]
    parts = [f"{found} of {len(models_module.CORE_GENES)} protein genes" if genes_searched
             else "protein genes not searched",
             f"{len(introns)} introns" if genes_searched or rrnas_searched else "introns not searched",
             f"{len(orfs)} ORFs with a domain" if orfs_searched else "ORFs not searched",
             f"{len(trnas)} tRNAs" if trnas_searched else "tRNAs not searched",
             f"rRNA genes: {word_list(rrna_found)}" if rrnas_searched else "rRNA genes not searched"]
    print(f"[FunFlux] NOTE annotate_mitochondrion {args.sample}: {', '.join(parts)} "
          f"(genetic code {code.number}; {os.path.dirname(args.summary)}).")
    return 0


# Run main() when this file is run as a script, but not when another script imports it, as
# mito_opening.py and the tests do. The exit status tells the rule whether it worked.
if __name__ == "__main__":
    sys.exit(main())

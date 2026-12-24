#!/usr/bin/env python3
"""Annotate the mitochondrial genome of one sample.

NEW in FunFlux 2.2.0; every mode with the contamination and mitochondrion
screen. Run by rule annotate_mitochondrion (15_mitochondria.smk), once per
sample, on the mitochondrial contigs that the screen set apart from the nuclear
genome (after the cut to one copy, in the long-read modes the choice of the new
assembly, and the opening of a circle at cox1). It finds the protein genes with
their exons and introns, the tRNA and rRNA genes, the group of each intron and the
ORFs of homing endonucleases and maturases, and writes seven tables, the gene
order, a summary and, with mito_files.py, the genes as GenBank, GFF3 and FASTA
files (thirteen files in all) into 04.annotation/{sample}/mitochondrion/, with the
sample's row of the MultiQC report. The tools' own outputs go to the tools/ folder
next to them.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# FunFlux sets the mitochondrial genome apart from the nuclear genome, so that
# funannotate never sees it: the nuclear gene predictors know neither the
# mitochondrial genetic code (code 4 in most fungi, where TGA means tryptophan)
# nor the group I and group II introns of mitochondrial genes. Until FunFlux
# 2.1.0 the mitochondrial genome was therefore delivered without any annotation.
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
#                   The ends of the rRNA genes are approximate. In 745 public genomes,
#                   one recorded rRNA gene was missed, the short rns of Rozella
#                   allomycis. Of the 1,294 genes that a record has once, 1,277 were
#                   found at the recorded place and strand, and 12 more there on the
#                   other strand. The other 5 lie elsewhere: the genome holds the gene
#                   twice, or the record gives the name to another stretch. Where the
#                   record holds a whole gene, 95 % of the starts and 92 % of the ends of
#                   rns, and 77 % of both of rnl, lay within 100 bp of the recorded ones.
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
#                   mitochondrial plasmids: 15 Pfam families, with Pfam's own
#                   gathering thresholds. Only the ORFs with such a domain are
#                   reported, with the intron that holds them, if any. An ORF in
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
#     of the mitochondrial reads: Flye closed it into a circle (its check 2);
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
#                              circle begins and why, for the summary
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
# The annotation only reports: nothing later in the workflow depends on it but the
# map of the genome (rule draw_mitochondrion_map). So a tool that fails gives a
# "[FunFlux] WARNING" line (in the log, on the console and in the summary) that
# names the tool and its log and says what is missing, and the job still ends
# normally, so the rest of the run goes on. What is missing is left out rather
# than shown as "none found":
#   * miniprot's base run, tRNAscan-SE, the rRNA search, getorf or hmmsearch:
#     the table that only that tool fills keeps its header line alone, and the
#     summary says "not searched" for that part;
#   * the intron search: the introns stay listed, with the group "not searched";
#   * miniprot's sensitive run: the mini-exons it would add are missing, so the
#     introns on either side of each are listed as one, and the later introns of
#     that gene get lower numbers.
# When a gene search failed, the introns of those genes are missing too, so the
# place of an ORF outside the introns found, and what an rRNA intron holds, are
# marked as not known for that reason. An ORF in such an intron is given whole,
# from stop codon to stop codon, and can begin before the intron. What is missing
# from the tables is missing from the GenBank, GFF3 and FASTA files too; the first
# two then say INCOMPLETE at their top, and rule draw_mitochondrion_map draws no map.
# A table from an earlier FunFlux step that cannot be read is a different matter (a
# fault of FunFlux itself, or a file changed by hand): the job stops with a
# "[FunFlux] ERROR" line.
#
# Every other message starts with "[FunFlux] NOTE"; the rule copies all these
# lines from the log to the console.
#
# =============================================================================
# DATA FLOW
# =============================================================================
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

from Bio.Data import CodonTable
from Bio.Data.IUPACData import protein_letters_1to3

# mito_files.py and mito_gene_models.py sit in the same folder as this script. Python
# puts the folder of the script it runs at the front of its search path, so these
# imports find them without any setting.
import mito_files
import mito_gene_models as models_module


# =============================================================================
# SETTINGS, WITH THE REASONS FOR THEIR VALUES
# =============================================================================

# How many bases of its start are copied after a circular contig (see the opening
# text, which also says how long the genes are).
EXTENSION = 50000

# The shortest stretch searched for protein domains: 240 bases between two stop
# codons, 80 codons. (Of a stretch that begins before its intron, the ORF table
# leaves out that part, so it can give fewer.) The homing endonucleases and
# maturases of fungal mitochondrial introns are longer (about 200 to 800 amino
# acids); a shorter limit would only add noise.
MIN_ORF_BP = 240

# A cmsearch match counts when its E-value is at most this: Infernal's own
# threshold for a significant ("included") match.
SIGNIFICANT_EVALUE = 0.01

# Two matches of one rRNA model on one strand belong to the same gene when the
# gap between them is at most this long (an intron of the rRNA gene). In the records
# of 745 public genomes, 6 of the 817 introns of rnl are longer, up to 10.2 kb; the part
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
# profile found all 90. It has a price: in the 349 rnl genes that both searches found, it
# matched 369 of the 442 recorded introns (the full search 235), but it also left 202 gaps
# that the records do not list as introns (the full search 95).
RRNA_SEARCH = ["--hmmonly"]

# On a linear contig, a tRNA gene this close to a contig end may go on beyond it.
# tRNAscan-SE still finds most tRNA genes that lack up to 8 bases at one end, and does
# not say so. In a test with 110 tRNA genes of public genomes, nearly all of these
# (1011 of 1012) ended within 5 bases of the contig's end.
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
# The protein genes, one row per gene: those found (status complete, partial or
# weak_match) and those not found (status not_found, the other columns empty).
#   start, end         the gene's first and last base on the contig's + strand
#                      (on a circular contig, end < start for a gene that crosses
#                      position 1)
#   exon_coordinates   the exons as start-end, in the order of the + strand
#   cds_length         the joined exons, in bases, stop codon included
#   protein_length     amino acids, without the stop
#   closest_reference  the species and the record of the reference protein that
#                      aligned best
#   identity_percent   the share of identical amino acids in the whole alignment
#   reference_aligned  the stretch of the reference that aligned to the exons of the
#                      model; exons that the clean-up dropped do not count (the status
#                      weak_match goes by the whole alignment)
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
#   location           the intron that holds its best protein domain, or "outside the
#                      introns"
#   note               that it can be read on from the exon before its intron, that the
#                      end of a linear contig may cut it, or that it crosses position 1;
#                      otherwise -
ORFS_COLUMNS = ["orf", "contig", "strand", "start", "end", "length_aa", "family", "pfam_domains",
                "location", "note"]
# The tRNA genes, one row per gene.
#   gene               trn + the amino acid's letter + the anticodon in RNA
#                      letters, the usual form for mitochondrial genomes:
#                      trnW(uca)
#   anticodon          as tRNAscan-SE writes it (DNA letters)
#   intron             start-end of an intron inside the tRNA, or -
TRNAS_COLUMNS = ["gene", "amino_acid", "anticodon", "contig", "strand", "start", "end", "length",
                 "intron", "score", "note"]
# The rRNA genes, one row per joined set of matches: status gene for the best
# set of each model, extra_match for another set of the same model elsewhere,
# not_found when the model matched nowhere.
RRNAS_COLUMNS = ["gene", "product", "status", "contig", "strand", "start", "end", "pieces",
                 "piece_coordinates", "score", "evalue", "model_positions", "note"]
# The base composition of the genome and its parts.
COMPOSITION_COLUMNS = ["part", "length", "gc_percent", "at_skew", "gc_skew"]
# The codon usage of the complete protein genes.
CODON_USAGE_COLUMNS = ["codon", "amino_acid", "count", "per_thousand", "rscu"]
# The sample's row of the table "Mitochondrial genome" in the MultiQC report: the summary in
# figures. The names are short, so that the whole table fits on a screen. NA: does not apply, or
# is not known (a search that failed, no read depth).
#   Circle, Begins at cox1   yes or no; "1 of 2" when the genome is in several contigs
#   Code               the number of the genetic code
#   Genes              the protein genes found
#   Copies             copies of the genome per nuclear genome, from the read depth
#   To check           what needs a look: genes not found or possibly cut, genes with a remark
#                      in the genes table, a copy left in the contig, searches that failed;
#                      otherwise "nothing"
MQC_COLUMNS = ["Contigs", "Length (bp)", "GC (%)", "Circle", "Begins at cox1", "Code",
               f"Genes (of {len(models_module.CORE_GENES)})", "Introns", f"rRNAs (of {len(RRNA_MODELS)})",
               "tRNAs", "Copies", "To check"]


class InputError(Exception):
    """A problem with an input file; main() turns it into a [FunFlux] ERROR line."""


# =============================================================================
# THE CONTIGS AND THEIR COORDINATES
# =============================================================================

@dataclass
class Contig:
    """One mitochondrial contig and the sequence the tools search."""
    name: str
    sequence: str             # the contig itself, upper case
    circular: bool
    topology_reason: str      # why it counts as circular or linear, for the summary
    search: str = ""          # the contig, or (circular) the contig + a copy of its start
    beginning: str = ""       # where a circle begins and why, for the summary
    opened_at_cox1: bool = False   # rule open_mitochondrion_at_cox1 let it begin before cox1

    @property
    def length(self):
        return len(self.sequence)


def read_fasta(path):
    """The records of a FASTA file as (name, sequence) pairs, in file order.

    The name is the first word of the header line, as every tool here uses it.
    Two records with the same name would be mixed up by the tools, so they stop
    the job.
    """
    records = []
    names = set()
    name = None
    parts = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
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
    if name is not None:
        records.append((name, "".join(parts).upper()))
    return records


def pieces_text(stretches, length):
    """Stretches of a search sequence written as the contig's own start-end pieces,
    joined with commas, in the order of the + strand of the search sequence."""
    pieces = []
    for start, end in stretches:
        pieces.extend(models_module.to_contig(start, end, length))
    return ",".join(f"{start}-{end}" for start, end in pieces)


def bases_shared(first, second, length):
    """How many bases two stretches of the same search sequence share, counted on
    the contig itself: a stretch in the copy counts at the place it copies."""
    shared = 0
    for a_start, a_end in models_module.to_contig(first[0], first[1], length):
        for b_start, b_end in models_module.to_contig(second[0], second[1], length):
            shared += max(0, min(a_end, b_end) - max(a_start, b_start) + 1)
    return shared


def is_inside(item, container, length):
    """True when at least INSIDE_SHARE of the stretch item lies within container."""
    item_length = item[1] - item[0] + 1
    return bases_shared(item, container, length) >= INSIDE_SHARE * item_length


def drop_copies(items, contigs):
    """Leave out what the copy at the end of a circular contig adds twice.

    items are objects with the attributes contig, strand, start and end, in
    search-sequence positions. Left out: an item that starts beyond its contig's
    end (it lies wholly in the copy, and repeats an item at the contig's start);
    and an item near the start of a circular contig that, moved by the contig's
    length, lies within an item that crosses position 1 on the same strand (it is
    a part of that item, cut short at position 1).
    """
    by_name = {contig.name: contig for contig in contigs}
    kept = [item for item in items if item.start <= by_name[item.contig].length]
    crossing = [item for item in kept
                if by_name[item.contig].circular and item.end > by_name[item.contig].length]
    result = []
    for item in kept:
        length = by_name[item.contig].length
        is_part = False
        for other in crossing:
            if other is item or other.contig != item.contig or other.strand != item.strand:
                continue
            if other.start <= item.start + length and item.end + length <= other.end:
                is_part = True
                break
        if not is_part:
            result.append(item)
    return result


# =============================================================================
# READING THE TABLES OF EARLIER STEPS
# =============================================================================

def read_table_rows(path, needed_columns):
    """The rows of a tab-separated table with a header line, as dictionaries.

    Stops with an InputError when a needed column is missing, or a row ends before
    it, as in a file cut short by a full disk (a table of an earlier step that this
    script cannot use).
    """
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        missing = [column for column in needed_columns if column not in columns]
        if missing:
            raise InputError(f"{path}: the column(s) {', '.join(missing)} are missing")
        rows = list(reader)
    for number, row in enumerate(rows, start=2):
        if any(row[column] is None for column in needed_columns):
            raise InputError(f"{path}: line {number} is cut short")
    return rows


def read_genetic_code(path):
    """The sample's genetic code from mitochondrial_genetic_code.tsv: a dictionary
    with the number (int), its name, its source and the organism it came from."""
    rows = read_table_rows(path, ["genetic_code", "code_name", "source", "organism"])
    if not rows:
        raise InputError(f"{path}: the table has no row")
    row = rows[0]
    text = row["genetic_code"].strip()
    if not text.isdigit() or int(text) not in CodonTable.unambiguous_dna_by_id:
        raise InputError(f"{path}: {text!r} is not the number of a genetic code")
    return {"number": int(text), "name": row["code_name"], "source": row["source"],
            "organism": row["organism"]}


# The copy check's flags that leave something in the contig other than one copy
# of the genome: its end then runs on into an extra copy, a reversed piece or a
# repeat of its start, not into its start, and the contig is treated as linear.
NOT_ONE_COPY_FLAGS = ("extra_copy_not_removed", "reversed_piece_not_removed", "end_overlap_not_removed")


def decide_topology(names, copies_rows, choice_rows):
    """For each contig name: (circular, the reason in words), from the copy check's
    rows and, in the long-read modes, the choice's row (see the opening text)."""
    if choice_rows and choice_rows[0].get("kept", "") == "reassembly":
        reason = ("circular: it is the new assembly of the mitochondrial reads, which Flye closed "
                  "into a circle")
        return {name: (True, reason) for name in names}
    copies = {row["contig"]: row for row in copies_rows}
    result = {}
    for name in names:
        row = copies.get(name)
        if row is None:
            result[name] = (False, "linear: the contig is not in the copy check's table")
            continue
        flags = [flag for flag in row["flags"].split(",") if flag]
        left_in = [flag for flag in flags if flag in NOT_ONE_COPY_FLAGS]
        circle = row["circle"]
        if left_in:
            result[name] = (False, "linear: the copy check left more than one copy of some of the "
                                   f"genome in it ({', '.join(left_in)})")
        elif circle == "closed_by_assembler":
            result[name] = (True, "circular: the assembler closed it into a circle")
        elif circle == "shown_by_repeat":
            result[name] = (True, "circular: its ends overlapped or repeated, and the copy check "
                                  "cut it to one copy")
        else:
            result[name] = (False, "linear: neither the assembler nor the sequence shows that it "
                                   "closes into a circle, so genes at its ends may be cut")
    return result


def read_depths(path):
    """{contig: (length, mean depth)} from samtools coverage's table (the columns
    rname, endpos and meandepth; the header line starts with "#")."""
    depths = {}
    columns = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            text = line.rstrip("\n")
            if not text.strip():
                continue
            if text.startswith("#"):
                columns = text[1:].split("\t")
                continue
            if columns is None or not {"rname", "endpos", "meandepth"} <= set(columns):
                raise InputError(f"{path}: expected samtools coverage's table, with the columns "
                                 "rname, endpos and meandepth")
            fields = dict(zip(columns, text.split("\t")))
            try:
                depths[fields["rname"]] = (int(fields["endpos"]), float(fields["meandepth"]))
            except (KeyError, ValueError):
                raise InputError(f"{path}: a line that cannot be read: {text}")
    return depths


def copy_number(depths, mito_names, genome_length):
    """The read depth of the mitochondrial genome against that of the nuclear
    genome: (copies per nuclear genome, mitochondrial depth, nuclear depth), or
    None when it cannot be worked out.

    depths holds the draft's contigs (the reads were aligned to the draft), so
    mito_names are the names of the mitochondrial contigs of the draft: those of
    the copy check's table, which keep their draft names. The mitochondrial depth
    is the number of sequenced bases that fell on them (mean depth times length,
    added up) divided by genome_length, the length of one copy of the genome (the
    mitochondrial genome file). Dividing by one copy, not by the contigs' own
    length, matters: a draft contig that holds the genome twice gets each read on
    one of its two copies, so its own mean depth is half the depth of the genome.
    The nuclear depth is the median of the other contigs of the draft, weighted by
    length: the depth at which half of their bases lie in shallower contigs, so
    that a few short contigs of contaminants or repeats hardly move it.
    """
    mito = [depths[name] for name in mito_names if name in depths]
    others = [value for name, value in depths.items() if name not in mito_names]
    if not mito or not others or genome_length <= 0:
        return None
    mito_depth = sum(length * depth for length, depth in mito) / genome_length
    total = sum(length for length, depth in others)
    running = 0
    nuclear_depth = 0.0
    for length, depth in sorted(others, key=lambda value: value[1]):
        running += length
        if running >= total / 2:
            nuclear_depth = depth
            break
    if nuclear_depth <= 0:
        return None
    return mito_depth / nuclear_depth, mito_depth, nuclear_depth


# =============================================================================
# RUNNING THE TOOLS
# =============================================================================

def warn(sample, text, warnings):
    """Print a [FunFlux] WARNING line and keep the sentence for the summary."""
    print(f"[FunFlux] WARNING annotate_mitochondrion {sample}: {text}")
    warnings.append(text)


def run_tool(label, command, tools_dir, sample, warnings, consequence, output_path=None, env=None):
    """Run one program; True when it ended without an error.

    The program's messages go to tools/<label>.log; its main output, when it
    writes it to the screen (miniprot), to output_path. When the program fails or
    cannot be started, a WARNING names it, its log and what is missing as a
    result (consequence), and False comes back: the caller then leaves that part
    of the tables empty.
    """
    log_path = os.path.join(tools_dir, label + ".log")
    status = None
    with open(log_path, "w", encoding="utf-8") as log:
        output = open(output_path, "w", encoding="utf-8") if output_path else log
        try:
            completed = subprocess.run(command, stdout=output, stderr=log, env=env)
            status = completed.returncode
        except OSError as problem:
            log.write(f"could not start {command[0]}: {problem}\n")
        finally:
            if output_path:
                output.close()
    if status == 0:
        return True
    reason = "could not be started" if status is None else f"failed (exit status {status})"
    warn(sample, f"{label} {reason}; its messages are in {log_path}. {consequence}", warnings)
    return False


def write_search_fasta(contigs, path):
    """Write each contig's search sequence, 80 bases per line."""
    with open(path, "w", encoding="utf-8") as out:
        for contig in contigs:
            out.write(f">{contig.name}\n")
            for i in range(0, len(contig.search), 80):
                out.write(contig.search[i:i + 80] + "\n")


def reference_lengths(path):
    """{protein name: length} of the reference proteins (miniprot's GFF3 gives the
    aligned stretch of each protein, not its length)."""
    lengths = {}
    name = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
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

    Runs miniprot twice on tools/search.fasta, with the splice-site file
    (tools/sites.spsc, deleted afterwards: it holds a few lines for every base),
    then builds and finishes the models. A failed base run gives no model and
    False (the protein genes were not searched); a failed sensitive run leaves
    the models without their mini-exons.
    """
    search_fasta = os.path.join(tools_dir, "search.fasta")
    sites = os.path.join(tools_dir, "sites.spsc")
    with open(sites, "w", encoding="utf-8") as out:
        for contig in contigs:
            out.writelines(models_module.splice_sites(contig.name, contig.search))
    lengths = reference_lengths(args.proteins)
    contig_lengths = {contig.name: contig.length for contig in contigs}
    searches = {contig.name: contig.search for contig in contigs}
    circular = {contig.name: contig.circular for contig in contigs}
    longest_intron = models_module.longest_intron_option(sum(contig_lengths.values()))

    built = {}
    for label, options in (("miniprot_base", models_module.BASE_RUN_OPTIONS),
                           ("miniprot_sensitive", models_module.SENSITIVE_RUN_OPTIONS)):
        gff = os.path.join(tools_dir, label + ".gff")
        command = ["miniprot", "-t", str(args.threads), "-T", str(code.number),
                   *options, *longest_intron,
                   f"--spsc={sites}", "--gff", search_fasta, args.proteins]
        if label == "miniprot_base":
            consequence = ("The genes and codon usage tables keep their header line only, and the "
                           "introns table lacks the introns of the protein genes.")
        else:
            consequence = "The protein genes lack the very short exons that only this run finds."
        if not run_tool(label, command, tools_dir, args.sample, warnings, consequence, output_path=gff):
            built[label] = None
            continue
        alignments = models_module.read_miniprot_gff(gff, lengths)
        chosen = models_module.choose_alignments(alignments, contig_lengths, lengths)
        built[label] = models_module.build_models(chosen, searches, code, contig_lengths)
    os.remove(sites)

    gene_models = built["miniprot_base"]
    if gene_models is None:
        return {}, False
    if built["miniprot_sensitive"] is not None:
        models_module.borrow_mini_exons(gene_models, built["miniprot_sensitive"], searches, code)
    models_module.finish_models(gene_models, searches, contig_lengths, circular, code)
    return gene_models, True


# =============================================================================
# tRNA GENES
# =============================================================================

@dataclass
class TRNA:
    """One tRNA gene as tRNAscan-SE reports it, in search-sequence positions."""
    contig: str
    strand: str
    start: int
    end: int
    amino_acid: str           # tRNAscan-SE's type: Trp, Leu, ... or Undet, Sup
    anticodon: str
    intron: tuple             # (start, end) of an intron inside the tRNA, or ()
    score: float
    note: str


def trnascan_code_lines(number):
    """The lines of tRNAscan-SE's genetic-code file for an NCBI code: one line per
    codon that the code reads differently from the standard code (codon, the
    amino acid in three letters and in one letter, or Stp and * for a stop).
    tRNAscan-SE uses them to name a tRNA after the amino acid its anticodon stands
    for. The standard code itself gives no line."""
    standard = CodonTable.unambiguous_dna_by_id[1]
    table = CodonTable.unambiguous_dna_by_id[number]
    lines = []
    for first in "TCAG":
        for second in "TCAG":
            for third in "TCAG":
                codon = first + second + third
                usual = standard.forward_table.get(codon, "*")
                here = table.forward_table.get(codon, "*")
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
    tRNAscan-SE failed)."""
    output = os.path.join(tools_dir, "trnascan.txt")
    structures = os.path.join(tools_dir, "trnascan.ss")
    command = ["tRNAscan-SE", "-O", "-Q", "-q", "--thread", str(args.threads),
               "-o", output, "-f", structures]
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
    # a folder of its own inside tools/ keeps them out of the computer's /tmp.
    temporary = os.path.join(tools_dir, "trnascan_tmp")
    os.makedirs(temporary, exist_ok=True)
    env = dict(os.environ, TMPDIR=temporary)
    done = run_tool("trnascan", command, tools_dir, args.sample, warnings,
                    "The tRNA table keeps its header line only.", env=env)
    shutil.rmtree(temporary, ignore_errors=True)
    if not done:
        return [], False
    return drop_copies(read_trnascan(output), contigs), True


def read_trnascan(path):
    """tRNAscan-SE's table: three header lines, then one line per tRNA with the
    columns name, number, begin, end, type, anticodon, intron begin, intron end,
    score and note (begin > end for a tRNA on the - strand)."""
    trnas = []
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    for line in lines[3:]:
        fields = [field.strip() for field in line.split("\t")]
        if len(fields) < 9 or not fields[2].isdigit():
            continue
        begin, end = int(fields[2]), int(fields[3])
        intron = ()
        if fields[6] != "0":
            intron = tuple(sorted((int(fields[6]), int(fields[7]))))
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
    three letters, sometimes with a mark: Ile2 (a second isoleucine tRNA), iMet
    or fMet (the initiator tRNA); the mark is dropped."""
    amino_acid = trna.amino_acid
    if amino_acid in ("iMet", "fMet"):
        amino_acid = "Met"
    amino_acid = amino_acid[:3]
    if amino_acid in protein_letters_1to3.values():
        return amino_acid
    return ""


def trna_name(trna):
    """trn + the amino acid's one-letter code + the anticodon in RNA letters:
    trnW(uca). A tRNA without a known amino acid (see trna_amino_acid) gets X."""
    three_to_one = {three: one for one, three in protein_letters_1to3.items()}
    letter = three_to_one.get(trna_amino_acid(trna), "X")
    anticodon = trna.anticodon.lower().replace("t", "u")
    return f"trn{letter}({anticodon})"


# =============================================================================
# cmsearch: rRNA GENES AND INTRON GROUPS
# =============================================================================

@dataclass
class Match:
    """One significant cmsearch match, in search-sequence positions."""
    contig: str
    model: str
    model_from: int
    model_to: int
    start: int
    end: int
    strand: str
    score: float
    evalue: float


def run_cmsearch(label, models_path, fasta_path, contigs, args, tools_dir, warnings, consequence,
                 options=()):
    """Run cmsearch with one model file on one FASTA file; give back the
    significant matches and whether cmsearch ran (an empty list and False when
    it failed). options: more options of cmsearch (RRNA_SEARCH for the rRNA genes).

    -Z gives the size of the search, in millions of bases of both strands, as the
    length of the contigs themselves (twice their total length): the E-values are
    then those of a search of the contigs, whatever else the file holds (the
    copies added to the circular contigs; for the intron search, the introns
    written out again). The same score then always gives the same E-value; a
    match can still score differently within the genome and in an intron on its
    own (see the opening text).
    """
    table = os.path.join(tools_dir, label + ".tbl")
    search_size = 2 * sum(contig.length for contig in contigs) / 1e6
    command = ["cmsearch", *options, "--cpu", str(args.threads), "-Z", f"{search_size:.6f}",
               "--tblout", table, "-o", os.devnull, models_path, fasta_path]
    if not run_tool(label, command, tools_dir, args.sample, warnings, consequence):
        return [], False
    return read_cmsearch_table(table), True


def read_cmsearch_table(path):
    """cmsearch's --tblout table: one line per match, columns separated by spaces
    (target, its accession, the model, its accession, the model type, model from,
    model to, sequence from, sequence to, strand, truncation, pass, GC, bias,
    score, E-value, ...). Only matches with E-value <= SIGNIFICANT_EVALUE."""
    matches = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            evalue = float(fields[15])
            if evalue > SIGNIFICANT_EVALUE:
                continue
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
    """One rRNA gene: the matches of one model joined, in search-sequence positions."""
    gene: str                 # rns or rnl
    contig: str
    strand: str
    pieces: list              # [(start, end)] along the + strand
    score: float              # the matches' scores added up
    evalue: float             # the best match's E-value
    model_from: int
    model_to: int
    status: str = "gene"      # gene, or extra_match for a second set of matches

    @property
    def start(self):
        return self.pieces[0][0]

    @property
    def end(self):
        return self.pieces[-1][1]


def join_rrna_matches(matches, contigs):
    """Join the matches of each rRNA model into genes: a list of RRNAGene.

    For each model, contig and strand, the matches are taken along the sequence,
    and a match joins the current set when it starts at most RRNA_MAX_GAP after
    the set's end. (The order of the matches along the model is not used: in about 3 of
    10 rnl genes, a match begins before the one in front of it on the model.) Within a
    set, matches less than RRNA_MIN_INTRON apart become one piece. The set with
    the highest total score is the gene; any other set of the same model that is
    not a repeat from the copy of a circular contig is listed as extra_match.
    """
    genes = []
    for model, (gene_name, _product) in RRNA_MODELS.items():
        sets = []
        for contig in contigs:
            for strand in ("+", "-"):
                these = sorted((match for match in matches
                                if match.model == model and match.contig == contig.name
                                and match.strand == strand), key=lambda match: match.start)
                current = []
                for match in these:
                    if current and match.start - max(m.end for m in current) - 1 > RRNA_MAX_GAP:
                        sets.append(current)
                        current = []
                    current.append(match)
                if current:
                    sets.append(current)
        candidates = []
        for members in sets:
            pieces = []
            for match in members:
                if pieces and match.start - pieces[-1][1] - 1 < RRNA_MIN_INTRON:
                    pieces[-1] = (pieces[-1][0], max(pieces[-1][1], match.end))
                else:
                    pieces.append((match.start, match.end))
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
    two stop codons; place_orfs() then sets its final start and end."""
    orf_id: str               # getorf's name: <contig>_<number>
    contig: str
    strand: str
    start: int
    end: int
    length_aa: int
    domains: dict = field(default_factory=dict)   # {Pfam family: best domain E-value}
    domain_place: tuple = (0, 0)    # first and last base of its best domain (lowest E-value)
    name: str = ""            # ORF1, ORF2, ... in the table
    location: str = ""        # the intron that holds it ("cob intron 3"), or empty
    has_stop: bool = True     # False when it runs off the end of a linear contig
    notes: list = field(default_factory=list)     # for the note column of the ORF table


def find_orfs(contigs, args, code, tools_dir, warnings):
    """The ORFs with a domain of the 15 Pfam families (getorf, then hmmsearch),
    and whether the search ran (an empty list and False when a tool failed)."""
    if code.number not in GETORF_CODES:
        warn(args.sample, f"getorf does not know genetic code {code.number}, so no ORF was "
                          "searched for; the ORF table keeps its header line only.", warnings)
        return [], False
    orfs_fasta = os.path.join(tools_dir, "orfs.faa")
    # -find 0: the translation of every stretch between two stop codons;
    # -circular N: the copy added to a circular contig already joins its ends;
    # -sformat1 pearson: read each header as a plain name. Without it, getorf reads
    # a name with | or : in it as a database reference and shortens it (contig|1
    # becomes EMBOSS_001, contig_1:1-500 becomes 1-500), and its ORFs could not be
    # placed on their contig.
    command = ["getorf", "-sequence", os.path.join(tools_dir, "search.fasta"), "-sformat1", "pearson",
               "-outseq", orfs_fasta, "-table", str(code.number), "-find", "0",
               "-minsize", str(MIN_ORF_BP), "-circular", "N", "-auto"]
    if not run_tool("getorf", command, tools_dir, args.sample, warnings,
                    "The ORF table keeps its header line only."):
        return [], False
    contig_lengths = {contig.name: contig.length for contig in contigs}
    orfs, unplaced = read_getorf(orfs_fasta, contig_lengths)
    if unplaced:
        warn(args.sample, f"{len(unplaced)} ORF(s) in {orfs_fasta} name no known contig (the first: "
                          f"{unplaced[0]}), so they were left out.", warnings)
    if not orfs:
        return [], True
    # hmmsearch's E-values grow with the number of sequences searched; -Z gives
    # the number of ORFs that start within their contig, so that the ORFs of the
    # copy added to a circular contig do not change them (see the opening text).
    in_contigs = sum(1 for orf in orfs if orf.start <= contig_lengths[orf.contig])
    domains_table = os.path.join(tools_dir, "orfs.domtbl")
    command = ["hmmsearch", "--cpu", str(args.threads), "--cut_ga", "-Z", str(max(1, in_contigs)),
               "--domtblout", domains_table, "-o", os.devnull, args.orf_families, orfs_fasta]
    if not run_tool("hmmsearch", command, tools_dir, args.sample, warnings,
                    "The ORF table keeps its header line only."):
        return [], False
    domains, best_places = read_domains(domains_table)
    with_domains = []
    for orf in orfs:
        if orf.orf_id in domains:
            orf.domains = domains[orf.orf_id]
            first, last = best_places[orf.orf_id]
            orf.domain_place = domain_bases(orf, first, last)
            with_domains.append(orf)
    return drop_copies(with_domains, contigs), True


# The place of an ORF in getorf's header line, right after its name: [from - to].
GETORF_PLACE = re.compile(r"\[(\d+) - (\d+)\]")


def read_getorf(path, contig_names):
    """getorf's protein FASTA: the ORFs, and the names of those that cannot be
    placed. Each header line reads
       ><contig>_<number> [<from> - <to>]
    with " (REVERSE SENSE)" added for an ORF on the - strand (then from > to).
    An ORF whose contig is not among contig_names, or whose header has no place,
    is not read; its name is listed instead."""
    orfs = []
    unplaced = []
    current = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                words = line[1:].split(None, 1)
                orf_id = words[0]
                rest = words[1] if len(words) > 1 else ""
                contig = orf_id.rsplit("_", 1)[0]
                place = GETORF_PLACE.match(rest)
                if place is None or contig not in contig_names:
                    unplaced.append(orf_id)
                    current = None
                    continue
                first, second = int(place.group(1)), int(place.group(2))
                current = ORF(orf_id=orf_id, contig=contig,
                              strand="-" if "(REVERSE SENSE)" in rest else "+",
                              start=min(first, second), end=max(first, second), length_aa=0)
                orfs.append(current)
            elif current is not None:
                current.length_aa += len(line.rstrip("*"))
    return orfs, unplaced


def domain_bases(orf, first, last):
    """The first and last base of a protein domain that covers the amino acids first to
    last of an ORF as getorf gives it. An ORF on the - strand is read from its end."""
    if orf.strand == "+":
        return orf.start + 3 * (first - 1), orf.start + 3 * last - 1
    return orf.end - 3 * last + 1, orf.end - 3 * (first - 1)


def read_domains(path):
    """hmmsearch's --domtblout table, as two dictionaries: the families of each ORF,
    {ORF: {family: best domain E-value}}, and the place of its best domain of all,
    {ORF: (first amino acid, last amino acid)}. The columns used are the ORF (1), the
    family (4), the domain's independent E-value (13) and its place on the ORF (18 and
    19); with --cut_ga only domains above Pfam's own threshold are in the table."""
    domains = {}
    best_places = {}
    lowest_evalues = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            orf_id, family, evalue = fields[0], fields[3], float(fields[12])
            families = domains.setdefault(orf_id, {})
            if family not in families or evalue < families[family]:
                families[family] = evalue
            if orf_id not in lowest_evalues or evalue < lowest_evalues[orf_id]:
                lowest_evalues[orf_id] = evalue
                best_places[orf_id] = (int(fields[17]), int(fields[18]))
    return domains, best_places


def family_label(families):
    """One readable name for an ORF from the Pfam families of its domains (the
    first rule that applies; workflow/data/mitochondrion/README.md lists the
    families)."""
    if any(family.startswith("LAGLIDADG") for family in families):
        return "LAGLIDADG endonuclease"
    if "GIY-YIG" in families:
        return "GIY-YIG endonuclease"
    if families & {"RVT_1", "RVT_N", "Intron_maturas2", "GIIM"}:
        return "reverse transcriptase or maturase"
    if families & {"HNH", "HNH_3"}:
        return "HNH endonuclease"
    if "Hom_end" in families:
        return "homing endonuclease"
    if families & {"NUMOD1", "NUMOD3"}:
        return "endonuclease DNA-binding domain (NUMOD)"
    if "DNA_pol_B_2" in families:
        return "DNA polymerase (plasmid type)"
    if "RNA_pol" in families:
        return "RNA polymerase (plasmid type)"
    return ", ".join(sorted(families))


def place_orfs(orfs, introns, contigs_by_name):
    """Give each ORF its intron and its final start and end, then number the ORFs.

    getorf gives the whole stretch between two stop codons. For an ORF in an intron,
    that stretch often begins in the exon before the intron, or even before the gene,
    when none of the codons there is a stop in this reading frame. The endonuclease or
    maturase itself is the part inside the intron, so the ORF is reported from there on.
    (In the records of 11 public genomes, 149 of the 167 genes in introns of
    protein genes begin inside the intron too.) Every ORF then gets the stop codon that
    ends it, so that its end is given in the same way as the end of a protein gene.
    """
    for orf in orfs:
        contig = contigs_by_name[orf.contig]
        intron = intron_of_orf(orf, introns, contig.length)
        if intron is not None:
            orf.location = intron.name
            start_inside_intron(orf, intron, contig.length)
        # Fewer than 3 bases of a linear contig lie before the first codon of the ORF: no stop
        # codon fits there, so the end of the contig may have cut off the first part of the ORF.
        bases_left = orf.start - 1 if orf.strand == "+" else contig.length - orf.end
        if not contig.circular and bases_left < 3:
            orf.notes.append("may be cut by the contig end: no stop codon before it")
        add_stop_codon(orf, contig)
        if orf.end > contig.length:
            orf.notes.append("crosses position 1 of the circular contig")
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
    """
    best = None
    best_shared = 0
    for intron in introns:
        if (intron.contig, intron.strand) != (orf.contig, orf.strand):
            continue
        place = (intron.start, intron.end)
        if not is_inside(orf.domain_place, place, contig_length):
            continue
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
    intron ORFs of the same genomes, there was no ATG or it lay inside or after the
    protein domain, so that starting there would cut the domain. The start codon
    therefore counts as not known, and the whole part inside the intron is kept.

    The note is for an ORF in the reading frame of the exon before the intron, with no
    stop codon between them. Its protein can be made in one piece with the exon, without
    a start codon of its own, as found for a maturase of Saccharomyces cerevisiae
    (Lazowska et al. 1980, Cell 22: 333).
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
    if bases_before == 0 or bases_before > orf.end - orf.start:
        return
    codons_to_skip = (bases_before + 2) // 3           # rounded up: whole codons only
    if orf.strand == "+":
        orf.start += 3 * codons_to_skip
    else:
        orf.end -= 3 * codons_to_skip
    if intron.phase is None:                           # the exon's reading frame is not known
        return
    # Read on past its end, the exon would first complete its unfinished codon with 1 or 2
    # bases of the intron (none when it ends with a whole codon). When its next codon then
    # begins at the same base as the first codon of the ORF, both are in the same frame.
    orf_offset = 3 * codons_to_skip - bases_before     # bases of the intron before that codon
    exon_offset = (3 - intron.phase) % 3
    if orf_offset == exon_offset:
        orf.notes.append("in frame with the exon before the intron, no stop codon between them")


def add_stop_codon(orf, contig):
    """Extend an ORF by the stop codon that ends it, and work out its length. getorf's
    stretch stops right before that codon. Only an ORF that runs off a linear contig has
    none: it then stays as it is, and a note says so."""
    if orf.strand == "+":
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
    orf.length_aa = (orf.end - orf.start + 1) // 3
    if orf.has_stop:
        orf.length_aa -= 1
    else:
        orf.notes.append("cut by the contig end: no stop codon at its end")


# =============================================================================
# THE GENES TABLE
# =============================================================================

def gene_checks(model, contig_length):
    """What was changed or found on a protein gene, in phrases: the check column of the
    genes table, and the gene's note in the GenBank and GFF3 files."""
    checks = list(model.flags)
    if model.end > contig_length:
        checks.append("crosses position 1 of the circular contig")
    return checks


def gene_rows(gene_models, contigs_by_name, code, searched=True):
    """One row per protein gene: the models, by contig and position, then the
    genes not found. No row at all when the search did not run (searched False:
    miniprot failed), so that no gene is reported as not found."""
    rows = []
    if not searched:
        return rows
    found = sorted(gene_models.values(), key=lambda model: (model.contig, model.start))
    for model in found:
        contig = contigs_by_name[model.contig]
        coding = models_module.coding_sequence(contig.search, model.exons, model.strand)
        protein = code.translate(coding)
        checks = gene_checks(model, contig.length)
        reference_aligned = (f"{model.reference_from}-{model.reference_to} of {model.reference_length} aa "
                             f"({100 * model.coverage:.0f} %)")
        rows.append({
            "gene": model.gene,
            "product": models_module.PRODUCTS[model.gene],
            "status": model.status,
            "contig": model.contig,
            "strand": model.strand,
            "start": models_module.contig_position(model.start, contig.length),
            "end": models_module.contig_position(model.end, contig.length),
            "exons": len(model.exons),
            "introns": len(model.exons) - 1,
            "exon_coordinates": pieces_text(model.exons, contig.length),
            "cds_length": len(coding),
            "protein_length": len(protein.rstrip("*")),
            "start_codon": coding[:3],
            "stop_codon": coding[-3:],
            "closest_reference": models_module.reference_species(model.reference),
            "reference_record": models_module.reference_record(model.reference),
            "identity_percent": f"{100 * model.identity:.1f}",
            "reference_aligned": reference_aligned,
            "check": "; ".join(checks) if checks else "ok",
        })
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

@dataclass
class Intron:
    """One intron, in search-sequence positions, with what it holds."""
    gene: str
    number: int
    contig: str
    strand: str
    start: int
    end: int
    position: str             # "after codon 143", or the rRNA pieces it lies between
    borders_fit: str
    phase: int = None         # how many bases of an unfinished codon the exon before it
                              # ends with (0, 1 or 2); None when the reading frame is not
                              # known, and for an intron of an rRNA gene
    note: str = ""
    group: str = "unknown"
    evidence: str = "-"
    contents: list = field(default_factory=list)

    @property
    def name(self):
        """The intron's name in the tables, such as "cob intron 3"."""
        return f"{self.gene} intron {self.number}"


def protein_gene_introns(model, contig, code):
    """The introns of one protein gene model, in the gene's own order (from its
    start), each with the codon it follows. The coding bases before an intron,
    divided by 3, give the codon number; the rest of the division says how far the
    intron falls into the next codon."""
    in_order = model.exons if model.strand == "+" else list(reversed(model.exons))
    coding = models_module.coding_sequence(contig.search, model.exons, model.strand)
    protein = code.translate(coding)
    introns = []
    coding_before = 0
    for number, (exon, next_exon) in enumerate(zip(in_order, in_order[1:]), start=1):
        coding_before += exon[1] - exon[0] + 1
        if model.strand == "+":
            start, end = exon[1] + 1, next_exon[0] - 1
        else:
            start, end = next_exon[1] + 1, exon[0] - 1
        codon, phase = coding_before // 3, coding_before % 3
        position = f"after codon {codon}"
        if phase:
            position += f" (+{phase})"
        rules = models_module.splice_rules_fitted(contig.search, model.strand, start, end)
        if len(rules) == 2:
            borders_fit = "both rules"
        elif rules:
            borders_fit = f"{rules[0]} rule"
        else:
            borders_fit = "neither rule: check by hand"
        note = ""
        if model.gene == QOI_GENE and codon == QOI_CODON and phase == 0:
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
    """The gaps between the pieces of one rRNA gene, in the gene's own order."""
    in_order = rrna.pieces if rrna.strand == "+" else list(reversed(rrna.pieces))
    introns = []
    for number, (piece, next_piece) in enumerate(zip(in_order, in_order[1:]), start=1):
        if rrna.strand == "+":
            start, end = piece[1] + 1, next_piece[0] - 1
        else:
            start, end = next_piece[1] + 1, piece[0] - 1
        introns.append(Intron(gene=rrna.gene, number=number, contig=rrna.contig, strand=rrna.strand,
                              start=start, end=end,
                              position=f"between pieces {number} and {number + 1}",
                              borders_fit="-",
                              note="borders approximate: the gap between two pieces of the rRNA "
                                   "gene that cmsearch found"))
    return introns


def find_intron_groups(introns, contigs, contigs_by_name, args, tools_dir, warnings):
    """Search for Rfam's two intron models and give each intron its group
    (assign_intron_groups). Gives back whether the search ran: True also when
    there is no intron, and so nothing to search.

    tools/introns.fasta holds the search sequences, as search.fasta does, and
    then each intron as a record of its own, read on its gene's strand (the
    strand it is spliced on), named intron1, intron2, ... in the order of the
    list. One cmsearch run searches all of them, on both strands. The opening
    text says why each intron is searched twice: within the search sequence and
    as a record of its own.
    """
    if not introns:
        return True
    # A contig could in principle be called intron1, which would mix up its matches
    # with those of the first intron: the records of the introns get a name that no
    # contig name starts with.
    prefix = "intron"
    while any(name.startswith(prefix) for name in contigs_by_name):
        prefix = "_" + prefix
    # The file starts as a copy of search.fasta; the introns are added after it.
    intron_records = {}
    fasta = os.path.join(tools_dir, "introns.fasta")
    shutil.copyfile(os.path.join(tools_dir, "search.fasta"), fasta)
    with open(fasta, "a", encoding="utf-8") as out:
        for number, intron in enumerate(introns, start=1):
            record = f"{prefix}{number}"
            intron_records[record] = intron
            sequence = strand_sequence(contigs_by_name[intron.contig], intron.start, intron.end,
                                       intron.strand)
            out.write(f">{record} {intron.gene} intron {intron.number}\n")
            for i in range(0, len(sequence), 80):
                out.write(sequence[i:i + 80] + "\n")
    matches, ran = run_cmsearch("introns", args.intron_models, fasta, contigs, args, tools_dir, warnings,
                                "The group of every intron reads 'not searched'.")
    if not ran:
        for intron in introns:
            intron.group = "not searched"
        return False
    assign_intron_groups(intron_records, matches, contigs_by_name)
    return True


def assign_intron_groups(intron_records, matches, contigs_by_name):
    """Give each intron the group of its best significant match (the lowest
    E-value) to one of Rfam's intron models, from either part of the search:
      * in the intron's own record (intron_records gives the intron of each
        record name), on the record's + strand, which is the gene's strand;
      * in the search sequence of its contig, on the intron's strand, with at
        least INSIDE_SHARE of the match within the intron (is_inside counts a
        match in the copy of a circular contig's start at the place it copies).
    Both parts come from one cmsearch run with one -Z, so their E-values can be
    compared. An intron without such a match keeps the group unknown."""
    for record, intron in intron_records.items():
        length = contigs_by_name[intron.contig].length
        best = None
        for match in matches:
            if match.model not in INTRON_MODELS:
                continue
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
        group, accession = INTRON_MODELS[best.model]
        intron.group = group
        intron.evidence = f"Rfam {accession} ({group} intron), E = {best.evalue:.1e}"


def describe_introns(introns, orfs, gene_models, contigs_by_name):
    """Fill in what each intron holds: the ORFs that place_orfs() placed in it, all
    on its own strand (an intron's own ORFs are read in its sense), and the protein
    genes lying mostly inside it, on either strand (one on the other strand is
    marked so)."""
    for intron in introns:
        length = contigs_by_name[intron.contig].length
        span = (intron.start, intron.end)
        for orf in orfs:
            if orf.location == intron.name:
                intron.contents.append(f"{orf.name} ({family_label(set(orf.domains))}, "
                                       f"{orf.length_aa} aa)")
        for model in gene_models.values():
            if model.status == "weak_match" or model.contig != intron.contig or model.gene == intron.gene:
                continue
            if is_inside((model.start, model.end), span, length):
                if model.strand == intron.strand:
                    intron.contents.append(f"the {model.gene} gene")
                else:
                    intron.contents.append(f"the {model.gene} gene (on the other strand)")


def intron_rows(introns, contigs_by_name, orfs_searched=True, genes_searched=True):
    """The rows of the introns table, by contig and position. When the ORF
    search did not run, the contents say so, rather than "none found". They also
    say so when the protein-gene search did not run: the introns then listed are
    those of the rRNA genes, and a protein gene inside one of them could not be
    found."""
    rows = []
    for intron in sorted(introns, key=lambda item: (item.contig, item.start)):
        length = contigs_by_name[intron.contig].length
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
            "length": intron.end - intron.start + 1,
            "position_in_gene": intron.position,
            "group": intron.group,
            "group_evidence": intron.evidence,
            "borders_fit": intron.borders_fit,
            "contents": "; ".join(contents) if contents else "none found",
            "note": intron.note or "-",
        })
    return rows


# =============================================================================
# THE ORF, tRNA AND rRNA TABLES
# =============================================================================

def orf_place(orf, genes_not_searched):
    """Where an ORF lies, in words, for the ORF table and the files. genes_not_searched
    names the kinds of genes whose search failed ("protein genes", "rRNA genes"): their
    introns are missing, so an ORF in none of the introns found may still lie in one of
    them, and its place says so."""
    if orf.location:
        return orf.location
    if genes_not_searched:
        return f"not in an intron found ({word_list(genes_not_searched)} not searched)"
    return "outside the introns of the genes found"


def orf_rows(orfs, contigs_by_name, genes_not_searched=()):
    """The rows of the ORF table (the ORFs are already named and placed)."""
    rows = []
    for orf in orfs:
        length = contigs_by_name[orf.contig].length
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
            "location": orf_place(orf, genes_not_searched),
            "note": "; ".join(orf.notes) if orf.notes else "-",
        })
    return rows


def trna_notes(trna, contig_length):
    """What to know about a tRNA gene, for the tRNA table and the files."""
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
    """The rows of the tRNA table, by contig and position."""
    rows = []
    for trna in sorted(trnas, key=lambda item: (item.contig, item.start)):
        length = contigs_by_name[trna.contig].length
        notes = trna_notes(trna, length)
        intron = "-"
        if trna.intron:
            intron = pieces_text([trna.intron], length)
        rows.append({
            "gene": trna_name(trna),
            "amino_acid": trna.amino_acid,
            "anticodon": trna.anticodon,
            "contig": trna.contig,
            "strand": trna.strand,
            "start": models_module.contig_position(trna.start, length),
            "end": models_module.contig_position(trna.end, length),
            "length": trna.end - trna.start + 1,
            "intron": intron,
            "score": f"{trna.score:.1f}",
            "note": "; ".join(notes) if notes else "-",
        })
    return rows


def rrna_rows(rrnas, contigs_by_name, searched=True):
    """The rows of the rRNA table: each set of matches, then a not_found row for a
    model that matched nowhere. No row at all when the search did not run
    (searched False: cmsearch failed)."""
    rows = []
    if not searched:
        return rows
    for rrna in sorted(rrnas, key=lambda item: (item.gene != "rns", item.status != "gene", item.start)):
        length = contigs_by_name[rrna.contig].length
        # How many ends lay close to the recorded ones in the tests (see the opening text).
        share = "9 of 10" if rrna.gene == "rns" else "3 of 4"
        notes = [f"ends approximate (in the tests, {share} lay within 100 bp of the recorded ones)"]
        if rrna.status == "extra_match":
            notes.insert(0, f"another match to the {rrna.gene} model, apart from the main one: a "
                            "second copy, a piece, or a false match; check by hand")
        if len(rrna.pieces) > 1:
            notes.append(f"{len(rrna.pieces)} pieces: the gaps between them are listed as introns")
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
            "score": f"{rrna.score:.1f}",
            "evalue": f"{rrna.evalue:.1e}",
            "model_positions": f"{rrna.model_from}-{rrna.model_to}",
            "note": "; ".join(notes),
        })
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

def composition(sequence):
    """(length, GC %, AT skew, GC skew) of a sequence. AT skew = (A - T) / (A + T)
    and GC skew = (G - C) / (G + C) (Perna and Kocher 1995): above 0, the strand
    read holds more A than T (more G than C)."""
    counts = Counter(sequence)
    a, t, g, c = counts["A"], counts["T"], counts["G"], counts["C"]
    gc_percent = 100 * (g + c) / max(1, a + t + g + c)
    at_skew = (a - t) / max(1, a + t)
    gc_skew = (g - c) / max(1, g + c)
    return len(sequence), gc_percent, at_skew, gc_skew


def strand_sequence(contig, start, end, strand):
    """The bases start..end of a search sequence, read on the given strand."""
    text = contig.search[start - 1:end]
    if strand == "-":
        return models_module.reverse_complement(text)
    return text


def composition_rows(contigs, gene_models, trnas, rrnas, introns, searched):
    """The base composition of the whole genome and of its parts.

    The whole genome and the stretch between the genes are read on the + strand of
    the contigs; each gene, exon and intron on its own strand, as it is
    transcribed. An intron that holds another gene (rps3 inside the rnl intron,
    for example) is counted in both parts. searched says which searches ran: a
    part whose search failed is left out rather than shown as empty, and so is
    the stretch between the genes, which would then hold the genes not found.
    """
    by_name = {contig.name: contig for contig in contigs}
    parts = {"protein-coding exons": [], "introns": [], "rRNA genes": [], "tRNA genes": []}
    covered = {contig.name: bytearray(contig.length) for contig in contigs}

    def note_covered(contig_name, start, end):
        length = by_name[contig_name].length
        for piece_start, piece_end in models_module.to_contig(start, end, length):
            covered[contig_name][piece_start - 1:piece_end] = b"\x01" * (piece_end - piece_start + 1)

    for model in gene_models.values():
        if model.status == "weak_match":
            continue
        contig = by_name[model.contig]
        parts["protein-coding exons"].append(models_module.coding_sequence(contig.search, model.exons,
                                                                           model.strand))
        for start, end in model.exons:
            note_covered(model.contig, start, end)
    for intron in introns:
        contig = by_name[intron.contig]
        parts["introns"].append(strand_sequence(contig, intron.start, intron.end, intron.strand))
        note_covered(intron.contig, intron.start, intron.end)
    for rrna in rrnas:
        if rrna.status != "gene":
            continue
        contig = by_name[rrna.contig]
        for start, end in rrna.pieces:
            parts["rRNA genes"].append(strand_sequence(contig, start, end, rrna.strand))
            note_covered(rrna.contig, start, end)
    for trna in trnas:
        contig = by_name[trna.contig]
        parts["tRNA genes"].append(strand_sequence(contig, trna.start, trna.end, trna.strand))
        note_covered(trna.contig, trna.start, trna.end)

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
    whole = "".join(contig.sequence for contig in contigs)
    between = []
    for contig in contigs:
        marks = covered[contig.name]
        between.append("".join(base for base, mark in zip(contig.sequence, marks) if not mark))
    sections = [("whole genome", whole)]
    for label, sequences in parts.items():
        sections.append((label, "".join(sequences)))
    sections.append(("between the genes", "".join(between)))
    if len(contigs) > 1:
        for contig in contigs:
            sections.append((f"contig {contig.name}", contig.sequence))
    for label, sequence in sections:
        if label in left_out:
            continue
        length, gc_percent, at_skew, gc_skew = composition(sequence)
        rows.append({"part": label, "length": length, "gc_percent": f"{gc_percent:.2f}",
                     "at_skew": f"{at_skew:.3f}", "gc_skew": f"{gc_skew:.3f}"})
    return rows


def codon_usage_rows(gene_models, contigs_by_name, code):
    """How often each codon is used in the complete protein genes.

    Counted: every codon between the start codon and the stop codon of the genes
    with status complete and no stop codon inside (the start codon is left out,
    because an alternative start codon such as TTG is read as methionine there;
    the stop codons are counted on their own). RSCU, the relative synonymous
    codon usage (Sharp, Tuohy and Mosurski 1986), is the count divided by the
    count expected if every codon of the amino acid were used equally: 1 means no
    preference, above 1 a preferred codon. No row at all when no codon was
    counted (no complete protein gene, or the protein genes were not searched):
    64 rows of zeros would say nothing.
    """
    sense = Counter()
    stops = Counter()
    for model in gene_models.values():
        if model.status != "complete" or any("stop codon inside" in flag for flag in model.flags):
            continue
        coding = models_module.coding_sequence(contigs_by_name[model.contig].search, model.exons,
                                               model.strand)
        if len(coding) % 3 != 0 or coding[-3:] not in code.stops:
            continue
        for i in range(3, len(coding) - 3, 3):
            codon = coding[i:i + 3]
            if set(codon) <= set("ACGT"):
                sense[codon] += 1
        stops[coding[-3:]] += 1
    if not sense and not stops:
        return []
    table = CodonTable.unambiguous_dna_by_id[code.number]
    synonyms = {}
    for codon, amino_acid in table.forward_table.items():
        synonyms.setdefault(protein_letters_1to3[amino_acid], []).append(codon)
    synonyms["Stop"] = list(table.stop_codons)
    total = sum(sense.values())
    rows = []
    for amino_acid in sorted(synonyms):
        family = sorted(synonyms[amino_acid])
        counts = stops if amino_acid == "Stop" else sense
        family_total = sum(counts[codon] for codon in family)
        for codon in family:
            expected = family_total / len(family)
            rscu = counts[codon] / expected if expected else 0.0
            per_thousand = 1000 * counts[codon] / total if total and amino_acid != "Stop" else 0.0
            rows.append({"codon": codon, "amino_acid": amino_acid, "count": counts[codon],
                         "per_thousand": f"{per_thousand:.1f}" if amino_acid != "Stop" else "-",
                         "rscu": f"{rscu:.2f}"})
    return rows


def gene_order_text(contigs, gene_models, trnas, rrnas, sample, not_searched=()):
    """The gene order, one line per contig.

    On a circular contig that holds cox1 the order starts at cox1 and follows the
    strand cox1 lies on, so that genomes opened at different places, or assembled
    on the other strand, give the same line; elsewhere it runs from the contig's
    start along its + strand. A minus sign marks a gene on the other strand.
    not_searched names the kinds of genes whose search failed; a line at the top
    says they are missing for that reason.
    """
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
        for model in gene_models.values():
            if model.contig == contig.name and model.status != "weak_match":
                features.append((models_module.contig_position(model.start, contig.length),
                                 models_module.contig_position(model.end, contig.length),
                                 model.gene, model.strand))
        for rrna in rrnas:
            if rrna.contig == contig.name and rrna.status == "gene":
                features.append((models_module.contig_position(rrna.start, contig.length),
                                 models_module.contig_position(rrna.end, contig.length),
                                 rrna.gene, rrna.strand))
        for trna in trnas:
            if trna.contig == contig.name:
                features.append((models_module.contig_position(trna.start, contig.length),
                                 models_module.contig_position(trna.end, contig.length),
                                 trna_name(trna), trna.strand))
        # Along the + strand, by first base.
        features.sort()
        read_strand = "+"
        description = "from the contig's start"
        names = [name for _start, _end, name, _strand in features]
        if contig.circular and "cox1" in names:
            if features[names.index("cox1")][3] == "-":
                # Read the circle on the - strand. A gene's first base on that strand
                # is its last base on the + strand, so the genes are taken by their
                # last base, highest first. (Reversing the order of the first bases
                # would not do: a gene that lies inside another one, such as rps3
                # inside the intron of rnl, would come out on the wrong side of it.)
                features.sort(key=lambda feature: (-feature[1], feature[2]))
                read_strand = "-"
            names = [name for _start, _end, name, _strand in features]
            cox1 = names.index("cox1")
            features = features[cox1:] + features[:cox1]
            description = "from cox1, on the strand of cox1"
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
# gene. The functions below turn each gene, ORF and intron into one. Their notes are the
# remarks of the tables (for an rRNA gene in short), so that a person who opens only the
# GenBank file sees them too.

def file_features(contigs, gene_models, introns, orfs, trnas, rrnas, code, genes_not_searched):
    """All genes, ORFs and introns as Features, by contig and position.

    They are the genes that the summary counts. Weak matches, which are probably not genes,
    stay in the tables, and so do extra rRNA matches; the rRNA gene then gets a note, because
    such a match can be a piece of it that lies on another contig. The introns shorter than
    MIN_INTRON stay in the tables too: most likely they are gaps that a frameshift left in a
    gene, which the check column names. The other introns keep their numbers, so a number can
    be missing in the files.
    """
    by_name = {contig.name: contig for contig in contigs}
    features = []
    for model in gene_models.values():
        if model.status != "weak_match":
            features.append(protein_gene_feature(model, by_name[model.contig], code))
    for orf in orfs:
        features.append(orf_feature(orf, by_name[orf.contig], code, genes_not_searched))
    genes_with_extra_match = {rrna.gene for rrna in rrnas if rrna.status == "extra_match"}
    for rrna in rrnas:
        if rrna.status == "gene":
            feature = rrna_feature(rrna, by_name[rrna.contig])
            if rrna.gene in genes_with_extra_match:
                feature.notes.append(f"another match to the {rrna.gene} model lies elsewhere (see the "
                                     "rRNA table): a piece of this gene, a second copy or a false match")
            features.append(feature)
    in_table_order = sorted(trnas, key=lambda trna: (trna.contig, trna.start))
    for number, trna in enumerate(in_table_order, start=1):
        features.append(trna_feature(trna, number, by_name[trna.contig]))
    for intron in introns:
        if intron.end - intron.start + 1 >= models_module.MIN_INTRON:
            features.append(intron_feature(intron, by_name[intron.contig]))
    # In the order of the contigs, then by first base; of two that begin at the same base,
    # the longer one first (an intron before the ORF that fills it).
    contig_number = {contig.name: number for number, contig in enumerate(contigs)}
    features.sort(key=lambda feature: (contig_number[feature.contig], feature.start, -feature.end))
    return features


def protein_gene_feature(model, contig, code):
    """A protein gene. Without a protein, its last note says why there is none."""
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
    """An ORF. Its name is its number (ORF1), its product the family of its protein domain.
    getorf gives it from stop codon to stop codon, so its start codon is not known;
    start_inside_intron() says why the first ATG is not taken for it."""
    coding = strand_sequence(contig, orf.start, orf.end, orf.strand)
    place = orf_place(orf, genes_not_searched)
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
    """An rRNA gene. On a linear contig, a gene that reaches within EDGE bases of a contig
    end may go on beyond it, so that end counts as not known."""
    low_known = contig.circular or rrna.start > models_module.EDGE
    high_known = contig.circular or rrna.end <= contig.length - models_module.EDGE
    notes = ["ends approximate"]
    if rrna.end > contig.length:
        notes.append("crosses position 1 of the circular contig")
    return mito_files.Feature(
        kind="rRNA gene", gene=rrna.gene, gene_id=f"mito_{rrna.gene}", contig=contig.name,
        contig_length=contig.length, strand=rrna.strand, pieces=rrna.pieces, tool="cmsearch",
        product=RRNA_PRODUCTS[rrna.gene], notes=notes,
        start_known=low_known if rrna.strand == "+" else high_known,
        end_known=high_known if rrna.strand == "+" else low_known)


def trna_feature(trna, number, contig):
    """A tRNA gene. Several can have the same name, such as trnM(cau), so its ID is a number
    instead: that of its row in the tRNA table. On a linear contig, an end within TRNA_EDGE
    bases of the contig's end counts as not known."""
    low_known = contig.circular or trna.start > TRNA_EDGE
    high_known = contig.circular or trna.end <= contig.length - TRNA_EDGE
    pieces = [(trna.start, trna.end)]
    if trna.intron:
        intron_start, intron_end = trna.intron
        pieces = [(trna.start, intron_start - 1), (intron_end + 1, trna.end)]
    amino_acid = trna_amino_acid(trna) or "Xxx"        # Xxx stands for an unknown amino acid
    return mito_files.Feature(
        kind="tRNA gene", gene=trna_name(trna), gene_id=f"mito_tRNA{number}", contig=contig.name,
        contig_length=contig.length, strand=trna.strand, pieces=pieces, tool="tRNAscan-SE",
        product=f"tRNA-{amino_acid}", notes=trna_notes(trna, contig.length),
        start_known=low_known if trna.strand == "+" else high_known,
        end_known=high_known if trna.strand == "+" else low_known)


def intron_feature(intron, contig):
    """An intron: its group, its place in the gene, and what the introns table says about
    its borders."""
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

def word_list(words):
    """'a', 'a and b', 'a, b and c'."""
    words = list(words)
    if not words:
        return "none"
    if len(words) == 1:
        return words[0]
    return ", ".join(words[:-1]) + " and " + words[-1]


def file_notes(features):
    """Sentences for the summary's notes, about the genes that the GenBank and GFF3 files
    write in a way that needs a word."""
    genes = [feature for feature in features if feature.kind != "intron"]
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


def summary_text(sample, contigs, code, copies, gene_models, introns, orfs, trnas, rrnas,
                 more_notes, warnings, searched):
    """The summary: a few paragraphs of plain sentences. searched says which
    searches ran; a search that failed is reported as "not searched", not as a
    search that found nothing. more_notes are sentences for the notes at the end."""
    lines = [f"Mitochondrial genome of {sample}: automatic annotation by FunFlux.",
             "This is a draft, made by comparison with the genes of other fungi: check it by hand "
             "before you publish it or submit it to a database.", ""]
    total = sum(contig.length for contig in contigs)
    gc_percent = composition("".join(contig.sequence for contig in contigs))[1]
    word = "contig" if len(contigs) == 1 else "contigs"
    lines.append(f"Genome: {len(contigs)} {word}, {total} bp in total, GC {gc_percent:.1f} %.")
    for contig in contigs:
        lines.append(f"  {contig.name} ({contig.length} bp): {contig.topology_reason}.")
        if contig.beginning:
            lines.append(f"    Its beginning: {contig.beginning}.")
    if copies is None:
        lines.append("Copy number: not worked out (no read depth for this sample, or the "
                     "mitochondrial contig is missing from the depth table).")
    else:
        ratio, mito_depth, nuclear_depth = copies
        lines.append(f"Copy number: about {ratio:.0f} copies per nuclear genome (read depth "
                     f"{mito_depth:.0f}x on the mitochondrial genome, against {nuclear_depth:.0f}x, "
                     "the median of the other contigs of the draft). A rough figure: the library "
                     "preparation and, for long reads, the selection of long fragments change it.")
    lines.append(f"Genetic code: {code['number']} ({code['name']}), source: {code['source']}"
                 + (f" ({code['organism']})." if code["organism"] else "."))
    lines.append("")

    found = [model for model in gene_models.values() if model.status != "weak_match"]
    if not searched["protein genes"]:
        lines.append("Protein genes: not searched (miniprot failed; see Warnings).")
    else:
        found_names = [gene for gene in models_module.CORE_GENES
                       if gene in gene_models and gene_models[gene].status != "weak_match"]
        missing = [gene for gene in models_module.CORE_GENES if gene not in found_names]
        lines.append(f"Protein genes: {len(found)} of the {len(models_module.CORE_GENES)} looked for "
                     f"({word_list(found_names)}).")
        if missing:
            lines.append(f"  Not found: {word_list(missing)}. {MISSING_GENES_NOTE}")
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

    protein_introns = [intron for intron in introns if intron.gene in models_module.PRODUCTS]
    rrna_intron_list = [intron for intron in introns if intron.gene not in models_module.PRODUCTS]
    hosts = sorted({intron.gene for intron in protein_introns},
                   key=lambda gene: models_module.CORE_GENES.index(gene))
    if searched["protein genes"]:
        protein_text = (f"{len(protein_introns)} in {len(hosts)} protein genes"
                        + (f" ({word_list(hosts)})" if hosts else ""))
    else:
        protein_text = "none listed in the protein genes (not searched)"
    if searched["rRNA genes"]:
        rrna_intron_text = f"{len(rrna_intron_list)} in the rRNA genes (borders approximate)"
    else:
        rrna_intron_text = "none listed in the rRNA genes (not searched)"
    # The groups, when there is at least one intron to give a group to.
    if not introns:
        group_text = ""
    elif searched["intron groups"]:
        groups = Counter(intron.group for intron in introns)
        group_text = (f" Group I: {groups['group I']}; group II: {groups['group II']}; unknown: "
                      f"{groups['unknown']} (no Rfam match inside them).")
    else:
        group_text = " Their groups: not searched (cmsearch failed; see Warnings)."
    lines.append(f"Introns: {protein_text}, and {rrna_intron_text}.{group_text}")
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
        family_text = word_list(f"{count} {label}" for label, count in families.most_common())
        lines.append(f"ORFs with a homing-endonuclease, maturase or polymerase domain: {len(orfs)} "
                     f"({family_text}); {inside_text}.")
    else:
        lines.append("ORFs with a homing-endonuclease, maturase or polymerase domain: none found.")

    if searched["tRNA genes"]:
        amino_acids = sorted({trna_amino_acid(trna) for trna in trnas} - {""})
        standard = sorted(set(protein_letters_1to3.values()))
        lacking = [amino_acid for amino_acid in standard if amino_acid not in amino_acids]
        lines.append(f"tRNA genes: {len(trnas)}, for {len(amino_acids)} of the 20 amino acids"
                     + (f" (none for {word_list(lacking)})." if lacking else "."))
    else:
        lines.append("tRNA genes: not searched (tRNAscan-SE failed; see Warnings).")
    rrna_found = [rrna.gene for rrna in rrnas if rrna.status == "gene"]
    rrna_missing = [gene for gene, _product in RRNA_MODELS.values() if gene not in rrna_found]
    if searched["rRNA genes"]:
        rrna_text = f"rRNA genes: {word_list(rrna_found)} found" if rrna_found else "rRNA genes: none found"
        if rrna_missing and rrna_found:
            rrna_text += f"; not found: {word_list(rrna_missing)}"
        lines.append(rrna_text + ". Their ends are approximate.")
    else:
        lines.append("rRNA genes: not searched (cmsearch failed; see Warnings).")
    extra = [rrna.gene for rrna in rrnas if rrna.status == "extra_match"]
    if extra:
        lines.append(f"  Extra matches to an rRNA model elsewhere: {word_list(extra)} (status "
                     "extra_match in the rRNA table).")

    notes = [intron for intron in introns if intron.note and intron.gene == QOI_GENE]
    if notes or more_notes:
        lines.append("")
        lines.append("Notes:")
        for intron in notes:
            lines.append(f"  {intron.gene} intron {intron.number} ({intron.position}): {intron.note}.")
        for note in more_notes:
            lines.append(f"  {note}")
    if warnings:
        lines.append("")
        lines.append("Warnings:")
        for text in warnings:
            lines.append(f"  {text}")
        lines.append("  What is missing from the tables is missing from the GenBank, GFF3 and FASTA files too, "
                     "and no map is drawn.")
    return "\n".join(lines) + "\n"


def empty_summary(sample):
    """The summary when there is no mitochondrial contig."""
    return (f"Mitochondrial genome of {sample}: no mitochondrial contig was set apart from the "
            "assembly (none was confirmed by the screen, or parameters.mitochondria.mode is off or "
            "report), so there was nothing to annotate. The tables hold their header line "
            "only, the GenBank, GFF3 and FASTA files hold no gene, and there is no map.\n")


# =============================================================================
# THE ROW OF THE REPORT
# =============================================================================

def yes_or_share(count, total):
    """yes or no for a genome in one contig, "1 of 2" for one in several, NA without any."""
    if total == 0:
        return "NA"
    if total == 1:
        return "yes" if count == 1 else "no"
    return f"{count} of {total}"


def report_cells(contigs, code, copies, gene_models, introns, trnas, rrnas, copy_flags, searched):
    """The cells of the sample's row in the MultiQC report, in the order of MQC_COLUMNS.

    Takes in:  what main() has worked out for the tables and the summary. copy_flags: the
               flags of the copy check that apply to this genome (a copy left in it).
    Does:      counts what the summary counts, with the same rules: a weak match is not a
               gene, and a search that failed gives NA, not 0. What a person should look at
               goes into the last cell, so that the samples of a batch that need a look can be
               found without opening their files.
    Used by:   main(), which hands the cells to write_mqc_row().
    """
    circles = [contig for contig in contigs if contig.circular]
    at_cox1 = [contig for contig in circles if contig.opened_at_cox1]
    sequence = "".join(contig.sequence for contig in contigs)
    found = {gene: model for gene, model in gene_models.items() if model.status != "weak_match"}
    rrna_found = [rrna.gene for rrna in rrnas if rrna.status == "gene"]
    genes_searched, rrnas_searched = searched["protein genes"], searched["rRNA genes"]

    to_check = []
    if genes_searched:
        missing = [gene for gene in models_module.CORE_GENES if gene not in found]
        cut = [gene for gene in found if found[gene].status == "partial"]
        # The column check of the genes table repeats the status partial, so a gene that is
        # only cut is named once, above.
        remarks = [gene for gene in found if found[gene].flags and gene not in cut]
        if missing:
            to_check.append(f"not found: {', '.join(missing)}")
        if cut:
            to_check.append(f"possibly cut by a contig end: {', '.join(cut)}")
        if remarks:
            to_check.append(f"remark in the genes table: {', '.join(remarks)}")
    if rrnas_searched:
        missing = [gene for gene in RRNA_PRODUCTS if gene not in rrna_found]
        if missing:
            to_check.append(f"not found: {', '.join(missing)}")
    if copy_flags:
        to_check.append(f"copy check: {', '.join(copy_flags)}")
    for kind in searched:
        if not searched[kind]:
            to_check.append(f"{kind} not searched")

    return [
        str(len(contigs)),
        str(len(sequence)),
        f"{composition(sequence)[1]:.1f}",
        yes_or_share(len(circles), len(contigs)),
        yes_or_share(len(at_cox1), len(circles)),
        str(code.number),
        str(len(found)) if genes_searched else "NA",
        str(len(introns)) if genes_searched and rrnas_searched else "NA",
        str(len(rrna_found)) if rrnas_searched else "NA",
        str(len(trnas)) if searched["tRNA genes"] else "NA",
        "NA" if copies is None else f"{copies[0]:.0f}",
        "; ".join(to_check) or "nothing",
    ]


def empty_report_cells():
    """The cells of a sample without a mitochondrial contig: no contig, 0 bases, and why."""
    reason = "no mitochondrial contig was set apart (see the summary)"
    return ["0", "0"] + ["NA"] * (len(MQC_COLUMNS) - 3) + [reason]


def write_mqc_row(path, sample, cells):
    """Write the sample's row of the report, behind the header lines that make MultiQC take the
    file as a table of its own ("custom content").

    The rows of all samples merge into one table, because their files share the id below and
    the row names (the sample names) differ. The description stands between single quotes, so
    it must not hold one itself.
    Used by:   main(). Rule multiqc (90_report.smk) lists the file among its inputs.
    """
    with open(path, "w", encoding="utf-8") as out:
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
        out.write("# plot_type: 'table'\n")
        out.write("# pconfig: {namespace: 'Mitochondrial genome'}\n")
        out.write("\t".join(["Sample"] + MQC_COLUMNS) + "\n")
        out.write("\t".join([sample] + cells) + "\n")


# =============================================================================
# WRITING
# =============================================================================

def write_table(path, columns, rows):
    """Write a tab-separated table with a header line."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row[column] for column in columns])


def write_text(path, text):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def build_parser():
    """The command-line options; rule annotate_mitochondrion gives all of them."""
    parser = argparse.ArgumentParser(description="Annotate the mitochondrial genome of one sample (FunFlux).")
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
    parser.add_argument("--proteins", required=True, help="the reference proteins (FASTA)")
    parser.add_argument("--rrna-models", required=True, help="the two rRNA models (Infernal)")
    parser.add_argument("--intron-models", required=True, help="Rfam's two intron models (Infernal)")
    parser.add_argument("--orf-families", required=True, help="the 15 Pfam families (HMMER)")
    parser.add_argument("--threads", type=int, default=1, help="threads for the tools")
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

    Takes in:  argv, the command-line words (None means the real command line; the
               tests pass their own).
    Gives back the exit status: 0 when the files were written (also when a tool
    failed: see the opening text), 1 when an input from an earlier step could not
    be used (after one "[FunFlux] ERROR" line).
    """
    args = build_parser().parse_args(argv)
    warnings = []
    try:
        for path in (args.summary, args.genes, args.introns, args.orfs, args.trnas, args.rrnas,
                     args.composition, args.codon_usage, args.gene_order, args.genbank, args.gff3,
                     args.proteins_fasta, args.cds_fasta, args.mqc):
            folder = os.path.dirname(path)
            if folder:
                os.makedirs(folder, exist_ok=True)
        os.makedirs(args.tools_dir, exist_ok=True)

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

        code_info = read_genetic_code(args.genetic_code_table)
        code = models_module.GeneticCode(code_info["number"])
        copies_rows = read_table_rows(args.copies_table, ["contig", "circle", "flags"])
        choice_rows = read_table_rows(args.choice_table, ["kept"]) if args.choice_table else []
        opening_rows = read_table_rows(args.opening_table, ["contig", "opened", "note"])
        beginnings = {row["contig"]: row["note"] for row in opening_rows}
        at_cox1 = {row["contig"] for row in opening_rows if row["opened"] == "at_cox1"}
        names = [name for name, _sequence in records]
        topology = decide_topology(names, copies_rows, choice_rows)
        copies = None
        if args.depth_table:
            # The mitochondrial contigs of the draft: those of the copy check's table
            # (the draft names), and the genome file's own names in case a name is
            # missing there.
            draft_names = {row["contig"] for row in copies_rows} | set(names)
            genome_length = sum(len(sequence) for _name, sequence in records)
            copies = copy_number(read_depths(args.depth_table), draft_names, genome_length)

        # The contigs and their search sequences (see the opening text).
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
                    copies_flags.extend(flag for flag in flags if flag not in copies_flags)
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
        place_orfs(orfs, introns, contigs_by_name)
        groups_searched = find_intron_groups(introns, contigs, contigs_by_name, args, args.tools_dir,
                                             warnings)
        describe_introns(introns, orfs, gene_models, contigs_by_name)
        searched = {"protein genes": genes_searched, "tRNA genes": trnas_searched,
                    "rRNA genes": rrnas_searched, "intron groups": groups_searched,
                    "ORFs": orfs_searched}
        not_searched = [kind for kind in ("protein genes", "rRNA genes", "tRNA genes") if not searched[kind]]
        genes_not_searched = [kind for kind in ("protein genes", "rRNA genes") if not searched[kind]]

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
        write_text(args.gene_order, gene_order_text(contigs, gene_models, trnas, rrnas, args.sample,
                                                    not_searched))
        # The same genes in the formats of other programs. Every WARNING of this script means
        # that a search failed or left something out, so the files are then marked incomplete.
        # (A gene that was searched for and not found gives no WARNING.)
        features = file_features(contigs, gene_models, introns, orfs, trnas, rrnas, code,
                                 genes_not_searched)
        mito_files.write_files(args, contigs, features, code.number, incomplete=len(warnings) > 0)
        write_text(args.summary, summary_text(args.sample, contigs, code_info, copies, gene_models,
                                              introns, orfs, trnas, rrnas,
                                              copies_notes + file_notes(features), warnings, searched))
        write_mqc_row(args.mqc, args.sample,
                      report_cells(contigs, code, copies, gene_models, introns, trnas, rrnas,
                                   copies_flags, searched))
    except (InputError, OSError) as problem:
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


if __name__ == "__main__":
    sys.exit(main())

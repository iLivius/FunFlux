#!/usr/bin/env python3
"""Choose the mitochondrial genome: the cut contig(s) or the new assembly.

NEW in FunFlux 2.2.0; longread and hybrid mode only. The mitochondrial reads have been
assembled again on their own (the new assembly). The script reads the cut's
one-copy file and table (rule cut_mitochondria_to_one_copy), the new assembly of
the mitochondrial reads (Flye, then Medaka and/or Polypolish where they run),
Flye's table of contigs, the reads Flye assembled, and three BLAST tables: the new
assembly against itself and against the cut file, and the cut file against itself
(which tells contigs that are pieces of the genome from contigs that are versions of
it). It keeps the new assembly when it is one circular copy of the same genome and has
the length of the one copy the cut found (within about 1 %); otherwise it keeps the cut
file unchanged. It writes what it kept (contigs_mitochondrial_chosen.fasta) and a table
of one row: what was kept, and why. Rule open_mitochondrion_at_cox1 then makes the
mitochondrial genome file from it.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# The cut (mito_copies.py) can only work with the contig that the assembler of
# the whole genome made. It repairs the clear cases (an extra copy, repeated
# ends, a reversed piece at one end) and flags the rest. It cannot join a circle
# that the assembler left in two pieces, fill in a part of the circle that is
# missing, or say which copy is right where two copies differ and the nuclear
# genome gives no answer.
#
# In the long-read modes the reads of the mitochondrion are at hand, so up to
# five rules assemble them again, on their own, as a second opinion: they take
# the reads whose main alignment lies on a confirmed mitochondrial contig, keep
# the best of them up to about 100 times the genome length (Filtlong), assemble
# them with Flye, and polish the result as the whole genome is polished (Medaka
# for ONT reads where it is on, Polypolish in hybrid mode). On a small circle with
# even read depth, Flye usually closes the genome into one circular contig, and
# says so in its table of contigs. This script decides which of the two results
# becomes the mitochondrial genome file.
#
# =============================================================================
# HOW THE CHOICE IS MADE
# =============================================================================
# The new assembly is kept when all five checks pass. They are made in this
# order, and the first one that fails gives the reason in the table:
#   1. one contig: Flye did not leave the genome in pieces;
#   2. a circle: Flye marked the contig as closed (column circ. = Y in its
#      table of contigs, assembly_info.txt);
#   3. one copy: the copy check of mito_copies.py, run on the contig's BLAST
#      comparison with itself, finds no extra copy, no overlapping ends and no
#      reversed piece;
#   4. the same genome: at least MINIMUM_MATCH_COVER % of its bases lie in BLAST
#      matches of at least MINIMUM_MATCH_IDENTITY % identity to the cut file;
#   5. the same length: it is as long as one copy of the genome the cut found
#      (the copy_length column of mitochondrial_copies.tsv, added up over the
#      cut's contigs, since the genome may be in more than one, but leaving out
#      a contig that is another version of a longer one: see "pieces or
#      versions" below), give or take 1 % (at least 100 bp): the tolerance that
#      mito_copies.py uses when it decides that two matches are shifted by the
#      same copy length.
# When a check fails, the cut file is kept exactly as it is.
#
# Checks 4 and 5 compare the new assembly with the cut, not with a reference.
# The cut comes from contigs that the screen confirmed as mitochondrial from
# their BLAST matches, so a new assembly that matches it is the same genome; and
# two assemblies of the same reads should agree almost base for base, so a real
# difference between them means that one of the two is wrong somewhere. A new
# assembly that passes checks 1 to 3 (one clean circle) but fails 4 or 5 is
# therefore flagged, because the script cannot tell which of the two is right:
# the word reassembly_differs in the table's flags column, a sentence in its
# note column, and a "[FunFlux] WARNING" line in the log and on the console. The
# other reasons (no new assembly, several contigs, no circle, not one copy) are
# ordinary outcomes of an assembly from a few hundred reads, and they give a
# "[FunFlux] NOTE" line only; the cut file was checked, and flagged where needed,
# by mito_copies.py.
#
# =============================================================================
# WHEN THE CUT HOLDS MORE THAN ONE CONTIG: PIECES OR VERSIONS
# =============================================================================
# Two mitochondrial contigs can be two pieces of one genome (Flye's whole-genome
# assembly of the public B05.10 reads left the circle as 79,494 + 2,842 bp), or
# two versions of the same genome (an assembler can give the same circle twice,
# the second time with a few differences). Pieces must be added up to give one
# copy. Versions must not: one copy would come out about twice the genome's
# length, check 5 would fail on a new assembly that is right, and the flag would
# wrongly say that one of the two assemblies is wrong.
#
# The script tells them apart with the cut file's BLAST comparison with itself
# (all its contigs against all), going from the longest contig to the shortest.
# The longest is always counted: nothing was counted before it. Each next contig
# is a version, and left out of one copy, when at least MINIMUM_MATCH_COVER % of
# its bases lie in matches of at least MINIMUM_MATCH_IDENTITY % identity to the
# contigs counted before it: the same test as check 4. Otherwise it is counted.
# Pieces of one genome share only short stretches (a repeat, or the bases where
# they meet), so each of them is counted.
#
# Only whole contigs are left out, never parts of one. Two pieces that share a
# real repeat of the genome (the same stretch at two places of the circle, one
# in each piece) would otherwise lose the repeat once from one copy, and a new
# assembly that wrongly holds the repeat only once would then pass check 5. One
# rare case is therefore not fully recognised: two versions that are both in
# pieces, broken at different places. A piece of one version can then overlap a
# counted piece of the other without lying within it, so both count, and the
# stretch they share is in one copy twice. When that stretch is longer than
# check 5 allows, check 5 fails and the cut is kept, flagged.
#
# When the new assembly is kept, it is written under the name of the cut's
# longest contig, with the words "reassembled_from_reads" after the name in its
# header line: later steps and tables refer to the mitochondrial contigs by the
# names of the draft assembly, and the header shows that the sequence is not the
# draft contig's.
#
# =============================================================================
# THE FILES
# =============================================================================
# Rule choose_mitochondrion (rules/shared/15_mitochondria.smk) makes the three BLAST
# tables and then runs this script. All files are in 02.assembly/<sample>/mitochondria/:
#   in  --cut           contigs_mitochondrial_cut.fasta, the cut's one-copy file, and
#   in  --copies-table  mitochondrial_copies.tsv, its table (both from rule
#                       cut_mitochondria_to_one_copy)
#   in  --reassembly    the new assembly: reassembly/flye/assembly.fasta or, where it was
#                       polished, reassembly/medaka/consensus.fasta or
#                       reassembly/polypolish/polished.fasta
#   in  --flye-info     reassembly/flye/assembly_info.txt, Flye's table of its contigs
#                       (rule assemble_mitochondrion)
#   in  --reads         reassembly/reads_for_assembly.fastq, the reads Flye assembled
#                       (rule subsample_mitochondrial_reads)
#   in  --self-hits     reassembly/self_hits.tsv, BLAST: the new assembly against itself
#   in  --cut-hits      reassembly/hits_against_cut.tsv, BLAST: the new assembly against
#                       the cut file
#   in  --hits-between-cut-contigs
#                       reassembly/hits_between_cut_contigs.tsv, BLAST: the cut file
#                       against itself
#   out --fasta         contigs_mitochondrial_chosen.fasta: the new assembly, or the cut
#                       file; mito_opening.py reads it next
#   out --table         mitochondrial_choice.tsv, one row per sample
# The three BLAST tables have the nine columns of mito_copies.py, in this order:
#   qseqid sseqid qstart qend sstart send length pident qlen
#
# Only the Python standard library is used, plus mito_copies.py next to this
# script.

import argparse
import csv
import shutil
import sys
from dataclasses import dataclass

# mito_copies.py sits in the same folder as this script. Python puts the folder
# of the script it runs at the front of its search path (sys.path), so this
# import finds it without any setting. Used from it: read_fasta, read_blast_rows,
# read_self_hits, examine_contig (the copy check), union_length, write_fasta,
# make_parent_folder and the two shift-tolerance settings.
import mito_copies


# ── Settings, with the reasons for their values ──────────────────────────────

# Check 4. Two assemblies of the same reads differ only by the assemblers' and
# polishers' errors: the copies of one genome inside the public test contigs
# were 99.947 to 100 % identical (see MINIMUM_CUT_IDENTITY in mito_copies.py).
# A BLAST match of 99 % identity or more is therefore the same sequence. 99 % of
# the bases must lie in such matches, which leaves room for a cut that misses a
# few hundred bases of its circle, and for the odd short stretch where BLAST
# ends its alignment early.
# find_versions() uses the same two limits to tell a version of the genome from a
# piece of it. The tolerance of check 5 is set in mito_copies.py (length_tolerance()
# below takes it from there).
MINIMUM_MATCH_IDENTITY = 99.0
MINIMUM_MATCH_COVER = 99.0

# The columns of the table this script writes, mitochondrial_choice.tsv, in their
# order. The table has one row per sample; table_row() fills it and write_table()
# writes it. mito_opening.py and mito_annotation.py look up the column "kept" by its
# name, so a change of that name must be made there as well.
TABLE_COLUMNS = [
    "sample",               # the sample name
    "kept",                 # reassembly (the new assembly) or cut (the cut file, unchanged)
    "reason",               # why, in one word (the list is in reason_sentence())
    "cut_contigs",          # how many contigs the cut file holds
    "cut_length",           # their total length, in bp
    "one_copy_length",      # one copy of the genome by the cut: its copy_length column, added up
                            # over the contigs that are not versions of a longer one
    "version_contigs",      # the cut's contigs left out of one_copy_length as versions, or empty
    "reads_used",           # how many reads Flye assembled
    "bases_used",           # their total length, in bases
    "polishing",            # after Flye: medaka, polypolish, medaka,polypolish or none
    "reassembly_contigs",   # how many contigs the new assembly holds (0 when there is none)
    "reassembly_length",    # their total length, in bp
    "reassembly_circular",  # one contig only: Y when Flye closed it into a circle, N when not
    "reassembly_verdict",   # one contig only: the copy check (one_copy, overlapping_ends, ...)
    "match_cover",          # one contig only: % of its bases in matches of >= 99 % identity to
                            # the cut file
    "match_identity",       # one contig only: the identity of those matches, weighted by their
                            # length
    "length_difference",    # one contig only: its length minus one_copy_length, in bp
    "flags",                # reassembly_differs, or empty
    "note",                 # what was found and what was kept, in sentences
]


# ── The data the script works with ────────────────────────────────────────────

# Each class below is a small record: a set of values with names, like one row of a
# table. "@dataclass" lets Python build the record from the list of its fields.
# "@property" marks a value that is not stored but worked out from the fields each time
# it is read; it is read like a field, without brackets (measures.contig_count).

@dataclass
class Measures:
    """What the script measured on the new assembly.

    Made by measure(). choose() makes the five checks from it, and reason_sentence(),
    build_note() and table_row() write its values out.

    The last five fields are measured only when the new assembly is one contig. With none
    or with several they stay None, which gives an empty cell in the table.
    """
    contig_lengths: list               # the length of each contig, in file order
    circular: object = None            # "Y" or "N" (Flye's mark)
    verdict: object = None             # the copy check's verdict
    match_cover: object = None         # %
    match_identity: object = None      # % (also None when nothing matched)
    length_difference: object = None   # bp

    @property
    def contig_count(self):
        """How many contigs the new assembly holds; 0 when there is none."""
        return len(self.contig_lengths)

    @property
    def total_length(self):
        """The length of all its contigs together, in bp; 0 when there is none."""
        return sum(self.contig_lengths)


@dataclass
class Choice:
    """What the script keeps, and why.

    Made by choose(). run() writes the new assembly or the cut file, as `kept` says,
    and prints the flags; reason_sentence(), build_note() and table_row() put the
    choice into words and into the table.
    """
    kept: str          # "reassembly" or "cut"
    reason: str        # one word (see reason_sentence())
    flags: list        # ["reassembly_differs"] or []
    sentences: list    # one plain sentence per flag, in the same order


# ── Reading the inputs ────────────────────────────────────────────────────────

def read_copies_table(path):
    """Return the cut's table as a list of rows, one dictionary per contig.

    Takes in mitochondrial_copies.tsv, the table of rule cut_mitochondria_to_one_copy
    (written by mito_copies.py): tab-separated, a header line, then one row per
    mitochondrial contig. A row is returned with all its columns, as text:
    {"contig": "ptg000029l", ..., "copy_length": "82369", ...}.
    Only three columns are used: contig, copy_length (the length of one copy, in bp)
    and flags. A table without them, or with a copy_length that is not a whole number,
    stops the script (run() turns the ValueError into one ERROR line). A sample without
    a mitochondrial contig has a table of its header line alone, which gives an empty
    list.
    Called by run().
    """
    with open(path, newline="") as handle:
        # Each row is read as a dictionary: column name (from the header line) to text.
        reader = csv.DictReader(handle, delimiter="\t")
        # The minus between two sets leaves the names that only the first one holds: the
        # columns that are needed and not there. An empty file has no header line
        # (fieldnames is None), and "or []" then makes all three missing.
        missing = {"contig", "copy_length", "flags"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} has no column {', '.join(sorted(missing))}; "
                             "is it the table of rule cut_mitochondria_to_one_copy?")
        rows = []
        for row in reader:
            # Only a test: int() fails on anything but a whole number. The cell stays text,
            # and run() turns it into a number when it adds up one copy of the genome.
            try:
                int(row["copy_length"])
            except ValueError:
                raise ValueError(f"{path}: contig {row['contig']} has copy_length "
                                 f"'{row['copy_length']}', which is not a whole number.")
            rows.append(row)
    return rows


def read_flye_circles(path):
    """Return {contig name: "Y" or "N"} from Flye's table of contigs.

    Takes in reassembly/flye/assembly_info.txt (rule assemble_mitochondrion). It is
    tab-separated, one line per contig, with the columns #seq_name, length, cov.,
    circ., repeat, mult., alt_group and graph_path; circ. is Y when Flye closed the
    contig into a circle. For example, the line (tabs shown as spaces)
        contig_1 82350 100 Y N 1 * 1
    gives {"contig_1": "Y"}. An empty file (Flye did not run, or failed) gives an
    empty dictionary.
    Medaka and Polypolish keep the names of Flye's contigs, so a polished contig is
    found in this table by its name as well.
    Called by run(). measure() looks up the mark of the new contig.
    """
    circles = {}
    with open(path, newline="") as handle:
        # Each row is read as a dictionary: column name (from the header line) to text.
        reader = csv.DictReader(handle, delimiter="\t")
        # An empty file has no header line, and fieldnames is None.
        if reader.fieldnames is None:
            return circles
        # The columns that are needed and not there; with any of them missing, this is
        # not Flye's table.
        missing = {"#seq_name", "circ."} - set(reader.fieldnames)
        if missing:
            raise ValueError(f"{path} has no column {', '.join(sorted(missing))}; "
                             "is it Flye's assembly_info.txt?")
        for row in reader:
            circles[row["#seq_name"]] = row["circ."].strip()
    return circles


def count_reads(path):
    """Return (reads, bases) of a FASTQ file: how many reads, and their total
    length, for example (160, 8253508).

    Takes in reads_for_assembly.fastq, the reads that Flye assembled (rule
    subsample_mitochondrial_reads). A FASTQ record is four lines: name, sequence, "+",
    qualities; the sequence is therefore every fourth line, starting from the second.
    An empty file gives (0, 0).
    Called by run(). Both numbers go into the table and the note, where build_note()
    also works out from the bases how many times the reads cover the genome.
    """
    reads = 0
    bases = 0
    with open(path) as handle:
        # enumerate() counts the lines from 0, so the sequences are lines 1, 5, 9 and so
        # on: the lines whose number leaves 1 when it is divided by 4 (% 4).
        for line_number, line in enumerate(handle):
            if line_number % 4 == 1:
                reads += 1
                bases += len(line.strip())
    return reads, bases


def read_cut_hits(path):
    """Return the BLAST matches of the new assembly against the cut file, as
    (query name, subject name, query start, query end, identity) tuples.

    Takes in reassembly/hits_against_cut.tsv, which rule choose_mitochondrion makes just
    before it starts this script, with the nine columns named at the top of this file.
    A match over a whole new contig of 82,350 bp could read
    ("contig_1", "ptg000029l", 1, 82350, 99.98). A new circle that begins at another base
    of the genome than the cut contig matches it in two parts, one after the other, and
    a repeat of the genome gives further, short matches.
    The new assembly is the query, so qstart is always the smaller coordinate,
    whatever the strand of the match.
    Called by run(). match_to_cut() then works out how much of the new contig these
    matches cover, and how identical it is to the cut there.
    """
    hits = []
    # Python counts the columns from 0: fields[0] to fields[3] are columns 1 to 4 (qseqid,
    # sseqid, qstart, qend), and fields[7] is column 8 (pident).
    for fields in mito_copies.read_blast_rows(path):
        hits.append((fields[0], fields[1], int(fields[2]), int(fields[3]), float(fields[7])))
    return hits


def read_hits_between_cut_contigs(path):
    """Return the BLAST matches between two different contigs of the cut file, as
    (query name, subject name, query start, query end, identity) tuples.

    Takes in reassembly/hits_between_cut_contigs.tsv, also made by rule
    choose_mitochondrion, with the same nine columns.
    The table is the cut file compared with itself, so it also holds every
    contig's matches with itself (the whole contig, and its own repeats). Those
    say nothing about versions, and are left out here. A cut file of one contig
    therefore gives an empty list.
    Called by run(). find_versions() then asks which contigs lie within longer ones.
    """
    hits = []
    for fields in mito_copies.read_blast_rows(path):
        # Columns 1 and 2, the query and the subject, are two different contigs. The other
        # columns are taken as in read_cut_hits() above.
        if fields[0] != fields[1]:
            hits.append((fields[0], fields[1], int(fields[2]), int(fields[3]), float(fields[7])))
    return hits


# ── Pieces or versions ────────────────────────────────────────────────────────

def find_versions(cut_records, hits_between):
    """Tell the cut's contigs that count towards one copy of the genome from those
    that are versions of a longer contig ("pieces or versions" above).

    cut_records:  {name: (header, sequence)}, the cut file, in file order.
    hits_between: the matches between different contigs of the cut file
                  (read_hits_between_cut_contigs).
    Goes through the contigs from the longest to the shortest. A contig is a version
    when at least MINIMUM_MATCH_COVER % of it lies within the contigs counted before
    it, and counts otherwise.
    Returns (counted, versions): the names of the contigs that count, longest
    first, and {name of a version: [names of the counted contigs it matches]}. When
    ptg_b (81,900 bp) lies wholly within ptg_a (82,370 bp), that is
    (["ptg_a"], {"ptg_b": ["ptg_a"]}). A counted contig that shares only a short
    repeat with the version is in its list as well. Two pieces of one genome both
    count, and the dictionary is empty.
    Called by run(). The copy lengths of the counted contigs, added up, are one copy
    of the genome; the versions are named in the table and in the note.
    """
    # The length of each contig, {name: length}. ("_" is the usual name for a value that is
    # not used, here the header of the contig.)
    lengths = {}
    for name, (_, sequence) in cut_records.items():
        lengths[name] = len(sequence)
    # The names, longest contig first: key=lengths.get makes sorted() compare the lengths,
    # and reverse=True puts the largest first. Two contigs of the same length keep their
    # file order.
    names = sorted(lengths, key=lengths.get, reverse=True)
    counted = []
    versions = {}
    for name in names:
        length = lengths[name]
        # Where this contig matches the contigs already counted, at the identity of
        # check 4, and which contigs those are.
        places = []
        inside = []
        for query, subject, query_start, query_end, identity in hits_between:
            if query != name or subject not in counted:
                continue
            if identity < MINIMUM_MATCH_IDENTITY:
                continue
            places.append((query_start, query_end))
            if subject not in inside:
                inside.append(subject)
        # The share (%) of the contig that lies in those places. Overlapping matches are
        # counted once (union_length of mito_copies.py).
        cover = 0.0
        if length > 0:
            cover = 100.0 * mito_copies.union_length(places) / length
        # For the longest contig the share is 0, because nothing was counted before it, so
        # it always counts.
        if cover >= MINIMUM_MATCH_COVER:
            versions[name] = inside
        else:
            counted.append(name)
    return counted, versions


# ── The measures and the checks ───────────────────────────────────────────────

def match_to_cut(cut_hits, contig_name, contig_length):
    """Return (cover, identity) of one contig of the new assembly against the cut.

    Takes in cut_hits, the matches of the new assembly with the cut file
    (read_cut_hits()), and the name and the length of the contig.
    cover: the share (%) of the contig's bases that lie in at least one match of
    MINIMUM_MATCH_IDENTITY % identity or more. Matches that overlap are counted
    once (union_length of mito_copies.py), so a cut file that still holds two
    copies of the genome does not count a base twice.
    identity: the identity of those matches, each weighted by its length, or
    None when there is no such match.
    A contig whose matches cover it from end to end at 99.98 % identity gives
    (100.0, 99.98), whether that is one match or two that follow each other.
    Called by measure(). Check 4 of choose() tests the cover; the identity is written
    into the table and the note only.
    """
    places = []
    matched_bases = 0
    identity_times_length = 0.0
    for query_name, _, query_start, query_end, identity in cut_hits:
        if query_name != contig_name or identity < MINIMUM_MATCH_IDENTITY:
            continue
        # Both ends of the match belong to it, hence the "+ 1".
        length = query_end - query_start + 1
        places.append((query_start, query_end))
        # Weighted by length: the identity is added once for every base of the match, and
        # the sum divided by all these bases at the end. A long match thus counts for more
        # than a short one.
        matched_bases += length
        identity_times_length += identity * length
    cover = 100.0 * mito_copies.union_length(places) / contig_length
    # Without a match there is no identity to give (and nothing to divide by).
    if matched_bases == 0:
        return cover, None
    return cover, identity_times_length / matched_bases


def length_tolerance(one_copy_length):
    """How far (in bp) the new assembly's length may lie from one copy's length:
    1 % of it, at least 100 bp, the tolerance that mito_copies.py allows for shifts. For
    one copy of 82,336 bp that is 823 bp. Called by choose(), for check 5."""
    return max(mito_copies.SHIFT_TOLERANCE_MINIMUM,
               mito_copies.SHIFT_TOLERANCE_SHARE * one_copy_length)


def measure(reassembly, circles, self_hits_by_contig, cut_hits, one_copy_length):
    """Measure on the new assembly everything that the five checks look at.

    Takes in:  reassembly, the contigs of the new assembly, {name: (header,
               sequence)}, polished where polishing runs (read_fasta() of
               mito_copies.py); circles, Flye's marks (read_flye_circles());
               self_hits_by_contig, its matches with itself (read_self_hits() of
               mito_copies.py); cut_hits, its matches with the cut file
               (read_cut_hits()); and one_copy_length, the length of one copy of the
               genome by the cut, in bp (run() adds it up).
    Does:      notes the length of every contig. The rest is measured only when there
               is exactly one contig, because otherwise check 1 fails and nothing else
               is asked: Flye's circle mark, the verdict of the copy check, the match
               with the cut, and the difference in length.
    Produces:  a Measures. A value that was not measured stays None.
    Called by run(). choose() then makes the five checks from it.
    """
    # The sequences are the second item of each (header, sequence) pair.
    contig_lengths = []
    for _, sequence in reassembly.values():
        contig_lengths.append(len(sequence))
    # The lengths first; the other five values stay None until they are measured.
    measures = Measures(contig_lengths)
    if len(reassembly) != 1:
        return measures

    # From here on there is one contig: its name and its length. (keys() gives the names,
    # and [0] takes the first, here the only one.)
    name = list(reassembly.keys())[0]
    length = contig_lengths[0]
    # Flye's mark; a contig that its table does not list counts as not closed.
    measures.circular = circles.get(name, "N")
    # The copy check of mito_copies.py, as the cut runs it on its own contigs. A contig
    # without a repeat has no entry in the dictionary; get(name, []) then gives an empty
    # list of matches, and the verdict is one_copy.
    findings = mito_copies.examine_contig(length, self_hits_by_contig.get(name, []))
    measures.verdict = findings.verdict
    measures.match_cover, measures.match_identity = match_to_cut(cut_hits, name, length)
    # Above 0 when the new contig is longer than one copy by the cut, below 0 when it is
    # shorter.
    measures.length_difference = length - one_copy_length
    return measures


def choose(measures, one_copy_length):
    """Make the five checks in order and return the Choice.

    Takes in what was measured on the new assembly (measure()) and the length of one
    copy of the genome by the cut, in bp (run()).
    The first check that fails keeps the cut file, and gives the reason in the table:
        1. one contig       no_new_assembly (there is none) or several_contigs
        2. a circle         not_circular
        3. one copy         not_one_copy
        4. the same genome  differs_from_cut
        5. the same length  differs_from_cut
    When all five pass, the new assembly is kept and the reason is passes_every_check.
    Only checks 4 and 5 raise a flag, reassembly_differs, with a sentence that says what
    differs. HOW THE CHOICE IS MADE, at the top of this file, explains each check.
    Called by run().
    """
    # A Choice is made of four parts: what is kept, the reason, the flags and the
    # sentences of the flags. Checks 1 to 3 raise no flag, so both lists stay empty.

    # Check 1: exactly one contig. There is none when no reads were left to assemble, or
    # when Flye, Medaka or Polypolish failed (each then leaves an empty file).
    if measures.contig_count == 0:
        return Choice("cut", "no_new_assembly", [], [])
    if measures.contig_count > 1:
        return Choice("cut", "several_contigs", [], [])
    # Check 2: Flye closed the contig into a circle.
    if measures.circular != "Y":
        return Choice("cut", "not_circular", [], [])
    # Check 3: no extra copy, no overlapping ends and no reversed piece.
    if measures.verdict != "one_copy":
        return Choice("cut", "not_one_copy", [], [])

    # One clean circle. From here on a failed check means that the two
    # assemblies disagree, and that is flagged. Checks 4 and 5 are both made, so that
    # the sentence of the flag names everything that differs.
    problems = []
    # Check 4: enough of the new contig is the same sequence as the cut file.
    if measures.match_cover < MINIMUM_MATCH_COVER:
        problems.append(
            f"only {measures.match_cover:.2f} % of its bases lie in matches of at least "
            f"{MINIMUM_MATCH_IDENTITY:g} % identity to the cut file (at least "
            f"{MINIMUM_MATCH_COVER:g} % needed)")
    # Check 5: the new contig is as long as one copy by the cut, give or take the
    # tolerance. abs() leaves out the minus sign of a contig that is shorter.
    tolerance = length_tolerance(one_copy_length)
    if abs(measures.length_difference) > tolerance:
        if measures.length_difference > 0:
            direction = "longer"
        else:
            direction = "shorter"
        problems.append(
            f"it is {abs(measures.length_difference)} bp {direction} than one copy of the "
            f"genome by the cut ({one_copy_length} bp; at most {tolerance:.0f} bp allowed)")
    # One sentence for the flag, whether one of the two checks failed or both.
    if problems:
        sentence = (
            f"the new assembly is one circular contig of {measures.total_length} bp with "
            "one copy of the genome, but "
            + " and ".join(problems)
            + ". One of the two assemblies is wrong somewhere, and the check cannot tell "
            "which; the cut file is kept. Compare the two: the new assembly is in "
            "mitochondria/reassembly/, the cut in "
            "mitochondria/contigs_mitochondrial_cut.fasta.")
        return Choice("cut", "differs_from_cut", ["reassembly_differs"], [sentence])
    return Choice("reassembly", "passes_every_check", [], [])


# ── Sentences and the table row ───────────────────────────────────────────────

# The verdicts of the copy check (mito_copies.py) in words, for the sentence that
# reason_sentence() writes when check 3 fails. "one_copy" passes that check, so its words
# are never needed; it is listed so that all four verdicts are here.
VERDICT_WORDS = {
    "one_copy": "one copy",
    "overlapping_ends": "overlapping ends",
    "more_than_one_copy": "more than one copy",
    "fold_back": "a reversed piece at one end",
}


def length_words(length_difference, one_copy_length):
    """The new contig's length against one copy by the cut, in words: "14 bp
    longer than one copy by the cut (82336 bp)", or "... shorter ...", or "as long
    as one copy by the cut (82336 bp)" for no difference. Called by reason_sentence()."""
    if length_difference > 0:
        return f"{length_difference} bp longer than one copy by the cut ({one_copy_length} bp)"
    if length_difference < 0:
        return f"{-length_difference} bp shorter than one copy by the cut ({one_copy_length} bp)"
    return f"as long as one copy by the cut ({one_copy_length} bp)"


def reason_sentence(choice, measures, reads_used, one_copy_length):
    """Why the new assembly was kept or not, in words, for the note.

    Takes in the choice (choose()), the measures of the new assembly (measure()), the
    number of reads Flye was given (count_reads()) and the length of one copy by the cut.
    Returns the words for the choice's reason, without a full stop. For the reason
    several_contigs they are, for example, "Flye left the reads in 2 contigs (60000,
    22000 bp), not one".
    Called by build_note(), for the first sentence of the note.
    """
    if choice.reason == "passes_every_check":
        return (f"one circular contig of {measures.total_length} bp with one copy of the "
                f"genome, {measures.match_identity:.3f} % identical to the cut over "
                f"{measures.match_cover:.2f} % of its length, and "
                f"{length_words(measures.length_difference, one_copy_length)}")
    # No new assembly: either there was nothing to assemble, or one of the tools failed.
    # The rule of that tool has then written a WARNING line of its own.
    if choice.reason == "no_new_assembly":
        if reads_used == 0:
            return "there is no new assembly: no reads were left to assemble"
        return ("there is no new assembly: Flye, Medaka or Polypolish could not finish "
                "(its WARNING line says which)")
    # Checks 1 (more than one contig), 2 and 3: what the new assembly looks like instead.
    if choice.reason == "several_contigs":
        lengths = ", ".join(str(length) for length in measures.contig_lengths)
        return (f"Flye left the reads in {measures.contig_count} contigs ({lengths} bp), "
                "not one")
    if choice.reason == "not_circular":
        return (f"Flye did not close the new assembly ({measures.total_length} bp) into "
                "a circle")
    if choice.reason == "not_one_copy":
        return (f"the copy check finds {VERDICT_WORDS[measures.verdict]} in the new "
                f"assembly ({measures.total_length} bp)")
    # differs_from_cut: the flag sentence says it all.
    return "it differs from the cut (see reassembly_differs)"


def polishing_words(polishing):
    """The polishing steps for a sentence: ", then polished with Medaka and
    Polypolish", or "" when there was none.

    polishing is the value of the option --polishing: none, medaka, polypolish, or
    medaka,polypolish. Called by build_note().
    """
    if polishing == "none":
        return ""
    # The option names the tools in small letters, with a comma between two; the sentence
    # writes them with a capital letter and joins them with "and".
    tool_names = {"medaka": "Medaka", "polypolish": "Polypolish"}
    names = [tool_names[step] for step in polishing.split(",")]
    return ", then polished with " + " and ".join(names)


def build_note(choice, measures, reads_used, bases_used, one_copy_length, polishing,
               cut_records, cut_flags, kept_name, versions):
    """The note column, which is also the NOTE line: what was kept and why.

    Takes in the choice (choose()), the measures of the new assembly (measure()), and
    what run() read or worked out: how many reads Flye was given and their bases, the
    length of one copy by the cut, the polishing (the option --polishing), the contigs
    of the cut file, the cut's flags, the name the new assembly is written under
    (kept_name), and the cut's contigs that are versions of a longer one
    (find_versions()).
    Returns one text of up to five parts, in this order; only the first is always there:
        1. what was kept, and why;
        2. the cut's contigs that one copy leaves out as versions of the genome;
        3. how many reads Flye was given, how many times they cover one copy, and how
           the new assembly was polished;
        4. the cut's own flags, and whether they still apply;
        5. the flag of this choice, with its sentence.
    It begins, for example, "kept the new assembly, written as ptg000029l: one circular
    contig of 82377 bp with one copy of the genome, 99.988 % identical to the cut over
    100.00 % of its length, ...".
    Called by run().
    """
    # What was kept, and why. For the cut, its size as well: how many contigs, and their
    # length added up (the sequence is the second item of each pair).
    if choice.kept == "reassembly":
        first = (f"kept the new assembly, written as {kept_name}: "
                 f"{reason_sentence(choice, measures, reads_used, one_copy_length)}.")
    else:
        cut_length = sum(len(sequence) for _, sequence in cut_records.values())
        first = (f"kept the cut file ({len(cut_records)} contig(s), {cut_length} bp): "
                 f"{reason_sentence(choice, measures, reads_used, one_copy_length)}.")
    parts = [first]

    # The cut's contigs that one copy leaves out, as versions of a longer contig.
    if versions:
        version_texts = []
        for name, inside in versions.items():
            version_texts.append(f"{name} (within {', '.join(inside)})")
        parts.append(
            f"One copy by the cut leaves out {', '.join(version_texts)}: at least "
            f"{MINIMUM_MATCH_COVER:g} % of its bases match the cut's longer contig(s) at "
            f"{MINIMUM_MATCH_IDENTITY:g} % identity or more, so it is another version of "
            "the same genome, not another piece of it.")

    # Where the new assembly came from: how many reads, and how deep they cover one
    # copy of the genome (their bases divided by its length).
    if reads_used > 0:
        depth = bases_used / one_copy_length
        reads_text = (f"{reads_used} reads ({bases_used} bases, about {depth:.0f} times "
                      "one copy)")
        if measures.contig_count > 0:
            parts.append(f"The new assembly was made from {reads_text} by "
                         f"Flye{polishing_words(polishing)}.")
        else:
            parts.append(f"Flye was given {reads_text}.")

    # The cut's own flags. When the new assembly replaces the cut, they describe
    # contigs that are no longer in the genome file; otherwise they still apply.
    if cut_flags:
        if choice.kept == "reassembly":
            parts.append(f"The cut's flags ({', '.join(cut_flags)}) describe the "
                         "contig(s) the new assembly replaces.")
        else:
            parts.append(f"The cut's flags ({', '.join(cut_flags)}) still apply.")

    # The flag of this choice, if there is one. zip() pairs each flag with its sentence.
    for flag, sentence in zip(choice.flags, choice.sentences):
        parts.append(f"{flag}: {sentence}")
    return " ".join(parts)


def number_or_empty(value, decimals):
    """A table cell: the number with the given decimals, or empty for None (not
    measured). 99.98765 with 2 decimals gives "99.99". Called by table_row()."""
    if value is None:
        return ""
    return f"{value:.{decimals}f}"


def table_row(sample, choice, measures, cut_records, one_copy_length, versions,
              reads_used, bases_used, polishing, note):
    """Return the sample's table row as a dictionary of text, one entry per column of
    TABLE_COLUMNS: {"sample": "sample_1", "kept": "reassembly", ...}.

    Takes in the choice (choose()), the measures of the new assembly (measure()), the
    note (build_note()), and what run() read or worked out: the contigs of the cut file,
    the length of one copy by the cut, the cut's contigs left out as versions, the reads
    Flye was given and their bases, and the polishing. Numbers become text, and a value
    that was not measured (None) becomes an empty cell.
    Called by run(). write_table() writes the row.
    """
    # The length of the cut's contigs added up (the sequence is the second item of each
    # pair).
    cut_length = sum(len(sequence) for _, sequence in cut_records.values())
    # Two short forms are used below. ",".join(versions.keys()) writes the names of the
    # versions with commas between them (versions is {name of a version: [contigs it
    # matches]}). measures.circular or "" is Flye's mark, or an empty text when it is None.
    row = {
        # what was kept, and why
        "sample": sample,
        "kept": choice.kept,
        "reason": choice.reason,
        # the cut
        "cut_contigs": str(len(cut_records)),
        "cut_length": str(cut_length),
        "one_copy_length": str(one_copy_length),
        "version_contigs": ",".join(versions.keys()),
        # the reads and the polishing behind the new assembly
        "reads_used": str(reads_used),
        "bases_used": str(bases_used),
        "polishing": polishing,
        # the measures of the new assembly; length_difference is filled in below
        "reassembly_contigs": str(measures.contig_count),
        "reassembly_length": str(measures.total_length),
        "reassembly_circular": measures.circular or "",
        "reassembly_verdict": measures.verdict or "",
        "match_cover": number_or_empty(measures.match_cover, 2),
        "match_identity": number_or_empty(measures.match_identity, 3),
        "length_difference": "",
        # the flag and the sentences
        "flags": ",".join(choice.flags),
        "note": note,
    }
    # A difference of 0 bp is a result as well (exactly as long as one copy), so the cell
    # stays empty only when nothing was measured.
    if measures.length_difference is not None:
        row["length_difference"] = str(measures.length_difference)
    return row


def write_table(path, rows):
    """Write mitochondrial_choice.tsv: a header line, then the sample's row.

    rows is a list with the dictionary table_row() made (column name -> text), and the
    columns come out in the order of TABLE_COLUMNS. A sample without a mitochondrial
    contig has an empty list, and its table holds the header line alone, so the scripts
    that read it always find the columns they expect. Called by run().
    """
    mito_copies.make_parent_folder(path)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TABLE_COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# ── The run ───────────────────────────────────────────────────────────────────

def run(args):
    """Read the inputs, choose, and write the contigs that were kept and the table.

    Takes in args, the values of the command-line options (build_parser() lists them):
    args.cut holds the path that was given after --cut, and so on.
    Does:      reads the eight input files and checks that the cut's table and the BLAST
               tables belong to the two FASTA files; works out the length of one copy of
               the genome by the cut (find_versions() says which contigs count); measures
               the new assembly (measure()) and makes the five checks (choose()); writes
               the result.
    Produces:  args.fasta, contigs_mitochondrial_chosen.fasta: the new assembly under
               the name of the cut's longest contig, or a copy of the cut file.
               mito_opening.py makes the mitochondrial genome file from it, and the
               contig summary reads the contig names in it.
               args.table, mitochondrial_choice.tsv: one row. mito_opening.py and
               mito_annotation.py read there whether the new assembly was kept, and
               with it that the genome is a circle.
               A sample without a mitochondrial contig gets an empty file and a table
               of its header line alone.
    Called by main().

    Every line meant for the person running the workflow starts with
    "[FunFlux] NOTE", "[FunFlux] WARNING" or "[FunFlux] ERROR", then
    "choose_mitochondrion <sample>:", so that the rule can copy those lines from
    the log to the console: one NOTE line, one WARNING line per flag, or one
    ERROR line when an input cannot be used.
    """
    rule_and_sample = f"choose_mitochondrion {args.sample}:"
    note_prefix = f"[FunFlux] NOTE {rule_and_sample}"
    warning_prefix = f"[FunFlux] WARNING {rule_and_sample}"
    error_prefix = f"[FunFlux] ERROR {rule_and_sample}"

    # A file that cannot be opened (OSError) or a line that cannot be read
    # (ValueError) stops the script with one line that says which file and why.
    # (sys.exit() with a text prints it and ends the script with exit status 1, which
    # makes the rule fail.)
    try:
        cut_records = mito_copies.read_fasta(args.cut)
        copies_rows = read_copies_table(args.copies_table)
        reassembly = mito_copies.read_fasta(args.reassembly)
        circles = read_flye_circles(args.flye_info)
        reads_used, bases_used = count_reads(args.reads)
        self_hits_by_contig = mito_copies.read_self_hits(args.self_hits)
        cut_hits = read_cut_hits(args.cut_hits)
        hits_between = read_hits_between_cut_contigs(args.hits_between_cut_contigs)
    except (OSError, ValueError) as error:
        sys.exit(f"{error_prefix} {error}")

    # The inputs must belong together: the cut's table and file name the same
    # contigs, and the three BLAST tables were made from the new assembly and the
    # cut file given here. The names are compared as sets: collections in which each
    # name occurs once and the order does not matter.
    table_names = {row["contig"] for row in copies_rows}
    if table_names != set(cut_records):
        sys.exit(f"{error_prefix} {args.copies_table} and {args.cut} do not name the same "
                 "contigs. Were both written by the same run of rule "
                 "cut_mitochondria_to_one_copy?")
    # Names that should be contigs of the new assembly: those of the table against itself
    # (read_self_hits() names only contigs with a second match) and the queries of the
    # table against the cut ("|" joins two sets). The minus takes away the names that the
    # new assembly has, so that the unknown ones are left.
    unknown_queries = set(self_hits_by_contig) | {hit[0] for hit in cut_hits}
    unknown_queries -= set(reassembly)
    # Names that should be contigs of the cut file: the subjects of the table against the
    # cut, and both names of every match between two contigs of the cut.
    unknown_subjects = {hit[1] for hit in cut_hits} - set(cut_records)
    for query, subject, _, _, _ in hits_between:
        for name in (query, subject):
            if name not in cut_records:
                unknown_subjects.add(name)
    if unknown_queries or unknown_subjects:
        unknown = ", ".join(sorted(unknown_queries | unknown_subjects))
        sys.exit(f"{error_prefix} the BLAST tables name contig(s) that are in neither "
                 f"{args.reassembly} nor {args.cut}: {unknown}. Were they made from these "
                 "two files?")

    # No mitochondrial contig was set apart (none was confirmed, or
    # mitochondria.mode is off or report): nothing to choose between.
    if not cut_records:
        print(f"{note_prefix} no mitochondrial contig was set apart, so the mitochondrial "
              "genome file is empty and the table holds its header only.")
        mito_copies.write_fasta(args.fasta, [])
        write_table(args.table, [])
        return

    # One copy of the genome by the cut: the copy_length column, added up over the
    # contigs that count. A contig that is another version of a longer one is left
    # out ("pieces or versions" above).
    counted, versions = find_versions(cut_records, hits_between)
    copy_lengths = {}
    for row in copies_rows:
        copy_lengths[row["contig"]] = int(row["copy_length"])
    one_copy_length = 0
    for name in counted:
        one_copy_length += copy_lengths[name]

    # The cut's flags, each named once, in the order of its table. A cell holds none,
    # one, or several with commas between them; an empty cell is split into one empty
    # text, which "if flag" leaves out.
    cut_flags = []
    for row in copies_rows:
        for flag in row["flags"].split(","):
            if flag and flag not in cut_flags:
                cut_flags.append(flag)

    # The new assembly is measured, and the five checks decide.
    measures = measure(reassembly, circles, self_hits_by_contig, cut_hits, one_copy_length)
    choice = choose(measures, one_copy_length)

    # The name of the cut's longest contig (the first one, if two are as long). A new
    # assembly that is kept gets this name, because the later steps know the
    # mitochondrial contigs by their names in the draft assembly. The loop remembers the
    # longest contig met so far; -1 is below any length, so the first contig always counts.
    # ("_" stands for the header, which is not used.)
    kept_name = None
    longest_length = -1
    for name, (_, sequence) in cut_records.items():
        if len(sequence) > longest_length:
            kept_name = name
            longest_length = len(sequence)

    # The sentences for the table and the log, then the table row, which holds them too.
    note = build_note(choice=choice, measures=measures, reads_used=reads_used,
                      bases_used=bases_used, one_copy_length=one_copy_length,
                      polishing=args.polishing, cut_records=cut_records, cut_flags=cut_flags,
                      kept_name=kept_name, versions=versions)
    row = table_row(sample=args.sample, choice=choice, measures=measures,
                    cut_records=cut_records, one_copy_length=one_copy_length,
                    versions=versions, reads_used=reads_used, bases_used=bases_used,
                    polishing=args.polishing, note=note)

    if choice.kept == "reassembly":
        # The new assembly has one contig (check 1); this takes its sequence, the second
        # item of its (header, sequence) pair, and writes it under the cut's name.
        _, sequence = list(reassembly.values())[0]
        mito_copies.write_fasta(args.fasta, [(f"{kept_name} reassembled_from_reads", sequence)])
    else:
        # The cut file, byte for byte: what mito_copies.py checked and described is what
        # goes on.
        mito_copies.make_parent_folder(args.fasta)
        shutil.copyfile(args.cut, args.fasta)
    write_table(args.table, [row])

    # The lines for the log and the console: the note, then each flag with its sentence.
    print(f"{note_prefix} {note}")
    for flag, sentence in zip(choice.flags, choice.sentences):
        print(f"{warning_prefix} {flag}: {sentence}")


def build_parser():
    """The command line: the options of this script, all of which rule
    choose_mitochondrion gives.

    The first line of the text at the top of the file is shown as the description in
    --help. Called by main().
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    # The cut: its one-copy file and its table (rule cut_mitochondria_to_one_copy).
    parser.add_argument("--cut", required=True,
                        help="the cut's one-copy file (contigs_mitochondrial_cut.fasta)")
    parser.add_argument("--copies-table", required=True,
                        help="the cut's table (mitochondrial_copies.tsv), read for its "
                             "contig, copy_length and flags columns")
    # The new assembly, Flye's table of its contigs, and the reads it was made from.
    parser.add_argument("--reassembly", required=True,
                        help="the new assembly of the mitochondrial reads, polished where "
                             "polishing runs (may be empty)")
    parser.add_argument("--flye-info", required=True,
                        help="Flye's table of contigs for the new assembly "
                             "(assembly_info.txt; may be empty)")
    parser.add_argument("--reads", required=True,
                        help="the reads Flye assembled (FASTQ; may be empty)")
    # The three BLAST tables, which the rule makes just before it starts this script.
    parser.add_argument("--self-hits", required=True,
                        help="blastn of the new assembly against itself, -outfmt "
                             "'6 qseqid sseqid qstart qend sstart send length pident qlen'")
    parser.add_argument("--cut-hits", required=True,
                        help="blastn of the new assembly (query) against the cut file "
                             "(subject), with the same columns")
    parser.add_argument("--hits-between-cut-contigs", required=True,
                        help="blastn of the cut file against itself, with the same "
                             "columns: tells contigs that are versions of the genome "
                             "from contigs that are pieces of it")
    # The polishing of this sample (mito_polishing() in rules/shared/15_mitochondria.smk).
    parser.add_argument("--polishing", required=True,
                        choices=["none", "medaka", "polypolish", "medaka,polypolish"],
                        help="the polishing that followed Flye, for the table and the note")
    # The outputs, and the sample's name for the table and the messages.
    parser.add_argument("--table", required=True, help="the table to write")
    parser.add_argument("--fasta", required=True,
                        help="the file to write what was kept into "
                             "(contigs_mitochondrial_chosen.fasta)")
    parser.add_argument("--sample", required=True,
                        help="the sample name, for the table and the console lines")
    return parser


def main():
    """Read the command line and make the choice (run())."""
    args = build_parser().parse_args()
    run(args)


# True when this file is run as a script. When a test imports it, only its functions are
# wanted, and nothing runs.
if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Cut each mitochondrial contig down to one copy of its genome, and say what was done.

NEW in FunFlux 2.2.0. One subcommand:
cut: reads the mitochondrial contigs before the cut (as they are in the finished
assembly, contigs_all.fasta, after any polishing), a BLAST table of each contig
against itself, a BLAST table of each contig against the nuclear genome, and the
mitochondrion screen's report. For each contig it finds whether the contig holds
one copy of the genome, overlapping ends, more than one copy, or a reversed piece
at one end (a "fold-back"). Where the evidence is clear it cuts the contig down
to one copy; where it is not, it leaves the contig as it came and flags it. It
writes the contigs (one copy each, or unchanged) and a table with one row per
contig: what was found, what was done, and why.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# The mitochondrial genome is a small circle (82 kb in Botrytis cinerea B05.10)
# present in tens to hundreds of copies per cell. Long-read assemblers are tuned
# for the read depth of the nuclear genome, and on the far deeper mitochondrion
# they often go round the circle more than once. The contig then holds the
# genome one and a half or two times, or one copy with its start repeated at its
# end, sometimes followed by a reversed piece (a "fold-back"). Seen in public
# test data (B05.10 and Cordyceps cateniannulata GXU-8616):
#
#   contig       what it holds                                    found here as
#   122,980 bp   1 copy + its first 40.6 kb again                 1.49 copies
#   139,240 bp   1 copy + its first 41 kb + a reversed 15.9 kb    1.50 copies + fold-back
#   116,252 bp   1 copy + its first 33.9 kb again                 1.41 copies
#    49,194 bp   2 copies; 558 bp differ between them             2.00 copies
#
# Every gene in the repeated part is there twice, which spoils any annotation of the
# mitochondrial genome. Before FunFlux 2.2.0 only a length rule flagged such
# contigs (the contig more than 1.5 times as long as its best reference, and not
# marked circular), nothing was cut, and of the four above the rule flagged only
# the 139,240 bp contig: the 122,980 and 116,252 bp contigs are not more than 1.5
# times the 82,212 bp reference, and the 49,194 bp contig is marked circular.
# This script looks at the sequence itself (a contig that holds its genome twice
# matches itself) and then cuts the contig down to one copy.
#
# =============================================================================
# HOW A REPEATED GENOME SHOWS IN A SELF-COMPARISON
# =============================================================================
# The workflow runs BLAST with the contig as both query and subject. Besides the
# trivial match of every base with itself, a contig of 1.5 copies gives one more
# match, on the same strand:
#
#   contig:  |=========== copy 1 ===========|====== copy 2 (part) ======|
#            1                              C                           L
#   match:   query 1 ... L-C   is the same as   subject C+1 ... L
#
# The match is shifted by C, the length of one copy: its first place begins at the
# first base of the contig, and its second place ends at the last. So the rule is:
# when a contig matches itself on the same strand, and the two places of the match
# together reach both ends of the contig, it holds more than one copy, and the
# distance between the two places (the shift) is the length of one copy.
#
# Two refinements, both seen in real contigs:
#   * The copies can differ. In GXU-8616, 558 bp of copy 1 are nuclear sequence
#     where copy 2 is mitochondrial. BLAST then reports two pieces with the same
#     shift and a gap between them. Pieces with the same shift are therefore
#     joined, and the gap is reported as a "differing stretch".
#   * A fold-back: the last 15.9 kb of the 139,240 bp contig are the reverse
#     complement of the stretch just before them, as if the assembler had turned
#     round at the end. BLAST shows it as a reverse-strand match between the end
#     piece and its neighbour. The end piece is set aside first, and the copy
#     check then looks at the contig without it.
#
# A repeat inside the genome (a 480 bp element occurs twice in the B05.10
# mitogenome, for example) also matches itself, but it never reaches both ends
# of the contig, so it is reported and never counted as a copy.
#
# =============================================================================
# HOW THE CUT IS DECIDED
# =============================================================================
# The cut keeps one whole copy and drops the rest (the extra copy, a repeated
# end, a reversed end piece). Which copy is kept:
#   * the FIRST copy, from the first base of the contig, unless
#   * the copies differ over a stretch of at least SHORTEST_TESTABLE_STRETCH bp
#     and only the first copy's version of that stretch matches the nuclear
#     genome. That version is then nuclear DNA that the assembler joined into the
#     mitochondrial contig (in GXU-8616, 557 of copy 1's 558 bp are identical to
#     a stretch of a nuclear contig), and the LAST copy, which ends at the last
#     base, is kept instead. When only the later copy's version matches the
#     nuclear genome, the first copy is kept.
#
# Nothing is cut, and the contig is written as it came, when:
#   * the copies are less than MINIMUM_CUT_IDENTITY % identical: an assembler's
#     errors do not make two copies of one genome that different, so the
#     "copies" may be something else;
#   * the copies differ over a long stretch and the nuclear genome does not tell
#     which version is right (both versions match it, or neither does, or two
#     stretches point to different copies);
#   * in illumina mode, anything other than two ends that overlap exactly. SPAdes,
#     the illumina assembler, does not go round a circle twice. It builds contigs
#     from overlapping words of k bases, and at the two ends of a closed circle it
#     leaves an overlap of k bases (k is the largest word length in
#     parameters.spades_kmers, 127 by default; the public B05.10 contig overlaps
#     by exactly 127 bp). Only that is removed.
# A contig is either cut down to one clean copy or left exactly as it came;
# nothing in between.
#
# The checks are not proof, so whatever needs a person's eye is flagged three
# ways: a word in the table's flags column, a sentence in its note column, and a
# "[FunFlux] WARNING" line in the log and on the console. The flags:
#   copies_differ                  the copies differ over a long stretch; the
#                                  note says which copy was kept and why, or
#                                  that nothing was cut
#   copies_not_identical           the copies differ at some scattered bases, so
#                                  the kept copy may hold the wrong base there
#   extra_copy_not_removed         the contig still holds more than one copy
#   reversed_piece_not_removed     the reversed end piece is still there
#   end_overlap_not_removed        the two ends still overlap
#   long_repeat                    a repeat of at least LONG_REPEAT_LENGTH bp
#                                  that is neither a copy nor a fold-back: it
#                                  may be an extra copy that differs too much to
#                                  be recognised, or a real repeat of the genome
#   circle_not_shown               neither the assembler nor the sequence shows
#                                  that the genome closes into a circle, so it
#                                  may be incomplete
#   several_mitochondrial_contigs  the sample has more than one mitochondrial
#                                  contig: the genome may be in pieces
#
# =============================================================================
# DATA FLOW
# =============================================================================
#   contigs_mitochondrial_uncut.fasta (rule separate_mitochondria)
#        |
#        +--> blastn against itself --------------------> the self-hit table ----+
#        +--> blastn against the nuclear genome --------> the nuclear-hit table -+
#        |    (contigs_final.fasta)                                              |
#        |    mitochondrial_screen.tsv (the assembler's circle marks) -----------+
#        |                                                                       v
#        +---------------------------------------------------------------> cut (this script)
#                                                                                |
#            the one-copy file (one copy per contig, or as it came)          <--+
#            mitochondrial_copies.tsv (one row per contig)                    <--+
#
# Rule cut_mitochondria_to_one_copy (rules/shared/15_mitochondria.smk) runs all
# of it. The two hit tables (mitochondrial_self_hits.tsv and
# mitochondrial_nuclear_hits.tsv), the uncut contigs and the table this script
# writes sit in the sample's mitochondria folder, 02.assembly/<sample>/
# mitochondria/, and so does the one-copy file, contigs_mitochondrial_cut.fasta.
# What happens to it next depends on the mode:
#   * longread and hybrid mode: the mitochondrial reads are also assembled again on
#     their own, and mito_choice.py keeps the new assembly when it is one clean
#     circle of the same genome, otherwise this file as it is;
#   * illumina and contigs mode: it goes on as it is.
# Last, mito_opening.py lets a closed circle begin just before the gene cox1 and
# writes the mitochondrial genome file, contigs_mitochondrial.fasta, one level up in
# 02.assembly/<sample>/, where every later step looks for it. Contig names and FASTA
# header lines are not changed, so the later steps find the same names.
#
# Both hit tables are BLAST's tabular output (-outfmt 6) with these nine
# columns, in this order:
#   qseqid sseqid qstart qend sstart send length pident qlen
# Coordinates are 1-based and inclusive, as BLAST writes them. On a reverse-
# strand match, sstart is larger than send.
#
# Only the Python standard library is used.

import argparse
import csv
import os
import sys
from dataclasses import dataclass


# ── Settings, with the reasons for their values ──────────────────────────────

# How close to a contig end (in bp) a match must start or stop to count as
# "reaching" that end. BLAST's local alignments can stop a little short of a
# true end where the sequence is unusual; 500 bp is small next to a genome copy
# (the smallest fungal mitogenomes are about 12 kb) and large next to BLAST's
# usual shortfall.
END_TOLERANCE = 500

# The share of the repeated part that the joined same-shift pieces must cover. The
# repeated part is what the contig holds a second time, one copy further on: bases
# 1 to L-C in the drawing above. In GXU-8616 the pieces cover 97.7 % of it (558 bp
# differ out of 24,597). A chance pair of short repeats near both ends covers far
# less.
MINIMUM_SPAN_COVER = 0.90

# The shortest shift that can be one copy of a genome. Below this, a match is a
# repeat inside the genome, whatever its position.
MINIMUM_COPY_LENGTH = 5000

# How far apart (in bp) a fold-back piece and its mirror image may be. In the
# 139,240 bp contig they are 244 bp apart. An inverted repeat of the genome itself
# mostly has its partner further away, but not always: in 9 of 773 published fungal
# mitochondrial genomes, one lies at the end of the sequence with its partner this
# near, and the cut would take 55 to 15,078 bp of the genome for a reversed piece.
# The columns fold_back and note show what was cut off, so that a reader can check it.
FOLD_BACK_MAXIMUM_GAP = 1000

# Matches with nearly the same shift belong to one copy: an insertion or a
# deletion between the copies changes the shift by its own length. Two shifts
# count as the same when they differ by at most 1 % of the shift, or by at most
# 100 bp where 1 % is less than that. mito_choice.py takes both settings from here
# for its check of the new assembly's length, so a change here changes that check
# as well.
SHIFT_TOLERANCE_SHARE = 0.01
SHIFT_TOLERANCE_MINIMUM = 100

# A duplicated part shorter than this share of one copy is reported as
# "overlapping ends" (a circle closed with a short overlap) rather than as more
# than one copy. In illumina mode the difference decides: overlapping ends are cut
# when they overlap exactly, more than one copy never is. In the other modes both
# are cut the same way, and the word only helps the reader.
OVERLAP_SHARE = 0.05

# Below this identity between the copies (in %, over the joined pieces) nothing
# is cut. Copies of one genome differ only by the assembler's and the polisher's
# errors: 99.947 to 100 % on the public test contigs. Older nanopore reads leave
# more errors, but not one in a hundred bases after polishing.
MINIMUM_CUT_IDENTITY = 99.0

# A stretch where the copies differ is compared with the nuclear genome only when
# at least one of its two versions is this long: under the e-value the rule uses
# (1e-20), BLAST cannot be relied on to report shorter matches (the shortest it
# reported on the B05.10 contigs was 82 bp, so 100 bp leaves a margin). A shorter
# difference is counted with the scattered base differences instead.
SHORTEST_TESTABLE_STRETCH = 100

# A version of a differing stretch "matches the nuclear genome" when BLAST
# matches at least NUCLEAR_MINIMUM_COVER of its bases to the nuclear genome at
# NUCLEAR_MINIMUM_IDENTITY % or more. In GXU-8616, copy 1's version is matched
# over 557 of its 558 bp at 100 %, and copy 2's version is not matched at all.
NUCLEAR_MINIMUM_IDENTITY = 95.0
NUCLEAR_MINIMUM_COVER = 0.80

# A repeat inside the contig at least this long that is neither an extra copy nor a
# fold-back is flagged (long_repeat). It is as long as the shortest copy the copy
# check accepts, so it could be part of an extra copy that was not recognised
# (for example, copies that differ by an insertion longer than the shift
# tolerance, which keeps their pieces apart). The longest repeat of the B05.10
# mitogenome is 480 bp.
LONG_REPEAT_LENGTH = MINIMUM_COPY_LENGTH

# The columns of the table this script writes, mitochondrial_copies.tsv, in their
# order. The table has one row per contig; table_row() fills it and write_table()
# writes it. Later scripts look some of the columns up by name: mito_choice.py reads
# contig, copy_length and flags; mito_opening.py and mito_annotation.py read contig,
# circle and flags. A column that is renamed here must be renamed there as well.
TABLE_COLUMNS = [
    "contig",                   # contig name, as in both FASTA files
    "length",                   # contig length in bp, as it came (the uncut file)
    "verdict",                  # one_copy, overlapping_ends, more_than_one_copy, fold_back
    "copies",                   # contig length (without a fold-back) / copy_length
    "copy_length",              # the length of one copy, in bp: the shift, or for a contig of one
                                # copy its own length without a fold-back
    "duplicated_bp",            # bases beyond one copy, fold-back not counted
    "copy_identity",            # % identity between the copies, over the joined pieces
    "joined_pieces",            # how many same-shift BLAST matches were joined
    "differing_stretches",      # where the copies differ: copy 1's bases = the later copy's bases
    "nuclear_match",            # per differing stretch: which version matches the nuclear genome
                                # (copy1, copy2, both, neither or not_tested)
    "fold_back",                # the reversed end piece, if any
    "longest_internal_repeat",  # the longest repeat that is neither a copy nor a fold-back
    "circle",                   # closed_by_assembler, shown_by_repeat or not_shown
    "action",                   # unchanged, cut_to_one_copy or not_cut
    "kept_start",               # first base of the contig written to the one-copy file
    "kept_end",                 # last base written
    "final_length",             # length written to the one-copy file
    "flags",                    # what needs a person's eye (comma-separated), or empty
    "note",                     # what was found, what was done, and each flag, in sentences
]


# ── The data the script works with ────────────────────────────────────────────

# Each class below is a small record: a set of values with names, like one row of a
# table. "@dataclass" lets Python build the record from the list of its fields, so
# that hit.identity is the identity of the match `hit`. "@property" marks a value
# that is not stored but worked out from the fields each time it is read; it is read
# like a field, without brackets (hit.shift).

@dataclass
class SelfHit:
    """One BLAST match between two places of the same contig: one row of the
    self-comparison table, as read_self_hits() stores it.

    query_start..query_end and subject_start..subject_end are the two places. BLAST
    calls the first of the two sequences it compares the query and the second the
    subject; here both are the same contig. length is the length of the alignment
    (gaps included), and identity the share of it that is the same base in both
    places (%). The query place always runs from low to high. On a reverse-strand
    match BLAST writes subject_start > subject_end, so subject_low and subject_high
    below give that place from low to high whatever the strand.
    """
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    length: int
    identity: float

    @property
    def same_strand(self):
        """True when both places read in the same direction, as an extra copy and a
        direct repeat do; False when one is the reverse complement of the other."""
        return self.subject_start <= self.subject_end

    @property
    def shift(self):
        """How far the subject place lies after the query place, in bp (same strand).

        For an extra copy of the genome this is the length of one copy. The table
        holds every match from both sides; on the side where the later place is the
        query, the shift is negative.
        """
        return self.subject_start - self.query_start

    @property
    def subject_low(self):
        """The lower of the two ends of the subject place, whatever the strand."""
        return min(self.subject_start, self.subject_end)

    @property
    def subject_high(self):
        """The higher of the two ends of the subject place, whatever the strand."""
        return max(self.subject_start, self.subject_end)


@dataclass
class FoldBack:
    """A reversed piece at one end of the contig, and what is left without it.

    Made by find_fold_back(). In the 139,240 bp contig of B05.10 the side is "end",
    the piece is 123369-139240, and 1-123368 is left. find_extra_copies() looks for
    copies only in the contig without the piece, effective_start..effective_end, and
    a cut keeps bases from that part only.

    With a piece at each end (side "both"), piece_start..piece_end spans the whole
    contig and describes neither piece. The two pieces are then the bases before
    effective_start and after effective_end, which is how fold_back_text() and
    longest_internal_repeat() find them.
    """
    side: str                # "start", "end" or "both"
    piece_start: int         # the reversed piece, 1-based, inclusive
    piece_end: int
    effective_start: int     # the contig without the piece
    effective_end: int


@dataclass
class Stretch:
    """A place where the copies differ: the bases of copy 1 there, and the bases
    of the later copy that stand in the same place.

    Made by differing_stretches(). In GXU-8616 the stretch is bases 16639-17196 of the
    contig in copy 1 and bases 41236-41793 in copy 2. In a contig of more than two
    copies, "copy 1" stands for the earlier of two neighbouring copies: where copy 2
    differs from copy 3, it is copy 2.

    One of the two versions can be empty, when the other copy holds extra bases
    (an insertion) that this copy lacks. An empty version has its end one less
    than its start, so that its length works out as 0.
    """
    copy1_start: int
    copy1_end: int
    copy2_start: int
    copy2_end: int

    @property
    def copy1_length(self):
        """How many bases copy 1 holds at this place; 0 for an empty version."""
        return max(0, self.copy1_end - self.copy1_start + 1)

    @property
    def copy2_length(self):
        """How many bases the later copy holds at this place; 0 for an empty version."""
        return max(0, self.copy2_end - self.copy2_start + 1)

    @property
    def longer_length(self):
        """The length of the longer version. It decides whether the stretch is long
        enough to be compared with the nuclear genome (SHORTEST_TESTABLE_STRETCH)."""
        return max(self.copy1_length, self.copy2_length)

    def text(self):
        """The stretch as the table writes it: "16639-17196=41236-41793", copy 1
        first; an empty version is written "none" ("10001-10200=none").

        Used by table_row() for the column differing_stretches, and by decide_cut()
        in the sentence of the flag copies_differ.
        """
        if self.copy1_length > 0:
            copy1_text = f"{self.copy1_start}-{self.copy1_end}"
        else:
            copy1_text = "none"
        if self.copy2_length > 0:
            copy2_text = f"{self.copy2_start}-{self.copy2_end}"
        else:
            copy2_text = "none"
        return f"{copy1_text}={copy2_text}"


@dataclass
class CopyCall:
    """More than one copy: the shift and the evidence for it.

    Made by find_extra_copies(). decide_cut() reads from it where the first and the
    last copy lie and how well the copies agree; table_row() and describe() write it
    out.
    """
    copy_length: int           # the shift of the longest joined piece
    pieces: list               # the joined same-shift SelfHits, sorted by query_start
    identity: float            # length-weighted % identity of the pieces
    differing_stretches: list  # Stretch objects, in contig order
    # The length of the first copy and of the last copy. They are equal unless an
    # insertion or a deletion makes the copies differ in length. The first copy's
    # length is the shift at the start of the first piece (the distance from a base
    # of copy 1 to the same base in copy 2, measured before any difference); the
    # last copy's length is the shift at the end of the last piece (measured after
    # every difference).
    first_copy_length: int
    last_copy_length: int


@dataclass
class Findings:
    """What the three steps of the copy check found in one contig.

    Made by examine_contig(). decide_cut(), describe() and table_row() work from it;
    measure() in mito_choice.py reads only its verdict, for the new assembly.
    """
    length: int              # contig length as it came
    fold_back: object        # a FoldBack, or None
    copy_call: object        # a CopyCall, or None
    repeat: object           # the longest repeat that is not a copy (a SelfHit), or None
    effective_start: int     # the contig without a fold-back piece
    effective_end: int

    @property
    def effective_length(self):
        """The length of the contig without a reversed end piece, in bp."""
        return self.effective_end - self.effective_start + 1

    @property
    def duplicated_bp(self):
        """Bases beyond one copy (0 without a copy call); a reversed end piece does
        not count. A contig of 122,980 bp with a copy length of 82,369 bp has 40,611."""
        if self.copy_call is None:
            return 0
        return self.effective_length - self.copy_call.copy_length

    @property
    def verdict(self):
        """one_copy, overlapping_ends, more_than_one_copy or fold_back.

        overlapping_ends and more_than_one_copy differ only in how much is
        duplicated (OVERLAP_SHARE); a contig with both extra copies and a reversed
        piece is called more_than_one_copy, and its fold_back column shows the piece
        (overlapping ends and a reversed piece give overlapping_ends in the same way).
        fold_back therefore means one copy and a reversed piece.
        """
        if self.copy_call is not None:
            if self.duplicated_bp < OVERLAP_SHARE * self.copy_call.copy_length:
                return "overlapping_ends"
            return "more_than_one_copy"
        if self.fold_back is not None:
            return "fold_back"
        return "one_copy"


@dataclass
class Decision:
    """What the cut does with one contig, and what it flags.

    Made by decide_cut(). cut() writes the bases kept_start..kept_end to the one-copy
    file and prints each flag as a WARNING line; describe() and table_row() write the
    decision into the table.
    """
    action: str              # unchanged, cut_to_one_copy or not_cut
    kept_start: int          # the bases written to the one-copy file, 1-based
    kept_end: int
    circle: str              # closed_by_assembler, shown_by_repeat or not_shown
    nuclear_matches: list    # one word per differing stretch (see nuclear_match())
    flags: list              # flag words, in the order in which decide_cut() raises them
    sentences: list          # one plain sentence per flag, in the same order


# ── Reading the inputs ────────────────────────────────────────────────────────

def read_fasta(path):
    """Return {contig name: (header line, sequence)} in file order.

    Takes in a FASTA file, for the cut contigs_mitochondrial_uncut.fasta (rule
    separate_mitochondria). A sequence may be wrapped over several lines; they are
    joined into one text.
    The name is the first word of the header line, as BLAST uses it. The header
    line is kept whole (without the ">") so that the output can repeat it
    unchanged: ">ptg000029l some words" is stored as
    {"ptg000029l": ("ptg000029l some words", "ACGT...")}.
    An empty file (no mitochondrial contig) gives an empty dictionary. Each name is
    expected once: of two records with the same name only the last would be kept.
    Called by cut(), by run() in mito_choice.py (for the cut's file and the new
    assembly) and by main() in mito_opening.py.
    """
    records = {}
    current_name = None
    current_header = None
    current_pieces = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # A new header closes the record before it: store that one, then start
                # the new one. line[1:] is the line without its first character, ">".
                if current_name is not None:
                    records[current_name] = (current_header, "".join(current_pieces))
                current_header = line[1:]
                current_name = current_header.split()[0]
                current_pieces = []
            elif current_name is not None:
                current_pieces.append(line)
    # No header follows the last record, so it is stored here.
    if current_name is not None:
        records[current_name] = (current_header, "".join(current_pieces))
    return records


def read_blast_rows(path):
    """Yield every row of a BLAST table, as the list of its nine fields.

    Takes in a table that blastn wrote with the nine columns listed at the top of this
    file. A row looks like this (tabs shown as spaces; one of the matches of the
    GXU-8616 contig with itself):
        ptg000011c ptg000011c 1 16638 24598 41235 16638 100.000 49194
    "Yield" hands the rows over one at a time, as the loop that called this function
    asks for them. The fields stay text; the readers below turn them into numbers.
    Blank lines and lines starting with # are skipped, and an empty table (there was
    nothing to compare) has no rows.

    A short line, or a column that should hold a number but does not, means the
    table was not made with the nine columns this script reads, in their order.
    The ValueError raised then names the file and the line; cut() catches it and
    stops with that message, and so does run() in mito_choice.py.
    Used by read_self_hits() and read_nuclear_hits(), and by read_cut_hits() and
    read_hits_between_cut_contigs() in mito_choice.py.
    """
    with open(path) as handle:
        # enumerate(..., start=1) numbers the lines from 1, as a text editor does.
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                raise ValueError(
                    f"line {line_number} of {path} has {len(fields)} columns; expected 9 "
                    "(qseqid sseqid qstart qend sstart send length pident qlen).")
            # Columns 3 to 9 hold numbers: six whole numbers and the identity (%).
            # The readers below convert them; checking them here gives a message
            # that names the file and the line, which Python's own message does not.
            # (Python counts the columns from 0, so fields[2] is column 3.)
            whole_number_columns = fields[2:7] + [fields[8]]  # qstart qend sstart send length qlen
            identity_column = fields[7]                        # pident
            try:
                for value in whole_number_columns:
                    int(value)
                float(identity_column)
            except ValueError:
                raise ValueError(
                    f"line {line_number} of {path} has text where a number belongs "
                    f"(columns 3 to 9: {' '.join(fields[2:9])}); expected the columns "
                    "qseqid sseqid qstart qend sstart send length pident qlen.")
            yield fields


def read_self_hits(path):
    """Return {contig name: [SelfHit, ...]} from the self-comparison table.

    Takes in the BLAST table of the contigs against themselves:
    mitochondrial_self_hits.tsv for the cut, and reassembly/self_hits.tsv, the same
    comparison of the new assembly, when mito_choice.py calls this function.
    Kept: matches of a contig with itself (qseqid equals sseqid). Dropped: the
    trivial match of the whole contig with itself (both places identical), and
    matches between two different contigs, which this check does not use.
    BLAST reports every match between two different places twice, once from each
    side: place A as the query and B as the subject, then B and A. (The two rows of
    a short match, of about 100 bp, can differ by a few bases.) Both rows are kept,
    because a fold-back or a copy is easiest to see from one particular side and the
    functions below pick the side they need.
    A contig without any match but the trivial one is not in the dictionary.
    Called by cut(), and by run() in mito_choice.py.
    """
    hits_by_contig = {}
    for fields in read_blast_rows(path):
        # Python counts the columns from 0: fields[0] is column 1 (qseqid), fields[1]
        # column 2 (sseqid), fields[2] to fields[7] columns 3 to 8 (the two places, the
        # length and the identity).
        query_name, subject_name = fields[0], fields[1]
        if query_name != subject_name:
            continue
        hit = SelfHit(
            query_start=int(fields[2]),
            query_end=int(fields[3]),
            subject_start=int(fields[4]),
            subject_end=int(fields[5]),
            length=int(fields[6]),
            identity=float(fields[7]),
        )
        # The match of a contig with itself, base for base: both places are the same.
        is_trivial = (hit.query_start == hit.subject_start
                      and hit.query_end == hit.subject_end)
        if is_trivial:
            continue
        # setdefault() gives the contig's list, and starts an empty one the first time
        # the contig is met.
        hits_by_contig.setdefault(query_name, []).append(hit)
    return hits_by_contig


def read_nuclear_hits(path):
    """Return {mitochondrial contig name: [(start, end), ...]}: the places of each
    mitochondrial contig that BLAST matched to the nuclear genome at
    NUCLEAR_MINIMUM_IDENTITY % or more.

    Takes in mitochondrial_nuclear_hits.tsv, the BLAST table of the mitochondrial
    contigs against contigs_final.fasta. In GXU-8616 one row matches bases 16639 to
    17195 of the mitochondrial contig to a nuclear contig at 100 %; it is kept as
    (16639, 17195), the place on the mitochondrial contig. Which nuclear contig it is,
    and where in it the match lies, does not matter here.
    The query is the mitochondrial contig, so qstart is always the smaller
    coordinate. Matches below the identity are dropped, but every contig named in
    the table gets an entry (an empty list at worst), so that cut() can check
    that the table and the FASTA belong together.
    Called by cut(); nuclear_match() then asks which version of a differing stretch
    these places cover.
    """
    places_by_contig = {}
    for fields in read_blast_rows(path):
        # Column 1 (fields[0]) is the mitochondrial contig, columns 3 and 4 its first and
        # last matched base, column 8 the identity.
        contig_name = fields[0]
        places = places_by_contig.setdefault(contig_name, [])
        identity = float(fields[7])
        if identity >= NUCLEAR_MINIMUM_IDENTITY:
            places.append((int(fields[2]), int(fields[3])))
    return places_by_contig


def read_assembler_circles(path):
    """Return {contig name: True or False}: whether the assembler marked the
    contig as a closed circle, from the screen report's assembler_circular
    column (Y or N).

    Takes in mitochondrial_screen.tsv (rule screen_mitochondria), a tab-separated
    table with a header line and one row per contig of the draft assembly, the
    nuclear ones included. Only the columns contig and assembler_circular are read.
    In contigs and illumina mode there is no assembler evidence and the column is
    empty; those contigs are left out of the dictionary, which means "not known".
    Called by cut(). decide_cut() then gets the mark of each mitochondrial contig.
    """
    circles = {}
    with open(path, newline="") as handle:
        # Each row is read as a dictionary: column name (from the header line) to text.
        reader = csv.DictReader(handle, delimiter="\t")
        # The minus between two sets leaves the names that only the first one holds:
        # the columns that are needed and not there. An empty file has no header line
        # (fieldnames is None), and "or []" then makes both columns missing.
        missing = {"contig", "assembler_circular"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} has no column {', '.join(sorted(missing))}; "
                             "is it the mitochondrion screen's report?")
        for row in reader:
            mark = row["assembler_circular"].strip()
            if mark == "Y":
                circles[row["contig"]] = True
            elif mark == "N":
                circles[row["contig"]] = False
    return circles


# ── Step 1: a reversed piece at either end ────────────────────────────────────

def find_fold_back(hits, contig_length):
    """Return a FoldBack, or None when neither end has a reversed piece.

    Takes in hits, the contig's matches with itself (SelfHits, from
    read_self_hits()), and the length of the contig.
    A fold-back piece is matched, on the reverse strand, by the stretch right
    next to it: the contig reads forward, turns round and reads the same bases
    backwards. So we look for a reverse-strand match with one place touching a
    contig end and the other place lying just inside it (at most
    FOLD_BACK_MAXIMUM_GAP away). In the 139,240 bp contig of B05.10, bases 123,369 to
    139,240 are the reversed piece, and its mirror image ends 244 bp before it.
    At the end of a contig it looks like this, with the names used below (> reads
    forward, < backwards); at the start it is the other way round:

        ...>>>>>>|>>>>>> mirror image >>>>>>| gap |<<<<<< reversed piece <<<<<<|
                  partner_low   partner_high       piece_low         piece_high = contig end

    When several qualify at one end, the longest piece is taken. If both ends have
    one (not seen so far), both are set aside, except when they are the two halves of
    one hairpin: then only the piece at the end is.
    Called by examine_contig(), which looks for copies in what is left.
    """
    end_piece_start = None      # smallest start of a qualifying piece at the end
    start_piece_end = None      # largest end of a qualifying piece at the start

    for hit in hits:
        # A fold-back shows on the reverse strand only.
        if hit.same_strand:
            continue
        # Take the query place as the piece and the subject place as its mirror image
        # (its partner). Every match comes from both sides, so each of its two places
        # is tried as the piece once.
        piece_low, piece_high = hit.query_start, hit.query_end
        partner_low, partner_high = hit.subject_low, hit.subject_high

        # Where the contig turns round at once, or within about 200 bases, BLAST often does not
        # stop there: it gives one match that runs through the piece and its mirror image, and
        # both of its places are that whole stretch. A genome of 20,000 bp followed by the same
        # genome reversed gives 1-40000 = 40000-1. The contig turns round half-way between the
        # first base of the one place and the last base of the other, here at base 20,000. At the
        # end of the contig, what follows is the piece and what comes before it the mirror image;
        # at the start, it is the other way round. (Where some bases lie between the two, half of
        # them go with the piece.) A short stretch of this kind can be part of the genome, so only
        # one of at least LONG_REPEAT_LENGTH bp counts.
        is_one_stretch = partner_low <= piece_high and piece_low <= partner_high
        if is_one_stretch and hit.length >= LONG_REPEAT_LENGTH:
            turning_point = (piece_low + partner_high) // 2
            if piece_high >= contig_length - END_TOLERANCE:
                partner_high = turning_point
                piece_low = turning_point + 1
            else:
                piece_high = turning_point
                partner_low = turning_point + 1

        # The piece reaches the contig end, and its partner ends just before it. Of
        # several such pieces, the one that starts first is the longest.
        touches_end = piece_high >= contig_length - END_TOLERANCE
        partner_just_before = (partner_high < piece_low
                               and piece_low - partner_high <= FOLD_BACK_MAXIMUM_GAP)
        if touches_end and partner_just_before:
            if end_piece_start is None or piece_low < end_piece_start:
                end_piece_start = piece_low

        # The piece reaches the contig start, and its partner starts just after it.
        # Here the piece that ends last is the longest.
        touches_start = piece_low <= 1 + END_TOLERANCE
        partner_just_after = (partner_low > piece_high
                              and partner_low - piece_high <= FOLD_BACK_MAXIMUM_GAP)
        if touches_start and partner_just_after:
            if start_piece_end is None or piece_high > start_piece_end:
                start_piece_end = piece_high

    if end_piece_start is None and start_piece_end is None:
        return None

    # A contig can be one whole hairpin: the genome, a few hundred bases, and the same genome
    # reversed. BLAST lists the match between the two halves from both sides, so each half was
    # found above as the reversed piece of the other. Both hold the same genome (apart from up to
    # END_TOLERANCE bases at their outer ends). Only the one at the end is set aside: without
    # either of them, just the few bases between them would be left. The two halves are recognised
    # by the short distance between them, which is no longer than the gap allowed between a
    # reversed piece and its mirror image.
    if end_piece_start is not None and start_piece_end is not None:
        bases_between = end_piece_start - start_piece_end - 1
        if bases_between <= FOLD_BACK_MAXIMUM_GAP:
            start_piece_end = None

    # What is left without the piece. The piece is taken to run to the very end (or
    # start) of the contig, also where the match stopped a little short of it, so
    # that no leftover bases stay behind.
    effective_start = 1
    effective_end = contig_length
    if start_piece_end is not None and end_piece_start is not None:
        side, piece_start, piece_end = "both", 1, contig_length
        effective_start = start_piece_end + 1
        effective_end = end_piece_start - 1
    elif end_piece_start is not None:
        side, piece_start, piece_end = "end", end_piece_start, contig_length
        effective_end = end_piece_start - 1
    else:
        side, piece_start, piece_end = "start", 1, start_piece_end
        effective_start = start_piece_end + 1

    return FoldBack(side, piece_start, piece_end, effective_start, effective_end)


# ── Step 2: more than one copy ────────────────────────────────────────────────

def group_by_shift(hits):
    """Group same-strand forward matches whose shifts are (nearly) equal.

    Takes in the SelfHits of the part of the contig where copies are looked for.
    Only matches whose subject place lies after their query place (shift > 0)
    are used; the mirror image of each match is ignored, so every match counts
    once. Shifts below MINIMUM_COPY_LENGTH are repeats inside the genome and are
    left out here. Returns a list of groups, smallest shift first; each group is
    a list of SelfHits. Two copies that differ in the middle give two matches with the
    same shift, which land in one group; three copies of 20,000 bp give a group with
    the shift 20,000 (neighbouring copies) and one with 40,000 (copy 1 and copy 3).
    Called by find_extra_copies(), which tries the groups in this order.
    """
    # Keep the forward matches that could be copies, and sort them by their shift. The
    # key tells sort() what to compare: "lambda hit: hit.shift" is a small function
    # written in place that gives, for a match, its shift.
    forward_hits = []
    for hit in hits:
        if hit.same_strand and hit.shift >= MINIMUM_COPY_LENGTH:
            forward_hits.append(hit)
    forward_hits.sort(key=lambda hit: hit.shift)

    # Go through them from the smallest shift to the largest. A match joins the last
    # group when its shift is within the tolerance of that group's first, smallest
    # shift; otherwise it starts a new group. (groups[-1] is the last one of the list.)
    groups = []
    for hit in forward_hits:
        if groups:
            last_group = groups[-1]
            reference_shift = last_group[0].shift
            tolerance = max(SHIFT_TOLERANCE_MINIMUM, SHIFT_TOLERANCE_SHARE * reference_shift)
            if hit.shift - reference_shift <= tolerance:
                last_group.append(hit)
                continue
        groups.append([hit])
    return groups


def union_length(intervals):
    """Total length covered by a list of (start, end) intervals, 1-based inclusive.

    Each base counts once, however many intervals hold it: (1, 100), (51, 150) and
    (201, 250) cover 200 bases, not 250. An empty list gives 0.
    Called by find_extra_copies() and nuclear_cover(), and by find_versions() and
    match_to_cut() in mito_choice.py.
    """
    covered = 0
    # The run of overlapping or touching intervals that is being put together.
    current_start = current_end = None
    # Sorted by start, so that an interval can only overlap the run before it.
    for start, end in sorted(intervals):
        if current_end is None or start > current_end + 1:
            # A gap before this interval (or no run yet): count the finished run and
            # start a new one.
            if current_end is not None:
                covered += current_end - current_start + 1
            current_start, current_end = start, end
        else:
            # It overlaps or touches the run, which then reaches to the further end.
            current_end = max(current_end, end)
    # No interval follows the last run, so it is counted here.
    if current_end is not None:
        covered += current_end - current_start + 1
    return covered


def find_extra_copies(hits, effective_start, effective_end):
    """Return a CopyCall when the examined part of the contig holds more than one copy
    of the genome, otherwise None.

    Takes in hits, the contig's matches with itself (SelfHits, from
    read_self_hits()), and the first and last base of the examined part,
    effective_start and effective_end: the contig without a reversed end piece
    (find_fold_back()), or the whole contig when it has none.
    For each group of same-shift matches, smallest shift first:
      * the copy length is the shift of the group's longest match;
      * the repeated part runs from effective_start to effective_end minus one
        copy length (the bases that occur a second time further on);
      * the group's matches, joined, must start near effective_start, end (on
        the shifted side) near effective_end, and cover at least
        MINIMUM_SPAN_COVER of the repeated part.
    The first group that passes wins. With more than two copies, the matches
    shifted by one copy and those shifted by two copies both pass; the smaller
    shift is the true copy length, which is why the groups are tried in order.
    Matches that reach outside the examined part (into a fold-back piece) are left out.
    Called by examine_contig().
    """
    # The matches inside the examined part; END_TOLERANCE lets them reach a little over
    # its two ends.
    hits_inside = []
    for hit in hits:
        inside = (hit.query_start >= effective_start - END_TOLERANCE
                  and hit.subject_high <= effective_end + END_TOLERANCE)
        if inside:
            hits_inside.append(hit)

    for group in group_by_shift(hits_inside):
        # Suppose these matches come from a second copy: the shift of the longest one is
        # then the length of one copy. (key tells max() what to compare: the lengths of
        # the matches.)
        longest_hit = max(group, key=lambda hit: hit.length)
        copy_length = longest_hit.shift
        # The repeated part: the bases that come a second time, one copy further on. They
        # run from the first base to one copy length before the last base. A contig of
        # 30,000 bp with copies of 20,000 bp, for example, holds its bases 1 to 10,000 twice.
        repeated_start = effective_start
        repeated_end = effective_end - copy_length
        repeated_length = repeated_end - repeated_start + 1
        # A shift as long as the examined part, or longer, leaves no repeated part. (Only a
        # match that reaches a little into a reversed end piece can have such a shift.)
        if repeated_length <= 0:
            continue

        # Do the matches, taken together, reach both ends of the examined part? The first
        # one must start near its first base (query side: the earlier copy), and the
        # furthest one must end near its last base (subject side: the later copy).
        pieces = drop_nested_pieces(group)
        starts_near_beginning = pieces[0].query_start <= effective_start + END_TOLERANCE
        last_subject_end = max(hit.subject_end for hit in pieces)
        reaches_end = last_subject_end >= effective_end - END_TOLERANCE

        # Count only the part of each match that lies in the repeated part, and work
        # out which share of the repeated part (0 to 1) the matches cover together.
        clipped = []
        for hit in pieces:
            clipped_start = max(hit.query_start, repeated_start)
            clipped_end = min(hit.query_end, repeated_end)
            if clipped_end >= clipped_start:
                clipped.append((clipped_start, clipped_end))
        cover = union_length(clipped) / repeated_length

        if starts_near_beginning and reaches_end and cover >= MINIMUM_SPAN_COVER:
            # More than one copy. The identity between the copies is the mean of the
            # pieces' identities, in which each piece counts by its length. The
            # stretches where the copies differ lie between the pieces, so they do not
            # lower it.
            total_length = sum(hit.length for hit in pieces)
            identity = sum(hit.length * hit.identity for hit in pieces) / total_length
            stretches = differing_stretches(pieces)
            # The length of the first copy is the shift before any difference, that of
            # the last copy the shift after every difference (see CopyCall).
            first_piece = pieces[0]
            last_piece = max(pieces, key=lambda hit: hit.subject_end)
            first_copy_length = first_piece.subject_start - first_piece.query_start
            last_copy_length = last_piece.subject_end - last_piece.query_end
            return CopyCall(copy_length, pieces, identity, stretches,
                            first_copy_length, last_copy_length)
    return None


def drop_nested_pieces(group):
    """Return the group's matches sorted by query_start, without those that lie
    entirely inside another match of the group.

    Such a match can come from a short repeat inside the genome whose two places lie
    close together. The first place in copy 1 then also matches the second place in
    copy 2, at nearly the shift of the copies: with copies of 20,000 bp and places
    50 bp apart, the shift is 20,050. So the match joins the group although it lies
    inside a large one (two 192 bp matches inside the 16.6 kb match of GXU-8616, for
    example). It adds nothing to the cover, and its lower identity would make the
    copies look less alike than they are. It would also open a false gap in
    differing_stretches(), which compares each piece with the next one only.
    Takes in one group of group_by_shift(). Called by find_extra_copies().
    """
    # Sort by the first base; of two matches that start at the same base, the longer
    # one comes first (the minus sign turns the order of the last bases round). A
    # match can then only lie inside one that came before it.
    by_start = sorted(group, key=lambda hit: (hit.query_start, -hit.query_end))
    kept = []
    for hit in by_start:
        # Compare it with every match kept so far, and keep it when it lies in none.
        is_nested = False
        for other in kept:
            if other.query_start <= hit.query_start and hit.query_end <= other.query_end:
                is_nested = True
                break
        if not is_nested:
            kept.append(hit)
    return kept


def differing_stretches(pieces):
    """Return the gaps between consecutive joined pieces as Stretch objects.

    Each gap has two versions: the bases of copy 1 between two pieces, and the
    bases of the later copy that stand in the same place. A gap counts when
    either version holds bases, so an insertion in one copy is found as well as
    a replacement (GXU-8616: 558 bp in each copy). Overlapping pieces (BLAST
    sometimes reports a little overlap) leave no gap on that side. The pieces come
    from drop_nested_pieces(): sorted by their place in copy 1, where none lies inside
    another, so in copy 1 each one ends further on than the one before it. (In the later
    copy a short piece can end before the end of the one in front of it.)
    A single piece has no gap and gives an empty list.
    Called by find_extra_copies().
    """
    stretches = []
    # zip() pairs each piece with the next one (pieces[1:] is every piece but the first).
    for earlier, later in zip(pieces, pieces[1:]):
        # How many bases lie between the two pieces, in copy 1 (the query side) and in
        # the later copy (the subject side). In GXU-8616 the pieces end at 16,638 and
        # 41,235 and go on at 17,197 and 41,794: 558 bases on either side. Zero or
        # less means that the pieces touch or overlap there.
        copy1_gap = later.query_start - earlier.query_end - 1
        copy2_gap = later.subject_start - earlier.subject_end - 1
        if copy1_gap > 0 or copy2_gap > 0:
            # The gap as first and last base. max(..., 0) counts an overlap as no
            # bases, and the end is then one less than the start: an empty version.
            copy1_start = earlier.query_end + 1
            copy1_end = copy1_start + max(copy1_gap, 0) - 1
            copy2_start = earlier.subject_end + 1
            copy2_end = copy2_start + max(copy2_gap, 0) - 1
            stretches.append(Stretch(copy1_start, copy1_end, copy2_start, copy2_end))
    return stretches


# ── Step 3: the longest repeat that is not a copy ─────────────────────────────

def is_whole_copies_apart(hit, copy_length):
    """True when a same-strand match is shifted by one, two or more whole copies.

    With two copies and a bit, the start of copy 1 also matches the start of
    copy 3, two copies further on. Such matches are part of the repeated genome,
    not repeats inside it. With copies of 20,000 bp, a shift of 40,000 is two copies;
    a shift of 47,000 is not a whole number of copies, and a shift of 5,000 is less
    than one copy: both are repeats inside the genome.
    Called by longest_internal_repeat().
    """
    # The nearest whole number of copies, then how far the shift is from exactly that,
    # with the same tolerance as in group_by_shift().
    copies_apart = round(hit.shift / copy_length)
    if copies_apart < 1:
        return False
    expected_shift = copies_apart * copy_length
    tolerance = max(SHIFT_TOLERANCE_MINIMUM, SHIFT_TOLERANCE_SHARE * expected_shift)
    return abs(hit.shift - expected_shift) <= tolerance


def longest_internal_repeat(hits, copy_call, fold_back):
    """Return the longest match that belongs neither to the repeated genome nor to
    the fold-back (a SelfHit), or None. Reported so that a reader can see that a
    repeat was looked at and left alone; a long one is flagged (long_repeat).

    Takes in hits, the contig's matches with itself, and what the first two steps
    found: a CopyCall and a FoldBack, or None for either. In a B05.10 contig of one
    copy, for example, it finds the genome's own 480 bp repeat.
    Called by examine_contig(). table_row() writes the repeat in the column
    longest_internal_repeat, and decide_cut() raises the flag.
    """
    best = None
    for hit in hits:
        # Each repeat appears twice (once from each side): count it once, on the row
        # where the query is the earlier place. This is the test for the same strand.
        if hit.same_strand and hit.shift <= 0:
            continue
        # The copies of the genome themselves, one or more copy lengths apart.
        if copy_call is not None and hit.same_strand:
            if is_whole_copies_apart(hit, copy_call.copy_length):
                continue
        # The same "count it once" for the reverse strand.
        if not hit.same_strand and hit.query_start > hit.subject_low:
            continue
        if fold_back is not None and not hit.same_strand:
            # A reverse-strand match that reaches into a reversed end piece is the
            # fold-back itself, not a repeat of the genome. The pieces are the bases
            # outside effective_start..effective_end, so this works for a piece at
            # one end and for pieces at both ends alike.
            reaches_into_piece = (hit.query_start < fold_back.effective_start
                                  or hit.subject_low < fold_back.effective_start
                                  or hit.query_end > fold_back.effective_end
                                  or hit.subject_high > fold_back.effective_end)
            if reaches_into_piece:
                continue
        if best is None or hit.length > best.length:
            best = hit
    return best


def examine_contig(contig_length, hits):
    """Run the three steps on one contig and return its Findings.

    Takes in the contig's length and its matches with itself (the contig's list of
    read_self_hits(), empty when it has no second match). The sequence itself is not
    needed.
    The fold-back comes first, because the copy check must look at the contig
    without the reversed piece; the internal repeat comes last, because it is
    whatever the first two steps did not explain.
    Called by cut() for each mitochondrial contig, and by measure() in mito_choice.py
    for the new assembly.
    """
    # Step 1, and the part of the contig that is left for step 2: the contig without
    # the reversed piece, or the whole contig when there is none.
    fold_back = find_fold_back(hits, contig_length)
    if fold_back is not None:
        effective_start = fold_back.effective_start
        effective_end = fold_back.effective_end
    else:
        effective_start = 1
        effective_end = contig_length

    # Step 2 looks for more than one copy (or overlapping ends) in that part; step 3 for
    # the longest repeat that the first two steps leave unexplained.
    copy_call = find_extra_copies(hits, effective_start, effective_end)
    repeat = longest_internal_repeat(hits, copy_call, fold_back)
    return Findings(contig_length, fold_back, copy_call, repeat,
                    effective_start, effective_end)


# ── The cut: which copy to keep, or none ──────────────────────────────────────

def nuclear_cover(nuclear_places, start, end):
    """The share of the bases start..end that the nuclear matches cover (0 to 1).

    Takes in nuclear_places, the places of this contig that BLAST matched to the
    nuclear genome, [(start, end), ...] (read_nuclear_hits()), and one version of a
    differing stretch as its first and last base. In GXU-8616 the place 16639-17195
    covers 557 of the 558 bases 16639-17196: 0.998.
    An empty version (end < start) has nothing to cover and gives 0.
    Called by nuclear_match().
    """
    length = end - start + 1
    if length <= 0:
        return 0.0
    # Keep the part of each match that lies in start..end: from the later of the two
    # starts to the earlier of the two ends. A match beside the stretch has no such
    # part (its end would come before its start).
    clipped = []
    for match_start, match_end in nuclear_places:
        clipped_start = max(match_start, start)
        clipped_end = min(match_end, end)
        if clipped_end >= clipped_start:
            clipped.append((clipped_start, clipped_end))
    return union_length(clipped) / length


def nuclear_match(stretch, nuclear_places):
    """Say which version of a differing stretch matches the nuclear genome.

    Where the copies differ, one version can be nuclear DNA that the assembler joined
    into the mitochondrial contig. That version then matches the nuclear genome, and
    the other one, the mitochondrial sequence, does not.
    Takes in a Stretch and the contig's nuclear matches (read_nuclear_hits()).
    Returns copy1, copy2, both or neither; or not_tested when both versions are
    shorter than SHORTEST_TESTABLE_STRETCH, too short for BLAST to match reliably.
    Called by decide_cut(), which keeps the copy without the nuclear DNA; the word is
    also written in the table's column nuclear_match.
    """
    if stretch.longer_length < SHORTEST_TESTABLE_STRETCH:
        return "not_tested"
    # A version counts as nuclear when enough of its bases are matched.
    copy1_cover = nuclear_cover(nuclear_places, stretch.copy1_start, stretch.copy1_end)
    copy2_cover = nuclear_cover(nuclear_places, stretch.copy2_start, stretch.copy2_end)
    copy1_is_nuclear = copy1_cover >= NUCLEAR_MINIMUM_COVER
    copy2_is_nuclear = copy2_cover >= NUCLEAR_MINIMUM_COVER
    if copy1_is_nuclear and copy2_is_nuclear:
        return "both"
    if copy1_is_nuclear:
        return "copy1"
    if copy2_is_nuclear:
        return "copy2"
    return "neither"


def scattered_differences(copy_call):
    """About how many bases differ between the copies outside the long stretches.

    Two sources: the differences inside the joined pieces, worked out from BLAST's
    identity and the length of the match (99.998 % over 40,612 bp is 0.8, so about
    one base), and the differing stretches too short to test. The number is an
    estimate, because BLAST gives the identity with three decimals only; in a very
    long match a single difference can round away altogether (BLAST then prints
    100.000) and is not counted.
    Takes in the contig's CopyCall. Called by decide_cut() in the last of its five cases,
    when it keeps one of the copies: any difference raises the flag copies_not_identical,
    and the number goes into the sentence of that flag. (In illumina mode only identical
    ends are cut, so there is nothing to count.)
    """
    inside_pieces = 0.0
    for hit in copy_call.pieces:
        inside_pieces += hit.length * (100.0 - hit.identity) / 100.0
    # A short stretch counts with the length of its longer version.
    in_short_stretches = 0
    for stretch in copy_call.differing_stretches:
        if stretch.longer_length < SHORTEST_TESTABLE_STRETCH:
            in_short_stretches += stretch.longer_length
    # A safeguard: an identity below 100 % never gives 0 differences.
    count = round(inside_pieces) + in_short_stretches
    if count == 0 and inside_pieces > 0:
        count = 1
    return count


def fold_back_text(fold_back):
    """The reversed piece as the table writes it: "end 123369-139240 (15872 bp)".

    With a piece at each end, both are named:
    "start 1-5000 (5000 bp) and end 95001-100000 (5000 bp)".
    Takes in a FoldBack. Called by table_row() for the column fold_back, and by
    describe() and flags_for_what_is_left() for their sentences.
    """
    # The two pieces are the bases before effective_start and after effective_end.
    if fold_back.side == "both":
        start_piece_end = fold_back.effective_start - 1
        end_piece_start = fold_back.effective_end + 1
        end_piece_length = fold_back.piece_end - fold_back.effective_end
        return (f"start 1-{start_piece_end} ({start_piece_end} bp) and "
                f"end {end_piece_start}-{fold_back.piece_end} ({end_piece_length} bp)")
    piece_length = fold_back.piece_end - fold_back.piece_start + 1
    return f"{fold_back.side} {fold_back.piece_start}-{fold_back.piece_end} ({piece_length} bp)"


def flags_for_what_is_left(findings, reason, first_copy):
    """The flags of a contig that is written as it came although the check found
    something to cut: what is still in it, each with `reason` (why it was not
    cut), and the bases that one copy would be, so that a reader can take them
    from the uncut file. Returns (flags, sentences).

    Takes in the contig's Findings, the reason as the end of a sentence, and
    first_copy, the first and last base of the first copy, for example (1, 82369);
    None when the contig has a reversed piece only, where it is not needed.
    Returns two lists of the same length, for example (["extra_copy_not_removed"],
    ["the contig still holds 1.49 copies of the genome: ..."]).
    Called by decide_cut() whenever its action is not_cut.
    """
    flags = []
    sentences = []
    # The duplicated part, if there is one: overlapping ends or more than one copy.
    verdict = findings.verdict
    if verdict == "overlapping_ends":
        flags.append("end_overlap_not_removed")
        sentences.append(f"the two ends still overlap by {findings.duplicated_bp} bp: {reason}. "
                         f"One copy would be bases {first_copy[0]}-{first_copy[1]}.")
    elif verdict == "more_than_one_copy":
        copies = findings.effective_length / findings.copy_call.copy_length
        flags.append("extra_copy_not_removed")
        sentences.append(f"the contig still holds {copies:.2f} copies of the genome: {reason}. "
                         f"One copy would be bases {first_copy[0]}-{first_copy[1]}.")
    # The reversed piece, if there is one; a contig can have both.
    if findings.fold_back is not None:
        flags.append("reversed_piece_not_removed")
        sentence = (f"the reversed piece at the {fold_back_text(findings.fold_back)} "
                    f"is still in the contig: {reason}.")
        # With a second copy, the sentence above already gives the bases of one copy,
        # and they leave the piece out. Without one, this sentence gives them.
        if findings.copy_call is None:
            sentence += (f" Without it the contig would be bases {findings.effective_start}-"
                         f"{findings.effective_end}.")
        sentences.append(sentence)
    return flags, sentences


def decide_cut(findings, nuclear_places, circular_by_assembler, cuts, contig_count):
    """Decide what to keep of one contig, and what to flag.

    Takes in:  the contig's Findings (examine_contig); the places of the contig
               that match the nuclear genome (read_nuclear_hits); the assembler's
               circle mark (True, False, or None when there is none); the --cuts
               setting: all, or exact_end_overlaps in illumina mode; and the
               number of mitochondrial contigs in the sample.
    Does:      picks one of three actions, by the rules in HOW THE CUT IS DECIDED
               at the top of this file:
                 unchanged        one copy: nothing to cut
                 cut_to_one_copy  one copy is kept, the rest dropped
                 not_cut          the check found something to cut, but the
                                  evidence is not clear enough; the contig is
                                  written as it came
               and collects the flags, each with one plain sentence.
    Produces:  a Decision. cut() writes the bases it names to the one-copy file and
               prints its flags; describe() and table_row() write it into the table.
    Called by cut(), once for each mitochondrial contig.
    """
    copy_call = findings.copy_call
    fold_back = findings.fold_back
    verdict = findings.verdict
    flags = []
    sentences = []

    # The two places where one whole copy lies: from the first base of the contig
    # (the first copy) or ending at its last base (the last copy). With a fold-back,
    # "first base" and "last base" mean those of the contig without the piece. In a
    # contig of 1.5 copies the last copy starts half-way through the first one. Each
    # place is written as (first base, last base), counted from 1.
    first_copy = None
    last_copy = None
    if copy_call is not None:
        first_copy = (findings.effective_start,
                      findings.effective_start + copy_call.first_copy_length - 1)
        last_copy = (findings.effective_end - copy_call.last_copy_length + 1,
                     findings.effective_end)

    # Which version of each differing stretch matches the nuclear genome: one word per
    # stretch, for example ["copy1"]. The table shows them in every case; only the
    # last of the five cases below uses them to decide.
    nuclear_matches = []
    if copy_call is not None:
        for stretch in copy_call.differing_stretches:
            nuclear_matches.append(nuclear_match(stretch, nuclear_places))

    # Start from "nothing to cut": the whole contig is written.
    action = "unchanged"
    kept = (1, findings.length)

    # Five cases; the first one that fits decides.
    #   1. one copy                      nothing to cut
    #   2. illumina mode                 only an exact overlap of the two ends is cut
    #   3. one copy + a reversed piece   the piece is cut off
    #   4. the copies are too different  nothing is cut
    #   5. the copies agree well enough  one copy is kept, unless they differ over a long
    #                                    stretch and the nuclear genome does not tell
    #                                    which version is right
    if verdict == "one_copy":
        pass    # nothing to cut: the whole contig is written, as set just above

    elif cuts == "exact_end_overlaps":
        # Illumina mode: only two ends that overlap exactly are trimmed. "Exactly"
        # means one BLAST match at 100 % identity that covers the whole overlap,
        # from the first base of the contig to its last. The B05.10 contig of
        # 82,466 bp is one: its first 127 bases are also its last 127.
        exact_overlap = False
        if verdict == "overlapping_ends" and fold_back is None and len(copy_call.pieces) == 1:
            piece = copy_call.pieces[0]
            exact_overlap = (piece.identity == 100.0
                             and piece.query_start == 1
                             and piece.subject_end == findings.length)
        if exact_overlap:
            action = "cut_to_one_copy"
            kept = first_copy
        else:
            # Anything else SPAdes should not have made: leave the contig and flag it.
            action = "not_cut"
            reason = "in illumina mode FunFlux removes only an exact overlap of the two ends"
            if verdict == "overlapping_ends" and fold_back is None:
                reason += f", and these ends are {copy_call.identity:.3f} % identical"
            more_flags, more_sentences = flags_for_what_is_left(findings, reason, first_copy)
            flags += more_flags
            sentences += more_sentences

    elif copy_call is None:
        # One copy with a reversed piece at an end: drop the piece.
        action = "cut_to_one_copy"
        kept = (findings.effective_start, findings.effective_end)

    elif copy_call.identity < MINIMUM_CUT_IDENTITY:
        # The "copies" are too different to be copies of one genome: leave the contig as
        # it came, and flag what is still in it.
        action = "not_cut"
        reason = (f"the copies are only {copy_call.identity:.3f} % identical, more different "
                  "than an assembler's errors would make them")
        more_flags, more_sentences = flags_for_what_is_left(findings, reason, first_copy)
        flags += more_flags
        sentences += more_sentences

    else:
        # The copies agree well enough. Long differing stretches decide which copy
        # is kept; without any, the first copy is kept.
        # tested: the answers for the long stretches (copy1, copy2, both or neither).
        # stretch_list: the same stretches as text, for the sentences below.
        tested = []
        for word in nuclear_matches:
            if word != "not_tested":
                tested.append(word)
        stretch_texts = []
        for stretch in copy_call.differing_stretches:
            if stretch.longer_length >= SHORTEST_TESTABLE_STRETCH:
                stretch_texts.append(stretch.text())
        stretch_list = ", ".join(stretch_texts)

        if not tested:
            # No long stretch: the copies differ at most at scattered bases and over
            # stretches shorter than SHORTEST_TESTABLE_STRETCH. Keep the first copy.
            action = "cut_to_one_copy"
            kept = first_copy
        elif all(word == "copy1" for word in tested):
            # In every long stretch only copy 1's version is nuclear DNA: keep the last
            # copy, which does not hold it.
            action = "cut_to_one_copy"
            kept = last_copy
            flags.append("copies_differ")
            sentences.append(
                f"the copies differ at {stretch_list} (each written as copy 1's bases = the "
                "later copy's bases), and only copy 1's "
                "version matches the nuclear genome: it is nuclear DNA joined into the contig, "
                f"so the last copy (bases {last_copy[0]}-{last_copy[1]}) was kept. The matches are "
                "in mitochondrial_nuclear_hits.tsv.")
        elif all(word == "copy2" for word in tested):
            # In every long stretch only the later copy's version is nuclear DNA: keep
            # the first copy.
            action = "cut_to_one_copy"
            kept = first_copy
            flags.append("copies_differ")
            sentences.append(
                f"the copies differ at {stretch_list} (each written as copy 1's bases = the "
                "later copy's bases), and only the later "
                "copy's version matches the nuclear genome: it is nuclear DNA joined into the "
                f"contig, so the first copy (bases {first_copy[0]}-{first_copy[1]}) was kept. The "
                "matches are in mitochondrial_nuclear_hits.tsv.")
        else:
            # Both versions match the nuclear genome, or neither does, or two stretches
            # point to different copies: nothing shows which copy is right, so nothing
            # is cut, and the sentence names both copies for the reader to compare.
            action = "not_cut"
            flags.append("copies_differ")
            sentences.append(
                f"the copies differ at {stretch_list} (each written as copy 1's bases = the "
                "later copy's bases), and the nuclear genome "
                f"does not show which version is right (nuclear match: {', '.join(tested)}). One "
                f"copy would be bases {first_copy[0]}-{first_copy[1]} or "
                f"{last_copy[0]}-{last_copy[1]}.")
            reason = "the copies differ and FunFlux could not tell which one is right"
            more_flags, more_sentences = flags_for_what_is_left(findings, reason, first_copy)
            flags += more_flags
            sentences += more_sentences

        # One copy was kept. At a scattered difference the dropped copy holds another
        # base, and nothing here tells which of the two is right.
        if action == "cut_to_one_copy":
            differences = scattered_differences(copy_call)
            if differences > 0:
                flags.append("copies_not_identical")
                sentences.append(
                    f"the copies differ at about {differences} scattered base(s), so at those "
                    "places the kept copy may hold the wrong base; polishing the one-copy "
                    "sequence with the reads would settle them.")

    # The last three flags are looked at for every contig, whatever was decided above.
    # A long repeat that the copy check and the fold-back check left unexplained. In a
    # direct repeat both places read in the same direction, in an inverted one they do not.
    if findings.repeat is not None and findings.repeat.length >= LONG_REPEAT_LENGTH:
        strand_word = "direct" if findings.repeat.same_strand else "inverted"
        flags.append("long_repeat")
        sentences.append(
            f"the contig holds a {findings.repeat.length} bp {strand_word} repeat that is "
            "neither a whole copy nor a reversed end piece: it may be part of an extra copy "
            "that differs too much to be recognised, or a real repeat of the genome.")

    # Is the genome shown to be a closed circle? The assembler's mark counts first;
    # otherwise overlapping ends or a second copy show that the sequence runs on from
    # its end into its start.
    if circular_by_assembler:
        circle = "closed_by_assembler"
    elif verdict in ("overlapping_ends", "more_than_one_copy"):
        circle = "shown_by_repeat"
    else:
        circle = "not_shown"
        flags.append("circle_not_shown")
        sentences.append(
            "neither the assembler nor the sequence shows that this contig closes into a "
            "circle, so the mitochondrial genome in it may be incomplete.")

    # More than one mitochondrial contig in the sample: every one of them is flagged.
    if contig_count > 1:
        flags.append("several_mitochondrial_contigs")
        sentences.append(
            f"the sample has {contig_count} mitochondrial contigs: the genome may be in "
            "pieces, or one contig may be another version of the same genome.")

    return Decision(action, kept[0], kept[1], circle, nuclear_matches, flags, sentences)


# ── One contig, one row ───────────────────────────────────────────────────────

def describe(name, findings, decision):
    """One plain sentence for the log and the note column: what the check found
    in the contig, and what was done with it. For example:
    "ptg000011c (49194 bp): 2.00 copies of 24597 bp (100.000 % identical, 2 piece(s)
    joined); cut to one copy, bases 24598-49194 (24597 bp)."

    Takes in the contig's name, its Findings (examine_contig()) and its Decision
    (decide_cut()). Called by cut() for the NOTE line, and by table_row() for the
    start of the note column.
    """
    copy_call = findings.copy_call
    # What was found: the part before the semicolon.
    verdict = findings.verdict
    if verdict == "one_copy":
        found = "one copy"
    elif verdict == "fold_back":
        found = f"one copy with a reversed piece at the {fold_back_text(findings.fold_back)}"
    elif verdict == "overlapping_ends":
        found = f"the two ends overlap by {findings.duplicated_bp} bp"
    else:
        copies = findings.effective_length / copy_call.copy_length
        found = (f"{copies:.2f} copies of {copy_call.copy_length} bp "
                 f"({copy_call.identity:.3f} % identical, {len(copy_call.pieces)} piece(s) joined)")
        if findings.fold_back is not None:
            found += f" and a reversed piece at the {fold_back_text(findings.fold_back)}"

    # What was done with it: the part after the semicolon.
    if decision.action == "unchanged":
        done = "kept as it is"
    elif decision.action == "cut_to_one_copy":
        kept_length = decision.kept_end - decision.kept_start + 1
        done = (f"cut to one copy, bases {decision.kept_start}-{decision.kept_end} "
                f"({kept_length} bp)")
    else:
        done = "not cut (see the warnings)"
    return f"{name} ({findings.length} bp): {found}; {done}."


def table_row(name, findings, decision):
    """Return the contig's table row as a dictionary of text, one entry per column
    of TABLE_COLUMNS: {"contig": "ptg000011c", "length": "49194", ...}.

    Takes in the contig's name, its Findings (examine_contig()) and its Decision
    (decide_cut()), and turns their numbers into text: identities with three
    decimals, the number of copies with two. A column that does not apply to the
    contig (copy_identity for one copy, for example) stays empty.
    Called by cut(). write_table() writes all the rows at the end.
    """
    copy_call = findings.copy_call
    # Start with every column empty; the steps below fill the ones that apply.
    row = {column: "" for column in TABLE_COLUMNS}
    row["contig"] = name
    row["length"] = str(findings.length)
    row["verdict"] = findings.verdict
    row["joined_pieces"] = "0"

    # The copies: how many, how long, how much alike, and where they differ. Several
    # stretches are separated by semicolons, and nuclear_match has one word for each
    # of them in the same order. A contig of one copy gets its own length, without a
    # reversed end piece, as the length of one copy.
    if copy_call is not None:
        row["copies"] = f"{findings.effective_length / copy_call.copy_length:.2f}"
        row["copy_length"] = str(copy_call.copy_length)
        row["duplicated_bp"] = str(findings.duplicated_bp)
        row["copy_identity"] = f"{copy_call.identity:.3f}"
        row["joined_pieces"] = str(len(copy_call.pieces))
        stretch_texts = []
        for stretch in copy_call.differing_stretches:
            stretch_texts.append(stretch.text())
        row["differing_stretches"] = ";".join(stretch_texts)
        row["nuclear_match"] = ";".join(decision.nuclear_matches)
    else:
        row["copies"] = "1.00"
        row["copy_length"] = str(findings.effective_length)
        row["duplicated_bp"] = "0"

    # The reversed end piece and the longest repeat, where there is one. A repeat reads
    # like "480 bp direct, 1188-1667 = 27670-28149"; "inverted" means that its second
    # place lies on the reverse strand and is written from high to low.
    if findings.fold_back is not None:
        row["fold_back"] = fold_back_text(findings.fold_back)
    if findings.repeat is not None:
        repeat = findings.repeat
        strand_word = "direct" if repeat.same_strand else "inverted"
        row["longest_internal_repeat"] = (
            f"{repeat.length} bp {strand_word}, {repeat.query_start}-{repeat.query_end}"
            f" = {repeat.subject_start}-{repeat.subject_end}")

    # What was decided, and which bases of the contig were written.
    row["circle"] = decision.circle
    row["action"] = decision.action
    row["kept_start"] = str(decision.kept_start)
    row["kept_end"] = str(decision.kept_end)
    row["final_length"] = str(decision.kept_end - decision.kept_start + 1)
    row["flags"] = ",".join(decision.flags)

    # The note: the sentence of describe(), then each flag with its own sentence.
    # zip() pairs the first flag with the first sentence, and so on.
    note_parts = [describe(name, findings, decision)]
    for flag, sentence in zip(decision.flags, decision.sentences):
        note_parts.append(f"{flag}: {sentence}")
    row["note"] = " ".join(note_parts)
    return row


# ── Writing the outputs ───────────────────────────────────────────────────────

def make_parent_folder(path):
    """Make the folder a file will be written into, if it is not there yet.

    os.path.dirname() gives the folder part of the path; it is empty for a bare file
    name, and then there is nothing to make. A folder that is already there is fine
    (exist_ok=True).
    Called by write_fasta() and write_table(), by run() and write_table() in
    mito_choice.py, and by write_table() in mito_opening.py.
    """
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_fasta(path, records):
    """Write (header line, sequence) pairs, 80 bases per line, as the split step
    does. An empty list gives an empty file.

    Called by cut() with every contig, cut to one copy or as it came, by run() in
    mito_choice.py with the new assembly (or an empty list for a sample without a
    mitochondrial contig), and by main() in mito_opening.py with every contig, a circle
    opened just before cox1 where that gene was found.
    """
    make_parent_folder(path)
    with open(path, "w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            # start is 0, 80, 160, ...; each line takes the 80 bases from there, and the
            # last line whatever is left.
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def write_table(path, rows):
    """Write mitochondrial_copies.tsv: a header line, then one row per contig.

    rows are the dictionaries table_row() made (column name -> text), and the columns
    come out in the order of TABLE_COLUMNS. Without any mitochondrial contig rows is
    empty and the table holds its header line alone, so the rules that read it always
    find a file with the columns they expect. Called by cut().
    """
    make_parent_folder(path)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TABLE_COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# ── The subcommand ────────────────────────────────────────────────────────────

def cut(args):
    """Read the inputs, decide each contig, and write the contigs and the table.

    Takes in args, the values of the command-line options (build_parser() lists them):
    args.contigs holds what was given after --contigs, and so on.
    Does, for each mitochondrial contig: the copy check (examine_contig()), the
    decision what to keep (decide_cut()), and the cut itself, which takes the kept
    bases out of the sequence.
    Produces the one-copy file and the table; DATA FLOW at the top of this file says
    which steps read them. main() starts it for the subcommand "cut".

    Every line meant for the person running the workflow starts with
    "[FunFlux] NOTE", "[FunFlux] WARNING" or "[FunFlux] ERROR", then
    "cut_mitochondria_to_one_copy <sample>:", so that the rule can copy those
    lines from the log to the console: one NOTE sentence per contig, one WARNING
    per flag, or one ERROR line when an input cannot be used.
    """
    rule_and_sample = f"cut_mitochondria_to_one_copy {args.sample}:"
    note_prefix = f"[FunFlux] NOTE {rule_and_sample}"
    warning_prefix = f"[FunFlux] WARNING {rule_and_sample}"
    error_prefix = f"[FunFlux] ERROR {rule_and_sample}"

    # A file that cannot be opened (OSError) or a line that cannot be read
    # (ValueError: a short BLAST line, text in a BLAST column that should hold a
    # number, a report without its columns) stops the script with one line that
    # says which file and why. (sys.exit() with a text prints it and ends the script
    # with exit status 1, which makes the rule fail.)
    try:
        contigs = read_fasta(args.contigs)
        hits_by_contig = read_self_hits(args.self_hits)
        nuclear_by_contig = read_nuclear_hits(args.nuclear_hits)
        circles = read_assembler_circles(args.screen_report)
    except (OSError, ValueError) as error:
        sys.exit(f"{error_prefix} {error}")

    # Both hit tables must have been made from these contigs. Each round of the loop
    # takes one table: its path, for the message, and what was read from it. set(a) -
    # set(b) leaves the names in the table that the FASTA file does not have. (In the
    # self-hit table only a contig with a second match is looked at, because
    # read_self_hits() leaves out a contig that has the trivial match alone.)
    for table_path, named_contigs in ((args.self_hits, hits_by_contig),
                                      (args.nuclear_hits, nuclear_by_contig)):
        unknown = sorted(set(named_contigs) - set(contigs))
        if unknown:
            sys.exit(f"{error_prefix} the hit table {table_path} names contig(s) that are not "
                     f"in {args.contigs}: {', '.join(unknown)}. Were both made from the same file?")

    # One contig after the other, in the order of the FASTA file. get(name, []) gives a
    # contig that is not in a hit table an empty list of matches, and circles.get(name)
    # gives None when the assembler left no mark.
    rows = []
    one_copy_records = []
    for name, (header, sequence) in contigs.items():
        findings = examine_contig(len(sequence), hits_by_contig.get(name, []))
        decision = decide_cut(findings, nuclear_by_contig.get(name, []), circles.get(name),
                              args.cuts, len(contigs))
        # A safeguard: the kept bases must lie inside the contig. If they did not, Python
        # would quietly cut the wrong ones (a slice that starts below 0 counts from the
        # end, one that ends too far on just stops at the end), so the script stops
        # instead.
        if not 1 <= decision.kept_start <= decision.kept_end <= len(sequence):
            sys.exit(f"{error_prefix} {name}: the bases to keep, {decision.kept_start}-"
                     f"{decision.kept_end}, do not lie inside the contig (1-{len(sequence)}). "
                     "This is a fault in mito_copies.py; please report it.")
        rows.append(table_row(name, findings, decision))
        # Python counts from 0 and leaves out the end of a slice, so bases
        # kept_start..kept_end (1-based, inclusive) are [kept_start - 1 : kept_end].
        kept_sequence = sequence[decision.kept_start - 1:decision.kept_end]
        one_copy_records.append((header, kept_sequence))
        # The lines for the log and the console: what was found and done, then the flags.
        print(f"{note_prefix} {describe(name, findings, decision)}")
        for flag, sentence in zip(decision.flags, decision.sentences):
            print(f"{warning_prefix} {name}: {flag}: {sentence}")
    # No contig in the input: none was confirmed, or mitochondria.mode is off (nothing was
    # screened) or report (the screen's table can then show a confirmed contig that stayed
    # in the assembly). The words "set apart" fit every case.
    if not rows:
        print(f"{note_prefix} no mitochondrial contig was set apart, so the one-copy FASTA is "
              "empty and the table holds its header only.")

    # Both files are written last, when every contig has been decided.
    write_fasta(args.one_copy_fasta, one_copy_records)
    write_table(args.table, rows)


def build_parser():
    """The command line: the subcommand "cut" and its options, all of which rule
    cut_mitochondria_to_one_copy gives.

    A subcommand is the word after the script's name that says what to do (python
    mito_copies.py cut --contigs ...); this script has one. The first line of the
    text at the top of the file is shown as the description in --help.
    Called by main().
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    subcommands = parser.add_subparsers(dest="command", required=True)
    cut_parser = subcommands.add_parser(
        "cut", help="cut each mitochondrial contig to one copy; one table row per contig")
    # The inputs: the contigs, the two BLAST tables and the screen's report.
    cut_parser.add_argument("--contigs", required=True,
                            help="the mitochondrial contigs before the cut, as they are in the "
                                 "finished assembly (contigs_mitochondrial_uncut.fasta)")
    cut_parser.add_argument("--self-hits", required=True,
                            help="blastn of those contigs against themselves, -outfmt "
                                 "'6 qseqid sseqid qstart qend sstart send length pident qlen'")
    cut_parser.add_argument("--nuclear-hits", required=True,
                            help="blastn of the same contigs against the nuclear genome "
                                 "(contigs_final.fasta), with the same columns")
    cut_parser.add_argument("--screen-report", required=True,
                            help="the mitochondrion screen's report (mitochondrial_screen.tsv), "
                                 "read for its assembler_circular column")
    # Which cuts are allowed (MITO_CUTS in rules/shared/00_common.smk).
    cut_parser.add_argument("--cuts", required=True, choices=["all", "exact_end_overlaps"],
                            help="all: make every cut the evidence supports; exact_end_overlaps "
                                 "(illumina mode): remove only an exact overlap of the two ends")
    # The outputs, and the sample's name for the messages.
    cut_parser.add_argument("--table", required=True, help="the table to write")
    cut_parser.add_argument("--one-copy-fasta", required=True,
                            help="the contigs to write, one copy each or as they came "
                                 "(contigs_mitochondrial_cut.fasta)")
    cut_parser.add_argument("--sample", required=True,
                            help="the sample name, written in every line for the console")
    # Store the function that does the work of this subcommand with its options;
    # main() calls it as args.function.
    cut_parser.set_defaults(function=cut)
    return parser


def main():
    """Read the command line and run the function of the subcommand, cut()."""
    args = build_parser().parse_args()
    args.function(args)


# True when this file is run as a script. When mito_choice.py, mito_opening.py or a test
# imports it, only its functions are wanted, and nothing runs.
if __name__ == "__main__":
    main()

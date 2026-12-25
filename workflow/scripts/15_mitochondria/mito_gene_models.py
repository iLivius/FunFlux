#!/usr/bin/env python3
"""Gene models of the protein genes of a mitochondrial genome, from miniprot.

NEW in FunFlux 2.2.0. Not run on its own: mito_annotation.py (rule
annotate_mitochondrion, 15_mitochondria.smk) imports it, and mito_opening.py (rule
open_mitochondrion_at_cox1), which needs the place of one gene. It turns miniprot's
alignments of reference proteins into one model per gene, with its exons and
introns, and works out the lines of the splice-site file that miniprot is given. Those
two scripts write that file and start miniprot. mito_files.py imports two small functions
of this script, to_contig() and bases_to_complete_codon().
"""

# =============================================================================
# WHAT A GENE MODEL IS, AND WHY IT NEEDS MORE THAN AN ALIGNMENT
# =============================================================================
# A fungal mitochondrial genome carries 14 or 15 protein genes: three subunits of
# ATP synthase (atp6, atp8, atp9), cytochrome b (cob), three subunits of
# cytochrome c oxidase (cox1, cox2, cox3), seven subunits of complex I (nad1 to
# nad6 and nad4L) and, in many fungi, the ribosomal protein rps3. Budding yeasts
# of the Saccharomycetaceae and the fission yeasts have no nad genes at all, and
# some filamentous fungi carry atp9 in the nucleus instead (Podospora anserina,
# for example).
#
# Many of these genes are split by introns of group I or group II. These introns
# splice themselves out of the RNA. They are often hundreds or thousands of bases
# long, often carry a gene of their own (for a homing endonuclease or a
# maturase), and a cox1 gene can hold twenty of them. Their splice sites follow
# rules quite unlike those of nuclear introns:
#   group I : the exon before the intron ends in T (the U of a G.U pair that
#             holds the 5' splice site), and the intron's last base is G
#   group II: the intron starts with GTG (GUGYG in the RNA) and ends with A
#             followed by C or T (AY)
#
# miniprot (Li 2023) aligns protein sequences to a genome and allows introns.
# FunFlux gives it the protein genes of 295 fungal mitochondrial genomes
# (MITOS2's reference data, refseq89f). Five problems need care:
#   1. miniprot's splice model is built for nuclear introns (GT...AG). It is
#      switched off (-j 0), and instead the splice sites that fit the group I or
#      group II rule are listed in a file (--spsc); every other place gets a
#      penalty.
#   2. Where the bases at the end of an exon repeat at the end of the intron, the
#      intron can slide a few bases without changing the protein, and the aligner
#      picks one place at random. refine_intron_borders() slides it to the place
#      that fits a splice rule.
#   3. Very short exons (3 to 30 bases, called mini-exons here) hold too few amino
#      acids for the alignment to pay for an extra intron, so miniprot merges
#      the two introns around them into one and stretches a neighbouring exon to
#      make up the missing amino acids. FunFlux runs miniprot twice: once with
#      its normal intron penalty (the base models), once with a much smaller
#      one (the sensitive models, which find mini-exons but also invent short
#      exons elsewhere). borrow_mini_exons() takes a mini-exon from the
#      sensitive model only into an intron of the base model, and only when both
#      new introns fit a splice rule and the reading frame is kept.
#   4. The reference proteins differ in length at their two ends, and an aligner
#      is rewarded for reaching the ends of the reference. It then adds exons
#      beyond the real start or stop of the gene, at a place where a few amino
#      acids happen to agree. miniprot's bonus for reaching the ends is switched
#      off (-B 0), and the clean-up below drops a first or last exon that matches
#      the reference poorly, a short one that lies mostly inside an exon of another
#      gene, and a short one whose intron fits no splice rule, unless it matches the
#      reference well. It also cuts a model at a stop codon in its last fifth.
#   5. Where the genome has a few more codons than the reference protein, miniprot
#      writes them as a gap in the alignment, inside the exon. A longer stretch it
#      writes as an intron, because that costs it less. A real intron nearly always
#      holds a stop codon or shifts the reading frame; a stretch that can be read
#      through from exon to exon is part of the gene, and the clean-up joins the two
#      exons.
#
# How well the steps do was measured on 745 mitochondrial genomes of fungi, against
# their published records: the circular ones of NCBI's RefSeq in December 2026 whose
# title says complete genome or complete sequence, except ten that were set aside for a
# last test. The proteins of a species were never used on its own genome. The steps found
# 9,715 of the 9,906 genes that a record lists once (98 %), 80 % of them with exactly the
# recorded start, end and number of introns. They placed 5,477 of the 8,415 recorded
# introns (65 %) exactly and another 1,593 within 6 bases, and listed 749 introns that the
# record of the genome does not have. Not every difference is an error of these steps:
# at 1,086 of the introns within 6 bases, the place given here fits a splice rule
# and the recorded one does not. The settings below were chosen on these genomes, so the
# numbers may be a little better than on others.
#
# =============================================================================
# THE STEPS, IN ORDER
# =============================================================================
#   splice_sites()           lists the group I and group II splice sites of each
#                            sequence for miniprot's --spsc file
#   read_miniprot_gff()      reads one miniprot run: one Alignment per hit, with
#                            its pieces (exons), score, identity and the stretch
#                            of the reference protein that aligned
#   choose_alignments()      keeps one alignment per gene for the whole genome:
#                            the best-scoring one among the references of normal
#                            length (0.7 to 1.3 times the median of the gene; some
#                            of the longer ones are the gene joined to the ORF of
#                            one of its introns)
#   build_models()           turns the chosen alignments into GeneModels: the
#                            intron borders refined, then the clean-up (clean_up()
#                            lists its steps)
#   borrow_mini_exons()      adds the mini-exons of the sensitive models
#   finish_models()          checks the start and stop codons and records whether
#                            each end of the gene is known, flags models that may
#                            be cut by the end of a linear contig, and marks weak
#                            matches (identity x share of the reference aligned
#                            below WEAK_MATCH, for the nad genes WEAK_MATCH_NAD):
#                            these are reported but not counted as genes
#
# find_protein_genes() in mito_annotation.py takes all these steps: splice_sites() once per
# contig, the next three for each of the two miniprot runs, the last two once. find_cox1() in
# mito_opening.py looks for cox1 alone, with the base run only. It leaves borrow_mini_exons()
# out, because a mini-exon never changes where a gene begins.
#
# Coordinates. Everything here works on the "search sequence" of a contig: the
# contig itself, or, for a circular contig, the contig followed by a copy of its
# first bases (mito_annotation.py explains why). Positions are 1-based and
# inclusive, on the + strand, as in GFF3. A model on the - strand is turned into
# the coordinates of the reverse complement where a step needs to read the gene
# from its start to its end, and turned back afterwards.
#
# Python counts the letters of a text from 0, and a slice, a piece cut out of a text, leaves
# out the letter at its second number: text[3:6] holds the letters 3, 4 and 5. The positions
# here count from 1, so the base at a position is sequence[position - 1], and the bases start
# to end are sequence[start - 1:end]. In ATGAAACCC, the bases 4 to 6 are sequence[3:6], AAA.
#
# A function whose name begins with _ is a helper of this script: apart from the tests, no
# other script calls it.

from dataclasses import dataclass, field

from Bio.Data import CodonTable
from Bio.Seq import Seq


# =============================================================================
# THE GENES LOOKED FOR, AND THE SETTINGS
# =============================================================================
# The settings are fixed here: config.yaml has no entry for them. The comment on each says what
# it means and why it has this value. "The test genomes" are the 745 of the opening text.

# The protein genes looked for, and the product names written in the tables and in the GenBank,
# GFF3 and FASTA files. The name of a gene is also the first part of the names of its reference
# proteins (cox1|NC_037773:...|Russula_compacta): read_miniprot_gff() takes the gene of an
# alignment from there. mito_reference_data.py, which writes these proteins, uses the same names.
PRODUCTS = {
    "atp6": "ATP synthase subunit 6",
    "atp8": "ATP synthase subunit 8",
    "atp9": "ATP synthase subunit 9",
    "cob": "cytochrome b",
    "cox1": "cytochrome c oxidase subunit 1",
    "cox2": "cytochrome c oxidase subunit 2",
    "cox3": "cytochrome c oxidase subunit 3",
    "nad1": "NADH dehydrogenase subunit 1",
    "nad2": "NADH dehydrogenase subunit 2",
    "nad3": "NADH dehydrogenase subunit 3",
    "nad4": "NADH dehydrogenase subunit 4",
    "nad4L": "NADH dehydrogenase subunit 4L",
    "nad5": "NADH dehydrogenase subunit 5",
    "nad6": "NADH dehydrogenase subunit 6",
    "rps3": "ribosomal protein S3",
}
# The names of the genes alone, in the order above. mito_annotation.py goes through them to say,
# in this order, which genes were found and which were not.
CORE_GENES = list(PRODUCTS)

# The miniprot settings of the two runs. mito_annotation.py starts both, mito_opening.py the
# base run alone. One more setting, the longest intron to look for, depends on the genome:
# longest_intron_option() below gives it.
#   -j 0         no built-in splice model (it is made for nuclear GT...AG introns)
#   -B 0         no bonus for reaching the ends of the reference protein, which
#                otherwise adds short exons beyond the real ends of a gene
#   -J           the penalty for opening an intron: miniprot's own 29 for the base
#                run, 12 for the sensitive run that finds mini-exons
#   --spsc0      the penalty for an intron end at a place that fits neither splice
#                rule (-7 is miniprot's default; -15 in the sensitive run, so that
#                its cheaper introns still keep to the splice rules)
BASE_RUN_OPTIONS = ["-j", "0", "-B", "0", "-J", "29", "--spsc0=-7"]
SENSITIVE_RUN_OPTIONS = ["-j", "0", "-B", "0", "-J", "12", "--spsc0=-15"]

# The longest intron miniprot looks for, in bases: 5 kb, and 15 kb in a mitochondrial genome of
# at least 100 kb (miniprot's own default is 200 kb). In the records of the 745 test genomes, 80
# of the 97 introns longer than 5 kb lie in the 128 genomes of that size. The further miniprot
# may look, the more long introns it finds, but the more often it also adds a false exon far
# from the gene. In these 128 genomes, 15 kb instead of 5 kb placed 123 more introns at the
# recorded place or within 6 bases of it, for 52 more that are not in the record. In the
# smaller genomes, it would have placed 29 more, for 99 more that are not in the record.
LONGEST_INTRON = 5000
LARGE_GENOME = 100000
LONGEST_INTRON_IN_LARGE_GENOME = 15000

# A reference protein is used only when its length is within these fractions of
# the median length of all reference proteins of its gene: some of the longer ones are
# the gene joined to the ORF of one of its introns.
LENGTH_FILTER = (0.7, 1.3)

# Intron borders are never moved further than this many bases (four codons).
MAX_SLIDE = 12

# A gap between two exons shorter than this is not a group I or II intron (their
# conserved core alone is longer). clean_up() joins the two exons when the gap can be
# read through, and flags it otherwise. A longer gap that can be read through is joined
# too, because a real intron nearly always holds a stop codon or shifts the reading frame:
# of the 8,260 introns of this length or more in the records of the 745 test genomes, only
# 31 can be read through, and 30 of these fit no splice rule. Of the 121 gaps joined for
# this in the test genomes, about 1 in 6 is not coding in the record, so the flag asks
# for a look.
MIN_INTRON = 150

# A first or last exon shorter than this that lies mostly inside an exon of another
# gene (at least half of its bases shared) is taken to be borrowed from that gene
# and dropped. A shared base or two is not enough, because neighbouring genes can
# overlap a little: in many genomes the stop codon TAA of nad4L shares its last base
# with the start codon ATG of nad5 (TAATG), and where nad4L has an intron, its last exon
# is mostly only 31 bp long.
BORROWED_EXON = 60

# A first or last exon that matches the reference protein poorly is taken to be added by the
# alignment and dropped. Each pair is one limit: an exon that matches fewer amino acids of the
# reference than the first number, and less than the second number (a share) of them
# identically. The first pair is for exons so short that a few amino acids agree by chance. The
# last one matters for a gene cut by the end of a contig: miniprot then aligns the missing part
# of the protein to something else, and such a false exon can be longer.
# In the 745 test genomes, 545 of the exons dropped for it are not in the records, 32 overlap
# an exon of the record, and 6 are in the records.
POOR_END_EXONS = [(8, 0.90), (50, 0.60), (150, 0.30)]

# No exon is dropped when the exons left would hold less than this share of the amino acids
# that matched identically. In a short gene, such as atp8 with its 48 amino acids, the gene
# itself can lie below the limits above.
MATCH_TO_KEEP = 0.5

# A first or last exon shorter than this (in bases), cut off from the rest of the gene by an
# intron that fits neither splice rule, is dropped as well. It is kept when it matches the
# reference protein well on its own: at least GOOD_END_EXON_LENGTH amino acids of it, and at
# least the share GOOD_END_EXON_IDENTITY of them identically. Some cox3 genes, for example, end
# with an exon of about 20 amino acids, mostly after an intron that fits no rule. (Of the
# exons dropped in the test genomes, 51 are not in the records and 2 are; of the 41 kept
# because they match well, 24 are in the records.)
UNSPLICED_END_EXON = 100
GOOD_END_EXON_LENGTH = 15
GOOD_END_EXON_IDENTITY = 0.70

# A model is cut at its first in-frame stop codon only when that stop lies in the
# last part of the gene (after this share of the coding sequence). An earlier
# stop usually means a frame error inside the model, and cutting there would
# throw away most of a real gene; such a model is kept whole and flagged.
TRIM_AFTER = 0.8

# The longest exon borrow_mini_exons() takes from the sensitive models.
MAX_MINI_EXON = 30

# How far _fix_ends() looks for a start codon (codons upstream, then downstream)
# and for a stop codon (codons downstream); for rps3 the search upstream has no limit.
# Preferring an ATG up to 20 codons downstream to another start codon at the model's
# start put 139 genes of the test genomes on the recorded start, and took 28 off it.
START_SEARCH_UP = 30
START_SEARCH_DOWN = 20
STOP_SEARCH = 100

# Where a linear contig may have cut off the start or the end of a gene (_cut_ends()),
# the missing part most likely lies on another contig, and the bases next to the model
# are those of an intron. Their codons can look like a start or a stop by chance. So no
# start codon is looked for at a cut start, and a stop codon only this many codons on at
# a cut end. (A gene that counts as cut can also be whole, and only shorter than its
# reference protein; its stop codon then lies close by.) Both rules were tested on 320
# public genomes, each cut three times, into 3, 5 and 8 pieces at random places:
#   at 1,119 cut starts, looking for a start codon as in other genes found the recorded
#   start 28 more times. But 214 more models got false amino acids from the intron, and
#   156 lost real ones to an ATG inside the gene.
#   at 779 cut ends, looking up to 100 codons on, as in other genes, found the recorded
#   stop codon 21 more times, but gave false amino acids to 60 more models.
STOP_SEARCH_CUT = 5

# On a linear contig, a model this close to an end (in bases) may be cut by it.
# mito_annotation.py uses the same distance for the rRNA genes.
EDGE = 100

# A model below this limit is a weak match, not a gene. The number compared with it is the
# identity times the share of the reference protein that aligned (before the clean-up dropped
# any exon): 0.50 identical over 40 % of the reference gives 0.20. A nad gene needs a little
# more, because miniprot "finds" pieces of them in yeasts that have none: in the test genomes
# these chance matches reached 0.30, and every real nad gene but one 0.315 or more. (Of a gene
# cut by a contig end only a part can align, so the higher limit does not hold for it.) The
# limits also cost a few real genes of the test genomes: 5 of the 377 of rps3, which is
# little conserved, one nad6 and one cox3. A weak match stays in the genes table, with
# status weak_match, but is not counted as a gene.
WEAK_MATCH = 0.25
WEAK_MATCH_NAD = 0.31


def longest_intron_option(genome_length):
    """miniprot's option for the longest intron (-G), for a mitochondrial genome of this length.

    genome_length is the length of all mitochondrial contigs together, in bases. Gives back the
    two words for miniprot's command line: ["-G", "5000"], or ["-G", "15000"] for a genome of
    100 kb or more. The comment on LONGEST_INTRON says why a large genome gets the higher limit.
    Called by find_protein_genes() in mito_annotation.py and find_cox1() in mito_opening.py.
    """
    # The higher limit when the genome has at least LARGE_GENOME bases, otherwise the usual one.
    longest = LONGEST_INTRON_IN_LARGE_GENOME if genome_length >= LARGE_GENOME else LONGEST_INTRON
    return ["-G", str(longest)]


# The base that pairs with each base on the other strand: A with T, C with G. The other letters
# stand for a base that is not certain: R (A or G) pairs with Y (C or T), K (G or T) with M (A
# or C), B (not A) with V (not T) and D (not C) with H (not G); S (C or G), W (A or T) and N
# (any base) stay as they are. maketrans() makes a table from two texts: each letter of the first
# is replaced by the letter at the same place in the second.
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def reverse_complement(sequence):
    """The reverse complement of a DNA string; upper and lower case are kept.

    This is the other strand, read in its own direction: every base is replaced by the one it
    pairs with (COMPLEMENT), and [::-1] then turns the text round. "ATGC" gives "GCAT". Used by
    every function here that reads the - strand, by strand_sequence() in mito_annotation.py for
    the same purpose, and by open_circle() in mito_opening.py, which can write a circular contig
    from its other strand.
    """
    return sequence.translate(COMPLEMENT)[::-1]


# =============================================================================
# THE GENETIC CODE
# =============================================================================
class GeneticCode:
    """The start codons, stop codons and translation of one NCBI genetic code.

    main() of mito_annotation.py and of mito_opening.py makes one per sample, from the number in
    mitochondrial_genetic_code.tsv (rule mitochondrial_genetic_code; 4 in most fungi), and hands
    it on as "code" to every function that reads codons:
      code.number  the number of the code in NCBI's list
      code.stops   its stop codons: TAA and TAG in code 4, where TGA means tryptophan
      code.starts  its start codons: ATG and seven others in code 4, TTG and ATA among them
    """

    def __init__(self, number):
        """Look the code up by its number in Biopython's copy of NCBI's list. Python runs this
        when a GeneticCode is made: GeneticCode(4)."""
        # "Unambiguous" means codons of A, C, G and T only. A set holds each codon once and
        # answers "is this codon in it?" at once.
        table = CodonTable.unambiguous_dna_by_id[number]
        self.number = number
        self.stops = set(table.stop_codons)
        self.starts = set(table.start_codons)

    def translate(self, coding):
        """Translate whole codons; a partial codon at the end is left out.

        coding is a stretch of DNA that begins with the first base of a codon. Gives back the
        amino acids as one-letter codes, with * for a stop codon and X for a codon that an
        unclear base (N) leaves open: "ATGTGATAA" is "MW*" in code 4.
        """
        # The number of bases in whole codons: % 3 gives the bases left over (0, 1 or 2).
        usable = len(coding) - len(coding) % 3
        return str(Seq(coding[:usable]).translate(table=self.number))


# =============================================================================
# SPLICE SITES FOR MINIPROT
# =============================================================================
def splice_sites(name, sequence):
    """Yield the lines of miniprot's --spsc file for one sequence.

    name is the name of a contig, sequence its search sequence, in upper case. Every place
    between two bases is looked at, on both strands: could an intron begin or end here?
    Each line is: sequence name, offset, strand, D (donor, the 5' end of an
    intron) or A (acceptor, its 3' end), score, separated by tabs, such as
      ctg1  1520  +  D  0
    The offset is the number of bases to the left of the splice junction on the
    + strand (checked on two genomes: with only the record's own introns allowed,
    miniprot reproduced every one of them with this counting and none with the next
    or previous base). Sites that fit the group I or group II rule get score 0;
    miniprot gives every other place the --spsc0 penalty.

    "Yield" means that the lines are handed over one at a time, so the whole list never has to
    be held in memory. find_protein_genes() in mito_annotation.py and find_cox1() in
    mito_opening.py write them to the file.
    """
    length = len(sequence)
    # Both strands are gone through in the same way, each read in its own direction.
    reverse = reverse_complement(sequence)
    for strand, text in (("+", sequence), ("-", reverse)):
        for left in range(1, length):
            # left is the number of bases before the junction, which lies between text[left - 1]
            # and text[left]. An intron can begin here when the base before it is T (group I) or
            # when its own first three bases are GTG (group II).
            donor = text[left - 1] == "T" or text[left:left + 3] == "GTG"
            # An intron can end here when its last base is G (group I) or when its last two
            # bases are AC or AT (group II).
            acceptor = text[left - 1] == "G" or (left >= 2 and text[left - 2] == "A" and text[left - 1] in "CT")
            # The file counts along the + strand. A junction on the - strand with left bases before
            # it (on its own strand) has length - left bases before it on the + strand.
            offset = left if strand == "+" else length - left
            if donor:
                yield f"{name}\t{offset}\t{strand}\tD\t0\n"
            if acceptor:
                yield f"{name}\t{offset}\t{strand}\tA\t0\n"


def splice_rules_fitted(sequence, strand, start, end):
    """The splice rules the intron start..end (+ strand coordinates) fits: a list
    that holds "group I", "group II", both or neither.

    sequence is the search sequence of the contig, start and end are the intron's first and last
    base in it. The intron is read on the strand of its gene: on the - strand, its 5' end is
    at 'end' and the exon before it lies to its right.
    Called by fits_splice_rule() and by protein_gene_introns() in mito_annotation.py, for the
    column borders_fit of the introns table.
    """
    # Three short pieces decide: the last base of the exon before the intron (N when the
    # sequence has none), and the first three and the last two bases of the intron.
    if strand == "+":
        before = sequence[start - 2] if start >= 2 else "N"
        first_three = sequence[start - 1:start + 2]
        last_two = sequence[end - 2:end]
    else:
        # The same three pieces on the other strand, where the intron runs from end down to start.
        # The exon before it lies to its right, so the last base of that exon is the one at
        # end + 1. The intron's first three bases are end, end - 1 and end - 2, and its last two
        # are start + 1 and start.
        before = reverse_complement(sequence[end:end + 1]) if end < len(sequence) else "N"
        first_three = reverse_complement(sequence[end - 3:end])
        last_two = reverse_complement(sequence[start - 1:start + 1])
    # last_two[:1] is the last base but one, last_two[-1:] the last one. Written like this, a
    # base that is missing at the edge of the sequence gives an empty text and no error.
    rules = []
    if before == "T" and last_two[-1:] == "G":
        rules.append("group I")
    if first_three == "GTG" and last_two[:1] == "A" and last_two[-1:] in ("C", "T"):
        rules.append("group II")
    return rules


def fits_splice_rule(sequence, strand, start, end):
    """True when the intron start..end (+ strand coordinates) fits group I or II.

    The arguments are those of splice_rules_fitted(). Called by _why_false_end_exon() and
    borrow_mini_exons().
    """
    return len(splice_rules_fitted(sequence, strand, start, end)) > 0


# =============================================================================
# READING MINIPROT
# =============================================================================
# The classes below only hold values that belong together, each under a name. @dataclass lets
# them be filled in the order in which they are listed: ExonMatch(101, 301, 1, 67, 0.9552). A
# value with a default behind it (status: str = "complete") can be left out;
# field(default_factory=list) stands for a new empty list. A function under @property is read
# like a value, without brackets: alignment.start.

@dataclass
class ExonMatch:
    """One CDS line of miniprot: an exon, and the stretch of the reference protein it matches.

    read_miniprot_gff() makes them. The clean-up judges by them whether a first or last exon is
    a false one (_match_of()) and which part of the reference the finished model covers
    (_update_reference_range()). The exon is the one miniprot gave: it stays so when
    refine_intron_borders() moves the border of the model's exon by a few bases.
    """
    start: int                # its first and last base along the + strand of the search sequence
    end: int
    reference_from: int       # the first and the last amino acid of the reference it matches
    reference_to: int
    identity: float           # the share of them that is identical, 0 to 1


@dataclass
class Alignment:
    """One miniprot alignment of a reference protein to a contig.

    read_miniprot_gff() makes one from each mRNA line of miniprot and its CDS lines.
    choose_alignments() keeps the best one of each gene, and build_models() turns that one into
    a GeneModel. The positions are those of the search sequence.
    """
    alignment_id: str         # miniprot's number for it, such as MP000001
    reference: str            # the reference protein: gene|record|species
    gene: str
    contig: str
    strand: str
    score: float              # miniprot's score, introns not counted: the higher, the better
    identity: float           # share of identical amino acids, 0 to 1
    reference_from: int       # the stretch of the reference protein that aligned
    reference_to: int
    reference_length: int
    pieces: list = field(default_factory=list)   # [(start, end)] of the CDS pieces
    matches: list = field(default_factory=list)  # one ExonMatch per CDS line

    @property
    def start(self):
        """The first base of its first piece along the + strand: its lowest position."""
        return min(a for a, b in self.pieces)

    @property
    def end(self):
        """The last base of its last piece along the + strand: its highest position."""
        return max(b for a, b in self.pieces)


def read_miniprot_gff(path, reference_lengths):
    """Read miniprot's GFF3 output into a list of Alignments.

    path is the output of one miniprot run (--gff), such as tools/miniprot_base.gff.
    miniprot writes one mRNA line per alignment, with the reference protein and
    the stretch of it that aligned in its Target attribute, and one CDS line per
    exon, with the stretch that this exon matches and how well: the ExonMatch
    records, which the clean-up reads.
    reference_lengths gives the length of every reference protein (from the
    reference FASTA): {name: length}. The lines read here give only the stretch that aligned.

    Gives back one Alignment per mRNA line, in the order of the file. There are many of them for
    each gene, because miniprot aligns every reference protein by itself; choose_alignments()
    keeps one. Called by find_protein_genes() in mito_annotation.py and find_cox1() in
    mito_opening.py.
    """
    # The nine columns, separated by tabs: 1 contig, 2 program, 3 type of the line, 4 start,
    # 5 end, 6 score (on an mRNA line, the sum of those of its CDS lines), 7 strand, 8 phase,
    # 9 attributes. fields[] counts them from 0. An alignment and its first exon, a little
    # shortened, with column 9 written below the others here:
    #   ctg1  miniprot  mRNA  101  1003  530  +  .
    #     ID=MP000001;Rank=1;Identity=0.9500;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 1 100
    #   ctg1  miniprot  CDS   101  301   361  +  0
    #     Parent=MP000001;Rank=1;Identity=0.9552;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 1 67
    # Three dictionaries collect what belongs to one alignment, under its ID. The CDS lines name
    # that ID as their Parent.
    alignments = {}
    pieces = {}
    matches = {}
    with open(path) as handle:
        for line in handle:
            # Lines with # in front: the version of the format, and each alignment once more in
            # PAF, the format that miniprot writes by default (##PAF).
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            # Column 9 as {name: value}: cut at every ";", then each piece at its first "=".
            attributes = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            if fields[2] == "mRNA":
                # Target is three words: the name of the reference protein, and the first and the
                # last of its amino acids that aligned. The name begins with the gene.
                target = attributes["Target"].split()
                reference = target[0]
                alignments[attributes["ID"]] = Alignment(
                    alignment_id=attributes["ID"],
                    reference=reference,
                    gene=reference.split("|")[0],
                    contig=fields[0],
                    strand=fields[6],
                    score=float(fields[5]),
                    identity=float(attributes.get("Identity", "0")),
                    reference_from=int(target[1]),
                    reference_to=int(target[2]),
                    reference_length=reference_lengths.get(reference, 0),
                )
            elif fields[2] == "CDS":
                # One exon: its place, and the amino acids of the reference it matches. The last
                # one holds the stop codon, where there is one, so miniprot's stop_codon lines
                # are not needed. setdefault() gives the list kept under this ID, and starts an
                # empty one when there is none yet.
                start, end = int(fields[3]), int(fields[4])
                target = attributes["Target"].split()
                pieces.setdefault(attributes["Parent"], []).append((start, end))
                match = ExonMatch(start, end, reference_from=int(target[1]), reference_to=int(target[2]),
                                  identity=float(attributes.get("Identity", "0")))
                matches.setdefault(attributes["Parent"], []).append(match)
    # Give each alignment its exons. One without any CDS line is left out.
    result = []
    for alignment_id, alignment in alignments.items():
        alignment.pieces = merge_touching(pieces.get(alignment_id, []))
        alignment.matches = matches.get(alignment_id, [])
        if alignment.pieces:
            result.append(alignment)
    return result


def merge_touching(intervals):
    """Sort intervals and join those that overlap or touch.

    intervals are the CDS lines of one alignment as (start, end). miniprot lists them from the
    start of the gene, so from the highest down on the - strand. Gives them back along the
    + strand: [(351, 400), (251, 300), (101, 250)] becomes [(101, 300), (351, 400)].

    In the sensitive run an intron costs miniprot less than a frameshift, so it can write a
    frameshift inside an exon as an "intron" of about 0 bases: two CDS lines that touch or
    overlap. In the base run a frameshift stays inside one CDS line.
    Called by read_miniprot_gff().
    """
    merged = []
    for start, end in sorted(intervals):
        # merged[-1] is the interval before this one. When this one begins inside it, or right
        # after it, the one before is made longer; otherwise a new one begins.
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def choose_alignments(alignments, contig_lengths, reference_lengths):
    """One alignment per gene for the whole genome: {gene: Alignment}.

    alignments is the list of read_miniprot_gff(), and reference_lengths the {name: length} of
    the reference proteins that it was given too.
    contig_lengths gives each contig's own length. An alignment that starts
    beyond it lies wholly in the copy of the first bases that follows a circular
    contig, so it repeats one at the start of the contig and is left out. One
    longer than the contig is an artefact of that copy.

    Of the references of normal length (LENGTH_FILTER times the median length of
    all references of the gene), the best-scoring alignment is kept, over all
    contigs: a genome in several contigs is still one genome with one copy of
    each gene. (Keeping the best per contig invented 9 genes on a test genome
    cut into 4 pieces; the rule over the whole genome invented none. The cost: a
    gene split between two contigs keeps only its better part.)

    build_models() takes the result. Called by find_protein_genes() in mito_annotation.py and
    find_cox1() in mito_opening.py.
    """
    # The median length of the reference proteins of each gene: with the lengths in order, the
    # one in the middle (of an even number of them, the longer of the two in the middle).
    medians = {}
    lengths_by_gene = {}
    for reference, length in reference_lengths.items():
        lengths_by_gene.setdefault(reference.split("|")[0], []).append(length)
    for gene, lengths in lengths_by_gene.items():
        lengths.sort()
        medians[gene] = lengths[len(lengths) // 2]

    # Go through the alignments and keep the best one so far for each gene.
    best = {}
    for alignment in alignments:
        # Left out: a reference protein of a gene that is not looked for. (FunFlux's own
        # reference file has none.)
        if alignment.gene not in PRODUCTS:
            continue
        # Left out: it lies wholly in the copy that follows a circular contig.
        contig_length = contig_lengths[alignment.contig]
        if alignment.start > contig_length:
            continue
        # Left out: it is longer than the contig, so it runs once round the circle and further.
        if alignment.end - alignment.start + 1 > contig_length:
            continue
        # Left out: its reference protein is unusually short or long for this gene.
        median = medians.get(alignment.gene, 0)
        low, high = LENGTH_FILTER
        if not (low * median <= alignment.reference_length <= high * median):
            continue
        # The first alignment of its gene, or a better one than those before it. Of two with the
        # same score, the one that comes first in miniprot's file stays.
        current = best.get(alignment.gene)
        if current is None or alignment.score > current.score:
            best[alignment.gene] = alignment
    return best


# =============================================================================
# GENE MODELS
# =============================================================================
@dataclass
class GeneModel:
    """One protein gene: where it lies, how it was found, and what to check.

    build_models() makes one for each gene that miniprot found. clean_up(), borrow_mini_exons()
    and finish_models() then change it: they move its ends, drop, join or add exons, and say in
    its flags what they did. mito_annotation.py writes the tables from the finished models and,
    with mito_files.py, the GenBank, GFF3 and FASTA files; mito_opening.py reads where cox1
    begins. The positions are those of the search sequence.
    """
    gene: str
    contig: str
    strand: str
    exons: list               # [(start, end)], sorted along the + strand
    reference: str            # the reference protein that fits best: gene|record|species
    identity: float           # share of identical amino acids in the whole alignment, 0 to 1
    reference_from: int       # the first and the last amino acid of the reference that aligned to
    reference_to: int         # the exons; the clean-up sets both again (_update_reference_range())
    reference_length: int
    flags: list = field(default_factory=list)   # plain sentences for the check column
    mini_exons: int = 0       # how many exons borrow_mini_exons() added
    status: str = "complete"  # complete, partial or weak_match
    contig_length: int = 0    # the contig's own length, 0 when it is not known: for the positions
                              # in the flags, and to tell a circle, whose search sequence is
                              # longer than the contig, from a linear contig
    exon_matches: list = field(default_factory=list)   # one ExonMatch per CDS line of miniprot
    joined_gaps: list = field(default_factory=list)    # [(start, end, flag)] of _join_gaps()
    # Whether the gene really starts and ends where the model does. finish_models() sets both,
    # and the GenBank, GFF3 and FASTA files mark an end that is not known (mito_files.py).
    start_known: bool = True  # it starts with ATG, and no contig end may have cut off its start
    end_known: bool = True    # it ends with a stop codon; no contig end may have cut off its end

    def __post_init__(self):
        """Keep how much of the reference protein the whole alignment covers.

        Python runs this once, right after a GeneModel is made, so before the clean-up drops
        any exon. It notes the first and the last amino acid of the reference that aligned
        (aligned_from, aligned_to) and the share of the reference between them (aligned_share, 0
        to 1). reference_from and reference_to follow the clean-up; these three do not.
        _cut_ends() (was the gene cut by a contig end?) and finish_models() (is the match a weak
        one?) use them, because a gene that lost a false exon is mostly whole all the same. (Of
        2,041 genes cut by a contig end in the tests, 15 were called complete for this reason,
        because the missing part had matched a false exon.)
        """
        self.aligned_from = self.reference_from
        self.aligned_to = self.reference_to
        self.aligned_share = self.coverage

    @property
    def start(self):
        """The lowest position of the model: where a gene on the + strand begins, and where one
        on the - strand ends."""
        return self.exons[0][0]

    @property
    def end(self):
        """The highest position of the model: where a gene on the + strand ends, and where one
        on the - strand begins."""
        return self.exons[-1][1]

    @property
    def coverage(self):
        """The share of the reference protein that the exons match (0 to 1).

        It follows the exons: after the clean-up it can be smaller than aligned_share, which
        stays as it was. gene_rows() in mito_annotation.py writes it to the genes table (column
        reference_aligned).
        """
        # The length is 0 when the reference FASTA has no protein of this name; the division
        # below would then stop the script.
        if self.reference_length <= 0:
            return 0.0
        return (self.reference_to - self.reference_from + 1) / self.reference_length

    def exons_in_reading_order(self):
        """The exons in the order in which the gene is read, the one with its start first.

        The model keeps its exons along the + strand. A gene on the - strand starts at its highest
        position, so there the last exon of the model is the first one of the gene: the exons
        [(1, 30), (231, 290)] are given back as [(231, 290), (1, 30)]. Used by
        _drop_false_end_exons() and _trim_at_first_stop(), and by protein_gene_introns() in
        mito_annotation.py.
        """
        if self.strand == "+":
            return list(self.exons)
        return list(reversed(self.exons))

    def place(self, start, end):
        """A stretch of the search sequence written in the contig's own positions,
        for a flag: "120-180". On a circular contig, a position beyond the contig's
        end lies in the copy of its first bases and is written as the position it
        copies (the position minus the contig's length). Used by the steps that drop an exon:
        _drop_borrowed_end_exons(), _drop_false_end_exons() and _drop_end_exon()."""
        return f"{contig_position(start, self.contig_length)}-{contig_position(end, self.contig_length)}"


def contig_position(position, contig_length):
    """A position of the search sequence as a position of the contig itself.

    The search sequence of a circular contig is the contig followed by a copy of
    its first bases, so a position beyond the contig's end is that position minus
    the contig's length. With contig_length 0 (not known) the position is kept.
    On a circle of 1,000 bases, 1200 is 200. Used by place() for the flags, and by the functions
    of mito_annotation.py that write the tables and the gene order.
    """
    if contig_length and position > contig_length:
        return position - contig_length
    return position


def to_contig(start, end, length):
    """A stretch of a search sequence (start..end) in the contig's own positions.

    Gives back a list of (start, end) pieces: one piece, or two when the stretch
    runs from the contig into the copy of its start (it crosses position 1 of the
    circular contig). A stretch wholly in the copy is moved back by the length.
    On a circle of 1,000 bases, 900 to 1100 is [(900, 1000), (1, 100)].
    Used by contig_stretches() in mito_files.py, and by pieces_text(), bases_shared() and
    composition_rows() in mito_annotation.py.
    """
    # Wholly in the contig itself.
    if end <= length:
        return [(start, end)]
    # Wholly in the copy.
    if start > length:
        return [(start - length, end - length)]
    # It crosses position 1: the part up to the contig's last base, then the rest from base 1.
    return [(start, length), (1, end - length)]


def bases_to_complete_codon(bases):
    """How many bases are missing (0, 1 or 2) until this many coding bases end with a whole codon.

    30 bases are ten whole codons, so none is missing. 31 bases end with the first base of an
    eleventh codon, which needs 2 more; 32 bases need 1 more. Used by _drop_end_exon() and
    _join_gaps() here, by start_inside_intron() in mito_annotation.py and by gff3_lines() in
    mito_files.py.
    """
    bases_over = bases % 3          # the bases of the codon that has begun: 0, 1 or 2
    if bases_over == 0:
        return 0
    return 3 - bases_over


def to_reverse(exons, length):
    """Exon coordinates on the reverse complement of a sequence of this length
    (position x becomes length - x + 1), sorted again. Applying it twice gives
    the original coordinates.

    In a sequence of 290 bases, [(1, 31), (232, 290)] becomes [(1, 59), (260, 290)]: the exon
    that was the last one along the + strand comes first. Used by refine_intron_borders(),
    _join_gaps() and _fix_ends(), which read a gene on the - strand from its start to its end.
    """
    # The last base of an exon becomes its first one, so start and end change places.
    return sorted((length - end + 1, length - start + 1) for start, end in exons)


def coding_sequence(sequence, exons, strand):
    """The joined exons, read from the gene's start to its stop.

    sequence is the search sequence of the contig, exons the list [(start, end)] of a model,
    along the + strand. On the + strand, the exons (1, 3) and (7, 12) of ATGAAACCCTAA give
    ATGCCCTAA. Used by _trim_at_first_stop(), borrow_mini_exons() and finish_models() here, and
    by gene_rows(), protein_gene_introns(), composition_rows(), codon_usage_rows() and
    protein_gene_feature() in mito_annotation.py.
    """
    if strand == "+":
        return "".join(sequence[start - 1:end] for start, end in exons)
    # On the - strand: join them along the + strand too, then turn the whole round. The gene
    # begins in the exon with the highest positions, which thereby comes first.
    return reverse_complement("".join(sequence[start - 1:end] for start, end in exons))


def build_models(chosen, sequences, code, contig_lengths=None):
    """Turn the chosen alignments into GeneModels, intron borders refined and
    cleaned up (see clean_up()). sequences gives each contig's search sequence;
    contig_lengths (optional) each contig's own length, so that the positions in
    the flags are the contig's own, and _fix_ends() can tell a circle from a linear
    contig, whose ends may cut a gene.

    chosen is the {gene: Alignment} of choose_alignments(), code the GeneticCode. Gives back
    {gene: GeneModel}. Called by find_protein_genes() in mito_annotation.py, once for the base
    run and once for the sensitive one, and by find_cox1() in mito_opening.py.
    """
    models = {}
    for gene, alignment in chosen.items():
        # The introns first, because the clean-up asks whether they fit a splice rule.
        sequence = sequences[alignment.contig]
        exons = refine_intron_borders(sequence, alignment.pieces, alignment.strand, code)
        # Without contig_lengths (only the tests leave them out), 0 stands for "not known": the
        # flags then keep the positions of the search sequence.
        contig_length = 0
        if contig_lengths:
            contig_length = contig_lengths[alignment.contig]
        models[gene] = GeneModel(
            gene=gene,
            contig=alignment.contig,
            strand=alignment.strand,
            exons=exons,
            reference=alignment.reference,
            identity=alignment.identity,
            reference_from=alignment.reference_from,
            reference_to=alignment.reference_to,
            reference_length=alignment.reference_length,
            contig_length=contig_length,
            exon_matches=alignment.matches,
        )
    # The clean-up of one model looks at the exons of the others; it sees them as
    # they were before any clean-up, so that the order of the genes does not matter.
    exons_before = {gene: (model.contig, list(model.exons)) for gene, model in models.items()}
    for model in models.values():
        clean_up(model, exons_before, sequences[model.contig], code)
    return models


# =============================================================================
# INTRON BORDERS
# =============================================================================
# In the helpers of this section, text is the strand of the gene, read in its own direction, and
# start and end are the first and the last base of an intron in it. The two splice rules stand in
# three places of this script: in splice_sites() for every place of a contig, in
# splice_rules_fitted() for an intron given along the + strand, and in _fits_group_one() and
# _fits_group_two() here. Whoever changes a rule has to change all three.

def refine_intron_borders(sequence, exons, strand, code):
    """Move each intron to the nearby place that fits a splice rule.

    Works on the gene's own strand (a - strand gene is turned into reverse
    complement coordinates and back). For each intron, in this order:
      1. it stays where it is when it already fits group I or group II;
      2. it slides within the window of places that give the same spliced
         sequence (at most MAX_SLIDE bases each way), to the nearest place that
         fits group I, else group II;
      3. it moves by up to 4 bases to a place that fits, if the joined exons
         then translate with no more internal stop codons than before (none
         added; a stop elsewhere in the model, from another problem, does not
         block the move). miniprot sometimes puts the border a few bases off where
         the protein is not conserved. (Allowing 4 bases instead of 3 put 51 more
         introns of the test genomes exactly on the recorded place.)
    An intron for which no such place is found stays where it is.

    sequence is the search sequence of the contig, exons the pieces of the alignment along the
    + strand, code the GeneticCode, for the stop codons. Gives back the exons with their new
    borders, along the + strand again. An intron keeps its length when it moves: the bases that
    the exon on one side gains are lost by the exon on the other side. Called by build_models().
    """
    length = len(sequence)
    if strand == "+":
        text, coding_exons = sequence, list(exons)
    else:
        text, coding_exons = reverse_complement(sequence), to_reverse(exons, length)
    # Each exon as a list [start, end], because a tuple (start, end) cannot be changed.
    refined = [list(exon) for exon in coding_exons]
    for i in range(len(refined) - 1):
        # The intron between exon i and the next one.
        start, end = refined[i][1] + 1, refined[i + 1][0] - 1
        # 1. It fits a rule where it is.
        if _fits(text, start, end):
            continue
        # 2. Slide it without changing the spliced sequence. chosen is the number of bases to
        # move it by, below 0 to the left; shifts are the moves possible, the nearest first.
        # rule is first the function for group I, then the one for group II. So a place that fits
        # group I is taken even when one that fits group II lies nearer.
        chosen = 0
        shifts = _equivalent_shifts(text, start, end)
        for rule in (_fits_group_one, _fits_group_two):
            candidates = [k for k in shifts if rule(text, start + k, end + k)]
            if candidates:
                chosen = candidates[0]
                break
        # 3. No such place: try the moves of up to 4 bases that change the spliced sequence, the
        # nearest first.
        if chosen == 0:
            # The internal stop codons of the model as it stands (the last codon,
            # where the stop belongs, is not counted).
            stops_now = _internal_stops(text, refined, code)
            for k in (1, -1, 2, -2, 3, -3, 4, -4):
                if not _fits(text, start + k, end + k):
                    continue
                # The model as it would be with this intron moved by k bases. An exon that would
                # have no base left rules the move out.
                trial = [list(exon) for exon in refined]
                trial[i][1] += k
                trial[i + 1][0] += k
                if trial[i][1] < trial[i][0] or trial[i + 1][0] > trial[i + 1][1]:
                    continue
                if _internal_stops(text, trial, code) <= stops_now:
                    chosen = k
                    break
        # Move the end of the exon before the intron and the start of the exon after it (by 0 bases
        # when no better place was found). When one of the two exons would lose all its bases, the
        # intron stays where it is.
        new_end_before = refined[i][1] + chosen
        new_start_after = refined[i + 1][0] + chosen
        exon_before_keeps_a_base = new_end_before >= refined[i][0]
        exon_after_keeps_a_base = new_start_after <= refined[i + 1][1]
        if exon_before_keeps_a_base and exon_after_keeps_a_base:
            refined[i][1] = new_end_before
            refined[i + 1][0] = new_start_after
    refined = [tuple(exon) for exon in refined]
    if strand == "-":
        refined = to_reverse(refined, length)
    return refined


def _internal_stops(text, exons, code):
    """How many stop codons the joined exons hold before their last codon, read
    from the first exon's first base (text is the gene's own strand). Called by
    refine_intron_borders()."""
    joined = "".join(text[a - 1:b] for a, b in exons)
    # [:-1] leaves out the last amino acid: the stop codon at the end of the gene belongs there.
    return code.translate(joined)[:-1].count("*")


def _base(text, position):
    """The base at a 1-based position, or N outside the sequence.

    N fits neither splice rule, so an intron is never moved to a place that would need bases
    beyond the end of the sequence. Used by _fits_group_one(), _fits_group_two() and
    _equivalent_shifts().
    """
    if 1 <= position <= len(text):
        return text[position - 1]
    return "N"


def _fits_group_one(text, start, end):
    """True when the intron start..end fits the group I rule: the exon before it ends in T, and
    its own last base is G. Called by _fits() and refine_intron_borders()."""
    return _base(text, start - 1) == "T" and _base(text, end) == "G"


def _fits_group_two(text, start, end):
    """True when the intron start..end fits the group II rule: it starts with GTG and ends with
    AC or AT. Called by _fits() and refine_intron_borders()."""
    head = "".join(_base(text, p) for p in range(start, start + 3))
    return head == "GTG" and _base(text, end - 1) == "A" and _base(text, end) in ("C", "T")


def _fits(text, start, end):
    """True when the intron start..end fits one of the two rules. Called by
    refine_intron_borders()."""
    return _fits_group_one(text, start, end) or _fits_group_two(text, start, end)


def _equivalent_shifts(text, start, end):
    """The shifts k for which the intron (start + k, end + k) leaves the same
    spliced sequence, nearest first.

    There are such places where bases repeat at the two ends of the intron, here written in
    brackets between its exons:
      AAT[CGGAG]CTT    the joined exons are AATCTT
      AATC[GGAGC]TT    moved by 1 to the right: they are AATCTT still
    A second base to the right would change them (G and T differ), and so would one to the left
    (T and G differ), so [0, 1] is given back. Called by refine_intron_borders().
    """
    shifts = [0]
    # To the right, one base at a time: the exon before the intron gains a base (the intron's
    # first), and the exon after it loses its first one. As long as the two are the same, the
    # joined exons do not change. MAX_SLIDE is the longest move.
    k = 1
    while k <= MAX_SLIDE and _base(text, start + k - 1) == _base(text, end + k):
        shifts.append(k)
        k += 1
    # To the left: the exon before loses its last base, the exon after gains the intron's last.
    k = 1
    while k <= MAX_SLIDE and _base(text, start - k) == _base(text, end - k + 1):
        shifts.append(-k)
        k += 1
    # By the number of bases, whatever the direction (key=abs). Of two moves equally long, the
    # one to the right comes first, because it was added first.
    return sorted(shifts, key=abs)


# =============================================================================
# CLEAN-UP
# =============================================================================
# clean_up() takes the steps in order. Each step has a function of its own below it, which gets
# the model and changes it. Where a step also gets sequence, that is the search sequence of the
# model's contig; code is the GeneticCode.

def clean_up(model, exons_before, sequence, code):
    """Clean up one model, in this order:
      1. a first or last exon shorter than BORROWED_EXON that lies mostly inside
         another gene's exon is dropped (miniprot borrowed it to reach the end of
         the reference);
      2. a first or last exon next to a gap of at least MIN_INTRON is dropped when it
         matches the reference poorly (POOR_END_EXONS). It is also dropped when it is
         short (UNSPLICED_END_EXON) and the gap fits neither splice rule, unless it
         matches the reference well (GOOD_END_EXON_LENGTH, GOOD_END_EXON_IDENTITY).
         The same goes for the exon that is then the end exon, until one is kept. No
         exon is dropped when those left would hold less than half of the match
         (MATCH_TO_KEEP);
      3. the model is cut at its first in-frame stop codon, when that stop lies
         in the last part of the gene (TRIM_AFTER);
      4. two exons are joined when the gap between them can be read through: it keeps
         the frame, and it holds no stop codon and no gap of the assembly (10 N or more
         in a row). Any other gap shorter than MIN_INTRON is flagged;
      5. the start is moved to a start codon and the end to a stop codon;
      6. reference_from and reference_to are set to the stretch of the reference that aligned
         to the exons of the finished model. This comes last, because the start of rps3 can
         move back over an exon that step 2 had dropped.
    When steps 1 or 2 drop the exon where the gene starts, the new first exon
    is trimmed so that the reading frame stays that of the alignment; when all
    its bases (1 or 2) belong to a codon begun in the dropped exon, it is
    dropped as well, and flagged (_drop_end_exon).
    Step 2 comes before step 4, so it also drops a poorly matching end exon behind a gap
    that can be read through. That is on purpose: a false last exon can lie in the ORF
    of an intron, and many of these ORFs are read on from the exon before the intron.
    Joined first, the ORF would become a part of the protein.

    exons_before is {gene: (contig, exons)} of all models before any clean-up, sequence the
    search sequence of the model's contig, code the GeneticCode. Nothing is given back: the
    steps change the model itself, and write into its flags what they did. Called by
    build_models().
    """
    # Steps 1 to 6 of the list above.
    _drop_borrowed_end_exons(model, exons_before)
    _drop_false_end_exons(model, sequence)
    _trim_at_first_stop(model, sequence, code)
    _join_gaps(model, sequence, code)
    _fix_ends(model, sequence, code)
    _update_reference_range(model)


def _drop_borrowed_end_exons(model, exons_before):
    """Drop a first or last exon shorter than BORROWED_EXON that lies mostly inside an exon of
    another gene (step 1 of clean_up()).

    exons_before: {gene: (contig, exons)} of every model before the clean-up. The two end exons
    are looked at once each, and a model of one exon is left as it is. Called by clean_up().
    """
    # A function inside the function: it can read model and exons_before without being given them.
    def inside_other(start, end):
        """The other gene with an exon that shares at least half of the bases of the exon
        start-end, or None.

        One case is special: two short end exons of two genes can each lie mostly inside
        the other (mutual, below). If each gene dropped its own, both genes would lose an
        end. So only the shorter of the two is dropped, the one with the larger share
        inside the other; when both are as long, nothing tells which gene borrowed from
        the other, and both stay.
        """
        exon_length = end - start + 1
        for other_gene, (other_contig, other_exons) in exons_before.items():
            if other_gene == model.gene or other_contig != model.contig:
                continue
            for other_start, other_end in other_exons:
                # shared counts the bases both exons cover; it is 0 or less when they do not meet.
                shared = min(end, other_end) - max(start, other_start) + 1
                # The two share less than half of this exon: on to the next exon of that gene.
                if 2 * shared < exon_length:
                    continue
                # Is the other exon a short end exon as well, of a gene with more than one exon (a
                # single one is never dropped), and at least half of it inside this one? Then only
                # the shorter of the two may go.
                other_length = other_end - other_start + 1
                other_is_end_exon = (other_start, other_end) in (other_exons[0], other_exons[-1])
                mutual = (len(other_exons) >= 2 and other_is_end_exon and other_length < BORROWED_EXON
                          and 2 * shared >= other_length)
                if mutual and exon_length >= other_length:
                    continue
                return other_gene
        return None

    for side in ("first", "last"):
        if len(model.exons) < 2:
            return
        start, end = model.exons[0] if side == "first" else model.exons[-1]
        other = inside_other(start, end)
        if end - start + 1 < BORROWED_EXON and other:
            # "first" and "last" here are along the + strand; the sentence names
            # the end of the gene it is on. On the - strand the two are swapped.
            if model.strand == "+":
                gene_end = side
            elif side == "first":
                gene_end = "last"
            else:
                gene_end = "first"
            model.flags.append(f"{gene_end} exon {model.place(start, end)} dropped (inside {other})")
            _drop_end_exon(model, (start, end))


def _drop_false_end_exons(model, sequence):
    """Drop the first and the last exons that the alignment added to reach the ends of the
    reference (step 2 of clean_up(), which gives the rules).

    First from the start of the gene inwards, then from its end inwards, one exon at a time,
    until an exon is kept. Each dropped exon gets a flag that says why. Called by clean_up().
    """
    # Counted before any exon goes, so that several exons dropped one after the other cannot take
    # most of the match with them. (_match_of() gives two numbers; the first is not needed here.)
    _amino_acids, identical_in_all = _match_of(model, model.exons)
    for side in ("first", "last"):
        while len(model.exons) >= 2:
            in_order = model.exons_in_reading_order()
            if side == "first":
                exon, neighbour = in_order[0], in_order[1]
            else:
                exon, neighbour = in_order[-1], in_order[-2]
            why = _why_false_end_exon(model, exon, neighbour, identical_in_all, sequence)
            if why is None:
                break
            model.flags.append(f"{side} exon {model.place(exon[0], exon[1])} dropped ({why})")
            _drop_end_exon(model, exon)


def _why_false_end_exon(model, exon, neighbour, identical_in_all, sequence):
    """Why an end exon is taken to be a false one, in words; None when it is kept.

    neighbour is the exon next to it; identical_in_all is how many amino acids of all exons
    were identical to the reference before this step dropped any. How well the exon matches the
    reference is read from miniprot's own line for it (_match_of()). An exon without such a
    line is neither a poor nor a good match: its intron alone decides. The words go into the
    flag, for example "only 25 % of its amino acids are identical to the reference". Called by
    _drop_false_end_exons().
    """
    # The gap between the two exons, along the + strand: from the end of the one on the left to
    # the start of the one on the right. A gap too short for an intron is left to _join_gaps().
    intron_start = min(exon[1], neighbour[1]) + 1
    intron_end = max(exon[0], neighbour[0]) - 1
    if intron_end - intron_start + 1 < MIN_INTRON:
        return None
    # Drop no exon when those left would hold less than half of the match (MATCH_TO_KEEP).
    others = [other for other in model.exons if other != exon]
    _amino_acids, identical_in_others = _match_of(model, others)
    if identical_in_others < MATCH_TO_KEEP * identical_in_all:
        return None

    # A poor match: below both numbers of one of the pairs in POOR_END_EXONS. (:.0f writes the
    # percentage without decimals.)
    good_match = False
    amino_acids, identical = _match_of(model, [exon])
    if amino_acids:
        identity = identical / amino_acids
        for length, lowest_identity in POOR_END_EXONS:
            if amino_acids < length and identity < lowest_identity:
                return f"only {100 * identity:.0f} % of its amino acids are identical to the reference"
        # A good match protects a short exon from the last rule, the one about its intron.
        good_match = amino_acids >= GOOD_END_EXON_LENGTH and identity >= GOOD_END_EXON_IDENTITY
    short = exon[1] - exon[0] + 1 < UNSPLICED_END_EXON
    if short and not good_match and not fits_splice_rule(sequence, model.strand, intron_start, intron_end):
        return "its intron fits no splice rule"
    return None


def _matches_in(model, exons):
    """The entries of model.exon_matches that lie in these exons. miniprot gives one for each of
    its exons, so an exon that _join_gaps() made from two has two. Called by _match_of() and
    _update_reference_range()."""
    # "Lie in" means that the two share at least one base, because the borders of an exon can
    # have moved since.
    return [match for match in model.exon_matches
            if any(match.end >= start and match.start <= end for start, end in exons)]


def _match_of(model, exons):
    """How well these exons match the reference protein: how many amino acids of it they match,
    and how many of these are identical. (0, 0) when miniprot gave no line for them.

    The second number is worked out from the share in miniprot's line: 40 amino acids with
    identity 0.95 are (40, 38.0). Called by _drop_false_end_exons() and _why_false_end_exon().
    """
    amino_acids = 0
    identical = 0
    for match in _matches_in(model, exons):
        matched = match.reference_to - match.reference_from + 1
        amino_acids += matched
        identical += matched * match.identity
    return amino_acids, identical


def _drop_end_exon(model, exon):
    """Remove an end exon (start, end) from the model, and keep the reading frame of the others.

    When it is the exon where the gene starts (its 5' end: the first exon along the + strand
    for a + strand gene, the last for a - strand gene), the codons of the next exon must keep
    the reading frame the alignment gave them. When the dropped exon ended inside a codon, the
    next exon begins with the other 1 or 2 bases of that codon (bases_to_complete_codon()):
    those bases are trimmed off, and the coding sequence then starts on a whole codon again.
    _fix_ends() then looks for the start codon in that frame. For example, a dropped exon of 31
    bases held ten codons and the first base of an eleventh; the other two bases of that codon
    begin the next exon, and go.
    When that next exon is no longer than the bases to skip (it then has 1 or 2
    bases), all its bases belong to a codon begun in the dropped exon: it is
    dropped as well, with a flag of its own, and the bases still to skip are
    taken from the exon after it. When it is the only exon left, it is kept as
    it is.
    Called by _drop_borrowed_end_exons() and _drop_false_end_exons().
    """
    five_prime = model.exons[0] if model.strand == "+" else model.exons[-1]
    model.exons = [e for e in model.exons if e != exon]
    # An exon at the other end of the gene leaves the frame as it is: codons are counted from the
    # gene's start.
    if exon != five_prime or not model.exons:
        return
    # The bases to trim off, 0 to 2. Once round the loop is enough, unless the next exon is as
    # short as that.
    dropped_length = exon[1] - exon[0] + 1
    skip = bases_to_complete_codon(dropped_length)
    while skip:
        # The exon where the gene now starts.
        new_start, new_end = model.exons[0] if model.strand == "+" else model.exons[-1]
        new_length = new_end - new_start + 1
        if new_length > skip:
            if model.strand == "+":
                model.exons[0] = (new_start + skip, new_end)
            else:
                model.exons[-1] = (new_start, new_end - skip)
            return
        if len(model.exons) == 1:
            return
        # The check column says so, as it does for the exon dropped before it.
        model.flags.append(f"exon {model.place(new_start, new_end)} dropped with it "
                           f"({new_length} bp, part of a codon begun in the dropped exon)")
        model.exons.remove((new_start, new_end))
        skip -= new_length


def _update_reference_range(model):
    """Set reference_from and reference_to to the stretch of the reference protein that aligned
    to the exons of the model. The opening before cox1 reads them (mito_opening.py: was the
    beginning of the gene found?), and the column reference_aligned of the genes table. An
    exon that was cut at a stop codon counts with its whole match. When miniprot gave no line for
    the exons, both numbers stay as they are. Called by clean_up()."""
    matches = _matches_in(model, model.exons)
    if matches:
        model.reference_from = min(match.reference_from for match in matches)
        model.reference_to = max(match.reference_to for match in matches)


def _trim_at_first_stop(model, sequence, code):
    """Cut the model after its first stop codon in frame, when that lies in the last part of the
    gene (step 3 of clean_up()). An earlier stop codon stays, and finish_models() flags it.

    The cut is rarely a good sign: miniprot aligned the gene beyond this stop codon, so most
    likely a base too many or too few before it shifts the reading frame, or the last exon is
    a false one. The check column therefore always names it. Called by clean_up().
    """
    # Read the joined exons codon by codon. stop_at is the number of coding bases up to and with
    # the first stop codon: 9 in ATGAAATAACCC. Nothing is cut when there is no stop codon, when
    # it is the last codon, or when it comes too early.
    coding = coding_sequence(sequence, model.exons, model.strand)
    stop_at = None
    for i in range(0, len(coding) - 2, 3):
        if coding[i:i + 3] in code.stops:
            stop_at = i + 3
            break
    if stop_at is None or stop_at == len(coding) or stop_at < TRIM_AFTER * len(coding):
        return
    # Keep the exons, in the gene's own order, up to and with that stop codon. used counts the
    # coding bases of the exons kept whole so far.
    kept = []
    used = 0
    for start, end in model.exons_in_reading_order():
        length = end - start + 1
        if used + length < stop_at:
            kept.append((start, end))
            used += length
            continue
        # The stop codon ends in this exon. Counted from the start of the gene, only as many of its
        # bases are kept as are still missing (remaining). On the - strand these are the ones with
        # the highest positions.
        remaining = stop_at - used
        if model.strand == "+":
            kept.append((start, start + remaining - 1))
        else:
            kept.append((end - remaining + 1, end))
        break
    # Only 1 or 2 bases of the last exon left: the stop codon arose by chance, where a false
    # last exon was joined to the gene. That exon goes altogether, and _fix_ends() then looks
    # for the stop codon after the exon before it.
    if remaining < 3:
        kept.pop()
    model.exons = sorted(kept)
    model.flags.append("cut at its first stop codon in frame: check the end")


def _join_gaps(model, sequence, code):
    """Join two exons when the gap between them can be read through (step 4 of clean_up()).

    A gap that can be read through is not an intron, however long it is: it keeps the reading
    frame and holds no stop codon, so the gene simply has more codons there than the reference.
    The gap is read on the gene's own strand, from its start (a - strand gene is turned into
    the coordinates of the reverse complement, and back at the end), so that the
    exons joined so far always begin at the gene's start and translate in its
    reading frame. Read along the + strand, a - strand gene would be read from its
    end, in a frame that depends on the exons not yet reached.
    Every gap joined gets a flag, and so does one that is kept although it is shorter than
    MIN_INTRON. Called by clean_up().
    """
    length = len(sequence)
    if model.strand == "+":
        text, exons = sequence, list(model.exons)
    else:
        text, exons = reverse_complement(sequence), to_reverse(model.exons, length)
    # joined holds the exons gone through so far, beginning with the first. Each further exon
    # makes the last one of them longer (its gap is joined) or is added as a new one.
    joined = [list(exons[0])]
    for start, end in exons[1:]:
        last_base = joined[-1][1]
        gap = start - last_base - 1
        # Read the gap in the frame of the gene. The exons so far can end inside a codon (begun
        # holds its bases), and the last codon of the gap can end in the next exon (rest: how many
        # bases it takes from there). With 2 bases begun and a gap of 9, rest is 1.
        coding = "".join(text[a - 1:b] for a, b in joined)
        begun = coding[len(coding) - len(coding) % 3:]
        rest = bases_to_complete_codon(len(begun) + gap)
        codons = begun + text[last_base:start - 1 + rest]
        holds_stop = "*" in code.translate(codons)
        # A run of 10 N or more is a gap of the assembly: what lies there is not known, so the
        # gene is not read through it. Fewer are unclear bases.
        assembly_gap = "N" * 10 in codons
        # Join them. The flag says so, and asks for a look when the gap is as long as an intron.
        if gap % 3 == 0 and not holds_stop and not assembly_gap:
            joined[-1][1] = end
            if gap < MIN_INTRON:
                why = "too short for an intron"
            else:
                why = "it can be read through, so probably not an intron: check by hand"
            flag = f"{gap} bp gap between two exons joined ({why})"
            model.flags.append(flag)
            # Where the gap lay, along the + strand, and its flag: (start, end, flag).
            # borrow_mini_exons() takes the flag away when it finds an intron there after all.
            place = (last_base + 1, start - 1)
            if model.strand == "-":
                place = to_reverse([place], length)[0]
            model.joined_gaps.append((place[0], place[1], flag))
            continue
        # Not joined: taken for an intron, but a gap this short can hardly be one.
        if gap < MIN_INTRON:
            model.flags.append(f"{gap} bp gap between two exons kept: check by hand")
        joined.append([start, end])
    joined = [tuple(e) for e in joined]
    model.exons = joined if model.strand == "+" else to_reverse(joined, length)


def _fix_ends(model, sequence, code):
    """Move the start to a start codon and the end to a stop codon.

    Read on the gene's own strand. Start: when the model does not start with
    ATG, look for ATG upstream (up to START_SEARCH_UP codons, never across a stop
    codon), then downstream (up to START_SEARCH_DOWN codons, within the first exon).
    Of the genes in the records of 745 fungi, 93 % start with ATG (of cox1, 76 %), so an
    ATG in frame close by is preferred even to another start codon of the genetic code at
    the model's start (code 4 allows eight, TTA and ATT among them, and an alignment often
    begins on one by chance). When there is no such ATG and the model's first codon is no
    start codon at all, look upstream for the other start codons. rps3 is treated
    apart: its first part is so little conserved that the alignment often begins well
    inside the gene. It starts at the first ATG of its open reading frame, however far
    upstream that lies (_first_atg_of_frame()).
    End: extend the last exon codon by codon (up to STOP_SEARCH codons) to the
    next stop codon. Without one, the model ends with its last whole codon (a last
    exon of 1 or 2 bases that would lose them all by this stays as it is).
    Neither search crosses a gap of N in a scaffold, because the sequence in the gap,
    and so the reading frame beyond it, is not known. (A single N, an unclear base, also ends
    the search upstream and the one for the stop codon.)
    On a circular contig neither search stops at position 1 (_reaches_position_1() says how).

    Where a linear contig may have cut off the start of the gene (_cut_ends()), no
    start codon is looked for. Where it may have cut off the end of the gene, a stop
    codon is looked for only within STOP_SEARCH_CUT codons. The comment on that
    setting says why. A gene can also begin right at a contig end, with only its first few
    amino acids missing (_begins_at_contig_end()). When its reading frame is open up to
    that end, the real start may lie on another contig, and no ATG is looked for
    downstream, as that would cut off real amino acids.

    What was moved is said in the flags. Called by clean_up() (step 5).
    """
    length = len(sequence)
    # Only a circular contig is searched with a copy of its first bases added, so a
    # search sequence as long as the contig itself means a linear contig.
    start_cut, end_cut, at_contig_end = False, False, False
    if length == model.contig_length:
        start_cut, end_cut = _cut_ends(model, model.contig_length)
        at_contig_end = _begins_at_contig_end(model, model.contig_length)
    # A gene close to position 1 of a circle is looked at in the copy, moved there by the length
    # of the contig, and moved back at the end when it still lies in the copy as a whole.
    moved_by = model.contig_length if _reaches_position_1(model, length) else 0
    placed = [(start + moved_by, end + moved_by) for start, end in model.exons]
    if model.strand == "+":
        text, exons = sequence, [list(e) for e in placed]
    else:
        text, exons = reverse_complement(sequence), [list(e) for e in to_reverse(placed, length)]
    # THE START. first is the gene's first base, in the coordinates of text.
    first = exons[0][0]
    # The first codon is read from the spliced exons: a first exon of 1 or 2 bases
    # holds only part of it.
    first_codon = "".join(text[a - 1:b] for a, b in exons)[:3]
    # rps3 is made longer up to the first ATG of its frame, even when it begins with an ATG.
    if model.gene == "rps3" and not start_cut:
        earlier = _first_atg_of_frame(text, first, code)
        if earlier is not None:
            first = earlier
            exons[0][0] = first
            first_codon = "ATG"
            model.flags.append("start moved to the first ATG of the reading frame")
    # Any gene whose first codon is not ATG. (For rps3, the search above has then found none.)
    if first_codon != "ATG" and not start_cut:
        # The nearest ATG upstream.
        chosen = _upstream_start(text, first, {"ATG"}, code)
        # The codons between the contig end and the gene; a stop codon among them closes the frame.
        # (first - 1) % 3 leaves out the 1 or 2 bases at the contig end that are no whole codon.
        codons_before = text[(first - 1) % 3:first - 1]
        open_to_contig_end = at_contig_end and "*" not in code.translate(codons_before)
        # No ATG upstream: the nearest one downstream, unless the real start may lie beyond the
        # contig end.
        if chosen is None and not open_to_contig_end:
            for k in range(1, START_SEARCH_DOWN + 1):
                position = first + 3 * k
                # The whole ATG must lie in the first exon.
                if text[position - 1:position + 2] == "ATG" and position + 2 <= exons[0][1]:
                    chosen = position
                    break
        # No ATG close by, and the first codon is no start codon: the nearest other start codon
        # upstream. Without one the start stays where it is, and finish_models() flags it.
        if chosen is None and first_codon not in code.starts:
            chosen = _upstream_start(text, first, code.starts, code)
        if chosen is not None:
            exons[0][0] = chosen
            model.flags.append("start moved to a start codon")
    # THE END. The last three coding bases are looked at even when the number of coding bases is
    # no multiple of 3: a gene with a frameshift inside still ends with its stop codon.
    coding = "".join(text[a - 1:b] for a, b in exons)
    if coding[-3:] not in code.stops:
        # end is the last base of the last whole codon. The codons after it are read one by one:
        # number k is the bases end + 3k - 2 to end + 3k. (When the last exon is a single base, the
        # first of these codons can be read wrongly, because its own first base lies before the
        # intron. finish_models() then finds that the stop codon does not fit, and flags it.)
        end = exons[-1][1] - len(coding) % 3
        if end >= exons[-1][0]:
            exons[-1][1] = end              # whole codons only
        # Only a few codons on where a contig end may have cut off the end of the gene.
        reach = STOP_SEARCH_CUT if end_cut else STOP_SEARCH
        for k in range(1, reach + 1):
            codon = text[end + 3 * k - 3:end + 3 * k]
            if len(codon) < 3 or "N" in codon:
                break                       # the contig ends here, or a gap in a scaffold begins
            if codon in code.stops:
                exons[-1][1] = end + 3 * k
                model.flags.append("end extended to the next stop codon")
                break
    # Back to the + strand, and from the copy back to where the gene lay.
    exons = [tuple(e) for e in exons]
    if model.strand == "-":
        exons = to_reverse(exons, length)
    if moved_by and exons[0][0] > model.contig_length:
        exons = [(start - moved_by, end - moved_by) for start, end in exons]
    elif moved_by:
        # The gene crosses position 1 now and stays in the copy. What is known of its exons and
        # of its joined gaps moves with it.
        for match in model.exon_matches:
            match.start += moved_by
            match.end += moved_by
        model.joined_gaps = [(start + moved_by, end + moved_by, flag) for start, end, flag in model.joined_gaps]
    model.exons = exons


def _reaches_position_1(model, length):
    """Whether _fix_ends() has to look at a gene in the copy that follows a circular contig.

    On a circle, the bases before position 1 are the last bases of the contig. The search for
    the start codon of a + strand gene that lies just after position 1, or for the stop codon
    of a - strand gene there, runs past position 1 and needs them. In the search sequence,
    length bases long, they stand right before the copy of the contig's first bases, so the
    gene is looked at there. Without this, a cox1 that begins a few bases after position 1
    could be given a start codon too far into the gene.
    True when all three hold:
      * the contig is a circle;
      * the gene lies so close to position 1 that a search can run past it. rps3 on the +
        strand counts wherever it lies, because the search for its first ATG has no limit (on
        the - strand that search runs to the right and reaches the copy by itself);
      * the copy is long enough for the whole gene and the bases searched after it.
    Called by _fix_ends().
    """
    # A search sequence longer than the contig has the copy, so the contig is a circle. (A
    # contig_length of 0 means that it is not known.) reach is the longest of the searches for a
    # start or a stop codon, in bases.
    circular = 0 < model.contig_length < length
    reach = 3 * max(START_SEARCH_UP, STOP_SEARCH)
    close_to_1 = model.start <= reach or (model.gene == "rps3" and model.strand == "+")
    return circular and close_to_1 and model.end + model.contig_length + reach <= length


def _cut_ends(model, contig_length):
    """Whether a linear contig may have cut off the start of a gene, and whether it
    may have cut off the end of the gene: (start cut, end cut).

    That is so when more than 10 % of the reference protein did not align on that side
    of the gene, and the contig stops close by (within one intron of LONGEST_INTRON, 5 kb,
    plus EDGE): the missing part may then lie on another contig. The 5 kb also hold in a
    large genome, where longer introns are looked for: with 15 kb, the tests called 48 more
    whole genes cut, and found only 11 more of the genes that really were cut.
    Called by _fix_ends(), finish_models() and _partial_reasons().
    """
    # The amino acids of the reference before and after the stretch that aligned, and the bases
    # from the model to the two ends of the contig.
    missing_start = model.aligned_from - 1
    missing_end = model.reference_length - model.aligned_to
    to_left = model.start - 1
    to_right = contig_length - model.end
    # The start of a + strand gene faces the contig's start; that of a - strand
    # gene, the contig's end.
    from_gene_start = to_left if model.strand == "+" else to_right
    from_gene_end = to_right if model.strand == "+" else to_left
    reach = LONGEST_INTRON + EDGE
    start_cut = missing_start > 0.1 * model.reference_length and from_gene_start <= reach
    end_cut = missing_end > 0.1 * model.reference_length and from_gene_end <= reach
    return start_cut, end_cut


def _begins_at_contig_end(model, contig_length):
    """Whether a gene on a linear contig begins within EDGE bases of the contig end it faces,
    while the reference protein begins earlier: the first few amino acids of the gene may
    then lie on another contig. Called by _fix_ends() and finish_models()."""
    before_gene = model.start - 1 if model.strand == "+" else contig_length - model.end
    return before_gene < EDGE and model.reference_from > 1


def _upstream_start(text, first, wanted, code):
    """The nearest codon of the set wanted upstream of position first, in frame
    (first - 3, first - 6, ... up to START_SEARCH_UP codons), or None. The
    search stops at a stop codon, which would end the protein before the gene,
    at a gap of N in a scaffold (or a single N), and at the start of the sequence.

    text is the strand of the gene, read in its own direction, so "upstream" is always to the
    left. Called by _fix_ends(), first for ATG alone, and then, for a gene that has no ATG close
    by and does not begin with any other start codon, for every start codon of the genetic code.
    """
    for k in range(1, START_SEARCH_UP + 1):
        # The codon k places upstream begins at position.
        position = first - 3 * k
        if position < 1:
            return None
        codon = text[position - 1:position + 2]
        if codon in code.stops or "N" in codon:
            return None
        if codon in wanted:
            return position
    return None


def _first_atg_of_frame(text, first, code):
    """The ATG furthest upstream of position first, in frame, before the reading frame is
    closed by a stop codon, a gap of N (or a single N) or the start of the sequence; None when
    there is none. Called by _fix_ends(), for rps3 alone."""
    # Codon by codon to the left. found is overwritten by every further ATG, so the last one
    # stays.
    found = None
    position = first - 3
    while position >= 1:
        codon = text[position - 1:position + 2]
        if codon in code.stops or "N" in codon:
            break
        if codon == "ATG":
            found = position
        position -= 3
    return found


# =============================================================================
# MINI-EXONS
# =============================================================================
def _overlap(exon, other_exon):
    """Whether two exons, (start, end) each, have at least one base in common. Called by
    borrow_mini_exons()."""
    # That is so when each of them begins before the other one ends, or on its last base.
    return exon[0] <= other_exon[1] and other_exon[0] <= exon[1]


def borrow_mini_exons(base_models, sensitive_models, sequences, code):
    """Add the mini-exons of the sensitive models to the base models.

    For each intron of a base model, the sensitive model of the same gene (same
    contig and strand) is read between the two exons that flank the intron. The
    stretch is taken over when:
      * the sensitive model has one or two exons of at most MAX_MINI_EXON bases
        wholly inside the intron (a longer exon there is passed over), and exactly
        one exon that overlaps each flanking exon of the base model;
      * every intron of the new stretch is at least MIN_INTRON long and fits the
        group I or the group II rule;
      * the coding length changes by a multiple of 3 (the reading frame of the
        rest of the gene is kept), and the joined exons have no more stop codons
        than before.
    The flanking exons then end where the sensitive model ends them: miniprot no
    longer has to stretch them into the intron to make up the mini-exon's amino
    acids.

    base_models and sensitive_models are the {gene: GeneModel} that build_models() made from the
    two miniprot runs, sequences the search sequence of each contig, code the GeneticCode. The
    base models are changed themselves, and a flag says how many exons were added. Called by
    find_protein_genes() in mito_annotation.py.
    """
    for gene, model in base_models.items():
        other = sensitive_models.get(gene)
        if other is None or other.contig != model.contig or other.strand != model.strand:
            continue
        sequence = sequences[model.contig]
        exons = list(model.exons)
        # Go through the introns: intron i lies between exon i and exon i + 1, here called left
        # and right. All positions are along the + strand, also for a gene on the - strand.
        i = 0
        while i < len(exons) - 1:
            left, right = exons[i], exons[i + 1]
            intron_start, intron_end = left[1] + 1, right[0] - 1
            # From the sensitive model: the short exons that lie inside the intron without
            # touching the exons beside it (minis), and its exons of any length that overlap the
            # left exon (other_left) or the right one (other_right).
            minis = []
            other_left = []
            other_right = []
            for exon in other.exons:
                inside_intron = exon[0] > intron_start and exon[1] < intron_end
                exon_length = exon[1] - exon[0] + 1
                if inside_intron and exon_length <= MAX_MINI_EXON:
                    minis.append(exon)
                if _overlap(exon, left):
                    other_left.append(exon)
                if _overlap(exon, right):
                    other_right.append(exon)
            if 1 <= len(minis) <= 2 and len(other_left) == 1 and len(other_right) == 1:
                # stretch replaces the two exons: the left one with its new end, the mini-exons,
                # and the right one with its new start. trial is the whole model with it.
                stretch = [(left[0], other_left[0][1])] + minis + [(other_right[0][0], right[1])]
                trial = exons[:i] + stretch + exons[i + 2:]
                # Is every intron of the stretch long enough, and does it fit a splice rule? zip()
                # pairs each exon of the stretch with the next one; an intron lies between the two.
                introns_fit = True
                for exon, next_exon in zip(stretch, stretch[1:]):
                    start, end = exon[1] + 1, next_exon[0] - 1
                    long_enough = end - start + 1 >= MIN_INTRON
                    if not long_enough or not fits_splice_rule(sequence, model.strand, start, end):
                        introns_fit = False
                # The coding bases and the stop codons inside the gene, before and after. [:-1]
                # leaves out the last codon, where the stop codon belongs.
                old_length = sum(b - a + 1 for a, b in exons)
                new_length = sum(b - a + 1 for a, b in trial)
                old_stops = code.translate(coding_sequence(sequence, exons, model.strand))[:-1].count("*")
                new_stops = code.translate(coding_sequence(sequence, trial, model.strand))[:-1].count("*")
                if introns_fit and (new_length - old_length) % 3 == 0 and new_stops <= old_stops:
                    # Take it over, and go on with the intron after the right exon.
                    exons = trial
                    model.mini_exons += len(minis)
                    i += len(stretch) - 1
                    continue
            i += 1
        if model.mini_exons:
            model.exons = exons
            # A gap that _join_gaps() had closed can lie in a stretch that is an intron now, so in
            # none of the exons any more. Its flag no longer holds, and goes.
            for start, end, flag in model.joined_gaps:
                if not any(exon_start < start and end < exon_end for exon_start, exon_end in exons):
                    model.flags.remove(flag)
            word = "mini-exon" if model.mini_exons == 1 else "mini-exons"
            model.flags.append(f"{model.mini_exons} {word} of at most {MAX_MINI_EXON} bp added from the sensitive alignment")


# =============================================================================
# FINAL CHECKS
# =============================================================================
def finish_models(models, sequences, contig_lengths, circular, code):
    """Check each model's codons, record whether its two ends are known, flag what
    may be cut by a contig end, and mark weak matches. circular says, per contig,
    whether it is a circle.

    A model on a circular contig that the clean-up left wholly in the copy of the
    contig's first bases (its first exon dropped, say, from a gene that crossed
    position 1) is first moved back by the contig's length, to the same bases at
    the contig's start; otherwise it would be reported as crossing position 1.

    models is {gene: GeneModel} (build_models()). sequences and contig_lengths give the search
    sequence and the own length of each contig. The models are changed themselves: start_known,
    end_known, status and flags are set, and nothing is given back. Called by
    find_protein_genes() in mito_annotation.py and find_cox1() in mito_opening.py.
    """
    for model in models.values():
        contig_length = contig_lengths[model.contig]
        if circular[model.contig] and model.start > contig_length:
            model.exons = [(start - contig_length, end - contig_length) for start, end in model.exons]
        # The codons: the first, the last, a stop codon in between (* in the protein), and a
        # number of bases that is no multiple of 3. The last two can have the same cause, a
        # frameshift, so the last one is named only when there is no stop codon inside.
        sequence = sequences[model.contig]
        coding = coding_sequence(sequence, model.exons, model.strand)
        protein = code.translate(coding)
        if coding[:3] not in code.starts:
            model.flags.append("no start codon at the start of the model")
        elif coding[:3] != "ATG":
            model.flags.append(f"starts with {coding[:3]}, not ATG: the true start may lie elsewhere")
        if coding[-3:] not in code.stops:
            model.flags.append("no stop codon at the end of the model")
        # protein[:-1] leaves out the last codon, where the stop codon belongs.
        if "*" in protein[:-1]:
            model.flags.append("stop codon inside the gene (a frameshift, a missed exon, or a pseudogene)")
        elif len(coding) % 3 != 0:
            model.flags.append("not a whole number of codons (a frameshift)")
        # Are the two ends of the gene known? By its codons first, then by the contig ends.
        model.start_known = coding[:3] == "ATG"
        model.end_known = coding[-3:] in code.stops
        if not circular[model.contig]:
            # Where a contig end may have cut the gene, a start or stop codon at the end of the
            # model can be there by chance, so that end counts as not known. An ATG right at a
            # contig end can also be a methionine inside the gene, even with little missing: it
            # is taken for that when the reference protein begins earlier.
            start_cut, end_cut = _cut_ends(model, contig_length)
            if start_cut or _begins_at_contig_end(model, contig_length):
                model.start_known = False
            if end_cut:
                model.end_known = False
            reasons = _partial_reasons(model, contig_length)
            if reasons:
                model.status = "partial"
                model.flags.append("may be cut by the contig end (partial gene): " + ", ".join(reasons))
        # A weak match is told by the whole alignment, with the exons that the clean-up dropped.
        # Of a gene cut by a contig end only a part can align, so the higher limit of the nad
        # genes does not hold for it.
        limit = WEAK_MATCH
        if model.gene.startswith("nad") and model.status != "partial":
            limit = WEAK_MATCH_NAD
        if model.identity * model.aligned_share < limit:
            # In front of the other flags: it matters most.
            model.status = "weak_match"
            model.flags.insert(0, f"weak match only (the whole alignment: identity {model.identity:.2f}, "
                                  f"{100 * model.aligned_share:.0f} % of the reference): "
                                  "probably not a real gene, or a poor model of a divergent one")


def _partial_reasons(model, contig_length):
    """Why a model on a linear contig may be only part of its gene.

    Either it reaches within EDGE bases of a contig end, or a contig end may have cut
    off its start or its end (_cut_ends()). Gives back the reasons as a list of phrases for the
    flag, for example ["the first 40 amino acids of the reference did not align"]; the list is
    empty when nothing says that the gene is cut. Called by finish_models().
    """
    reasons = []
    if model.start <= EDGE or model.end > contig_length - EDGE:
        reasons.append("it reaches the end of the contig")
    start_cut, end_cut = _cut_ends(model, contig_length)
    if start_cut:
        missing = model.aligned_from - 1
        reasons.append(f"the first {missing} amino acids of the reference did not align")
    if end_cut:
        missing = model.reference_length - model.aligned_to
        reasons.append(f"the last {missing} amino acids of the reference did not align")
    return reasons


def reference_species(reference):
    """The species of a reference protein name (gene|record|species), or an empty text when the
    name has none: "cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta" gives "Russula compacta".
    Used by gene_rows() in mito_annotation.py (column closest_reference)."""
    parts = reference.split("|")
    return parts[2].replace("_", " ") if len(parts) > 2 else ""


def reference_record(reference):
    """The accession of the genome a reference protein comes from, or an empty text when its
    name has none: "cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta" gives "NC_037773". Used by
    gene_rows() in mito_annotation.py (column reference_record)."""
    parts = reference.split("|")
    if len(parts) < 2:
        return ""
    # The second part of the name, up to its first colon.
    return parts[1].split(":")[0]

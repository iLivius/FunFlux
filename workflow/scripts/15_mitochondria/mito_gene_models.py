#!/usr/bin/env python3
"""Gene models of the protein genes of a mitochondrial genome, from miniprot.

NEW in FunFlux 2.2.0. Not run on its own: mito_annotation.py (rule
annotate_mitochondrion, 15_mitochondria.smk) imports it, and mito_opening.py (rule
open_mitochondrion_at_cox1), which needs the place of one gene. It turns miniprot's
alignments of reference proteins into one model per gene, with its exons and
introns, and writes the splice-site file miniprot is given.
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
# Coordinates. Everything here works on the "search sequence" of a contig: the
# contig itself, or, for a circular contig, the contig followed by a copy of its
# first bases (mito_annotation.py explains why). Positions are 1-based and
# inclusive, on the + strand, as in GFF3. A model on the - strand is turned into
# the coordinates of the reverse complement where a step needs to read the gene
# from its start to its end, and turned back afterwards.

import re
from dataclasses import dataclass, field

from Bio.Data import CodonTable
from Bio.Seq import Seq


# The protein genes looked for, and the product names written in the tables.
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
CORE_GENES = list(PRODUCTS)

# The miniprot settings of the two runs (mito_annotation.py starts them). One more, the
# longest intron to look for, depends on the genome: longest_intron_option() below gives it.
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
# the median length of all reference proteins of its gene.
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

# On a linear contig, a model this close to an end may be cut by it.
EDGE = 100

# A model whose identity times the share of its reference that aligned (before the clean-up
# dropped any exon) is below this is a weak match, not a gene. A nad gene needs a little
# more, because miniprot "finds" pieces of them in yeasts that have none: in the test genomes
# these chance matches reached 0.30, and every real nad gene but one 0.315 or more. (Of a gene
# cut by a contig end only a part can align, so the higher limit does not hold for it.) The
# limits also cost a few real genes of the test genomes: 5 of the 377 of rps3, which is
# little conserved, one nad6 and one cox3. A weak match stays in the genes table, with
# status weak_match, but is not counted as a gene.
WEAK_MATCH = 0.25
WEAK_MATCH_NAD = 0.31


def longest_intron_option(genome_length):
    """miniprot's option for the longest intron (-G), for a mitochondrial genome of this length."""
    longest = LONGEST_INTRON_IN_LARGE_GENOME if genome_length >= LARGE_GENOME else LONGEST_INTRON
    return ["-G", str(longest)]


COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def reverse_complement(sequence):
    """The reverse complement of a DNA string; upper and lower case are kept."""
    return sequence.translate(COMPLEMENT)[::-1]


# =============================================================================
# THE GENETIC CODE
# =============================================================================
class GeneticCode:
    """The start codons, stop codons and translation of one NCBI genetic code."""

    def __init__(self, number):
        table = CodonTable.unambiguous_dna_by_id[number]
        self.number = number
        self.stops = set(table.stop_codons)
        self.starts = set(table.start_codons)

    def translate(self, coding):
        """Translate whole codons; a partial codon at the end is left out."""
        usable = len(coding) - len(coding) % 3
        return str(Seq(coding[:usable]).translate(table=self.number))


# =============================================================================
# SPLICE SITES FOR MINIPROT
# =============================================================================
def splice_sites(name, sequence):
    """Yield the lines of miniprot's --spsc file for one sequence.

    Each line is: sequence name, offset, strand, D (donor, the 5' end of an
    intron) or A (acceptor, its 3' end), score. The offset is the number of bases
    to the left of the splice junction on the + strand (checked on two genomes:
    with only the record's own introns allowed, miniprot reproduced every one of
    them with this counting and none with the next or previous base). Sites that
    fit the group I or group II rule get score 0; miniprot gives every other place
    the --spsc0 penalty.
    """
    length = len(sequence)
    reverse = reverse_complement(sequence)
    for strand, text in (("+", sequence), ("-", reverse)):
        for left in range(1, length):
            # The junction lies between text[left - 1] and text[left].
            donor = text[left - 1] == "T" or text[left:left + 3] == "GTG"
            acceptor = text[left - 1] == "G" or (left >= 2 and text[left - 2] == "A" and text[left - 1] in "CT")
            # On the - strand, 'left' bases of the reverse complement are
            # length - left bases of the + strand on the other side.
            offset = left if strand == "+" else length - left
            if donor:
                yield f"{name}\t{offset}\t{strand}\tD\t0\n"
            if acceptor:
                yield f"{name}\t{offset}\t{strand}\tA\t0\n"


def splice_rules_fitted(sequence, strand, start, end):
    """The splice rules the intron start..end (+ strand coordinates) fits: a list
    that holds "group I", "group II", both or neither.

    The intron is read on the strand of its gene: on the - strand, its 5' end is
    at 'end' and the exon before it lies to its right.
    """
    if strand == "+":
        before = sequence[start - 2] if start >= 2 else "N"
        first_three = sequence[start - 1:start + 2]
        last_two = sequence[end - 2:end]
    else:
        before = reverse_complement(sequence[end:end + 1]) if end < len(sequence) else "N"
        first_three = reverse_complement(sequence[end - 3:end])
        last_two = reverse_complement(sequence[start - 1:start + 1])
    rules = []
    if before == "T" and last_two[-1:] == "G":
        rules.append("group I")
    if first_three == "GTG" and last_two[:1] == "A" and last_two[-1:] in ("C", "T"):
        rules.append("group II")
    return rules


def fits_splice_rule(sequence, strand, start, end):
    """True when the intron start..end (+ strand coordinates) fits group I or II."""
    return len(splice_rules_fitted(sequence, strand, start, end)) > 0


# =============================================================================
# READING MINIPROT
# =============================================================================
@dataclass
class ExonMatch:
    """One CDS line of miniprot: an exon, and the stretch of the reference protein it matches."""
    start: int
    end: int
    reference_from: int       # the first and the last amino acid of the reference it matches
    reference_to: int
    identity: float           # the share of them that is identical, 0 to 1


@dataclass
class Alignment:
    """One miniprot alignment of a reference protein to a contig."""
    alignment_id: str
    reference: str            # the reference protein: gene|record|species
    gene: str
    contig: str
    strand: str
    score: float
    identity: float           # share of identical amino acids, 0 to 1
    reference_from: int       # the stretch of the reference protein that aligned
    reference_to: int
    reference_length: int
    pieces: list = field(default_factory=list)   # [(start, end)] of the CDS pieces
    matches: list = field(default_factory=list)  # one ExonMatch per CDS line

    @property
    def start(self):
        return min(a for a, b in self.pieces)

    @property
    def end(self):
        return max(b for a, b in self.pieces)


def read_miniprot_gff(path, reference_lengths):
    """Read miniprot's GFF3 output into a list of Alignments.

    miniprot writes one mRNA line per alignment, with the reference protein and
    the stretch of it that aligned in its Target attribute, and one CDS line per
    exon, with the stretch that this exon matches and how well: the ExonMatch
    records, which the clean-up reads.
    reference_lengths gives the length of every reference protein (from the
    reference FASTA).
    """
    alignments = {}
    pieces = {}
    matches = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attributes = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            if fields[2] == "mRNA":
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
                start, end = int(fields[3]), int(fields[4])
                target = attributes["Target"].split()
                pieces.setdefault(attributes["Parent"], []).append((start, end))
                match = ExonMatch(start, end, reference_from=int(target[1]), reference_to=int(target[2]),
                                  identity=float(attributes.get("Identity", "0")))
                matches.setdefault(attributes["Parent"], []).append(match)
    result = []
    for alignment_id, alignment in alignments.items():
        alignment.pieces = merge_touching(pieces.get(alignment_id, []))
        alignment.matches = matches.get(alignment_id, [])
        if alignment.pieces:
            result.append(alignment)
    return result


def merge_touching(intervals):
    """Sort intervals and join those that overlap or touch.

    In the sensitive run an intron costs miniprot less than a frameshift, so it can write a
    frameshift inside an exon as an "intron" of about 0 bases: two CDS lines that touch or
    overlap. In the base run a frameshift stays inside one CDS line."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def choose_alignments(alignments, contig_lengths, reference_lengths):
    """One alignment per gene for the whole genome: {gene: Alignment}.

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
    """
    medians = {}
    lengths_by_gene = {}
    for reference, length in reference_lengths.items():
        lengths_by_gene.setdefault(reference.split("|")[0], []).append(length)
    for gene, lengths in lengths_by_gene.items():
        lengths.sort()
        medians[gene] = lengths[len(lengths) // 2]

    best = {}
    for alignment in alignments:
        if alignment.gene not in PRODUCTS:
            continue
        contig_length = contig_lengths[alignment.contig]
        if alignment.start > contig_length:
            continue
        if alignment.end - alignment.start + 1 > contig_length:
            continue
        median = medians.get(alignment.gene, 0)
        low, high = LENGTH_FILTER
        if not (low * median <= alignment.reference_length <= high * median):
            continue
        current = best.get(alignment.gene)
        if current is None or alignment.score > current.score:
            best[alignment.gene] = alignment
    return best


# =============================================================================
# GENE MODELS
# =============================================================================
@dataclass
class GeneModel:
    """One protein gene: where it lies, how it was found, and what to check."""
    gene: str
    contig: str
    strand: str
    exons: list               # [(start, end)], sorted along the + strand
    reference: str
    identity: float
    reference_from: int       # the first and the last amino acid of the reference that aligned to
    reference_to: int         # the exons; the clean-up sets both again (_update_reference_range())
    reference_length: int
    flags: list = field(default_factory=list)   # plain sentences for the check column
    mini_exons: int = 0       # how many exons borrow_mini_exons() added
    status: str = "complete"  # complete, partial or weak_match
    contig_length: int = 0    # the contig's own length, for the positions in the flags
    exon_matches: list = field(default_factory=list)   # one ExonMatch per CDS line of miniprot
    joined_gaps: list = field(default_factory=list)    # [(start, end, flag)] of _join_gaps()
    # Whether the gene really starts and ends where the model does. finish_models() sets both,
    # and the GenBank, GFF3 and FASTA files mark an end that is not known (mito_files.py).
    start_known: bool = True  # it starts with ATG, and no contig end may have cut off its start
    end_known: bool = True    # it ends with a stop codon, and no contig end may have cut off its end

    def __post_init__(self):
        # Python runs this once, right after a GeneModel is made, so before the clean-up drops
        # any exon. It keeps which stretch of the reference the whole alignment covers, and
        # which share of the reference that is. _cut_ends() (was the gene cut by a contig end?)
        # and finish_models() (is the match a weak one?) go by the whole alignment: where an exon
        # was dropped, the gene is mostly whole all the same and only differs from the reference.
        # (Of 2,041 genes cut by a contig end in the tests, 15 were called complete for this
        # reason, because the missing part had matched a false exon.)
        self.aligned_from = self.reference_from
        self.aligned_to = self.reference_to
        self.aligned_share = self.coverage

    @property
    def start(self):
        return self.exons[0][0]

    @property
    def end(self):
        return self.exons[-1][1]

    @property
    def coverage(self):
        """The share of the reference protein that the exons match (0 to 1)."""
        if self.reference_length <= 0:
            return 0.0
        return (self.reference_to - self.reference_from + 1) / self.reference_length

    def introns(self):
        """The introns as (start, end), sorted along the + strand."""
        return [(left[1] + 1, right[0] - 1) for left, right in zip(self.exons, self.exons[1:])]

    def place(self, start, end):
        """A stretch of the search sequence written in the contig's own positions,
        for a flag: "120-180". On a circular contig, a position beyond the contig's
        end lies in the copy of its first bases and is written as the position it
        copies (the position minus the contig's length)."""
        return f"{contig_position(start, self.contig_length)}-{contig_position(end, self.contig_length)}"


def contig_position(position, contig_length):
    """A position of the search sequence as a position of the contig itself.

    The search sequence of a circular contig is the contig followed by a copy of
    its first bases, so a position beyond the contig's end is that position minus
    the contig's length. With contig_length 0 (not known) the position is kept.
    """
    if contig_length and position > contig_length:
        return position - contig_length
    return position


def to_contig(start, end, length):
    """A stretch of a search sequence (start..end) in the contig's own positions.

    Gives back a list of (start, end) pieces: one piece, or two when the stretch
    runs from the contig into the copy of its start (it crosses position 1 of the
    circular contig). A stretch wholly in the copy is moved back by the length.
    """
    if end <= length:
        return [(start, end)]
    if start > length:
        return [(start - length, end - length)]
    return [(start, length), (1, end - length)]


def to_reverse(exons, length):
    """Exon coordinates on the reverse complement of a sequence of this length
    (position x becomes length - x + 1), sorted again. Applying it twice gives
    the original coordinates."""
    return sorted((length - end + 1, length - start + 1) for start, end in exons)


def coding_sequence(sequence, exons, strand):
    """The joined exons, read from the gene's start to its stop."""
    if strand == "+":
        return "".join(sequence[start - 1:end] for start, end in exons)
    return reverse_complement("".join(sequence[start - 1:end] for start, end in exons))


def build_models(chosen, sequences, code, contig_lengths=None):
    """Turn the chosen alignments into GeneModels, intron borders refined and
    cleaned up (see clean_up()). sequences gives each contig's search sequence;
    contig_lengths (optional) each contig's own length, so that the positions in
    the flags are the contig's own."""
    models = {}
    for gene, alignment in chosen.items():
        sequence = sequences[alignment.contig]
        exons = refine_intron_borders(sequence, alignment.pieces, alignment.strand, code)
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
    """
    length = len(sequence)
    if strand == "+":
        text, coding_exons = sequence, list(exons)
    else:
        text, coding_exons = reverse_complement(sequence), to_reverse(exons, length)
    refined = [list(exon) for exon in coding_exons]
    for i in range(len(refined) - 1):
        start, end = refined[i][1] + 1, refined[i + 1][0] - 1
        if _fits(text, start, end):
            continue
        chosen = 0
        shifts = _equivalent_shifts(text, start, end)
        for rule in (_fits_group_one, _fits_group_two):
            candidates = [k for k in shifts if rule(text, start + k, end + k)]
            if candidates:
                chosen = candidates[0]
                break
        if chosen == 0:
            # The internal stop codons of the model as it stands (the last codon,
            # where the stop belongs, is not counted).
            stops_now = _internal_stops(text, refined, code)
            for k in (1, -1, 2, -2, 3, -3, 4, -4):
                if not _fits(text, start + k, end + k):
                    continue
                trial = [list(exon) for exon in refined]
                trial[i][1] += k
                trial[i + 1][0] += k
                if trial[i][1] < trial[i][0] or trial[i + 1][0] > trial[i + 1][1]:
                    continue
                if _internal_stops(text, trial, code) <= stops_now:
                    chosen = k
                    break
        if chosen != 0 and refined[i][1] + chosen >= refined[i][0] and refined[i + 1][0] + chosen <= refined[i + 1][1]:
            refined[i][1] += chosen
            refined[i + 1][0] += chosen
    refined = [tuple(exon) for exon in refined]
    if strand == "-":
        refined = to_reverse(refined, length)
    return refined


def _internal_stops(text, exons, code):
    """How many stop codons the joined exons hold before their last codon, read
    from the first exon's first base (text is the gene's own strand)."""
    joined = "".join(text[a - 1:b] for a, b in exons)
    return code.translate(joined)[:-1].count("*")


def _base(text, position):
    """The base at a 1-based position, or N outside the sequence."""
    if 1 <= position <= len(text):
        return text[position - 1]
    return "N"


def _fits_group_one(text, start, end):
    return _base(text, start - 1) == "T" and _base(text, end) == "G"


def _fits_group_two(text, start, end):
    head = "".join(_base(text, p) for p in range(start, start + 3))
    return head == "GTG" and _base(text, end - 1) == "A" and _base(text, end) in ("C", "T")


def _fits(text, start, end):
    return _fits_group_one(text, start, end) or _fits_group_two(text, start, end)


def _equivalent_shifts(text, start, end):
    """The shifts k for which the intron (start + k, end + k) leaves the same
    spliced sequence, nearest first."""
    shifts = [0]
    k = 1
    while k <= MAX_SLIDE and _base(text, start + k - 1) == _base(text, end + k):
        shifts.append(k)
        k += 1
    k = 1
    while k <= MAX_SLIDE and _base(text, start - k) == _base(text, end - k + 1):
        shifts.append(-k)
        k += 1
    return sorted(shifts, key=abs)


# =============================================================================
# CLEAN-UP
# =============================================================================
def clean_up(model, exons_before, sequence, code):
    """Clean up one model, in this order:
      1. a first or last exon shorter than BORROWED_EXON that lies mostly inside
         another gene's exon is dropped (miniprot borrowed it to reach the end of
         the reference);
      2. a first or last exon next to a gap of at least MIN_INTRON is dropped when it
         matches the reference poorly (POOR_END_EXONS). It is also dropped when it is
         short (UNSPLICED_END_EXON) and the gap fits neither splice rule, unless it
         matches the reference well (GOOD_END_EXON_LENGTH, GOOD_END_EXON_IDENTITY).
         The same goes for the exon that is then the end exon, until one is kept. An
         exon that holds most of the match is never dropped (MATCH_TO_KEEP);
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
    """
    _drop_borrowed_end_exons(model, exons_before)
    _drop_false_end_exons(model, sequence)
    _trim_at_first_stop(model, sequence, code)
    _join_gaps(model, sequence, code)
    _fix_ends(model, sequence, code)
    _update_reference_range(model)


def _drop_borrowed_end_exons(model, exons_before):
    # exons_before: {gene: (contig, exons)} of every model before the clean-up.
    # inside_other() names the other gene with an exon that shares at least half of
    # the bases of the exon start-end, or gives None. shared counts the bases both
    # exons cover; it is 0 or less when they do not meet.
    # One case is left alone: two short end exons of two genes that each lie mostly
    # inside the other (mutual). Each gene's clean-up would then drop its own exon,
    # and both genes would lose an end. Only the shorter of the two is dropped, the
    # one with the larger share inside the other; when both are as long, the rule
    # cannot tell which gene borrowed from the other, and neither is dropped.
    def inside_other(start, end):
        exon_length = end - start + 1
        for other_gene, (other_contig, other_exons) in exons_before.items():
            if other_gene == model.gene or other_contig != model.contig:
                continue
            for other_start, other_end in other_exons:
                shared = min(end, other_end) - max(start, other_start) + 1
                if 2 * shared < exon_length:
                    continue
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
            # the end of the gene it is on.
            gene_end = side if model.strand == "+" else ("last" if side == "first" else "first")
            model.flags.append(f"{gene_end} exon {model.place(start, end)} dropped (inside {other})")
            _drop_end_exon(model, (start, end))


def _drop_false_end_exons(model, sequence):
    """Drop the first and the last exons that the alignment added to reach the ends of the
    reference (step 2 of clean_up(), which gives the rules).

    First from the start of the gene inwards, then from its end inwards, one exon at a time,
    until an exon is kept. Each dropped exon gets a flag that says why.
    """
    _amino_acids, identical_in_all = _match_of(model, model.exons)
    for side in ("first", "last"):
        while len(model.exons) >= 2:
            # The exons in the gene's own order: the first is where the gene starts.
            in_order = model.exons if model.strand == "+" else list(reversed(model.exons))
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
    were identical to the reference before any was dropped. How well the exon matches the
    reference is read from miniprot's own line for it (_match_of()). An exon without such a
    line is neither a poor nor a good match: its intron alone decides.
    """
    intron_start = min(exon[1], neighbour[1]) + 1
    intron_end = max(exon[0], neighbour[0]) - 1
    if intron_end - intron_start + 1 < MIN_INTRON:
        return None
    # Never drop the exon that holds most of the match.
    others = [other for other in model.exons if other != exon]
    _amino_acids, identical_in_others = _match_of(model, others)
    if identical_in_others < MATCH_TO_KEEP * identical_in_all:
        return None

    good_match = False
    amino_acids, identical = _match_of(model, [exon])
    if amino_acids:
        identity = identical / amino_acids
        for length, lowest_identity in POOR_END_EXONS:
            if amino_acids < length and identity < lowest_identity:
                return f"only {100 * identity:.0f} % of its amino acids are identical to the reference"
        good_match = amino_acids >= GOOD_END_EXON_LENGTH and identity >= GOOD_END_EXON_IDENTITY
    short = exon[1] - exon[0] + 1 < UNSPLICED_END_EXON
    if short and not good_match and not fits_splice_rule(sequence, model.strand, intron_start, intron_end):
        return "its intron fits no splice rule"
    return None


def _matches_in(model, exons):
    # The entries of model.exon_matches that lie in these exons. miniprot gives one for each of
    # its exons, so an exon that _join_gaps() made from two has two.
    return [match for match in model.exon_matches
            if any(match.end >= start and match.start <= end for start, end in exons)]


def _match_of(model, exons):
    # How well these exons match the reference protein: how many amino acids of it they match,
    # and how many of these are identical. (0, 0) when miniprot gave no line for them.
    amino_acids = 0
    identical = 0
    for match in _matches_in(model, exons):
        matched = match.reference_to - match.reference_from + 1
        amino_acids += matched
        identical += matched * match.identity
    return amino_acids, identical


def _drop_end_exon(model, exon):
    # Remove an end exon (start, end) from the model. When it is the exon where the
    # gene starts (its 5' end: the first exon along the + strand for a + strand gene,
    # the last for a - strand gene), the codons of the next exon must keep the
    # reading frame the alignment gave them. That exon begins after the dropped
    # exon's bases, so its first whole codon starts (3 - dropped length % 3) % 3
    # bases into it (0, 1 or 2): those bases are trimmed off, and the coding
    # sequence then starts on a whole codon again. _fix_ends() then looks for the
    # start codon in that frame.
    # When that next exon is no longer than the bases to skip (it then has 1 or 2
    # bases), all its bases belong to a codon begun in the dropped exon: it is
    # dropped as well, with a flag of its own, and the bases still to skip are
    # taken from the exon after it. When it is the only exon left, it is kept as
    # it is.
    five_prime = model.exons[0] if model.strand == "+" else model.exons[-1]
    model.exons = [e for e in model.exons if e != exon]
    if exon != five_prime or not model.exons:
        return
    skip = (3 - (exon[1] - exon[0] + 1) % 3) % 3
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
    exon that was cut at a stop codon counts with its whole match."""
    matches = _matches_in(model, model.exons)
    if matches:
        model.reference_from = min(match.reference_from for match in matches)
        model.reference_to = max(match.reference_to for match in matches)


def _trim_at_first_stop(model, sequence, code):
    # The cut is rarely a good sign: miniprot aligned the gene beyond this stop codon, so most
    # likely a base too many or too few before it shifts the reading frame, or the last exon is
    # a false one. The check column therefore always names it.
    coding = coding_sequence(sequence, model.exons, model.strand)
    stop_at = None
    for i in range(0, len(coding) - 2, 3):
        if coding[i:i + 3] in code.stops:
            stop_at = i + 3
            break
    if stop_at is None or stop_at == len(coding) or stop_at < TRIM_AFTER * len(coding):
        return
    # Keep the exons, in the gene's own order, up to and with that stop codon.
    in_order = model.exons if model.strand == "+" else list(reversed(model.exons))
    kept = []
    used = 0
    for start, end in in_order:
        length = end - start + 1
        if used + length < stop_at:
            kept.append((start, end))
            used += length
            continue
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
    # A gap that can be read through is not an intron, however long it is: it keeps the reading
    # frame and holds no stop codon, so the gene simply has more codons there than the reference.
    # The gap is read on the gene's own strand, from its start (a - strand gene is turned into
    # the coordinates of the reverse complement, and back at the end), so that the
    # exons joined so far always begin at the gene's start and translate in its
    # reading frame. Read along the + strand, a - strand gene would be read from its
    # end, in a frame that depends on the exons not yet reached.
    length = len(sequence)
    if model.strand == "+":
        text, exons = sequence, list(model.exons)
    else:
        text, exons = reverse_complement(sequence), to_reverse(model.exons, length)
    joined = [list(exons[0])]
    for start, end in exons[1:]:
        last_base = joined[-1][1]
        gap = start - last_base - 1
        # Read the gap in the frame of the gene. The exons so far can end inside a codon (begun
        # holds its bases), and the last codon of the gap can end in the next exon (rest: how many
        # bases it takes from there).
        coding = "".join(text[a - 1:b] for a, b in joined)
        begun = coding[len(coding) - len(coding) % 3:]
        rest = (3 - (len(begun) + gap) % 3) % 3
        codons = begun + text[last_base:start - 1 + rest]
        holds_stop = "*" in code.translate(codons)
        # A run of 10 N or more is a gap of the assembly: what lies there is not known, so the
        # gene is not read through it. Fewer are unclear bases.
        assembly_gap = "N" * 10 in codons
        if gap % 3 == 0 and not holds_stop and not assembly_gap:
            joined[-1][1] = end
            if gap < MIN_INTRON:
                why = "too short for an intron"
            else:
                why = "it can be read through, so probably not an intron: check by hand"
            flag = f"{gap} bp gap between two exons joined ({why})"
            model.flags.append(flag)
            place = (last_base + 1, start - 1)
            if model.strand == "-":
                place = to_reverse([place], length)[0]
            model.joined_gaps.append((*place, flag))
            continue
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
    exon of 1 or 2 bases holds none, and stays as it is).
    Neither search crosses a gap of N in a scaffold, because the sequence in the gap,
    and so the reading frame beyond it, is not known.
    On a circular contig neither search stops at position 1 (_reaches_position_1() says how).

    Where a linear contig may have cut off the start of the gene (_cut_ends()), no
    start codon is looked for. Where it may have cut off the end of the gene, a stop
    codon is looked for only within STOP_SEARCH_CUT codons. The comment on that
    setting says why. A gene can also begin right at a contig end, with only its first few
    amino acids missing (_begins_at_contig_end()). When its reading frame is open up to
    that end, the real start may lie on another contig, and no ATG is looked for
    downstream, as that would cut off real amino acids.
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
    first = exons[0][0]
    # The first codon is read from the spliced exons: a first exon of 1 or 2 bases
    # holds only part of it.
    first_codon = "".join(text[a - 1:b] for a, b in exons)[:3]
    if model.gene == "rps3" and not start_cut:
        earlier = _first_atg_of_frame(text, first, code)
        if earlier is not None:
            exons[0][0] = first = earlier
            first_codon = "ATG"
            model.flags.append("start moved to the first ATG of the reading frame")
    if first_codon != "ATG" and not start_cut:
        chosen = _upstream_start(text, first, {"ATG"}, code)
        # The codons between the contig end and the gene; a stop codon among them closes the frame.
        codons_before = text[(first - 1) % 3:first - 1]
        open_to_contig_end = at_contig_end and "*" not in code.translate(codons_before)
        if chosen is None and not open_to_contig_end:
            for k in range(1, START_SEARCH_DOWN + 1):
                position = first + 3 * k
                # The whole ATG must lie in the first exon.
                if text[position - 1:position + 2] == "ATG" and position + 2 <= exons[0][1]:
                    chosen = position
                    break
        if chosen is None and first_codon not in code.starts:
            chosen = _upstream_start(text, first, code.starts, code)
        if chosen is not None:
            exons[0][0] = chosen
            model.flags.append("start moved to a start codon")
    coding = "".join(text[a - 1:b] for a, b in exons)
    if coding[-3:] not in code.stops:
        end = exons[-1][1] - len(coding) % 3
        if end >= exons[-1][0]:
            exons[-1][1] = end              # whole codons only
        reach = STOP_SEARCH_CUT if end_cut else STOP_SEARCH
        for k in range(1, reach + 1):
            codon = text[end + 3 * k - 3:end + 3 * k]
            if len(codon) < 3 or "N" in codon:
                break                       # the contig ends here, or a gap in a scaffold begins
            if codon in code.stops:
                exons[-1][1] = end + 3 * k
                model.flags.append("end extended to the next stop codon")
                break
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
    """Whether a gene on a circular contig lies so close to position 1 that the search for
    its start codon (+ strand) or its stop codon (- strand) runs past it.

    On a circle, the bases before position 1 are the last bases of the contig. In the search
    sequence, length bases long, they stand right before the copy of the contig's first
    bases. So _fix_ends() looks at such a gene in that copy; without this, a cox1 that begins
    a few bases after position 1 could be given a start codon too far into the gene. The copy
    must hold the whole gene and the bases searched after it. The search for the first ATG of
    rps3 has no limit, so on the + strand rps3 is looked at in the copy wherever it lies. On
    the - strand that search runs to the right and reaches the copy by itself; moved there,
    the gene would have too few bases behind it.
    """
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
    """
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
    then lie on another contig."""
    before_gene = model.start - 1 if model.strand == "+" else contig_length - model.end
    return before_gene < EDGE and model.reference_from > 1


def _upstream_start(text, first, wanted, code):
    """The nearest codon of the set wanted upstream of position first, in frame
    (first - 3, first - 6, ... up to START_SEARCH_UP codons), or None. The
    search stops at a stop codon, which would end the protein before the gene,
    at a gap of N in a scaffold, and at the start of the sequence."""
    for k in range(1, START_SEARCH_UP + 1):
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
    closed by a stop codon, a gap of N or the start of the sequence; None when there is none."""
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
def borrow_mini_exons(base_models, sensitive_models, sequences, code):
    """Add the mini-exons of the sensitive models to the base models.

    For each intron of a base model, the sensitive model of the same gene (same
    contig and strand) is read between the two exons that flank the intron. The
    stretch is taken over when:
      * the sensitive model has one or two exons wholly inside the intron, each
        at most MAX_MINI_EXON bases long, and exactly one exon that overlaps each
        flanking exon of the base model;
      * every intron of the new stretch is at least MIN_INTRON long and fits the
        group I or the group II rule;
      * the coding length changes by a multiple of 3 (the reading frame of the
        rest of the gene is kept), and the joined exons have no more stop codons
        than before.
    The flanking exons then end where the sensitive model ends them: miniprot no
    longer has to stretch them into the intron to make up the mini-exon's amino
    acids.
    """
    for gene, model in base_models.items():
        other = sensitive_models.get(gene)
        if other is None or other.contig != model.contig or other.strand != model.strand:
            continue
        sequence = sequences[model.contig]
        exons = list(model.exons)
        i = 0
        while i < len(exons) - 1:
            left, right = exons[i], exons[i + 1]
            intron_start, intron_end = left[1] + 1, right[0] - 1
            minis = [e for e in other.exons
                     if e[0] > intron_start and e[1] < intron_end and e[1] - e[0] + 1 <= MAX_MINI_EXON]
            other_left = [e for e in other.exons if e[0] <= left[1] and e[1] >= left[0] and e not in minis]
            other_right = [e for e in other.exons if e[0] <= right[1] and e[1] >= right[0] and e not in minis]
            if 1 <= len(minis) <= 2 and len(other_left) == 1 and len(other_right) == 1:
                stretch = [(left[0], other_left[0][1])] + minis + [(other_right[0][0], right[1])]
                trial = exons[:i] + stretch + exons[i + 2:]
                introns_fit = all(
                    b[0] - a[1] - 1 >= MIN_INTRON and fits_splice_rule(sequence, model.strand, a[1] + 1, b[0] - 1)
                    for a, b in zip(stretch, stretch[1:])
                )
                old_length = sum(b - a + 1 for a, b in exons)
                new_length = sum(b - a + 1 for a, b in trial)
                old_stops = code.translate(coding_sequence(sequence, exons, model.strand))[:-1].count("*")
                new_stops = code.translate(coding_sequence(sequence, trial, model.strand))[:-1].count("*")
                if introns_fit and (new_length - old_length) % 3 == 0 and new_stops <= old_stops:
                    exons = trial
                    model.mini_exons += len(minis)
                    i += len(stretch) - 1
                    continue
            i += 1
        if model.mini_exons:
            model.exons = exons
            # A gap that _join_gaps() had closed can lie in a stretch that is an intron now. Its
            # flag no longer holds, and goes.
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
    the contig's start; otherwise it would be reported as crossing position 1."""
    for model in models.values():
        contig_length = contig_lengths[model.contig]
        if circular[model.contig] and model.start > contig_length:
            model.exons = [(start - contig_length, end - contig_length) for start, end in model.exons]
        sequence = sequences[model.contig]
        coding = coding_sequence(sequence, model.exons, model.strand)
        protein = code.translate(coding)
        if coding[:3] not in code.starts:
            model.flags.append("no start codon at the start of the model")
        elif coding[:3] != "ATG":
            model.flags.append(f"starts with {coding[:3]}, not ATG: the true start may lie elsewhere")
        if coding[-3:] not in code.stops:
            model.flags.append("no stop codon at the end of the model")
        if "*" in protein[:-1]:
            model.flags.append("stop codon inside the gene (a frameshift, a missed exon, or a pseudogene)")
        elif len(coding) % 3 != 0:
            model.flags.append("not a whole number of codons (a frameshift)")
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
            model.status = "weak_match"
            model.flags.insert(0, f"weak match only (the whole alignment: identity {model.identity:.2f}, "
                                  f"{100 * model.aligned_share:.0f} % of the reference): "
                                  "probably not a real gene, or a poor model of a divergent one")


def _partial_reasons(model, contig_length):
    """Why a model on a linear contig may be only part of its gene.

    Either it reaches within EDGE bases of a contig end, or a contig end may have cut
    off its start or its end (_cut_ends()).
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
    """The species of a reference protein name (gene|record|species)."""
    parts = reference.split("|")
    return parts[2].replace("_", " ") if len(parts) > 2 else ""


def reference_record(reference):
    """The accession of the genome a reference protein comes from."""
    parts = reference.split("|")
    if len(parts) < 2:
        return ""
    return re.split(r"[:]", parts[1])[0]

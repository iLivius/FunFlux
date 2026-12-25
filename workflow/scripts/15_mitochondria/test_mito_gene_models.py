"""Tests for mito_gene_models.py, which turns miniprot's alignments of reference
proteins into gene models of the mitochondrial protein genes.

Everything here runs on made-up sequences of a few hundred bases, written so that
each step has exactly one right answer: an intron whose borders fit the group I
rule, an intron that miniprot placed one base off, an end exon that sits across an
intron that fits no splice rule, a start codon a few codons upstream. No tool is
run; the module needs Biopython (for the genetic codes), so the tests are skipped
where Biopython is not installed. They cover:

  1. the genetic code    code 4 reads TGA as tryptophan; a partial codon at the
                         end is not translated
  2. the splice rules    group I and group II borders on both strands, and the
                         lines of miniprot's splice-site file
  3. miniprot            the longest intron to look for; reading the alignments
                         of a GFF3 file, with touching CDS lines
                         joined; the choice of one alignment per gene
  4. intron borders      an intron miniprot put one base off slides back to the
                         place that fits the group I rule, on either strand, also
                         when the move changes the spliced sequence and the
                         model holds a stop codon elsewhere; it moves by four
                         bases, not by five
  5. the clean-up        an end exon across an intron that fits no rule is
                         dropped, and the reading frame is kept when it was the
                         gene's first exon, also across an exon of one or two
                         bases; an end exon that matches the reference poorly is
                         dropped although its intron fits a rule, but never the
                         exon that holds most of the match (counted before any
                         exon was dropped), and one that
                         matches it well is kept although its intron fits none;
                         a short end exon inside another gene's exon is
                         dropped, one that only touches it is kept, and of two
                         short end exons inside each other only the shorter
                         goes; a gene is cut at a stop codon near its end, and
                         a false last exon that gave this stop codon goes; the
                         start codon is an ATG upstream, else an ATG up to 20
                         codons downstream, else another start codon upstream;
                         rps3 starts at the first ATG of its reading frame; the
                         first codon is read across a
                         splice junction; the end is extended to the next stop
                         codon; where the end of a linear contig cuts a gene,
                         no start codon is looked for, and only a near stop
                         codon is taken; a gene that begins right at a contig
                         end keeps its first amino acids; on a circle both
                         searches go round
                         position 1; a gap of N ends both searches; without
                         a stop codon the gene ends on a whole codon; a gap that
                         can be read through is joined in the gene's own reading
                         frame, also on the - strand and however long it is, but
                         not across a gap of the assembly
  6. mini-exons          a 12-base exon of the sensitive run is taken into an
                         intron of the base run when both new introns fit a rule;
                         the flag of a joined gap goes when the gap is gone, and
                         stays when it is not, also when the gene has moved across
                         position 1
  7. the final checks    weak matches, with a higher limit for the nad genes, but
                         not for one cut by a contig end;
                         genes that may be cut by a contig end, but not because
                         the clean-up dropped a false exon; a
                         start codon other than ATG; bases that are not a whole
                         number of codons; whether each end of a gene is known;
                         a model left wholly in the copy of a circular contig's
                         start is moved back
  8. names and places    the same gene names in the reference data; the
                         species and record of a reference protein; the
                         positions of a circular contig's search sequence

Why these tests matter: the gene models give the exon and intron coordinates of
every protein gene in the genes and introns tables, and the codon an intron
follows ("after codon 143", the place that matters for QoI fungicide resistance in
cytochrome b). A border one base off changes the protein and the codon numbers.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import os
import sys

import pytest

# Biopython provides the genetic codes; without it the module cannot be imported.
pytest.importorskip("Bio")

# Make "import mito_gene_models" find the script that sits next to this test file,
# whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import mito_gene_models as gm  # noqa: E402  (has to come after the path line above)


# =============================================================================
# Helpers
# =============================================================================

CODE4 = gm.GeneticCode(4)


def set_bases(sequence, changes):
    """The sequence with some 1-based positions changed: {position: bases}."""
    letters = list(sequence)
    for position, bases in changes.items():
        for offset, base in enumerate(bases):
            letters[position - 1 + offset] = base
    return "".join(letters)


def model(exons, strand="+", gene="cox3", identity=0.9, reference_from=1, reference_to=100,
          reference_length=100, contig_length=0):
    """A GeneModel with the given exons and made-up reference numbers."""
    return gm.GeneModel(gene=gene, contig="ctg1", strand=strand, exons=list(exons),
                        reference=f"{gene}|NC_000001:{gene}-a-1-0-300|Botrytis_cinerea",
                        identity=identity, reference_from=reference_from, reference_to=reference_to,
                        reference_length=reference_length, contig_length=contig_length)


# =============================================================================
# 1. The genetic code
# =============================================================================

def test_code_4_reads_tga_as_tryptophan_and_code_1_as_a_stop():
    assert "TGA" not in CODE4.stops
    assert CODE4.translate("ATGTGATAA") == "MW*"
    assert gm.GeneticCode(1).translate("ATGTGATAA") == "M**"


def test_a_partial_codon_at_the_end_is_not_translated():
    assert CODE4.translate("ATGGC") == "M"


# =============================================================================
# 2. The splice rules
# =============================================================================

# A + strand stretch: exon (1-4), intron (5-24), exon (25-28).
#   group I : the exon before ends in T (position 4), the intron ends in G (24)
#   group II: the intron starts with GTG (5-7) and ends with A and C or T (23-24)
GROUP_ONE = "AAAT" + "CCCCCCCCCCCCCCCCCCCG" + "AAAA"
GROUP_TWO = "AAAA" + "GTGCCCCCCCCCCCCCCCAC" + "AAAA"


def test_group_one_borders_fit_on_the_plus_strand():
    assert gm.splice_rules_fitted(GROUP_ONE, "+", 5, 24) == ["group I"]


def test_group_two_borders_fit_on_the_plus_strand():
    assert gm.splice_rules_fitted(GROUP_TWO, "+", 5, 24) == ["group II"]


def test_the_same_borders_fit_on_the_minus_strand():
    """The reverse complement of a + strand intron is a - strand intron at the
    mirrored positions (x becomes 29 - x here), and fits the same rule."""
    assert gm.splice_rules_fitted(gm.reverse_complement(GROUP_ONE), "-", 5, 24) == ["group I"]
    assert gm.splice_rules_fitted(gm.reverse_complement(GROUP_TWO), "-", 5, 24) == ["group II"]


def test_borders_that_fit_neither_rule():
    sequence = "AAAA" + "CCCCCCCCCCCCCCCCCCCC" + "AAAA"
    assert gm.splice_rules_fitted(sequence, "+", 5, 24) == []
    assert not gm.fits_splice_rule(sequence, "+", 5, 24)


def test_the_splice_site_file_lists_donors_and_acceptors_by_the_bases_left_of_the_junction():
    """In "CTGC" (+ strand) the T at position 2 makes a group I donor after it
    (offset 2), and the G at position 3 a group I acceptor after it (offset 3).
    On the - strand (the reverse complement, "GCAG"), the G at its position 1 is
    an acceptor; 1 base of the reverse complement lies left of that junction,
    which is 4 - 1 = 3 bases of the + strand on its other side. Nothing else in
    "CTGC" fits a rule."""
    lines = list(gm.splice_sites("s1", "CTGC"))
    assert lines == ["s1\t2\t+\tD\t0\n", "s1\t3\t+\tA\t0\n", "s1\t3\t-\tA\t0\n"]
    # Every line has the five columns miniprot expects.
    assert all(len(line.rstrip("\n").split("\t")) == 5 for line in lines)


# =============================================================================
# 3. Reading miniprot
# =============================================================================

GFF = """##gff-version 3
ctg1\tminiprot\tmRNA\t101\t400\t250\t+\t.\tID=MP000001;Rank=1;Identity=0.9500;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 1 100
ctg1\tminiprot\tCDS\t101\t250\t250\t+\t0\tParent=MP000001;Rank=1;Identity=0.9500;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 1 50
ctg1\tminiprot\tCDS\t251\t300\t250\t+\t0\tParent=MP000001;Rank=1;Identity=0.9500;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 51 66
ctg1\tminiprot\tCDS\t351\t400\t250\t+\t0\tParent=MP000001;Rank=1;Identity=0.9500;Target=cox3|NC_000001:cox3-a|Botrytis_cinerea 67 100
ctg1\tminiprot\tmRNA\t901\t1200\t120\t-\t.\tID=MP000002;Rank=1;Identity=0.4000;Target=nad1|NC_000002:nad1-a|Fusarium_graminearum 5 90
ctg1\tminiprot\tCDS\t901\t1200\t120\t-\t0\tParent=MP000002;Rank=1;Identity=0.4000;Target=nad1|NC_000002:nad1-a|Fusarium_graminearum 5 90
"""


@pytest.mark.parametrize("genome_length, longest", [(99999, "5000"), (100000, "15000")])
def test_longer_introns_are_looked_for_in_a_large_genome(genome_length, longest):
    assert gm.longest_intron_option(genome_length) == ["-G", longest]


def test_miniprot_gff_gives_one_alignment_per_mrna_with_touching_pieces_joined(tmp_path):
    path = tmp_path / "miniprot.gff"
    path.write_text(GFF, encoding="utf-8")
    lengths = {"cox3|NC_000001:cox3-a|Botrytis_cinerea": 100, "nad1|NC_000002:nad1-a|Fusarium_graminearum": 120}
    alignments = gm.read_miniprot_gff(str(path), lengths)
    assert len(alignments) == 2
    cox3, nad1 = alignments
    assert cox3.gene == "cox3" and cox3.strand == "+" and cox3.score == 250.0
    assert cox3.identity == pytest.approx(0.95)
    # The two CDS lines that touch (101-250, 251-300) are one exon.
    assert cox3.pieces == [(101, 300), (351, 400)]
    assert (cox3.reference_from, cox3.reference_to, cox3.reference_length) == (1, 100, 100)
    # Which amino acids of the reference each CDS line matches, and how well.
    assert cox3.matches[-1] == gm.ExonMatch(351, 400, 67, 100, 0.95)
    assert nad1.gene == "nad1" and nad1.strand == "-" and nad1.pieces == [(901, 1200)]


def alignment(gene, score, reference_length, start=101, end=400, contig="ctg1", name="a"):
    return gm.Alignment(alignment_id=name, reference=f"{gene}|{name}|Sp", gene=gene, contig=contig,
                        strand="+", score=score, identity=0.9, reference_from=1,
                        reference_to=reference_length, reference_length=reference_length,
                        pieces=[(start, end)])


def test_choose_alignments_keeps_the_best_of_the_references_of_normal_length():
    """The median cox3 reference is 100 aa long. A 200 aa reference (an exon
    joined to an intron ORF in the reference data) is passed over even though it
    scores best; of the others, the best score wins."""
    lengths = {"cox3|r1|Sp": 100, "cox3|r2|Sp": 95, "cox3|r3|Sp": 200}
    alignments = [alignment("cox3", 300, 100, name="r1"), alignment("cox3", 280, 95, name="r2"),
                  alignment("cox3", 900, 200, name="r3")]
    chosen = gm.choose_alignments(alignments, {"ctg1": 5000}, lengths)
    assert chosen["cox3"].alignment_id == "r1"


def test_choose_alignments_leaves_out_an_alignment_in_the_copy_of_a_circular_contig():
    """On a 1000 bp circular contig the search sequence is longer than 1000 bp;
    an alignment that starts beyond position 1000 repeats one at the start."""
    lengths = {"cox3|r1|Sp": 100, "cox3|r2|Sp": 100}
    alignments = [alignment("cox3", 500, 100, start=1101, end=1400, name="r1"),
                  alignment("cox3", 300, 100, start=101, end=400, name="r2")]
    chosen = gm.choose_alignments(alignments, {"ctg1": 1000}, lengths)
    assert chosen["cox3"].alignment_id == "r2"


def test_choose_alignments_keeps_one_alignment_per_gene_over_all_contigs():
    lengths = {"cox3|r1|Sp": 100, "cox3|r2|Sp": 100}
    alignments = [alignment("cox3", 300, 100, contig="ctg1", name="r1"),
                  alignment("cox3", 350, 100, contig="ctg2", name="r2")]
    chosen = gm.choose_alignments(alignments, {"ctg1": 5000, "ctg2": 5000}, lengths)
    assert list(chosen) == ["cox3"]
    assert chosen["cox3"].contig == "ctg2"


# =============================================================================
# 4. Intron borders
# =============================================================================

# A gene with one group I intron: exon 1 = 1-30 (ends in T), intron = 31-230
# (starts with C, ends with G), exon 2 = 231-290 (starts with C). Because the
# intron's first base and exon 2's first base are both C, the intron can be read
# one base to the right (32-231) without changing the spliced sequence: the
# position miniprot may pick.
INTRON_GENE = set_bases("C" * 290, {1: "ATG", 30: "T", 230: "G", 288: "TAA"})


def test_an_intron_one_base_off_slides_back_to_the_group_one_borders():
    assert gm.splice_rules_fitted(INTRON_GENE, "+", 31, 230) == ["group I"]
    assert gm.splice_rules_fitted(INTRON_GENE, "+", 32, 231) == []
    refined = gm.refine_intron_borders(INTRON_GENE, [(1, 31), (232, 290)], "+", CODE4)
    assert refined == [(1, 30), (231, 290)]


def test_the_same_slide_on_the_minus_strand():
    sequence = gm.reverse_complement(INTRON_GENE)
    length = len(sequence)
    # The + strand exons (1, 31) and (232, 290), mirrored (x becomes 291 - x).
    off = gm.to_reverse([(1, 31), (232, 290)], length)
    assert off == [(1, 59), (260, 290)]
    refined = gm.refine_intron_borders(sequence, off, "-", CODE4)
    assert refined == gm.to_reverse([(1, 30), (231, 290)], length)


def test_an_intron_that_already_fits_stays_where_it_is():
    assert gm.refine_intron_borders(INTRON_GENE, [(1, 30), (231, 290)], "+", CODE4) == [(1, 30), (231, 290)]


def test_a_border_one_base_off_moves_although_the_model_has_a_stop_elsewhere():
    """The intron 31-230 fits the group I rule, but miniprot put it at 32-231.
    Exon 2 starts with A (231) where the intron starts with C (31), so the move
    changes the spliced sequence and is not a free slide: it is tried as a move
    of one base (step 3). Exon 2 holds an in-frame stop codon (TAA at 261) in
    both places, from some other problem of the model. The move adds no stop
    codon, so it is made: a stop elsewhere must not block it."""
    sequence = set_bases("C" * 290, {1: "ATG", 30: "T", 230: "G", 231: "A", 261: "TAA", 288: "TAA"})
    refined = gm.refine_intron_borders(sequence, [(1, 31), (232, 290)], "+", CODE4)
    assert refined == [(1, 30), (231, 290)]


@pytest.mark.parametrize("off, refined", [(4, [(1, 30), (231, 290)]), (5, [(1, 35), (236, 290)])])
def test_a_border_moves_by_up_to_four_bases(off, refined):
    """The intron 31-230 fits the group I rule, but miniprot put it 4 or 5 bases further
    right. Exon 2 starts with AAAAA where the intron starts with CCCCC, so the intron
    cannot slide freely, and the place that fits is 4 or 5 bases away."""
    sequence = set_bases("C" * 290, {1: "ATG", 30: "T", 230: "G", 231: "AAAAA", 288: "TAA"})
    assert gm.refine_intron_borders(sequence, [(1, 30 + off), (231 + off, 290)], "+", CODE4) == refined


@pytest.mark.parametrize("exons, refined", [
    ([(30, 31), (232, 290)], [(30, 30), (231, 290)]),      # one base of the first exon is left
    ([(31, 31), (232, 290)], [(31, 31), (232, 290)]),      # it would lose its only base
])
def test_an_intron_moves_only_when_both_exons_keep_a_base(exons, refined):
    assert gm.refine_intron_borders(INTRON_GENE, exons, "+", CODE4) == refined


# =============================================================================
# 5. The clean-up
# =============================================================================

def test_a_short_end_exon_across_an_intron_that_fits_no_rule_is_dropped():
    """The last exon (40 bases, 701-740) sits 300 bases after the rest of the gene,
    and that gap fits no splice rule: an exon the aligner added to reach the end
    of the reference. The flag gives its place."""
    sequence = "C" * 800
    gene = model([(1, 400), (701, 740)])
    gm._drop_false_end_exons(gene, sequence)
    assert gene.exons == [(1, 400)]
    assert gene.flags == ["last exon 701-740 dropped (its intron fits no splice rule)"]


def test_dropping_the_first_exon_keeps_the_reading_frame():
    """The first exon (1-40) is dropped. Its 40 bases are 13 codons and one
    base, so in the alignment's reading frame the first whole codon of the next
    exon starts two bases into it: the new first exon starts at 302, not 300. On
    the - strand the same happens at the other end: the gene starts at 600, its
    first exon 561-600 is dropped, and the next exon ends at 298 instead of 300."""
    sequence = "C" * 700
    plus = model([(1, 40), (300, 500)])
    gm._drop_false_end_exons(plus, sequence)
    assert plus.exons == [(302, 500)]
    assert plus.flags == ["first exon 1-40 dropped (its intron fits no splice rule)"]
    minus = model([(100, 300), (561, 600)], strand="-")
    gm._drop_false_end_exons(minus, sequence)
    assert minus.exons == [(100, 298)]
    assert minus.flags == ["first exon 561-600 dropped (its intron fits no splice rule)"]


def test_an_exon_of_one_or_two_bases_after_the_dropped_first_exon_goes_too():
    """The first exon (1-40) is dropped, and the next whole codon starts two
    bases further on. The next exon, 300-301, has only those two bases: it is
    dropped as well, and the exon after it, 500-700, starts on a whole codon.
    With a next exon of one base (300-300), one base is still to skip, so the
    exon after it starts at 501. On the - strand the same happens at the gene's
    start, the high end. Each exon dropped this way gets a flag of its own."""
    sequence = "C" * 900
    two_bases = model([(1, 40), (300, 301), (500, 700)])
    gm._drop_false_end_exons(two_bases, sequence)
    assert two_bases.exons == [(500, 700)]
    assert two_bases.flags == [
        "first exon 1-40 dropped (its intron fits no splice rule)",
        "exon 300-301 dropped with it (2 bp, part of a codon begun in the dropped exon)"]
    one_base = model([(1, 40), (300, 300), (500, 700)])
    gm._drop_false_end_exons(one_base, sequence)
    assert one_base.exons == [(501, 700)]
    assert one_base.flags[-1] == "exon 300-300 dropped with it (1 bp, part of a codon begun in the dropped exon)"
    minus = model([(100, 300), (499, 500), (761, 800)], strand="-")
    gm._drop_false_end_exons(minus, sequence)
    assert minus.exons == [(100, 300)]
    assert minus.flags[-1] == "exon 499-500 dropped with it (2 bp, part of a codon begun in the dropped exon)"


def test_an_end_exon_whose_intron_fits_a_rule_is_kept():
    sequence = set_bases("C" * 800, {400: "T", 700: "G"})
    gene = model([(1, 400), (701, 740)])
    gm._drop_false_end_exons(gene, sequence)
    assert gene.exons == [(1, 400), (701, 740)]


@pytest.mark.parametrize("amino_acids, identity, kept", [
    (30, 0.40, False),        # a poor match: dropped, although the intron fits the group I rule
    (30, 0.60, True),
    (50, 0.40, True),         # 50 amino acids that match by 40 %: a divergent gene, not a chance match
    (49, 0.59, False),        # just below both limits, and just at one of them
    (50, 0.59, True),
    (49, 0.60, True),
    (7, 0.89, False),         # a few amino acids agree by chance: they have to match nearly perfectly
    (7, 0.90, True),
    (8, 0.89, True),
    (149, 0.29, False),       # a longer exon must match worse than that to be dropped
    (149, 0.30, True),
    (150, 0.29, True),
])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_an_end_exon_that_matches_poorly_is_dropped_although_its_intron_fits(strand, amino_acids, identity, kept):
    """The last exon (701-850) follows an intron that fits the group I rule (T at 400, G at
    700). What decides is how well the exon matches the reference on its own."""
    sequence, exons = set_bases("C" * 900, {400: "T", 700: "G"}), [(1, 400), (701, 850)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, 900)
    gene = model(exons, strand=strand)
    first, last = (exons if strand == "+" else exons[::-1])
    gene.exon_matches = [gm.ExonMatch(*first, 1, 133, 0.9), gm.ExonMatch(*last, 134, 133 + amino_acids, identity)]
    gm._drop_false_end_exons(gene, sequence)
    assert (last in gene.exons) == kept and first in gene.exons
    if not kept:
        assert gene.flags[0].endswith(f"dropped (only {100 * identity:.0f} % of its amino acids are identical to the reference)")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_exon_that_holds_most_of_the_match_is_never_dropped(strand):
    """A short gene, as atp8: the gene itself is the first exon, 44 amino acids that match by 59 %.
    The second exon, 10 amino acids that match by 50 %, was added by the alignment. Both lie
    below the limits. Without the first, only 5 of the 31 identical amino acids would be left."""
    exons = [(101, 232), (701, 730)]
    if strand == "-":
        exons = gm.to_reverse(exons, 900)
    gene = model(exons, strand=strand, gene="atp8")
    first, second = exons if strand == "+" else exons[::-1]
    gene.exon_matches = [gm.ExonMatch(*first, 1, 44, 0.59), gm.ExonMatch(*second, 45, 54, 0.50)]
    gm._drop_false_end_exons(gene, "C" * 900)
    assert gene.exons == [first]


def test_what_is_left_is_compared_with_the_match_before_any_exon_was_dropped():
    """Both end exons match poorly (29 % of 110 amino acids, 32 identical); the exon between them
    holds 50 identical ones, less than half of all 114. The first exon goes, the last stays."""
    gene = model([(1, 330), (1001, 1150), (2001, 2330)], reference_to=270, reference_length=270)
    gene.exon_matches = [gm.ExonMatch(1, 330, 1, 110, 0.29), gm.ExonMatch(1001, 1150, 111, 160, 1.0),
                         gm.ExonMatch(2001, 2330, 161, 270, 0.29)]
    gm._drop_false_end_exons(gene, "C" * 2500)
    assert gene.exons == [(1001, 1150), (2001, 2330)]


@pytest.mark.parametrize("amino_acids, identity, kept", [
    (20, 0.90, True),         # the short last exon of cox3, for example
    (20, 0.65, False),
    (14, 0.90, False),
])
def test_an_end_exon_that_matches_well_is_kept_although_its_intron_fits_no_rule(amino_acids, identity, kept):
    gene = model([(1, 400), (701, 760)])
    # miniprot had put the border two bases further on; the match still belongs to this exon.
    gene.exon_matches = [gm.ExonMatch(1, 400, 1, 133, 0.9), gm.ExonMatch(703, 760, 134, 133 + amino_acids, identity)]
    gm._drop_false_end_exons(gene, "C" * 800)
    assert gene.exons == ([(1, 400), (701, 760)] if kept else [(1, 400)])


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_match_with_the_reference_ends_where_the_exons_left_end(strand):
    """Three exons that match amino acids 1-8, 9-140 and 150-170 of the reference. The first and
    the last match poorly and are dropped: the model then matches amino acids 9-140, and that
    is what the opening before cox1 and the genes table read. What the whole alignment covered
    stays known."""
    exons = [(1, 24), (301, 700), (1001, 1063)]
    if strand == "-":
        exons = gm.to_reverse(exons, 1100)
    gene = model(exons, strand=strand, reference_from=1, reference_to=170, reference_length=170)
    in_order = exons if strand == "+" else exons[::-1]
    gene.exon_matches = [gm.ExonMatch(*in_order[0], 1, 8, 0.2), gm.ExonMatch(*in_order[1], 9, 140, 0.9),
                         gm.ExonMatch(*in_order[2], 150, 170, 0.3)]
    gm._drop_false_end_exons(gene, "C" * 1100)
    gm._update_reference_range(gene)
    assert len(gene.exons) == 1
    assert (gene.reference_from, gene.reference_to) == (9, 140)
    assert (gene.aligned_from, gene.aligned_to, gene.aligned_share) == (1, 170, 1.0)


def test_a_short_end_exon_inside_an_exon_of_another_gene_is_dropped():
    """The last exon of atp8 (40 bases, 701-740) lies wholly inside the exon of
    atp6 (650-900): the aligner took those bases from atp6 to reach the end of the
    reference. The flag names the gene they belong to."""
    gene = model([(1, 400), (701, 740)], gene="atp8")
    models_before = {"atp8": ("ctg1", [(1, 400), (701, 740)]),
                     "atp6": ("ctg1", [(650, 900)])}
    gm._drop_borrowed_end_exons(gene, models_before)
    assert gene.exons == [(1, 400)]
    assert gene.flags == ["last exon 701-740 dropped (inside atp6)"]


def test_a_short_end_exon_that_only_touches_the_next_gene_is_kept():
    """As nad4L and nad5 in many genomes: the last exon of nad4L (31
    bases, 701-731) ends in the stop codon TAA, and its last base (731) is also
    the first base of the start codon of nad5. One shared base is not borrowing,
    so the exon stays."""
    gene = model([(1, 400), (701, 731)], gene="nad4L")
    models_before = {"nad4L": ("ctg1", [(1, 400), (701, 731)]),
                     "nad5": ("ctg1", [(731, 2700)])}
    gm._drop_borrowed_end_exons(gene, models_before)
    assert gene.exons == [(1, 400), (701, 731)]
    assert gene.flags == []


def test_of_two_short_end_exons_inside_each_other_only_the_shorter_is_dropped():
    """The last exon of atp8 (701-740, 40 bases) and the first exon of atp6
    (710-760, 51 bases) share 31 bases: more than half of each. Dropping both
    would cut an end off each gene; only the shorter one, atp8's, is dropped.
    When the two are as long (atp6 711-750, 40 bases), the rule cannot tell
    which gene borrowed from the other, and neither is dropped."""
    models_before = {"atp8": ("ctg1", [(1, 400), (701, 740)]),
                     "atp6": ("ctg1", [(710, 760), (1000, 1500)])}
    atp8 = model([(1, 400), (701, 740)], gene="atp8")
    atp6 = model([(710, 760), (1000, 1500)], gene="atp6")
    gm._drop_borrowed_end_exons(atp8, models_before)
    gm._drop_borrowed_end_exons(atp6, models_before)
    assert atp8.exons == [(1, 400)]
    assert atp6.exons == [(710, 760), (1000, 1500)] and atp6.flags == []
    same_length = {"atp8": ("ctg1", [(1, 400), (701, 740)]),
                   "atp6": ("ctg1", [(711, 750), (1000, 1500)])}
    atp8 = model([(1, 400), (701, 740)], gene="atp8")
    atp6 = model([(711, 750), (1000, 1500)], gene="atp6")
    gm._drop_borrowed_end_exons(atp8, same_length)
    gm._drop_borrowed_end_exons(atp6, same_length)
    assert atp8.exons == [(1, 400), (701, 740)]
    assert atp6.exons == [(711, 750), (1000, 1500)]


def test_the_flag_of_a_borrowed_end_exon_names_the_end_of_the_gene():
    """On the - strand, the exon with the lowest positions is the last one of the gene."""
    gene = model([(1, 40), (701, 1100)], strand="-", gene="atp8")
    gm._drop_borrowed_end_exons(gene, {"atp8": ("ctg1", [(1, 40), (701, 1100)]), "atp6": ("ctg1", [(1, 200)])})
    assert gene.exons == [(701, 1100)]
    assert gene.flags == ["last exon 1-40 dropped (inside atp6)"]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("stop_at, exon, flags", [
    (568, (301, 570), ["cut at its first stop codon in frame: check the end"]),      # codon 90 of 100
    (448, (301, 600), []),                                                           # codon 50
])
def test_a_stop_codon_near_the_end_cuts_the_gene_and_an_earlier_one_does_not(strand, stop_at, exon, flags):
    """A gene of 100 codons at 301-600 of a 1000-base contig. The cut is always named: a base
    too many or too few can be the reason, and the end of the protein is then wrong."""
    sequence, exons = set_bases("C" * 1000, {stop_at: "TAA"}), [(301, 600)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, 1000)
    gene = model(exons, strand=strand)
    gm._trim_at_first_stop(gene, sequence, CODE4)
    assert gene.exons == ([exon] if strand == "+" else gm.to_reverse([exon], 1000))
    assert gene.flags == flags


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("first_exon, stop_codon, exons_left", [
    ((301, 599), {598: "TA", 801: "A"}, [(301, 599)]),           # 1 base in the last exon: it goes
    ((301, 598), {598: "T", 801: "AA"}, [(301, 598)]),           # 2 bases: it goes
    ((301, 600), {801: "TAA"}, [(301, 600), (801, 803)]),        # the whole stop codon: it stays
])
def test_a_false_last_exon_goes_with_the_stop_codon_it_made(strand, first_exon, stop_codon, exons_left):
    """The stop codon lies where the last exon (801-860) is joined to the first."""
    sequence, exons = set_bases("C" * 1000, stop_codon), [first_exon, (801, 860)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, 1000)
    gene = model(exons, strand=strand)
    gm._trim_at_first_stop(gene, sequence, CODE4)
    assert gene.exons == (exons_left if strand == "+" else gm.to_reverse(exons_left, 1000))


def test_the_start_is_moved_to_an_atg_upstream_and_the_end_to_the_next_stop():
    """The model starts at 13 (CCC, not a start codon) and ends at 60 without a
    stop. Two codons upstream lies ATG (7-9); four codons downstream of the end,
    TAA (73-75)."""
    sequence = set_bases("C" * 120, {7: "ATG", 73: "TAA"})
    gene = model([(13, 60)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(7, 75)]
    assert gene.flags == ["start moved to a start codon", "end extended to the next stop codon"]


def test_the_start_search_does_not_cross_a_stop_codon():
    """A stop codon (TAA at 7-9) lies between the model's start and an ATG further
    upstream (1-3): the start is not moved there."""
    sequence = set_bases("C" * 60, {1: "ATG", 7: "TAA"})
    gene = model([(13, 60)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons[0][0] == 13
    assert "start moved to a start codon" not in gene.flags


def test_an_atg_upstream_is_preferred_to_another_start_codon_at_the_model_start():
    """The model starts with TTG (13-15), a start codon of code 4, but two codons
    upstream lies ATG (7-9), with no stop codon between: the start moves to the
    ATG. Without that ATG, the TTG is kept."""
    sequence = set_bases("C" * 120, {7: "ATG", 13: "TTG", 73: "TAA"})
    gene = model([(13, 60)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(7, 75)]
    assert gene.flags == ["start moved to a start codon", "end extended to the next stop codon"]
    sequence = set_bases("C" * 120, {13: "TTG", 73: "TAA"})
    gene = model([(13, 60)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(13, 75)]
    assert "start moved to a start codon" not in gene.flags


@pytest.mark.parametrize("atg_at, start", [(73, 73), (76, 13)])      # 20 codons downstream, and 21
def test_an_atg_downstream_is_preferred_to_another_start_codon(atg_at, start):
    """The model starts with TTG (13-15), a start codon of code 4; no ATG lies upstream."""
    sequence = set_bases("C" * 300, {13: "TTG", atg_at: "ATG", 208: "TAA"})
    gene = model([(13, 210)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(start, 210)]


def test_rps3_starts_at_the_first_atg_of_its_reading_frame():
    """The alignment begins with ATG at 601. Its reading frame is open from the stop codon at 7
    on, and the first ATG in it is at 13. Another gene keeps the ATG of the alignment."""
    sequence = set_bases("C" * 900, {7: "TAA", 13: "ATG", 301: "ATG", 601: "ATG", 898: "TAA"})
    rps3 = model([(601, 900)], gene="rps3")
    gm._fix_ends(rps3, sequence, CODE4)
    assert rps3.exons == [(13, 900)]
    assert rps3.flags == ["start moved to the first ATG of the reading frame"]
    cob = model([(601, 900)], gene="cob")
    gm._fix_ends(cob, sequence, CODE4)
    assert cob.exons == [(601, 900)]


def test_the_first_codon_is_read_across_the_splice_junction():
    """The first exon is one base, A (302), and the second starts with TG (500):
    the spliced gene starts with ATG, so its start stays. An ATG upstream (293)
    must not tempt the start search, as it would if the first codon were read
    from the unspliced genome (ACC)."""
    sequence = set_bases("C" * 800, {293: "ATG", 302: "A", 500: "TG", 697: "TAA"})
    gene = model([(302, 302), (500, 699)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(302, 302), (500, 699)]
    assert "start moved to a start codon" not in gene.flags


def test_a_start_codon_downstream_must_lie_wholly_in_the_first_exon():
    """The first exon is 1-8 and starts with CCC; the only ATG in reach (7-9)
    has its last base in the intron, so it is not a start codon of this model."""
    sequence = set_bases("C" * 400, {7: "ATG"})
    gene = model([(1, 8), (200, 300)])
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons[0] == (1, 8)
    assert "start moved to a start codon" not in gene.flags


# The next tests use one gene of 300 bases at 301-600 of a contig of 1000 bases, all C
# except for the codons set in each test. Its alignment starts at amino acid 40 of 100
# of the reference, or ends at amino acid 60, so the contig's end may have cut the rest
# off. The first two tests also read the same gene on the - strand: the sequence is then
# turned into its reverse complement, where 301-600 becomes 401-700.

def ends_after_fixing(strand, changes, exon=(301, 600), copy_of_start=0, **reference):
    """The gene's (start, end) after _fix_ends, given as positions of its own strand."""
    contig = set_bases("C" * 1000, changes)
    exons = [exon]
    if strand == "-":
        contig, exons = gm.reverse_complement(contig), gm.to_reverse(exons, 1000)
    search = contig + contig[:copy_of_start]
    gene = model(exons, strand=strand, contig_length=1000, **reference)
    gm._fix_ends(gene, search, CODE4)
    return gene.exons[0] if strand == "+" else gm.to_reverse(gene.exons, 1000)[0]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("position, codon", [(271, "ATG"), (271, "ATA"), (313, "ATG")])
def test_no_start_codon_is_looked_for_at_a_cut_start(strand, position, codon):
    """A start codon lies 10 codons before the gene (271-273; ATA is one in code 4) or 4
    codons inside it (313-315). A whole gene is made to start there. Where the start was
    cut off, the bases before the gene belong to an intron and an ATG inside is an
    ordinary methionine, so the gene stays as it aligned."""
    changes = {position: codon, 598: "TAA"}
    assert ends_after_fixing(strand, changes) == (position, 600)
    assert ends_after_fixing(strand, changes, reference_from=40) == (301, 600)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("bases_before, codon_before, reference_from, start", [
    (99, "CCC", 5, 100),      # the first four amino acids may lie on another contig: nothing is cut off
    (99, "TAA", 5, 112),      # a stop codon before the gene: it begins on this contig, at the ATG 4 codons on
    (99, "CCC", 1, 112),      # the whole reference protein aligned
    (100, "CCC", 5, 113),     # not that close to the contig end
])
def test_a_gene_right_at_a_contig_end_keeps_its_first_amino_acids(strand, bases_before, codon_before, reference_from, start):
    """The gene does not begin with ATG, and one lies four codons inside it. The linear contig
    begins that many bases before the gene (on the - strand it ends there)."""
    contig = "C" * (bases_before - 3) + codon_before + "C" * 12 + "ATG" + "C" * 282 + "TAA" + "C" * 6000
    exons = [(bases_before + 1, bases_before + 300)]
    if strand == "-":
        contig, exons = gm.reverse_complement(contig), gm.to_reverse(exons, len(contig))
    gene = model(exons, strand=strand, contig_length=len(contig), reference_from=reference_from)
    gm._fix_ends(gene, contig, CODE4)
    fixed = gene.exons if strand == "+" else gm.to_reverse(gene.exons, len(contig))
    assert fixed == [(start, bases_before + 300)]


@pytest.mark.parametrize("bases_before, start", [(97, 110), (98, 111), (99, 112)])
def test_the_codons_before_a_gene_at_a_contig_end_are_read_in_its_frame(bases_before, start):
    """The stop codon right before the gene closes the frame, however many bases lie before it."""
    contig = "C" * (bases_before - 3) + "TAA" + "C" * 12 + "ATG" + "C" * 282 + "TAA" + "C" * 6000
    gene = model([(bases_before + 1, bases_before + 300)], contig_length=len(contig), reference_from=5)
    gm._fix_ends(gene, contig, CODE4)
    assert gene.exons == [(start, bases_before + 300)]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_at_a_cut_end_only_a_near_stop_codon_is_taken(strand):
    """The next stop codon lies 6 codons after the gene (616-618). A whole gene is
    extended to it. Where the end was cut off, it is a false stop in an intron, and
    the gene stays as it aligned; a stop codon 5 codons on (613-615) is taken."""
    sixth_codon = {301: "ATG", 616: "TAA"}
    fifth_codon = {301: "ATG", 613: "TAA"}
    assert ends_after_fixing(strand, sixth_codon) == (301, 618)
    assert ends_after_fixing(strand, sixth_codon, reference_to=60) == (301, 600)
    assert ends_after_fixing(strand, fifth_codon, reference_to=60) == (301, 615)


@pytest.mark.parametrize("strand, codons, flag", [
    ("+", {995: "ATG", 307: "TAA"}, "start moved to a start codon"),
    ("-", {995: "TTA", 307: "CAT"}, "end extended to the next stop codon"),     # TAA and ATG, read backwards
])
def test_on_a_circle_both_searches_go_round_position_1(strand, codons, flag):
    """A gene at 10-309 of a circle of 1000 bases. Its start codon (+ strand) or its stop codon
    (- strand) lies five codons further, at 995-997, near the end of the contig. The gene is
    extended to it and then crosses position 1. A straight line has nothing before position 1,
    and in a circle without that codon the gene stays where it was."""
    contig = set_bases("C" * 1000, codons) if strand == "+" else set_bases("G" * 1000, codons)
    gene = model([(10, 309)], strand=strand, contig_length=1000)
    gm._fix_ends(gene, contig + contig[:700], CODE4)
    assert gene.exons == [(995, 1309)]
    assert gene.flags == [flag]
    gene = model([(10, 309)], strand=strand, contig_length=1000)
    gm._fix_ends(gene, contig, CODE4)
    assert gene.exons == [(10, 309)]
    del codons[995]
    contig = set_bases("C" * 1000, codons) if strand == "+" else set_bases("G" * 1000, codons)
    gene = model([(10, 309)], strand=strand, contig_length=1000)
    gm._fix_ends(gene, contig + contig[:700], CODE4)
    assert gene.exons == [(10, 309)]


def test_a_gap_in_a_scaffold_ends_both_searches():
    """ATG lies 10 codons before the gene and TAA 4 codons after it. Behind a gap of N, neither
    is taken: the reading frame there is not known."""
    codons = {271: "ATG", 613: "TAA"}
    assert ends_after_fixing("+", codons) == (271, 615)
    assert ends_after_fixing("+", {**codons, 285: "NNNN", 605: "NNNN"}) == (301, 600)


def test_a_gene_that_ends_with_a_stop_codon_keeps_its_end():
    """Another stop codon follows 5 codons after the gene's own: the end is not moved there."""
    assert ends_after_fixing("+", {301: "ATG", 598: "TAA", 613: "TAA"}) == (301, 600)


def test_the_last_exon_is_extended_to_the_stop_codon():
    """A gene of two exons: the stop codon is looked for after the last one."""
    gene = model([(301, 390), (601, 690)])
    gm._fix_ends(gene, set_bases("C" * 1000, {301: "ATG", 697: "TAA"}), CODE4)
    assert gene.exons == [(301, 390), (601, 699)]


def test_a_gene_without_a_stop_codon_ends_on_a_whole_codon():
    """The alignment stops two bases into a codon (602), and no stop codon follows: the
    gene ends with the last whole codon, whether or not a contig end may have cut it. A
    last exon of only two bases has no whole codon to end with, and stays as it is."""
    assert ends_after_fixing("+", {301: "ATG"}, exon=(301, 602)) == (301, 600)
    assert ends_after_fixing("+", {301: "ATG"}, exon=(301, 602), reference_to=60) == (301, 600)
    gene = model([(301, 600), (801, 802)], contig_length=1000, reference_to=60)
    gm._fix_ends(gene, set_bases("C" * 1000, {301: "ATG"}), CODE4)
    assert gene.exons == [(301, 600), (801, 802)]


def test_only_a_contig_end_near_the_gene_can_cut_it():
    """A gene at 301-600 of a 20,000-base contig, with both ends of its reference
    protein missing. Only the contig's start is within reach (one intron, 5 kb): that is
    the side of the start of a + strand gene, and of the end of a - strand gene."""
    missing_ends = {"reference_from": 40, "reference_to": 60}
    assert gm._cut_ends(model([(301, 600)], strand="+", **missing_ends), 20000) == (True, False)
    assert gm._cut_ends(model([(301, 600)], strand="-", **missing_ends), 20000) == (False, True)


@pytest.mark.parametrize("start, missing, cut", [
    (301, 10, (False, False)), (301, 11, (True, False)),            # more than a tenth of 100
    (5101, 11, (True, False)), (5102, 11, (False, False)),          # within 5100 bases
])
def test_from_when_on_a_gene_counts_as_cut(start, missing, cut):
    """The start of a + strand gene counts as cut when more than a tenth of its reference
    protein (100 amino acids here) is missing before it, and at most 5100 bases of the
    contig lie before it. The same holds for its end."""
    before = model([(start, start + 299)], reference_from=missing + 1)
    after = model([(20001 - start - 299, 20001 - start)], reference_to=100 - missing)
    assert gm._cut_ends(before, 20000) == cut
    assert gm._cut_ends(after, 20000) == cut[::-1]


def test_a_gene_on_a_circular_contig_is_never_cut():
    """The same alignment on a circle, which is searched with a copy of its first
    bases added: the missing part cannot lie beyond an end, so the far start and stop
    codons are taken as for a whole gene."""
    codons = {271: "ATA", 616: "TAA"}
    assert ends_after_fixing("+", codons, copy_of_start=500, reference_from=40, reference_to=60) == (271, 618)


def test_a_short_gap_that_keeps_the_frame_is_joined():
    sequence = set_bases("C" * 200, {1: "ATG", 198: "TAA"})
    gene = model([(1, 90), (103, 200)])
    gm._join_gaps(gene, sequence, CODE4)
    assert gene.exons == [(1, 200)]
    assert gene.flags == ["12 bp gap between two exons joined (too short for an intron)"]


@pytest.mark.parametrize("gap, stop, joined", [
    (300, None, True),        # a multiple of three, no stop codon: the gene has more codons here
    (300, 151, False),        # a stop codon in frame: an intron
    (301, None, False),       # the reading frame would break
])
def test_a_long_gap_that_can_be_read_through_is_not_an_intron(gap, stop, joined):
    changes = {1: "ATG"}
    if stop is not None:
        changes[stop] = "TAA"
    sequence = set_bases("C" * 1000, changes)
    gene = model([(1, 90), (91 + gap, 690 + gap)])
    gm._join_gaps(gene, sequence, CODE4)
    if joined:
        assert gene.exons == [(1, 690 + gap)]
        assert gene.flags == ["300 bp gap between two exons joined (it can be read through, so probably not an intron: check by hand)"]
    else:
        assert gene.exons == [(1, 90), (91 + gap, 690 + gap)] and gene.flags == []


# =============================================================================
# 6. Mini-exons
# =============================================================================

def test_a_mini_exon_of_the_sensitive_run_is_taken_into_an_intron_of_the_base_run():
    """The base model has one long intron (31-399). The sensitive model splits it
    with a 12-base exon (200-211): its two introns (31-199 and 212-399) both fit
    the group I rule (T before them, G at their end), and 12 bases keep the frame."""
    sequence = set_bases("C" * 450, {1: "ATG", 30: "T", 199: "G", 211: "T", 399: "G", 448: "TAA"})
    base = {"cox3": model([(1, 30), (400, 450)])}
    sensitive = {"cox3": model([(1, 30), (200, 211), (400, 450)])}
    gm.borrow_mini_exons(base, sensitive, {"ctg1": sequence}, CODE4)
    assert base["cox3"].exons == [(1, 30), (200, 211), (400, 450)]
    assert base["cox3"].mini_exons == 1
    assert base["cox3"].flags == ["1 mini-exon of at most 30 bp added from the sensitive alignment"]


def test_a_mini_exon_that_would_shift_the_frame_is_not_taken():
    sequence = set_bases("C" * 450, {1: "ATG", 30: "T", 199: "G", 212: "T", 399: "G", 448: "TAA"})
    base = {"cox3": model([(1, 30), (400, 450)])}
    sensitive = {"cox3": model([(1, 30), (200, 212), (400, 450)])}
    gm.borrow_mini_exons(base, sensitive, {"ctg1": sequence}, CODE4)
    assert base["cox3"].exons == [(1, 30), (400, 450)]


@pytest.mark.parametrize("size, gap, taken", [(30, 150, 1), (33, 150, 0), (30, 149, 0)])
def test_the_longest_mini_exon_and_the_shortest_intron_beside_it(size, gap, taken):
    """A mini-exon has at most 30 bases, and each of the two introns beside it at least 150."""
    start, end = 31 + gap, 30 + gap + size
    right = (end + gap + 1, end + gap + 51)
    sequence = set_bases("C" * right[1], {1: "ATG", 30: "T", start - 1: "G", end: "T", right[0] - 1: "G",
                                          right[1] - 2: "TAA"})
    base = {"cox3": model([(1, 30), right])}
    sensitive = {"cox3": model([(1, 30), (start, end), right])}
    gm.borrow_mini_exons(base, sensitive, {"ctg1": sequence}, CODE4)
    assert base["cox3"].mini_exons == taken


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_flag_of_a_joined_gap_stays_when_the_mini_exon_lies_elsewhere(strand):
    """As in the test of the joined gap that is gone, but here the exon that holds the gap stays
    whole (1-240) in the sensitive model as well."""
    sequence = set_bases("C" * 700, {1: "ATG", 240: "T", 301: "TAA", 399: "G", 411: "T", 600: "G", 698: "TAA"})
    base_exons, sensitive_exons = [(1, 30), (181, 240), (601, 700)], [(1, 240), (400, 411), (601, 700)]
    if strand == "-":
        sequence = gm.reverse_complement(sequence)
        base_exons, sensitive_exons = gm.to_reverse(base_exons, 700), gm.to_reverse(sensitive_exons, 700)
    gene = model(base_exons, strand=strand)
    gm._join_gaps(gene, sequence, CODE4)
    gm.borrow_mini_exons({"cox3": gene}, {"cox3": model(sensitive_exons, strand=strand)}, {"ctg1": sequence}, CODE4)
    assert gene.exons == sensitive_exons
    assert [flag[:29] for flag in gene.flags] == ["150 bp gap between two exons ", "1 mini-exon of at most 30 bp "]


def test_the_flag_of_a_joined_gap_stays_when_the_gene_moves_across_position_1():
    """A circle of 5000 bases. The ATG of the gene lies at 4996, five bases before position 1, so the
    gene is written in the copy of the first bases. The joined gap (92-301) moves with it: the
    mini-exon added further on (1001-1012) does not touch it."""
    contig = set_bases("C" * 5000, {4996: "ATG", 390: "T", 701: "TAA", 1000: "G", 1012: "T", 1500: "G", 1799: "TAA"})
    search = contig + contig
    base = model([(2, 91), (302, 390), (1501, 1801)], contig_length=5000)
    sensitive = model([(2, 91), (302, 390), (1001, 1012), (1501, 1801)], contig_length=5000)
    for gene in (base, sensitive):
        gm._join_gaps(gene, search, CODE4)
        gm._fix_ends(gene, search, CODE4)
    gm.borrow_mini_exons({"cox3": base}, {"cox3": sensitive}, {"ctg1": search}, CODE4)
    assert base.exons == [(4996, 5390), (6001, 6012), (6501, 6801)]
    assert base.flags[0].startswith("210 bp gap between two exons joined")


# =============================================================================
# 7. The final checks
# =============================================================================

def test_a_weak_match_is_marked_and_flagged_first():
    """Identity 0.4 over 50 % of the reference: 0.2, below WEAK_MATCH (0.25)."""
    sequence = set_bases("C" * 300, {1: "ATG", 298: "TAA"})
    gene = model([(1, 300)], identity=0.4, reference_from=1, reference_to=50, reference_length=100)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 300}, {"ctg1": True}, CODE4)
    assert gene.status == "weak_match"
    assert gene.flags[0].startswith("weak match only (the whole alignment: identity 0.40, 50 % of the reference): ")


@pytest.mark.parametrize("gene_name, status", [("nad2", "weak_match"), ("cox3", "complete")])
def test_a_nad_gene_needs_a_better_match(gene_name, status):
    """0.28: more than WEAK_MATCH (0.25), less than WEAK_MATCH_NAD (0.31), as the pieces miniprot
    finds of nad genes in yeasts that have none."""
    sequence = set_bases("C" * 300, {1: "ATG", 298: "TAA"})
    gene = model([(1, 300)], gene=gene_name, identity=0.28)
    gm.finish_models({gene_name: gene}, {"ctg1": sequence}, {"ctg1": 300}, {"ctg1": True}, CODE4)
    assert gene.status == status


def test_a_nad_gene_cut_by_a_contig_end_needs_no_better_match():
    """Only a part of a cut gene can align, so its match is weaker although the gene is real. The
    same 0.28 as above, on a linear contig that ends right after the gene."""
    sequence = set_bases("C" * 300, {1: "ATG"})
    gene = model([(1, 300)], gene="nad2", identity=0.7, reference_to=40)
    gm.finish_models({"nad2": gene}, {"ctg1": sequence}, {"ctg1": 300}, {"ctg1": False}, CODE4)
    assert gene.status == "partial"


def test_a_dropped_exon_does_not_make_a_gene_partial():
    """The reference aligned from its amino acid 1 on, but the clean-up dropped the false first
    exon, amino acids 1-20. The gene lies near the start of a linear contig. Nothing says that the
    contig cut it: it is complete, and its start codon is looked for as in any whole gene."""
    sequence = set_bases("C" * 1000, {470: "ATG", 798: "TAA"})
    gene = model([(101, 160), (500, 800)], contig_length=1000)
    gene.exon_matches = [gm.ExonMatch(101, 160, 1, 20, 0.2), gm.ExonMatch(500, 800, 21, 100, 0.9)]
    gm.clean_up(gene, {}, sequence, CODE4)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": False}, CODE4)
    assert gene.exons == [(470, 800)] and gene.reference_from == 21
    assert gene.status == "complete" and gene.start_known


def test_a_dropped_last_exon_does_not_make_a_gene_partial():
    """The same at the end of the gene: amino acids 81-100 matched a false last exon."""
    sequence = set_bases("C" * 1000, {101: "ATG", 431: "TAA"})
    gene = model([(101, 400), (801, 860)], contig_length=1000)
    gene.exon_matches = [gm.ExonMatch(101, 400, 1, 80, 0.9), gm.ExonMatch(801, 860, 81, 100, 0.2)]
    gm.clean_up(gene, {}, sequence, CODE4)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": False}, CODE4)
    assert gene.exons == [(101, 433)] and gene.reference_to == 80
    assert gene.status == "complete" and gene.end_known


def test_a_gene_at_the_end_of_a_linear_contig_may_be_partial():
    sequence = set_bases("C" * 1000, {899: "ATG", 998: "TAA"})
    gene = model([(899, 1000)])
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": False}, CODE4)
    assert gene.status == "partial"
    assert "may be cut by the contig end (partial gene): it reaches the end of the contig" in gene.flags
    # Its whole reference protein aligned, and its codons are there: both ends count as known.
    assert (gene.start_known, gene.end_known) == (True, True)


def test_the_same_gene_on_a_circular_contig_is_complete():
    sequence = set_bases("C" * 1000, {899: "ATG", 998: "TAA"})
    gene = model([(899, 1000)])
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": True}, CODE4)
    assert gene.status == "complete"
    assert gene.flags == []


def test_a_model_left_wholly_in_the_copy_of_a_circular_contig_is_moved_back():
    """A 1000-base circular contig is searched with a copy of its first 500 bases
    after its end. A model at 1101-1202 lies wholly in that copy: it is moved
    back to the bases it copies, 101-202, and is not said to cross position 1."""
    contig = set_bases("C" * 1000, {101: "ATG", 200: "TAA"})
    search = contig + contig[:500]
    gene = model([(1101, 1202)], contig_length=1000)
    gm.finish_models({"cox3": gene}, {"ctg1": search}, {"ctg1": 1000}, {"ctg1": True}, CODE4)
    assert gene.exons == [(101, 202)]
    assert gene.status == "complete" and gene.flags == []


def test_a_cut_gene_says_how_much_of_the_reference_is_missing():
    sequence = set_bases("C" * 1000, {301: "ATG", 598: "TAA"})
    gene = model([(301, 600)], reference_from=21, reference_to=70)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": False}, CODE4)
    assert gene.flags == ["may be cut by the contig end (partial gene): the first 20 amino acids of the "
                          "reference did not align, the last 30 amino acids of the reference did not align"]


@pytest.mark.parametrize("first_codon, flags", [
    ("ATG", []),
    ("TTG", ["starts with TTG, not ATG: the true start may lie elsewhere"]),
    ("CCC", ["no start codon at the start of the model"]),
])
def test_a_first_codon_other_than_atg_is_flagged_once(first_codon, flags):
    """TTG is a start codon of code 4, but nearly every fungal mitochondrial gene
    starts with ATG, so the check column asks for a look. CCC is no start codon."""
    gene = model([(101, 400)])
    sequence = set_bases("C" * 1000, {101: first_codon, 398: "TAA"})
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": True}, CODE4)
    assert gene.flags == flags
    assert gene.status == "complete"


def test_a_gene_that_is_not_a_whole_number_of_codons_is_flagged():
    """One base too many: 301 bases. Such a gene gets no protein in the FASTA file, so the
    check column has to give the reason."""
    gene = model([(101, 401)])
    sequence = set_bases("C" * 1000, {101: "ATG", 399: "TAA"})
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": True}, CODE4)
    assert gene.flags == ["not a whole number of codons (a frameshift)"]


@pytest.mark.parametrize("first, last, circular, reference, known", [
    ("ATG", "TAA", False, (1, 100), (True, True)),
    ("TTG", "TAA", False, (1, 100), (False, True)),           # a start codon, but not ATG
    ("ATG", "CCC", False, (1, 100), (True, False)),           # no stop codon
    ("ATG", "TAA", False, (21, 100), (False, True)),          # the start may be cut off
    ("ATG", "TAA", False, (1, 70), (True, False)),            # the end may be cut off
    ("ATG", "TAA", True, (21, 70), (True, True)),             # a circle cuts nothing off
    ("TTG", "TGA", True, (1, 100), (False, False)),           # no ATG; TGA is no stop codon in code 4
])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_when_the_ends_of_a_gene_are_known(first, last, circular, reference, known, strand):
    """The GenBank, GFF3 and FASTA files mark an end that is not known. The gene lies at
    301-600 of a 1000-base contig (401-700 on the - strand), so a contig end is near on both
    sides."""
    sequence, exons = set_bases("C" * 1000, {301: first, 598: last}), [(301, 600)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, 1000)
    gene = model(exons, strand=strand, reference_from=reference[0], reference_to=reference[1])
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": circular}, CODE4)
    assert (gene.start_known, gene.end_known) == known


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("bases_before, reference_from, start_known", [
    (99, 2, False),           # the reference protein begins earlier: the ATG may lie inside the gene
    (99, 1, True),            # the whole reference protein aligned
    (100, 2, True),           # not that close to the contig end
])
def test_an_atg_right_at_a_contig_end(strand, bases_before, reference_from, start_known):
    """A linear contig begins that many bases before the gene (on the - strand it ends there)."""
    sequence = "C" * bases_before + "ATG" + "C" * 294 + "TAA" + "C" * 500
    exons = [(bases_before + 1, bases_before + 300)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, len(sequence))
    gene = model(exons, strand=strand, reference_from=reference_from)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": len(sequence)}, {"ctg1": False}, CODE4)
    assert (gene.start_known, gene.end_known) == (start_known, True)


def test_a_model_without_start_or_stop_and_with_an_inner_stop_is_flagged():
    sequence = set_bases("C" * 300, {151: "TAA"})
    gene = model([(1, 300)])
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 300}, {"ctg1": True}, CODE4)
    assert "no start codon at the start of the model" in gene.flags
    assert "no stop codon at the end of the model" in gene.flags
    assert any(flag.startswith("stop codon inside the gene") for flag in gene.flags)


# =============================================================================
# 8. Names and places
# =============================================================================

def test_the_reference_proteins_carry_the_same_gene_names():
    """The gene of an alignment is read from the name that mito_reference_data.py gave the
    reference protein. A gene written otherwise there (nad4l for nad4L) would be reported
    as not found, without a message."""
    import mito_reference_data
    assert mito_reference_data.CORE_GENES == gm.CORE_GENES


def test_species_and_record_of_a_reference_protein():
    name = "cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta"
    assert gm.reference_species(name) == "Russula compacta"
    assert gm.reference_record(name) == "NC_037773"
    assert gm.reference_species("cox1") == ""
    assert gm.reference_record("cox1") == ""


def test_positions_beyond_a_circular_contig_are_written_as_the_positions_they_copy():
    assert gm.contig_position(1200, 1000) == 200
    assert gm.contig_position(800, 1000) == 800
    assert gm.contig_position(1200, 0) == 1200
    gene = model([(901, 1100)], contig_length=1000)
    assert gene.place(1050, 1100) == "50-100"


def test_a_stretch_across_the_end_of_a_circular_contig_becomes_two_pieces():
    assert gm.to_contig(900, 1100, 1000) == [(900, 1000), (1, 100)]
    assert gm.to_contig(1100, 1200, 1000) == [(100, 200)]
    assert gm.to_contig(100, 200, 1000) == [(100, 200)]
    # The last base (1000) is still the contig's own, whether a gene ends or begins there.
    assert gm.to_contig(900, 1000, 1000) == [(900, 1000)]
    assert gm.to_contig(1000, 1100, 1000) == [(1000, 1000), (1, 100)]


def test_coding_sequence_reads_a_minus_strand_gene_from_its_start():
    sequence = "TTACCCCAT"          # the reverse complement is ATGGGGTAA
    assert gm.coding_sequence(sequence, [(1, 9)], "-") == "ATGGGGTAA"
    assert gm.coding_sequence("ATGAAACCCTAA", [(1, 3), (7, 12)], "+") == "ATGCCCTAA"


def built_model(sequence, exons, strand="+", gene="cox3"):
    """The finished model of one gene, made from a miniprot alignment as the annotation makes it.
    exons: [((start, end), first and last amino acid of the reference, identity)], in the order of the gene."""
    pieces = sorted(place for place, _first, _last, _identity in exons)
    aligned = gm.Alignment(alignment_id="a", reference=f"{gene}|r1|Sp", gene=gene, contig="ctg1", strand=strand,
                           score=100, identity=0.8, reference_from=exons[0][1], reference_to=exons[-1][2],
                           reference_length=exons[-1][2], pieces=pieces,
                           matches=[gm.ExonMatch(*place, first, last, identity) for place, first, last, identity in exons])
    models = gm.build_models({gene: aligned}, {"ctg1": sequence}, CODE4)
    gm.finish_models(models, {"ctg1": sequence}, {"ctg1": len(sequence)}, {"ctg1": True}, CODE4)
    return models[gene]


def test_the_clean_up_reads_how_well_miniprot_matched_each_exon():
    """From the alignment to the finished model. Exons 1 (1-90) and 2 (391-690) are parted by
    a gap that can be read through, so they are one exon. The last exon (1001-1090) follows an
    intron that fits the group I rule (T at 690, G at 1000), but only 12 of its 30 amino acids are
    those of the reference: it is dropped. The gene then ends at the next stop codon (694-696)."""
    sequence = set_bases("C" * 1200, {1: "ATG", 690: "T", 694: "TAA", 1000: "G", 1088: "TAA"})
    gene = built_model(sequence, [((1, 90), 1, 30, 0.9), ((391, 690), 31, 130, 0.9), ((1001, 1090), 131, 160, 0.4)])
    assert gene.exons == [(1, 696)]
    assert gene.flags == ["last exon 1001-1090 dropped (only 40 % of its amino acids are identical to the reference)",
                          "300 bp gap between two exons joined (it can be read through, so probably not an intron: check by hand)",
                          "end extended to the next stop codon"]
    assert (gene.reference_from, gene.reference_to) == (1, 130)


def test_the_match_with_the_reference_is_kept_when_the_start_lies_across_position_1():
    """A circle of 3000 bases. The gene aligned from base 11 on, its ATG lies nine bases before
    position 1, and its false last exon is dropped. The gene is then written in the copy of the
    first bases, but the match must still end where that of the first exon ends."""
    contig = set_bases("C" * 3000, {2993: "ATG", 308: "TAA"})
    gene = model([(11, 310), (801, 830)], contig_length=3000)
    gene.exon_matches = [gm.ExonMatch(11, 310, 1, 90, 0.9), gm.ExonMatch(801, 830, 91, 100, 0.1)]
    gm.clean_up(gene, {}, contig + contig[:2500], CODE4)
    assert gene.exons == [(2993, 3310)]
    assert (gene.reference_from, gene.reference_to) == (1, 90)


def test_a_dropped_exon_that_lies_in_rps3_again_counts_for_the_reference():
    """The first exon (301-360, amino acids 1-20) matches poorly and is dropped. But the reading
    frame is open from its ATG on, so rps3 starts there after all, and holds the exon again."""
    sequence = set_bases("C" * 1000, {301: "ATG", 898: "TAA"})
    gene = model([(301, 360), (601, 900)], gene="rps3", reference_to=120, reference_length=120)
    gene.exon_matches = [gm.ExonMatch(301, 360, 1, 20, 0.2), gm.ExonMatch(601, 900, 21, 120, 0.9)]
    gm.clean_up(gene, {}, sequence, CODE4)
    assert gene.exons == [(301, 900)]
    assert (gene.reference_from, gene.reference_to) == (1, 120)


def test_a_weak_match_is_judged_by_the_whole_alignment():
    """The clean-up dropped all exons but one, which matches amino acids 1-20 of 100. Identity 0.6
    times 0.2 would be a weak match; the whole alignment (0.6 times 1.0) is none."""
    sequence = set_bases("C" * 1000, {1: "ATG", 58: "TAA"})
    gene = model([(1, 60), (601, 720)], identity=0.6)
    gene.exon_matches = [gm.ExonMatch(1, 60, 1, 20, 0.9), gm.ExonMatch(601, 720, 61, 100, 0.3)]
    gm._drop_false_end_exons(gene, sequence)
    gm._update_reference_range(gene)
    gm.finish_models({"cox3": gene}, {"ctg1": sequence}, {"ctg1": 1000}, {"ctg1": True}, CODE4)
    assert (gene.exons, gene.reference_to) == ([(1, 60)], 20)
    assert gene.status == "complete"


@pytest.mark.parametrize("gap, joined", [
    ("TAACCCCCCCCC", True),       # TAA only when read from the first base of the gap
    ("CTAACCCCCCCC", False),      # TAA in the frame of the gene
    ("CCCCCCCCCCTA", False),      # TA, and the next exon begins with A: a stop codon across the border
])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_a_gap_is_read_in_the_frame_of_the_gene(strand, gap, joined):
    """Exons 1 (1-5) and 2 (206-232) hold 32 bases, so exon 2 ends two bases into codon 11. The
    first base of the gap (233-244) is the last base of that codon, and the first base of exon 3
    (245-305) the last one of codon 15."""
    sequence, exons = "C" * 232 + gap + "A" + "C" * 60, [(1, 5), (206, 232), (245, 305)]
    if strand == "-":
        sequence, exons = gm.reverse_complement(sequence), gm.to_reverse(exons, len(sequence))
    gene = model(exons, strand=strand)
    gm._join_gaps(gene, sequence, CODE4)
    assert len(gene.exons) == (2 if joined else 3)
    assert gene.flags == ["12 bp gap between two exons " + ("joined (too short for an intron)" if joined else "kept: check by hand")]


def test_an_end_exon_next_to_a_gap_too_short_for_an_intron_is_not_judged():
    """The gap (401-500) is no intron, so the rules for an exon behind an intron do not apply."""
    gene = model([(1, 400), (501, 540)])
    gm._drop_false_end_exons(gene, "C" * 800)
    assert gene.exons == [(1, 400), (501, 540)] and gene.flags == []


def test_of_two_start_codons_atg_wins_and_upstream_comes_first():
    """The model starts with CCC at 31. ATG lies 5 codons downstream (46) and TTG 5 codons
    upstream (16): the ATG is taken. With another ATG 8 codons upstream (7), that one is."""
    codons = {16: "TTG", 46: "ATG", 208: "TAA"}
    gene = model([(31, 210)])
    gm._fix_ends(gene, set_bases("C" * 300, codons), CODE4)
    assert gene.exons == [(46, 210)]
    gene = model([(31, 210)])
    gm._fix_ends(gene, set_bases("C" * 300, {**codons, 7: "ATG"}), CODE4)
    assert gene.exons == [(7, 210)]


@pytest.mark.parametrize("changes, reference_from, start", [
    ({}, 1, 13),                                  # the first ATG of the frame
    ({100: "NNN"}, 1, 301),                       # the frame before the gap of N is not known
    ({}, 40, 601),                                # a contig end may have cut off the start
])
def test_where_the_search_for_the_first_atg_of_rps3_ends(changes, reference_from, start):
    """rps3 aligns from 601 on; its frame holds ATG at 13, 301 and 601."""
    sequence = set_bases("C" * 900, {13: "ATG", 301: "ATG", 601: "ATG", 898: "TAA", **changes})
    gene = model([(601, 900)], gene="rps3", contig_length=900, reference_from=reference_from)
    gm._fix_ends(gene, sequence, CODE4)
    assert gene.exons == [(start, 900)]


@pytest.mark.parametrize("strand, aligned, bases, exons", [
    ("+", (601, 900), {601: "ATG", 898: "TAA", 2902: "ATG"}, (2902, 3900)),
    ("-", (1901, 2200), {1901: "TTA", 2198: "CAT", 98: "CAT"}, (1901, 3100)),
])
def test_the_first_atg_of_rps3_can_lie_on_the_other_side_of_position_1(strand, aligned, bases, exons):
    """A circle of 3000 bases, searched with a copy of its first 2500. No stop codon lies between
    the first ATG of the reading frame and the place where the alignment begins. On the - strand,
    ATG reads CAT and TAA reads TTA."""
    contig = set_bases("C" * 3000, bases)
    gene = model([aligned], gene="rps3", strand=strand, contig_length=3000)
    gm._fix_ends(gene, contig + contig[:2500], CODE4)
    assert gene.exons == [exons]


@pytest.mark.parametrize("unknown, joined", [(9, True), (10, False)])
def test_a_gene_is_not_read_through_a_gap_of_the_assembly(unknown, joined):
    """300 bases between two exons, without a stop codon. 10 N or more in them are a gap of the
    assembly; fewer are unclear bases."""
    sequence = set_bases("C" * 900, {1: "ATG", 200: "N" * unknown})
    gene = model([(1, 90), (391, 690)])
    gm._join_gaps(gene, sequence, CODE4)
    assert gene.exons == ([(1, 690)] if joined else [(1, 90), (391, 690)])


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_flag_of_a_joined_gap_goes_when_the_gap_is_gone(strand):
    """The base model has a gap (31-180) that can be read through: _join_gaps() joins its exons
    1-30 and 181-240 to one, 1-240; the intron after it holds a stop codon (301). The sensitive
    model ends that exon at 30 and has a mini-exon (400-411) further on. The gap is then part of
    an intron again, so its flag goes."""
    sequence = set_bases("C" * 700, {1: "ATG", 30: "T", 301: "TAA", 399: "G", 411: "T", 600: "G", 698: "TAA"})
    base_exons, sensitive_exons = [(1, 30), (181, 240), (601, 700)], [(1, 30), (400, 411), (601, 700)]
    if strand == "-":
        sequence = gm.reverse_complement(sequence)
        base_exons, sensitive_exons = gm.to_reverse(base_exons, 700), gm.to_reverse(sensitive_exons, 700)
    base = {"cox3": model(base_exons, strand=strand)}
    gm._join_gaps(base["cox3"], sequence, CODE4)
    assert len(base["cox3"].exons) == 2 and base["cox3"].flags[0].startswith("150 bp gap between two exons joined")
    gm.borrow_mini_exons(base, {"cox3": model(sensitive_exons, strand=strand)}, {"ctg1": sequence}, CODE4)
    assert base["cox3"].exons == sensitive_exons
    assert base["cox3"].flags == ["1 mini-exon of at most 30 bp added from the sensitive alignment"]

"""Tests for mito_annotation.py, which annotates the mitochondrial genome of a sample.

Most tests feed the script's steps hand-written tool outputs (tRNAscan-SE, cmsearch,
getorf and hmmsearch tables in their real layout) and made-up sequences, so they
need no tool. The script needs Biopython (for the genetic codes), so the tests are
skipped where Biopython is not installed. Two tests run real tools and are skipped
where those are not installed: one runs cmsearch on a real intron, the last one
runs every tool on a made-up circular genome. The tests are grouped like the
script:

  1. the circle          positions of the search sequence mapped back to the
                         contig; what the copy at the end adds twice is left out
  2. earlier tables      which contigs are circular (copy check, choice); the copy
                         number from the read depth, with a draft contig that holds
                         the genome twice
  3. tRNA genes          tRNAscan-SE's table, the tRNA names, the genetic-code file
  4. rRNA genes          cmsearch's table; matches joined into genes, the gaps
                         between pieces as introns, but not a gap shorter than
                         250 bases; extra matches; the search by the sequence
                         profile alone, for these genes only
  5. ORFs                getorf's headers (contig names with | kept), hmmsearch's
                         domain table, the place of a domain on the contig, only
                         ORFs with a domain kept, the family names
  6. introns             the codon an intron follows; the note on cob codon 143;
                         the group from Rfam (the best match of the search within
                         the genome and of the intron on its own, on its gene's
                         strand), also with the real cmsearch on a real intron
                         across position 1; what an intron holds; a failed gene
                         search marked as such where it hides introns
  7. ORFs in introns     an ORF belongs to the intron that holds its protein
                         domain (also after a long exon, and of two introns the
                         right one); one that begins in the exon before is given
                         from its first whole codon in the intron, on both
                         strands and across position 1; whether it can be read
                         on from that exon; its stop codon; an ORF cut by a
                         contig end; the numbering
  8. the other tables    composition, codon usage, gene order (also on the -
                         strand, with a gene inside another one's intron)
  9. genes for the files the genes, ORFs and introns handed to mito_files.py,
                         which writes the GenBank, GFF3 and FASTA files: which
                         ones, under which names, with which notes; the
                         sentences about them in the summary
  10. the report's row   the counts are those of the summary; what needs a look is
                         named; NA, not 0, for a search that failed; one row for
                         the sample behind MultiQC's header lines
  11. the whole script   no mitochondrial contig; every tool missing (WARNINGs,
                         tables with their header line only, "not searched" in
                         the summary, the files marked INCOMPLETE, the job
                         still ends normally); one failed tool (the files are
                         marked INCOMPLETE then too); the copy check's note left
                         out when the new assembly was kept; an unreadable
                         earlier table (ERROR); the real tools on a gene that
                         crosses position 1 of a contig whose name holds | and :

Why these tests matter: the tables are what a person reads to judge the
mitochondrial genome. A feature listed twice because of the copy added to a
circular contig, an intron given the wrong codon, or a tool failure that stops the
whole run would each mislead or cost a rerun.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import argparse
import os
import random
import shutil
import sys
from types import SimpleNamespace

import pytest

# Biopython provides the genetic codes; without it the script cannot be imported.
pytest.importorskip("Bio")

# Make "import mito_annotation" find the script that sits next to this test file,
# whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import mito_annotation as anno  # noqa: E402  (has to come after the path line above)
import mito_gene_models as gm  # noqa: E402

INTRON_MODELS = os.path.join(SCRIPT_DIR, "..", "..", "data", "mitochondrion", "rfam_group_I_II_introns.cm")


# =============================================================================
# Helpers
# =============================================================================

def contig(name="ctg1", sequence="A" * 1000, circular=False, extension=anno.EXTENSION):
    """A Contig with its search sequence, as main() builds it."""
    item = anno.Contig(name=name, sequence=sequence, circular=circular, topology_reason="test")
    if circular:
        item.search = sequence + sequence[:min(len(sequence), extension)]
    else:
        item.search = sequence
    return item


def item(start, end, strand="+", name="ctg1"):
    """Anything with a contig, strand, start and end (as drop_copies needs)."""
    return SimpleNamespace(contig=name, strand=strand, start=start, end=end)


def gene_model(gene, exons, strand="+", name="ctg1", status="complete"):
    """A protein gene model as mito_gene_models.py makes it (the reference and its
    scores are made up; the tests here use only the gene, its place and status)."""
    return gm.GeneModel(gene=gene, contig=name, strand=strand, exons=list(exons),
                        reference=f"{gene}|NC_000001:{gene}-a|Botrytis_cinerea", identity=0.9,
                        reference_from=1, reference_to=100, reference_length=100, status=status)


def read_rows(path):
    """The rows of a table the script wrote, as dictionaries."""
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


# =============================================================================
# 1. The circle
# =============================================================================

def test_pieces_are_written_in_the_positions_of_the_contig():
    assert anno.pieces_text([(800, 850), (950, 1100)], 1000) == "800-850,950-1000,1-100"


def test_shared_bases_are_counted_on_the_contig_itself():
    # 1050-1100 in the copy is 50-100 of the contig, which 1-80 overlaps by 31 bases.
    assert anno.bases_shared((1050, 1100), (1, 80), 1000) == 31
    assert anno.is_inside((1050, 1100), (1, 80), 1000)          # 31 of 51 bases
    assert not anno.is_inside((1050, 1100), (1, 70), 1000)      # 21 of 51


def test_drop_copies_leaves_out_what_the_copy_adds_twice():
    """On a circular 1000 bp contig: an item wholly in the copy (1100-1200) is a
    repeat of 100-200; an item at 1-50 on the + strand is the part of the item
    crossing position 1 (950-1050) cut short; on the - strand it is something else
    and stays."""
    contigs = [contig(circular=True)]
    crossing = item(950, 1050)
    in_copy = item(1100, 1200)
    start_part = item(1, 50)
    other_strand = item(1, 50, strand="-")
    normal = item(300, 400)
    kept = anno.drop_copies([crossing, in_copy, start_part, other_strand, normal], contigs)
    assert kept == [crossing, other_strand, normal]


def test_drop_copies_changes_nothing_on_a_linear_contig():
    contigs = [contig(circular=False)]
    items = [item(1, 50), item(300, 400), item(950, 1000)]
    assert anno.drop_copies(items, contigs) == items


def test_read_fasta_upper_cases_and_refuses_a_repeated_name(tmp_path):
    path = tmp_path / "mito.fasta"
    path.write_text(">ctg1 circular=true\nacgt\nAC\n>ctg2\nGG\n", encoding="utf-8")
    assert anno.read_fasta(str(path)) == [("ctg1", "ACGTAC"), ("ctg2", "GG")]
    path.write_text(">ctg1\nACGT\n>ctg1\nGG\n", encoding="utf-8")
    with pytest.raises(anno.InputError, match="occurs twice"):
        anno.read_fasta(str(path))


# =============================================================================
# 2. The tables of earlier steps
# =============================================================================

def copies_row(name, circle, flags=""):
    """One row of the copy check's table (mito_copies.py), with the two columns
    that say whether the contig is circular."""
    return {"contig": name, "circle": circle, "flags": flags}


def test_which_contigs_are_circular():
    """Circular: the assembler closed the contig (a), or its ends repeated and the
    copy check cut it to one copy (b). Linear: nothing shows a circle (c), the
    check could not remove an extra copy, so the end runs on into the copy and not
    into the start (d), or the contig is not in the table (f). A flag that leaves
    one copy, such as copies_differ (e), changes nothing."""
    rows = [copies_row("a", "closed_by_assembler"), copies_row("b", "shown_by_repeat"),
            copies_row("c", "not_shown"), copies_row("d", "closed_by_assembler", "extra_copy_not_removed"),
            copies_row("e", "closed_by_assembler", "copies_differ")]
    topology = anno.decide_topology(["a", "b", "c", "d", "e", "f"], rows, [])
    circular = {name: value[0] for name, value in topology.items()}
    assert circular == {"a": True, "b": True, "c": False, "d": False, "e": True, "f": False}
    assert "extra_copy_not_removed" in topology["d"][1]
    assert topology["f"][1] == "linear: the contig is not in the copy check's table"


def test_the_kept_new_assembly_is_circular_whatever_the_copy_check_says():
    """In the long-read modes, when the choice kept the new assembly of the
    mitochondrial reads, Flye closed it into a circle; when it kept the cut
    contig, the copy check's verdict stands."""
    topology = anno.decide_topology(["a"], [copies_row("a", "not_shown")], [{"kept": "reassembly"}])
    assert topology["a"][0] is True
    assert "Flye closed" in topology["a"][1]
    topology = anno.decide_topology(["a"], [copies_row("a", "not_shown")], [{"kept": "cut"}])
    assert topology["a"][0] is False


DEPTH_TABLE = (
    "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n"
    "mito\t1\t20000\t1\t1\t100\t500\t30\t10\n"
    "nuc1\t1\t1000000\t1\t1\t100\t20\t30\t60\n"
    "nuc2\t1\t500000\t1\t1\t100\t30\t30\t60\n"
    "rep1\t1\t10000\t1\t1\t100\t1000\t30\t0\n"
)


def test_copy_number_counts_the_reads_on_one_copy_of_the_genome(tmp_path):
    """The draft contig "mito" (20 kb) holds the 10 kb genome twice, so each read
    lies on one of its two copies and its own mean depth (500x) is half the depth
    of the genome: 500 x 20000 bases / 10000 = 1000x. The nuclear depth is the
    length-weighted median of the other contigs (20x: nuc1 alone holds more than
    half of their bases), so about 50 copies."""
    path = tmp_path / "depth.tsv"
    path.write_text(DEPTH_TABLE, encoding="utf-8")
    depths = anno.read_depths(str(path))
    ratio, mito_depth, nuclear_depth = anno.copy_number(depths, {"mito"}, 10000)
    assert mito_depth == pytest.approx(1000)
    assert nuclear_depth == pytest.approx(20)
    assert ratio == pytest.approx(50)


def test_copy_number_is_none_without_the_mitochondrial_contig(tmp_path):
    """No depth for the mitochondrial contig: no copy number (the summary then
    says it was not worked out)."""
    path = tmp_path / "depth.tsv"
    path.write_text(DEPTH_TABLE, encoding="utf-8")
    assert anno.copy_number(anno.read_depths(str(path)), {"other_name"}, 10000) is None


def test_a_depth_table_of_another_layout_is_refused(tmp_path):
    """The depth table must be samtools coverage's (rule contig_depth makes it)."""
    path = tmp_path / "depth.tsv"
    path.write_text("contig\tdepth\nmito\t500\n", encoding="utf-8")
    with pytest.raises(anno.InputError, match="samtools coverage"):
        anno.read_depths(str(path))


def test_read_genetic_code(tmp_path):
    """The genetic-code step's table; code 7 does not exist (NCBI retired it), so a
    table that gives it stops the job."""
    path = tmp_path / "code.tsv"
    path.write_text("sample\tgenetic_code\tcode_name\tsource\torganism\ttaxid\tnote\n"
                    "SAM1\t4\tMold Mitochondrial\tlookup\tBotrytis cinerea\t40559\t\n", encoding="utf-8")
    code = anno.read_genetic_code(str(path))
    assert code == {"number": 4, "name": "Mold Mitochondrial", "source": "lookup",
                    "organism": "Botrytis cinerea"}
    path.write_text("sample\tgenetic_code\tcode_name\tsource\torganism\nSAM1\t7\tx\ty\t\n", encoding="utf-8")
    with pytest.raises(anno.InputError, match="is not the number of a genetic code"):
        anno.read_genetic_code(str(path))


# =============================================================================
# 3. tRNA genes
# =============================================================================

TRNASCAN_TABLE = (
    "Sequence     \t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf\t      \n"
    "Name         \ttRNA #\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\tNote\n"
    "--------     \t------\t-----\t------\t----\t-----\t-----\t----\t------\t------\n"
    "ctg1         \t1\t300\t372\tTyr\tGTA\t330\t340\t52.2\t\n"
    "ctg1         \t2\t600\t529\tTrp\tTCA\t0\t0\t58.0\t\n"
    "ctg1         \t3\t800\t872\tUndet\tNNN\t0\t0\t20.1\tpseudo\n"
    "ctg1         \t4\t900\t972\tSup\tTTA\t0\t0\t30.0\t\n"
)


def test_trnascan_table(tmp_path):
    """tRNAscan-SE's table: three header lines, then one line per tRNA. A tRNA on
    the - strand has its begin after its end; an intron's bounds are 0 when there
    is none. The names use the anticodon in RNA letters; a tRNA whose amino acid
    is unknown (Undet) is named X and gets a note, as does a possible pseudogene or a
    tRNA that reads a stop codon (Sup)."""
    path = tmp_path / "trnascan.txt"
    path.write_text(TRNASCAN_TABLE, encoding="utf-8")
    trnas = anno.read_trnascan(str(path))
    assert [(t.strand, t.start, t.end, t.amino_acid) for t in trnas] == [
        ("+", 300, 372, "Tyr"), ("-", 529, 600, "Trp"), ("+", 800, 872, "Undet"), ("+", 900, 972, "Sup")]
    assert trnas[0].intron == (330, 340)
    assert trnas[1].intron == ()
    rows = anno.trna_rows(trnas, {"ctg1": contig()})
    assert [row["gene"] for row in rows] == ["trnY(gua)", "trnW(uca)", "trnX(nnn)", "trnX(uua)"]
    assert rows[0]["intron"] == "330-340"
    assert [row["note"] for row in rows] == [
        "-", "-", "tRNAscan-SE could not tell which amino acid it carries; possibly a pseudogene (tRNAscan-SE)",
        "its anticodon reads a stop codon of this genetic code"]


def test_an_empty_trnascan_table_gives_no_trna(tmp_path):
    """tRNAscan-SE writes an empty file when it finds no tRNA."""
    path = tmp_path / "trnascan.txt"
    path.write_text("", encoding="utf-8")
    assert anno.read_trnascan(str(path)) == []


@pytest.mark.parametrize("amino_acid, anticodon, name", [
    ("Trp", "TCA", "trnW(uca)"), ("Ile2", "CAT", "trnI(cau)"), ("iMet", "CAT", "trnM(cau)"),
    ("Sup", "TTA", "trnX(uua)"), ("SeC", "TCA", "trnX(uca)"),
])
def test_trna_names(amino_acid, anticodon, name):
    """tRNAscan-SE writes Ile2 for an isoleucine tRNA with the anticodon CAT and
    iMet for the initiator tRNA: both are named by their amino acid. A suppressor
    tRNA (Sup, its anticodon reads a stop codon) and selenocysteine (SeC) are not
    among the 20 amino acids: X."""
    trna = anno.TRNA(contig="ctg1", strand="+", start=1, end=72, amino_acid=amino_acid,
                     anticodon=anticodon, intron=(), score=50.0, note="")
    assert anno.trna_name(trna) == name


def test_the_genetic_code_file_of_trnascan_lists_the_codons_read_differently():
    """tRNAscan-SE reads anticodons with the standard code unless it is given the
    codons a code reads differently: in code 4 only TGA (tryptophan, not stop);
    code 1 is the standard code; code 3 (yeast mitochondria) also reads ATA as
    methionine and CTN as threonine."""
    assert anno.trnascan_code_lines(4) == ["TGA\tTrp\tW"]
    assert anno.trnascan_code_lines(1) == []
    code_3 = anno.trnascan_code_lines(3)
    assert "ATA\tMet\tM" in code_3 and "CTT\tThr\tT" in code_3 and "TGA\tTrp\tW" in code_3


# =============================================================================
# 4. rRNA genes
# =============================================================================

def cm_line(model, seq_from, seq_to, strand, score, evalue, name="ctg1", model_from=1, model_to=500):
    """One line of cmsearch's --tblout table (columns separated by spaces)."""
    return (f"{name} - {model} - cm {model_from} {model_to} {seq_from} {seq_to} {strand} no 1 0.30 0.0 "
            f"{score} {evalue} ! -\n")


def test_cmsearch_table_keeps_the_significant_matches(tmp_path):
    """Only matches with E <= 0.01 count (Infernal's own threshold): the second
    line, a weak match on the - strand (its start after its end), is left out."""
    path = tmp_path / "rrna.tbl"
    path.write_text("#target name ...\n"
                    + cm_line("rrnL-bact", 1000, 2000, "+", 500.0, "1e-50")
                    + cm_line("rrnL-bact", 5200, 5100, "-", 30.0, "0.5"), encoding="utf-8")
    matches = anno.read_cmsearch_table(str(path))
    assert len(matches) == 1
    assert (matches[0].model, matches[0].start, matches[0].end, matches[0].strand) == ("rrnL-bact", 1000, 2000, "+")


def match(model, start, end, score, strand="+", name="ctg1", evalue=1e-20):
    """One significant cmsearch match, as read_cmsearch_table() gives it."""
    return anno.Match(contig=name, model=model, model_from=1, model_to=500, start=start, end=end,
                      strand=strand, score=score, evalue=evalue)


def test_a_short_rrna_match_inside_a_longer_one_changes_nothing():
    """The match 2000-2100 lies inside 1000-5000. The gap to the next match is counted from base
    5000: exactly 6,000 bases, the most that still counts as an intron. So all three are one
    gene, and its first piece still ends at 5000, whatever the order of the matches."""
    contigs = [contig(sequence="A" * 20000)]
    matches = [match("rrnL-bact", 11001, 11500, 90.0), match("rrnL-bact", 2000, 2100, 20.0),
               match("rrnL-bact", 1000, 5000, 500.0)]
    genes = anno.join_rrna_matches(matches, contigs)
    assert [(gene.status, gene.pieces) for gene in genes] == [("gene", [(1000, 5000), (11001, 11500)])]


def test_rrna_matches_are_joined_into_one_gene_with_its_introns():
    """Three matches of the rnl model: 1000-2000 and 4000-4500 lie 2 kb apart (an
    intron), 4600-4700 only 99 bases after the second (one piece with it). A
    fourth, 7.3 kb further on, is another set: an extra match. The rns model
    matched nowhere."""
    contigs = [contig(sequence="A" * 20000)]
    matches = [match("rrnL-bact", 1000, 2000, 500.0), match("rrnL-bact", 4000, 4500, 300.0),
               match("rrnL-bact", 4600, 4700, 50.0), match("rrnL-bact", 12000, 12500, 100.0)]
    genes = anno.join_rrna_matches(matches, contigs)
    assert [(g.gene, g.status, g.pieces) for g in genes] == [
        ("rnl", "gene", [(1000, 2000), (4000, 4700)]),
        ("rnl", "extra_match", [(12000, 12500)])]
    introns = anno.rrna_introns(genes[0])
    assert [(i.start, i.end, i.position) for i in introns] == [(2001, 3999, "between pieces 1 and 2")]
    rows = anno.rrna_rows(genes, {"ctg1": contigs[0]})
    assert [(row["gene"], row["status"]) for row in rows] == [
        ("rnl", "gene"), ("rnl", "extra_match"), ("rns", "not_found")]
    assert rows[0]["piece_coordinates"] == "1000-2000,4000-4700"


@pytest.mark.parametrize("gap, pieces", [(249, 1), (250, 2)])
def test_a_short_gap_in_an_rrna_gene_is_a_divergent_stretch_not_an_intron(gap, pieces):
    matches = [match("rrnL-bact", 1000, 2000, 500.0), match("rrnL-bact", 2001 + gap, 3500, 300.0)]
    genes = anno.join_rrna_matches(matches, [contig(sequence="A" * 20000)])
    assert [len(gene.pieces) for gene in genes] == [pieces]


def test_the_gaps_of_an_extra_rrna_match_are_not_announced_as_introns():
    """The rnl gene has two pieces, and so has the extra match 10 kb behind it. Only the introns of the
    gene go into the introns table, so only its note may say that the gap is listed there."""
    contigs = [contig(sequence="A" * 30000)]
    matches = [match("rrnL-bact", 1000, 2000, 500.0), match("rrnL-bact", 4000, 4500, 300.0),
               match("rrnL-bact", 15000, 15300, 100.0), match("rrnL-bact", 16000, 16300, 90.0)]
    rows = anno.rrna_rows(anno.join_rrna_matches(matches, contigs), {"ctg1": contigs[0]})
    assert [(row["status"], row["pieces"]) for row in rows[:2]] == [("gene", 2), ("extra_match", 2)]
    assert "the gaps between them are listed as introns" in rows[0]["note"]
    assert "the gaps between them are not listed as introns" in rows[1]["note"]


def test_an_rrna_match_in_the_copy_of_a_circular_contig_is_not_a_second_gene():
    """On a circular 20 kb contig, cmsearch finds the rns gene at 1000-1500 and
    again in the copy of the contig's start (21000-21500): one gene, no extra
    match."""
    contigs = [contig(sequence="A" * 20000, circular=True)]
    matches = [match("rrnS-bact", 1000, 1500, 400.0), match("rrnS-bact", 21000, 21500, 400.0)]
    genes = anno.join_rrna_matches(matches, contigs)
    assert [(g.gene, g.status, g.pieces) for g in genes] == [("rns", "gene", [(1000, 1500)])]


def test_an_rrna_gene_across_position_1_is_listed_once_with_its_intron():
    """An rnl gene whose first piece ends 200 bases before the end of a circular
    20 kb contig and whose second piece starts 500 bases after position 1. In the
    search sequence the two pieces are 700 bases apart (19800 and 20501): one
    gene. cmsearch also finds the second piece where it really lies (501-1500):
    that match is a part of the gene, cut short at position 1, and is left out."""
    contigs = [contig(sequence="A" * 20000, circular=True)]
    matches = [match("rrnL-bact", 501, 1500, 300.0), match("rrnL-bact", 19000, 19800, 400.0),
               match("rrnL-bact", 20501, 21500, 300.0)]
    genes = anno.join_rrna_matches(matches, contigs)
    assert [(g.gene, g.status, g.pieces) for g in genes] == [
        ("rnl", "gene", [(19000, 19800), (20501, 21500)])]
    rows = anno.rrna_rows(genes, {"ctg1": contigs[0]})
    assert (rows[0]["start"], rows[0]["end"], rows[0]["piece_coordinates"]) == (19000, 1500,
                                                                                "19000-19800,501-1500")
    assert "crosses position 1 of the circular contig" in rows[0]["note"]
    introns = anno.intron_rows(anno.rrna_introns(genes[0]), {"ctg1": contigs[0]})
    assert [(row["start"], row["end"], row["length"]) for row in introns] == [(19801, 500, 700)]


# =============================================================================
# 5. ORFs
# =============================================================================

def test_getorf_headers_and_domains(tmp_path):
    """getorf writes each ORF's place in its header, with REVERSE SENSE for the -
    strand (start after end); the stop sign * is not counted in the length. A
    contig name with | in it (tig|1, as some assemblers and polishers write) is
    kept whole, as getorf keeps it when told to read plain FASTA; an ORF named
    after no known contig is set aside and named. hmmsearch's domain table: each
    family keeps its best domain E-value (the independent E-value, 2e-21 for the
    second LAGLIDADG domain), and the ORF the place of its best domain, that second
    one (amino acids 12 to 108)."""
    orfs_path = tmp_path / "orfs.faa"
    orfs_path.write_text(">tig|1_1 [678 - 1163] \nMKLV\nAA*\n"
                         ">tig|1_2 [8187 - 7483] (REVERSE SENSE) \nMSSS\n"
                         ">EMBOSS_001_1 [5 - 400] \nMKK\n", encoding="utf-8")
    orfs, unplaced = anno.read_getorf(str(orfs_path), {"tig|1"})
    assert [(o.orf_id, o.contig, o.strand, o.start, o.end, o.length_aa) for o in orfs] == [
        ("tig|1_1", "tig|1", "+", 678, 1163, 6), ("tig|1_2", "tig|1", "-", 7483, 8187, 4)]
    assert unplaced == ["EMBOSS_001_1"]
    domains_path = tmp_path / "orfs.domtbl"
    domains_path.write_text(
        "# target name accession tlen query name ...\n"
        "ctg_1_1 - 162 LAGLIDADG_1 PF00961.25 108 1e-20 70.1 0.1 1 2 1e-12 3e-15 50.0 0.1 5 100 10 110 5 112 0.9 -\n"
        "ctg_1_1 - 162 LAGLIDADG_1 PF00961.25 108 1e-20 70.1 0.1 2 2 1e-10 2e-21 40.0 0.1 7 100 12 108 5 112 0.9 -\n"
        "ctg_1_1 - 162 NUMOD3 PF07460.17 30 1e-5 20.0 0.1 1 1 1e-5 4e-07 20.0 0.1 1 30 120 150 118 152 0.9 -\n",
        encoding="utf-8")
    domains, best_places = anno.read_domains(str(domains_path))
    assert domains == {"ctg_1_1": {"LAGLIDADG_1": 2e-21, "NUMOD3": 4e-07}}
    assert best_places == {"ctg_1_1": (12, 108)}


def test_a_domain_is_placed_on_the_contig_on_either_strand():
    """The ORF 101-400 has 100 amino acids. A domain on its first 10 covers the 30 bases
    where the ORF begins: 101-130 on the + strand, 371-400 on the - strand."""
    plus = anno.ORF(orf_id="ctg1_1", contig="ctg1", strand="+", start=101, end=400, length_aa=100)
    minus = anno.ORF(orf_id="ctg1_2", contig="ctg1", strand="-", start=101, end=400, length_aa=100)
    assert anno.domain_bases(plus, 1, 10) == (101, 130)
    assert anno.domain_bases(minus, 1, 10) == (371, 400)
    assert anno.domain_bases(plus, 91, 100) == (371, 400)
    assert anno.domain_bases(minus, 91, 100) == (101, 130)


def test_an_orf_with_a_domain_is_kept_with_the_place_of_its_domain(tmp_path, monkeypatch):
    """getorf and hmmsearch are replaced by a stand-in that writes their files: an ORF at
    101-700 with a domain on its amino acids 11 to 100, and one at 1001-1600 without a
    domain. Only the first is kept; its domain covers the bases 131 to 400."""
    def stand_in(label, *_):
        if label == "getorf":
            (tmp_path / "orfs.faa").write_text(f">ctg1_1 [101 - 700] \n{'M' * 200}\n"
                                               f">ctg1_2 [1001 - 1600] \n{'M' * 200}\n", encoding="utf-8")
        else:
            (tmp_path / "orfs.domtbl").write_text(
                "ctg1_1 - 200 HNH PF01844.27 47 1e-20 70.1 0.1 1 1 1e-20 1e-20 70.1 0.1 1 47 11 100 10 101 0.9 -\n",
                encoding="utf-8")
        return True

    monkeypatch.setattr(anno, "run_tool", stand_in)
    args = argparse.Namespace(sample="SAM1", threads=1, orf_families="orf_families.hmm")
    orfs, searched = anno.find_orfs([contig(sequence="A" * 2000)], args, gm.GeneticCode(4), str(tmp_path), [])
    assert searched
    assert [(item.start, item.end, item.domain_place) for item in orfs] == [(101, 700, (131, 400))]


@pytest.mark.parametrize("families, label", [
    ({"LAGLIDADG_1", "NUMOD3"}, "LAGLIDADG endonuclease"),
    ({"GIY-YIG", "NUMOD1"}, "GIY-YIG endonuclease"),
    ({"RVT_1"}, "reverse transcriptase or maturase"),
    ({"HNH"}, "HNH endonuclease"),
    ({"NUMOD3"}, "endonuclease DNA-binding domain (NUMOD)"),
    ({"DNA_pol_B_2"}, "DNA polymerase (plasmid type)"),
    ({"Other_b", "Other_a"}, "Other_a, Other_b"),
])
def test_family_labels(families, label):
    """Each ORF gets one name from its families. The endonuclease or maturase
    domain names the ORF, not the DNA-binding NUMOD domain that often comes with
    it; a NUMOD alone, or a family without a plain name, is named as it is."""
    assert anno.family_label(families) == label


# =============================================================================
# 6. Introns
# =============================================================================

# A cob gene whose first exon holds codons 1 to 143 exactly (429 bases), codon 143
# being GGT (glycine), then a 200-base intron that fits the group I rule (the exon
# before ends in T, the intron ends in G), then 10 codons and the stop.
COB = "ATG" + "CCC" * 141 + "GGT" + "C" * 199 + "G" + "CCC" * 10 + "TAA"


def test_an_intron_right_after_cob_codon_143_gets_the_qoi_note():
    """429 coding bases before the intron: 143 whole codons, so the intron follows
    codon 143, which is glycine; the note on the G143A change is added."""
    cob = gene_model("cob", [(1, 429), (630, 662)])
    introns = anno.protein_gene_introns(cob, contig(sequence=COB), gm.GeneticCode(4))
    assert len(introns) == 1
    intron = introns[0]
    assert (intron.start, intron.end, intron.position, intron.borders_fit) == (
        430, 629, "after codon 143", "group I rule")
    assert intron.note.startswith("right after codon 143 (glycine): the G143A change")


def test_the_reading_frame_after_a_stop_codon_inside_the_gene_is_not_known():
    """Codon 10 of the first exon is TAA, as after a frameshift or in a missed exon: the
    count of the bases no longer gives the reading frame of the exon before the intron."""
    sequence = COB[:27] + "TAA" + COB[30:]
    cob = gene_model("cob", [(1, 429), (630, 662)])
    whole = anno.protein_gene_introns(cob, contig(sequence=COB), gm.GeneticCode(4))
    broken = anno.protein_gene_introns(cob, contig(sequence=sequence), gm.GeneticCode(4))
    assert (whole[0].phase, broken[0].phase) == (0, None)


def test_an_intron_one_base_into_a_codon_gets_plus_one():
    """430 coding bases before the intron: 143 codons and one base, so the intron
    falls one base into codon 144 and the G143A note does not apply."""
    sequence = "ATG" + "CCC" * 141 + "GGTC" + "C" * 198 + "G" + "CC" + "CCC" * 9 + "TAA"
    cob = gene_model("cob", [(1, 430), (630, 661)])
    introns = anno.protein_gene_introns(cob, contig(sequence=sequence), gm.GeneticCode(4))
    assert introns[0].position == "after codon 143 (+1)"
    assert introns[0].phase == 1
    assert introns[0].note == ""


def test_the_introns_of_a_minus_strand_gene_are_numbered_from_its_start():
    """The same cob gene on the - strand: the intron keeps its codon and its rule,
    and its place is given on the + strand (34-233 of 662)."""
    sequence = gm.reverse_complement(COB)
    cob = gene_model("cob", gm.to_reverse([(1, 429), (630, 662)], len(sequence)), strand="-")
    introns = anno.protein_gene_introns(cob, contig(sequence=sequence), gm.GeneticCode(4))
    assert [(i.number, i.start, i.end, i.position, i.borders_fit) for i in introns] == [
        (1, 34, 233, "after codon 143", "group I rule")]


def intron(gene="cox1", number=1, strand="+", start=2001, end=3000, phase=0):
    """An intron as the script lists it, before its group and contents are known."""
    return anno.Intron(gene=gene, number=number, contig="ctg1", strand=strand, start=start, end=end,
                       position="after codon 5", borders_fit="group I rule", phase=phase)


def intron_match(record, model, start, end, evalue, strand="+"):
    """A significant cmsearch match to an intron model (or another model)."""
    return anno.Match(contig=record, model=model, model_from=1, model_to=100, start=start, end=end,
                      strand=strand, score=50.0, evalue=evalue)


def test_each_intron_gets_the_best_match_of_either_search():
    """Each intron is searched within the genome (record ctg1) and on its own
    (records intron1, intron2, intron3), and takes its best match of the two.
      * intron 1 (2001-3000): its own record holds a group II match (E = 1e-5);
        the genome holds a better group I match lying inside it: group I.
      * intron 2 (4001-5000): the genome holds a group I match that lies mostly
        outside it and one on the other strand, which do not count; its own
        record holds a group II match on its + strand: group II. A better match
        on the record's - strand (the other strand of the gene) does not count.
      * intron 3 (6001-7000): only a match to another model (an rRNA model): its
        group stays unknown."""
    introns = [intron(number=1), intron(number=2, start=4001, end=5000),
               intron(number=3, start=6001, end=7000)]
    records = {"intron1": introns[0], "intron2": introns[1], "intron3": introns[2]}
    contigs_by_name = {"ctg1": contig(sequence="A" * 10000)}
    matches = [intron_match("intron1", "Intron_gpII", 10, 90, 1e-5),
               intron_match("ctg1", "Intron_gpI", 2100, 2350, 1e-10),
               intron_match("ctg1", "Intron_gpI", 3900, 4100, 1e-30),
               intron_match("ctg1", "Intron_gpI", 4200, 4400, 1e-30, strand="-"),
               intron_match("intron2", "Intron_gpII", 50, 120, 1e-6),
               intron_match("intron2", "Intron_gpI", 300, 500, 1e-20, strand="-"),
               intron_match("intron3", "rrnL-bact", 1, 100, 1e-20)]
    anno.assign_intron_groups(records, matches, contigs_by_name)
    assert (introns[0].group, introns[0].evidence) == ("group I", "Rfam RF00028 (group I intron), E = 1.0e-10")
    assert (introns[1].group, introns[1].evidence) == ("group II", "Rfam RF00029 (group II intron), E = 1.0e-06")
    assert (introns[2].group, introns[2].evidence) == ("unknown", "-")


def test_the_intron_search_reads_the_genome_and_each_intron_and_a_failed_search_says_so(tmp_path, monkeypatch):
    """introns.fasta holds the search sequence, then each intron as its own record,
    read on its gene's strand: the + strand intron as it is, the - strand intron
    as its reverse complement. With cmsearch missing, the search gives a WARNING,
    and every intron's group reads "not searched", not "unknown"."""
    empty_bin = tmp_path / "empty_bin"
    empty_bin.mkdir()
    monkeypatch.setenv("PATH", str(empty_bin))
    sequence = "AAAAAAAAAA" + "ACGTTGCAAC" + "CCCCCCCCCC" + "GGGATTACAA" + "TTTTTTTTTT"
    contigs = [contig(sequence=sequence)]
    anno.write_search_fasta(contigs, str(tmp_path / "search.fasta"))
    introns = [intron(number=1, start=11, end=20), intron(gene="cob", number=1, strand="-", start=31, end=40)]
    args = argparse.Namespace(threads=1, sample="SAM1", intron_models=str(tmp_path / "introns.cm"))
    warnings = []
    ran = anno.find_intron_groups(introns, contigs, {"ctg1": contigs[0]}, args, str(tmp_path), warnings)
    assert ran is False
    assert warnings and warnings[0].startswith("introns could not be started")
    assert [item.group for item in introns] == ["not searched", "not searched"]
    written = (tmp_path / "introns.fasta").read_text(encoding="utf-8")
    assert written == (f">ctg1\n{sequence}\n>intron1 cox1 intron 1\nACGTTGCAAC\n>intron2 cob intron 1\n"
                       + gm.reverse_complement("GGGATTACAA") + "\n")


def test_the_intron_records_get_a_name_no_contig_starts_with(tmp_path, monkeypatch):
    """A contig called intron7 could be mixed up with the record of the seventh
    intron, so the records of the introns are named _intron1, _intron2, ..."""
    empty_bin = tmp_path / "empty_bin"
    empty_bin.mkdir()
    monkeypatch.setenv("PATH", str(empty_bin))
    contigs = [contig(name="intron7", sequence="ACGT" * 10)]
    anno.write_search_fasta(contigs, str(tmp_path / "search.fasta"))
    introns = [anno.Intron(gene="cox1", number=1, contig="intron7", strand="+", start=5, end=12,
                           position="after codon 1", borders_fit="group I rule")]
    args = argparse.Namespace(threads=1, sample="SAM1", intron_models=str(tmp_path / "introns.cm"))
    anno.find_intron_groups(introns, contigs, {"intron7": contigs[0]}, args, str(tmp_path), [])
    written = (tmp_path / "introns.fasta").read_text(encoding="utf-8")
    assert ">_intron1 cox1 intron 1\n" in written


def test_a_match_in_an_intron_record_gives_the_intron_its_group(tmp_path, monkeypatch):
    """A stand-in for cmsearch writes one match of the group II model in the
    record intron1, as the real one does for an intron whose core it recognises.
    The record name must lead back to the first intron, which gets group II with
    the match's E-value."""
    fake_bin = tmp_path / "fake_bin"
    fake_bin.mkdir()
    stand_in = fake_bin / "cmsearch"
    stand_in.write_text(
        "#!/bin/sh\n"
        "# Find the file named after --tblout and write one match line to it.\n"
        "while [ $# -gt 0 ]; do\n"
        "  if [ \"$1\" = \"--tblout\" ]; then shift; table=$1; fi\n"
        "  shift\n"
        "done\n"
        "printf 'intron1 - Intron_gpII RF00029 cm 1 77 2 9 + no 1 0.30 0.0 30.0 1e-05 ! -\\n' > \"$table\"\n",
        encoding="utf-8")
    stand_in.chmod(0o755)
    monkeypatch.setenv("PATH", str(fake_bin))
    contigs = [contig(sequence="ACGT" * 10)]
    anno.write_search_fasta(contigs, str(tmp_path / "search.fasta"))
    introns = [intron(number=1, start=5, end=24)]
    args = argparse.Namespace(threads=1, sample="SAM1", intron_models=str(tmp_path / "introns.cm"))
    warnings = []
    assert anno.find_intron_groups(introns, contigs, {"ctg1": contigs[0]}, args, str(tmp_path), warnings)
    assert warnings == []
    assert (introns[0].group, introns[0].evidence) == ("group II", "Rfam RF00029 (group II intron), E = 1.0e-05")


# Intron 1 of atp9 of Botrytis cinerea B05.10, a group I intron of 471 bp: bases
# 60182-60652 of GenBank KC832409, its published mitochondrial genome, read on the
# gene's strand. The test below runs the real cmsearch on it.
ATP9_INTRON = (
    "CCAGGGGGTCTAAGGAGCCCCTTTATGGTCAAAAAAAGTCTAGGTGAACCTTAGGCTAGTCAATCTATAT"
    "TATTTAAGCAAGTAATATAGTGAGGCAAGATTTTCAAATTGACGGGAAACCCCTAAAGCAATTTCAACCA"
    "AGCAAGCATAGTAATATAGTTTGTGGCACAGGTAATGACTCGTGGTAAGGTAAAATCGAAATTGATACAC"
    "AATGGGCAATCCGCAGCCAAGCACCCAATACCTTTAGCTATAGGGTGTGCAGTTCAACGACTAAATGTTA"
    "ATCGGCCGTGTTATTTATGGCTTAAGATATAGTCTGACCCTGTATGAAAGTACTGACCTTAATAAATAAT"
    "GTAATTTATTAAAGGTGACCTTATGTAGGATAGTATTTTGTAAAATAAATCTATTTACTCAATAAGGGTT"
    "AAACGGAAAAGATCGCCTTGTATTTAACTAAGATACAAAGATCCTTGCTCG"
)


@pytest.mark.skipif(shutil.which("cmsearch") is None, reason="Infernal's cmsearch is not installed")
@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_real_cmsearch_gives_the_group_of_an_intron_across_position_1(tmp_path, strand):
    """The real atp9 intron above is put across position 1 of a made-up circular
    contig of 1,971 bp, once on each strand: its last 221 bases open the contig and
    its first 250 close it, so it lies whole only where the search sequence runs on
    into the copy of the contig's start. The contig's name holds | and :, as some
    assemblers' names do. The real cmsearch, with the Rfam models shipped with
    FunFlux, must find the intron both within the search sequence and in its own
    record, and give it group I. (The E-value is not checked: it can change with
    the Infernal version.)"""
    generator = random.Random(4)
    background = "".join(generator.choice("AACGTT") for _ in range(1500))
    plus_strand = ATP9_INTRON[250:] + background + ATP9_INTRON[:250]
    length = len(plus_strand)
    sequence = plus_strand if strand == "+" else gm.reverse_complement(plus_strand)
    name = "tig|1:1-1900"
    circle = contig(name=name, sequence=sequence, circular=True)
    # The intron's place in the search sequence: from near the contig's end on into
    # the copy of its start.
    if strand == "+":
        start, end = length - 249, length + 221
    else:
        start, end = length - 220, length + 250
    atp9_intron = anno.Intron(gene="atp9", number=1, contig=name, strand=strand, start=start, end=end,
                              position="after codon 64 (+2)", borders_fit="group I rule")
    assert anno.strand_sequence(circle, start, end, strand) == ATP9_INTRON
    anno.write_search_fasta([circle], str(tmp_path / "search.fasta"))
    args = argparse.Namespace(threads=1, sample="SAM1", intron_models=os.path.abspath(INTRON_MODELS))
    warnings = []
    assert anno.find_intron_groups([atp9_intron], [circle], {name: circle}, args, str(tmp_path), warnings)
    assert warnings == []
    assert atp9_intron.group == "group I"
    assert atp9_intron.evidence.startswith("Rfam RF00028 (group I intron), E = ")
    matched = {match.contig for match in anno.read_cmsearch_table(str(tmp_path / "introns.tbl"))
               if match.model == "Intron_gpI"}
    assert matched == {name, "intron1"}


def test_an_intron_lists_its_orfs_and_genes():
    """An ORF placed in the intron and the rps3 gene are listed, and so is the nad3
    gene, marked as on the other strand. An ORF placed in another intron, or in none, is
    not listed."""
    rnl_intron = anno.Intron(gene="rnl", number=1, contig="ctg1", strand="+", start=2001, end=9000,
                             position="between pieces 1 and 2", borders_fit="-")
    orf = anno.ORF(orf_id="ctg1_5", contig="ctg1", strand="+", start=2500, end=3400, length_aa=300,
                   domains={"LAGLIDADG_1": 1e-20}, name="ORF1", location="rnl intron 1")
    reverse_orf = anno.ORF(orf_id="ctg1_6", contig="ctg1", strand="-", start=6000, end=6900, length_aa=300,
                           domains={"GIY-YIG": 1e-20}, name="ORF2")
    other_orf = anno.ORF(orf_id="ctg1_7", contig="ctg1", strand="+", start=9500, end=9900, length_aa=133,
                         domains={"HNH": 1e-20}, name="ORF3", location="cox1 intron 1")
    models = {"rps3": gene_model("rps3", [(3500, 4800)]),
              "nad3": gene_model("nad3", [(5000, 5400)], strand="-")}
    anno.describe_introns([rnl_intron], [orf, reverse_orf, other_orf], models,
                          {"ctg1": contig(sequence="A" * 10000)})
    assert rnl_intron.contents == ["ORF1 (LAGLIDADG endonuclease, 300 aa)", "the rps3 gene",
                                   "the nad3 gene (on the other strand)"]


def test_the_introns_table_says_when_the_orfs_were_not_searched():
    """When the ORF search failed, an intron's contents say so rather than "none
    found"."""
    rows = anno.intron_rows([intron()], {"ctg1": contig(sequence="A" * 10000)}, orfs_searched=False)
    assert rows[0]["contents"] == "ORFs not searched"


def test_a_failed_protein_gene_search_is_not_read_as_orfs_outside_introns():
    """miniprot failed, so only the introns of the rRNA genes are known. An ORF in
    none of them may lie in an intron of a protein gene: its location, the
    summary and the contents of the rRNA intron say that the protein genes were
    not searched, rather than "outside the introns" and "none found"."""
    contigs = [contig(sequence="A" * 10000)]
    by_name = {"ctg1": contigs[0]}
    orf = anno.ORF(orf_id="ctg1_5", contig="ctg1", strand="+", start=500, end=1400, length_aa=300,
                   domains={"LAGLIDADG_1": 1e-20}, name="ORF1")
    rows = anno.orf_rows([orf], by_name, ["protein genes"])
    assert rows[0]["location"] == "not in an intron found (protein genes not searched)"
    rnl_intron = anno.Intron(gene="rnl", number=1, contig="ctg1", strand="+", start=2001, end=3000,
                             position="between pieces 1 and 2", borders_fit="-")
    rows = anno.intron_rows([rnl_intron], by_name, genes_searched=False)
    assert rows[0]["contents"] == "protein genes not searched"
    searched = {"protein genes": False, "tRNA genes": True, "rRNA genes": True,
                "intron groups": True, "ORFs": True}
    code = {"number": 4, "name": "Mold Mitochondrial", "source": "setting", "organism": ""}
    summary = anno.summary_text("SAM1", contigs, code, None, {}, [rnl_intron], [orf], [], [], [], [],
                                searched)
    assert ("1 (1 LAGLIDADG endonuclease); 0 of them inside the introns found (the protein genes were "
            "not searched, so more may lie in introns).") in summary


# =============================================================================
# 7. ORFs in introns
# =============================================================================
# An ORF, getorf's stretch between two stop codons, is placed in the intron that holds its
# protein domain. The contig here is 10,000 bases long and the intron lies at 2001-3000,
# unless a test says otherwise.

def orf(start, end, strand="+", domain=None):
    """An ORF as getorf and hmmsearch give it, not placed yet. Its domain covers the last
    60 codons before the stop codon, unless a test puts it elsewhere."""
    if domain is None:
        domain = (end - 179, end) if strand == "+" else (start, start + 179)
    return anno.ORF(orf_id="ctg1_1", contig="ctg1", strand=strand, start=start, end=end,
                    length_aa=(end - start + 1) // 3, domains={"LAGLIDADG_1": 1e-20}, domain_place=domain)


def place(orfs, introns, circular=False):
    """Run place_orfs on two contigs of 10,000 bases, ctg1 and ctg2."""
    contigs = {name: contig(name=name, sequence="A" * 10000, circular=circular) for name in ("ctg1", "ctg2")}
    anno.place_orfs(orfs, introns, contigs)


IN_FRAME = "in frame with the exon before the intron, no stop codon between them"


# Three ORFs of 1200 bases that begin 501, 502 and 500 bases before the intron. The first
# has 167 whole codons there, so its next codon is the first of the intron, at 2001. The
# second has 1 base of a codon left over before the intron, so its first whole codon in the
# intron is at 2003; the third has 2 bases left over, and the codon is at 2002. The exon of
# the gene is in the same reading frame when it ends with as many bases of an unfinished
# codon: 0, 1 or 2 (the phase). The end moves 3 bases on, to the end of the stop codon.
@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("begins, first_codon, bases_left_over", [(1500, 2001, 0), (1499, 2003, 1), (1501, 2002, 2)])
def test_an_orf_that_begins_in_the_exon_starts_at_its_first_codon_in_the_intron(
        begins, first_codon, bases_left_over, strand):
    """Tried with every phase of the exon; without one (None: an rRNA gene, or a gene model
    with an error), there is no remark. On the - strand, position x becomes 10001 - x."""
    for phase in (0, 1, 2, None):
        if strand == "+":
            item = orf(begins, begins + 1199)
            place([item], [intron(phase=phase)])
            assert (item.start, item.end) == (first_codon, begins + 1202)
        else:
            item = orf(10001 - (begins + 1199), 10001 - begins, strand="-")
            place([item], [intron(strand="-", start=7001, end=8000, phase=phase)])
            assert (item.start, item.end) == (10001 - (begins + 1202), 10001 - first_codon)
        assert item.length_aa == (begins + 1200 - first_codon) // 3
        assert item.location == "cox1 intron 1"
        assert item.notes == ([IN_FRAME] if phase == bases_left_over else [])


def test_an_orf_on_the_other_strand_or_another_contig_is_not_in_the_intron():
    """Both ORFs have positions inside the intron, but one is read on the other strand (an
    intron's own ORFs are read in its sense) and one lies on another contig."""
    other_strand = orf(2101, 2700, strand="-")
    other_contig = orf(2101, 2700)
    other_contig.contig = "ctg2"
    place([other_strand, other_contig], [intron()])
    assert (other_strand.location, other_contig.location) == ("", "")


def test_of_two_introns_the_one_with_more_of_the_domain_holds_the_orf():
    """The domain lies at 2401-2700. A wrong gene model has an intron that holds only its
    first 200 bases; the right intron holds it whole. Of two introns that both hold it
    whole, one inside the other, the inner one is taken. The order does not matter."""
    wrong = intron(gene="nad3", start=1901, end=2600)
    right = intron(gene="nad4L", start=2101, end=3000)
    around = intron(gene="rnl", start=1901, end=4000)
    for introns in ([wrong, right, around], [around, right, wrong]):
        item = orf(2101, 2700, domain=(2401, 2700))
        place([item], introns)
        assert item.location == "nad4L intron 1"


def test_an_orf_after_a_long_exon_is_placed_by_its_domain():
    """The stretch 1001-3601 lies mostly (2000 of 2601 bases) before the intron at
    3001-4000. With its domain in the intron, it is the intron's ORF, and only its part
    there is reported. With its domain in the exon, it is not."""
    long_intron = intron(start=3001, end=4000)
    in_intron = orf(1001, 3601, domain=(3202, 3501))
    place([in_intron], [long_intron])
    assert (in_intron.start, in_intron.end, in_intron.length_aa) == (3002, 3604, 200)
    assert in_intron.location == "cox1 intron 1"
    in_exon = orf(1001, 3601, domain=(1501, 1800))
    place([in_exon], [long_intron])
    assert (in_exon.start, in_exon.end, in_exon.location) == (1001, 3604, "")


def test_an_orf_that_begins_in_its_intron_or_outside_any_keeps_its_start():
    """One ORF begins 100 bases into the intron, one on its first base (a stop codon then
    ends the exon before, so there is no remark), one outside the introns."""
    inside, at_the_border, outside = orf(2101, 2700), orf(2001, 2699), orf(5001, 5600)
    place([inside, at_the_border, outside], [intron(phase=0)])
    assert (inside.start, inside.end, inside.location) == (2101, 2703, "cox1 intron 1")
    assert (at_the_border.start, at_the_border.end) == (2001, 2702)
    assert (outside.start, outside.end, outside.location) == (5001, 5603, "")
    rows = anno.orf_rows([inside, at_the_border, outside], {"ctg1": contig(sequence="A" * 10000)})
    assert [row["note"] for row in rows] == ["-", "-", "-"]


def test_an_orf_across_position_1_is_cut_at_its_intron_too():
    """On a circular contig the intron runs from 9501 across position 1 to 500 (10500
    in the search sequence), and the ORF begins 500 bases before it."""
    item = orf(9001, 10200)
    place([item], [intron(start=9501, end=10500, phase=2)], circular=True)
    assert (item.start, item.end) == (9502, 10203)
    assert item.notes == [IN_FRAME, "crosses position 1 of the circular contig"]


def test_an_orf_and_its_intron_one_turn_of_the_circle_apart():
    """The gene crosses position 1, so its intron is written in the copy of the
    contig's start (10101-10900, which copies 101-900). The first ORF begins right
    after position 1, 50 bases before the intron; the second one before position 1,
    149 bases before an intron at 10050, so that only its part in the exon crosses. The
    third is read on the - strand, from 1000 down, 100 bases before the intron."""
    first = orf(51, 650)
    place([first], [intron(start=10101, end=10900)], circular=True)
    assert (first.start, first.end) == (102, 653)
    second = orf(9901, 10500)
    place([second], [intron(start=10050, end=10900)], circular=True)
    assert (second.start, second.end, second.location) == (51, 503, "cox1 intron 1")
    assert "crosses position 1 of the circular contig" not in second.notes
    third = orf(101, 1000, strand="-")
    place([third], [intron(strand="-", start=10001, end=10900)], circular=True)
    assert (third.start, third.end, third.location) == (98, 898, "cox1 intron 1")


CUT_AT_ITS_END = "cut by the contig end: no stop codon at its end"
CUT_BEFORE_IT = "may be cut by the contig end: no stop codon before it"


@pytest.mark.parametrize("start, strand, final, notes", [
    # On the + strand, the stop codon follows the ORF: at the contig's end, 2 bases are too few.
    (9399, "+", (9399, 9998), [CUT_AT_ITS_END]),
    (9398, "+", (9398, 10000), []),
    # On the - strand, it lies before the ORF: 2 bases at the contig's start are too few.
    (3, "-", (3, 602), [CUT_AT_ITS_END]),
    (4, "-", (1, 603), []),
    # The other way round, no stop codon fits before the first codon of the ORF.
    (3, "+", (3, 605), [CUT_BEFORE_IT]),
    (4, "+", (4, 606), []),
    (9399, "-", (9396, 9998), [CUT_BEFORE_IT]),
    (9398, "-", (9395, 9997), []),
])
def test_an_orf_cut_by_an_end_of_a_linear_contig(start, strand, final, notes):
    """An ORF of 200 codons near an end of a linear contig of 10,000 bases."""
    item = orf(start, start + 599, strand=strand)
    place([item], [])
    assert (item.start, item.end, item.length_aa) == (*final, 200)
    assert item.notes == notes


CROSSES = "crosses position 1 of the circular contig"


@pytest.mark.parametrize("start, strand, final, notes", [
    # The stop codon of the ORF 2-601 on the - strand is the bases 1, 10000 and 9999.
    (2, "-", (9999, 10601), [CROSSES]),
    (3, "-", (10000, 10602), [CROSSES]),
    (4, "-", (1, 603), []),
    # A circle has no end that could cut an ORF, on either side of position 1.
    (3, "+", (3, 605), []),
    # On the + strand, the stop codon of the next ORF ends on the last base of the contig.
    (9398, "+", (9398, 10000), []),
    (9399, "+", (9399, 10001), [CROSSES]),
])
def test_an_orf_at_position_1_of_a_circular_contig(start, strand, final, notes):
    """On a circle the stop codon can lie on the other side of position 1. The positions
    count on past the contig's end here; the table gives them as the contig's own."""
    item = orf(start, start + 599, strand=strand)
    place([item], [], circular=True)
    assert (item.start, item.end, item.length_aa) == (*final, 200)
    assert item.notes == notes
    row = anno.orf_rows([item], {"ctg1": contig(sequence="A" * 10000, circular=True)})[0]
    assert (row["start"], row["end"]) == (final[0], final[1] if final[1] <= 10000 else final[1] - 10000)


def test_the_orfs_are_numbered_by_contig_and_final_start():
    """The first ORF begins at 1501, but at 2002 once it is placed in its intron; the
    second, outside the introns, begins at 1700 and so becomes ORF1. The third lies on
    the next contig and is numbered after them."""
    in_intron, outside, next_contig = orf(1501, 2700), orf(1700, 1999), orf(101, 700)
    next_contig.contig = "ctg2"
    orfs = [next_contig, in_intron, outside]
    place(orfs, [intron()])
    assert [(item.name, item.contig, item.start) for item in orfs] == [
        ("ORF1", "ctg1", 1700), ("ORF2", "ctg1", 2002), ("ORF3", "ctg2", 101)]


# =============================================================================
# 8. Composition, codon usage and gene order
# =============================================================================

def test_composition_and_skews():
    """AACG: two A and no T (AT skew 1), one G and one C (GC skew 0), GC 50 %."""
    length, gc_percent, at_skew, gc_skew = anno.composition("AACG")
    assert (length, gc_percent, at_skew, gc_skew) == (4, 50.0, 1.0, 0.0)


def test_a_gene_across_position_1_leaves_the_stretch_between_the_genes():
    """A circle of 1,000 bases with one gene at 951-1050: it covers 951-1000 and 1-50, so 900
    bases lie between the genes."""
    searched = {"protein genes": True, "tRNA genes": True, "rRNA genes": True,
                "intron groups": True, "ORFs": True}
    circle = contig(sequence="ACGT" * 250, circular=True)
    rows = anno.composition_rows([circle], {"atp9": gene_model("atp9", [(951, 1050)])}, [], [], [], searched)
    lengths = {row["part"]: row["length"] for row in rows}
    assert lengths["protein-coding exons"] == 100
    assert lengths["between the genes"] == 900


def test_a_part_whose_search_failed_is_left_out_of_the_composition():
    """With the protein genes not searched, the composition table has no row for
    the protein-coding exons and the introns, nor for the stretch between the
    genes (it would hold the genes not found)."""
    searched = {"protein genes": False, "tRNA genes": True, "rRNA genes": True,
                "intron groups": True, "ORFs": True}
    rows = anno.composition_rows([contig(sequence="ACGT" * 250)], {}, [], [], [], searched)
    assert [row["part"] for row in rows] == ["whole genome", "rRNA genes", "tRNA genes"]


def test_codon_usage_is_empty_when_no_gene_was_complete():
    """No complete protein gene: no codon is counted, and the table keeps its
    header line only instead of 64 rows of zeros."""
    models = {"atp9": gene_model("atp9", [(1, 30)], status="partial")}
    assert anno.codon_usage_rows(models, {"ctg1": contig(sequence="ATG" + "GCT" * 8 + "TAA")},
                                 gm.GeneticCode(4)) == []


def test_codon_usage_and_rscu_in_code_4():
    """One complete gene: ATG, GCT twice, GCC, TGA (tryptophan in code 4), TAA.
    The start codon is left out; alanine has four codons, so GCT (2 of 3) gets
    RSCU 2 / 0.75 = 2.67 and GCC 1.33."""
    sequence = "ATG" + "GCT" * 2 + "GCC" + "TGA" + "TAA"
    models = {"atp9": gene_model("atp9", [(1, len(sequence))])}
    rows = anno.codon_usage_rows(models, {"ctg1": contig(sequence=sequence)}, gm.GeneticCode(4))
    by_codon = {row["codon"]: row for row in rows}
    assert by_codon["GCT"]["count"] == 2 and by_codon["GCT"]["rscu"] == "2.67"
    assert by_codon["GCC"]["rscu"] == "1.33"
    assert by_codon["GCT"]["per_thousand"] == "500.0"
    assert by_codon["TGA"]["amino_acid"] == "Trp" and by_codon["TGA"]["rscu"] == "2.00"
    assert by_codon["TAA"]["amino_acid"] == "Stop" and by_codon["TAA"]["count"] == 1
    assert by_codon["TAA"]["per_thousand"] == "-"


def test_codon_usage_passes_over_a_gene_with_a_stop_codon_inside():
    """Two complete genes. cob has TAG inside, as after a frameshift, so its codons are not
    counted; those of atp9 are."""
    good = "ATG" + "GCT" * 2 + "TAA"
    broken = "ATG" + "GCC" + "TAG" + "GCC" + "TAA"
    models = {"atp9": gene_model("atp9", [(1, len(good))]),
              "cob": gene_model("cob", [(len(good) + 1, len(good) + len(broken))])}
    rows = anno.codon_usage_rows(models, {"ctg1": contig(sequence=good + broken)}, gm.GeneticCode(4))
    counts = {row["codon"]: row["count"] for row in rows}
    assert (counts["GCT"], counts["GCC"], counts["TAA"], counts["TAG"]) == (2, 0, 1, 0)


def test_gene_order_starts_at_cox1_and_follows_its_strand():
    """On a circular contig with cox1 on the - strand, the order is read on the -
    strand from cox1: going down the + strand positions from cox1 (500) to atp6
    (100), then round the circle to cob (3000). atp6 lies on the other strand."""
    contigs = [contig(sequence="A" * 5000, circular=True)]
    models = {"atp6": gene_model("atp6", [(100, 300)]), "cox1": gene_model("cox1", [(500, 1500)], strand="-"),
              "cob": gene_model("cob", [(3000, 4000)], strand="-")}
    text = anno.gene_order_text(contigs, models, [], [], "SAM1")
    assert "ctg1 (circular, 5000 bp; from cox1, on the strand of cox1):\ncox1 -atp6 cob\n" in text


def test_gene_order_on_the_minus_strand_keeps_a_gene_inside_an_intron_in_place():
    """rps3 lies inside the intron of rnl (pieces 2000-2900 and 4500-5000). Read
    on the + strand from cox1, the order is cox1 rnl rps3. The same genome
    assembled on the other strand puts cox1 on the - strand; read on that strand
    from cox1, the order must be the same, cox1 rnl rps3: rnl's first base on
    that strand comes before rps3's."""
    length = 10000
    plus = [contig(sequence="A" * length, circular=True)]
    models = {"cox1": gene_model("cox1", [(100, 1600)]), "rps3": gene_model("rps3", [(3000, 4200)])}
    rnl = anno.RRNAGene(gene="rnl", contig="ctg1", strand="+", pieces=[(2000, 2900), (4500, 5000)],
                        score=500.0, evalue=1e-50, model_from=1, model_to=1000)
    text = anno.gene_order_text(plus, models, [], [rnl], "SAM1")
    assert "from cox1, on the strand of cox1):\ncox1 rnl rps3\n" in text

    def mirrored(start, end):
        return length - end + 1, length - start + 1

    minus_models = {"cox1": gene_model("cox1", [mirrored(100, 1600)], strand="-"),
                    "rps3": gene_model("rps3", [mirrored(3000, 4200)], strand="-")}
    minus_rnl = anno.RRNAGene(gene="rnl", contig="ctg1", strand="-",
                              pieces=sorted([mirrored(2000, 2900), mirrored(4500, 5000)]),
                              score=500.0, evalue=1e-50, model_from=1, model_to=1000)
    text = anno.gene_order_text(plus, minus_models, [], [minus_rnl], "SAM1")
    assert "from cox1, on the strand of cox1):\ncox1 rnl rps3\n" in text


def test_gene_order_of_a_linear_contig_runs_from_its_start():
    """A linear contig is read from its start on the + strand; a gene on the -
    strand gets a minus sign, and a weak match (nad5) is left out."""
    contigs = [contig(sequence="A" * 5000, circular=False)]
    models = {"atp6": gene_model("atp6", [(100, 300)]), "cox1": gene_model("cox1", [(500, 1500)], strand="-"),
              "nad5": gene_model("nad5", [(3000, 4000)], status="weak_match")}
    text = anno.gene_order_text(contigs, models, [], [], "SAM1")
    assert "ctg1 (linear, 5000 bp; from the contig's start):\natp6 -cox1\n" in text


# =============================================================================
# 9. The genes for the GenBank, GFF3 and FASTA files
# =============================================================================

def features_of(contigs, genes=(), introns=(), orfs=(), trnas=(), rrnas=(), not_searched=()):
    """Run file_features(); genes is a list of gene models."""
    models = {model.gene: model for model in genes}
    return anno.file_features(contigs, models, list(introns), list(orfs), list(trnas), list(rrnas),
                              gm.GeneticCode(4), list(not_searched))


def rrna_gene(pieces, strand="+", gene="rnl", status="gene"):
    return anno.RRNAGene(gene=gene, contig="ctg1", strand=strand, pieces=pieces, score=100.0, evalue=1e-20,
                         model_from=1, model_to=500, status=status)


def trna_gene(start, end, amino_acid="Met", anticodon="CAT", strand="+", intron=(), note="", name="ctg1"):
    return anno.TRNA(contig=name, strand=strand, start=start, end=end, amino_acid=amino_acid,
                     anticodon=anticodon, intron=intron, score=50.0, note=note)


def test_what_is_probably_not_a_gene_stays_out_of_the_files():
    """A weak match, an extra rRNA match and a gap of 149 bases, one less than the shortest
    intron, are in the tables only. cob, which a contig end may have cut (partial), is a gene."""
    features = features_of(
        [contig(sequence="ACC" * 2000)],
        genes=[gene_model("cob", [(1, 300)], status="partial"), gene_model("nad5", [(400, 699)], status="weak_match")],
        introns=[intron(number=1, start=2001, end=2149), intron(number=2, start=3001, end=3150)],
        rrnas=[rrna_gene([(4000, 4500)]), rrna_gene([(5000, 5100)], status="extra_match")])
    assert [(feature.kind, feature.start) for feature in features] == [
        ("protein gene", 1), ("intron", 3001), ("rRNA gene", 4000)]
    assert [feature.intron_number for feature in features] == [0, 2, 0]


def test_the_features_follow_the_contigs_and_the_positions():
    """The contigs come in the order of the genome file, not of their names. Of an ORF and
    its intron that begin at the same base, the intron, which is longer, comes first."""
    contigs = [contig(name="ctg2", sequence="ACC" * 2000), contig(name="ctg1", sequence="ACC" * 2000)]
    one_orf = orf(2001, 2297)
    one_orf.name, one_orf.location = "ORF1", "cox1 intron 1"
    features = features_of(contigs, genes=[gene_model("cob", [(1, 300)]), gene_model("cox3", [(7, 306)], name="ctg2")],
                           introns=[intron()], orfs=[one_orf])
    assert [(feature.contig, feature.gene, feature.kind) for feature in features] == [
        ("ctg2", "cox3", "protein gene"), ("ctg1", "cob", "protein gene"), ("ctg1", "cox1", "intron"),
        ("ctg1", "ORF1", "ORF")]


def test_genes_on_the_minus_strand_for_the_files():
    """Each kind of gene keeps its strand. cob and the ORF read ATG TGA TAA from base 109 down
    to base 101. The pieces of the tRNA gene stay in the order of the + strand."""
    contigs = [contig(sequence="C" * 100 + "TTATCACAT" + "C" * 891)]
    features = features_of(contigs, genes=[gene_model("cob", [(101, 109)], strand="-")], orfs=[orf(101, 109, "-")],
                           introns=[intron(strand="-", start=201, end=400)], rrnas=[rrna_gene([(601, 800)], "-")],
                           trnas=[trna_gene(501, 590, "Trp", "TCA", strand="-", intron=(538, 557))])
    cob, one_orf, _intron, trna, _rrna = features
    assert [feature.strand for feature in features] == ["-"] * 5
    assert (cob.coding, cob.protein) == (one_orf.coding, one_orf.protein) == ("ATGTGATAA", "MW")
    assert trna.pieces == [(501, 537), (558, 590)]


@pytest.mark.parametrize("coding, protein, last_note, known_ends", [
    ("ATGTGATAA", "MW", "found", (False, True)),
    ("ATGTAATAA", "", "no protein: the coding sequence cannot be translated from end to end", (True, False)),
])
def test_a_protein_gene_for_the_files(coding, protein, last_note, known_ends):
    model = gene_model("cob", [(101, 109)])
    model.flags = ["found"]
    model.start_known, model.end_known = known_ends
    (feature,) = features_of([contig(sequence="C" * 100 + coding + "C" * 100)], genes=[model])
    assert (feature.coding, feature.protein, feature.notes[-1]) == (coding, protein, last_note)
    assert (feature.gene, feature.gene_id, feature.product) == ("cob", "mito_cob", "cytochrome b")
    assert (feature.start_known, feature.end_known) == known_ends


@pytest.mark.parametrize("location, not_searched, place", [
    ("cox1 intron 1", [], "in cox1 intron 1"),
    ("", [], "outside the introns of the genes found"),
    ("", ["protein genes"], "not in an intron found (protein genes not searched)"),
])
def test_an_orf_for_the_files(location, not_searched, place):
    """The place comes first in its notes, then those of the ORF table. Its start is never
    known; its end is, unless it runs off the contig."""
    one_orf = orf(101, 109)
    one_orf.name, one_orf.location, one_orf.notes, one_orf.has_stop = "ORF7", location, [IN_FRAME], False
    (feature,) = features_of([contig(sequence="C" * 100 + "TTATGATAA" + "C" * 100)], orfs=[one_orf],
                             not_searched=not_searched)
    assert feature.notes == [place, "start codon not determined", IN_FRAME]
    assert (feature.gene_id, feature.product) == ("mito_ORF7", "LAGLIDADG endonuclease")
    assert (feature.coding, feature.protein) == ("TTATGATAA", "LW")
    assert (feature.start_known, feature.end_known) == (False, False)


def test_trna_genes_are_numbered_as_in_their_table():
    """Two tRNA genes with the same name get different IDs. The numbers are the row numbers
    of the tRNA table, contig by contig. An intron splits the gene into two exons."""
    contigs = [contig(), contig(name="ctg2")]
    trnas = [trna_gene(50, 122, name="ctg2"), trna_gene(900, 972), trna_gene(500, 572, "Undet", "NNN"),
             trna_gene(100, 190, "Trp", "TCA", intron=(138, 157))]
    features = features_of(contigs, trnas=trnas)
    assert [(feature.gene_id, feature.gene, feature.product) for feature in features] == [
        ("mito_tRNA1", "trnW(uca)", "tRNA-Trp"), ("mito_tRNA2", "trnX(nnn)", "tRNA-Xxx"),
        ("mito_tRNA3", "trnM(cau)", "tRNA-Met"), ("mito_tRNA4", "trnM(cau)", "tRNA-Met")]
    assert features[0].pieces == [(100, 137), (158, 190)]
    rows = anno.trna_rows(trnas, {"ctg1": contigs[0], "ctg2": contigs[1]})
    assert [row["start"] for row in rows] == [feature.start for feature in features] == [100, 500, 900, 50]
    assert rows[1]["note"] == "; ".join(features[1].notes) == "tRNAscan-SE could not tell which amino acid it carries"


@pytest.mark.parametrize("circular, strand, pieces, known", [
    (False, "+", [(100, 400), (700, 901)], (False, False)),     # within 100 bases of both ends
    (False, "+", [(101, 400), (700, 900)], (True, True)),
    (False, "+", [(100, 900)], (False, True)),
    (False, "-", [(100, 900)], (True, False)),                  # on the - strand, its end lies there
    (True, "+", [(1, 1000)], (True, True)),
])
def test_an_rrna_gene_at_an_end_of_a_linear_contig(circular, strand, pieces, known):
    (feature,) = features_of([contig(circular=circular)], rrnas=[rrna_gene(pieces, strand)])
    assert (feature.start_known, feature.end_known) == known
    assert (feature.gene_id, feature.product) == ("mito_rnl", "large subunit ribosomal RNA")
    assert (feature.pieces, feature.notes) == (pieces, ["ends approximate"])


def test_an_rrna_gene_says_when_another_match_lies_elsewhere():
    """That match can be a piece of rnl on another contig. rns has no other match."""
    features = features_of([contig(sequence="ACC" * 2000)], rrnas=[
        rrna_gene([(1000, 2500)], gene="rns"), rrna_gene([(4000, 4500)]),
        rrna_gene([(5000, 5100)], status="extra_match")])
    assert [len(feature.notes) for feature in features] == [1, 2]
    assert features[1].notes[1].startswith("another match to the rnl model lies elsewhere (see the rRNA table)")


@pytest.mark.parametrize("circular, strand, start, end, known", [
    (False, "+", 5, 76, (False, True)),              # within 5 bases of the contig's start
    (False, "+", 6, 77, (True, True)),
    (False, "+", 925, 996, (True, False)),           # within 5 bases of its end
    (False, "+", 924, 995, (True, True)),
    (False, "-", 5, 76, (True, False)),              # on the - strand, the gene ends there
    (True, "+", 1, 1000, (True, True)),
])
def test_a_trna_gene_at_an_end_of_a_linear_contig(circular, strand, start, end, known):
    """tRNAscan-SE also finds a tRNA gene that lacks a few bases there, and does not say so."""
    (feature,) = features_of([contig(circular=circular)], trnas=[trna_gene(start, end, strand=strand)])
    assert (feature.start_known, feature.end_known) == known


def test_an_intron_for_the_files():
    """Its notes: the group, the place in the gene, and what the introns table says about
    its borders. An intron wholly after position 1 is written at the contig's start; one that
    begins on the last base (6000) runs across position 1 and stays where it is."""
    fine, odd, moved = intron(), intron(number=2, start=4001, end=4500), intron(number=3, start=6101, end=6400)
    across = intron(number=4, start=6000, end=6200)
    fine.group = "group II"
    odd.borders_fit, odd.note = "neither rule: check by hand", "a note"
    moved.group = "not searched"
    features = features_of([contig(sequence="ACC" * 2000, circular=True)], introns=[fine, odd, moved, across])
    assert [(feature.start, feature.end, feature.notes) for feature in features] == [
        (101, 400, ["group not searched", "after codon 5"]),
        (2001, 3000, ["group II", "after codon 5"]),
        (4001, 4500, ["group unknown", "after codon 5", "borders fit neither splice rule: check by hand", "a note"]),
        (6000, 6200, ["group unknown", "after codon 5"])]
    # The GFF3 file takes the type of the line from the group.
    assert [feature.intron_group for feature in features] == ["not searched", "group II", "unknown", "unknown"]
    assert {feature.gene_id for feature in features} == {"mito_cox1"}
    # The summary names the genes across position 1, not their introns.
    assert anno.file_notes(features) == []


def test_genes_across_position_1_say_so_in_their_notes_and_in_the_summary():
    """cox3 and trnW(uca) end on the last base of the contig (1000): they do not cross."""
    contigs = [contig(sequence="ACC" * 333 + "A", circular=True)]
    genes = [gene_model("cob", [(991, 1020)]), gene_model("cox3", [(992, 1000)]), gene_model("nad3", [(1, 10)])]
    trnas = [trna_gene(980, 1050), trna_gene(929, 1000, "Trp", "TCA")]
    features = features_of(contigs, genes=genes, rrnas=[rrna_gene([(900, 1100)])], trnas=trnas)
    crossing = [feature.gene for feature in features if CROSSES in feature.notes]
    assert crossing == ["rnl", "trnM(cau)", "cob"]
    notes = anno.file_notes(features)
    assert len(notes) == 2
    assert notes[0].startswith("Across position 1 of the circular contig: rnl, trnM(cau) and cob. In the GFF3")
    assert notes[1].startswith("Without a protein: nad3. The coding sequence cannot be translated")
    assert anno.file_notes([feature for feature in features if feature.gene == "cox3"]) == []
    # The genes table says the same, once: the note was not added to the gene's own flags.
    assert anno.gene_rows({"cob": genes[0]}, {"ctg1": contigs[0]}, gm.GeneticCode(4))[0]["check"] == CROSSES


# =============================================================================
# 10. The row of the report
# =============================================================================

ALL_SEARCHED = {"protein genes": True, "tRNA genes": True, "rRNA genes": True, "intron groups": True, "ORFs": True}


def report_row(contigs, models, searched=ALL_SEARCHED, copies=None, copy_flags=(), introns=(), trnas=(), rrnas=(),
               warnings=()):
    """The cells of the report's row as a dictionary, {column: cell}."""
    cells = anno.report_cells(contigs, gm.GeneticCode(4), copies, {model.gene: model for model in models},
                              list(introns), list(trnas), list(rrnas), list(copy_flags), searched, list(warnings))
    assert len(cells) == len(anno.MQC_COLUMNS)
    return dict(zip(anno.MQC_COLUMNS, cells))


def whole_genes(names=None):
    """A complete gene model of one exon for each core gene, or for the names given."""
    return [gm.GeneModel(gene=gene, contig="ctg1", strand="+", exons=[(100, 399)], reference="x|y|z", identity=0.9,
                         reference_from=1, reference_to=100, reference_length=100)
            for gene in names or gm.CORE_GENES]


def test_the_row_of_a_complete_genome_has_nothing_to_check():
    circle = contig("ctg1", "ACGC" * 300, circular=True)
    circle.opened_at_cox1 = True
    row = report_row([circle], whole_genes(), copies=(41.6, 2080.0, 50.0), 
                     rrnas=[rrna_gene([(500, 600)], gene="rns"), rrna_gene([(700, 900)], gene="rnl")])
    assert (row["Contigs"], row["Length (bp)"], row["GC (%)"]) == ("1", "1200", "75.0")
    assert (row["Circle"], row["Begins at cox1"], row["Code"]) == ("yes", "yes", "4")
    assert (row["Genes (of 15)"], row["rRNAs (of 2)"], row["tRNAs"]) == ("15", "2", "0")
    assert (row["Copies"], row["To check"]) == ("42", "nothing")


def test_the_row_names_what_needs_a_look():
    """Two genes are not found (one of them only a weak match), one is cut, one has a remark, an
    rRNA gene is missing, and the copy check left a copy. A genome in two contigs, one of them a circle."""
    models = whole_genes([gene for gene in gm.CORE_GENES if gene != "atp9"])
    by_name = {model.gene: model for model in models}
    by_name["rps3"].status = "weak_match"
    by_name["cob"].status = "partial"
    by_name["cob"].flags.append("may be cut by the contig end (partial gene)")
    by_name["nad1"].flags.append("no stop codon at the end of the model")
    contigs = [contig("ctg1", "AC" * 500, circular=True), contig("ctg2", "AC" * 500, circular=False)]
    row = report_row(contigs, models, rrnas=[rrna_gene([(500, 600)], gene="rnl")], copy_flags=["extra_copy_not_removed"])
    assert (row["Circle"], row["Begins at cox1"], row["Genes (of 15)"]) == ("1 of 2", "no", "13")
    assert row["Copies"] == "NA"
    assert row["To check"] == ("not found: atp9, rps3; possibly cut by a contig end: cob; remark in the genes table: "
                               "nad1; not found: rns; copy check: extra_copy_not_removed")


def test_a_warning_shows_in_the_row_although_every_search_ran():
    """When only the second, more sensitive miniprot run fails, the protein genes count as searched, but
    their shortest exons are missing. The summary has a warning, and the row must not say "nothing"."""
    row = report_row([contig("ctg1", "AC" * 500, circular=False)], whole_genes(),
                     rrnas=[rrna_gene([(500, 600)], gene="rns"), rrna_gene([(700, 900)], gene="rnl")],
                     warnings=["miniprot_sensitive failed (exit status 1); its messages are in ..."])
    assert row["To check"] == "see Warnings in the summary"


def test_a_failed_search_gives_na_and_not_zero():
    searched = {**ALL_SEARCHED, "protein genes": False, "tRNA genes": False}
    row = report_row([contig("ctg1", "AC" * 500, circular=False)], [], searched=searched)
    assert (row["Genes (of 15)"], row["Introns"], row["tRNAs"]) == ("NA", "NA", "NA")
    assert (row["Circle"], row["Begins at cox1"], row["rRNAs (of 2)"]) == ("no", "NA", "0")
    assert row["To check"] == "not found: rns, rnl; protein genes not searched; tRNA genes not searched"


# =============================================================================
# 11. The whole script
# =============================================================================

def script_arguments(folder, contigs_path, copies_path, code_path, introns="introns.cm"):
    """The command line of rule annotate_mitochondrion, with every output in
    folder/out. As in a run with short reads only, --choice-table comes without a
    value (no second assembly); --depth-table too (no depth table, so no copy
    number). The model files are those write_inputs() makes, except the intron
    models, which a test can point to the real ones (os.path.join keeps an
    absolute path as it is)."""
    out = os.path.join(folder, "out")
    argv = ["--sample", "SAM1", "--species", "Botrytis cinerea", "--contigs", str(contigs_path),
            "--opening-table", os.path.join(folder, "mitochondrial_opening.tsv"),
            "--copies-table", str(copies_path),
            "--choice-table", "--genetic-code-table", str(code_path), "--depth-table",
            "--proteins", os.path.join(folder, "proteins.faa"),
            "--rrna-models", os.path.join(folder, "rrna.cm"),
            "--intron-models", os.path.join(folder, introns),
            "--orf-families", os.path.join(folder, "families.hmm"),
            "--threads", "2"]
    for name in ("summary", "genes", "introns", "orfs", "trnas", "rrnas", "composition", "codon-usage"):
        argv += [f"--{name}", os.path.join(out, f"SAM1_mito_{name.replace('-', '_')}.tsv")]
    argv += ["--gene-order", os.path.join(out, "SAM1_mito_gene_order.txt"),
             "--genbank", os.path.join(out, "SAM1_mito.gbk"),
             "--gff3", os.path.join(out, "SAM1_mito.gff3"),
             "--proteins-fasta", os.path.join(out, "SAM1_mito_proteins.faa"),
             "--cds-fasta", os.path.join(out, "SAM1_mito_cds.fna"),
             "--mqc", os.path.join(out, "SAM1_mito_mqc.tsv"),
             "--tools-dir", os.path.join(out, "tools")]
    return argv, out


def read_output(out, name):
    """The text of one of the files the script wrote."""
    with open(os.path.join(out, name), encoding="utf-8") as handle:
        return handle.read()


def write_inputs(folder, sequence, name="ctg1", code=4):
    """The input files of the script, made up: one contig (none when sequence is
    empty), the opening's and the copy check's tables with the columns the script
    reads, the genetic code, one reference protein, and three files that are not
    models (enough for the tests in which the tools are missing or are expected to
    fail)."""
    contigs_path = folder / "contigs_mitochondrial.fasta"
    contigs_path.write_text(f">{name}\n{sequence}\n" if sequence else "", encoding="utf-8")
    (folder / "mitochondrial_opening.tsv").write_text(
        f"contig\topened\tnote\n{name}\tat_cox1\topened 50 bases before cox1 (made up)\n", encoding="utf-8")
    copies_path = folder / "mitochondrial_copies.tsv"
    copies_path.write_text(f"contig\tcircle\tflags\n{name}\tclosed_by_assembler\t\n", encoding="utf-8")
    code_path = folder / "mitochondrial_genetic_code.tsv"
    code_path.write_text("sample\tgenetic_code\tcode_name\tsource\torganism\ttaxid\tnote\n"
                         f"SAM1\t{code}\tMold Mitochondrial\tsetting\t\t\t\n", encoding="utf-8")
    (folder / "proteins.faa").write_text(">cox3|NC_000001:cox3-a|Testus_primus\nMKV\n", encoding="utf-8")
    for other in ("rrna.cm", "introns.cm", "families.hmm"):
        (folder / other).write_text("not a model\n", encoding="utf-8")
    return contigs_path, copies_path, code_path


def test_no_mitochondrial_contig_gives_header_only_tables(tmp_path, capsys):
    """No mitochondrial contig was set apart: every table keeps its header line
    alone, the summary says why, and the job ends normally with a NOTE."""
    contigs_path, copies_path, code_path = write_inputs(tmp_path, "")
    argv, out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path)
    assert anno.main(argv) == 0
    with open(os.path.join(out, "SAM1_mito_genes.tsv"), encoding="utf-8") as handle:
        assert handle.read() == "\t".join(anno.GENES_COLUMNS) + "\n"
    summary = read_output(out, "SAM1_mito_summary.tsv")
    assert "no mitochondrial contig was set apart" in summary and "there is no map" in summary
    for name in ("SAM1_mito.gbk", "SAM1_mito_proteins.faa", "SAM1_mito_cds.fna"):
        assert read_output(out, name) == ""
    assert read_output(out, "SAM1_mito.gff3").startswith("##gff-version 3\n# No mitochondrial contig")
    assert "[FunFlux] NOTE annotate_mitochondrion SAM1: no mitochondrial contig" in capsys.readouterr().out
    # The report's row: MultiQC's header lines, the column names, and one row named after the sample.
    lines = read_output(out, "SAM1_mito_mqc.tsv").splitlines()
    assert lines[0] == "# id: mitochondrial_genome" and lines[5] == "\t".join(["Sample"] + anno.MQC_COLUMNS)
    cells = lines[6].split("\t")
    assert len(lines) == 7 and len(cells) == len(anno.MQC_COLUMNS) + 1
    assert cells[:3] == ["SAM1", "0", "0"] and "no mitochondrial contig was set apart" in cells[-1]


@pytest.mark.parametrize("circle, told", [("closed_by_assembler", True), ("not_shown", False)])
def test_the_summary_says_where_a_circle_begins(tmp_path, monkeypatch, circle, told):
    """The note of the opening's table stands under the contig, for a circle only: a linear
    contig keeps the ends it has. (No tool is needed, so none is on the PATH.)"""
    monkeypatch.setenv("PATH", str(tmp_path))
    contigs_path, copies_path, code_path = write_inputs(tmp_path, "ACGT" * 300)
    copies_path.write_text(f"contig\tcircle\tflags\nctg1\t{circle}\t\n", encoding="utf-8")
    argv, out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path)
    assert anno.main(argv) == 0
    summary = read_output(out, "SAM1_mito_summary.tsv")
    assert ("    Its beginning: opened 50 bases before cox1 (made up).\n" in summary) == told


def test_every_tool_missing_gives_warnings_and_empty_tables(tmp_path, capsys, monkeypatch):
    """With no tool on the PATH, each search gives a WARNING; the tables it would
    have filled keep their header line alone (no gene is listed as not found, as
    none was searched for); the summary says "not searched" for each part and
    lists the warnings; the job ends normally. There is no intron to search, so
    the intron search does not run at all."""
    empty_bin = tmp_path / "empty_bin"
    empty_bin.mkdir()
    monkeypatch.setenv("PATH", str(empty_bin))
    contigs_path, copies_path, code_path = write_inputs(tmp_path, "ACGT" * 500)
    argv, out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path)
    assert anno.main(argv) == 0
    printed = capsys.readouterr().out
    for label in ("miniprot_base", "miniprot_sensitive", "trnascan", "rrna", "getorf"):
        assert f"[FunFlux] WARNING annotate_mitochondrion SAM1: {label} could not be started" in printed
    assert "introns could not be started" not in printed
    for name in ("genes", "trnas", "rrnas", "orfs", "introns", "codon_usage"):
        assert read_rows(os.path.join(out, f"SAM1_mito_{name}.tsv")) == []
    with open(os.path.join(out, "SAM1_mito_summary.tsv"), encoding="utf-8") as handle:
        summary = handle.read()
    assert "Protein genes: not searched (miniprot failed; see Warnings)." in summary
    assert "tRNA genes: not searched (tRNAscan-SE failed; see Warnings)." in summary
    assert "rRNA genes: not searched (cmsearch failed; see Warnings)." in summary
    assert "maturase or polymerase domain: not searched (see Warnings)." in summary
    assert "Warnings:\n  miniprot_base could not be started" in summary
    assert summary.endswith("missing from the tables is missing from the GenBank, GFF3 and FASTA files too, "
                            "and no map is drawn.\n")
    assert "INCOMPLETE" in read_output(out, "SAM1_mito.gbk") and "INCOMPLETE" in read_output(out, "SAM1_mito.gff3")
    assert ("NOTE annotate_mitochondrion SAM1: protein genes not searched, introns not searched, ORFs "
            "not searched, tRNAs not searched, rRNA genes not searched") in printed
    with open(os.path.join(out, "SAM1_mito_gene_order.txt"), encoding="utf-8") as handle:
        assert ("# Not searched, as a tool failed (see the summary): protein genes, rRNA genes and "
                "tRNA genes.") in handle.read()
    # The splice-site file is removed even when miniprot could not run.
    assert not os.path.exists(os.path.join(out, "tools", "sites.spsc"))


def test_the_copy_check_note_is_left_out_when_the_new_assembly_was_kept(tmp_path, monkeypatch):
    """The copy check flagged the cut contig (extra_copy_not_removed). When the
    choice kept the new assembly of the mitochondrial reads, which carries the
    same name but holds one copy, the note does not apply and is left out; with
    no choice (the modes with short reads only), it is in the summary."""
    empty_bin = tmp_path / "empty_bin"
    empty_bin.mkdir()
    monkeypatch.setenv("PATH", str(empty_bin))
    contigs_path, copies_path, code_path = write_inputs(tmp_path, "ACGT" * 500)
    copies_path.write_text("contig\tcircle\tflags\nctg1\tshown_by_repeat\textra_copy_not_removed\n",
                           encoding="utf-8")
    argv, out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path)
    assert anno.main(argv) == 0
    with open(os.path.join(out, "SAM1_mito_summary.tsv"), encoding="utf-8") as handle:
        assert "The copy check flagged contig ctg1 (extra_copy_not_removed)" in handle.read()
    choice_path = tmp_path / "mitochondrial_choice.tsv"
    choice_path.write_text("sample\tkept\nSAM1\treassembly\n", encoding="utf-8")
    argv[argv.index("--choice-table") + 1:argv.index("--choice-table") + 1] = [str(choice_path)]
    assert anno.main(argv) == 0
    with open(os.path.join(out, "SAM1_mito_summary.tsv"), encoding="utf-8") as handle:
        summary = handle.read()
    assert "it is the new assembly of the mitochondrial reads" in summary
    assert "The copy check flagged" not in summary


def test_an_unreadable_copy_table_stops_the_job(tmp_path, capsys):
    """A table of an earlier step that lacks the columns the script reads is a
    fault of the workflow, not of the data: ERROR and exit status 1."""
    contigs_path, copies_path, code_path = write_inputs(tmp_path, "ACGT" * 500)
    copies_path.write_text("contig\tverdict\nctg1\tone_copy\n", encoding="utf-8")
    argv, _out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path)
    assert anno.main(argv) == 1
    printed = capsys.readouterr().out
    assert "[FunFlux] ERROR annotate_mitochondrion SAM1: " in printed
    assert "the column(s) circle, flags are missing" in printed


def back_translate(protein):
    """A coding sequence for a protein, one fixed codon per amino acid; TGA for
    tryptophan, as code 4 reads it."""
    codons = {"A": "GCT", "R": "AGA", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA",
              "G": "GGT", "H": "CAT", "I": "ATT", "L": "TTA", "K": "AAA", "M": "ATG", "F": "TTT",
              "P": "CCT", "S": "TCT", "T": "ACT", "W": "TGA", "Y": "TAT", "V": "GTT"}
    return "".join(codons[amino_acid] for amino_acid in protein) + "TAA"


TOOLS = ("miniprot", "tRNAscan-SE", "cmsearch", "getorf", "hmmsearch")


def test_the_orfs_are_placed_before_the_tables_are_written(tmp_path, monkeypatch):
    """The searches give made-up results: a cob gene with an intron at 430-1428, and an ORF
    whose stretch begins in its first exon. The ORF table gives the ORF from the intron on,
    the introns table names it with the same length, and so do the files. They also hold the
    cob gene, its intron, a tRNA gene, an rRNA gene and the number of the genetic code (3)."""
    cob = gene_model("cob", [(1, 429), (1429, 1460)])
    monkeypatch.setattr(anno, "find_protein_genes", lambda *_: ({"cob": cob}, True))
    monkeypatch.setattr(anno, "find_orfs", lambda *_: ([orf(100, 1299)], True))
    monkeypatch.setattr(anno, "find_trnas", lambda *_: ([trna_gene(1501, 1572)], True))
    monkeypatch.setattr(anno, "run_cmsearch", lambda *_: ([match("rrnS-bact", 1601, 1900, 90.0)], True))
    argv, out = script_arguments(str(tmp_path), *write_inputs(tmp_path, "ACGT" * 500, code=3))
    assert anno.main(argv) == 0
    orf_row = read_rows(os.path.join(out, "SAM1_mito_orfs.tsv"))[0]
    intron_row = read_rows(os.path.join(out, "SAM1_mito_introns.tsv"))[0]
    assert (orf_row["start"], orf_row["end"], orf_row["location"]) == ("430", "1302", "cob intron 1")
    assert intron_row["contents"] == "ORF1 (LAGLIDADG endonuclease, 290 aa)"
    genbank = read_output(out, "SAM1_mito.gbk")
    assert "     CDS             <430..1302\n" in genbank and "     intron          430..1428\n" in genbank
    assert "     CDS             join(1..429,1429..1460)\n" in genbank and "/transl_table=3\n" in genbank
    assert "     tRNA            1501..1572\n" in genbank and "     rRNA            1601..1900\n" in genbank
    assert "Botrytis cinerea mitochondrion, sample SAM1" in genbank and "INCOMPLETE" not in genbank
    assert "\t430\t1302\t.\t+\t.\tID=mito_ORF1;" in read_output(out, "SAM1_mito.gff3")
    for name in ("SAM1_mito_proteins.faa", "SAM1_mito_cds.fna"):
        assert ">SAM1_mito_ORF1 ORF1 [protein=LAGLIDADG endonuclease]" in read_output(out, name)
    # The notes of the summary: on cob codon 143, and on a gene without a protein (the bases of
    # this made-up cob gene are not a whole number of codons).
    summary = read_output(out, "SAM1_mito_summary.tsv")
    assert "\nNotes:\n  cob intron 1 (after codon 143): " in summary and "\n  Without a protein: cob. " in summary


def test_one_failed_tool_is_enough_to_mark_the_files_incomplete(tmp_path, monkeypatch):
    """Only the second miniprot run fails, the one for very short exons. All genes were
    searched for, but an exon may be missing, so the files say INCOMPLETE."""
    def find_protein_genes(contigs, args, code, tools_dir, warnings):
        anno.warn(args.sample, "miniprot_sensitive failed.", warnings)
        return {}, True

    monkeypatch.setattr(anno, "find_protein_genes", find_protein_genes)
    monkeypatch.setattr(anno, "find_orfs", lambda *_: ([], True))
    monkeypatch.setattr(anno, "find_trnas", lambda *_: ([], True))
    monkeypatch.setattr(anno, "run_cmsearch", lambda *_: ([], True))
    argv, out = script_arguments(str(tmp_path), *write_inputs(tmp_path, "ACGT" * 500))
    assert anno.main(argv) == 0
    assert "INCOMPLETE" in read_output(out, "SAM1_mito.gbk") and "INCOMPLETE" in read_output(out, "SAM1_mito.gff3")
    # The sample's row of the report points to the warning too.
    assert read_output(out, "SAM1_mito_mqc.tsv").rstrip().endswith("see Warnings in the summary")


@pytest.mark.skipif(any(shutil.which(tool) is None for tool in TOOLS),
                    reason="miniprot, tRNAscan-SE, Infernal, EMBOSS or HMMER is not installed")
def test_the_real_tools_find_a_gene_across_position_1_once(tmp_path, capsys):
    """A made-up circular genome of 1.9 kb holds a cox3 gene of 121 codons that runs
    across position 1: its first 200 bases are the contig's last 200. The
    reference protein is the gene's own protein, so miniprot aligns it exactly.
    The gene must be listed once, whole, with its end before its start and its
    exons as one stretch at each end of the contig. The rRNA and ORF-family files
    are not models, so those two searches fail with a WARNING and the rest goes
    on. The Rfam intron models are passed too, but the made-up gene has no
    intron, so the intron search does not run (the test of the real atp9 intron
    above runs it). The contig is named
    tig|1:1-1900, a name with | and : that getorf shortens unless it is told to
    read plain FASTA: its ORFs must still find their contig."""
    generator = random.Random(4)
    protein = "M" + "".join(generator.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(120))
    gene = back_translate(protein)
    background = "".join(generator.choice("AACGTT") for _ in range(1500))
    sequence = gene[200:] + background + gene[:200]
    length = len(sequence)
    name = "tig|1:1-1900"
    contigs_path, copies_path, code_path = write_inputs(tmp_path, sequence, name=name)
    (tmp_path / "proteins.faa").write_text(f">cox3|NC_000001:cox3-a|Testus_primus\n{protein}\n",
                                           encoding="utf-8")
    argv, out = script_arguments(str(tmp_path), contigs_path, copies_path, code_path,
                                 introns=os.path.abspath(INTRON_MODELS))
    assert anno.main(argv) == 0
    printed = capsys.readouterr().out
    assert "[FunFlux] WARNING annotate_mitochondrion SAM1: rrna failed" in printed
    assert "[FunFlux] WARNING annotate_mitochondrion SAM1: hmmsearch failed" in printed
    assert "name no known contig" not in printed
    genes = [row for row in read_rows(os.path.join(out, "SAM1_mito_genes.tsv")) if row["status"] != "not_found"]
    assert len(genes) == 1
    cox3 = genes[0]
    assert (cox3["gene"], cox3["status"], cox3["strand"], cox3["contig"]) == ("cox3", "complete", "+", name)
    assert (int(cox3["start"]), int(cox3["end"])) == (length - 199, len(gene) - 200)
    assert cox3["exon_coordinates"] == f"{length - 199}-{length},1-{len(gene) - 200}"
    assert cox3["protein_length"] == "121"
    assert "crosses position 1 of the circular contig" in cox3["check"]
    with open(os.path.join(out, "SAM1_mito_gene_order.txt"), encoding="utf-8") as handle:
        assert "cox3" in handle.read()
    # The files hold the gene whole, as well: GenBank joins its two stretches, GFF3 counts on.
    assert f"     CDS             join({length - 199}..{length},1..{len(gene) - 200})\n" in read_output(out, "SAM1_mito.gbk")
    assert f"\tCDS\t{length - 199}\t{length - 200 + len(gene)}\t" in read_output(out, "SAM1_mito.gff3")
    assert protein in "".join(read_output(out, "SAM1_mito_proteins.faa").splitlines()[1:])


def test_both_miniprot_runs_take_the_longest_intron_from_the_length_of_all_contigs(tmp_path, monkeypatch):
    """Two contigs of 60 kb are the pieces of one genome of 120 kb, a large one: 15 kb."""
    commands = {}

    def keep_command(label, command, *_others, **_more):
        commands[label] = command
        return False
    monkeypatch.setattr(anno, "run_tool", keep_command)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">cob|NC_000001|x\nMKKLLV\n")
    args = SimpleNamespace(sample="SAM1", threads=1, proteins=str(proteins))
    contigs = [contig(name="ctg1", sequence="A" * 60000), contig(name="ctg2", sequence="A" * 60000)]
    anno.find_protein_genes(contigs, args, gm.GeneticCode(4), str(tmp_path), [])
    for label in ("miniprot_base", "miniprot_sensitive"):
        assert commands[label][commands[label].index("-G") + 1] == "15000"


def test_the_script_searches_only_the_rrna_genes_with_the_profile_alone(tmp_path, monkeypatch):
    """--hmmonly goes to the search for the rRNA genes and not to the one for the introns, which
    needs the folding of the RNA. The made-up cob gene has an intron, so both searches start."""
    cob = gene_model("cob", [(1, 429), (1429, 1460)])
    monkeypatch.setattr(anno, "find_protein_genes", lambda *_: ({"cob": cob}, True))
    monkeypatch.setattr(anno, "find_orfs", lambda *_: ([], True))
    monkeypatch.setattr(anno, "find_trnas", lambda *_: ([], True))
    commands = {}

    def keep_command(label, command, *_others, **_more):
        commands[label] = command
        return False
    monkeypatch.setattr(anno, "run_tool", keep_command)
    argv, _out = script_arguments(str(tmp_path), *write_inputs(tmp_path, "ACGT" * 500))
    assert anno.main(argv) == 0
    assert "--hmmonly" in commands["rrna"]
    assert "--hmmonly" not in commands["introns"]

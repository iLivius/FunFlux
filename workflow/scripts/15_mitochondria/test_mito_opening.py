"""Tests for mito_opening.py, which lets a circular mitochondrial genome begin just before cox1.

Most tests use made-up contigs and a made-up place of cox1, so they need no tool. The script
needs Biopython (for the genetic codes), so the tests are skipped where Biopython is not
installed. The last test runs the real miniprot and is skipped where it is not installed. The
tests are grouped like the script:

  1. the circle       the same circle from another starting point, on both strands and across
                      position 1; cox1 then begins at position 51 and reads from left to right
  2. what stays       a contig that is no circle, has no cox1, only a weak match, or a cox1
                      whose beginning was not found; the reason in the table
  3. the references   only the proteins of cox1 are searched with
  4. the whole script no mitochondrial contig; linear contigs; two circles and a linear contig in
                      one file, with their header lines, order and lower-case letters kept; the
                      new assembly of the reads; miniprot missing, not a program or failing (a
                      WARNING, the contigs unchanged, the job still ends normally); an earlier
                      table that lacks a column or is cut short, and a contig name that occurs
                      twice (ERROR); the real miniprot: one circle, opened at many places and
                      on both strands, always gives the same file, and two versions of a
                      genome in one file are each opened as they are alone

Why these tests matter: every later step reads the file this script writes. A base lost or
doubled at the opening, or a circle joined from a contig that is none, would change the genome
itself, and nothing after it would notice.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import os
import random
import shutil
import subprocess
import sys

import pytest

# Biopython provides the genetic codes; without it the script cannot be imported.
pytest.importorskip("Bio")

# Make "import mito_opening" find the script that sits next to this test file, whichever
# folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import mito_annotation  # noqa: E402  (these have to come after the path line above)
import mito_gene_models as gm  # noqa: E402
import mito_opening as opening  # noqa: E402


# =============================================================================
# Helpers
# =============================================================================

def cox1_model(first, last, strand="+", reference_from=1, status="complete", name="ctg1"):
    """cox1 as one exon from position first to last (first is the lower one), as
    find_cox1() gives it."""
    return gm.GeneModel(gene="cox1", contig=name, strand=strand, exons=[(first, last)],
                        reference="cox1|NC_000001:cox1-a|Botrytis_cinerea", identity=0.9,
                        reference_from=reference_from, reference_to=100, reference_length=100, status=status)


def circle(length=1000, name="ctg1"):
    return mito_annotation.Contig(name=name, sequence="A" * length, circular=True, topology_reason="circular: test")


def random_dna(length, seed):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def read_fasta(path):
    """[(header line, sequence)] of a FASTA file."""
    records = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            records.append([line[1:], ""])
        else:
            records[-1][1] += line
    return [tuple(record) for record in records]


def read_rows(path):
    """The rows of the table the script wrote, as dictionaries."""
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def write_inputs(folder, contigs, circles, choice=None, proteins=">cox1|X|Y\nMKV\n"):
    """The input files of the script, and its command line.

    contigs: [(header line, sequence)]; circles: the names of those the cut calls closed;
    choice: the kept column of the choice's table (reassembly or cut), or None for the modes
    without one. The outputs go to folder/out.fasta and folder/out.tsv.
    """
    folder.mkdir(exist_ok=True)
    (folder / "contigs_mitochondrial_cut.fasta").write_text("".join(f">{h}\n{s}\n" for h, s in contigs))
    copies = "contig\tcircle\tflags\n"
    for header, _sequence in contigs:
        name = header.split()[0]
        copies += f"{name}\t{'closed_by_assembler' if name in circles else 'not_shown'}\t\n"
    (folder / "copies.tsv").write_text(copies)
    (folder / "code.tsv").write_text("sample\tgenetic_code\tcode_name\tsource\torganism\nSAM1\t4\tMold\tspecies\tx\n")
    (folder / "proteins.faa").write_text(proteins)
    argv = ["--sample", "SAM1", "--contigs", str(folder / "contigs_mitochondrial_cut.fasta"),
            "--copies-table", str(folder / "copies.tsv"), "--choice-table"]
    if choice is not None:
        (folder / "choice.tsv").write_text(f"sample\tkept\nSAM1\t{choice}\n")
        argv.append(str(folder / "choice.tsv"))
    argv += ["--genetic-code-table", str(folder / "code.tsv"), "--proteins", str(folder / "proteins.faa"),
             "--fasta", str(folder / "out.fasta"), "--table", str(folder / "out.tsv")]
    return argv


# =============================================================================
# 1. The circle
# =============================================================================

def test_a_circle_is_written_from_another_base_on():
    # Position 4 (the G) becomes position 1; the bases before it move to the end.
    assert opening.open_circle("AACGTT", 4, "+") == "GTTAAC"


def test_a_circle_is_written_backwards_along_the_other_strand():
    # From position 4 (the G) backwards along the - strand: G C A A T T is read, complemented.
    assert opening.open_circle("AACGTT", 4, "-") == "CGTTAA"


def test_position_one_changes_nothing():
    assert opening.open_circle("AACGTT", 1, "+") == "AACGTT"


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("first_base", [1, 2, 37, 199, 200])
def test_it_is_always_the_same_circle(strand, first_base):
    """Written twice in a row, a circle holds every way to write it from another base on."""
    sequence = random_dna(200, seed=1)
    opened = opening.open_circle(sequence, first_base, strand)
    if strand == "-":
        opened = gm.reverse_complement(opened)
    assert len(opened) == 200
    assert opened in sequence + sequence


def test_lower_case_letters_are_kept():
    # Some assemblies mark repeats with lower-case letters.
    assert opening.open_circle("AAcgtTN", 3, "+") == "cgtTNAA"
    assert opening.open_circle("AAcgtTN", 3, "-") == "gTTNAac"


@pytest.mark.parametrize("first, last, strand, expected", [
    (300, 600, "+", 250),      # 50 bases before the gene
    (300, 600, "-", 650),      # on the - strand the gene begins at its highest position
    (30, 600, "+", 980),       # across position 1: 50 bases before position 30 of 1000
    (300, 970, "-", 20),       # the same on the other strand
    (51, 600, "+", 1),         # it begins there already
    (300, 1010, "-", 60),      # the gene itself crosses position 1 (1010 is position 10)
])
def test_the_circle_is_opened_50_bases_before_cox1(first, last, strand, expected):
    assert opening.opening_base(cox1_model(first, last, strand), 1000) == expected


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("place", [1, 30, 400, 940, 1000])
def test_cox1_begins_at_position_51_and_reads_from_left_to_right(strand, place):
    """A marked gene of 61 bases on a circle of 1000, at several places and on both strands."""
    gene = "ATG" + random_dna(55, seed=2) + "TAA"
    rest = random_dna(1000 - len(gene), seed=3)
    line = gene + rest                                  # the gene at the start, on the + strand
    if strand == "-":
        line = gm.reverse_complement(line)
    turned = line[-(place - 1):] + line[:-(place - 1)] if place > 1 else line
    doubled = turned + turned
    on_strand = gene if strand == "+" else gm.reverse_complement(gene)
    first = doubled.index(on_strand) + 1
    model = cox1_model(first, first + len(gene) - 1, strand)
    opened = opening.open_circle(turned, opening.opening_base(model, 1000), strand)
    assert opened.index(gene) == 50


# =============================================================================
# 2. What stays as it is
# =============================================================================

def test_a_circle_with_cox1_is_opened():
    row = opening.table_row(circle(), cox1_model(300, 600, "-"), False, "earlier.fasta")
    assert (row["opened"], row["first_base"], row["direction"]) == ("at_cox1", 650, "reversed")
    assert "position 650 of earlier.fasta is now position 1" in row["note"]
    assert "cox1 lay on the - strand" in row["note"]


@pytest.mark.parametrize("model, reason", [
    (None, "no cox1 was found"),
    (cox1_model(300, 600, status="weak_match"), "only a weak match"),
    (cox1_model(300, 600, reference_from=11), "only from its amino acid 11 on"),
])
def test_a_circle_without_a_sure_beginning_of_cox1_stays(model, reason):
    row = opening.table_row(circle(), model, False, "earlier.fasta")
    assert (row["circular"], row["opened"], row["first_base"], row["direction"]) == ("yes", "as_it_was", 1, "same")
    assert reason in row["note"]


def test_the_beginning_counts_as_found_up_to_amino_acid_10():
    assert opening.reason_to_leave(circle(), cox1_model(300, 600, reference_from=10)) is None


def test_a_contig_that_is_no_circle_stays_even_with_cox1():
    linear = mito_annotation.Contig(name="ctg1", sequence="A" * 1000, circular=False, topology_reason="linear: test")
    row = opening.table_row(linear, cox1_model(300, 600), False, "earlier.fasta")
    assert (row["circular"], row["opened"], row["first_base"]) == ("no", "as_it_was", 1)
    assert "linear: test" in row["note"]


# =============================================================================
# 3. The references
# =============================================================================

def test_only_the_proteins_of_cox1_are_used(tmp_path):
    (tmp_path / "all.faa").write_text(">cob|A|x\nMAAA\n>cox1|A|x\nMK\nVV\n>cox1|B|y\nMKV\n>cox2|A|x\nMCCC\n")
    lengths = opening.write_cox1_references(str(tmp_path / "all.faa"), str(tmp_path / "cox1.faa"))
    assert lengths == {"cox1|A|x": 4, "cox1|B|y": 3}
    assert (tmp_path / "cox1.faa").read_text() == ">cox1|A|x\nMK\nVV\n>cox1|B|y\nMKV\n"


def test_reference_proteins_without_cox1_are_an_error(tmp_path):
    (tmp_path / "all.faa").write_text(">cox2|A|x\nMCCC\n")
    with pytest.raises(mito_annotation.InputError, match="no protein of cox1"):
        opening.write_cox1_references(str(tmp_path / "all.faa"), str(tmp_path / "cox1.faa"))


# =============================================================================
# 4. The whole script
# =============================================================================

def test_no_mitochondrial_contig(tmp_path, capsys):
    argv = write_inputs(tmp_path, contigs=[], circles=[])
    assert opening.main(argv) == 0
    assert (tmp_path / "out.fasta").read_text() == ""
    assert read_rows(tmp_path / "out.tsv") == []
    assert "NOTE open_mitochondrion_at_cox1 SAM1: no mitochondrial contig" in capsys.readouterr().out


def test_linear_contigs_pass_unchanged_without_a_search(tmp_path, capsys, monkeypatch):
    def no_search(*_arguments):
        raise AssertionError("cox1 was looked for, although no contig is a circle")
    monkeypatch.setattr(opening, "find_cox1", no_search)
    contigs = [("ctg1 a description", random_dna(300, 4)), ("ctg2", random_dna(200, 5))]
    argv = write_inputs(tmp_path, contigs, circles=[])
    assert opening.main(argv) == 0
    assert read_fasta(tmp_path / "out.fasta") == contigs
    assert [row["circular"] for row in read_rows(tmp_path / "out.tsv")] == ["no", "no"]
    assert "no contig is shown to be a circle" in capsys.readouterr().out


def test_each_circle_is_opened_at_its_own_cox1(tmp_path, capsys, monkeypatch):
    """Two circles (one with cox1 on the - strand) and a linear contig between them: names,
    header lines, order and lower-case letters stay, and only the circles are looked at."""
    contigs = [("ctg1 circular=true", "acgtacgtac" * 30), ("piece", random_dna(120, 6)),
               ("ctg2", random_dna(400, 7))]

    def made_up_search(circles, genome_length, _code, _proteins, _threads):
        assert [contig.name for contig in circles] == ["ctg1", "ctg2"]
        assert genome_length == 300 + 120 + 400                # the linear contig counts as well
        # Upper case for the search, and followed by a copy of its start.
        assert circles[0].search == ("ACGTACGTAC" * 60)
        return {"ctg1": cox1_model(100, 200, "+"), "ctg2": cox1_model(100, 200, "-", name="ctg2")}
    monkeypatch.setattr(opening, "find_cox1", made_up_search)
    argv = write_inputs(tmp_path, contigs, circles=["ctg1", "ctg2"])
    assert opening.main(argv) == 0

    written = read_fasta(tmp_path / "out.fasta")
    assert [header for header, _sequence in written] == ["ctg1 circular=true", "piece", "ctg2"]
    assert written[0][1] == contigs[0][1][49:] + contigs[0][1][:49]
    assert written[1] == contigs[1]
    assert written[2][1] == opening.open_circle(contigs[2][1], 250, "-")
    rows = read_rows(tmp_path / "out.tsv")
    assert [row["contig"] for row in rows] == ["ctg1", "piece", "ctg2"]
    assert [row["opened"] for row in rows] == ["at_cox1", "as_it_was", "at_cox1"]
    assert [row["direction"] for row in rows] == ["same", "same", "reversed"]
    notes = capsys.readouterr().out
    assert "NOTE open_mitochondrion_at_cox1 SAM1: contig ctg1 opened 50 bases before cox1" in notes
    assert "position 50 of contigs_mitochondrial_cut.fasta is now position 1" in notes


def test_the_new_assembly_is_a_circle_whatever_the_cut_says(tmp_path, monkeypatch):
    monkeypatch.setattr(opening, "find_cox1", lambda *_arguments: {"ctg1": cox1_model(100, 200)})
    argv = write_inputs(tmp_path, [("ctg1", random_dna(300, 8))], circles=[], choice="reassembly")
    assert opening.main(argv) == 0
    assert read_rows(tmp_path / "out.tsv")[0]["opened"] == "at_cox1"
    argv = write_inputs(tmp_path, [("ctg1", random_dna(300, 8))], circles=[], choice="cut")
    assert opening.main(argv) == 0
    assert read_rows(tmp_path / "out.tsv")[0]["opened"] == "as_it_was"


@pytest.mark.parametrize("problem, words", [
    (FileNotFoundError(2, "No such file or directory", "miniprot"), "miniprot could not be started"),
    (PermissionError(13, "Permission denied", "miniprot"), "miniprot could not be started"),
    (subprocess.CalledProcessError(7, ["miniprot"]), "miniprot failed (exit status 7"),
])
def test_a_failing_miniprot_leaves_the_contigs_as_they_are(tmp_path, capsys, monkeypatch, problem, words):
    def failing_search(*_arguments):
        raise problem
    monkeypatch.setattr(opening, "find_cox1", failing_search)
    contigs = [("ctg1", random_dna(300, 9))]
    argv = write_inputs(tmp_path, contigs, circles=["ctg1"])
    assert opening.main(argv) == 0
    assert read_fasta(tmp_path / "out.fasta") == contigs
    row = read_rows(tmp_path / "out.tsv")[0]
    assert (row["opened"], row["first_base"]) == ("as_it_was", "1")
    assert "the search for cox1 failed" in row["note"]
    printed = capsys.readouterr().out
    assert "[FunFlux] WARNING open_mitochondrion_at_cox1 SAM1: " + words in printed
    assert "NOTE" not in printed


def test_an_unreadable_earlier_table_is_an_error(tmp_path, capsys):
    argv = write_inputs(tmp_path, [("ctg1", random_dna(300, 10))], circles=["ctg1"])
    (tmp_path / "copies.tsv").write_text("contig\tflags\nctg1\t\n")
    assert opening.main(argv) == 1
    assert "[FunFlux] ERROR open_mitochondrion_at_cox1 SAM1:" in capsys.readouterr().out
    # The last row is cut short, as in a table written while the disk was full.
    (tmp_path / "copies.tsv").write_text("contig\tcircle\tflags\nctg1\tclosed_by")
    assert opening.main(argv) == 1
    assert "copies.tsv: line 2 is cut short" in capsys.readouterr().out


def test_a_contig_name_that_occurs_twice_is_an_error(tmp_path, capsys):
    """Otherwise only the last of the two contigs would be written."""
    argv = write_inputs(tmp_path, [("ctg1", random_dna(300, 14)), ("ctg1", random_dna(200, 15))], circles=["ctg1"])
    assert opening.main(argv) == 1
    assert "[FunFlux] ERROR open_mitochondrion_at_cox1 SAM1:" in capsys.readouterr().out
    assert not (tmp_path / "out.fasta").exists()


@pytest.mark.parametrize("genome_length, longest", [(99999, "5000"), (100000, "15000")])
def test_the_search_for_cox1_takes_the_longest_intron_from_the_length_of_all_contigs(tmp_path, monkeypatch, genome_length, longest):
    """As in the annotation, so that both find cox1 at the same place. miniprot itself is not run."""
    commands = []
    monkeypatch.setattr(opening.subprocess, "run", lambda command, **_options: commands.append(command))
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">cox1|NC_000001|x\nMKKLLV\n")
    contig = opening.mito_annotation.Contig(name="ctg1", sequence="A" * 60, circular=True, topology_reason="test")
    contig.search = "A" * 120
    assert opening.find_cox1([contig], genome_length, gm.GeneticCode(4), str(proteins), 1) == {}
    assert commands[0][commands[0].index("-G") + 1] == longest


def made_up_genome():
    """(protein, gene, genome): a circular genome with a gene for a made-up protein of 400 amino
    acids, in two exons with an intron between them; the gene comes first in the genome."""
    generator = random.Random(11)
    protein = "M" + "".join(generator.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(399))
    codon = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTC", "G": "GGT", "H": "CAT", "I": "ATT",
             "K": "AAA", "L": "TTA", "M": "ATG", "N": "AAT", "P": "CCA", "Q": "CAA", "R": "CGT", "S": "TCA",
             "T": "ACA", "V": "GTA", "W": "TGA", "Y": "TAT"}          # code 4: TGA is tryptophan
    coding = "".join(codon[amino_acid] for amino_acid in protein) + "TAA"
    # A group I intron: the exon before it ends with T, the intron ends with G.
    cut = coding.index("T", 600) + 1
    gene = coding[:cut] + random_dna(900, 12) + "G" + coding[cut:]
    return protein, gene, gene + random_dna(9000, 13)


@pytest.mark.skipif(shutil.which("miniprot") is None, reason="miniprot is not installed")
def test_two_versions_of_a_genome_are_each_opened_as_they_are_alone(tmp_path):
    """The second circle is the same genome with one base missing in the second exon of the gene,
    so its match is a little worse. miniprot lists only matches nearly as good as the best one
    of a run, so in one run over both circles the second would keep a poor match or none."""
    protein, gene, genome = made_up_genome()
    lost = len(gene) - 300
    version = genome[:lost] + genome[lost + 1:]
    turned = [("ctg1", genome[4000:] + genome[:4000]), ("ctg2", version[7000:] + version[:7000])]
    proteins = f">cox1|NC_000001|x\n{protein}\n"
    argv = write_inputs(tmp_path / "both", turned, circles=["ctg1", "ctg2"], proteins=proteins)
    assert opening.main(argv) == 0
    assert [row["opened"] for row in read_rows(tmp_path / "both" / "out.tsv")] == ["at_cox1", "at_cox1"]
    together = read_fasta(tmp_path / "both" / "out.fasta")
    argv = write_inputs(tmp_path / "alone", turned[1:], circles=["ctg2"], proteins=proteins)
    assert opening.main(argv) == 0
    assert read_fasta(tmp_path / "alone" / "out.fasta") == together[1:]
    assert together[0][1].index(gene[:600]) == together[1][1].index(gene[:600]) == 50


@pytest.mark.skipif(shutil.which("miniprot") is None, reason="miniprot is not installed")
def test_the_real_miniprot_opens_one_circle_always_at_the_same_place(tmp_path):
    """Whatever base the circle begins with, and on whichever strand, the script must write the
    same file: that is what makes samples comparable.

    The reference protein lacks the first 12 amino acids, so the alignment begins 36 bases into
    the gene, and its start codon has to be looked for before it. Three of the circles begin
    within these 36 bases: the start codon then stands at the end of the file."""
    protein, gene, genome = made_up_genome()

    results = set()
    for number, (start, strand) in enumerate([(0, "+"), (1, "+"), (10, "+"), (30, "+"), (40, "+"), (700, "+"),
                                              (5000, "-"), (len(gene) - 5, "-"), (len(genome) - 20, "+"),
                                              (len(genome) - 60, "-")]):
        turned = genome[start:] + genome[:start]
        if strand == "-":
            turned = gm.reverse_complement(turned)
        folder = tmp_path / f"opening_{number}"
        argv = write_inputs(folder, [("ctg1", turned)], circles=["ctg1"],
                            proteins=f">cox1|NC_000001|x\n{protein[12:]}\n>cob|NC_000001|x\nMKKLLV\n")
        assert opening.main(argv) == 0
        assert read_rows(folder / "out.tsv")[0]["opened"] == "at_cox1"
        results.add((folder / "out.fasta").read_text())
    assert len(results) == 1
    written = "".join(results.pop().splitlines()[1:])
    assert written.index(gene) == 50

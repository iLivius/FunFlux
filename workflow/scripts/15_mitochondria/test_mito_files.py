"""Tests for mito_files.py, which writes the mitochondrial genes as GenBank, GFF3 and FASTA.

The tests make up a small contig, put a gene with a known coding sequence on it, write the
files and read them back. No tool is needed, only Biopython; without it the tests are skipped.
They are grouped like the script:

  1. the protein       what counts as a gene that cannot be translated
  2. one gene, all     a split gene on either strand, also across position 1 of a circle:
     four files        the GenBank and GFF3 files must give back its coding sequence, and
                       all files the same protein
  3. GenBank           ends that are not known, genes without a protein, introns, contig
                       names, several contigs, no contig
  4. GFF3              the lines of each kind of gene, ends that are not known, signs with a
                       meaning of their own, no contig
  5. FASTA             the header line, the order, genes without a protein

Why these tests matter: a file with a wrong position or a wrong order of exons opens without
any message, and the protein read from it is simply wrong. Nobody would notice by eye.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import os
import random
import sys
import warnings
from types import SimpleNamespace
from urllib.parse import unquote

import pytest

# Biopython writes the GenBank file; without it the script cannot be imported.
pytest.importorskip("Bio")

from Bio import SeqIO  # noqa: E402  (has to come after the check above)

# Make "import mito_files" find the script that sits next to this test file, whichever
# folder pytest is started from.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mito_files as files  # noqa: E402
import mito_gene_models as gm  # noqa: E402

CODE = gm.GeneticCode(4)          # the code of most fungi: TGA is tryptophan


# =============================================================================
# Helpers
# =============================================================================

def make_coding(codons, seed=1):
    """A coding sequence: ATG, then codons drawn at random (no stop codon among them, but
    TGA, which only the right genetic code reads as an amino acid), then TAA."""
    draw = random.Random(seed)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in CODE.stops]
    return "ATG" + "TGA" + "".join(draw.choice(sense) for _ in range(codons - 3)) + "TAA"


def contig_with(coding, pieces, strand, length=1000, circular=False, name="ctg1"):
    """A contig of random bases that holds a coding sequence at the given pieces. Positions
    past the contig's end are written at its start, as on a circle."""
    draw = random.Random(7)
    bases = [draw.choice("ACGT") for _ in range(length)]
    on_plus = coding if strand == "+" else gm.reverse_complement(coding)
    positions = [position for start, end in pieces for position in range(start, end + 1)]
    assert len(positions) == len(on_plus)
    for position, base in zip(positions, on_plus):
        bases[(position - 1) % length] = base
    return SimpleNamespace(name=name, sequence="".join(bases), length=length, circular=circular)


def gene(pieces, strand="+", coding="", kind="protein gene", name="cox1", length=1000, contig="ctg1", **more):
    """A Feature; its protein is worked out from the coding sequence, as the script does."""
    values = {"gene_id": f"mito_{name}", "product": "cytochrome c oxidase subunit 1", "tool": "miniprot"}
    values.update(more)
    protein = files.protein_of(coding, CODE) if coding else ""
    return files.Feature(kind=kind, gene=name, contig=contig, contig_length=length,
                         strand=strand, pieces=pieces, coding=coding, protein=protein, **values)


def write_all(folder, contigs, features, incomplete=False, species="Botrytis cinerea"):
    """Write the four files into a folder and give back their paths by name."""
    paths = SimpleNamespace(
        sample="S1", species=species, genbank=str(folder / "S1_mito.gbk"), gff3=str(folder / "S1_mito.gff3"),
        proteins_fasta=str(folder / "S1_mito_proteins.faa"), cds_fasta=str(folder / "S1_mito_cds.fna"))
    files.write_files(paths, contigs, features, CODE.number, incomplete)
    return paths


def text_of(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def entries(paths, entry_type):
    """The one record of the GenBank file, and its entries of one type."""
    record = SeqIO.read(paths.genbank, "genbank")
    return record, [entry for entry in record.features if entry.type == entry_type]


def gff3_rows(paths):
    """The lines of the GFF3 file as dictionaries, with the attributes decoded."""
    rows = []
    for line in text_of(paths.gff3).splitlines():
        if line.startswith("#"):
            continue
        columns = line.split("\t")
        assert len(columns) == 9
        attributes = {}
        for pair in columns[8].split(";"):
            key, values = pair.split("=", 1)
            attributes[key] = [unquote(value) for value in values.split(",")]
        rows.append({"contig": columns[0], "tool": columns[1], "type": columns[2], "start": int(columns[3]),
                     "end": int(columns[4]), "strand": columns[6], "phase": columns[7], **attributes})
    return rows


def coding_from_gff3(rows, contig):
    """The coding sequence as a reader of the GFF3 file puts it together: the CDS lines in
    file order, positions past the contig's end counted on from its start. Checks each phase."""
    coding = ""
    for row in rows:
        if row["type"] != "CDS":
            continue
        assert row["phase"] in ("0", "1", "2") and (len(coding) + int(row["phase"])) % 3 == 0
        bases = "".join(contig.sequence[(position - 1) % contig.length]
                        for position in range(row["start"], row["end"] + 1))
        coding += bases if row["strand"] == "+" else gm.reverse_complement(bases)
    return coding


# =============================================================================
# 1. The protein
# =============================================================================

@pytest.mark.parametrize("coding, protein", [
    ("ATGTGATAA", "MW"),          # the stop codon at the end is left out
    ("ATGTGA", "MW"),             # no stop codon at the end: still a protein
    ("TTGTGATAA", "LW"),          # the first codon is read like any other
    ("ATGTAATGATAA", ""),         # a stop codon inside
    ("ATGTGAATAA", ""),           # not a whole number of codons
])
def test_which_genes_get_a_protein(coding, protein):
    assert files.protein_of(coding, CODE) == protein


# =============================================================================
# 2. One gene in all four files
# =============================================================================
# The coding sequence has 51 codons, 153 bases. In all four cases the exon read first ends
# inside a codon, so the phases are tested as well. "Across position 1": the contig has 1000
# bases, and the exon 901-1049 runs from 901 to its end and on to base 49.

SPLIT = [(101, 200), (301, 353)]
ACROSS = [(901, 1049), (1101, 1104)]


@pytest.mark.parametrize("pieces, strand, circular, in_genbank, in_header", [
    (SPLIT, "+", False, "join(101..200,301..353)", "101-200,301-353"),
    (SPLIT, "-", False, "complement(join(101..200,301..353))", "101-200,301-353"),
    (ACROSS, "+", True, "join(901..1000,1..49,101..104)", "901-1000,1-49,101-104"),
    (ACROSS, "-", True, "complement(join(901..1000,1..49,101..104))", "901-1000,1-49,101-104"),
])
def test_a_split_gene_is_the_same_in_all_files(tmp_path, pieces, strand, circular, in_genbank, in_header):
    coding = make_coding(51)
    contig = contig_with(coding, pieces, strand, circular=circular)
    feature = gene(pieces, strand, coding, notes=["one", "two"])
    paths = write_all(tmp_path, [contig], [feature])

    # GenBank: the place as written, and the coding sequence and protein a reader gets. The
    # locus_tag ties the CDS to its gene.
    assert f"     CDS             {in_genbank}\n" in text_of(paths.genbank)
    record, (cds,) = entries(paths, "CDS")
    assert str(record.seq) == contig.sequence
    assert str(cds.extract(record.seq)) == coding
    assert [entry.type for entry in record.features] == ["source", "gene", "CDS"]
    assert record.features[1].qualifiers == {"gene": ["cox1"], "locus_tag": ["mito_cox1"]}
    assert cds.qualifiers == {
        "gene": ["cox1"], "locus_tag": ["mito_cox1"], "codon_start": ["1"], "transl_table": ["4"],
        "product": ["cytochrome c oxidase subunit 1"], "note": ["one; two"], "translation": [feature.protein]}
    assert len(feature.protein) == 50 and feature.protein.startswith("MW")

    # GFF3: the positions count on past the contig's end, and the CDS lines give the same bases.
    rows = gff3_rows(paths)
    (gene_row,) = [row for row in rows if row["type"] == "gene"]
    assert (gene_row["start"], gene_row["end"]) == (pieces[0][0], pieces[-1][1])
    in_reading_order = pieces if strand == "+" else pieces[::-1]
    assert [(row["start"], row["end"]) for row in rows if row["type"] == "CDS"] == in_reading_order
    assert coding_from_gff3(rows, contig) == coding

    # FASTA. SeqIO.read() stops with an error unless the file holds exactly one record.
    cds_record = SeqIO.read(paths.cds_fasta, "fasta")
    protein_record = SeqIO.read(paths.proteins_fasta, "fasta")
    assert str(cds_record.seq) == coding and str(protein_record.seq) == feature.protein
    assert cds_record.description.endswith(f"[strand={strand}] [exons={in_header}] [transl_table=4]")
    assert cds_record.description == protein_record.description


# =============================================================================
# 3. GenBank
# =============================================================================

@pytest.mark.parametrize("strand, start_known, end_known, gene_place, cds_place", [
    ("+", False, True, "<101..353", "join(<101..200,301..353)"),
    ("+", True, False, "101..>353", "join(101..200,301..>353)"),
    # On the - strand, the gene starts at its highest position.
    ("-", False, True, "complement(101..>353)", "complement(join(101..200,301..>353))"),
    ("-", True, False, "complement(<101..353)", "complement(join(<101..200,301..353))"),
])
def test_an_end_that_is_not_known_is_marked_in_genbank(tmp_path, strand, start_known, end_known, gene_place, cds_place):
    coding = make_coding(51)
    feature = gene(SPLIT, strand, coding, start_known=start_known, end_known=end_known)
    text = text_of(write_all(tmp_path, [contig_with(coding, SPLIT, strand)], [feature]).genbank)
    assert f"     gene            {gene_place}\n" in text
    assert f"     CDS             {cds_place}\n" in text


def test_only_the_outer_ends_of_a_gene_across_position_1_are_marked(tmp_path):
    coding = make_coding(51)
    feature = gene(ACROSS, "+", coding, start_known=False, end_known=False)
    text = text_of(write_all(tmp_path, [contig_with(coding, ACROSS, "+", circular=True)], [feature]).genbank)
    assert "     gene            join(<901..1000,1..>104)\n" in text
    assert "     CDS             join(<901..1000,1..49,101..>104)\n" in text


def test_a_gene_without_a_protein_is_marked_pseudo(tmp_path):
    coding = "ATGTAA" + make_coding(49)[3:]                    # a stop codon right after the start
    coding = coding + "TAA" * ((153 - len(coding)) // 3)
    feature = gene(SPLIT, "+", coding, notes=["stop codon inside the gene"])
    paths = write_all(tmp_path, [contig_with(coding, SPLIT, "+")], [feature])
    for entry_type in ("gene", "CDS"):
        _record, (entry,) = entries(paths, entry_type)
        assert entry.qualifiers["pseudo"] == [""]          # /pseudo has no value
    assert "translation" not in entry.qualifiers and "product" not in entry.qualifiers
    assert entry.qualifiers["note"] == ["cytochrome c oxidase subunit 1; stop codon inside the gene"]
    assert [row["pseudo"] for row in gff3_rows(paths) if row["type"] in ("gene", "CDS")] == [["true"]] * 3
    assert "[pseudo=true]" in text_of(paths.cds_fasta) and text_of(paths.proteins_fasta) == ""


def test_an_intron_is_one_entry_with_its_number_and_notes(tmp_path):
    intron = gene([(201, 300)], kind="intron", intron_number=2, intron_group="group I",
                  notes=["group I", "after codon 33 (+1)"])
    contig = contig_with(make_coding(51), SPLIT, "+")
    _record, (entry,) = entries(write_all(tmp_path, [contig], [intron]), "intron")
    assert (int(entry.location.start) + 1, int(entry.location.end)) == (201, 300)
    assert entry.qualifiers == {"gene": ["cox1"], "locus_tag": ["mito_cox1"], "number": ["2"],
                                "note": ["group I; after codon 33 (+1)"]}


@pytest.mark.parametrize("name", [
    "NODE_12_length_45678_cov_107.068531",       # read as a version number, it would lose the 0
    "tig|1:1-1900",
    "a_contig_name_much_longer_than_the_sixteen_letters_of_old",
])
def test_a_contig_keeps_its_name_without_a_warning(tmp_path, name):
    contig = contig_with(make_coding(51), SPLIT, "+", name=name)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        paths = write_all(tmp_path, [contig], [])
    assert next(SeqIO.parse(paths.genbank, "genbank")).id == name
    assert gff3_rows(paths)[0]["contig"] == name


def test_each_contig_is_a_record_with_its_own_genes(tmp_path):
    coding = make_coding(51)
    circle = contig_with(coding, SPLIT, "+", circular=True, name="ctg1")
    line = contig_with(coding, SPLIT, "-", length=900, name="ctg2")
    features = [gene(SPLIT, "+", coding), gene(SPLIT, "-", coding, name="cob", contig="ctg2", length=900)]
    paths = write_all(tmp_path, [circle, line], features, species="Botrytis_cinerea")
    records = list(SeqIO.parse(paths.genbank, "genbank"))
    assert [(record.name, record.id) for record in records] == [("ctg1", "ctg1"), ("ctg2", "ctg2")]
    top = records[0].annotations
    assert (top["data_file_division"], top["source"], top["organism"]) == (
        "PLN", "mitochondrion Botrytis cinerea", "Botrytis cinerea")
    assert top["date"] != "01-JAN-1980"                # what Biopython writes when it gets no date
    assert [record.annotations["topology"] for record in records] == ["circular", "linear"]
    assert [[entry.qualifiers["gene"][0] for entry in record.features if entry.type == "CDS"]
            for record in records] == [["cox1"], ["cob"]]
    # The first entry of a record says what the sequence is. An underscore in the species name
    # of the annotation table is read as a space.
    assert records[0].features[0].qualifiers == {
        "organism": ["Botrytis cinerea"], "organelle": ["mitochondrion"], "mol_type": ["genomic DNA"], "strain": ["S1"]}
    assert "##sequence-region ctg1 1 1000\n##sequence-region ctg2 1 900\n" in text_of(paths.gff3)
    regions = [row for row in gff3_rows(paths) if row["type"] == "region"]
    assert [(row["end"], row.get("Is_circular")) for row in regions] == [(1000, ["true"]), (900, None)]
    assert [(row["contig"], row["gene"][0]) for row in gff3_rows(paths) if row["type"] == "gene"] == [
        ("ctg1", "cox1"), ("ctg2", "cob")]


def test_the_files_without_a_contig(tmp_path):
    paths = write_all(tmp_path, [], [])
    assert text_of(paths.genbank) == text_of(paths.proteins_fasta) == text_of(paths.cds_fasta) == ""
    assert text_of(paths.gff3) == ("##gff-version 3\n# No mitochondrial contig was set apart, so nothing was "
                                   "annotated (see the summary).\n")


@pytest.mark.parametrize("incomplete", [True, False])
def test_the_files_say_when_a_tool_failed(tmp_path, incomplete):
    paths = write_all(tmp_path, [contig_with(make_coding(51), SPLIT, "+")], [], incomplete=incomplete)
    for path in (paths.genbank, paths.gff3):
        assert "Automatic annotation by FunFlux: a draft" in text_of(path)
    assert ("INCOMPLETE" in text_of(paths.genbank)) == incomplete
    assert ("\n# INCOMPLETE" in text_of(paths.gff3)) == incomplete


# =============================================================================
# 4. GFF3
# =============================================================================

@pytest.mark.parametrize("strand, start_known, end_known, first_exon, last_exon", [
    ("+", False, True, {"start_range": [".", "101"]}, {}),
    ("+", True, False, {}, {"end_range": ["353", "."]}),
    ("-", False, True, {"end_range": ["353", "."]}, {}),       # its first exon is the one at 301-353
    ("-", True, False, {}, {"start_range": [".", "101"]}),
    ("+", True, True, {}, {}),
])
def test_an_end_that_is_not_known_is_marked_on_the_right_gff3_line(
        tmp_path, strand, start_known, end_known, first_exon, last_exon):
    coding = make_coding(51)
    feature = gene(SPLIT, strand, coding, start_known=start_known, end_known=end_known)
    rows = gff3_rows(write_all(tmp_path, [contig_with(coding, SPLIT, strand)], [feature]))

    def marks(row):
        return {key: row[key] for key in ("start_range", "end_range") if key in row}
    gene_row, first, last = rows[1:]
    assert (marks(first), marks(last)) == (first_exon, last_exon)
    assert marks(gene_row) == {**first_exon, **last_exon}
    partial = None if start_known and end_known else ["true"]
    assert [row.get("partial") for row in (gene_row, first, last)] == [partial] * 3


def test_the_whole_gff3_file(tmp_path):
    """One gene of each kind, with introns, line by line (the tabs shown as spaces). ID and
    Parent tie the lines of a gene together. The exons follow in reading order: on the -
    strand, the last one comes first. An intron has no Parent."""
    coding = make_coding(51)
    features = [
        gene(SPLIT, "+", coding),
        gene([(201, 300)], kind="intron", tool="FunFlux", intron_number=1, intron_group="group I",
             notes=["group I", "after codon 33 (+1)"]),
        gene([(401, 500), (601, 700)], "-", kind="rRNA gene", name="rnl", tool="cmsearch",
             product="large subunit ribosomal RNA"),
        gene([(501, 600)], "-", kind="intron", name="rnl", tool="FunFlux", intron_number=1, intron_group="group II"),
        gene([(801, 870)], kind="tRNA gene", name="trnW(uca)", gene_id="mito_tRNA1", tool="tRNAscan-SE",
             product="tRNA-Trp"),
        gene([(881, 990)], kind="intron", name="cob", tool="FunFlux", intron_number=3, intron_group="unknown"),
    ]
    paths = write_all(tmp_path, [contig_with(coding, SPLIT, "+")], features, species="Botrytis_cinerea")
    lines = text_of(paths.gff3).replace("\t", " ").splitlines()
    assert lines[:2] == ["##gff-version 3", "##sequence-region ctg1 1 1000"]
    assert lines[2].startswith("# Automatic annotation by FunFlux: a draft")
    of_cds = "ID=mito_cox1.cds;Parent=mito_cox1;gene=cox1;product=cytochrome c oxidase subunit 1;transl_table=4"
    assert lines[3:] == [
        "ctg1 FunFlux region 1 1000 . + . ID=ctg1;Name=ctg1;organism=Botrytis cinerea;genome=mitochondrion",
        "ctg1 miniprot gene 101 353 . + . ID=mito_cox1;Name=cox1;gene=cox1",
        f"ctg1 miniprot CDS 101 200 . + 0 {of_cds}",
        f"ctg1 miniprot CDS 301 353 . + 2 {of_cds}",
        "ctg1 FunFlux group_I_intron 201 300 . + . ID=mito_cox1.intron1;Name=cox1 intron 1;gene=cox1;number=1;"
        "Note=group I,after codon 33 (+1)",
        "ctg1 cmsearch gene 401 700 . - . ID=mito_rnl;Name=rnl;gene=rnl",
        "ctg1 cmsearch rRNA 401 700 . - . ID=mito_rnl.rna;Parent=mito_rnl;gene=rnl;product=large subunit ribosomal RNA",
        "ctg1 cmsearch exon 601 700 . - . ID=mito_rnl.exon1;Parent=mito_rnl.rna;gene=rnl",
        "ctg1 cmsearch exon 401 500 . - . ID=mito_rnl.exon2;Parent=mito_rnl.rna;gene=rnl",
        "ctg1 FunFlux group_II_intron 501 600 . - . ID=mito_rnl.intron1;Name=rnl intron 1;gene=rnl;number=1",
        "ctg1 tRNAscan-SE gene 801 870 . + . ID=mito_tRNA1;Name=trnW(uca);gene=trnW(uca)",
        "ctg1 tRNAscan-SE tRNA 801 870 . + . ID=mito_tRNA1.rna;Parent=mito_tRNA1;gene=trnW(uca);product=tRNA-Trp",
        "ctg1 tRNAscan-SE exon 801 870 . + . ID=mito_tRNA1.exon1;Parent=mito_tRNA1.rna;gene=trnW(uca)",
        "ctg1 FunFlux intron 881 990 . + . ID=mito_cob.intron3;Name=cob intron 3;gene=cob;number=3"]
    # Only cox1 has a coding sequence, so it is alone in the FASTA files.
    assert text_of(paths.cds_fasta).count(">") == text_of(paths.proteins_fasta).count(">") == 1
    # The rRNA gene in GenBank.
    _record, (rrna,) = entries(paths, "rRNA")
    assert len(rrna.location.parts) == 2
    assert rrna.qualifiers == {"gene": ["rnl"], "locus_tag": ["mito_rnl"], "product": ["large subunit ribosomal RNA"]}


def test_signs_with_a_meaning_in_gff3_are_written_as_numbers(tmp_path):
    coding = make_coding(51)
    notes = ["100 % sure; a=b & c", "one, two"]
    paths = write_all(tmp_path, [contig_with(coding, SPLIT, "+")], [gene(SPLIT, "+", coding, notes=notes)])
    assert "Note=100 %25 sure%3B a%3Db %26 c,one%2C two\n" in text_of(paths.gff3)
    (gene_row,) = [row for row in gff3_rows(paths) if row["type"] == "gene"]
    assert gene_row["Note"] == notes
    assert all("Note" not in row for row in gff3_rows(paths) if row["type"] == "CDS")


# =============================================================================
# 5. FASTA
# =============================================================================

def test_the_fasta_files_list_the_genes_then_the_orfs(tmp_path):
    coding = make_coding(51)
    orf = gene(SPLIT, "-", coding, kind="ORF", name="ORF1", product="LAGLIDADG endonuclease", start_known=False)
    cox1 = gene(SPLIT, "+", coding, end_known=False)
    cob = gene(SPLIT, "+", coding, name="cob", start_known=False, end_known=False)
    paths = write_all(tmp_path, [contig_with(coding, SPLIT, "+")], [orf, cox1, cob])
    lines = text_of(paths.cds_fasta).splitlines()
    headers = [line for line in lines if line.startswith(">")]
    assert headers == [
        ">S1_mito_cox1 cox1 [protein=cytochrome c oxidase subunit 1] [contig=ctg1] [strand=+] "
        "[exons=101-200,301-353] [transl_table=4] [partial=3']",
        ">S1_mito_cob cob [protein=cytochrome c oxidase subunit 1] [contig=ctg1] [strand=+] "
        "[exons=101-200,301-353] [transl_table=4] [partial=5',3']",
        ">S1_mito_ORF1 ORF1 [protein=LAGLIDADG endonuclease] [contig=ctg1] [strand=-] "
        "[exons=101-200,301-353] [transl_table=4] [partial=5']"]
    assert [line for line in text_of(paths.proteins_fasta).splitlines() if line.startswith(">")] == headers
    assert [len(line) for line in lines[1:3]] == [80, 73]

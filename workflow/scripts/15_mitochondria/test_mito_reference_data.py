"""Tests for mito_reference_data.py, which takes the reference proteins and the rRNA
models out of MITOS2's fungal reference data (refseq89f.tar.bz2).

Each test builds a tiny archive with the same layout as the real one
(refseq89f/featureProt/<gene>.fas, refseq89f/ncRNA/rrnS.cm and rrnL.cm), with a
protein or two per gene and two stand-in models that start like Infernal files. No
download, no database and no third-party package is needed (only pytest). The
tests cover:

  1. the normal case   every protein written once, named gene|record|species, the
                       stop "*" removed; the proteins that are not the gene of their
                       name left out; both models joined into one file; the NOTE line
                       counts the proteins and the genomes
  2. the names         a header without a species; a record name that repeats
  3. a broken archive  a gene file missing, a model that is not an Infernal model,
                       a file that is not a bzip2 tar archive: each gives one
                       "[FunFlux] ERROR" line and exit status 1

Why these tests matter: the protein names are how the annotation knows which gene
a miniprot alignment belongs to (the part before the first "|"), and two proteins
with the same name would be mixed up by miniprot. A silent change in the archive's
layout would leave the annotation without reference data.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import io
import os
import sys
import tarfile

import pytest

# Make "import mito_reference_data" find the script that sits next to this test
# file, whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import mito_reference_data as refdata  # noqa: E402  (has to come after the path line above)


# =============================================================================
# Helpers: a tiny archive in the layout of refseq89f
# =============================================================================

# Two stand-in covariance models: the real files start with "INFERNAL1/a" and name
# the model on a NAME line; the script reads nothing else of them.
RRNS_MODEL = "INFERNAL1/a [1.1 | October 2013]\nNAME     rrnS-bact\nCLEN     1531\n//\n"
RRNL_MODEL = "INFERNAL1/a [1.1 | October 2013]\nNAME     rrnL-bact\nCLEN     2921\n//\n"


def protein_files(extra=None):
    """{gene: FASTA text}: one protein per gene, from two genomes in turn, so that
    the 15 files hold 15 proteins of 2 genomes. extra adds records to a gene. The
    genes are named as in the archive, in lower case: nad4l, not nad4L."""
    files = {}
    for number, core_gene in enumerate(refdata.CORE_GENES):
        gene = core_gene.lower()
        accession = "NC_000001" if number % 2 == 0 else "NC_000002"
        species = "Botrytis cinerea" if number % 2 == 0 else "Fusarium graminearum"
        files[gene] = f">{accession}:{gene}-a-1-0-300 {species}\nMKLV\nAAG*\n"
    for gene, text in (extra or {}).items():
        files[gene] += text
    return files


def write_archive(path, proteins, models=None, leave_out=()):
    """Write a bzip2-compressed tar archive with the refseq89f layout."""
    if models is None:
        models = {"rrnS.cm": RRNS_MODEL, "rrnL.cm": RRNL_MODEL}
    members = {}
    for gene, text in proteins.items():
        members[f"refseq89f/featureProt/{gene}.fas"] = text
    for name, text in models.items():
        members[f"refseq89f/ncRNA/{name}"] = text
    with tarfile.open(path, "w:bz2") as archive:
        for name, text in members.items():
            if name in leave_out:
                continue
            data = text.encode("utf-8")
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))


def run(tmp_path, archive):
    """Run main() on an archive; give back (status, proteins path, models path)."""
    proteins = tmp_path / "out" / "proteins.faa"
    models = tmp_path / "out" / "rrna.cm"
    status = refdata.main(["--archive", str(archive), "--proteins", str(proteins),
                           "--rrna-models", str(models)])
    return status, proteins, models


def fasta_names(path):
    with open(path, encoding="utf-8") as handle:
        return [line[1:].strip() for line in handle if line.startswith(">")]


# =============================================================================
# 1. The normal case
# =============================================================================

def test_every_protein_is_written_with_its_gene_record_and_species(tmp_path, capsys):
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files())
    status, proteins, models = run(tmp_path, archive)
    assert status == 0
    names = fasta_names(proteins)
    assert len(names) == 15
    assert names[0] == "atp6|NC_000001:atp6-a-1-0-300|Botrytis_cinerea"
    # The gene is the part before the first "|", as the annotation reads it; the
    # archive's nad4l gets its usual name, nad4L.
    assert [name.split("|")[0] for name in names] == refdata.CORE_GENES
    assert "nad4L|NC_000002:nad4l-a-1-0-300|Fusarium_graminearum" in names
    # The stop "*" at the end is removed; the sequence lines are joined.
    with open(proteins, encoding="utf-8") as handle:
        sequences = [line.strip() for line in handle if not line.startswith(">")]
    assert set(sequences) == {"MKLVAAG"}
    # Both models, one after the other, in one file.
    with open(models, encoding="utf-8") as handle:
        text = handle.read()
    assert text == RRNS_MODEL + RRNL_MODEL
    note = capsys.readouterr().out
    assert "[FunFlux] NOTE mitochondrion_reference_data: 15 reference proteins of 15 genes from 2 " \
           "fungal mitochondrial genomes, and the rRNA models rrnS-bact and rrnL-bact" in note


def test_proteins_that_are_not_the_gene_of_their_name_are_left_out(tmp_path, capsys):
    """The archive's "cob" of Fusarium graminearum is the endonuclease of an intron of cob. It is
    left out by its record name; the other cob proteins stay."""
    wrong = "NC_009493:cob_0-1-55071-56339"
    assert wrong in refdata.NOT_THE_GENE
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files(extra={"cob": f">{wrong} Fusarium graminearum\nMKKK\n"}))
    status, proteins, _models = run(tmp_path, archive)
    assert status == 0
    names = fasta_names(proteins)
    assert len(names) == 15 and not any(wrong in name for name in names)
    assert "cob" in {name.split("|")[0] for name in names}
    assert "Proteins left out because they are not the gene whose name they carry: 1." in capsys.readouterr().out


def test_the_other_genes_of_the_archive_are_left_out(tmp_path):
    """The archive also holds proteins of genes FunFlux does not look for (homing
    endonucleases, plasmid polymerases): they stay out of the protein file."""
    archive = tmp_path / "refseq89f.tar.bz2"
    proteins = protein_files()
    proteins["lagli"] = ">NC_000001:lagli-a-1-0-900 Botrytis cinerea\nMKKK\n"
    write_archive(archive, proteins)
    status, proteins_path, _models = run(tmp_path, archive)
    assert status == 0
    assert not any(name.startswith("lagli") for name in fasta_names(proteins_path))


def test_a_model_file_without_a_final_newline_is_still_followed_by_the_next(tmp_path):
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files(), models={"rrnS.cm": RRNS_MODEL.rstrip("\n"),
                                                    "rrnL.cm": RRNL_MODEL})
    status, _proteins, models = run(tmp_path, archive)
    assert status == 0
    with open(models, encoding="utf-8") as handle:
        assert handle.read() == RRNS_MODEL + RRNL_MODEL


# =============================================================================
# 2. The names
# =============================================================================

def test_a_header_without_a_species_gets_unknown_species(tmp_path):
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files(extra={"cox1": ">NC_000003:cox1-a-1-0-1600\nMFIN\n"}))
    status, proteins, _models = run(tmp_path, archive)
    assert status == 0
    assert "cox1|NC_000003:cox1-a-1-0-1600|unknown_species" in fasta_names(proteins)


def test_a_repeated_record_name_gets_a_number(tmp_path):
    """Two records with the same name would be one protein to miniprot; the
    second gets _2, so both stay apart."""
    archive = tmp_path / "refseq89f.tar.bz2"
    repeat = ">NC_000001:cox1-a-1-0-300 Botrytis cinerea\nMFIN\n"
    write_archive(archive, protein_files(extra={"cox1": repeat}))
    status, proteins, _models = run(tmp_path, archive)
    assert status == 0
    names = fasta_names(proteins)
    assert "cox1|NC_000001:cox1-a-1-0-300|Botrytis_cinerea" in names
    assert "cox1|NC_000001:cox1-a-1-0-300|Botrytis_cinerea_2" in names
    assert len(names) == len(set(names)) == 16


# =============================================================================
# 3. A broken archive
# =============================================================================

def test_a_missing_gene_file_stops_the_job(tmp_path, capsys):
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files(), leave_out=("refseq89f/featureProt/rps3.fas",))
    status, _proteins, _models = run(tmp_path, archive)
    assert status == 1
    out = capsys.readouterr().out
    assert "[FunFlux] ERROR mitochondrion_reference_data: the archive has no file " \
           "refseq89f/featureProt/rps3.fas" in out


def test_a_gene_file_without_proteins_stops_the_job(tmp_path, capsys):
    archive = tmp_path / "refseq89f.tar.bz2"
    proteins = protein_files()
    proteins["nad3"] = ""
    write_archive(archive, proteins)
    status, _proteins, _models = run(tmp_path, archive)
    assert status == 1
    assert "the archive holds no nad3 protein" in capsys.readouterr().out


def test_a_model_that_is_not_an_infernal_model_stops_the_job(tmp_path, capsys):
    archive = tmp_path / "refseq89f.tar.bz2"
    write_archive(archive, protein_files(), models={"rrnS.cm": RRNS_MODEL, "rrnL.cm": "HMMER3/f\n"})
    status, _proteins, _models = run(tmp_path, archive)
    assert status == 1
    assert "refseq89f/ncRNA/rrnL.cm in the archive is not an Infernal model" in capsys.readouterr().out


def test_a_file_that_is_not_a_bzip2_archive_stops_the_job(tmp_path, capsys):
    archive = tmp_path / "refseq89f.tar.bz2"
    archive.write_text("<html>Not found</html>\n", encoding="utf-8")
    status, _proteins, _models = run(tmp_path, archive)
    assert status == 1
    assert capsys.readouterr().out.startswith("[FunFlux] ERROR mitochondrion_reference_data: ")


@pytest.mark.parametrize("header, expected", [
    ("NC_037773:cox1-a-1-0-8277 Russula compacta", "cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta"),
    ("NC_001224:cob-a-1-0-1158 Saccharomyces cerevisiae S288C",
     "cob|NC_001224:cob-a-1-0-1158|Saccharomyces_cerevisiae_S288C"),
])
def test_protein_name(header, expected):
    gene = expected.split("|")[0]
    assert refdata.protein_name(gene, header) == expected

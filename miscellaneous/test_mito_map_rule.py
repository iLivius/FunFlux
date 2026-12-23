"""Rule draw_mitochondrion_map must draw the right kind of map, or say why there is none.

What this test protects
-----------------------
The rule (workflow/rules/shared/15_mitochondria.smk) is a piece of shell that reads two files
of the mitochondrial annotation, decides how to draw the genome, and runs gbdraw. It relies on
details of these files: in the GenBank file, the LOCUS line of each contig with the word
"circular" and, when something was not searched for, the word INCOMPLETE; in the genes table,
the column with the start of cox1 and the status of a weak match. If the annotation scripts
changed one of them, the rule would still draw a map, but a wrong one (a genome in pieces as
one circle, for example), without any message.

So this test writes the two files with the annotation's own functions, runs the rule's shell on
them, and checks what comes out:
  * one closed circle is drawn as a circle that starts with cox1, or with position 1 when there
    is no cox1;
  * a linear contig, or several contigs, are drawn as rows, with the species and the sample as
    the title;
  * with no contig, with an incomplete annotation, or when gbdraw fails, the picture is one
    sentence that says why, the job does not fail, and in the last two cases the console gets a
    WARNING;
  * every gene the annotation can report has a colour in the table shipped with FunFlux.

A stand-in takes the place of gbdraw: it writes down the options it gets and draws an empty
picture. So these tests need bash, grep, sed and awk, which every Linux computer has, and
Biopython, which writes the GenBank file (they are skipped without it). Two more tests run the
real gbdraw, and are skipped where gbdraw is not on the PATH.

Run with:  python -m pytest miscellaneous -q
"""

import ast
import os
import re
import shlex
import shutil
import string
import subprocess
import sys
from types import SimpleNamespace

import pytest

pytest.importorskip("Bio")

# The rule reader of the Python-environment test, which reads a rule file as plain text.
from test_python_environments import REPO_ROOT, RULES_DIR, read_rules  # noqa: E402

sys.path.insert(0, os.path.join(REPO_ROOT, "workflow", "scripts", "15_mitochondria"))
import mito_annotation as anno  # noqa: E402
import mito_files as files  # noqa: E402
import mito_gene_models as gm  # noqa: E402

CODE = gm.GeneticCode(4)          # the code of most fungi

# The two tables shipped with FunFlux that the rule hands to gbdraw.
COLOURS = os.path.join(REPO_ROOT, "workflow", "data", "mitochondrion", "map_colours.tsv")
NAMES = os.path.join(REPO_ROOT, "workflow", "data", "mitochondrion", "map_names.tsv")

# The white sheet that the rule puts under every picture.
WHITE_SHEET = '<rect width="100%" height="100%" fill="white"/>'

# The stand-in for gbdraw. It writes its options to the file OPTIONS, one per line, then the
# folder it was started in, and an empty picture to the place that --output names, to which it
# adds .svg, as gbdraw does. When FAILS is set, it stops with an error instead.
STAND_IN = """#!/usr/bin/env bash
printf '%s\\n' "$@" "started in" "$PWD" > "$OPTIONS"
if [ -n "${FAILS:-}" ]; then
    echo "the stand-in fails" >&2
    exit 1
fi
while [ "$1" != "--output" ]; do shift; done
echo '<svg width="10" height="10"></svg>' > "$2.svg"
"""

needs_gbdraw = pytest.mark.skipif(shutil.which("gbdraw") is None,
                                  reason="needs gbdraw (envs/gbdraw.yaml) on the PATH")


# =============================================================================
# Helpers
# =============================================================================

class FillAsSnakemake(string.Formatter):
    """Fills the names in curly brackets of a shell command, such as {input.genbank:q}, as
    Snakemake does: ":q" puts quotes around a value where the shell needs them."""

    def format_field(self, value, spec):
        if spec == "q":
            return shlex.quote(str(value))
        return super().format_field(value, spec)


def shell_of_the_rule():
    """The shell command of rule draw_mitochondrion_map, read from the rule file: the text
    between its triple quotes."""
    rules = dict(read_rules(os.path.join(RULES_DIR, "shared", "15_mitochondria.smk")))
    text = "\n".join(rules["draw_mitochondrion_map"])
    quoted = text[text.index('"""'):text.rindex('"""') + 3]
    return ast.literal_eval(quoted)


def contig(name="ctg1", circular=True):
    """A made-up contig of 1,200 bases."""
    sequence = "ACGT" * 300
    return anno.Contig(name=name, sequence=sequence, circular=circular, topology_reason="made up",
                       search=sequence)


def write_genes_table(path, contigs, cox1_identity):
    """The genes table, as the annotation writes it, with a cox1 at 301 to 900 of the first
    contig. cox1_identity is the share of its amino acids that equal the reference (a low one
    makes it a weak match); with None, no cox1 was found, and the table says so."""
    models = {}
    if cox1_identity is not None:
        first = contigs[0]
        models["cox1"] = gm.GeneModel(gene="cox1", contig=first.name, strand="+", exons=[(301, 900)],
                                      reference="cox1|NC_000001:cox1-a|Testus_primus",
                                      identity=cox1_identity, reference_from=1, reference_to=200,
                                      reference_length=200)
        gm.finish_models(models, {first.name: first.search}, {first.name: first.length},
                         {first.name: first.circular}, CODE)
    rows = anno.gene_rows(models, {one.name: one for one in contigs}, CODE)
    anno.write_table(path, anno.GENES_COLUMNS, rows)


def draw(folder, contigs, cox1_identity=0.9, incomplete=False, gbdraw_fails=False, real_gbdraw=False):
    """Write the two input files, run the shell of the rule, and give back the picture, the
    options gbdraw got (None when it was not started), and the text on the console. The job
    must end normally in every case."""
    folder = str(folder)
    os.makedirs(folder, exist_ok=True)
    genbank, genes = folder + "/SAM1_mito.gbk", folder + "/SAM1_mito_genes.tsv"
    paths = SimpleNamespace(species="Testus_primus", sample="SAM1", genbank=genbank,
                            gff3=folder + "/x.gff3", proteins_fasta=folder + "/x.faa",
                            cds_fasta=folder + "/x.fna")
    cox1 = files.Feature(kind="protein gene", gene="cox1", gene_id="mito_cox1", contig="ctg1",
                         contig_length=1200, strand="+", pieces=[(301, 900)], tool="miniprot",
                         product="cytochrome c oxidase subunit 1", coding="ATG" * 200, protein="M" * 200)
    files.write_files(paths, contigs, [cox1], code_number=4, incomplete=incomplete)
    write_genes_table(genes, contigs, cox1_identity)

    # The rule's names for its files, as Snakemake would fill them in.
    picture_path = folder + "/SAM1_mito_map.svg"
    command = FillAsSnakemake().format(
        shell_of_the_rule(),
        input=SimpleNamespace(genbank=genbank, genes=genes, colours=COLOURS, names=NAMES),
        output=picture_path, log=folder + "/map.log", wildcards=SimpleNamespace(sample="SAM1"))

    options_file = folder + "/options.txt"
    environment = dict(os.environ, OPTIONS=options_file, FAILS="yes" if gbdraw_fails else "")
    if not real_gbdraw:
        # The stand-in goes to a folder of its own, which the shell searches first.
        os.makedirs(folder + "/bin", exist_ok=True)
        with open(folder + "/bin/gbdraw", "w", encoding="utf-8") as handle:
            handle.write(STAND_IN)
        os.chmod(folder + "/bin/gbdraw", 0o755)
        environment["PATH"] = folder + "/bin:" + environment["PATH"]
    result = subprocess.run(["bash", "-c", command], capture_output=True, text=True, env=environment)
    assert result.returncode == 0, result.stderr

    with open(picture_path, encoding="utf-8") as handle:
        picture = handle.read()
    options = None
    if os.path.exists(options_file):
        with open(options_file, encoding="utf-8") as handle:
            options = handle.read().splitlines()
    return picture, options, result.stdout + result.stderr


def value_of(options, name):
    """The value that follows an option."""
    return options[options.index(name) + 1]


# =============================================================================
# What is drawn
# =============================================================================

def test_one_closed_circle_is_drawn_as_a_circle_that_starts_with_cox1(tmp_path):
    """The start is the one of the genes table. The picture gets its white sheet, right after
    its <svg ...> tag, no other picture is left in the folder, and nothing goes to the console.
    gbdraw runs in the sample's folder: every sample has the same plain name for its drawing, so
    two samples drawn at the same time in one folder would get each other's map."""
    picture, options, console = draw(tmp_path, [contig()])
    assert options[0] == "circular" and "--separate_strands" in options
    assert value_of(options, "--display_start_coordinate") == "301"
    assert value_of(options, "--table") == COLOURS and value_of(options, "--qualifier_priority") == NAMES
    assert picture.startswith('<svg width="10" height="10">' + WHITE_SHEET)
    assert [path.name for path in tmp_path.glob("*.svg")] == ["SAM1_mito_map.svg"]
    assert value_of(options, "started in") == str(tmp_path)
    assert console == ""


@pytest.mark.parametrize("cox1_identity", [None, 0.1])
def test_a_circle_without_cox1_starts_with_position_1(tmp_path, cox1_identity):
    """No cox1 was found, or only a weak match (10 % of the amino acids equal), which is probably
    not the gene and is not on the map either."""
    _picture, options, _console = draw(tmp_path, [contig()], cox1_identity=cox1_identity)
    assert options[0] == "circular"
    assert value_of(options, "--display_start_coordinate") == "1"


@pytest.mark.parametrize("contigs", [
    [contig(circular=False)],
    [contig("ctg1"), contig("ctg2")],
    [contig("ctg1"), contig("ctg2", circular=False)],
    # A contig called "circular" is not a closed circle because of its name.
    [contig("circular", circular=False)],
])
def test_a_linear_contig_and_several_contigs_are_drawn_as_rows(tmp_path, contigs):
    """The title names the species, without the underscore, and the sample. The two strands are
    not separated: gbdraw could then draw a gene of one strand on top of a gene of the other."""
    picture, options, console = draw(tmp_path, contigs)
    assert options[0] == "linear" and "--separate_strands" not in options
    assert value_of(options, "--plot_title") == "Testus primus SAM1, mitochondrion"
    assert WHITE_SHEET in picture and console == ""


# =============================================================================
# No map
# =============================================================================

def test_without_a_contig_the_picture_says_so(tmp_path):
    """Nothing failed, so nothing goes to the console, and gbdraw is not started."""
    picture, options, console = draw(tmp_path, [], cox1_identity=None)
    assert "SAM1: no map of the mitochondrial genome, because no mitochondrial contig was set apart." in picture
    assert WHITE_SHEET in picture
    assert options is None and console == ""


def test_an_incomplete_annotation_gives_no_map(tmp_path):
    """A gene that was not searched for would look like a gene that the genome does not have."""
    picture, options, console = draw(tmp_path, [contig()], incomplete=True)
    reason = "SAM1: no map of the mitochondrial genome, because the annotation is incomplete (see the summary)."
    assert reason in picture and options is None
    assert "[FunFlux] WARNING draw_mitochondrion_map " + reason in console


@pytest.mark.parametrize("contigs", [[contig()], [contig(circular=False)]])
def test_gbdraw_failing_gives_a_sentence_and_a_warning(tmp_path, contigs):
    """For a circle and for rows. The messages of gbdraw stay in the log, which the sentence
    names."""
    picture, _options, console = draw(tmp_path, contigs, gbdraw_fails=True)
    reason = ("SAM1: no map of the mitochondrial genome, because gbdraw failed (its messages are in "
              "logs/draw_mitochondrion_map_SAM1.log).")
    assert reason in picture and WHITE_SHEET in picture
    assert "[FunFlux] WARNING draw_mitochondrion_map " + reason in console
    assert "the stand-in fails" in (tmp_path / "map.log").read_text(encoding="utf-8")


# =============================================================================
# The colours
# =============================================================================

def test_every_gene_has_one_colour():
    """Each protein gene, ORF, rRNA gene and tRNA gene matches one line of the colour table. A
    gene that matched none would be drawn in one of gbdraw's own colours, with a legend word of
    gbdraw's own."""
    with open(COLOURS, encoding="utf-8") as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    assert all(len(line) == 5 and line[1] == "gene" for line in lines)

    # The name that the annotation gives an ORF.
    orf = anno.ORF(orf_id="ctg1_1", contig="ctg1", strand="+", start=10, end=309, length_aa=100,
                   domains={"HNH": 1e-9})
    anno.place_orfs([orf], [], {"ctg1": contig()})

    names = {"CDS": list(anno.models_module.CORE_GENES) + [orf.name], "rRNA": ["rns", "rnl"],
             "tRNA": ["trnW(uca)", "trnX(nnn)"]}
    assert set(names) == set(files.ENTRY_TYPES.values())
    for entry_type, genes in names.items():
        patterns = [line[2] for line in lines if line[0] == entry_type]
        for gene in genes:
            matching = [pattern for pattern in patterns if re.search(pattern, gene)]
            assert len(matching) == 1, gene


# =============================================================================
# The real gbdraw
# =============================================================================

@needs_gbdraw
@pytest.mark.parametrize("circular", [True, False])
def test_the_real_gbdraw_draws_the_gene(tmp_path, circular):
    """The real program accepts every option of the rule, for a circle and for rows, and the
    picture holds the gene's name, the words of the legend, the species and the sample."""
    picture, _options, console = draw(tmp_path, [contig(circular=circular)], real_gbdraw=True)
    assert "no map" not in picture and console == ""
    for words in ("cox1", "complex IV (cytochrome c oxidase)", "Testus primus", "SAM1", WHITE_SHEET):
        assert words in picture, words


@needs_gbdraw
@pytest.mark.parametrize("name", ["run_12:30", "CON", "v1."])
def test_a_folder_name_that_windows_reserves_does_not_stop_the_map(tmp_path, name):
    """gbdraw refuses to write to a path with such a name in it, so the rule draws under a plain
    name in the sample's folder. A sample called CON (a control) has a folder of that name."""
    picture, _options, console = draw(tmp_path / name / "mitochondrion", [contig()], real_gbdraw=True)
    assert "cox1" in picture and console == ""

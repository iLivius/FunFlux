"""Tests for mito_genetic_code.py, which works out the genetic code of a sample's mitochondrion.

Everything here runs on tiny hand-written files: a made-up NCBI taxonomy of a few taxa
(nodes.dmp and names.dmp, in the real file layout), a screen table with a few contigs,
and a species name. No database and no third-party package is needed (only pytest).
The tests are grouped like the script:

  1. the small readers   the taxonomy IDs of a table cell, the names tried for a
                         species, the short name of a code in the messages
  2. the best match      the longest confirmed contig whose match gives one code;
                         contigs of other classes and matches without one code are
                         passed over
  3. the species         the name as written, its first two words, its genus; a
                         synonym, after the scientific names; a genus name that is
                         also a plant is read as the fungus
  4. the default         code 4 with a WARNING when nothing gives a code
  5. the two checks      a match and a species with different codes, and confirmed
                         contigs with different codes, each give a WARNING
  6. the setting         a number wins, and the note records what the lookup gave
  7. the inputs          a screen table made before the taxonomy column existed, a
                         setting that is not a code, a table without its columns

Why these tests matter: the code chosen here decides how the annotation translates the
genes of the mitochondrial genome, and the AMR screen its gene of cytochrome b. A wrong
code gives false stops or wrong amino acids, and nothing in the final files would show
that the code was the cause.

The made-up taxonomy follows the real one where it matters (NCBI taxonomy, July
2026): Fungi is taxon 4751; Botrytis cinerea (40559) and its strain B05.10 (332648)
have mitochondrial code 4; Saccharomyces cerevisiae (4932) has code 3; Nakaseomyces
glabratus (5478) has code 3, and its older name, Candida glabrata, is a synonym,
while the genus Candida (5475) has code 4; bacteria have code 0, which means "no
mitochondrial code".

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import csv
import os
import sys

import pytest

# Make "import mito_genetic_code" find the script that sits next to this test file,
# whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import mito_genetic_code as gcode  # noqa: E402  (has to come after the path line above)


# =============================================================================
# The made-up taxonomy and the helpers that write the input files
# =============================================================================

SAMPLE = "SAM1"

# The taxa: (taxonomy ID, parent ID, mitochondrial code, scientific name). Two taxa
# share the genus name "Testgenus": one among the plants, one among the fungi.
TAXA = [
    (1, 1, 0, "root"),
    (2, 1, 0, "Bacteria"),
    (2759, 1, 1, "Eukaryota"),
    (33090, 2759, 1, "Viridiplantae"),
    (33208, 2759, 5, "Metazoa"),
    (9606, 33208, 2, "Homo sapiens"),
    (4751, 2759, 4, "Fungi"),
    (33196, 4751, 4, "Botrytis"),
    (40559, 33196, 4, "Botrytis cinerea"),
    (332648, 40559, 4, "Botrytis cinerea B05.10"),
    (4930, 4751, 3, "Saccharomyces"),
    (4932, 4930, 3, "Saccharomyces cerevisiae"),
    (374468, 4751, 3, "Nakaseomyces"),
    (5478, 374468, 3, "Nakaseomyces glabratus"),
    (5475, 4751, 4, "Candida"),
    (90001, 33090, 1, "Testgenus"),
    (90002, 4751, 4, "Testgenus"),
    (90003, 4751, 4, "Fictus primus"),
]

# The names that are not scientific names: (taxonomy ID, name, name class). The
# script uses the classes "synonym" and "equivalent name", after the scientific
# names, and no other class. As in the real taxonomy, Botryotinia fuckeliana and
# Candida glabrata are synonyms (older names), and Saccharomyces boulardii is an
# equivalent name. Made up for the tests: "Fictus primus", the scientific name of
# 90003 and a synonym of 4932, shows that the scientific name wins; "Fictus duplex",
# a synonym of two taxa with different codes, gives no code.
OTHER_NAMES = [
    (40559, "Botryotinia fuckeliana", "synonym"),
    (5478, "Candida glabrata", "synonym"),
    (4932, "Saccharomyces boulardii", "equivalent name"),
    (4932, "baker's yeast", "common name"),
    (5478, "Candida sp. ABC", "includes"),
    (4932, "Fictus primus", "synonym"),
    (40559, "Fictus duplex", "synonym"),
    (4932, "Fictus duplex", "synonym"),
]


def write_taxonomy(folder):
    """Write nodes.dmp and names.dmp of TAXA in the NCBI layout; return their paths.

    In nodes.dmp the fields are separated by a tab, a bar and a tab, and the line ends
    with a tab and a bar. Field 9 is the mitochondrial code; the fields the script does
    not read are filled with plausible values.
    """
    nodes_path = os.path.join(folder, "nodes.dmp")
    names_path = os.path.join(folder, "names.dmp")
    with open(nodes_path, "w") as nodes:
        for taxid, parent, code, _ in TAXA:
            fields = [str(taxid), str(parent), "no rank", "", "0", "1", "1", "1", str(code),
                      "1", "1", "0", "0", ""]
            nodes.write("\t|\t".join(fields) + "\t|\n")
    with open(names_path, "w") as names:
        for taxid, _, _, name in TAXA:
            names.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")
        for taxid, name, name_class in OTHER_NAMES:
            names.write(f"{taxid}\t|\t{name}\t|\t\t|\t{name_class}\t|\n")
    return nodes_path, names_path


def write_screen(folder, contigs, with_taxid_column=True):
    """Write a screen table with the columns the script reads; return its path.

    contigs: (contig, length, classification, best_mito_taxids) per row. A table made
    before FunFlux 2.2.0 has no best_mito_taxids column (with_taxid_column=False).
    """
    path = os.path.join(folder, "mitochondrial_screen.tsv")
    columns = ["contig", "length", "classification", "reason", "best_mito_kingdom"]
    if with_taxid_column:
        columns.append("best_mito_taxids")
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for contig, length, classification, taxids in contigs:
            row = [contig, str(length), classification, "made up", "Fungi"]
            if with_taxid_column:
                row.append(taxids)
            writer.writerow(row)
    return path


def run(tmp_path, capsys, contigs, species, setting="auto", with_taxid_column=True):
    """Run the script on the made-up inputs.

    Returns (exit status, the table row as a dict or None, the printed lines).
    """
    nodes_path, names_path = write_taxonomy(str(tmp_path))
    screen_path = write_screen(str(tmp_path), contigs, with_taxid_column)
    table_path = os.path.join(str(tmp_path), "mitochondrial_genetic_code.tsv")
    status = gcode.main([
        "--screen-report", screen_path,
        "--taxonomy-nodes", nodes_path,
        "--taxonomy-names", names_path,
        "--species", species,
        "--setting", setting,
        "--sample", SAMPLE,
        "--table", table_path,
    ])
    lines = capsys.readouterr().out.splitlines()
    row = None
    if os.path.exists(table_path):
        with open(table_path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == 1
        row = rows[0]
    return status, row, lines


def warnings_in(lines):
    """The WARNING lines among the printed lines."""
    return [line for line in lines if line.startswith(f"[FunFlux] WARNING mitochondrial_genetic_code {SAMPLE}:")]


def notes_in(lines):
    """The NOTE lines among the printed lines."""
    return [line for line in lines if line.startswith(f"[FunFlux] NOTE mitochondrial_genetic_code {SAMPLE}:")]


CONFIRMED = "confirmed_mitochondrial"


# =============================================================================
# 1. The small readers
# =============================================================================

@pytest.mark.parametrize(
    "cell, taxids",
    [
        ("332648", [332648]),
        ("40559;4932", [40559, 4932]),
        ("0", []),
        ("", []),
        ("N/A;4932", [4932]),
    ],
)
def test_taxids_in_reads_the_ids_above_zero(cell, taxids):
    """BLAST joins several IDs with ";" and writes 0 when it has none."""
    assert gcode.taxids_in(cell) == taxids


def test_names_to_try_gives_the_name_its_first_two_words_and_its_genus():
    """A strain name after the species is common; the genus is the last resort."""
    assert gcode.names_to_try("Botrytis_cinerea T4") == [
        ("species", "Botrytis cinerea T4", "botrytis cinerea t4"),
        ("species", "Botrytis cinerea", "botrytis cinerea"),
        ("genus", "Botrytis", "botrytis"),
    ]
    assert gcode.names_to_try("Botrytis cinerea") == [
        ("species", "Botrytis cinerea", "botrytis cinerea"),
        ("genus", "Botrytis", "botrytis"),
    ]
    assert gcode.names_to_try("  ") == []


def test_the_code_names_are_the_ncbi_codes():
    """1-6, 9-16 and 21-33, as in 00_common.smk; a message shows the first part of the name."""
    expected = set(range(1, 7)) | set(range(9, 17)) | set(range(21, 34))
    assert set(gcode.CODE_NAMES) == expected
    assert gcode.describe(4) == "4 (Mold Mitochondrial)"
    assert gcode.describe(3) == "3 (Yeast Mitochondrial)"


# =============================================================================
# 2. The best match
# =============================================================================

def test_the_best_match_of_the_confirmed_contig_gives_the_code(tmp_path, capsys):
    """One confirmed contig matching B05.10: code 4, from the match, one NOTE and no WARNING."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", 40000, CONFIRMED, "332648")], "Botrytis cinerea")
    assert status == 0
    assert row["genetic_code"] == "4"
    assert row["code_name"] == gcode.CODE_NAMES[4]
    assert (row["source"], row["organism"], row["taxid"]) == ("best_hit", "Botrytis cinerea B05.10", "332648")
    assert lines == [
        f"[FunFlux] NOTE mitochondrial_genetic_code {SAMPLE}: code 4 (Mold Mitochondrial). From the best "
        "mitochondrial BLAST match of contig ctg1: Botrytis cinerea B05.10 (taxid 332648)."
    ]


def test_the_longest_confirmed_contig_comes_first(tmp_path, capsys):
    """The longer contig decides, whatever the order of the table; the other one gets a WARNING."""
    contigs = [("short", 10000, CONFIRMED, "4932"), ("long", 40000, CONFIRMED, "332648")]
    status, row, lines = run(tmp_path, capsys, contigs, "Botrytis cinerea")
    assert (row["genetic_code"], row["source"], row["taxid"]) == ("4", "best_hit", "332648")
    warnings = warnings_in(lines)
    assert len(warnings) == 1
    assert "match organisms with different codes (short: code 3, Saccharomyces cerevisiae)" in warnings[0]
    assert "Other contigs: short: code 3, Saccharomyces cerevisiae." in row["note"]


@pytest.mark.parametrize(
    "first_cell",
    [
        "40559;4932",   # two taxa with different codes: no single code
        "0",            # BLAST had no taxonomy ID for the sequence
        "2",            # a taxon with code 0 (no mitochondrial code)
        "999999",       # an ID the taxonomy does not hold
        "",             # an empty cell
    ],
)
def test_a_match_without_one_code_is_passed_over(tmp_path, capsys, first_cell):
    """The next contig, shorter, decides when the longest gives no single code."""
    contigs = [("long", 40000, CONFIRMED, first_cell), ("next", 30000, CONFIRMED, "332648")]
    status, row, lines = run(tmp_path, capsys, contigs, "Botrytis cinerea")
    assert (row["genetic_code"], row["source"], row["taxid"]) == ("4", "best_hit", "332648")
    assert "contig next:" in row["note"]
    assert warnings_in(lines) == []


def test_contigs_of_other_classes_are_not_used(tmp_path, capsys):
    """A human mitochondrial contig (foreign_mitochondrial) and a candidate give no code."""
    contigs = [
        ("human", 16569, "foreign_mitochondrial", "9606"),
        ("maybe", 50000, "mitochondrial_candidate", "4932"),
    ]
    status, row, lines = run(tmp_path, capsys, contigs, "Botrytis cinerea")
    assert (row["genetic_code"], row["source"], row["taxid"]) == ("4", "species", "40559")


# =============================================================================
# 3. The species of the annotation table
# =============================================================================

@pytest.mark.parametrize(
    "species, code, source, name, taxid",
    [
        ("Saccharomyces cerevisiae", "3", "species", "Saccharomyces cerevisiae", "4932"),
        ("saccharomyces_CEREVISIAE", "3", "species", "saccharomyces CEREVISIAE", "4932"),
        ("Botrytis cinerea T4", "4", "species", "Botrytis cinerea", "40559"),
        ("Botrytis newspecies", "4", "genus", "Botrytis", "33196"),
        ("Saccharomyces sp. ABC", "3", "genus", "Saccharomyces", "4930"),
    ],
)
def test_without_a_match_the_species_gives_the_code(tmp_path, capsys, species, code, source, name, taxid):
    """The name as written (capitals and underscores ignored), its first two words, then its genus."""
    status, row, lines = run(tmp_path, capsys, [], species)
    assert status == 0
    assert (row["genetic_code"], row["source"], row["organism"], row["taxid"]) == (code, source, name, taxid)
    assert warnings_in(lines) == []
    assert len(notes_in(lines)) == 1


def test_a_genus_name_used_in_two_kingdoms_is_read_as_the_fungus(tmp_path, capsys):
    """Testgenus is a plant (code 1) and a fungus (code 4): the fungus is taken."""
    status, row, lines = run(tmp_path, capsys, [], "Testgenus novus")
    assert (row["genetic_code"], row["source"], row["taxid"]) == ("4", "genus", "90002")


@pytest.mark.parametrize(
    "species, code, taxid, current_name",
    [
        # The older name of a yeast with code 3, whose old genus, Candida, has code 4.
        ("Candida glabrata", "3", "5478", "Nakaseomyces glabratus"),
        # The same with a strain after it: found by its first two words.
        ("Candida_glabrata CBS 138", "3", "5478", "Nakaseomyces glabratus"),
        ("Botryotinia fuckeliana", "4", "40559", "Botrytis cinerea"),
        # An equivalent name counts as a synonym.
        ("Saccharomyces boulardii", "3", "4932", "Saccharomyces cerevisiae"),
    ],
)
def test_a_synonym_gives_the_code_of_its_taxon(tmp_path, capsys, species, code, taxid, current_name):
    """A name found among the synonyms: the code of its taxon, and the note names the current name."""
    status, row, lines = run(tmp_path, capsys, [], species)
    assert status == 0
    assert (row["genetic_code"], row["source"], row["taxid"]) == (code, "species", taxid)
    assert f"a synonym of {current_name} in the NCBI taxonomy (taxid {taxid})." in row["note"]
    assert warnings_in(lines) == []


def test_a_scientific_name_comes_before_a_synonym(tmp_path, capsys):
    """Fictus primus is the scientific name of 90003 (code 4) and a synonym of 4932 (code 3)."""
    status, row, lines = run(tmp_path, capsys, [], "Fictus primus")
    assert (row["genetic_code"], row["source"], row["taxid"]) == ("4", "species", "90003")
    assert "synonym" not in row["note"]


def test_a_synonym_of_taxa_with_different_codes_gives_no_code(tmp_path, capsys):
    """Fictus duplex belongs to taxa with codes 4 and 3, and there is no genus Fictus: the default."""
    status, row, lines = run(tmp_path, capsys, [], "Fictus duplex")
    assert row["source"] == "default"


@pytest.mark.parametrize(
    "species, source, taxid",
    [
        ("baker's yeast", "default", ""),      # a common name of Saccharomyces cerevisiae
        ("Candida sp. ABC", "genus", "5475"),   # an "includes" name of N. glabratus: the genus Candida decides
    ],
)
def test_other_name_classes_are_not_used(tmp_path, capsys, species, source, taxid):
    """Only scientific names, synonyms and equivalent names count."""
    status, row, lines = run(tmp_path, capsys, [], species)
    assert (row["source"], row["taxid"]) == (source, taxid)


# =============================================================================
# 4. The default
# =============================================================================

def test_nothing_gives_a_code_so_code_4_is_used_with_a_warning(tmp_path, capsys):
    """No confirmed contig and an unknown species: code 4, source default, one WARNING line only."""
    status, row, lines = run(tmp_path, capsys, [], "Unknownus speciesus")
    assert status == 0
    assert (row["genetic_code"], row["source"], row["organism"], row["taxid"]) == ("4", "default", "", "")
    assert len(lines) == 1
    assert lines[0].startswith(f"[FunFlux] WARNING mitochondrial_genetic_code {SAMPLE}: code 4 (Mold Mitochondrial) "
                               "is used, the code of most fungi")
    assert "no contig was confirmed as mitochondrial" in lines[0]
    assert "set parameters.mitochondria.genetic_code" in lines[0]


# =============================================================================
# 5. The two checks
# =============================================================================

def test_a_match_and_a_species_with_different_codes_give_a_warning(tmp_path, capsys):
    """The match wins; the WARNING names both, and the note records the species' code."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", 40000, CONFIRMED, "332648")], "Saccharomyces cerevisiae")
    assert (row["genetic_code"], row["source"]) == ("4", "best_hit")
    warnings = warnings_in(lines)
    assert len(warnings) == 1
    assert ("the best mitochondrial BLAST match, Botrytis cinerea B05.10, uses code 4, but the species in the "
            "annotation table, Saccharomyces cerevisiae, uses code 3") in warnings[0]
    assert row["note"].endswith("The species in the annotation table, Saccharomyces cerevisiae, gives code 3.")
    # The NOTE with the code comes first, the WARNING after it.
    assert lines[0].startswith(f"[FunFlux] NOTE mitochondrial_genetic_code {SAMPLE}: code 4")


# =============================================================================
# 6. The setting
# =============================================================================

def test_a_number_in_the_setting_wins_and_the_note_says_what_the_lookup_gave(tmp_path, capsys):
    """Setting 3 against a match with code 4: code 3, source setting, no WARNING."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", 40000, CONFIRMED, "332648")], "Saccharomyces cerevisiae",
                             setting="3")
    assert (row["genetic_code"], row["code_name"], row["source"]) == ("3", gcode.CODE_NAMES[3], "setting")
    assert (row["organism"], row["taxid"]) == ("", "")
    assert row["note"].startswith("Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives code 4 "
                                  "for this sample. From the best mitochondrial BLAST match of contig ctg1")
    assert warnings_in(lines) == []
    assert lines == [f"[FunFlux] NOTE mitochondrial_genetic_code {SAMPLE}: code 3 (Yeast Mitochondrial). "
                     + row["note"]]


def test_a_number_that_agrees_with_the_lookup(tmp_path, capsys):
    """Setting 4 and a match with code 4: the note says the taxonomy gives the same code."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", 40000, CONFIRMED, "332648")], "Botrytis cinerea",
                             setting="4")
    assert (row["genetic_code"], row["source"]) == ("4", "setting")
    assert row["note"].startswith("Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives the same code.")


def test_a_number_when_the_lookup_finds_nothing(tmp_path, capsys):
    """Setting 4 and nothing to look up: no WARNING, the note says so."""
    status, row, lines = run(tmp_path, capsys, [], "Unknownus speciesus", setting="4")
    assert (row["genetic_code"], row["source"]) == ("4", "setting")
    assert row["note"] == ("Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives no code for "
                           "this sample.")
    assert warnings_in(lines) == []


# =============================================================================
# 7. The inputs
# =============================================================================

def test_a_screen_table_without_the_taxonomy_column_falls_back_to_the_species(tmp_path, capsys):
    """A table made by FunFlux 2.1.0: the species gives the code, and a NOTE says why."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", 40000, CONFIRMED, "")], "Botrytis cinerea",
                             with_taxid_column=False)
    assert (row["genetic_code"], row["source"]) == ("4", "species")
    notes = notes_in(lines)
    assert len(notes) == 2
    assert "the screen table has no best_mito_taxids column" in notes[1]


@pytest.mark.parametrize("setting", ["7", "34", "mold", ""])
def test_a_setting_that_is_not_a_code_stops_the_script(tmp_path, capsys, setting):
    """7 and 34 are not NCBI codes; a word other than auto is refused; no table is written."""
    status, row, lines = run(tmp_path, capsys, [], "Botrytis cinerea", setting=setting)
    assert status == 1
    assert row is None
    assert lines[0].startswith(f"[FunFlux] ERROR mitochondrial_genetic_code {SAMPLE}: --setting must be auto")


def test_a_screen_table_without_its_columns_stops_the_script(tmp_path, capsys):
    """A table that is not the screen's: the ERROR names the missing columns."""
    nodes_path, names_path = write_taxonomy(str(tmp_path))
    screen_path = os.path.join(str(tmp_path), "other.tsv")
    with open(screen_path, "w") as handle:
        handle.write("contig\tlength\nctg1\t40000\n")
    status = gcode.main(["--screen-report", screen_path, "--taxonomy-nodes", nodes_path,
                         "--taxonomy-names", names_path, "--species", "Botrytis cinerea", "--setting", "auto",
                         "--sample", SAMPLE, "--table", os.path.join(str(tmp_path), "code.tsv")])
    assert status == 1
    out = capsys.readouterr().out
    assert out.startswith(f"[FunFlux] ERROR mitochondrial_genetic_code {SAMPLE}: the screen table")
    assert "lacks the column(s) classification" in out


def test_a_length_that_is_not_a_number_stops_the_script(tmp_path, capsys):
    """The length decides which contig comes first, so it must be a whole number."""
    status, row, lines = run(tmp_path, capsys, [("ctg1", "40kb", CONFIRMED, "332648")], "Botrytis cinerea")
    assert status == 1
    assert "gives the length '40kb' for contig 'ctg1'" in lines[0]


def test_a_missing_taxonomy_file_stops_the_script(tmp_path, capsys):
    """A names.dmp that does not exist: an ERROR line, not a traceback."""
    nodes_path, names_path = write_taxonomy(str(tmp_path))
    screen_path = write_screen(str(tmp_path), [])
    status = gcode.main(["--screen-report", screen_path, "--taxonomy-nodes", nodes_path,
                         "--taxonomy-names", os.path.join(str(tmp_path), "nowhere.dmp"),
                         "--species", "Botrytis cinerea", "--setting", "auto", "--sample", SAMPLE,
                         "--table", os.path.join(str(tmp_path), "code.tsv")])
    assert status == 1
    assert capsys.readouterr().out.startswith(f"[FunFlux] ERROR mitochondrial_genetic_code {SAMPLE}:")

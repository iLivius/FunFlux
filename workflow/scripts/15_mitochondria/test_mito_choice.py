"""Tests for mito_choice.py, which chooses between the new assembly of the
mitochondrial reads and the cut contig(s) in the long-read modes.

Most tests feed the script hand-written inputs (lengths, BLAST matches, Flye's
circle marks), so they need no BLAST. The lengths copy the public B05.10 case
(Botrytis cinerea, an 82 kb mitogenome): one copy of 82,336 bp by the cut, and a
new assembly of about that length. The last tests run the real blastn on made-up
genomes, and are skipped where blastn is not installed.

Why these tests matter: in the long-read modes the script decides which sequence
becomes contigs_mitochondrial.fasta. Keeping a new assembly that is not the same genome, or not one
copy, would replace a checked genome with a wrong one; keeping the cut when the
new assembly is clean wastes the repair; and a disagreement between the two that
is not flagged hides a problem from the person reading the results.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import csv
import os
import random
import shutil
import subprocess
import sys

import pytest

# Make "import mito_choice" (and the mito_copies it imports) find the scripts
# that sit next to this test file, whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPT_PATH = os.path.join(SCRIPT_DIR, "mito_choice.py")
sys.path.insert(0, SCRIPT_DIR)

import mito_choice  # noqa: E402  (has to come after the path line above)
import mito_copies  # noqa: E402

BLAST_COLUMNS = "6 qseqid sseqid qstart qend sstart send length pident qlen"

# One copy of the B05.10 genome by the cut, in bp (Flye's two pieces of the
# whole-genome assembly, 79,494 + 2,842 bp, added up).
ONE_COPY = 82336


# ── Helpers for the tests without BLAST ───────────────────────────────────────

def one_contig(length, name="contig_1"):
    """A new assembly of one contig: {name: (header, sequence)}. Only the length
    matters to the checks, so the bases are all A."""
    return {name: (name, "A" * length)}


def whole_match(length, query="contig_1", subject="cut_1", identity=99.98):
    """A match that covers the whole new contig, as (query, subject, start, end,
    identity): the form read_cut_hits() returns."""
    return [(query, subject, 1, length, identity)]


def measure_and_choose(reassembly, circles=None, self_hits=None, cut_hits=None,
                       one_copy_length=ONE_COPY):
    """Run the measures and the five checks, as run() does."""
    if circles is None:
        circles = {name: "Y" for name in reassembly}
    measures = mito_choice.measure(reassembly, circles, self_hits or {}, cut_hits or [],
                                   one_copy_length)
    choice = mito_choice.choose(measures, one_copy_length)
    return measures, choice


# ── 1. The new assembly is kept ───────────────────────────────────────────────

def test_one_clean_circle_of_the_same_genome_is_kept():
    measures, choice = measure_and_choose(one_contig(82350), cut_hits=whole_match(82350))
    assert choice.kept == "reassembly"
    assert choice.reason == "passes_every_check"
    assert choice.flags == []
    assert measures.verdict == "one_copy"
    assert measures.match_cover == 100.0
    assert measures.length_difference == 14


def test_a_cut_in_two_pieces_is_compared_as_a_whole():
    # Flye's whole-genome assembly left the B05.10 circle in two pieces; the new
    # contig matches the long piece over most of its length and the short piece
    # over the rest, and its length is that of the two pieces added up.
    hits = [("contig_1", "piece_long", 1, 79494, 99.99),
            ("contig_1", "piece_short", 79495, 82336, 99.97)]
    measures, choice = measure_and_choose(one_contig(82336), cut_hits=hits)
    assert measures.match_cover == 100.0
    assert choice.kept == "reassembly"


def test_a_cut_that_still_holds_two_copies_counts_each_base_once():
    # The cut could not settle the copies and left the contig whole: every base of
    # the new contig then matches twice. The cover must not go above 100 %.
    hits = whole_match(24597, subject="uncut") + [("contig_1", "uncut", 1, 24597, 99.9)]
    measures, choice = measure_and_choose(one_contig(24597), cut_hits=hits,
                                          one_copy_length=24597)
    assert measures.match_cover == 100.0
    assert choice.kept == "reassembly"


def test_a_length_within_one_percent_is_the_same_length():
    # 1 % of 82,336 bp is 823 bp.
    _, choice = measure_and_choose(one_contig(ONE_COPY + 800),
                                   cut_hits=whole_match(ONE_COPY + 800))
    assert choice.kept == "reassembly"


# ── 2. The cut is kept, with a NOTE only ──────────────────────────────────────

def test_no_new_assembly_keeps_the_cut():
    measures, choice = measure_and_choose({})
    assert choice.kept == "cut"
    assert choice.reason == "no_new_assembly"
    assert choice.flags == []
    assert measures.contig_count == 0


def test_a_new_assembly_in_pieces_keeps_the_cut():
    reassembly = {"contig_1": ("contig_1", "A" * 60000), "contig_2": ("contig_2", "A" * 22000)}
    measures, choice = measure_and_choose(reassembly)
    assert choice.reason == "several_contigs"
    assert choice.flags == []
    assert measures.total_length == 82000
    assert measures.verdict is None          # measured on one contig only


def test_a_contig_flye_did_not_close_keeps_the_cut():
    _, choice = measure_and_choose(one_contig(82350), circles={"contig_1": "N"},
                                   cut_hits=whole_match(82350))
    assert choice.reason == "not_circular"
    assert choice.flags == []


def test_a_contig_missing_from_flyes_table_counts_as_not_closed():
    _, choice = measure_and_choose(one_contig(82350), circles={},
                                   cut_hits=whole_match(82350))
    assert choice.reason == "not_circular"


def test_a_new_assembly_with_an_extra_copy_keeps_the_cut():
    # 1.5 copies of 82,369 bp: the first 40,611 bp come back at the end. The
    # self-hit table lists the match from both sides, as BLAST does.
    length = 122980
    forward = mito_copies.SelfHit(1, 40611, 82370, 122980, 40611, 100.0)
    mirror = mito_copies.SelfHit(82370, 122980, 1, 40611, 40611, 100.0)
    measures, choice = measure_and_choose(one_contig(length),
                                          self_hits={"contig_1": [forward, mirror]},
                                          cut_hits=whole_match(length))
    assert measures.verdict == "more_than_one_copy"
    assert choice.reason == "not_one_copy"
    assert choice.flags == []


# ── 3. The cut is kept, and the disagreement is flagged ──────────────────────

def test_a_clean_circle_that_is_too_long_is_flagged():
    length = ONE_COPY + 3000
    measures, choice = measure_and_choose(one_contig(length), cut_hits=whole_match(length))
    assert choice.kept == "cut"
    assert choice.reason == "differs_from_cut"
    assert choice.flags == ["reassembly_differs"]
    assert "3000 bp longer than one copy" in choice.sentences[0]
    assert measures.length_difference == 3000


def test_a_length_just_over_one_percent_is_flagged():
    length = ONE_COPY - 900
    _, choice = measure_and_choose(one_contig(length), cut_hits=whole_match(length))
    assert choice.flags == ["reassembly_differs"]
    assert "900 bp shorter" in choice.sentences[0]


def test_a_clean_circle_that_matches_too_little_of_the_cut_is_flagged():
    # 4 kb of the new contig have no match in the cut file (a stretch only one of
    # the two assemblies holds), though the length is the same.
    hits = [("contig_1", "cut_1", 1, 40000, 99.99), ("contig_1", "cut_1", 44001, 82336, 99.99)]
    measures, choice = measure_and_choose(one_contig(82336), cut_hits=hits)
    assert round(measures.match_cover, 2) == 95.14
    assert choice.flags == ["reassembly_differs"]
    assert "95.14 %" in choice.sentences[0]


def test_matches_below_99_percent_identity_do_not_count():
    hits = whole_match(82336, identity=97.5)
    measures, choice = measure_and_choose(one_contig(82336), cut_hits=hits)
    assert measures.match_cover == 0.0
    assert measures.match_identity is None
    assert choice.flags == ["reassembly_differs"]


# ── 4. The command line, as the rule runs it ──────────────────────────────────

def write_inputs(folder, cut_records, copies_rows, reassembly_records=(), flye_rows=(),
                 reads=(), self_rows=(), cut_rows=(), between_rows=()):
    """Write the eight input files and return their paths.

    cut_records, reassembly_records: [(header, sequence)]; copies_rows: [(contig,
    copy_length, flags)]; flye_rows: [(name, length, circ.)]; reads: [sequence];
    self_rows, cut_rows, between_rows: BLAST rows as tuples of the nine columns
    (between_rows: the cut file against itself).
    """
    paths = {name: os.path.join(folder, name) for name in
             ("cut.fasta", "copies.tsv", "reassembly.fasta", "assembly_info.txt",
              "reads.fastq", "self_hits.tsv", "cut_hits.tsv", "between_hits.tsv")}
    with open(paths["cut.fasta"], "w") as handle:
        for header, sequence in cut_records:
            handle.write(f">{header}\n{sequence}\n")
    with open(paths["copies.tsv"], "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=mito_copies.TABLE_COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for contig, copy_length, flags in copies_rows:
            row = {column: "" for column in mito_copies.TABLE_COLUMNS}
            row.update({"contig": contig, "copy_length": str(copy_length), "flags": flags})
            writer.writerow(row)
    with open(paths["reassembly.fasta"], "w") as handle:
        for header, sequence in reassembly_records:
            handle.write(f">{header}\n{sequence}\n")
    with open(paths["assembly_info.txt"], "w") as handle:
        if flye_rows:
            handle.write("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n")
            for name, length, circular in flye_rows:
                handle.write(f"{name}\t{length}\t100\t{circular}\tN\t1\t*\t1\n")
    with open(paths["reads.fastq"], "w") as handle:
        for number, sequence in enumerate(reads, start=1):
            handle.write(f"@read{number}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    for name, rows in (("self_hits.tsv", self_rows), ("cut_hits.tsv", cut_rows),
                       ("between_hits.tsv", between_rows)):
        with open(paths[name], "w") as handle:
            for row in rows:
                handle.write("\t".join(str(value) for value in row) + "\n")
    return paths


def run_choice(folder, paths, polishing="medaka", expect_success=True):
    """Run the command line the workflow runs. Returns the table rows, the bytes
    of the written FASTA, and the console text."""
    table_path = os.path.join(folder, "choice.tsv")
    fasta_path = os.path.join(folder, "contigs_mitochondrial.fasta")
    result = subprocess.run(
        [sys.executable, SCRIPT_PATH,
         "--cut", paths["cut.fasta"], "--copies-table", paths["copies.tsv"],
         "--reassembly", paths["reassembly.fasta"], "--flye-info", paths["assembly_info.txt"],
         "--reads", paths["reads.fastq"], "--self-hits", paths["self_hits.tsv"],
         "--cut-hits", paths["cut_hits.tsv"],
         "--hits-between-cut-contigs", paths["between_hits.tsv"], "--polishing", polishing,
         "--table", table_path, "--fasta", fasta_path, "--sample", "S1"],
        capture_output=True, text=True)
    if not expect_success:
        assert result.returncode != 0
        return None, None, result.stdout + result.stderr
    assert result.returncode == 0, result.stderr
    with open(table_path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with open(fasta_path, "rb") as handle:
        fasta_bytes = handle.read()
    return rows, fasta_bytes, result.stdout


def test_command_line_writes_the_new_assembly_under_the_cut_name(tmp_path):
    cut = "ACGT" * 5000                       # 20,000 bp
    new = "TTGCA" * 4000                      # 20,000 bp
    paths = write_inputs(
        str(tmp_path),
        cut_records=[("ptg000029l some words", cut), ("ptg000099l", "ACGT" * 100)],
        copies_rows=[("ptg000029l", 19600, "copies_differ"), ("ptg000099l", 400, "")],
        reassembly_records=[("contig_1", new)],
        flye_rows=[("contig_1", 20000, "Y")],
        reads=["A" * 1000] * 3,
        self_rows=[("contig_1", "contig_1", 1, 20000, 1, 20000, 20000, 100.0, 20000)],
        cut_rows=[("contig_1", "ptg000029l", 1, 20000, 1, 20000, 20000, 99.99, 20000)])
    rows, fasta_bytes, console = run_choice(str(tmp_path), paths)
    row = rows[0]
    assert row["kept"] == "reassembly"
    assert row["one_copy_length"] == "20000"
    assert row["reads_used"] == "3"
    assert row["bases_used"] == "3000"
    assert row["reassembly_circular"] == "Y"
    assert row["length_difference"] == "0"
    # The longest cut contig gives the name; the header says what the sequence is.
    lines = fasta_bytes.decode().split("\n")
    assert lines[0] == ">ptg000029l reassembled_from_reads"
    assert "".join(lines[1:]) == new
    # One NOTE line, which also names the cut's flags.
    assert console.count("[FunFlux] NOTE choose_mitochondrion S1:") == 1
    assert "The cut's flags (copies_differ) describe the contig(s)" in console
    assert "[FunFlux] WARNING" not in console


def test_command_line_copies_the_cut_byte_for_byte_and_warns_on_a_difference(tmp_path):
    cut = "ACGT" * 5000
    paths = write_inputs(
        str(tmp_path),
        cut_records=[("ptg000029l", cut)],
        copies_rows=[("ptg000029l", 20000, "")],
        reassembly_records=[("contig_1", "TTGCA" * 4600)],          # 23,000 bp
        flye_rows=[("contig_1", 23000, "Y")],
        reads=["A" * 1000],
        cut_rows=[("contig_1", "ptg000029l", 1, 23000, 1, 23000, 23000, 99.99, 23000)])
    rows, fasta_bytes, console = run_choice(str(tmp_path), paths, polishing="none")
    assert rows[0]["kept"] == "cut"
    assert rows[0]["flags"] == "reassembly_differs"
    with open(paths["cut.fasta"], "rb") as handle:
        assert fasta_bytes == handle.read()
    assert "[FunFlux] WARNING choose_mitochondrion S1: reassembly_differs:" in console


def test_no_mitochondrion_gives_empty_outputs(tmp_path):
    paths = write_inputs(str(tmp_path), cut_records=[], copies_rows=[])
    rows, fasta_bytes, console = run_choice(str(tmp_path), paths)
    assert rows == []
    assert fasta_bytes == b""
    assert "no mitochondrial contig was set apart" in console


def test_no_new_assembly_keeps_the_cut_and_says_why(tmp_path):
    paths = write_inputs(str(tmp_path), cut_records=[("ptg000029l", "ACGT" * 5000)],
                         copies_rows=[("ptg000029l", 20000, "")])
    rows, _, console = run_choice(str(tmp_path), paths)
    assert rows[0]["reason"] == "no_new_assembly"
    assert rows[0]["reassembly_contigs"] == "0"
    assert "no reads were left to assemble" in console


def test_a_copies_table_from_another_run_stops_with_a_clear_message(tmp_path):
    paths = write_inputs(str(tmp_path), cut_records=[("ptg000029l", "ACGT" * 5000)],
                         copies_rows=[("ptg000031l", 20000, "")])
    _, _, console = run_choice(str(tmp_path), paths, expect_success=False)
    assert "[FunFlux] ERROR choose_mitochondrion S1:" in console
    assert "do not name the same contigs" in console


def test_hits_for_an_unknown_contig_stop_with_a_clear_message(tmp_path):
    paths = write_inputs(
        str(tmp_path), cut_records=[("ptg000029l", "ACGT" * 5000)],
        copies_rows=[("ptg000029l", 20000, "")],
        reassembly_records=[("contig_1", "TTGCA" * 4000)],
        flye_rows=[("contig_1", 20000, "Y")],
        cut_rows=[("contig_1", "ptg000777l", 1, 20000, 1, 20000, 20000, 99.99, 20000)])
    _, _, console = run_choice(str(tmp_path), paths, expect_success=False)
    assert "ptg000777l" in console


def test_a_flye_table_without_its_columns_stops_with_a_clear_message(tmp_path):
    paths = write_inputs(str(tmp_path), cut_records=[("ptg000029l", "ACGT" * 5000)],
                         copies_rows=[("ptg000029l", 20000, "")])
    with open(paths["assembly_info.txt"], "w") as handle:
        handle.write("name\tlength\ncontig_1\t20000\n")
    _, _, console = run_choice(str(tmp_path), paths, expect_success=False)
    assert "is it Flye's assembly_info.txt?" in console


# ── 5. With the real blastn ───────────────────────────────────────────────────

def random_dna(length, seed):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def reverse_complement(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def blast_like_the_rule(query_path, subject_path, out_path):
    """Run blastn with the settings of rule choose_mitochondrion."""
    subprocess.run(
        ["blastn", "-task", "megablast", "-query", str(query_path),
         "-subject", str(subject_path), "-dust", "no", "-evalue", "1e-20",
         "-outfmt", BLAST_COLUMNS, "-out", str(out_path)],
        check=True)


def run_real(tmp_path, cut_sequence, new_sequence):
    """Write a one-contig cut and a one-contig new assembly (closed by Flye), run
    the three BLAST searches as the rule does, then the choice."""
    row, fasta_bytes, _ = run_real_cut(tmp_path, [("mito_1", cut_sequence)], new_sequence)
    return row, fasta_bytes


def run_real_cut(tmp_path, cut_contigs, new_sequence):
    """The same with a cut of one or more contigs, [(name, sequence)]: each is one
    copy as the cut left it, so its copy_length is its length. Returns the table
    row, the written FASTA and the console text."""
    copies_rows = [(name, len(sequence), "") for name, sequence in cut_contigs]
    paths = write_inputs(str(tmp_path), cut_records=cut_contigs, copies_rows=copies_rows,
                         reassembly_records=[("contig_1", new_sequence)],
                         flye_rows=[("contig_1", len(new_sequence), "Y")],
                         reads=["A" * 1000])
    blast_like_the_rule(paths["cut.fasta"], paths["cut.fasta"], paths["between_hits.tsv"])
    blast_like_the_rule(paths["reassembly.fasta"], paths["reassembly.fasta"],
                        paths["self_hits.tsv"])
    blast_like_the_rule(paths["reassembly.fasta"], paths["cut.fasta"], paths["cut_hits.tsv"])
    rows, fasta_bytes, console = run_choice(str(tmp_path), paths)
    return rows[0], fasta_bytes, console


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_the_same_circle_from_another_start_and_strand_is_kept(tmp_path):
    # A circle has no fixed start: Flye may begin it elsewhere than the cut, and on
    # the other strand. A made-up 20 kb genome (random bases, so no repeats).
    genome = random_dna(20000, 31)
    rotated = genome[7000:] + genome[:7000]
    row, fasta_bytes = run_real(tmp_path, genome, reverse_complement(rotated))
    assert row["kept"] == "reassembly"
    assert row["reassembly_verdict"] == "one_copy"
    assert row["match_cover"] == "100.00"


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_an_insertion_in_the_new_assembly_is_flagged(tmp_path):
    # The new assembly holds 3 kb that the cut does not: same genome otherwise.
    genome = random_dna(20000, 41)
    insertion = random_dna(3000, 42)
    row, _ = run_real(tmp_path, genome, genome[:9000] + insertion + genome[9000:])
    assert row["kept"] == "cut"
    assert row["flags"] == "reassembly_differs"
    assert row["length_difference"] == "3000"


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_a_new_assembly_with_overlapping_ends_is_not_kept(tmp_path):
    # A contig whose first 500 bp come back at its end: not one copy. (500 bp is
    # under 5 % of the genome, so the copy check calls it overlapping ends.)
    genome = random_dna(20000, 51)
    row, _ = run_real(tmp_path, genome, genome + genome[:500])
    assert row["kept"] == "cut"
    assert row["reason"] == "not_one_copy"
    assert row["reassembly_verdict"] == "overlapping_ends"


# ── 6. Pieces or versions: a cut of more than one contig ──────────────────────
# Two pieces of one genome must be added up to give one copy; a second version of
# the same genome must not, or a right new assembly would look half as long as
# one copy and be flagged. find_versions() tells them apart from the cut file's
# BLAST comparison with itself. The made-up matches below are in the form that
# read_hits_between_cut_contigs() returns: (query, subject, start, end, identity).

def cut_of(**lengths):
    """A cut file of contigs of the given lengths, in the order given:
    {name: (header, sequence)}. Only the lengths matter to find_versions()."""
    records = {}
    for name, length in lengths.items():
        records[name] = (name, "A" * length)
    return records


def test_a_second_version_of_the_genome_is_left_out_of_one_copy():
    cut = cut_of(ptg_a=82370, ptg_b=81900)
    hits = [("ptg_b", "ptg_a", 1, 81900, 99.95), ("ptg_a", "ptg_b", 1, 81900, 99.95)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["ptg_a"]
    assert versions == {"ptg_b": ["ptg_a"]}


def test_two_pieces_of_the_genome_both_count():
    # Flye's two B05.10 pieces, which overlap by 200 bp where they meet.
    cut = cut_of(contig_28=79494, contig_2=2842)
    hits = [("contig_2", "contig_28", 1, 200, 99.9), ("contig_28", "contig_2", 79295, 79494, 99.9)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["contig_28", "contig_2"]
    assert versions == {}


def test_the_longest_contig_counts_whatever_the_file_order():
    cut = cut_of(short_one=81900, long_one=82370)
    hits = [("short_one", "long_one", 1, 81900, 99.95), ("long_one", "short_one", 1, 81900, 99.95)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["long_one"]
    assert versions == {"short_one": ["long_one"]}


def test_of_two_identical_contigs_the_first_in_the_file_counts():
    cut = cut_of(first=20000, second=20000)
    hits = [("second", "first", 1, 20000, 100.0), ("first", "second", 1, 20000, 100.0)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["first"]
    assert versions == {"second": ["first"]}


def test_a_contig_that_lies_within_two_longer_ones_together_is_a_version():
    # Two pieces of one version, and a shorter contig of the other version that
    # spans the place where the two pieces meet.
    cut = cut_of(piece_1=50000, piece_2=32000, other=20000)
    hits = [("other", "piece_1", 1, 10000, 99.9), ("other", "piece_2", 10001, 20000, 99.9)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["piece_1", "piece_2"]
    assert versions == {"other": ["piece_1", "piece_2"]}


def test_two_versions_both_in_pieces_count_their_overlap_twice():
    # The case that is not fully recognised. An 80 kb genome, twice: version 1 in
    # pieces of 50,000 and 30,000 bp (broken at base 50,000 of the genome),
    # version 2 in pieces of 45,000 and 35,000 bp (broken at base 45,000).
    # v2_first lies within v1_first, and v1_second within v2_second, so both are
    # versions. But v2_second (bases 45,001 to 80,000 of the genome) lies only
    # 5,000 bp within v1_first; the rest of it is in v1_second, which is shorter
    # and not counted yet. So v2_second counts, and one copy comes out
    # 50,000 + 35,000 = 85,000 bp: the 5,000 bp that v1_first and v2_second share
    # are in it twice. Check 5 would then fail on a right 80 kb new assembly.
    cut = cut_of(v1_first=50000, v1_second=30000, v2_first=45000, v2_second=35000)
    hits = [("v2_first", "v1_first", 1, 45000, 99.9),
            ("v2_second", "v1_first", 1, 5000, 99.9),
            ("v2_second", "v1_second", 5001, 35000, 99.9),
            ("v1_second", "v2_second", 1, 30000, 99.9)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["v1_first", "v2_second"]
    assert versions == {"v2_first": ["v1_first"], "v1_second": ["v2_second"]}


def test_a_contig_that_lies_only_mostly_within_another_counts():
    # 79,000 of its 81,000 bases (97.5 %) match: under the 99 % of check 4.
    cut = cut_of(ptg_a=82370, ptg_b=81000)
    hits = [("ptg_b", "ptg_a", 1, 79000, 99.95)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert counted == ["ptg_a", "ptg_b"]
    assert versions == {}


def test_matches_below_99_percent_identity_make_no_version():
    cut = cut_of(ptg_a=82370, ptg_b=81900)
    hits = [("ptg_b", "ptg_a", 1, 81900, 98.5)]
    counted, versions = mito_choice.find_versions(cut, hits)
    assert versions == {}


def test_a_contigs_matches_with_itself_are_not_read(tmp_path):
    # The cut file against itself also matches every contig with itself; those
    # rows must not make a contig a version of itself.
    path = tmp_path / "between.tsv"
    path.write_text("ptg_a\tptg_a\t1\t82370\t1\t82370\t82370\t100.000\t82370\n"
                    "ptg_b\tptg_a\t1\t81900\t1\t81900\t81900\t99.950\t81900\n")
    hits = mito_choice.read_hits_between_cut_contigs(str(path))
    assert hits == [("ptg_b", "ptg_a", 1, 81900, 99.95)]


def two_versions_inputs(folder, between_rows):
    """A cut of two versions of a 20 kb genome (20,000 and 19,800 bp), both
    flagged by the cut, and a new assembly of one 20,000 bp circle that matches
    the longer version over its whole length."""
    return write_inputs(
        folder,
        cut_records=[("ptg_a", "ACGT" * 5000), ("ptg_b", "ACGT" * 4950)],
        copies_rows=[("ptg_a", 20000, "several_mitochondrial_contigs"),
                     ("ptg_b", 19800, "several_mitochondrial_contigs")],
        reassembly_records=[("contig_1", "TTGCA" * 4000)],
        flye_rows=[("contig_1", 20000, "Y")],
        reads=["A" * 1000] * 3,
        self_rows=[("contig_1", "contig_1", 1, 20000, 1, 20000, 20000, 100.0, 20000)],
        cut_rows=[("contig_1", "ptg_a", 1, 20000, 1, 20000, 20000, 99.99, 20000)],
        between_rows=between_rows)


def test_command_line_a_second_version_does_not_make_the_new_assembly_too_short(tmp_path):
    between = [("ptg_b", "ptg_a", 1, 19800, 1, 19800, 19800, 99.9, 19800),
               ("ptg_a", "ptg_b", 1, 19800, 1, 19800, 19800, 99.9, 20000)]
    rows, fasta_bytes, console = run_choice(str(tmp_path), two_versions_inputs(str(tmp_path), between))
    row = rows[0]
    assert row["kept"] == "reassembly"
    assert row["one_copy_length"] == "20000"
    assert row["version_contigs"] == "ptg_b"
    assert row["length_difference"] == "0"
    assert fasta_bytes.decode().startswith(">ptg_a reassembled_from_reads\n")
    assert "One copy by the cut leaves out ptg_b (within ptg_a)" in console
    assert "[FunFlux] WARNING" not in console


def test_command_line_two_contigs_that_share_nothing_are_added_up(tmp_path):
    # The same files without matches between the two cut contigs: they are then
    # pieces, one copy is both added up, and the 20 kb new assembly is flagged as
    # too short.
    rows, _, console = run_choice(str(tmp_path), two_versions_inputs(str(tmp_path), []))
    row = rows[0]
    assert row["kept"] == "cut"
    assert row["one_copy_length"] == "39800"
    assert row["version_contigs"] == ""
    assert row["flags"] == "reassembly_differs"


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_a_second_version_of_the_genome_is_recognised(tmp_path):
    # The cut holds the genome twice: as it is, and as a second version that lacks
    # 100 bp, starts elsewhere and lies on the other strand. The new assembly is
    # the genome from yet another start.
    genome = random_dna(20000, 61)
    second_version = genome[:12000] + genome[12100:]              # 19,900 bp
    second_version = reverse_complement(second_version[5000:] + second_version[:5000])
    new = genome[3000:] + genome[:3000]
    row, _, console = run_real_cut(tmp_path, [("mito_1", genome), ("mito_2", second_version)], new)
    assert row["version_contigs"] == "mito_2"
    assert row["one_copy_length"] == "20000"
    assert row["kept"] == "reassembly"
    assert "leaves out mito_2 (within mito_1)" in console


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_two_pieces_of_the_genome_are_added_up(tmp_path):
    genome = random_dna(20000, 71)
    pieces = [("piece_long", genome[:15000]), ("piece_short", genome[15000:])]
    row, _, _ = run_real_cut(tmp_path, pieces, genome[8000:] + genome[:8000])
    assert row["version_contigs"] == ""
    assert row["one_copy_length"] == "20000"
    assert row["kept"] == "reassembly"

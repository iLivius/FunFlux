"""Tests for mito_copies.py, which cuts each mitochondrial contig down to one copy
of its genome and flags what it cannot settle.

Most tests feed the script hand-written BLAST matches, so they need no BLAST.
The coordinates copy the shapes of real public contigs: B05.10 (Botrytis
cinerea, an 82 kb mitogenome) assembled as 1.5 copies, as 1.5 copies with a
reversed piece at the end, and as a circle with overlapping ends; GXU-8616
(Cordyceps cateniannulata, 24.6 kb) as two copies that differ over 558 bp, where
copy 1's version is nuclear DNA. Like BLAST, every self-hit table lists each
off-diagonal match twice, once from each side. The last tests run the real
blastn on made-up genomes, and are skipped where blastn is not installed.

Why these tests matter: the script writes the one-copy file from which
contigs_mitochondrial.fasta is made, the file every later mitochondrial step reads
(in the long-read modes unless a new assembly of the mitochondrial reads replaces
it; a closed circle is then only opened at another base). A false "more than one copy"
would cut a genome in half; a missed one leaves every gene twice; keeping the
wrong copy keeps nuclear DNA in the mitochondrial genome; and a flag that does
not fire hides a problem from the person reading the results.

Run:  python -m pytest workflow/scripts/15_mitochondria -q
"""

import csv
import os
import random
import shutil
import subprocess
import sys

import pytest

# Make "import mito_copies" find the script that sits next to this test file,
# whichever folder pytest is started from.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPT_PATH = os.path.join(SCRIPT_DIR, "mito_copies.py")
sys.path.insert(0, SCRIPT_DIR)

import mito_copies  # noqa: E402  (has to come after the path line above)

BLAST_COLUMNS = "6 qseqid sseqid qstart qend sstart send length pident qlen"


# ── Helpers ───────────────────────────────────────────────────────────────────

def match(query_start, query_end, subject_start, subject_end, identity=100.0):
    """One match, in the order of the script's SelfHit fields."""
    length = abs(query_end - query_start) + 1
    return (query_start, query_end, subject_start, subject_end, length, identity)


def both_sides(one_match):
    """The match as BLAST reports it: from the query side and from the subject side."""
    query_start, query_end, subject_start, subject_end, length, identity = one_match
    if subject_start <= subject_end:
        mirror = (subject_start, subject_end, query_start, query_end, length, identity)
    else:
        mirror = (subject_end, subject_start, query_end, query_start, length, identity)
    return [one_match, mirror]


def self_hits(matches):
    """SelfHit objects for a contig: each match from both sides, which is what
    read_self_hits() returns after it has dropped the trivial match of every base
    with itself."""
    hits = []
    for one_match in matches:
        for side in both_sides(one_match):
            hits.append(mito_copies.SelfHit(*side))
    return hits


def check_and_cut(contig_length, matches, nuclear_places=(), circular=None,
                  cuts="all", contig_count=1, name="contig"):
    """Run the copy check and the cut decision on one contig, as cut() does, and
    return its table row."""
    findings = mito_copies.examine_contig(contig_length, self_hits(matches))
    decision = mito_copies.decide_cut(findings, list(nuclear_places), circular, cuts,
                                      contig_count)
    return mito_copies.table_row(name, findings, decision)


def kept(row):
    return (row["kept_start"], row["kept_end"])


# The GXU-8616 HiFi contig: two copies of 24,597 bp; 558 bp differ between them
# (16639-17196 in copy 1, 41236-41793 in copy 2), so BLAST gives two pieces with
# the same shift. A 192 bp repeat inside the genome also occurs in copy 2, nested
# in the first piece.
GXU_LENGTH = 49194
GXU_MATCHES = [match(1, 16638, 24598, 41235),
               match(17197, 24597, 41794, 49194),
               match(9336, 9525, 33933, 34122, 86.979)]
# What BLAST found for that contig against its own nuclear assembly: copy 1's
# version, 557 of its 558 bp at 100 %.
GXU_COPY1_NUCLEAR = [(16639, 17195)]


def write_inputs(folder, records, matches_by_contig=None, nuclear_rows=(), circles=None):
    """Write the four input files of the cut subcommand and return their paths.

    records: [(header line, sequence), ...]; matches_by_contig: {name: [match]};
    nuclear_rows: [(name, start, end, identity)]; circles: {name: "Y" or "N"}.
    """
    matches_by_contig = matches_by_contig or {}
    circles = circles or {}
    paths = {
        "contigs": os.path.join(folder, "uncut.fasta"),
        "self_hits": os.path.join(folder, "self_hits.tsv"),
        "nuclear_hits": os.path.join(folder, "nuclear_hits.tsv"),
        "screen_report": os.path.join(folder, "screen.tsv"),
    }
    with open(paths["contigs"], "w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n{sequence}\n")
    with open(paths["self_hits"], "w") as handle:
        for header, sequence in records:
            name = header.split()[0]
            length = len(sequence)
            rows = [(1, length, 1, length, length, 100.0)]
            for one_match in matches_by_contig.get(name, []):
                rows.extend(both_sides(one_match))
            for query_start, query_end, subject_start, subject_end, hit_length, identity in rows:
                handle.write(f"{name}\t{name}\t{query_start}\t{query_end}\t{subject_start}\t"
                             f"{subject_end}\t{hit_length}\t{identity}\t{length}\n")
    with open(paths["nuclear_hits"], "w") as handle:
        for name, start, end, identity in nuclear_rows:
            handle.write(f"{name}\tnuclear_1\t{start}\t{end}\t1\t{end - start + 1}\t"
                         f"{end - start + 1}\t{identity}\t0\n")
    with open(paths["screen_report"], "w") as handle:
        handle.write("contig\tlength\tclassification\tassembler_circular\n")
        for header, sequence in records:
            name = header.split()[0]
            handle.write(f"{name}\t{len(sequence)}\tconfirmed_mitochondrial\t"
                         f"{circles.get(name, '')}\n")
    return paths


def run_cut(folder, paths, cuts="all", expect_success=True):
    """Run the command line the workflow runs. Returns the table rows, the written
    FASTA records [(header, sequence)] and the console text."""
    table_path = os.path.join(folder, "copies.tsv")
    fasta_path = os.path.join(folder, "one_copy.fasta")
    result = subprocess.run(
        [sys.executable, SCRIPT_PATH, "cut",
         "--contigs", paths["contigs"], "--self-hits", paths["self_hits"],
         "--nuclear-hits", paths["nuclear_hits"], "--screen-report", paths["screen_report"],
         "--cuts", cuts, "--table", table_path, "--one-copy-fasta", fasta_path,
         "--sample", "S1"],
        capture_output=True, text=True)
    if not expect_success:
        assert result.returncode != 0
        return None, None, result.stdout + result.stderr
    assert result.returncode == 0, result.stderr
    with open(table_path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    records = list(mito_copies.read_fasta(fasta_path).values())
    return rows, records, result.stdout


def random_dna(length, seed):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


# ── 1. One copy: nothing to cut ───────────────────────────────────────────────

def test_one_copy_with_an_internal_repeat_is_left_alone():
    # The published B05.10 mitogenome: its 480 bp element occurs twice. Without an
    # assembler mark nothing shows that it closes into a circle, so that is flagged.
    row = check_and_cut(82212, [match(18891, 19370, 74779, 75258, 99.792)])
    assert row["verdict"] == "one_copy"
    assert row["action"] == "unchanged"
    assert kept(row) == ("1", "82212")
    assert row["longest_internal_repeat"].startswith("480 bp direct")
    assert row["circle"] == "not_shown"
    assert row["flags"] == "circle_not_shown"


def test_one_copy_marked_circular_by_the_assembler_has_no_flag():
    row = check_and_cut(82212, [match(18891, 19370, 74779, 75258, 99.792)], circular=True)
    assert row["circle"] == "closed_by_assembler"
    assert row["flags"] == ""


def test_repeat_near_both_ends_is_not_a_copy():
    # A 480 bp repeat close to the start and close to the end: it reaches both ends
    # within END_TOLERANCE, but covers far too little of the would-be repeated part.
    row = check_and_cut(82212, [match(200, 679, 81500, 81979)], circular=True)
    assert row["verdict"] == "one_copy"
    assert row["action"] == "unchanged"


# ── 2. More than one copy: cut to the first copy ──────────────────────────────

def test_one_and_a_half_copies_are_cut_to_the_first_copy():
    # B05.10 hybrid run: the first 40,612 bp come again after one copy of 82,369 bp,
    # at 99.998 % identity (about one base differs).
    row = check_and_cut(122980, [match(1, 40612, 82370, 122980, 99.998)])
    assert row["verdict"] == "more_than_one_copy"
    assert row["copies"] == "1.49"
    assert row["copy_length"] == "82369"
    assert row["duplicated_bp"] == "40611"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "82369")
    assert row["final_length"] == "82369"
    assert row["circle"] == "shown_by_repeat"
    assert row["flags"] == "copies_not_identical"
    assert "about 1 scattered base" in row["note"]


def test_identical_copies_are_cut_without_a_flag():
    row = check_and_cut(122980, [match(1, 40612, 82370, 122980)])
    assert row["action"] == "cut_to_one_copy"
    assert row["flags"] == ""


def test_two_copies_and_a_bit_takes_the_smaller_shift():
    # Two copies of 82,212 bp plus 10,688 bp: copy 1 also matches copy 3, two copies on.
    row = check_and_cut(175116, [match(1, 92900, 82213, 175116, 99.895),
                                 match(1, 10688, 164429, 175116),
                                 match(8891, 9370, 64779, 65258, 99.792)])
    assert row["copy_length"] == "82212"
    assert row["copies"] == "2.13"
    assert kept(row) == ("1", "82212")
    # The match two copies apart is part of the repeated genome, not a repeat in it.
    assert row["longest_internal_repeat"].startswith("480 bp")


# ── 3. Copies that differ: the nuclear genome decides ─────────────────────────

def test_copies_that_differ_keep_the_copy_that_is_not_nuclear():
    # GXU-8616: copy 1's 558 bp are nuclear DNA, so the second copy is kept.
    row = check_and_cut(GXU_LENGTH, GXU_MATCHES, nuclear_places=GXU_COPY1_NUCLEAR,
                        circular=True)
    assert row["copies"] == "2.00"
    assert row["joined_pieces"] == "2"          # the nested 192 bp match is dropped
    assert row["copy_identity"] == "100.000"
    assert row["differing_stretches"] == "16639-17196=41236-41793"
    assert row["nuclear_match"] == "copy1"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("24598", "49194")
    assert row["final_length"] == "24597"
    assert row["flags"] == "copies_differ"
    assert "the last copy (bases 24598-49194) was kept" in row["note"]


def test_later_copy_nuclear_keeps_the_first_copy():
    row = check_and_cut(GXU_LENGTH, GXU_MATCHES, nuclear_places=[(41236, 41793)],
                        circular=True)
    assert row["nuclear_match"] == "copy2"
    assert kept(row) == ("1", "24597")
    assert row["flags"] == "copies_differ"


def test_copies_that_differ_without_nuclear_evidence_are_not_cut():
    row = check_and_cut(GXU_LENGTH, GXU_MATCHES, circular=True)
    assert row["nuclear_match"] == "neither"
    assert row["action"] == "not_cut"
    assert kept(row) == ("1", "49194")
    assert row["flags"] == "copies_differ,extra_copy_not_removed"
    assert "One copy would be bases 1-24597 or 24598-49194" in row["note"]


def test_copies_that_differ_where_both_versions_are_nuclear_are_not_cut():
    row = check_and_cut(GXU_LENGTH, GXU_MATCHES,
                        nuclear_places=[(16639, 17196), (41236, 41793)], circular=True)
    assert row["nuclear_match"] == "both"
    assert row["action"] == "not_cut"


def test_an_insertion_in_one_copy_is_a_differing_stretch_and_the_right_length_is_kept():
    # A 30,000 bp genome; copy 1 carries 200 extra (nuclear) bases after its base
    # 10,000. The two pieces' shifts differ by 200 bp, within the tolerance, so they
    # are joined; copy 2 holds nothing in that place. The last copy is kept, and it
    # is 30,000 bp long, not the 30,200 bp of copy 1.
    row = check_and_cut(60200, [match(1, 10000, 30201, 40200),
                                match(10201, 30200, 40201, 60200)],
                        nuclear_places=[(10001, 10200)], circular=True)
    assert row["differing_stretches"] == "10001-10200=none"
    assert row["nuclear_match"] == "copy1"
    assert kept(row) == ("30201", "60200")
    assert row["final_length"] == "30000"


def test_copies_below_the_identity_floor_are_not_cut():
    row = check_and_cut(122980, [match(1, 40612, 82370, 122980, 97.5)])
    assert row["action"] == "not_cut"
    assert row["flags"] == "extra_copy_not_removed"
    assert "only 97.500 % identical" in row["note"]
    assert "One copy would be bases 1-82369" in row["note"]


# ── 4. Fold-backs ─────────────────────────────────────────────────────────────

def test_fold_back_at_the_end_is_dropped_with_the_extra_copy():
    # B05.10 longread run: 1 copy, its first 41 kb again, then 15,872 bp that are the
    # reverse complement of the stretch just before them (and so of part of copy 1).
    row = check_and_cut(139240, [match(1, 40976, 82350, 123330, 99.985),
                                 match(123369, 139240, 123125, 107259, 99.912),
                                 match(123369, 139240, 40776, 24910, 99.912)])
    assert row["verdict"] == "more_than_one_copy"
    assert row["fold_back"] == "end 123369-139240 (15872 bp)"
    assert row["copy_length"] == "82349"
    assert row["copies"] == "1.50"               # counted without the reversed piece
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "82349")


def test_fold_back_alone_is_cut_off():
    row = check_and_cut(90000, [match(85001, 90000, 84800, 79801)])
    assert row["verdict"] == "fold_back"
    assert row["fold_back"] == "end 85001-90000 (5000 bp)"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "85000")
    # What is left is one copy, but nothing shows that it is the whole circle.
    assert row["flags"] == "circle_not_shown"


def test_fold_back_at_the_start():
    row = check_and_cut(90000, [match(1, 5000, 10000, 5201)])
    assert row["fold_back"] == "start 1-5000 (5000 bp)"
    assert kept(row) == ("5001", "90000")


def test_fold_backs_at_both_ends_name_both_pieces():
    # Not seen in real contigs so far: a reversed piece at each end. The table must
    # name the two pieces, not the whole contig, and a long inverted repeat between
    # them must still be reported (here 6 kb, so it is flagged as a long repeat).
    row = check_and_cut(100000, [match(1, 5000, 10200, 5201),
                                 match(95001, 100000, 94800, 89801),
                                 match(40001, 46000, 70000, 64001)])
    assert row["verdict"] == "fold_back"
    assert row["fold_back"] == "start 1-5000 (5000 bp) and end 95001-100000 (5000 bp)"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("5001", "95000")
    assert row["longest_internal_repeat"].startswith("6000 bp inverted")
    assert row["flags"] == "long_repeat,circle_not_shown"


def test_a_contig_that_is_one_whole_hairpin_keeps_one_half():
    # The genome (20 kb), 244 bases, and the same genome reversed. BLAST gives the match between
    # the two halves from both sides, so each half looks like the reversed piece of the other.
    # With both set aside, only the 244 bases between them would be left of the genome.
    row = check_and_cut(40244, [match(1, 20000, 40244, 20245)])
    assert row["verdict"] == "fold_back"
    assert row["fold_back"] == "end 20245-40244 (20000 bp)"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "20244")
    assert row["longest_internal_repeat"] == ""
    assert row["flags"] == "circle_not_shown"


def test_a_hairpin_that_turns_round_at_once_keeps_one_half():
    # The same without any base between the halves. BLAST then does not stop at the turning point: it
    # gives one match, and both of its places are the whole contig.
    row = check_and_cut(40000, [match(1, 40000, 40000, 1)])
    assert row["verdict"] == "fold_back"
    assert row["fold_back"] == "end 20001-40000 (20000 bp)"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "20000")
    assert row["longest_internal_repeat"] == ""
    assert row["flags"] == "circle_not_shown"


def test_a_hairpin_whose_match_stops_early_is_still_cut_at_the_turning_point():
    # As above, but the match runs through the turning point and ends 10,000 bases before the other
    # end of the contig; BLAST lists it from both sides. The turning point is still base 20,000.
    row = check_and_cut(40000, [match(1, 30000, 40000, 10001), match(10001, 40000, 30000, 1)])
    assert row["fold_back"] == "end 20001-40000 (20000 bp)"
    assert kept(row) == ("1", "20000")


def test_a_reversed_end_that_follows_at_once_is_a_fold_back():
    # A genome of 80 kb whose last (or first) 5 kb follow again, reversed, without a base between them.
    at_end = check_and_cut(85000, [match(75001, 85000, 85000, 75001)])
    assert at_end["fold_back"] == "end 80001-85000 (5000 bp)"
    assert kept(at_end) == ("1", "80000")
    at_start = check_and_cut(85000, [match(1, 10000, 10000, 1)])
    assert at_start["fold_back"] == "start 1-5000 (5000 bp)"
    assert kept(at_start) == ("5001", "85000")
    # A short stretch that reads the same on both strands can belong to the genome: it is left alone.
    short = check_and_cut(85000, [match(83001, 85000, 85000, 83001)])
    assert (short["verdict"], short["action"]) == ("one_copy", "unchanged")


def test_inverted_repeat_with_a_distant_partner_is_not_a_fold_back():
    # A genuine inverted repeat of the genome that happens to sit at the contig end:
    # its partner lies 50 kb away, not right next to it.
    row = check_and_cut(82212, [match(80213, 82212, 32000, 30001)])
    assert row["verdict"] == "one_copy"
    assert row["fold_back"] == ""
    assert row["longest_internal_repeat"].startswith("2000 bp inverted")
    assert row["action"] == "unchanged"


# ── 5. Illumina mode: only an exact end overlap is removed ────────────────────

def test_illumina_trims_an_exact_end_overlap():
    # B05.10 illumina run: SPAdes closed the circle with a 127 bp overlap.
    row = check_and_cut(82466, [match(1, 127, 82340, 82466)], cuts="exact_end_overlaps")
    assert row["verdict"] == "overlapping_ends"
    assert row["duplicated_bp"] == "127"
    assert row["action"] == "cut_to_one_copy"
    assert kept(row) == ("1", "82339")
    assert row["circle"] == "shown_by_repeat"
    assert row["flags"] == ""


def test_illumina_leaves_an_overlap_whose_ends_differ():
    row = check_and_cut(82466, [match(1, 127, 82340, 82466, 99.213)],
                        cuts="exact_end_overlaps")
    assert row["action"] == "not_cut"
    assert kept(row) == ("1", "82466")
    assert row["flags"] == "end_overlap_not_removed"
    # The note gives the bases a person would keep by hand.
    assert "One copy would be bases 1-82339" in row["note"]


def test_illumina_never_cuts_more_than_one_copy():
    row = check_and_cut(122980, [match(1, 40612, 82370, 122980)], cuts="exact_end_overlaps")
    assert row["verdict"] == "more_than_one_copy"
    assert row["action"] == "not_cut"
    assert row["flags"] == "extra_copy_not_removed"
    assert "in illumina mode" in row["note"]


def test_illumina_never_cuts_a_fold_back():
    row = check_and_cut(90000, [match(85001, 90000, 84800, 79801)], cuts="exact_end_overlaps",
                        circular=None)
    assert row["action"] == "not_cut"
    assert row["flags"] == "reversed_piece_not_removed,circle_not_shown"
    assert "Without it the contig would be bases 1-85000" in row["note"]


# ── 6. The safety-net flags ───────────────────────────────────────────────────

def test_copies_that_differ_by_a_long_insertion_are_flagged_as_a_long_repeat():
    # Copy 1 carries 600 extra bases, more than the shift tolerance (1 % of 30 kb),
    # so the two pieces are not joined and no copy is recognised. The 20 kb repeat
    # that is left is flagged, so that the contig does not pass as one clean copy.
    row = check_and_cut(60600, [match(1, 10000, 30601, 40600),
                                match(10601, 30600, 40601, 60600)])
    assert row["verdict"] == "one_copy"
    assert row["action"] == "unchanged"
    assert row["flags"] == "long_repeat,circle_not_shown"
    assert "20000 bp direct repeat" in row["note"]


def test_several_mitochondrial_contigs_are_flagged():
    row = check_and_cut(82212, [], circular=True, contig_count=2)
    assert row["flags"] == "several_mitochondrial_contigs"


# ── 7. The files and the command line ─────────────────────────────────────────

def test_command_line_writes_one_copy_with_the_header_unchanged(tmp_path):
    genome = random_dna(20000, 1)
    contig = genome + genome[:10000]
    paths = write_inputs(str(tmp_path), [("ptg000029l some description", contig)],
                         {"ptg000029l": [match(1, 10000, 20001, 30000)]},
                         circles={"ptg000029l": "N"})
    rows, records, console = run_cut(str(tmp_path), paths)
    assert len(rows) == 1
    assert list(rows[0].keys()) == mito_copies.TABLE_COLUMNS
    assert rows[0]["action"] == "cut_to_one_copy"
    assert records == [("ptg000029l some description", genome)]
    assert ("[FunFlux] NOTE cut_mitochondria_to_one_copy S1: ptg000029l (30000 bp): "
            "1.50 copies of 20000 bp") in console
    assert "WARNING" not in console
    # The sequence is written 80 bases per line, like the split step's.
    with open(tmp_path / "one_copy.fasta") as handle:
        lines = handle.read().splitlines()
    assert len(lines[1]) == 80


def test_flags_are_printed_as_warnings_and_the_contig_is_left_whole(tmp_path):
    paths = write_inputs(str(tmp_path), [("ptg000011c", "A" * GXU_LENGTH)],
                         {"ptg000011c": GXU_MATCHES}, circles={"ptg000011c": "Y"})
    rows, records, console = run_cut(str(tmp_path), paths)
    assert rows[0]["action"] == "not_cut"
    assert len(records[0][1]) == GXU_LENGTH
    assert "[FunFlux] WARNING cut_mitochondria_to_one_copy S1: ptg000011c: copies_differ:" in console
    assert ("[FunFlux] WARNING cut_mitochondria_to_one_copy S1: ptg000011c: "
            "extra_copy_not_removed:") in console


def test_nuclear_hits_are_read_from_their_table(tmp_path):
    # The same contig, with the nuclear match of copy 1's version in the table (and
    # one weaker match, below NUCLEAR_MINIMUM_IDENTITY, that must not count).
    paths = write_inputs(str(tmp_path), [("ptg000011c", "A" * GXU_LENGTH)],
                         {"ptg000011c": GXU_MATCHES},
                         nuclear_rows=[("ptg000011c", 16639, 17195, 100.0),
                                       ("ptg000011c", 41236, 41793, 88.4)],
                         circles={"ptg000011c": "Y"})
    rows, records, _ = run_cut(str(tmp_path), paths)
    assert rows[0]["nuclear_match"] == "copy1"
    assert (rows[0]["kept_start"], rows[0]["kept_end"]) == ("24598", "49194")
    assert len(records[0][1]) == 24597


def test_empty_inputs_give_empty_outputs(tmp_path):
    paths = write_inputs(str(tmp_path), [])
    rows, records, console = run_cut(str(tmp_path), paths)
    assert rows == []
    assert records == []
    assert ("[FunFlux] NOTE cut_mitochondria_to_one_copy S1: no mitochondrial contig was set "
            "apart") in console


def test_hits_for_an_unknown_contig_stop_with_a_clear_message(tmp_path):
    paths = write_inputs(str(tmp_path), [("contig_a", "A" * 30000)])
    with open(paths["nuclear_hits"], "a") as handle:
        handle.write("contig_b\tnuclear_1\t1\t500\t1\t500\t500\t100.0\t30000\n")
    _, _, console = run_cut(str(tmp_path), paths, expect_success=False)
    assert "[FunFlux] ERROR cut_mitochondria_to_one_copy S1:" in console
    assert "contig_b" in console


def test_short_table_line_stops_with_a_clear_message(tmp_path):
    paths = write_inputs(str(tmp_path), [("contig_a", "A" * 30000)])
    with open(paths["self_hits"], "a") as handle:
        handle.write("contig_a\tcontig_a\t1\t500\n")
    _, _, console = run_cut(str(tmp_path), paths, expect_success=False)
    assert "[FunFlux] ERROR cut_mitochondria_to_one_copy S1:" in console
    assert "expected 9" in console


def test_text_in_a_number_column_stops_with_a_message_that_names_the_file(tmp_path):
    # Nine columns, but the fourth (qend) holds a word: the columns are not the
    # ones the script reads, or not in its order.
    paths = write_inputs(str(tmp_path), [("contig_a", "A" * 30000)])
    with open(paths["self_hits"], "a") as handle:
        handle.write("contig_a\tcontig_a\t1\tX\t1\t500\t500\t100.0\t30000\n")
    _, _, console = run_cut(str(tmp_path), paths, expect_success=False)
    assert "[FunFlux] ERROR cut_mitochondria_to_one_copy S1:" in console
    assert "self_hits.tsv" in console
    assert "text where a number belongs" in console


def test_screen_report_without_its_columns_stops_with_a_clear_message(tmp_path):
    paths = write_inputs(str(tmp_path), [("contig_a", "A" * 30000)])
    with open(paths["screen_report"], "w") as handle:
        handle.write("contig\tlength\ncontig_a\t30000\n")
    _, _, console = run_cut(str(tmp_path), paths, expect_success=False)
    assert "[FunFlux] ERROR cut_mitochondria_to_one_copy S1:" in console
    assert "assembler_circular" in console


# ── 8. With the real blastn ───────────────────────────────────────────────────

def blast_like_the_rule(query_path, subject_path, out_path):
    """Run blastn with the settings of rule cut_mitochondria_to_one_copy."""
    subprocess.run(
        ["blastn", "-task", "megablast", "-query", str(query_path),
         "-subject", str(subject_path), "-dust", "no", "-evalue", "1e-20",
         "-outfmt", BLAST_COLUMNS, "-out", str(out_path)],
        check=True)


def run_real(tmp_path, contig, nuclear, cuts="all"):
    """Write the contig and a nuclear genome, run both BLAST searches as the rule
    does, then the cut. Returns the table row and the written sequence."""
    contigs_path = tmp_path / "uncut.fasta"
    contigs_path.write_text(">mito_1\n" + contig + "\n")
    nuclear_path = tmp_path / "nuclear.fasta"
    nuclear_path.write_text(">nuclear_1\n" + nuclear + "\n")
    paths = {
        "contigs": str(contigs_path),
        "self_hits": str(tmp_path / "self_hits.tsv"),
        "nuclear_hits": str(tmp_path / "nuclear_hits.tsv"),
        "screen_report": str(tmp_path / "screen.tsv"),
    }
    blast_like_the_rule(contigs_path, contigs_path, paths["self_hits"])
    blast_like_the_rule(contigs_path, nuclear_path, paths["nuclear_hits"])
    (tmp_path / "screen.tsv").write_text("contig\tassembler_circular\nmito_1\t\n")
    rows, records, _ = run_cut(str(tmp_path), paths, cuts=cuts)
    return rows[0], records[0][1]


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_one_and_a_half_copies_are_cut_to_the_genome(tmp_path):
    # A made-up 20 kb "genome" (random bases, so no repeats), written as 1.5 copies.
    genome = random_dna(20000, 4242)
    row, sequence = run_real(tmp_path, genome + genome[:10000], random_dna(50000, 7))
    assert row["copy_length"] == "20000"
    assert row["copies"] == "1.50"
    assert row["flags"] == ""
    assert sequence == genome


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_keeps_the_copy_without_nuclear_dna(tmp_path):
    # Like GXU-8616: in copy 1, 600 bp of the genome are replaced by 600 bp of the
    # nuclear genome; copy 2 is the genome as it is. The cut must give copy 2.
    genome = random_dna(20000, 11)
    nuclear = random_dna(50000, 12)
    copy1 = genome[:8000] + nuclear[30000:30600] + genome[8600:]
    row, sequence = run_real(tmp_path, copy1 + genome, nuclear)
    assert row["nuclear_match"] == "copy1"
    assert row["flags"] == "copies_differ"
    assert sequence == genome


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
def test_real_blastn_illumina_overlap_is_trimmed(tmp_path):
    # Like the SPAdes contig of B05.10: the circle closed with a 127 bp overlap.
    genome = random_dna(20000, 21)
    row, sequence = run_real(tmp_path, genome + genome[:127], random_dna(50000, 22),
                             cuts="exact_end_overlaps")
    assert row["verdict"] == "overlapping_ends"
    assert row["action"] == "cut_to_one_copy"
    assert sequence == genome


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn is not installed")
@pytest.mark.parametrize("bases_between", [0, 50, 244, 900])
def test_real_blastn_a_whole_hairpin_keeps_one_half(tmp_path, bases_between):
    # The genome, some other bases (or none), and the same genome reversed. What is kept is the first
    # half: the whole genome, and at most the bases between the two halves behind it.
    genome = random_dna(20000, 31)
    reversed_genome = genome.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    contig = genome + random_dna(bases_between, 32) + reversed_genome
    row, sequence = run_real(tmp_path, contig, random_dna(50000, 33))
    assert row["verdict"] == "fold_back"
    assert row["action"] == "cut_to_one_copy"
    assert sequence.startswith(genome[:19990])
    assert 19990 <= len(sequence) <= 20000 + bases_between

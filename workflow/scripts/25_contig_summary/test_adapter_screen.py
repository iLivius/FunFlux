"""Tests for adapter_screen.py.

What the script does, in one sentence: it turns the BLAST hits of adapter sequences on the
draft contigs into adapter loci (at a contig end or inside a contig) and writes one row per
sample for the Adapters table of the MultiQC report.

The promises these tests pin down:
  * an end hit needs at least 20 bp and 90 % identity within 100 bp of a contig end; 19 bp,
    89 % identity, or 101 bp from the end do not count as an end hit;
  * an internal hit needs at least 28 bp (a whole ONT adapter); 27 bp does not count;
  * hits on the minus strand (BLAST writes their contig coordinates in reverse) are placed
    correctly;
  * overlapping hits of several adapter records form one locus, which names them all, the
    record with the longest match first; a record with several hits counts by its longest one,
    and each locus goes by its own hits;
  * up to five records are all named; of more, the first five are named and the others counted;
  * a rapid barcode block, which matches every rapid record in part, is named after the
    barcode that matches over its whole length, not after the first names by alphabet;
  * the MultiQC row reports the read-level numbers of a trimmed ONT sample and a verdict.

Every test writes a small FASTA and a made-up BLAST table to pytest's temporary folder.

Run: pytest workflow/scripts/25_contig_summary/test_adapter_screen.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adapter_screen as screen

CONTIG_LENGTH = 100_000


def write_contigs(tmp_path, names=("ctg1", "ctg2")):
    # A FASTA of contigs of CONTIG_LENGTH bases each (the screen needs only their names and
    # lengths); returns its path, for --contigs.
    path = tmp_path / "contigs.fasta"
    with open(path, "w") as out:
        for name in names:
            out.write(f">{name}\n{'A' * CONTIG_LENGTH}\n")
    return str(path)


def blast_row(adapter, contig, identity, length, sstart, send, query_length=40):
    # One line of the BLAST table in the column order of rule blast_adapters.
    return "\t".join(str(value) for value in [
        adapter, contig, identity, length, 1, length, sstart, send, 1e-5, 40, query_length, CONTIG_LENGTH,
    ]) + "\n"


def run_screen(tmp_path, rows, choice=None, check=None):
    # Run the script as rule screen_adapters does: on the BLAST rows given, the two test
    # contigs and, when given, a choice and a check file of the read-level steps
    # ("name<TAB>value" lines). Returns the loci table as a list of dicts (one per locus)
    # and the MultiQC file as a list of lines.
    blast = tmp_path / "blast.tsv"
    blast.write_text("".join(rows))
    arguments = [
        "--blast", str(blast), "--contigs", write_contigs(tmp_path), "--sample", "S1",
        "--out", str(tmp_path / "loci.tsv"), "--out-mqc", str(tmp_path / "mqc.tsv"),
    ]
    if choice:
        choice_path = tmp_path / "choice.tsv"
        choice_path.write_text("".join(f"{k}\t{v}\n" for k, v in choice.items()))
        arguments += ["--read-choice", str(choice_path)]
    if check:
        check_path = tmp_path / "check.tsv"
        check_path.write_text("".join(f"{k}\t{v}\n" for k, v in check.items()))
        arguments += ["--read-check", str(check_path)]
    screen.main(arguments)
    lines = (tmp_path / "loci.tsv").read_text().strip().split("\n")
    header = lines[0].split("\t")
    loci = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    mqc = (tmp_path / "mqc.tsv").read_text().strip().split("\n")
    return loci, mqc


# ── End hits ──

def test_an_end_hit_of_20_bp_at_90_percent_counts(tmp_path):
    loci, _ = run_screen(tmp_path, [blast_row("NB24", "ctg1", 90.0, 20, 51, 70)])
    assert len(loci) == 1
    assert loci[0]["position"] == "end"
    assert loci[0]["distance_to_end"] == "50"


def test_shorter_or_less_similar_end_hits_do_not_count(tmp_path):
    # 19 bp at the very end of the contig; 30 bp, 50 bp from the end, but 89 % identical.
    rows = [
        blast_row("NB24", "ctg1", 95.0, 19, 1, 19),
        blast_row("NB24", "ctg1", 89.0, 30, 51, 80),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert loci == []


def test_a_hit_101_bp_from_the_end_is_judged_as_internal(tmp_path):
    # Starts at base 102: 101 bases lie before it, so it is an internal hit and 25 bp is too short.
    loci, _ = run_screen(tmp_path, [blast_row("NB24", "ctg1", 100.0, 25, 102, 126)])
    assert loci == []


def test_a_minus_strand_hit_at_the_right_end_is_placed_correctly(tmp_path):
    loci, _ = run_screen(tmp_path, [blast_row("ONT_adapter_top", "ctg2", 100.0, 28, CONTIG_LENGTH, CONTIG_LENGTH - 27)])
    assert loci[0]["start"] == str(CONTIG_LENGTH - 27)
    assert loci[0]["end"] == str(CONTIG_LENGTH)
    assert loci[0]["distance_to_end"] == "0"


# ── Internal hits ──

def test_an_internal_hit_needs_a_whole_adapter(tmp_path):
    rows = [
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 50_001, 50_028),
        blast_row("ONT_adapter_top", "ctg2", 100.0, 27, 50_001, 50_027),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert [(locus["contig"], locus["position"]) for locus in loci] == [("ctg1", "internal")]


# ── Merging ──

def test_overlapping_hits_form_one_locus_naming_every_adapter(tmp_path):
    rows = [
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 5, 32),
        blast_row("ONT_native_barcode_NB24", "ctg1", 100.0, 40, 33, 72),
        blast_row("S1_trim_1", "ctg1", 100.0, 68, 5, 72),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert len(loci) == 1
    assert loci[0]["start"] == "5" and loci[0]["end"] == "72"
    assert loci[0]["longest_hit"] == "68"
    # The longest match first: the sequence trimmed from the sample's reads (68 bp), then the
    # barcode block (40 bp), then the adapter (28 bp).
    assert loci[0]["adapters"] == "S1_trim_1,ONT_native_barcode_NB24,ONT_adapter_top"


def test_a_rapid_block_is_named_after_the_barcode_that_matches_in_full(tmp_path):
    # A rapid barcode block (90 bp) at a contig start, here that of barcode RB95. Its own record
    # matches over the whole 90 bp. Every other rapid record matches too, but only over the
    # 50 bp that all rapid blocks share behind the barcode, and the record of that sequence
    # alone matches as well. (This table is simplified: BLAST lengthens about a quarter of
    # these matches by 1 to 6 bp, where the end of the barcode happens to agree, so a real
    # list goes on with such barcodes, RB82 and RB05 here, and not with RB01.) The names are
    # listed by the length of their match, so RB95 comes first; by alphabet the list would
    # name RB01 to RB04, which are not there, and not RB95.
    rows = [blast_row("ONT_rapid_barcode_RB95", "ctg1", 100.0, 90, 31, 120, query_length=90)]
    for number in range(1, 9):
        rows.append(blast_row(f"ONT_rapid_barcode_RB{number:02d}", "ctg1", 100.0, 50, 71, 120, query_length=90))
    rows.append(blast_row("ONT_rapid_barcode_3prime_flank", "ctg1", 100.0, 50, 71, 120, query_length=50))
    loci, _ = run_screen(tmp_path, rows)
    assert len(loci) == 1
    assert loci[0]["longest_hit"] == "90"
    assert loci[0]["adapters"] == (
        "ONT_rapid_barcode_RB95,ONT_rapid_barcode_3prime_flank,ONT_rapid_barcode_RB01,"
        "ONT_rapid_barcode_RB02,ONT_rapid_barcode_RB03 and 5 more"
    )


def test_a_record_with_two_hits_in_a_locus_counts_by_its_longer_one(tmp_path):
    # The adapter record matches twice in one locus, over 20 and over 28 bp, and the barcode
    # record over 24 bp between them: the adapter is listed first, by its longer hit.
    rows = [
        blast_row("ONT_adapter_top", "ctg1", 100.0, 20, 1, 20),
        blast_row("ONT_native_barcode_NB24", "ctg1", 100.0, 24, 21, 44),
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 45, 72),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert len(loci) == 1
    assert loci[0]["adapters"] == "ONT_adapter_top,ONT_native_barcode_NB24"


def test_a_record_counts_by_its_longest_hit_wherever_it_lies_and_hits_do_not_add_up(tmp_path):
    # The adapter record matches twice in one locus: over 28 bp first, over 20 bp last. A
    # barcode record matches once over 24 bp and the trimmed sequence once over 40 bp. The
    # adapter counts with 28: behind the 40 (its two hits are not added up to 48) and before
    # the 24 (its last hit, 20 bp, is not the one that counts).
    rows = [
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 1, 28),
        blast_row("ONT_native_barcode_NB24", "ctg1", 100.0, 24, 29, 52),
        blast_row("S1_trim_1", "ctg1", 100.0, 40, 53, 92),
        blast_row("ONT_adapter_top", "ctg1", 100.0, 20, 93, 112),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert len(loci) == 1
    assert loci[0]["adapters"] == "S1_trim_1,ONT_adapter_top,ONT_native_barcode_NB24"


def test_five_names_are_all_listed_and_a_sixth_is_counted(tmp_path):
    # Five records match one locus: all five are named, the longest match first, and no
    # "and N more" follows. With a sixth record the first five are named and one is counted.
    lengths = {"REC_a": 21, "REC_b": 25, "REC_c": 23, "REC_d": 24, "REC_e": 22}
    rows = [blast_row(name, "ctg1", 100.0, length, 1, length) for name, length in lengths.items()]
    loci, _ = run_screen(tmp_path, rows)
    assert loci[0]["adapters"] == "REC_b,REC_d,REC_c,REC_e,REC_a"
    rows.append(blast_row("REC_f", "ctg1", 100.0, 20, 1, 20))
    loci, _ = run_screen(tmp_path, rows)
    assert loci[0]["adapters"] == "REC_b,REC_d,REC_c,REC_e,REC_a and 1 more"


def test_each_locus_orders_its_names_by_its_own_hits(tmp_path):
    # Two loci on one contig hold the same two records: the adapter matches longer in the
    # first, the barcode longer in the second. Each locus lists its own longest match first.
    rows = [
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 1, 28),
        blast_row("ONT_native_barcode_NB24", "ctg1", 100.0, 20, 5, 24),
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 50_001, 50_028),
        blast_row("ONT_native_barcode_NB24", "ctg1", 100.0, 40, 50_001, 50_040),
    ]
    loci, _ = run_screen(tmp_path, rows)
    assert [locus["adapters"] for locus in loci] == [
        "ONT_adapter_top,ONT_native_barcode_NB24",
        "ONT_native_barcode_NB24,ONT_adapter_top",
    ]


# ── The MultiQC row ──

def test_the_mqc_row_reports_the_reads_and_a_clean_verdict(tmp_path):
    choice = {"setting": "detect", "percent_with_adapter": "38.56", "published_barcodes": "NB24 87.0 %",
              "summary": "adapter + native barcode NB24 (68 bp)"}
    check = {"percent_with_adapter": "0.12"}
    loci, mqc = run_screen(tmp_path, [], choice=choice, check=check)
    assert loci == []
    assert mqc[0] == "# id: adapter_screen"
    assert mqc[-1].split("\t") == [
        "S1", "38.56", "0.12", "NB24 87.0 %", "adapter + native barcode NB24 (68 bp)", "0", "0",
        "none of the listed adapters found",
    ]


def test_the_mqc_row_of_an_untrimmed_sample_counts_the_loci(tmp_path):
    rows = [
        blast_row("NB24", "ctg1", 100.0, 40, 1, 40),
        blast_row("NB24", "ctg2", 100.0, 40, CONTIG_LENGTH - 39, CONTIG_LENGTH),
        blast_row("ONT_adapter_top", "ctg2", 100.0, 28, 40_000, 40_027),
    ]
    _, mqc = run_screen(tmp_path, rows)
    assert mqc[-1].split("\t") == [
        "S1", "NA", "NA", "NA", "reads not trimmed by FunFlux", "2", "1",
        "adapter at 2 contig ends; 1 adapter match inside contigs to check",
    ]


def test_two_loci_at_one_contig_end_count_as_one_end(tmp_path):
    # Two separate loci near the start of ctg1 (more than 10 bp apart): one contig end with adapter.
    rows = [
        blast_row("NB24", "ctg1", 100.0, 40, 1, 40),
        blast_row("ONT_adapter_top", "ctg1", 100.0, 28, 61, 88),
    ]
    loci, mqc = run_screen(tmp_path, rows)
    assert len(loci) == 2
    assert mqc[-1].split("\t")[5] == "1"

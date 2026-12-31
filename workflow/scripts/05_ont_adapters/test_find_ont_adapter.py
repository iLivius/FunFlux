"""Tests for find_ont_adapter.py.

What the script does, in one sentence: it finds the Oxford Nanopore adapter and the barcode
block at the start of ONT reads, decides which sequence fastplong removes, and later counts how
many trimmed reads still carry the adapter.

The promises these tests pin down:
  * native-barcoded reads give the adapter + the 40 bp barcode block (68 bp), with fastplong's
    read splitting on, and the barcode is named from ONT's published list (NB24); reads without
    barcodes give the adapter alone, with splitting off;
  * a rapid barcode is named too, and its 90 bp block is found to the base;
  * a read whose barcode carries a few basecalling errors still counts for that barcode;
  * several published barcodes in one file are all trimmed (fastplong gets every sequence in both
    orientations through -a), with a NOTE when two or more are common; a rare second barcode is
    trimmed without a NOTE;
  * barcodes that ONT does not publish are trimmed as found in the reads, with a NOTE; several of
    them give the shared part only, with a NOTE;
  * reads that are already trimmed give -A (fastplong copies them unchanged);
  * the adapter is found even when only the last part of the file carries it (fastplong's own
    guess looks only at the first reads);
  * a telomere repeat is never chosen: not at read starts without adapter (either strand), and
    not as the block after the adapter;
  * a barcode block with no adapter in front is trimmed on its own, and a rapid one is named as
    rapid although its 24 bp barcode equals a native one;
  * such a block is still found when its flank differs from the published one (in up to a
    quarter of its bases) or when the read begins inside the flank (at least half of it left; a
    quarter of the bases left, rounded down, may differ), and the block trimmed is then the
    published one; more differing bases, less flank, or a barcode with no flank at all, and the
    read does not count;
  * a misread barcode between exact flanks counts for the published block too;
  * only the first 150 bp of a read are searched for a block, and a short read that ends inside
    the block, behind the barcode, still counts;
  * a block with no adapter in front is trimmed when it is found in at least 1 % of the reads
    and in at least 10 reads, each barcode on its own: two rapid barcodes above 1 % are both
    trimmed, the more common one first, and a rare one beside a common one is left;
  * two or more trimmed barcodes with no adapter in front get the same NOTE as behind the
    adapter when each holds at least 10 % of the reads that start with a block (the reads of
    untrimmed blocks count in that total); a barcode that ONT does not publish counts too, as
    "an unnamed barcode"; a rare second one is trimmed without a NOTE;
  * when at least 1 % of the reads start with a barcode block but no block is in enough reads,
    nothing is trimmed: the summary line says so, and the choice file and a NOTE name the three
    most common published barcodes (blocks around a barcode that ONT does not publish are
    passed over); with fewer than 1 % there is no NOTE, and every text is that of reads with
    no block;
  * where the adapter decides, reads whose adapter is misread add to the count of blocks with no
    adapter in front and change nothing else;
  * a block around a barcode that ONT does not publish needs exact flanks, and is trimmed as
    found (a rapid one with the whole 50 bp sequence behind the barcode); without the published
    list, every block does;
  * the scan table counts the reads with the adapter, and those with a block and no adapter,
    row by row;
  * a sequence given in the configuration is used as it is;
  * the check counts the reads that still start with the adapter and, when the trimmed sequence
    is longer than the adapter, those that still hold its last 20 bp in their first 150 bp (a
    count of 0 is printed too); either count above 1 % gives a NOTE, one NOTE at most.

Every test writes made-up reads to pytest's temporary folder (tmp_path). The genome parts of
the reads are random sequence from a seeded generator, so every run sees the same reads. The
barcode list is the one FunFlux ships, workflow/data/adapters/ont_chtd.fasta.

Run: pytest workflow/scripts/05_ont_adapters/test_find_ont_adapter.py
"""

import gzip
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import find_ont_adapter as foa

BARCODE_LIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "adapters", "ont_chtd.fasta")
ADAPTER = foa.ADAPTER
# Native barcode NB24 with its flanks, as in the public B05.10 reads (ONT Chemistry Technical
# Document, section 14).
NB24_BLOCK = "AAGGTTAA" + "GCATAGTTCTGCATGATGGGTTAG" + "CAGCACCT"
NB01_BLOCK = "AAGGTTAA" + "CACAAAGACACCGACAACTTTCTT" + "CAGCACCT"
# Rapid barcode RB05 with its flanks: GCTTGGGTGTTTAACC, the barcode, the 50 bp sequence after it.
RB05_BLOCK = "GCTTGGGTGTTTAACC" + "CTTGTCCAGGGTTTGTGTAACCTT" + foa.RAPID_TAIL
# Made-up barcodes that ONT does not publish, between the native flanks.
UNKNOWN_BLOCK_1 = "AAGGTTAA" + "ACGTACGTTTGGCCAAGGTTCCAA" + "CAGCACCT"
UNKNOWN_BLOCK_2 = "AAGGTTAA" + "TTTTGGGGCCCCAAAATTGCATGC" + "CAGCACCT"
# The first made-up barcode again, between the rapid flank and the 50 bp sequence after it.
UNKNOWN_RAPID_BLOCK = "GCTTGGGTGTTTAACC" + "ACGTACGTTTGGCCAAGGTTCCAA" + foa.RAPID_TAIL
TELOMERE = "CCCTAA" * 12


def genome(generator, length):
    # Random sequence standing in for genomic DNA, from the test's seeded generator
    # (random.Random(n)), so that every run of the tests builds the same reads.
    return "".join(generator.choice("ACGT") for _ in range(length))


def misread(sequence, positions):
    # The sequence with the bases at the given positions changed (A<->C, G<->T), as basecalling
    # errors would change them.
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}
    bases = list(sequence)
    for position in positions:
        bases[position] = other[bases[position]]
    return "".join(bases)


def write_fastq(path, sequences, compress=False):
    # One FASTQ record per sequence, with a constant quality line of the same length.
    opener = gzip.open if compress else open
    with opener(path, "wt") as out:
        for number, sequence in enumerate(sequences):
            out.write(f"@read{number}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    return str(path)


def run_scan(tmp_path, reads_path, setting="detect", barcode_list=BARCODE_LIST):
    # Run the scan subcommand and return the choice file, the options line and the sequence FASTA.
    outputs = {name: str(tmp_path / name) for name in ("scan.tsv", "choice.tsv", "options.txt", "construct.fasta")}
    foa.main([
        "scan", "--reads", reads_path, "--setting", setting, "--sample", "S1",
        "--barcode-list", barcode_list,
        "--out-scan", outputs["scan.tsv"], "--out-choice", outputs["choice.tsv"],
        "--out-options", outputs["options.txt"], "--out-sequence", outputs["construct.fasta"],
    ])
    choice = foa.read_key_values(outputs["choice.tsv"])
    with open(outputs["options.txt"]) as handle:
        options = handle.read().strip()
    with open(outputs["construct.fasta"]) as handle:
        construct_fasta = handle.read()
    return choice, options, construct_fasta


# ── The decision ──

def test_native_barcoded_reads_give_adapter_plus_barcode_block(tmp_path):
    generator = random.Random(1)
    reads = [genome(generator, 7) + ADAPTER + NB24_BLOCK + genome(generator, 400) for _ in range(300)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequence"] == ADAPTER + NB24_BLOCK
    assert choice["trimmed_length"] == "68"
    assert options == "-s " + ADAPTER + NB24_BLOCK
    assert choice["chimera_splitting"] == "on"
    assert choice["published_barcodes"] == "NB24 100.0 %"
    assert choice["summary"] == "adapter + native barcode NB24 (68 bp)"
    # Both orientations, because fastplong's -a does not add the reverse complement itself.
    assert ADAPTER + NB24_BLOCK in construct_fasta
    assert foa.reverse_complement(ADAPTER + NB24_BLOCK) in construct_fasta


def test_reads_without_barcodes_give_the_adapter_alone_with_splitting_off(tmp_path):
    generator = random.Random(2)
    reads = [genome(generator, 5) + ADAPTER + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["block"] == "none"
    assert options == "-s " + ADAPTER + " --disable_chimera_splitting"


def test_trimmed_reads_are_passed_through(tmp_path):
    generator = random.Random(3)
    reads = [genome(generator, 400) for _ in range(300)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["trimmed_sequence"] == "none"
    assert construct_fasta == ""


def test_adapter_only_in_the_last_part_of_the_file_is_found(tmp_path):
    # 80 % trimmed reads first, then untrimmed ones: fastplong's own guess would see only the first.
    generator = random.Random(4)
    reads = [genome(generator, 400) for _ in range(400)]
    reads += [genome(generator, 6) + ADAPTER + NB24_BLOCK + genome(generator, 400) for _ in range(100)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq.gz", reads, compress=True))
    assert options == "-s " + ADAPTER + NB24_BLOCK
    assert choice["percent_with_adapter"] == "20.00"


def test_telomere_at_read_starts_is_never_chosen(tmp_path):
    # Trimmed reads from chromosome ends start with the telomere repeat: no adapter, nothing to trim.
    generator = random.Random(5)
    reads = [TELOMERE + genome(generator, 400) for _ in range(300)]
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"


def test_a_telomere_after_the_adapter_is_not_added_as_a_block(tmp_path):
    generator = random.Random(6)
    reads = [genome(generator, 5) + ADAPTER + TELOMERE + genome(generator, 300) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["block"] == "none"
    assert options == "-s " + ADAPTER + " --disable_chimera_splitting"


def test_several_published_barcodes_are_all_trimmed_with_a_note(tmp_path, capsys):
    generator = random.Random(7)
    reads = [genome(generator, 5) + ADAPTER + NB24_BLOCK + genome(generator, 300) for _ in range(160)]
    reads += [genome(generator, 5) + ADAPTER + NB01_BLOCK + genome(generator, 300) for _ in range(140)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    # The more common barcode goes to -s; both go to the FASTA that fastplong reads with -a.
    assert options == "-s " + ADAPTER + NB24_BLOCK
    assert choice["trimmed_sequences"] == "2"
    for block in (NB24_BLOCK, NB01_BLOCK):
        assert ADAPTER + block in construct_fasta
        assert foa.reverse_complement(ADAPTER + block) in construct_fasta
    assert choice["published_barcodes"] == "NB24 53.3 %, NB01 46.7 %"
    assert "2 barcodes" in capsys.readouterr().out


def test_a_rare_second_barcode_is_trimmed_without_a_note(tmp_path, capsys):
    # 3 % of the reads carry a neighbouring sample's barcode, as after demultiplexing.
    generator = random.Random(13)
    reads = [genome(generator, 5) + ADAPTER + NB24_BLOCK + genome(generator, 300) for _ in range(388)]
    reads += [genome(generator, 5) + ADAPTER + NB01_BLOCK + genome(generator, 300) for _ in range(12)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + ADAPTER + NB24_BLOCK
    assert ADAPTER + NB01_BLOCK in construct_fasta
    assert "NOTE" not in capsys.readouterr().out


def test_a_barcode_with_basecalling_errors_still_counts(tmp_path):
    # Two of the 24 barcode bases changed in every read: still NB24, at most 3 may differ.
    generator = random.Random(14)
    damaged = list(NB24_BLOCK)
    for position in (10, 20):   # both inside the barcode, which spans positions 8 to 31
        damaged[position] = "G" if damaged[position] == "T" else "T"
    damaged = "".join(damaged)
    assert foa.mismatches(damaged, NB24_BLOCK) == 2
    reads = [genome(generator, 5) + ADAPTER + damaged + genome(generator, 300) for _ in range(300)]
    choice, _, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["published_barcodes"] == "NB24 100.0 %"
    # The block trimmed is the one in the reads, damaged bases and all.
    assert choice["trimmed_sequence"] == ADAPTER + damaged


def test_a_rapid_barcode_is_named_and_its_block_found_to_the_base(tmp_path):
    # The layout of ONT's document, the whole adapter and then the rapid block. The public
    # rapid-kit reads looked at so far show only the first part of the adapter, so this test is
    # about the length of the block: 90 bp, which is not a multiple of 4.
    generator = random.Random(15)
    reads = [genome(generator, 6) + ADAPTER + RB05_BLOCK + genome(generator, 300) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    # 90 bp: the lengths are tried in steps of 4 (88) and then one base at a time.
    assert choice["trimmed_sequence"] == ADAPTER + RB05_BLOCK
    assert choice["summary"] == "adapter + rapid barcode RB05 (118 bp)"


def test_an_unpublished_barcode_is_trimmed_as_found_with_a_note(tmp_path, capsys):
    generator = random.Random(16)
    reads = [genome(generator, 5) + ADAPTER + UNKNOWN_BLOCK_1 + genome(generator, 300) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + ADAPTER + UNKNOWN_BLOCK_1
    assert choice["published_barcodes"] == "none found"
    assert "not in ONT's published list" in capsys.readouterr().out


def test_several_unpublished_barcodes_give_the_shared_part_and_a_note(tmp_path, capsys):
    generator = random.Random(17)
    reads = [genome(generator, 5) + ADAPTER + UNKNOWN_BLOCK_1 + genome(generator, 300) for _ in range(150)]
    reads += [genome(generator, 5) + ADAPTER + UNKNOWN_BLOCK_2 + genome(generator, 300) for _ in range(150)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequence"] == ADAPTER + "AAGGTTAA"
    assert "--disable_chimera_splitting" in options
    assert "only the part they share is trimmed" in capsys.readouterr().out


def test_without_the_list_the_block_is_still_trimmed_and_nothing_is_named(tmp_path, capsys):
    generator = random.Random(18)
    reads = [genome(generator, 7) + ADAPTER + NB24_BLOCK + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads), barcode_list="")
    assert options == "-s " + ADAPTER + NB24_BLOCK
    assert choice["published_barcodes"] == "none found"
    assert "NOTE" not in capsys.readouterr().out


def test_a_rapid_block_without_adapter_is_named_as_rapid(tmp_path):
    # RB20's 24 bp barcode equals NB20's: the flanks must decide, and the summary say "rapid".
    generator = random.Random(19)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    assert barcodes["RB20"]["barcode"] == barcodes["NB20"]["barcode"]
    reads = [genome(generator, 4) + barcodes["RB20"]["block"] + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["summary"] == "rapid barcode RB20, with no adapter in front (90 bp)"
    assert choice["published_barcodes"] == "RB20 100.0 % of all reads, no adapter"


def test_the_shipped_list_holds_the_published_barcodes():
    barcodes = foa.read_barcode_list(BARCODE_LIST)
    names = {barcode["name"]: barcode for barcode in barcodes}
    assert len(barcodes) == 192
    assert names["NB24"]["block"] == NB24_BLOCK
    assert names["RB05"]["block"] == RB05_BLOCK
    # find_barcode_block() compares the bases in front of a barcode with BARCODE_FLANK: every
    # published block must begin with the flank of its kit, and go on with its barcode. A typing
    # error in one of the two flanks would otherwise only make the search a little stricter.
    for barcode in barcodes:
        assert barcode["block"].startswith(foa.BARCODE_FLANK[barcode["kind"]] + barcode["barcode"])


def test_a_barcode_block_without_adapter_is_trimmed_on_its_own(tmp_path):
    generator = random.Random(8)
    reads = [genome(generator, 4) + NB24_BLOCK + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequence"] == NB24_BLOCK
    assert options == "-s " + NB24_BLOCK + " --disable_chimera_splitting"


# ── A barcode block with no adapter in front, read less than perfectly ──

def test_a_rapid_block_with_a_misread_flank_is_found_and_the_published_block_trimmed(tmp_path):
    # As in rapid-kit reads: some 30 bases that differ from read to read, then the block. Its
    # first four flank bases differ from the published flank, as they do in many real reads,
    # and two of its barcode bases are read wrongly. RB20's barcode equals NB20's, so the
    # flank must still tell the kit.
    generator = random.Random(20)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    rb20_block = barcodes["RB20"]["block"]
    in_the_reads = misread(rb20_block, [0, 1, 2, 3, 20, 30])
    reads = [genome(generator, 28) + in_the_reads + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["reads_with_barcode_block_only"] == "300"
    assert choice["summary"] == "rapid barcode RB20, with no adapter in front (90 bp)"
    assert choice["trimmed_sequence"] == rb20_block
    assert options == "-s " + rb20_block


def test_misread_blocks_count_towards_the_one_percent(tmp_path):
    # 20 of 2,000 reads (1 %) start with a native block whose flank has two wrong bases: trimmed.
    # With 19 of 2,000 (0.95 %) nothing is trimmed (-A), although more than 10 reads carry it.
    generator = random.Random(21)
    with_block = genome(generator, 12) + misread(NB24_BLOCK, [1, 6])
    for carriers, expected in ((20, "-s " + NB24_BLOCK + " --disable_chimera_splitting"), (19, "-A")):
        reads = [with_block + genome(generator, 400) for _ in range(carriers)]
        reads += [genome(generator, 400) for _ in range(2000 - carriers)]
        _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
        assert options == expected


def test_a_published_barcode_without_its_flank_does_not_count(tmp_path):
    # The 24 bp of RB05 without the flank: a barcode alone is not a barcode block. In front of it
    # stand the 16 flank bases with every one of them changed, so that the result does not hang
    # on what the random bases happen to be.
    generator = random.Random(22)
    rb05 = RB05_BLOCK[16:40]
    no_flank = misread(RB05_BLOCK[:16], range(16))
    reads = [genome(generator, 24) + no_flank + rb05 + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["reads_with_barcode_block_only"] == "0"


def test_an_unpublished_barcode_without_adapter_needs_exact_flanks(tmp_path):
    generator = random.Random(23)
    reads = [genome(generator, 4) + UNKNOWN_BLOCK_1 + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + UNKNOWN_BLOCK_1 + " --disable_chimera_splitting"
    assert choice["summary"] == "a barcode not in ONT's published list, with no adapter in front (40 bp)"
    # One wrong flank base, and nothing is left to recognise the block by.
    reads = [genome(generator, 4) + misread(UNKNOWN_BLOCK_1, [3]) + genome(generator, 400) for _ in range(300)]
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"


def test_without_the_list_a_block_without_adapter_needs_exact_flanks(tmp_path):
    # No published barcodes to go by: NB24 is then a barcode like any other, found between exact
    # flanks and lost with one wrong flank base.
    generator = random.Random(28)
    reads = [genome(generator, 4) + NB24_BLOCK + genome(generator, 400) for _ in range(300)]
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads), barcode_list="")
    assert options == "-s " + NB24_BLOCK + " --disable_chimera_splitting"
    reads = [genome(generator, 4) + misread(NB24_BLOCK, [1]) + genome(generator, 400) for _ in range(300)]
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads), barcode_list="")
    assert options == "-A"


def test_two_rapid_barcodes_without_adapter_are_both_trimmed(tmp_path, capsys):
    # As in the public yeast reads ERR17348184: two rapid barcodes in one file, each in more than
    # 1 % of the reads. Here the first four flank bases differ from the published flank in
    # every read that carries one. Both barcodes are common among the reads that start with a
    # block (60 % and 40 %), so the file may hold two samples: a NOTE says so.
    generator = random.Random(25)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    rb95_block = barcodes["RB95"]["block"]
    rb96_block = barcodes["RB96"]["block"]
    reads = [genome(generator, 25) + misread(rb95_block, [0, 1, 2, 3]) + genome(generator, 400) for _ in range(30)]
    reads += [genome(generator, 25) + misread(rb96_block, [0, 1, 2, 3]) + genome(generator, 400) for _ in range(20)]
    reads += [genome(generator, 400) for _ in range(950)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    # The more common barcode goes to -s; both go to the FASTA that fastplong reads with -a.
    assert options == "-s " + rb95_block
    assert choice["trimmed_sequences"] == "2"
    assert choice["summary"] == (
        "2 sequences: rapid barcode RB95, with no adapter in front; "
        "rapid barcode RB96, with no adapter in front"
    )
    assert choice["published_barcodes"] == "RB95 3.0 % of all reads, no adapter, RB96 2.0 % of all reads, no adapter"
    for block in (rb95_block, rb96_block):
        assert block in construct_fasta
        assert foa.reverse_complement(block) in construct_fasta
    printed = capsys.readouterr().out
    assert (
        "NOTE find_ont_adapter S1: the reads carry 2 barcodes with no adapter in front, each in at least 10% "
        "of the reads that start with a barcode block (RB95 60.0 %, RB96 40.0 %); all of them are trimmed."
    ) in printed
    assert "demultiplex the reads" in printed
    assert "demultiplex the reads" in choice["note"]


def test_an_unpublished_barcode_counts_for_the_note_as_an_unnamed_barcode(tmp_path):
    # A block around a barcode ONT does not publish (30 reads) beside RB05 (20 reads): both are
    # trimmed and both are common, and the NOTE shows the first as "an unnamed barcode".
    generator = random.Random(42)
    reads = [genome(generator, 25) + UNKNOWN_RAPID_BLOCK + genome(generator, 300) for _ in range(30)]
    reads += [genome(generator, 25) + RB05_BLOCK + genome(generator, 300) for _ in range(20)]
    reads += [genome(generator, 300) for _ in range(950)]
    choice, _, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequences"] == "2"
    assert "the reads carry 2 barcodes with no adapter in front" in choice["note"]
    assert "(an unnamed barcode 60.0 %, RB05 40.0 %)" in choice["note"]


def test_blocks_behind_a_misread_adapter_change_the_count_and_not_the_decision(tmp_path):
    # As in the public B05.10 reads: most reads hold the adapter, so the adapter decides. A read
    # whose adapter is misread in its 20 bp core starts, for the scan, with a block and no
    # adapter; with a misread flank base as well, it is counted since the flank need not be exact.
    generator = random.Random(26)
    misread_adapter = misread(ADAPTER, [10])   # position 10 lies in the core (positions 7 to 26)
    assert foa.ADAPTER_CORE not in misread_adapter
    reads = [genome(generator, 6) + ADAPTER + NB24_BLOCK + genome(generator, 400) for _ in range(200)]
    reads += [genome(generator, 6) + misread_adapter + misread(NB24_BLOCK, [0]) + genome(generator, 400)
              for _ in range(100)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["reads_with_adapter"] == "200"
    assert choice["reads_with_barcode_block_only"] == "100"
    assert choice["summary"] == "adapter + native barcode NB24 (68 bp)"
    assert options == "-s " + ADAPTER + NB24_BLOCK


def test_the_other_telomere_strand_is_not_taken_for_a_native_flank(tmp_path):
    # TTAGGG repeats hold AGGGTTAG, which differs from the native flank AAGGTTAA at only two of
    # its eight bases, so the flank test alone would pass all along a telomere. The barcode
    # behind the flank is what counts, and no published barcode resembles the repeat. The reads
    # begin at each of the six positions of the repeat unit, to cover every phase.
    generator = random.Random(29)
    other_strand = "TTAGGG" * 40
    reads = []
    for phase in range(6):
        reads += [other_strand[phase:] + genome(generator, 300) for _ in range(50)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["reads_with_barcode_block_only"] == "0"


def test_a_misread_barcode_between_exact_flanks_counts_for_the_published_block(tmp_path):
    # The flanks are read without error, but one barcode base is wrong, a different one in each
    # of 24 reads: 24 different blocks in the reads. All of them count for the block as ONT
    # publishes it (24 of 1,000 reads, 2.4 %), and that block is trimmed. Counted as found, each
    # block would be seen once and none would reach 1 % of the reads. Native (the barcode begins
    # at base 8 of the block) and rapid (at base 16).
    generator = random.Random(30)
    for block, barcode_start, name in ((NB24_BLOCK, 8, "NB24"), (RB05_BLOCK, 16, "RB05")):
        reads = [genome(generator, 20) + misread(block, [barcode_start + number]) + genome(generator, 400)
                 for number in range(24)]
        reads += [genome(generator, 400) for _ in range(976)]
        choice, _, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
        assert choice["reads_with_barcode_block_only"] == "24"
        assert choice["trimmed_sequence"] == block
        assert choice["published_barcodes"] == name + " 2.4 % of all reads, no adapter"


def test_an_unpublished_rapid_barcode_without_adapter_is_trimmed_with_the_whole_50_bp(tmp_path):
    # A barcode that ONT does not publish, between the rapid flank and the 50 bp sequence. The
    # exact pattern asks for the first 16 bp of the 50 only; the block trimmed holds all 50 (90 bp).
    generator = random.Random(31)
    reads = [genome(generator, 25) + UNKNOWN_RAPID_BLOCK + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + UNKNOWN_RAPID_BLOCK
    assert choice["summary"] == "a barcode not in ONT's published list, with no adapter in front (90 bp)"
    # One wrong flank base, and nothing is left to recognise the block by.
    reads = [genome(generator, 25) + misread(UNKNOWN_RAPID_BLOCK, [3]) + genome(generator, 400) for _ in range(300)]
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"


def test_a_block_beyond_the_first_150_bp_does_not_count(tmp_path):
    # Only the start of a read is searched. A block 200 bases into the read (two molecules joined
    # into one read, for example) does not make the read start with a block: native in half of
    # the reads, rapid in the other half.
    generator = random.Random(33)
    reads = [genome(generator, 200) + NB24_BLOCK + genome(generator, 400) for _ in range(150)]
    reads += [genome(generator, 200) + RB05_BLOCK + genome(generator, 400) for _ in range(150)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["reads_with_barcode_block_only"] == "0"


def test_a_short_read_that_ends_inside_the_block_still_counts(tmp_path):
    # As in the public yeast reads ERR17348184, where most reads that start with a block are
    # fragments of about 100 bp: the read ends inside the 50 bp sequence behind the barcode. The
    # flank and the barcode are there, so the read counts, and the block trimmed is the whole
    # published one (90 bp). Here: 25 bases, then the first 70 bases of the block, with four
    # flank bases misread.
    generator = random.Random(37)
    reads = [genome(generator, 25) + misread(RB05_BLOCK, [0, 1, 2, 3])[:70] for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["reads_with_barcode_block_only"] == "300"
    assert options == "-s " + RB05_BLOCK


def test_fewer_than_ten_reads_with_a_block_are_not_enough(tmp_path):
    # 9 of 300 reads (3 %) start with a block: more than 1 %, but a block must also be found in
    # at least 10 reads, so nothing is trimmed (-A). With 10 of 300 it is.
    generator = random.Random(34)
    with_block = genome(generator, 12) + misread(NB24_BLOCK, [1, 6])
    for carriers, expected in ((9, "-A"), (10, "-s " + NB24_BLOCK + " --disable_chimera_splitting")):
        reads = [with_block + genome(generator, 400) for _ in range(carriers)]
        reads += [genome(generator, 400) for _ in range(300 - carriers)]
        _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
        assert options == expected


def test_a_rare_barcode_without_adapter_is_left_beside_a_common_one(tmp_path, capsys):
    # As in the public yeast reads ERR17348184, where a third barcode sits in 0.14 % of the reads:
    # every block needs 1 % of the reads on its own. RB95 in 30 of 2,000 reads (1.5 %) is trimmed,
    # RB94 in 12 of 2,000 (0.6 %) is not, although more than 10 reads carry it. No NOTE on
    # several barcodes either: it counts the trimmed barcodes only, and one was trimmed.
    generator = random.Random(35)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    rb95_block = barcodes["RB95"]["block"]
    rb94_block = barcodes["RB94"]["block"]
    reads = [genome(generator, 25) + misread(rb95_block, [0, 1, 2, 3]) + genome(generator, 400) for _ in range(30)]
    reads += [genome(generator, 25) + misread(rb94_block, [0, 1, 2, 3]) + genome(generator, 400) for _ in range(12)]
    reads += [genome(generator, 400) for _ in range(1958)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["reads_with_barcode_block_only"] == "42"
    assert options == "-s " + rb95_block
    assert choice["trimmed_sequences"] == "1"
    assert choice["published_barcodes"] == "RB95 1.5 % of all reads, no adapter"
    assert "NOTE" not in capsys.readouterr().out


def test_a_rare_second_barcode_without_adapter_is_trimmed_without_a_note(tmp_path, capsys):
    # RB95 in 200 of 2,000 reads and RB96 in 20: 1 % of the reads, so RB96 is trimmed too. But it
    # holds only 9 % of the 220 reads that start with a block, below the 10 % that make a
    # barcode common: as behind the adapter, such a barcode is usually a few reads of a
    # neighbouring sample, and no NOTE is printed.
    generator = random.Random(36)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    rb95_block = barcodes["RB95"]["block"]
    rb96_block = barcodes["RB96"]["block"]
    reads = [genome(generator, 25) + rb95_block + genome(generator, 300) for _ in range(200)]
    reads += [genome(generator, 25) + rb96_block + genome(generator, 300) for _ in range(20)]
    reads += [genome(generator, 300) for _ in range(1780)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + rb95_block
    assert choice["trimmed_sequences"] == "2"
    assert rb96_block in construct_fasta
    assert choice["note"] == "none"
    assert "NOTE" not in capsys.readouterr().out


def test_a_second_barcode_at_exactly_ten_percent_gets_the_note(tmp_path):
    # RB95 in 90 of 1,000 reads and RB96 in 10. RB96 sits exactly on all three lines: 10 reads,
    # 1 % of the reads (so it is trimmed) and 10 % of the 100 reads that start with a block
    # (so it is common, "at least 10 %"): the NOTE is printed.
    generator = random.Random(41)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    reads = [genome(generator, 25) + barcodes["RB95"]["block"] + genome(generator, 300) for _ in range(90)]
    reads += [genome(generator, 25) + barcodes["RB96"]["block"] + genome(generator, 300) for _ in range(10)]
    reads += [genome(generator, 300) for _ in range(900)]
    choice, _, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequences"] == "2"
    assert "(RB95 90.0 %, RB96 10.0 %); all of them are trimmed." in choice["note"]


def test_three_trimmed_barcodes_of_which_two_are_common(tmp_path):
    # RB01 in 100, RB02 in 80, RB03 in 20 and RB04 in 10 of 2,000 reads. The first three reach
    # 1 % of the reads and are trimmed; RB04 (0.5 %) is not. The shares are taken over all 210
    # reads that start with a block, the untrimmed RB04 included: RB03 holds 9.5 % of them and
    # is not common, so the NOTE counts 2 barcodes although 3 are trimmed.
    generator = random.Random(43)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    reads = []
    for name, carriers in (("RB01", 100), ("RB02", 80), ("RB03", 20), ("RB04", 10)):
        reads += [genome(generator, 25) + barcodes[name]["block"] + genome(generator, 200) for _ in range(carriers)]
    reads += [genome(generator, 200) for _ in range(1790)]
    choice, _, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert choice["trimmed_sequences"] == "3"
    assert "the reads carry 2 barcodes with no adapter in front" in choice["note"]
    assert "(RB01 47.6 %, RB02 38.1 %); all of them are trimmed." in choice["note"]


def test_blocks_that_are_not_trimmed_are_named_all_the_same(tmp_path, capsys):
    # As in rapid-kit reads that were trimmed before: 70 of 4,000 reads (1.75 %) start with a
    # barcode block and no adapter, spread over four rapid barcodes, in 30, 20, 12 and 8 reads.
    # None reaches 1 % of the reads on its own, so nothing is trimmed (-A). The summary says so,
    # and the choice file and a NOTE name the three most common barcodes all the same, with
    # their shares of all reads; otherwise the choice file would say "none found" of reads that
    # carry barcodes.
    generator = random.Random(38)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    reads = []
    for name, carriers in (("RB01", 30), ("RB02", 20), ("RB03", 12), ("RB04", 8)):
        block = barcodes[name]["block"]
        reads += [genome(generator, 25) + block + genome(generator, 200) for _ in range(carriers)]
    reads += [genome(generator, 200) for _ in range(3930)]
    choice, options, construct_fasta = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert construct_fasta == ""
    assert choice["reads_with_barcode_block_only"] == "70"
    assert choice["published_barcodes"] == "RB01 0.75 %, RB02 0.50 %, RB03 0.30 % of all reads, no adapter, not trimmed"
    assert choice["summary"] == "nothing (no adapter found, and no barcode block in enough reads)"
    printed = capsys.readouterr().out
    assert "NOTE find_ont_adapter S1: 70 reads (1.75 %) start with a barcode block and no adapter" in printed
    assert "(the most common published barcodes: RB01 0.75 %, RB02 0.50 %, RB03 0.30 % of all reads)" in printed
    assert "write its block into parameters.<mode>.ont_adapter" in choice["note"]
    # With no block at all there is no NOTE: the choice file says "none found", and the summary
    # that no adapter was found in the reads.
    reads = [genome(generator, 200) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["published_barcodes"] == "none found"
    assert choice["summary"] == "nothing (no adapter found in the reads)"
    assert "NOTE" not in capsys.readouterr().out


def test_a_block_in_fewer_than_ten_reads_is_named_and_not_trimmed(tmp_path, capsys):
    # 9 of 300 reads (3 %) start with the NB24 block: more than 1 % of the reads, but fewer than
    # 10 reads, so nothing is trimmed. The NOTE therefore names both parts of the line a block
    # must pass, and the barcode. Without the published list no barcode can be named: the choice
    # file keeps "none found", and the NOTE gives the number of reads alone.
    generator = random.Random(39)
    reads = [genome(generator, 12) + NB24_BLOCK + genome(generator, 400) for _ in range(9)]
    reads += [genome(generator, 400) for _ in range(291)]
    reads_path = write_fastq(tmp_path / "reads.fastq", reads)
    choice, options, _ = run_scan(tmp_path, reads_path)
    assert options == "-A"
    assert choice["published_barcodes"] == "NB24 3.00 % of all reads, no adapter, not trimmed"
    printed = capsys.readouterr().out
    assert "9 reads (3.00 %) start with a barcode block and no adapter" in printed
    assert "no single block is in at least 10 reads and 1% of the reads, so none is trimmed" in printed
    assert "(the most common published barcodes: NB24 3.00 % of all reads)" in printed
    choice, options, _ = run_scan(tmp_path, reads_path, barcode_list="")
    assert options == "-A"
    assert choice["published_barcodes"] == "none found"
    assert choice["summary"] == "nothing (no adapter found, and no barcode block in enough reads)"
    assert "so none is trimmed. If the sample carries" in capsys.readouterr().out


def test_a_thousand_reads_with_a_block_are_written_with_a_comma(tmp_path, capsys):
    # 112 different blocks around barcodes that ONT does not publish, each in 9 of 1,200 reads:
    # 1,008 reads start with a block, but no block is in 10 reads, so nothing is trimmed. No
    # block holds a published barcode, so the NOTE names none; it writes the number of reads
    # with a comma between the thousands, as the summary line does.
    generator = random.Random(49)
    reads = []
    for _ in range(112):
        block = "AAGGTTAA" + genome(generator, 24) + "CAGCACCT"
        reads += [genome(generator, 4) + block + genome(generator, 100) for _ in range(9)]
    reads += [genome(generator, 100) for _ in range(192)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["published_barcodes"] == "none found"
    printed = capsys.readouterr().out
    assert "NOTE find_ont_adapter S1: 1,008 reads (84.00 %) start with a barcode block and no adapter" in printed
    assert "so none is trimmed. If the sample carries" in printed


def test_a_trimmed_unpublished_block_gets_no_note(tmp_path, capsys):
    # One block around a barcode ONT does not publish, in every read: it is trimmed, so the
    # NOTE "none is trimmed" must not come, although no published barcode was trimmed.
    generator = random.Random(44)
    reads = [genome(generator, 4) + UNKNOWN_BLOCK_1 + genome(generator, 400) for _ in range(300)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-s " + UNKNOWN_BLOCK_1 + " --disable_chimera_splitting"
    assert choice["note"] == "none"
    assert "NOTE" not in capsys.readouterr().out


def test_unpublished_blocks_are_passed_over_when_the_barcodes_are_named(tmp_path):
    # Nothing is trimmed: a block around a barcode that ONT does not publish in 9 of 1,000
    # reads, RB01 in 3, RB02 in 5, RB03 in 4. The three names are the three most common
    # published barcodes, the most common first (not in the order of the file or of the
    # names): the first block, although the most common of all, has no name to give and takes
    # none of the three places.
    generator = random.Random(45)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    reads = [genome(generator, 4) + UNKNOWN_BLOCK_1 + genome(generator, 200) for _ in range(9)]
    for name, carriers in (("RB01", 3), ("RB02", 5), ("RB03", 4)):
        reads += [genome(generator, 25) + barcodes[name]["block"] + genome(generator, 200) for _ in range(carriers)]
    reads += [genome(generator, 200) for _ in range(979)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["published_barcodes"] == "RB02 0.50 %, RB03 0.40 %, RB01 0.30 % of all reads, no adapter, not trimmed"


def test_blocks_in_fewer_than_one_percent_of_the_reads_change_no_text(tmp_path, capsys):
    # 30 of 4,000 reads (0.75 %) start with a barcode block and no adapter, 18 with RB01 and 12
    # with RB02. Fewer than 1 % of the reads start with a block at all, so nothing to trim was
    # found: fastplong gets -A, there is no NOTE, and the choice file and the summary read as
    # for reads with no block. The choice file still counts the 30 reads.
    generator = random.Random(46)
    barcodes = {b["name"]: b for b in foa.read_barcode_list(BARCODE_LIST)}
    reads = []
    for name, carriers in (("RB01", 18), ("RB02", 12)):
        block = barcodes[name]["block"]
        reads += [genome(generator, 25) + block + genome(generator, 200) for _ in range(carriers)]
    reads += [genome(generator, 200) for _ in range(3970)]
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    assert options == "-A"
    assert choice["reads_with_barcode_block_only"] == "30"
    assert choice["published_barcodes"] == "none found"
    assert choice["summary"] == "nothing (no adapter found in the reads)"
    assert choice["note"] == "none"
    assert "NOTE" not in capsys.readouterr().out


# ── Other inputs, and the scan table ──

def test_a_given_sequence_is_used_as_it_is(tmp_path):
    generator = random.Random(9)
    reads = [genome(generator, 400) for _ in range(50)]
    given = ADAPTER + NB24_BLOCK
    choice, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads), setting=given.lower())
    assert options == "-s " + given
    assert choice["setting"] == "given sequence"


def test_an_empty_file_gives_pass_through(tmp_path):
    _, options, _ = run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", []))
    assert options == "-A"


def test_the_scan_table_counts_reads_in_rows_of_ten_thousand(tmp_path):
    generator = random.Random(10)
    reads = [ADAPTER + genome(generator, 60) for _ in range(10_005)]
    run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    with open(tmp_path / "scan.tsv") as handle:
        rows = [line.split("\t") for line in handle.read().strip().split("\n")]
    assert rows[1][:4] == ["1", "10000", "10000", "10000"]
    assert rows[2][:3] == ["10001", "10005", "5"]


def test_the_scan_table_counts_the_blocks_without_adapter_in_its_last_column(tmp_path):
    # 7 reads start with a native block (one flank base misread) and no adapter, 5 with genome.
    generator = random.Random(27)
    reads = [genome(generator, 20) + misread(NB24_BLOCK, [0]) + genome(generator, 60) for _ in range(7)]
    reads += [genome(generator, 100) for _ in range(5)]
    run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    with open(tmp_path / "scan.tsv") as handle:
        rows = [line.split("\t") for line in handle.read().strip().split("\n")]
    assert rows[0] == ["first_read", "last_read", "reads", "reads_with_adapter", "reads_with_barcode_block_only"]
    assert rows[1] == ["1", "12", "12", "0", "7"]


def test_the_scan_table_counts_the_blocks_row_by_row(tmp_path):
    # 20,001 reads make three rows: 10,000 reads, 10,000 reads and 1 read. Reads that start with a
    # native block (one flank base misread) and no adapter: 4 in the first row, 2 in the second,
    # 1 in the third. Every row holds its own count, not the count so far.
    generator = random.Random(36)
    with_block = genome(generator, 20) + misread(NB24_BLOCK, [0]) + genome(generator, 40)
    without_block = genome(generator, 100)
    reads = [with_block] * 4 + [without_block] * 9_996
    reads += [with_block] * 2 + [without_block] * 9_998
    reads += [with_block]
    run_scan(tmp_path, write_fastq(tmp_path / "reads.fastq", reads))
    with open(tmp_path / "scan.tsv") as handle:
        rows = [line.split("\t") for line in handle.read().strip().split("\n")]
    assert rows[1] == ["1", "10000", "10000", "0", "4"]
    assert rows[2] == ["10001", "20000", "10000", "0", "2"]
    assert rows[3] == ["20001", "20001", "1", "0", "1"]


# ── Small helpers ──

def test_tandem_repeats_are_recognised():
    assert foa.is_tandem_repeat("TTAGGGTTAGGGTTAGGG")
    assert foa.is_tandem_repeat("TTAGGGTTAGGGTT")
    assert not foa.is_tandem_repeat(ADAPTER)
    assert not foa.is_tandem_repeat(NB24_BLOCK)
    assert not foa.is_tandem_repeat("AAGGTTAA")
    # The unit must fit at least twice: a 9 to 12 bp block is not a repeat of itself,
    # while a short unit repeated over 9 bp still is.
    assert not foa.is_tandem_repeat("AAGGTTAAC")
    assert not foa.is_tandem_repeat("CCTGTACTTCCC")
    assert foa.is_tandem_repeat("ATATATATA")


def test_clean_sequence_upper_cases_and_refuses_other_letters():
    assert foa.clean_sequence(" cctg tac ") == "CCTGTAC"
    assert foa.clean_sequence("CCTGNAC") is None
    assert foa.clean_sequence("") is None


def test_find_barcode_block_draws_its_lines_where_the_method_says():
    barcodes = foa.read_barcode_list(BARCODE_LIST)
    by_name = {barcode["name"]: barcode for barcode in barcodes}
    by_piece = foa.index_barcode_pieces(barcodes)
    generator = random.Random(24)
    leader = genome(generator, 30)
    genome_part = genome(generator, 60)

    def found(read):
        # The name of the barcode found in the read start, or None.
        barcode = foa.find_barcode_block(read[:foa.START_WINDOW], by_piece)
        return barcode["name"] if barcode else None

    # The flank, whole: a quarter of its bases may differ. Rapid, 16 bases: 4 pass, 5 do not.
    assert found(leader + misread(RB05_BLOCK, [0, 1, 2, 3]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [0, 1, 2, 3, 4]) + genome_part) is None
    # Native, 8 bases: 2 pass, 3 do not.
    assert found(leader + misread(NB24_BLOCK, [0, 1]) + genome_part) == "NB24"
    assert found(leader + misread(NB24_BLOCK, [0, 1, 2]) + genome_part) is None
    # A read that begins inside the flank: half of the flank is enough, less is not ...
    assert found(RB05_BLOCK[8:] + genome_part) == "RB05"
    assert found(RB05_BLOCK[9:] + genome_part) is None
    assert found(NB24_BLOCK[4:] + genome_part) == "NB24"
    assert found(NB24_BLOCK[5:] + genome_part) is None
    # ... and a quarter of the bases that are left may differ: 2 of 8, not 3.
    assert found(misread(RB05_BLOCK[8:], [0, 1]) + genome_part) == "RB05"
    assert found(misread(RB05_BLOCK[8:], [0, 1, 2]) + genome_part) is None
    # The barcode (bases 16 to 39 of the rapid block): 3 wrong bases pass, 4 do not. The 4 leave
    # the last 6 bp piece whole (two of them share the first piece), so the barcode is found in
    # the table and it is the limit of 3 that turns it down.
    assert found(leader + misread(RB05_BLOCK, [16, 22, 28]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [16, 17, 22, 28]) + genome_part) is None
    # The whole barcode must lie in the first START_WINDOW bp (150): the rapid barcode ends 40
    # bases into its block, so 110 bases in front are the most.
    assert found(genome(generator, 110) + RB05_BLOCK) == "RB05"
    assert found(genome(generator, 111) + RB05_BLOCK) is None
    # One 24 bp sequence, two kits: the flank in front decides.
    assert by_name["NB20"]["barcode"] == by_name["RB20"]["barcode"]
    assert found(leader + by_name["NB20"]["block"] + genome_part) == "NB20"
    assert found(leader + by_name["RB20"]["block"] + genome_part) == "RB20"
    # A barcode that ends with the window is also found when only its last 6 bp piece, the very
    # end of the window, is read without error.
    assert found(genome(generator, 110) + misread(RB05_BLOCK, [16, 22, 28])) == "RB05"
    # A short read that ends inside the barcode holds no whole barcode, however well the bases it
    # has agree; a read that ends with the last base of the barcode does.
    assert found(leader + RB05_BLOCK[:40]) == "RB05"
    assert found(leader + RB05_BLOCK[:39]) is None
    # The table of 6 bp pieces finds a barcode through any one of its four pieces (in the rapid
    # block they begin at bases 16, 22, 28 and 34). Above, three wrong bases left the last piece
    # whole; here they leave the first, the second and the third whole, each in turn.
    assert found(leader + misread(RB05_BLOCK, [22, 28, 34]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [16, 28, 34]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [16, 22, 34]) + genome_part) == "RB05"
    # A read that begins inside the flank and holds a number of its bases of which a quarter is
    # not a whole number: the limit is rounded down. Of 11 bases 2 may differ, not 3; of 12
    # bases 3 may; of 15 bases 3 may, not 4.
    assert found(misread(RB05_BLOCK[5:], [0, 1]) + genome_part) == "RB05"
    assert found(misread(RB05_BLOCK[5:], [0, 1, 2]) + genome_part) is None
    assert found(misread(RB05_BLOCK[4:], [0, 1, 2]) + genome_part) == "RB05"
    assert found(misread(RB05_BLOCK[1:], [0, 1, 2]) + genome_part) == "RB05"
    assert found(misread(RB05_BLOCK[1:], [0, 1, 2, 3]) + genome_part) is None
    # Every base is compared, the last ones too. The last flank base (base 15 of the rapid block)
    # counts towards the quarter, and the last barcode base (base 39) towards the limit of 3; the
    # 4 wrong barcode bases leave the third 6 bp piece whole, so the barcode is found in the table.
    assert found(leader + misread(RB05_BLOCK, [0, 1, 2, 15]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [0, 1, 2, 3, 15]) + genome_part) is None
    assert found(leader + misread(RB05_BLOCK, [16, 22, 39]) + genome_part) == "RB05"
    assert found(leader + misread(RB05_BLOCK, [16, 17, 22, 39]) + genome_part) is None
    # Two blocks in one read start: the barcode read with fewer errors is the one returned,
    # whichever of the two comes first; of two read equally well, the first.
    nb24_misread = misread(NB24_BLOCK, [10, 20])   # two barcode bases (the barcode spans 8 to 31)
    assert found(leader + NB01_BLOCK + nb24_misread + genome_part) == "NB01"
    assert found(leader + nb24_misread + NB01_BLOCK + genome_part) == "NB01"
    assert found(leader + NB24_BLOCK + NB01_BLOCK + genome_part) == "NB24"
    # Without the published list there is nothing to find.
    assert foa.find_barcode_block(leader + RB05_BLOCK, foa.index_barcode_pieces([])) is None


# ── The check ──

def test_the_check_counts_reads_that_still_carry_the_adapter(tmp_path, capsys):
    generator = random.Random(11)
    choice_path = tmp_path / "choice.tsv"
    foa.write_key_values(choice_path, [("trimmed_sequence", ADAPTER + NB24_BLOCK)])
    reads = [genome(generator, 300) for _ in range(95)]
    reads += [ADAPTER + NB24_BLOCK + genome(generator, 300) for _ in range(5)]
    reads_path = write_fastq(tmp_path / "trimmed.fastq", reads)
    out = tmp_path / "check.tsv"
    foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
    result = foa.read_key_values(out)
    assert result["reads"] == "100"
    assert result["reads_with_adapter"] == "5"
    assert result["reads_with_end_of_trimmed_sequence"] == "5"
    # Both counts are above 1 %, and one NOTE is enough: the one on the adapter.
    printed = capsys.readouterr().out
    assert printed.count("NOTE") == 1
    assert "still start with the ONT adapter. The adapter may differ" in printed


def test_the_check_is_quiet_when_the_reads_are_clean(tmp_path, capsys):
    generator = random.Random(12)
    choice_path = tmp_path / "choice.tsv"
    foa.write_key_values(choice_path, [("trimmed_sequence", "none")])
    reads_path = write_fastq(tmp_path / "trimmed.fastq", [genome(generator, 300) for _ in range(100)])
    out = tmp_path / "check.tsv"
    foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
    result = foa.read_key_values(out)
    assert result["reads_with_adapter"] == "0"
    assert result["reads_with_end_of_trimmed_sequence"] == "NA"
    printed = capsys.readouterr().out
    assert "NOTE" not in printed
    # Nothing was trimmed, so the line has no second count to give.
    assert printed.rstrip().endswith("0 of 100 reads (0.00 %) still start with the ONT adapter.")


def test_the_check_counts_a_barcode_block_left_behind(tmp_path, capsys):
    # Rapid-kit reads show no adapter before or after trimming, so the first count stays 0 and
    # the NOTE on the adapter cannot come. The second count is the one that tells: the reads
    # that still hold the last 20 bp of the trimmed block in their first 150 bp. With 5 of 100
    # reads it is above 1 % and gives a NOTE; with 1 of 100 the count is printed and no NOTE.
    generator = random.Random(40)
    choice_path = tmp_path / "choice.tsv"
    foa.write_key_values(choice_path, [("trimmed_sequence", RB05_BLOCK)])
    out = tmp_path / "check.tsv"
    for left_behind, note_expected in ((5, True), (1, False)):
        reads = [genome(generator, 300) for _ in range(100 - left_behind)]
        reads += [genome(generator, 25) + RB05_BLOCK + genome(generator, 300) for _ in range(left_behind)]
        reads_path = write_fastq(tmp_path / "trimmed.fastq", reads)
        foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
        result = foa.read_key_values(out)
        assert result["reads_with_adapter"] == "0"
        assert result["reads_with_end_of_trimmed_sequence"] == str(left_behind)
        printed = capsys.readouterr().out
        assert (
            f"0 of 100 reads (0.00 %) still start with the ONT adapter, and {left_behind} ({left_behind}.00 %) "
            "with the last 20 bp of the trimmed sequence."
        ) in printed
        assert ("NOTE" in printed) == note_expected
        if note_expected:
            assert (
                "NOTE check_ont_trimming S1: more than 1% of the reads kept after trimming still start with the "
                "last 20 bp of the trimmed sequence, so fastplong did not remove it"
            ) in printed


def test_the_check_gives_the_second_count_only_when_a_block_was_trimmed(tmp_path, capsys):
    # Clean reads. After a block was trimmed the line still gives the second count, as 0; after
    # the adapter alone was trimmed there is no second count, in the line or in the file.
    generator = random.Random(47)
    reads_path = write_fastq(tmp_path / "trimmed.fastq", [genome(generator, 300) for _ in range(100)])
    choice_path = tmp_path / "choice.tsv"
    out = tmp_path / "check.tsv"
    foa.write_key_values(choice_path, [("trimmed_sequence", RB05_BLOCK)])
    foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
    assert capsys.readouterr().out.rstrip().endswith(
        "still start with the ONT adapter, and 0 (0.00 %) with the last 20 bp of the trimmed sequence."
    )
    foa.write_key_values(choice_path, [("trimmed_sequence", ADAPTER)])
    foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
    assert capsys.readouterr().out.rstrip().endswith("0 of 100 reads (0.00 %) still start with the ONT adapter.")
    result = foa.read_key_values(out)
    assert result["reads_with_end_of_trimmed_sequence"] == "NA"
    assert result["percent_with_end_of_trimmed_sequence"] == "NA"


def test_the_check_counts_the_end_of_the_trimmed_sequence_at_the_read_start_only(tmp_path, capsys):
    # 2,000 reads after rapid barcode RB05 was trimmed. 1,200 start with the last 30 bp of its
    # block (the front of the block is gone): they are counted. 300 start with the first 30 bp
    # of the block, and 300 hold the whole block behind their first 150 bp: they are not.
    generator = random.Random(48)
    reads = [RB05_BLOCK[-30:] + genome(generator, 60) for _ in range(1200)]
    reads += [RB05_BLOCK[:30] + genome(generator, 60) for _ in range(300)]
    reads += [genome(generator, 160) + RB05_BLOCK + genome(generator, 20) for _ in range(300)]
    reads += [genome(generator, 60) for _ in range(200)]
    choice_path = tmp_path / "choice.tsv"
    out = tmp_path / "check.tsv"
    foa.write_key_values(choice_path, [("trimmed_sequence", RB05_BLOCK)])
    reads_path = write_fastq(tmp_path / "trimmed.fastq", reads)
    foa.main(["check", "--reads", reads_path, "--choice", str(choice_path), "--sample", "S1", "--out", str(out)])
    assert foa.read_key_values(out)["reads_with_end_of_trimmed_sequence"] == "1200"
    assert (
        "0 of 2,000 reads (0.00 %) still start with the ONT adapter, and 1,200 (60.00 %) with the last 20 bp"
    ) in capsys.readouterr().out

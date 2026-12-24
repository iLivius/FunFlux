#!/usr/bin/env python3
"""Open a circular mitochondrial genome just before the gene cox1.

NEW in FunFlux 2.2.0; every mode with the contamination and mitochondrion
screen. Run by rule open_mitochondrion_at_cox1 (15_mitochondria.smk), once the
sequence of the mitochondrial genome is final: after the cut to one copy
(mito_copies.py) and, in the long-read modes, after the choice between the cut
and the second assembly (mito_choice.py). It finds the gene cox1 on each contig
that is a closed circle and writes that contig again, starting a little before
cox1 and running in its direction. The result, contigs_mitochondrial.fasta, is
the mitochondrial genome file that the annotation, the contig summary and the
AMR screen read.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# A circle has no first base, but a FASTA file needs one. An assembler starts
# writing a circular genome wherever it happened to open the circle, on either of
# the two strands. That has two drawbacks:
#   * the opening can lie inside a gene, which is then written in two pieces, one at
#     each end of the contig. Opened at a random place, about two of three fungal
#     mitochondrial genomes have a gene cut like that;
#   * two samples of one species start at different genes and can run in opposite
#     directions, so neither their sequences nor their maps can be compared side by
#     side.
# So the circle is opened at the same place in every sample: just before cox1, the
# gene of subunit 1 of the cytochrome c oxidase. Nearly every fungal mitochondrial
# genome has it, and its protein is one of the most conserved of the mitochondrial
# proteins, so the gene is easy to find (on 753 of the 755 genomes of the test below).
# One published genome in five begins there too. No base is added, removed or changed:
# the same circle is written from another starting point and, when cox1 lies on the -
# strand, as its reverse complement, so that cox1 always reads from left to right.
#
# =============================================================================
# WHERE EXACTLY THE CIRCLE IS OPENED
# =============================================================================
# 50 bases before the first base of cox1 (BASES_BEFORE), not right at it. Two
# errors have to be kept small at the same time:
#   * the first base can be off, because the gene is found by comparison with other
#     fungi. An opening right at it would then cut off the real beginning of cox1.
#     The further before cox1 the circle is opened, the smaller that danger;
#   * another gene can lie just before cox1, usually a tRNA gene. The further before
#     cox1 the circle is opened, the more often it would be cut.
# How large both are was measured on the 755 circular mitochondrial genomes of fungi
# in NCBI's RefSeq (December 2026), with the positions their records give. In the 672 of
# them whose record has exactly one cox1, another gene ends within 50 bases before cox1 in
# 1.7 % of the species, but within 100 bases in 12 %: in most Aspergillus species the gene
# of the histidine tRNA ends 76 to 89 bases before it, in most Russula and Lactarius species
# that of a serine tRNA 63 to 93 bases before it. Of the 683 circles that this script
# opened, 651 have no gene of their record cut, 19 have cox1 cut (the record lets it
# begin more than 50 bases earlier) and 13 another gene.
#
# =============================================================================
# WHEN A CONTIG STAYS AS IT IS
# =============================================================================
#   * It is not shown to be a circle (the function decide_topology of
#     mito_annotation.py decides, from the tables of the cut and the choice). Its two
#     ends are then real ends, or not known, and joining them would invent sequence.
#   * No cox1 is found on it, or only a weak match (WEAK_MATCH in
#     mito_gene_models.py), which is probably not a real gene.
#   * The beginning of cox1 is not found: the best reference protein aligns only from
#     its amino acid 11 or later (LATEST_REFERENCE_START). cox1 is the gene with the
#     most introns, and its first exon can be short or differ too much from the
#     references, so the alignment can start with the second exon, thousands of bases
#     into the gene. The circle would then be opened inside cox1. The same holds when the
#     clean-up of the gene model has dropped the first exon of the alignment, because the
#     intron after it fits no splice rule (mito_gene_models.py): the exon can be real all the
#     same, as in the published genomes of Rhynchosporium. On the RefSeq
#     genomes these two rules leave about 1 in 11 circles as they are; without them, 1 in 16
#     would have been opened inside cox1, with them 1 in 36.
#   * miniprot fails. The contigs then pass unchanged, with a WARNING: where a circle
#     begins changes nothing in the genome, so it is no reason to stop a run.
# The table says for every contig what was done and why.
#
# =============================================================================
# THE FILES
# =============================================================================
#   in  --contigs             the finished mitochondrial contigs, still opened where
#                             the assembler did: contigs_mitochondrial_chosen.fasta in
#                             the long-read modes (mito_choice.py), otherwise
#                             contigs_mitochondrial_cut.fasta (mito_copies.py). Empty
#                             when no contig was confirmed as mitochondrial
#   in  --copies-table        mitochondrial_copies.tsv, the table of the cut, and
#   in  --choice-table        mitochondrial_choice.tsv, the table of the choice (long-read
#                             modes; empty in the others): they say which contigs are
#                             circles
#   in  --genetic-code-table  mitochondrial_genetic_code.tsv: the code to translate with
#   in  --proteins            the reference proteins of rule mitochondrion_reference_data;
#                             only those of cox1 are used, about 300
#   out --fasta               contigs_mitochondrial.fasta: the same contigs, with the
#                             same names and header lines, the circles opened before cox1
#   out --table               mitochondrial_opening.tsv: one row per contig (the columns
#                             are listed at TABLE_COLUMNS)
#
# The log gets one "[FunFlux] NOTE" line per circle, or one for the sample when it has
# none, and a WARNING line when miniprot fails; the rule copies them to the console. An
# input of an earlier step that cannot be read stops the job with a "[FunFlux] ERROR"
# line.
#
# The script runs in envs/mitochondrion.yaml, which holds miniprot and Biopython.

import argparse
import csv
import os
import subprocess
import sys
import tempfile

# These scripts sit in the same folder. Python puts the folder of the script it runs at
# the front of its search path (sys.path), so the imports find them without any setting.
# mito_copies: reading and writing contigs with their whole header lines. mito_annotation:
# reading the tables of the earlier steps, and which contigs are circles. mito_gene_models:
# from miniprot's alignments to a gene.
import mito_annotation
import mito_copies
import mito_gene_models


# How many bases before the first base of cox1 a circle is opened (see the opening text).
BASES_BEFORE = 50

# The beginning of cox1 counts as found when the best reference protein aligns from this
# amino acid on, or from an earlier one (see the opening text). The first amino acids of a
# protein differ most between species, so an alignment often starts a few amino acids in.
LATEST_REFERENCE_START = 10

TABLE_COLUMNS = [
    "contig",        # the name of the contig
    "length",        # its length, in bp; the opening does not change it
    "circular",      # yes when the contig is a closed circle, otherwise no
    "opened",        # at_cox1, or as_it_was when the contig was left alone
    "first_base",    # which position of the earlier file is position 1 now (1: unchanged)
    "direction",     # same, or reversed when cox1 lay on the - strand
    "note",          # what was done and why, in plain words
]


# =============================================================================
# FINDING cox1
# =============================================================================

def write_cox1_references(proteins_path, output_path):
    """Copy the cox1 proteins out of the reference file; gives back {name: length}.

    Every reference protein is named gene|record|species, so those of cox1 are the
    records whose name begins with "cox1|". One gene instead of fifteen keeps the
    search to a few seconds.
    """
    lengths = {}
    name = None
    with open(proteins_path, encoding="utf-8") as proteins, \
            open(output_path, "w", encoding="utf-8") as out:
        for line in proteins:
            if line.startswith(">"):
                name = line[1:].split()[0] if line.startswith(">cox1|") else None
                if name is not None:
                    lengths[name] = 0
            if name is not None:
                out.write(line)
                if not line.startswith(">"):
                    lengths[name] += len(line.strip())
    if not lengths:
        raise mito_annotation.InputError(f"{proteins_path}: it holds no protein of cox1")
    return lengths


def find_cox1(contigs, code, proteins_path, threads):
    """The gene model of cox1 on each contig: {contig name: GeneModel}.

    contigs are the circles, as Contig records whose search sequence is the contig
    followed by a copy of its first 50 kb, so that a cox1 across position 1 is found
    whole. The search is the first miniprot run of the annotation, with the same options
    (mito_gene_models.py explains them), and the model is made by the same functions, so
    the annotation will find cox1 at the same place. Its second run, which looks for very
    short exons inside the gene, is left out: it never changes where the gene begins.

    Each circle gets a miniprot run of its own. miniprot lists, for each protein, only the
    alignments that score nearly as well as its best one (within 1 %). In one run over two
    versions of a genome, the version with the slightly worse cox1 would be judged from the
    few alignments left over, or have none. A circle without any alignment is not in the
    result. Raises OSError or subprocess.CalledProcessError when miniprot cannot be
    started or fails; its messages are in the log.
    """
    models = {}
    with tempfile.TemporaryDirectory(prefix="mito_opening_") as folder:
        genome = os.path.join(folder, "circle.fasta")
        references = os.path.join(folder, "cox1.faa")
        sites = os.path.join(folder, "sites.spsc")
        gff = os.path.join(folder, "miniprot.gff")
        lengths = write_cox1_references(proteins_path, references)
        command = ["miniprot", "-t", str(threads), "-T", str(code.number),
                   *mito_gene_models.BASE_RUN_OPTIONS, f"--spsc={sites}", "--gff", genome, references]
        for contig in contigs:
            mito_annotation.write_search_fasta([contig], genome)
            with open(sites, "w", encoding="utf-8") as out:
                out.writelines(mito_gene_models.splice_sites(contig.name, contig.search))
            with open(gff, "w", encoding="utf-8") as out:
                subprocess.run(command, stdout=out, check=True)
            alignments = mito_gene_models.read_miniprot_gff(gff, lengths)

            contig_lengths = {contig.name: contig.length}
            searches = {contig.name: contig.search}
            chosen = mito_gene_models.choose_alignments(alignments, contig_lengths, lengths)
            built = mito_gene_models.build_models(chosen, searches, code, contig_lengths)
            mito_gene_models.finish_models(built, searches, contig_lengths, {contig.name: True}, code)
            if "cox1" in built:
                models[contig.name] = built["cox1"]
    return models


# =============================================================================
# OPENING THE CIRCLE
# =============================================================================

def opening_base(model, length):
    """The base that becomes position 1: BASES_BEFORE bases before the first base of
    cox1, in the direction of the gene. Counted around the circle, so an opening before
    position 1 lies near the end of the contig."""
    if model.strand == "+":
        base = model.start - BASES_BEFORE
    else:
        # On the - strand a gene begins at its highest position, and "before" is further up.
        base = model.end + BASES_BEFORE
    return (base - 1) % length + 1


def open_circle(sequence, first_base, strand):
    """The same circle, written from first_base (1-based) on, along the given strand."""
    before = sequence[:first_base - 1]
    if strand == "+":
        return sequence[first_base - 1:] + before
    # Along the - strand the bases are read backwards from first_base. So write the circle
    # in such a way that first_base comes last, then take the reverse complement.
    ends_with_first_base = sequence[first_base:] + sequence[:first_base]
    return mito_gene_models.reverse_complement(ends_with_first_base)


def reason_to_leave(contig, model):
    """Why a circle is not opened at cox1, in words; None when it can be."""
    if model is None:
        return "no cox1 was found on it"
    if model.status == "weak_match":
        return "only a weak match to cox1 was found on it, probably not the gene"
    if model.reference_from > LATEST_REFERENCE_START:
        return (f"the beginning of cox1 was not found: the best reference protein aligns only from "
                f"its amino acid {model.reference_from} on")
    if model.first_exon_dropped:
        return ("the beginning of cox1 was not found for certain: the first exon of the match was "
                "dropped, because the intron after it does not look like a real one")
    return None


def table_row(contig, model, search_failed, earlier_file):
    """What is done with one contig, as a row of the table (see TABLE_COLUMNS).

    model is cox1 on this contig, or None. earlier_file is the name of the file the
    contigs come from, for the note: its positions are the ones that change.
    """
    row = {"contig": contig.name, "length": contig.length, "circular": "yes" if contig.circular else "no",
           "opened": "as_it_was", "first_base": 1, "direction": "same"}
    if not contig.circular:
        row["note"] = f"left as it is ({contig.topology_reason})"
        return row
    if search_failed:
        row["note"] = "left as it is: the search for cox1 failed (see the log)"
        return row
    reason = reason_to_leave(contig, model)
    if reason is not None:
        row["note"] = f"left as it is: {reason}"
        return row
    row["opened"] = "at_cox1"
    row["first_base"] = opening_base(model, contig.length)
    if model.strand == "-":
        row["direction"] = "reversed"
    row["note"] = (f"opened {BASES_BEFORE} bases before cox1: position {row['first_base']} of "
                   f"{earlier_file} is now position 1")
    if model.strand == "-":
        row["note"] += ", and the contig runs in the other direction, because cox1 lay on the - strand"
    return row


def write_table(path, rows):
    """Write the table; with no contig, its header line only."""
    mito_copies.make_parent_folder(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TABLE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# =============================================================================
# THE COMMAND LINE
# =============================================================================

def build_parser():
    """The command-line options; rule open_mitochondrion_at_cox1 gives all of them."""
    parser = argparse.ArgumentParser(
        description="Open a circular mitochondrial genome just before the gene cox1 (FunFlux).")
    parser.add_argument("--sample", required=True, help="the sample name, for the messages")
    parser.add_argument("--contigs", required=True,
                        help="the finished mitochondrial contigs, opened where the assembler did")
    parser.add_argument("--copies-table", required=True, help="mitochondrial_copies.tsv, the table of the cut")
    # In the modes without this table the rule gives an empty value, which Snakemake writes
    # as nothing at all. nargs="?" (zero or one value) with const="" reads "--choice-table"
    # alone as an empty value, "not given".
    parser.add_argument("--choice-table", nargs="?", const="", default="",
                        help="mitochondrial_choice.tsv (long-read modes; empty in the others)")
    parser.add_argument("--genetic-code-table", required=True, help="mitochondrial_genetic_code.tsv")
    parser.add_argument("--proteins", required=True, help="the reference proteins (gene|record|species)")
    parser.add_argument("--threads", type=int, default=1, help="threads for miniprot")
    parser.add_argument("--table", required=True, help="the output table, mitochondrial_opening.tsv")
    parser.add_argument("--fasta", required=True, help="the output contigs, contigs_mitochondrial.fasta")
    return parser


def main(argv=None):
    """Read the inputs, find cox1 on the circles, write the contigs and the table.

    Takes in:  argv, the command-line words (None means the real command line; the tests
               pass their own).
    Gives back the exit status: 0 when the files were written (also when miniprot failed:
    see the opening text), 1 when an input from an earlier step could not be used (after
    one "[FunFlux] ERROR" line).
    """
    args = build_parser().parse_args(argv)
    message = f"open_mitochondrion_at_cox1 {args.sample}"
    try:
        # {name: (header line, sequence)}, in the order of the file; empty when no contig
        # was confirmed as mitochondrial. The first reading only stops at a name that occurs
        # twice (after an edit by hand); the second one would keep one of the two contigs.
        mito_annotation.read_fasta(args.contigs)
        records = mito_copies.read_fasta(args.contigs)

        # The contigs, and which of them are circles.
        contigs = []
        if records:
            copies_rows = mito_annotation.read_table_rows(args.copies_table, ["contig", "circle", "flags"])
            choice_rows = []
            if args.choice_table:
                choice_rows = mito_annotation.read_table_rows(args.choice_table, ["kept"])
            topology = mito_annotation.decide_topology(list(records), copies_rows, choice_rows)
            for name, (_header, sequence) in records.items():
                circular, reason = topology[name]
                contig = mito_annotation.Contig(name=name, sequence=sequence, circular=circular,
                                                topology_reason=reason)
                # The search sequence: upper case, and a copy of the first bases at the end,
                # so that a gene across position 1 is found whole.
                extension = sequence[:min(len(sequence), mito_annotation.EXTENSION)]
                contig.search = (sequence + extension).upper()
                contigs.append(contig)
        circles = [contig for contig in contigs if contig.circular]

        # Where cox1 lies on each circle.
        models = {}
        search_failed = False
        if circles:
            code_number = mito_annotation.read_genetic_code(args.genetic_code_table)["number"]
            code = mito_gene_models.GeneticCode(code_number)
            try:
                models = find_cox1(circles, code, args.proteins, args.threads)
            except subprocess.CalledProcessError as problem:
                search_failed = True
                print(f"[FunFlux] WARNING {message}: miniprot failed (exit status {problem.returncode}; its "
                      "messages are above this line), so the circular contig(s) keep the beginning the "
                      "assembler gave them.")
            except OSError as problem:
                # Not there, or there but not a program that this computer can run. Any other
                # file that cannot be read or written is an error of its own (below).
                if problem.filename != "miniprot":
                    raise
                search_failed = True
                print(f"[FunFlux] WARNING {message}: miniprot could not be started, so the circular "
                      "contig(s) keep the beginning the assembler gave them.")

        # Open the circles, and write all contigs in their old order.
        rows = []
        opened = []
        earlier_file = os.path.basename(args.contigs)
        for contig in contigs:
            header, sequence = records[contig.name]
            row = table_row(contig, models.get(contig.name), search_failed, earlier_file)
            if row["opened"] == "at_cox1":
                strand = "-" if row["direction"] == "reversed" else "+"
                sequence = open_circle(sequence, row["first_base"], strand)
            rows.append(row)
            opened.append((header, sequence))
        mito_copies.write_fasta(args.fasta, opened)
        write_table(args.table, rows)
    except (mito_annotation.InputError, OSError) as problem:
        print(f"[FunFlux] ERROR {message}: {problem}")
        return 1

    # The lines for the log and the console: one per circle, or one that says there is none.
    if not contigs:
        print(f"[FunFlux] NOTE {message}: no mitochondrial contig, so nothing was opened.")
    elif not circles:
        print(f"[FunFlux] NOTE {message}: no contig is shown to be a circle, so every contig keeps its beginning.")
    elif not search_failed:
        for row in rows:
            if row["circular"] == "yes":
                print(f"[FunFlux] NOTE {message}: contig {row['contig']} {row['note']}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

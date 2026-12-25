#!/usr/bin/env python3
"""Open a circular mitochondrial genome just before the gene cox1.

NEW in FunFlux 2.2.0; every mode with the contamination and mitochondrion
screen. Run by rule open_mitochondrion_at_cox1 (15_mitochondria.smk), once the
sequence of the mitochondrial genome is final: after the cut to one copy
(mito_copies.py) and, in the long-read modes, after the choice between the cut
and the second assembly (mito_choice.py). It finds the gene cox1 on each contig
that is a closed circle and writes that contig again, starting a little before
cox1 and running in its direction. The result, contigs_mitochondrial.fasta, is
the mitochondrial genome file. The annotation reads it, and so does the screen
for antifungal resistance (AMR) when it is on.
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
# proteins, so the gene is easy to find (on 743 of the 745 genomes of the test below).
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
# How large both are was measured on 745 circular mitochondrial genomes of fungi of
# NCBI's RefSeq (December 2026), with the positions their records give. In the 662 of
# them whose record has exactly one cox1, another gene ends within 50 bases before cox1 in
# 1.7 % of the species, but within 100 bases in 12 %: in most Aspergillus species the gene
# of the histidine tRNA ends 76 to 89 bases before it, in most Russula and Lactarius species
# that of a serine tRNA 63 to 93 bases before it. Of the 682 circles that this script
# opened, 661 have no gene of their record cut, 12 have cox1 cut (the record lets it
# begin more than 50 bases earlier) and 9 another gene.
#
# =============================================================================
# WHEN A CONTIG STAYS AS IT IS
# =============================================================================
#   * It is not shown to be a circle (the function decide_topology of
#     mito_annotation.py decides, from the tables of the cut and the choice). Its two
#     ends are then real ends, or not known, and joining them would invent sequence.
#   * No cox1 is found on it, or only a weak match (WEAK_MATCH in
#     mito_gene_models.py), which is probably not a real gene.
#   * The beginning of cox1 is not found: the match with the best reference protein starts
#     only at amino acid 11 of that protein or later (LATEST_REFERENCE_START). cox1 is the
#     gene with the most introns, and its first exon can be short or differ too much from the
#     references: the alignment then misses it, or the clean-up of the gene model drops it
#     (mito_gene_models.py). The circle would be opened inside cox1, often thousands of bases
#     into the gene. On the RefSeq genomes this rule leaves 1 in 12 circles as they are; of
#     those that were opened, 1 in 57 was opened inside cox1.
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
# none. When miniprot fails, one "[FunFlux] WARNING" line stands there instead. The rule
# copies these lines to the console. An input of an earlier step that cannot be read stops
# the job with a "[FunFlux] ERROR" line.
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


# How many bases before the first base of cox1 a circle is opened. (Why 50: see WHERE EXACTLY
# THE CIRCLE IS OPENED, at the top of this file.)
BASES_BEFORE = 50

# The beginning of cox1 counts as found when the best reference protein matches the gene from
# this amino acid on, or from an earlier one (see WHEN A CONTIG STAYS AS IT IS, at the top of
# this file). The first amino acids of a protein differ most between species, so an alignment
# often starts a few amino acids in.
LATEST_REFERENCE_START = 10

# The columns of the output table, mitochondrial_opening.tsv, in order; table_row() fills
# them, one row per contig. The annotation reads contig, opened and note, for its summary
# and its row of the report.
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

    Takes in:  proteins_path, the reference proteins of all 15 genes (--proteins, from
               rule mitochondrion_reference_data), and output_path, the FASTA file to
               write, in the temporary folder of find_cox1().
    Does:      every reference protein is named gene|record|species, so those of cox1 are
               the records whose name begins with "cox1|". One gene instead of fifteen
               keeps the search to a few seconds.
    Gives back the length of each copied protein in amino acids, for example
        {"cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta": 535, ...}
    The lengths are counted here because the lines read from miniprot's output, one for each
    alignment and one for each of its exons, say which stretch of a protein aligned, but not
    how long the protein is.
    Two functions of mito_gene_models.py need them: choose_alignments(), to pass over
    references that are unusually short or long, and finish_models(), to tell a weak match by
    the share of the protein that aligned.
    A file without any protein of cox1 stops the job.
    Called by find_cox1().
    """
    lengths = {}
    # The name of the cox1 protein whose lines are being copied; None in the other genes.
    name = None
    with open(proteins_path, encoding="utf-8") as proteins, \
            open(output_path, "w", encoding="utf-8") as out:
        for line in proteins:
            if line.startswith(">"):
                # A new protein. Its name is the first word of the header, without the ">".
                # A protein of another gene gets None, so that its lines are not copied.
                if line.startswith(">cox1|"):
                    name = line[1:].split()[0]
                    lengths[name] = 0
                else:
                    name = None
            if name is not None:
                out.write(line)
                # A sequence line adds its amino acids; strip() leaves out the line end.
                if not line.startswith(">"):
                    lengths[name] += len(line.strip())
    if not lengths:
        raise mito_annotation.InputError(f"{proteins_path}: it holds no protein of cox1")
    return lengths


def find_cox1(contigs, genome_length, code, proteins_path, threads):
    """The gene model of cox1 on each contig: {contig name: GeneModel}.

    Takes in:  contigs, the circles, as Contig records (a class of mito_annotation.py: the
               name, the sequence and what is known about a contig, held together). Their
               search sequence is the contig followed by a copy of its first 50 kb (of the
               whole contig when it is shorter), so that a cox1 across position 1 is found
               whole;
               genome_length, the length of all contigs together, circles or not: it sets
               the longest intron to look for, as in the annotation;
               code, the genetic code to translate with (GeneticCode in
               mito_gene_models.py);
               proteins_path, the reference proteins (--proteins), and threads, for miniprot.

    The search is the first miniprot run of the annotation, with the same options
    (mito_gene_models.py explains them), and the model is made by the same functions, so
    the annotation finds cox1 at the same place. (One check cannot be made here: the
    annotation also drops a short first or last exon that lies mostly inside an exon of
    another gene, and here no other gene is searched for.) Its second run, which looks for
    very short exons inside the gene, is left out: it never changes where the gene begins.

    Each circle gets a miniprot run of its own. miniprot lists, for each protein, only the
    alignments that score nearly as well as its best one (within 1 %). In one run over two
    versions of a genome, the version with the slightly worse cox1 would be judged from the
    few alignments left over, or have none.

    Gives back one GeneModel (a class of mito_gene_models.py) per circle on which cox1 was
    found. It holds, among others, the strand, the exons as (start, end) positions of the
    search sequence counted from 1, such as [(4001, 4700), (6201, 7108)], and
    reference_from, the first amino acid of the reference protein that matches the gene. A
    circle without a usable alignment is not in the result. Raises OSError or
    subprocess.CalledProcessError when miniprot cannot be started or fails; its messages are
    in the log.
    Called by main().
    """
    models = {}
    # miniprot reads and writes files. They stand in a temporary folder, which "with" deletes
    # at the end, also after an error: genome (the search sequence of one circle), references
    # (the cox1 proteins), sites (where an intron can begin and end) and gff (miniprot's
    # output). All but the references are written again for each circle.
    with tempfile.TemporaryDirectory(prefix="mito_opening_") as folder:
        genome = os.path.join(folder, "circle.fasta")
        references = os.path.join(folder, "cox1.faa")
        sites = os.path.join(folder, "sites.spsc")
        gff = os.path.join(folder, "miniprot.gff")
        lengths = write_cox1_references(proteins_path, references)
        # The command, the same for every circle: -t is the number of threads and -T the genetic
        # code, BASE_RUN_OPTIONS say how introns and the ends of a protein are scored,
        # longest_intron_option() gives -G, the longest intron to look for, --spsc names the file
        # of splice sites, and --gff asks for GFF3. The * puts the words of a list into the
        # command one by one.
        command = ["miniprot", "-t", str(threads), "-T", str(code.number),
                   *mito_gene_models.BASE_RUN_OPTIONS, *mito_gene_models.longest_intron_option(genome_length),
                   f"--spsc={sites}", "--gff", genome, references]
        for contig in contigs:
            # 1. Write the search sequence, and the places that fit the beginning or the end of
            #    a group I or group II intron, the two kinds of mitochondrial introns. The
            #    splice rules built into miniprot are those of nuclear introns (GT...AG).
            mito_annotation.write_search_fasta([contig], genome)
            with open(sites, "w", encoding="utf-8") as out:
                out.writelines(mito_gene_models.splice_sites(contig.name, contig.search))
            # 2. Align the cox1 proteins to it; miniprot's output goes into gff (stdout=out).
            #    check=True: a miniprot that ends with an error raises CalledProcessError
            #    instead of leaving a cut-off output unnoticed.
            with open(gff, "w", encoding="utf-8") as out:
                subprocess.run(command, stdout=out, check=True)
            alignments = mito_gene_models.read_miniprot_gff(gff, lengths)

            # 3. From the alignments to one gene: the best alignment (choose_alignments), its
            #    exons with corrected intron borders and ends (build_models), and the checks
            #    of the codons and of the strength of the match (finish_models). In the
            #    annotation these functions work on all contigs and genes at once; here they
            #    get dictionaries with one contig. {contig.name: True} means: it is a circle.
            contig_lengths = {contig.name: contig.length}
            searches = {contig.name: contig.search}
            chosen = mito_gene_models.choose_alignments(alignments, contig_lengths, lengths)
            built = mito_gene_models.build_models(chosen, searches, code, contig_lengths)
            mito_gene_models.finish_models(built, searches, contig_lengths, {contig.name: True}, code)
            # built is empty when no alignment could be used.
            if "cox1" in built:
                models[contig.name] = built["cox1"]
    return models


# =============================================================================
# OPENING THE CIRCLE
# =============================================================================

def opening_base(model, length):
    """The base that becomes position 1: BASES_BEFORE bases before the first base of
    cox1, in the direction of the gene. Counted around the circle, so an opening before
    position 1 lies near the end of the contig.

    model is cox1 on this circle (find_cox1()) and length the length of the contig. The
    answer is a position of the contig as it was read, from 1 to length. On a circle of
    1000 bases, opened 50 bases before the gene:
        cox1 on the + strand, from 300 on     opened at 250
        cox1 on the + strand, from 30 on      opened at 980 (across position 1)
        cox1 on the - strand, from 970 down   opened at 20 (across the contig's end)
    Called by table_row().
    """
    if model.strand == "+":
        base = model.start - BASES_BEFORE
    else:
        # On the - strand a gene begins at its highest position, so the bases before it have
        # higher positions.
        base = model.end + BASES_BEFORE
    # Bring the position back onto the circle. % gives the remainder of a division, also of a
    # negative number: with 1000 bases, 1020 becomes 20 and -20 becomes 980. The "- 1" and
    # "+ 1" are there because positions count from 1: base 1000 must stay 1000, not become 0.
    # A gene that runs across position 1 can end beyond the contig's length (in the copy of its
    # first bases), and is brought back in the same way.
    return (base - 1) % length + 1


def open_circle(sequence, first_base, strand):
    """The same circle, written from first_base (1-based) on, along the given strand.

    sequence is the contig as it was read, first_base the answer of opening_base(), and
    strand the strand of cox1. The result holds the same bases, in upper or lower case as
    they were. The circle AACGTT, opened at its base 4 (the G):
        strand "+"   GTTAAC   base 4 to the end, then the bases 1 to 3
        strand "-"   CGTTAA   from base 4 backwards, once around (G C A A T T), each base
                              replaced by its complement
    Called by main().
    """
    # The bases in front of first_base, positions 1 to first_base - 1. In the new sequence they
    # come last, right after what was the end of the contig: that is where the circle closes.
    before = sequence[:first_base - 1]
    if strand == "+":
        return sequence[first_base - 1:] + before
    # Along the - strand the bases are read backwards from first_base. So write the circle
    # in such a way that first_base comes last, then take the reverse complement. In the example:
    # bases 5 to 6 (TT), then bases 1 to 4 (AACG), so TTAACG; its reverse complement is CGTTAA.
    ends_with_first_base = sequence[first_base:] + sequence[:first_base]
    return mito_gene_models.reverse_complement(ends_with_first_base)


def reason_to_leave(model):
    """Why a circle is not opened at cox1, in words; None when it can be.

    model is cox1 on this circle, or None when find_cox1() found none. There are three
    reasons, explained at the top of this file (WHEN A CONTIG STAYS AS IT IS): no cox1, a
    weak match only (finish_models() in mito_gene_models.py gives the model that status), or
    a cox1 whose beginning was not found.
    Called by table_row(), which puts the words into the column note.
    """
    if model is None:
        return "no cox1 was found on it"
    if model.status == "weak_match":
        return "only a weak match to cox1 was found on it, probably not the gene"
    if model.reference_from > LATEST_REFERENCE_START:
        return (f"the beginning of cox1 was not found: the best reference protein matches the gene "
                f"only from its amino acid {model.reference_from} on")
    return None


def table_row(contig, model, search_failed, earlier_file):
    """What is done with one contig, as a row of the table (see TABLE_COLUMNS).

    Takes in:  contig, a Contig record (main() makes them); model, cox1 on this contig, or
               None; search_failed, True when miniprot failed; earlier_file, the name of the
               file the contigs come from, for the note: its positions are the ones that
               change.
    Does:      the row begins as "left as it was". It stays so, with the reason in the note,
               when the contig is no circle, when the search failed, or when
               reason_to_leave() has a reason. Otherwise the place of the opening and the
               direction are filled in.
    Gives back the row as a dictionary, column name -> value, for example
        {"contig": "contig_1", "length": 40000, "circular": "yes", "opened": "at_cox1",
         "first_base": 12050, "direction": "reversed", "note": "opened 50 bases before ..."}
    main() opens the contig by this row (opened, first_base and direction), so the table
    always says what was done to the sequence.
    Called by main().
    """
    # The row of a contig that is left alone: its position 1 stays position 1.
    row = {"contig": contig.name, "length": contig.length, "circular": "yes" if contig.circular else "no",
           "opened": "as_it_was", "first_base": 1, "direction": "same"}
    # No circle: its two ends are real ends, or not known, so they are not joined.
    if not contig.circular:
        row["note"] = f"left as it is ({contig.topology_reason})"
        return row
    # A circle, but miniprot failed, so it is not known where cox1 lies.
    if search_failed:
        row["note"] = "left as it is: the search for cox1 failed (see the log)"
        return row
    # A circle that was searched: is there a cox1 whose beginning is known?
    reason = reason_to_leave(model)
    if reason is not None:
        row["note"] = f"left as it is: {reason}"
        return row
    # There is, so the circle is opened just before it.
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
    """Write mitochondrial_opening.tsv: a header line, then one row per contig.

    rows are the dictionaries of table_row(), in the order of the contigs; the columns come
    out in the order of TABLE_COLUMNS. With no contig, rows is empty and the table holds its
    header line only, so the annotation, which reads it, always finds the columns it expects.
    Called by main().
    """
    mito_copies.make_parent_folder(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TABLE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# =============================================================================
# THE COMMAND LINE
# =============================================================================

def build_parser():
    """The command-line options; rule open_mitochondrion_at_cox1 gives all of them.

    What each file holds is said at the top of this file (THE FILES). Called by main().
    """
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
    Does:      1. reads the contigs, and which of them are circles;
               2. looks for cox1 on the circles (find_cox1()). When miniprot fails, the
                  circles keep their beginning and a WARNING says so;
               3. decides what is done with each contig (table_row()) and writes the opened
                  circles again (open_circle()); the other contigs pass unchanged;
               4. writes the two output files, then prints the NOTE lines.
    Gives back the exit status: 0 when the files were written (also when miniprot failed:
    see the top of this file), 1 when an input from an earlier step could not be used (after
    one "[FunFlux] ERROR" line).
    """
    args = build_parser().parse_args(argv)
    # The names of the step and of the sample, which every line for the log gives.
    rule_and_sample = f"open_mitochondrion_at_cox1 {args.sample}"
    try:
        # records is {name: (header line, sequence)}, in the order of the file; empty when no
        # contig was confirmed as mitochondrial. The file is read twice. The first reading is
        # only a check, and its result is not used: it stops the job, with a message that says
        # why, at a header line without a name, or at a name that occurs twice (after an edit
        # by hand). The second reading would keep only the last of two contigs with one name.
        mito_annotation.read_fasta(args.contigs)
        records = mito_copies.read_fasta(args.contigs)

        # The contigs, and which of them are circles. read_table_rows() reads the tables of the
        # cut and of the choice (which exists in the long-read modes only), and stops the job
        # when one of the columns named here is missing. From them, topology says for every name
        # whether it is a circle, and why, for example
        #     {"ctg1": (True, "circular: the assembler closed it into a circle")}
        # (The underscore in _header says that the header line is not used in this loop.)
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
                # The search sequence: the contig in upper case, followed by a copy of its first
                # EXTENSION bases (50 kb; all of a shorter contig), so that a gene across
                # position 1 is found whole. A contig that is no circle gets one too, but is
                # not searched.
                extension = sequence[:min(len(sequence), mito_annotation.EXTENSION)]
                contig.search = (sequence + extension).upper()
                contigs.append(contig)
        # Only the circles are searched for cox1. The length of all contigs together, circles or
        # not, sets how long an intron miniprot looks for.
        circles = [contig for contig in contigs if contig.circular]
        genome_length = sum(contig.length for contig in contigs)

        # Where cox1 lies on each circle: {contig name: GeneModel}. When miniprot fails on one
        # circle, models stays empty and no circle is opened.
        models = {}
        search_failed = False
        if circles:
            # The genetic code of the sample, for miniprot and for reading the codons.
            code_number = mito_annotation.read_genetic_code(args.genetic_code_table)["number"]
            code = mito_gene_models.GeneticCode(code_number)
            try:
                models = find_cox1(circles, genome_length, code, args.proteins, args.threads)
            except subprocess.CalledProcessError as problem:
                # miniprot ran, but ended with an error.
                search_failed = True
                print(f"[FunFlux] WARNING {rule_and_sample}: miniprot failed (exit status {problem.returncode}; its "
                      "messages are above this line), so the circular contig(s) keep the beginning the "
                      "assembler gave them.")
            except OSError as problem:
                # miniprot is not there, or there but not a program that this computer can run.
                # Any other file that cannot be read or written is an error of its own (below).
                if problem.filename != "miniprot":
                    raise
                search_failed = True
                print(f"[FunFlux] WARNING {rule_and_sample}: miniprot could not be started, so the circular "
                      "contig(s) keep the beginning the assembler gave them.")

        # Open the circles, and write all contigs in their old order. The row says whether a
        # contig is opened, and where; the header lines stay as they were.
        rows = []
        opened = []
        earlier_file = os.path.basename(args.contigs)
        for contig in contigs:
            header, sequence = records[contig.name]
            row = table_row(contig, models.get(contig.name), search_failed, earlier_file)
            if row["opened"] == "at_cox1":
                # The strand on which cox1 lies, as the row says it.
                strand = "-" if row["direction"] == "reversed" else "+"
                sequence = open_circle(sequence, row["first_base"], strand)
            rows.append(row)
            opened.append((header, sequence))
        mito_copies.write_fasta(args.fasta, opened)
        write_table(args.table, rows)
    except (mito_annotation.InputError, OSError) as problem:
        # An input that cannot be used, or a file that cannot be read or written.
        print(f"[FunFlux] ERROR {rule_and_sample}: {problem}")
        return 1

    # The lines for the log and the console: one per circle, or one that says there is none.
    # After a failed search there is no line here, because the WARNING above has said it.
    if not contigs:
        print(f"[FunFlux] NOTE {rule_and_sample}: no mitochondrial contig, so nothing was opened.")
    elif not circles:
        print(f"[FunFlux] NOTE {rule_and_sample}: no contig is shown to be a circle, so every contig keeps its beginning.")
    elif not search_failed:
        for row in rows:
            if row["circular"] == "yes":
                print(f"[FunFlux] NOTE {rule_and_sample}: contig {row['contig']} {row['note']}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

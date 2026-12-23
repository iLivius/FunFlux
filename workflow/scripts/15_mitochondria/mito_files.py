#!/usr/bin/env python3
"""Write the annotation of a mitochondrial genome as GenBank, GFF3 and FASTA files.

NEW in FunFlux 2.2.0. Not run on its own: mito_annotation.py (rule
annotate_mitochondrion, 15_mitochondria.smk) imports it. That script finds the
genes and writes the tables; this one writes the same genes into four files that
other programs can open: {sample}_mito.gbk, {sample}_mito.gff3,
{sample}_mito_proteins.faa and {sample}_mito_cds.fna, in
04.annotation/{sample}/mitochondrion/.
"""

# =============================================================================
# THE FOUR FILES, AND WHERE THEIR CONTENT COMES FROM
# =============================================================================
#   GenBank   the sequence with its genes, exons, introns and proteins in one file,
#             for programs that show or edit an annotated sequence
#   GFF3      the same genes without the sequence, one line per gene, exon or intron,
#             for genome browsers and for counting RNA-seq reads per gene;
#             contigs_mitochondrial.fasta is the genome that goes with it
#   proteins  the proteins of the protein genes, then those of the ORFs (FASTA)
#   CDS       their coding sequences, the exons joined, stop codon included (FASTA)
#
#   mito_annotation.py: the genes found, in memory
#        |--> the tables
#        +--> file_features(): one Feature (below) per gene, ORF and intron
#                  |
#                  +--> write_files() --> write_genbank(), write_gff3(), write_fasta()
#
# Tables and files are written by one job from the same genes, so they always agree. Four
# things stand in the tables only: weak matches, which are probably not genes; extra rRNA
# matches (a piece of the gene, a second copy or a false match); gaps too short for an
# intron, so an intron number can be missing in the files; and the evidence, such as the
# closest reference protein, scores and E-values.
#
# =============================================================================
# POSITIONS, AND A GENE ACROSS POSITION 1
# =============================================================================
# Positions count from 1 along the + strand of the contig, as in the tables. Position 1
# of a circular contig is just where the circle was opened, so a gene can run across it.
# Such a gene is held here with positions that count on past the contig's end: on a
# contig of 82,375 bp, a gene from 82,300 to 200 is held as 82,300 to 82,575 (200 +
# 82,375). The two formats write it in two ways:
#   GenBank  cuts it at position 1 and joins the two stretches, with the numbers of the
#            tables: join(82300..82375,1..200)
#   GFF3     keeps 82300 to 82575, as the GFF3 specification asks for a circular
#            sequence. The contig's own line then says Is_circular=true.
#
# =============================================================================
# ENDS THAT ARE NOT KNOWN, AND GENES WITHOUT A PROTEIN
# =============================================================================
# When an end of a gene counts as not known:
#   protein gene  its start, when the first codon is not ATG; its end, when there is no
#                 stop codon; and either end where a linear contig has probably cut it off,
#                 because the contig ends close by and the reference protein goes on
#                 (mito_gene_models.py, finish_models())
#   rRNA, tRNA    an end within 100 bases (rRNA) or 5 bases (tRNA) of the end of a linear
#                 contig (mito_annotation.py, rrna_feature() and trna_feature())
#   ORF           its start, always (mito_annotation.py, orf_feature()); its end, when a
#                 linear contig ends before a stop codon
# This is not the status "partial" of the genes table, which says that a contig end may cut
# the gene: a gene that starts with TTG can be complete there, and have an unknown start here.
#
# The files mark an end that is not known in the usual way of each format:
#   GenBank  "<" before the lowest or ">" before the highest position: <365..1390
#   GFF3     partial=true on every line of the gene and, on the line that holds this end,
#            start_range=.,365 (the lowest position) or end_range=1390,. (the highest),
#            as in NCBI's own GFF3 files
#   FASTA    [partial=5'] (the start) or [partial=3'] (the end) in the header line
#
# These formats mean by it that the gene goes on beyond that position. Here it only means
# "not known": a start that was guessed, such as that of every ORF, can also lie further
# inside the gene.
#
# A protein gene with a stop codon inside, or whose bases are not a whole number of
# codons, cannot be translated from end to end. It gets no protein, so it stands in the CDS
# file but not in the protein file. GenBank, GFF3 and the CDS file mark it "pseudo", the
# word GenBank uses for any gene that cannot be translated, also when an error in the
# sequence is the reason.

import datetime
import warnings
from dataclasses import dataclass, field

from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

# mito_gene_models.py sits in the same folder as this script; to_contig() turns
# positions that count on past the end of a circular contig into the contig's own.
from mito_gene_models import to_contig


# =============================================================================
# A GENE, READY TO BE WRITTEN
# =============================================================================

@dataclass
class Feature:
    """One gene, ORF or intron, with everything the four files say about it."""
    kind: str                 # "protein gene", "ORF", "rRNA gene", "tRNA gene" or "intron"
    gene: str                 # the gene's name in the tables: cox1, ORF3, rnl or trnW(uca);
                              # for an intron, the gene that it splits
    gene_id: str              # a name for this gene that no other gene of the genome has:
                              # mito_cox1, mito_ORF3, mito_rnl, mito_tRNA5
    contig: str
    contig_length: int
    strand: str
    pieces: list              # [(start, end)] along the + strand: the exons of a gene, or
                              # the one stretch of an intron
    tool: str                 # the program that found it
    product: str = ""         # what the gene encodes: "cytochrome b", "tRNA-Trp"
    notes: list = field(default_factory=list)     # remarks, such as those of the tables
    start_known: bool = True
    end_known: bool = True
    coding: str = ""          # protein genes and ORFs: the exons joined, from start to stop
    protein: str = ""         # and their protein, or "" when it cannot be translated
    intron_number: int = 0    # introns: the number in the gene, as in the introns table
    intron_group: str = ""    # introns: "group I", "group II", "unknown" or "not searched"

    @property
    def start(self):
        return self.pieces[0][0]

    @property
    def end(self):
        return self.pieces[-1][1]

    def known_ends(self):
        """Whether the lowest and whether the highest position of the gene are known.
        On the - strand, the gene starts at its highest position."""
        if self.strand == "+":
            return self.start_known, self.end_known
        return self.end_known, self.start_known


def protein_of(coding, code):
    """The protein of a coding sequence, without its stop, or "" when the sequence cannot
    be translated from end to end: a stop codon lies inside it, or its bases are not a
    whole number of codons. The first codon is translated like any other. (In a gene
    whose start is known, it is ATG.) mito_annotation.py calls this for each protein gene
    and ORF; code is the sample's GeneticCode (mito_gene_models.py)."""
    protein = code.translate(coding)
    if protein.endswith("*"):
        protein = protein[:-1]
    if "*" in protein or len(coding) % 3 != 0:
        return ""
    return protein


def contig_stretches(pieces, contig_length):
    """The pieces of a gene in the contig's own positions. A piece that crosses position 1
    of a circular contig becomes two stretches, one at each end of the contig."""
    stretches = []
    for start, end in pieces:
        stretches.extend(to_contig(start, end, contig_length))
    return stretches


# =============================================================================
# GENBANK
# =============================================================================
# Biopython writes the format. It takes one SeqRecord per contig, which holds the
# sequence and a list of SeqFeatures. Each SeqFeature is one entry of the file's feature
# table: its type (gene, CDS, tRNA, ...), its place, and its qualifiers, the /name=value
# lines below it.

# The entry that each kind of gene gets below its "gene" entry. CDS is the coding
# sequence. The GFF3 file uses the same words.
ENTRY_TYPES = {"protein gene": "CDS", "ORF": "CDS", "rRNA gene": "rRNA", "tRNA gene": "tRNA"}


def genbank_location(feature, pieces):
    """The place of a feature, for Biopython, which turns it into GenBank's form, such as
    complement(join(120..340,600..>755)). pieces are the exons, or the one stretch from
    the first to the last base of the gene.

    Three things differ from the tables:
      * Biopython counts the start of a stretch from 0, so it is one less;
      * the stretches go in the order in which the gene is read: on the - strand, the last
        one first. In the other order Biopython still writes the file, without a message,
        but whoever reads it gets a wrong protein;
      * an end that is not known is marked: "<" at the lowest position of the feature, ">"
        at the highest, on either strand.
    """
    low_known, high_known = feature.known_ends()
    stretches = contig_stretches(pieces, feature.contig_length)
    parts = []
    for number, (start, end) in enumerate(stretches, start=1):
        low, high = start - 1, end
        if number == 1 and not low_known:
            low = BeforePosition(low)
        if number == len(stretches) and not high_known:
            high = AfterPosition(high)
        parts.append(SimpleLocation(low, high, strand=1 if feature.strand == "+" else -1))
    if feature.strand == "-":
        parts.reverse()
    if len(parts) == 1:
        return parts[0]
    return CompoundLocation(parts)


def genbank_entries(feature, code_number):
    """The entries of one Feature: for an intron, a single "intron" entry; for a gene, a
    "gene" entry from its first to its last base, then its CDS, rRNA or tRNA entry with
    the exons joined."""
    place = genbank_location(feature, feature.pieces)
    names = {"gene": feature.gene, "locus_tag": feature.gene_id}
    if feature.kind == "intron":
        qualifiers = dict(names)
        qualifiers["number"] = feature.intron_number
        qualifiers["note"] = "; ".join(feature.notes)
        return [SeqFeature(place, type="intron", qualifiers=qualifiers)]

    entry_type = ENTRY_TYPES[feature.kind]
    gene_qualifiers = dict(names)
    qualifiers = dict(names)
    notes = list(feature.notes)
    if entry_type == "CDS":
        qualifiers["codon_start"] = 1          # the first base is the first of a codon
        qualifiers["transl_table"] = code_number
    if entry_type == "CDS" and not feature.protein:
        # /pseudo has no value; Biopython writes it so when the value is None. A gene marked
        # so has no /product, so what it encodes goes to the start of the note.
        gene_qualifiers["pseudo"] = None
        qualifiers["pseudo"] = None
        notes.insert(0, feature.product)
    else:
        qualifiers["product"] = feature.product
    if notes:
        qualifiers["note"] = "; ".join(notes)
    if feature.protein:
        qualifiers["translation"] = feature.protein
    whole_gene = genbank_location(feature, [(feature.start, feature.end)])
    return [SeqFeature(whole_gene, type="gene", qualifiers=gene_qualifiers),
            SeqFeature(place, type=entry_type, qualifiers=qualifiers)]


def write_genbank(path, contigs, features, species, sample, code_number, remarks):
    """The GenBank file: one record per contig, in the order of the contigs, each with its
    sequence and its features. The remarks are the record's COMMENT. Without a contig the
    file is empty."""
    records = []
    for contig in contigs:
        record = SeqRecord(Seq(contig.sequence), id=contig.name, name=contig.name,
                           description=f"{species} mitochondrion, sample {sample}, contig {contig.name}")
        record.annotations = {
            "molecule_type": "DNA",
            "topology": "circular" if contig.circular else "linear",
            "data_file_division": "PLN",       # GenBank's division of plants and fungi
            "date": datetime.date.today(),
            # Without this line, Biopython reads a SPAdes contig name that ends in .068531 as
            # a name with a version number, and writes .68531.
            "accession": contig.name,
            "source": f"mitochondrion {species}",
            "organism": species,
            "comment": list(remarks),
        }
        # The first entry of every GenBank record says what the sequence comes from. The
        # sample's name stands as the strain, as in funannotate's files.
        source = {"organism": species, "organelle": "mitochondrion", "mol_type": "genomic DNA",
                  "strain": sample}
        record.features.append(SeqFeature(SimpleLocation(0, contig.length), type="source",
                                          qualifiers=source))
        for feature in features:
            if feature.contig == contig.name:
                record.features.extend(genbank_entries(feature, code_number))
        records.append(record)
    with open(path, "w", encoding="utf-8") as out, warnings.catch_warnings():
        # A long contig name, such as those of SPAdes, makes the first line of the record
        # longer than usual. GenBank allows that since 2018, so Biopython's warning is not
        # shown.
        warnings.filterwarnings("ignore", message="Increasing length of locus line",
                                category=BiopythonWarning)
        SeqIO.write(records, out, "genbank")


# =============================================================================
# GFF3
# =============================================================================
# A GFF3 file is a table of nine columns without a header line: the contig, the program,
# the type of the line, start, end, score (none here), strand, phase (for a CDS line) and
# the attributes, name=value pairs separated by semicolons. Parent=mito_cox1 ties a line
# to the one with ID=mito_cox1. The types used here, and what lies below what:
#   gene                    from its first to its last base
#     CDS                   one line per exon, all with the same ID
#     rRNA or tRNA          from its first to its last base
#       exon                one line per exon
#   group_I_intron, group_II_intron or intron
#                           without a Parent, because IGV does not draw an intron that is
#                           tied to its gene

# The type of an intron's line: terms of the Sequence Ontology, the word list of GFF3.
INTRON_TYPES = {"group I": "group_I_intron", "group II": "group_II_intron"}


def gff3_text(text):
    """A text for column 9, where % ; = & , and a tab or line break have a meaning of their
    own. Each is written as % and its character code, as in web addresses: a comma becomes
    %2C. The % sign goes first, so that the % signs added for the others are not replaced
    again."""
    for character in "%;=&,\t\n\r":
        text = text.replace(character, f"%{ord(character):02X}")
    return text


def gff3_attributes(attributes):
    """Column 9, from {name: value} or {name: list of values}: name=value pairs, separated by
    semicolons. The values of a list are separated by commas; an empty list is left out."""
    pairs = []
    for name, value in attributes.items():
        values = value if isinstance(value, list) else [value]
        if values:
            pairs.append(name + "=" + ",".join(gff3_text(str(item)) for item in values))
    return ";".join(pairs)


def gff3_marks(feature, start, end):
    """The attributes that mark a gene that is not whole, for its line from start to end:
    pseudo=true when it cannot be translated; partial=true when one of its ends is not
    known, and start_range or end_range on a line that begins or ends right there. The dot
    in these two stands for "not known"."""
    marks = {}
    if feature.coding and not feature.protein:
        marks["pseudo"] = "true"
    low_known, high_known = feature.known_ends()
    if not low_known or not high_known:
        marks["partial"] = "true"
    if not low_known and start == feature.start:
        marks["start_range"] = [".", start]
    if not high_known and end == feature.end:
        marks["end_range"] = [end, "."]
    return marks


def gff3_line(feature, line_type, start, end, phase, attributes):
    """One line of a Feature. Its column 9 holds the attributes given and the marks of a gene
    that is not whole."""
    column_9 = dict(attributes)
    column_9.update(gff3_marks(feature, start, end))
    columns = [feature.contig, feature.tool, line_type, str(start), str(end), ".", feature.strand,
               str(phase), gff3_attributes(column_9)]
    return "\t".join(columns) + "\n"


def gff3_lines(feature, code_number):
    """The lines of one Feature: an intron's one line, or the gene's line and those below it.
    The exons come in the order in which the gene is read: on the - strand, the last one
    first."""
    start, end = feature.start, feature.end
    if feature.kind == "intron":
        line_type = INTRON_TYPES.get(feature.intron_group, "intron")
        return [gff3_line(feature, line_type, start, end, ".", {
            "ID": f"{feature.gene_id}.intron{feature.intron_number}",
            "Name": f"{feature.gene} intron {feature.intron_number}",
            "gene": feature.gene, "number": feature.intron_number, "Note": feature.notes})]

    # The notes stand on the gene's line only: a gene of ten exons would repeat them ten times.
    lines = [gff3_line(feature, "gene", start, end, ".", {
        "ID": feature.gene_id, "Name": feature.gene, "gene": feature.gene, "Note": feature.notes})]
    entry_type = ENTRY_TYPES[feature.kind]
    exons = feature.pieces if feature.strand == "+" else list(reversed(feature.pieces))

    if entry_type == "CDS":
        bases_before = 0                       # the coding bases in the exons already written
        for exon_start, exon_end in exons:
            # The phase: how many bases at the start of this exon finish a codon that began
            # in the exon before (0, 1 or 2).
            phase = (3 - bases_before % 3) % 3
            lines.append(gff3_line(feature, "CDS", exon_start, exon_end, phase, {
                "ID": f"{feature.gene_id}.cds", "Parent": feature.gene_id, "gene": feature.gene,
                "product": feature.product, "transl_table": code_number}))
            bases_before += exon_end - exon_start + 1
        return lines

    rna_id = f"{feature.gene_id}.rna"
    lines.append(gff3_line(feature, entry_type, start, end, ".", {
        "ID": rna_id, "Parent": feature.gene_id, "gene": feature.gene, "product": feature.product}))
    for number, (exon_start, exon_end) in enumerate(exons, start=1):
        lines.append(gff3_line(feature, "exon", exon_start, exon_end, ".", {
            "ID": f"{feature.gene_id}.exon{number}", "Parent": rna_id, "gene": feature.gene}))
    return lines


def write_gff3(path, contigs, features, species, code_number, remarks):
    """The GFF3 file: the version line, one line with the length of each contig, the remarks
    as comment lines, then for each contig a "region" line, which describes the contig as a
    whole, and the lines of its features."""
    with open(path, "w", encoding="utf-8") as out:
        out.write("##gff-version 3\n")
        for contig in contigs:
            out.write(f"##sequence-region {contig.name} 1 {contig.length}\n")
        for remark in remarks:
            out.write(f"# {remark}\n")
        for contig in contigs:
            attributes = {"ID": contig.name, "Name": contig.name}
            if contig.circular:
                attributes["Is_circular"] = "true"
            attributes["organism"] = species
            attributes["genome"] = "mitochondrion"
            columns = [contig.name, "FunFlux", "region", "1", str(contig.length), ".", "+", ".",
                       gff3_attributes(attributes)]
            out.write("\t".join(columns) + "\n")
            for feature in features:
                if feature.contig == contig.name:
                    out.writelines(gff3_lines(feature, code_number))


# =============================================================================
# FASTA
# =============================================================================

def fasta_header(feature, sample, code_number):
    """The header line of a gene, the same in the protein and in the CDS file: a name with
    the sample in front, so that the files of several samples can be joined, then the
    gene's name and facts in square brackets, in the way of NCBI's own CDS files."""
    exons = contig_stretches(feature.pieces, feature.contig_length)
    exons_text = ",".join(f"{start}-{end}" for start, end in exons)
    words = [f"{sample}_{feature.gene_id}", feature.gene, f"[protein={feature.product}]",
             f"[contig={feature.contig}]", f"[strand={feature.strand}]", f"[exons={exons_text}]",
             f"[transl_table={code_number}]"]
    unknown = []
    if not feature.start_known:
        unknown.append("5'")
    if not feature.end_known:
        unknown.append("3'")
    if unknown:
        words.append(f"[partial={','.join(unknown)}]")
    if not feature.protein:
        words.append("[pseudo=true]")
    return " ".join(words)


def write_fasta(protein_path, cds_path, features, sample, code_number):
    """The proteins and the coding sequences, 80 letters per line: the protein genes, then
    the ORFs. A gene that cannot be translated is in the CDS file only."""
    protein_genes = [feature for feature in features if feature.kind == "protein gene"]
    orfs = [feature for feature in features if feature.kind == "ORF"]
    with open(protein_path, "w", encoding="utf-8") as proteins, open(cds_path, "w", encoding="utf-8") as cds:
        for feature in protein_genes + orfs:
            header = fasta_header(feature, sample, code_number)
            write_fasta_record(cds, header, feature.coding)
            if feature.protein:
                write_fasta_record(proteins, header, feature.protein)


def write_fasta_record(out, header, sequence):
    """One FASTA record: the header line, then the sequence, 80 letters per line."""
    out.write(f">{header}\n")
    for i in range(0, len(sequence), 80):
        out.write(sequence[i:i + 80] + "\n")


# =============================================================================
# ALL FOUR
# =============================================================================

def write_files(args, contigs, features, code_number, incomplete):
    """Write the four files; mito_annotation.py calls this once per sample.

    Takes in:  args, that script's options, with the four paths, the sample's name and its
               species; the contigs; the features, in the order in which to write them; the
               number of the genetic code; and incomplete, True when a tool failed.
    Without a contig, the GFF3 file holds its version line and a comment that says why, and
    the other three files are empty.
    """
    species = args.species.replace("_", " ")
    if contigs:
        remarks = ["Automatic annotation by FunFlux: a draft, made by comparison with the genes of other "
                   "fungi. Check it by hand before you publish it or submit it to a database."]
    else:
        remarks = ["No mitochondrial contig was set apart, so nothing was annotated (see the summary)."]
    if incomplete:
        # Rule draw_mitochondrion_map looks for the word INCOMPLETE and its colon in the
        # GenBank file, and then draws no map.
        remarks.append("INCOMPLETE: a tool failed, so something is missing here. The summary says what.")
    write_genbank(args.genbank, contigs, features, species, args.sample, code_number, remarks)
    write_gff3(args.gff3, contigs, features, species, code_number, remarks)
    write_fasta(args.proteins_fasta, args.cds_fasta, features, args.sample, code_number)

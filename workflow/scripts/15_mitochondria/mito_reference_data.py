#!/usr/bin/env python3
"""Take the reference proteins and rRNA models out of MITOS2's fungal data.

NEW in FunFlux 2.2.0. Run once per output folder by rule
mitochondrion_reference_data (15_mitochondria.smk), after the rule has
downloaded refseq89f.tar.bz2 and checked its checksum. The script reads the
archive without unpacking it to disk and writes two files that rule
annotate_mitochondrion reads for every sample: the reference proteins of the
15 mitochondrial protein genes, and the two rRNA models. Rule
open_mitochondrion_at_cox1 reads the proteins too.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# FunFlux finds the protein genes of a mitochondrial genome by aligning known
# mitochondrial proteins to it (miniprot), and its two rRNA genes by searching it
# with models of the two rRNAs (Infernal's cmsearch). Both come from the
# reference data of MITOS2 (Donath et al. 2019), set refseq89f: the
# mitochondrial genomes of 304 fungi in NCBI RefSeq release 89, 295 of which
# give proteins of the 15 core genes. The data are
# published on Zenodo (doi:10.5281/zenodo.4284483) under the licence CC BY 4.0,
# which allows their use with credit; FunFlux uses the data, not MITOS2's
# software.
#
# The archive holds more than FunFlux needs: proteins of homing endonucleases
# and plasmid polymerases, models of each tRNA, of the group I and group II
# introns (FunFlux uses Rfam's instead, shipped in workflow/data/mitochondrion/)
# and of the animal replication origin, BLAST indexes. This script keeps two
# things:
#   * the proteins of the 15 core genes (CORE_GENES): one FASTA file per gene in
#     the archive, here joined into one file. miniprot reports the name of the
#     protein it aligned, so each protein gets a name that says its gene, its
#     record and its species, and that no other protein has:
#         cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta
#     (gene | the archive's record name, which holds the genome's accession and
#     the protein's place in it | the species, spaces made underscores). The
#     annotation reads the gene from the first part. The record name keeps the
#     names apart: a genome with two copies of a gene, or a gene in two pieces,
#     has two records, and two proteins with the same name would be mixed up.
#     Nine proteins are left out, because they are not the gene whose name they
#     carry (NOT_THE_GENE).
#   * the two rRNA models, rrnS.cm (small subunit) and rrnL.cm (large subunit),
#     joined into one file for cmsearch. They are covariance models: each
#     describes an RNA by its sequence and its folding. Their names inside the
#     files are rrnS-bact and rrnL-bact: they were built from the bacterial-type
#     rRNAs of the fungal mitochondria.
#
# =============================================================================
# THE FILES
# =============================================================================
#   in  --archive       refseq89f.tar.bz2, as downloaded from Zenodo by the rule
#                       (saved as refseq89f.download.tar.bz2; its checksum
#                       already checked)
#   out --proteins      the reference proteins, FASTA (3,882 proteins)
#   out --rrna-models   rrnS and rrnL in one file (Infernal covariance models)
#
# The script prints one "[FunFlux] NOTE" line with what it kept; a problem with
# the archive stops the job with a "[FunFlux] ERROR" line. It uses only Python's
# standard library (tarfile reads the bzip2-compressed archive).

import argparse
import os
import sys
import tarfile


# The 15 protein genes FunFlux looks for (the same list as PRODUCTS in
# mito_gene_models.py). The archive also holds dpo, rpo (the DNA and RNA
# polymerases of mitochondrial plasmids), giy and lagli (homing endonucleases)
# and rps5; these are not genes of every mitochondrial genome, so they are left
# out. Endonucleases are found in another way: by their Pfam domains in the ORFs
# (rule annotate_mitochondrion).
CORE_GENES = ["atp6", "atp8", "atp9", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
              "nad3", "nad4", "nad4L", "nad5", "nad6", "rps3"]

# Proteins of the archive that carry the name of a core gene but are another protein, mostly
# the homing endonuclease or the maturase of an intron inside that gene. (LAGLIDADG and
# GIY-YIG, below, are two families of homing endonucleases, named after amino acids that
# their members share.) In a genome of a related species such a protein matches from end to
# end, better than the real gene with its introns, and would be reported in its place: with
# "cob" of Fusarium graminearum among the references, 20 genomes of the tests, 16 of them of
# Fusarium, got an endonuclease as their cob.
# How they were found: all proteins of a gene were compared with each other (blastp). Nearly
# every protein matches those of 9 in 10 other species over half of its length; each of the
# proteins below matches those of at most 1 in 70. (rps3, nad6 and some nad4L are less
# conserved, and match fewer.) Only proteins of normal length were looked at, because the
# annotation never uses the others.
# {record name in the archive: what it is}
NOT_THE_GENE = {
    "NC_037233:atp9--1-6909-7193": "atp9 of Alectoria fallacina: like no known atp9",
    "NC_009493:cob_0-1-55071-56339": "cob of Fusarium graminearum: LAGLIDADG endonuclease",
    "NC_035254:cob-1-43359-44624": "cob of Esteya vermicola: LAGLIDADG endonuclease",
    "NC_018044:cob_2-1-44828-45881": "cob of Saccharomyces paradoxus: maturase of its third intron (LAGLIDADG family)",
    "NC_005253:cox1_1-1-13439-15490": "cox1 of Candida parapsilosis: group II intron maturase",
    "NC_022435:cox1_0-1-41763-43040": "cox1 of Candida prachuapensis: LAGLIDADG endonuclease",
    "NC_025331:cox1_1-1-17615-18838": "cox1 of Kluyveromyces marxianus: LAGLIDADG endonuclease",
    "NC_011194:nad1_0-1-23548-24582": "nad1 of Cordyceps brongniartii: GIY-YIG endonuclease",
    "NC_037233:nad5-1-55337-57418": "nad5 of Alectoria fallacina: half nad5, half endonuclease",
}

# Where the files sit inside the archive. In the first path, {gene} stands for the name of
# the gene in lower case: write_proteins() puts it in. The two rRNA models are listed in the
# order in which they are written to the output.
PROTEIN_FILE = "refseq89f/featureProt/{gene}.fas"
RRNA_MODEL_FILES = ["refseq89f/ncRNA/rrnS.cm", "refseq89f/ncRNA/rrnL.cm"]


class InputError(Exception):
    """A problem with the archive; main() turns it into a [FunFlux] ERROR line.

    Raised when the archive lacks a file this script needs, when it holds no protein of
    one of the 15 genes, and when a file of rRNA models is not an Infernal file. The
    text of the error says which, and becomes the text of the line.
    """


def read_member(archive, name):
    """The text of one file inside the open archive, or an InputError.

    Takes in:  archive, the archive as main() opened it with tarfile, Python's reader
               of .tar files; and name, the path of one file inside it, for example
               "refseq89f/featureProt/cox1.fas".
    Does:      reads that one file from the archive straight into memory, so nothing
               is unpacked to disk.
    Gives back the whole file as one text. When the archive has no file of that name,
    it is not refseq89f, and the job stops. Used by write_proteins() and
    write_rrna_models().
    """
    # tarfile calls every file and folder inside an archive a member. getmember() looks
    # one up by its path, and raises a KeyError when there is none.
    try:
        member = archive.getmember(name)
    except KeyError:
        raise InputError(f"the archive has no file {name}; is it MITOS2's refseq89f?")
    # extractfile() opens the member for reading. It gives None for a member that is no
    # file, such as a folder.
    handle = archive.extractfile(member)
    if handle is None:
        raise InputError(f"{name} in the archive is not a file")
    # What is read from an archive are raw bytes; decode() makes them text.
    return handle.read().decode("utf-8")


def fasta_records(text):
    """The (header, sequence) pairs of a FASTA text; the header without its '>'.

    Takes in the text of one protein file of the archive (from read_member()). Gives
    back a list in the order of the file, for example
        [("NC_037773:cox1-a-1-0-8277 Russula compacta", "MISEDSCMDWRLYS..."), ...]
    A sequence that goes over several lines is joined into one. A text without any
    header line gives an empty list. Used by write_proteins().
    """
    records = []
    header = None       # the header of the record being read; None before the first one
    parts = []          # the sequence lines of that record, joined when it is complete
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            # A new header closes the record before it.
            if header is not None:
                records.append((header, "".join(parts)))
            header = line[1:]
            parts = []
        elif line:
            parts.append(line)
    # The last record has no header after it that would close it.
    if header is not None:
        records.append((header, "".join(parts)))
    return records


def protein_name(gene, header):
    """The unique name of one reference protein: gene|record|species.

    Takes in:  gene, a name from CORE_GENES; and header, the archive's header line
               without its ">": the record name, a space and the species, for example
               "NC_037773:cox1-a-1-0-8277 Russula compacta".
    Gives back "cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta". The spaces of the
    species become underscores, because the name of a FASTA record ends at its first
    space. A header without a species gets unknown_species.
    miniprot writes this name next to every alignment of the protein, and
    mito_gene_models.py takes the gene, the genome's accession and the species out of
    it again. Called by write_proteins().
    """
    # Cut at the first space only: the species has a space of its own.
    words = header.split(" ", 1)
    record = words[0]
    if len(words) > 1:
        species = words[1].strip().replace(" ", "_")
    else:
        species = "unknown_species"
    return f"{gene}|{record}|{species}"


def write_proteins(archive, path):
    """Write the proteins of the 15 core genes, except those listed in NOT_THE_GENE; give back
    how many proteins were written, from how many genomes, and how many were left out.

    Takes in:  archive, the open archive, which holds one FASTA file per gene
               (PROTEIN_FILE); and path, the FASTA file to write (--proteins).
    Does:      goes through the genes in the order of CORE_GENES and writes each protein
               as two lines, its unique name (protein_name()) and its sequence:
                   >cox1|NC_037773:cox1-a-1-0-8277|Russula_compacta
                   MISEDSCMDWRLYSTNAKEIGTLYLVFAIF...
               A gene without any protein in the archive stops the job: the annotation
               finds a gene only by comparison with these proteins, so it would miss
               that gene in every sample.
    Gives back three numbers, for refseq89f (3882, 295, 9), which main() puts into its
    NOTE line. Two rules search the mitochondrial genome with these proteins (miniprot):
    open_mitochondrion_at_cox1 with those of cox1 alone, annotate_mitochondrion with all
    of them. Called by main().
    """
    used_names = set()      # the names written so far, to notice one that repeats
    genomes = set()         # the accessions of the genomes that gave a protein
    count = 0
    left_out = 0
    with open(path, "w", encoding="utf-8") as out:
        for gene in CORE_GENES:
            # The archive names its protein files in lower case: nad4L is in nad4l.fas.
            member_name = PROTEIN_FILE.format(gene=gene.lower())
            records = fasta_records(read_member(archive, member_name))
            if not records:
                raise InputError(f"the archive holds no {gene} protein")
            for header, sequence in records:
                # The record name is the header up to its first space. NOT_THE_GENE lists
                # the proteins to leave out by that name.
                if header.split(" ", 1)[0] in NOT_THE_GENE:
                    left_out += 1
                    continue
                name = protein_name(gene, header)
                # The record names of the 15 genes are unique in refseq89f; should one
                # repeat in another version of the data, a number keeps the names apart:
                # the second gets _2, the third _3.
                number = 2
                unique = name
                while unique in used_names:
                    unique = f"{name}_{number}"
                    number += 1
                used_names.add(unique)
                # The accession of the genome is what stands before the first ":".
                genomes.add(header.split(":", 1)[0])
                # rstrip() removes a "*" at the end: it stands for the stop codon and is no
                # amino acid, but miniprot would count it as one more position of the
                # protein. No protein of refseq89f has one, so this is a safeguard.
                out.write(f">{unique}\n{sequence.rstrip('*')}\n")
                count += 1
    return count, len(genomes), left_out


def write_rrna_models(archive, path):
    """Write the two rRNA models into one file; give back their names.

    Takes in:  archive, the open archive; and path, the file to write (--rrna-models).
    Does:      copies the two files of RRNA_MODEL_FILES one after the other, unchanged:
               cmsearch searches with every model that its model file holds. A file that
               does not begin like an Infernal model stops the job.
    Gives back the names of the models, ["rrnS-bact", "rrnL-bact"], which main() puts
    into its NOTE line. The annotation knows the two rRNA genes by these names
    (RRNA_MODELS in mito_annotation.py), as cmsearch writes them next to each match.
    cmsearch reads the file in rule annotate_mitochondrion. Called by main().
    """
    names = []
    with open(path, "w", encoding="utf-8") as out:
        for member_name in RRNA_MODEL_FILES:
            text = read_member(archive, member_name)
            # A model file of Infernal begins with its format, then the name of the model:
            #     INFERNAL1/a [1.1.2 | July 2016]
            #     NAME     rrnS-bact
            if not text.startswith("INFERNAL1"):
                raise InputError(f"{member_name} in the archive is not an Infernal model")
            # Only the first NAME line is needed. The file holds a second one further down, with
            # the same name: that of the sequence profile that comes with the model, which
            # describes the rRNA by its sequence alone, without its folding. The annotation
            # searches with that profile (RRNA_SEARCH in mito_annotation.py).
            for line in text.splitlines():
                if line.startswith("NAME "):
                    names.append(line.split()[1])
                    break
            out.write(text)
            # The next model has to begin on a new line.
            if not text.endswith("\n"):
                out.write("\n")
    return names


def build_parser():
    """The command-line options; rule mitochondrion_reference_data gives all of them.

    The opening text describes the three files under "THE FILES". argparse, Python's
    reader of the command line, ends the script with a message when an option is missing,
    and prints the help texts below for --help. Called by main().
    """
    parser = argparse.ArgumentParser(
        description="Take the reference proteins and rRNA models out of MITOS2's refseq89f data (FunFlux).")
    parser.add_argument("--archive", required=True, help="refseq89f.tar.bz2, downloaded from Zenodo")
    parser.add_argument("--proteins", required=True, help="the output FASTA of reference proteins")
    parser.add_argument("--rrna-models", required=True, help="the output file of the two rRNA models")
    return parser


def main(argv=None):
    """Read the archive and write the two files.

    Takes in:  argv, the command-line words (None means the real command line; the
               tests pass their own).
    Does:      opens the archive, writes the proteins (write_proteins()) and the rRNA
               models (write_rrna_models()), and prints one NOTE line that says what
               they hold. The rule sends all this script prints to its log, and copies
               the NOTE or ERROR line from there to the console.
    Gives back the exit status: 0 when both files were written, 1 when the
    archive could not be used (after one "[FunFlux] ERROR" line). With 1 the rule stops
    there, and its job counts as failed.
    """
    args = build_parser().parse_args(argv)
    try:
        # Make the folders of the two output files, where they are not there yet.
        for path in (args.proteins, args.rrna_models):
            folder = os.path.dirname(path)
            if folder:
                os.makedirs(folder, exist_ok=True)
        # "r:bz2" opens the archive for reading, unpacking the bzip2 compression on
        # the way; no file is written to disk except the two outputs.
        with tarfile.open(args.archive, "r:bz2") as archive:
            proteins, genomes, left_out = write_proteins(archive, args.proteins)
            model_names = write_rrna_models(archive, args.rrna_models)
    # What can go wrong: a file is missing from the archive (InputError), a file cannot be read
    # or written (OSError), or --archive is no .tar.bz2 archive at all (TarError). A download that
    # was cut off does not come this far: the rule compares its checksum first.
    except (InputError, OSError, tarfile.TarError) as problem:
        print(f"[FunFlux] ERROR mitochondrion_reference_data: {problem}")
        return 1
    print(f"[FunFlux] NOTE mitochondrion_reference_data: {proteins} reference proteins of "
          f"{len(CORE_GENES)} genes from {genomes} fungal mitochondrial genomes, and the rRNA "
          f"models {' and '.join(model_names)}, taken from MITOS2's refseq89f data. Proteins left "
          f"out because they are not the gene whose name they carry: {left_out}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

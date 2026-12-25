#!/usr/bin/env python3
"""Work out the genetic code of a sample's mitochondrial genome.

NEW in FunFlux 2.2.0; every mode with the contamination and mitochondrion
screen. Run by rule mitochondrial_genetic_code (15_mitochondria.smk). The script
reads the mitochondrion screen's table (which contigs are mitochondrial, and the
taxonomy ID of the organism each one matched best), the NCBI taxonomy (nodes.dmp
and names.dmp, from the BLAST database folder), the species named in the
annotation table, and the setting parameters.mitochondria.genetic_code. It writes
a table of one row: the code, its name, and where it came from. Three rules read that
table: open_mitochondrion_at_cox1 (where a circular genome begins), annotate_mitochondrion
(its genes) and, when the screen for antifungal resistance (AMR) is on, amr_chroquetas,
for its run on the mitochondrial genome.
"""

# =============================================================================
# WHY THIS SCRIPT EXISTS
# =============================================================================
# A cell translates its mitochondrial genes with a genetic code of their own. In
# most fungi it is code 4 ("mold mitochondrial"), where TGA means tryptophan
# instead of a stop. Saccharomyces and most of its relatives in the family
# Saccharomycetaceae use code 3 ("yeast mitochondrial"), which also reads ATA as
# methionine and CTN as threonine; many other yeasts, Candida albicans among them,
# use code 4. A mitochondrial gene translated with the wrong code gets false stops
# or wrong amino acids: a protein cut short, or a resistance mutation reported at
# a codon that does not code for that amino acid.
#
# NCBI's taxonomy records the mitochondrial code of every taxon, in field 9 of
# nodes.dmp. The BLAST database folder that FunFlux already needs holds that file,
# and names.dmp with the names of the taxa. So the code can be looked up instead
# of guessed, which matters most in the yeasts, where the two codes are mixed.
#
# =============================================================================
# WHERE THE CODE COMES FROM, IN ORDER
# =============================================================================
# 1. A number in parameters.mitochondria.genetic_code is used as it is (source
#    "setting"). The lookup below still runs, and the note says what it gave, so
#    that a slip in the number shows.
# 2. With the setting auto (the default): the organism of the best BLAST match of
#    the confirmed mitochondrial contigs, the longest contig first (source
#    "best_hit"). The screen table keeps the taxonomy ID of each contig's best
#    match in its column best_mito_taxids. The match is a published
#    mitochondrial genome, usually of the same species or a close relative, so
#    its code is the sample's code. When the cell holds several IDs (BLAST joins
#    them with ";" when one sequence is filed under several taxa), those with a
#    mitochondrial code in the taxonomy must all have the same one; when they do
#    not, or when no ID has a code, the next contig is tried.
# 3. Without a usable match: the species named in column 2 of the annotation
#    table, looked up in names.dmp. First the name as written, then its first
#    two words (for a name with a strain added, such as "Botrytis cinerea T4"),
#    both with source "species"; each is looked for among the scientific names,
#    then among the synonyms, so that an older name such as Candida glabrata
#    finds its taxon, Nakaseomyces glabratus. Then the genus, the first word
#    (source "genus"), for a species the taxonomy does not hold yet.
# 4. When none of these gives a code: code 4, the code of most fungi (source
#    "default"), with a WARNING that asks the user to set the code if their
#    fungus uses another one.
#
# Two checks add a WARNING but do not change the code:
#   * the best match and the species of the annotation table give different
#     codes (a misnamed sample, or a contaminant's mitochondrion);
#   * two confirmed mitochondrial contigs match organisms with different codes
#     (the mitochondria of two organisms in one sample).
# With a number in the setting neither WARNING is printed: the code is then the
# user's, and the note records what the lookup found.
#
# Where a name gives more than one taxon (the same scientific name is used in
# two kingdoms, which happens with genus names), the taxa inside the fungi
# (NCBI taxonomy ID 4751) are preferred. A name that gives several taxa is used
# only when all of them that have a code have the same one.
#
# =============================================================================
# THE FILES
# =============================================================================
#   in  --screen-report   mitochondrial_screen.tsv (rule screen_mitochondria):
#                         the columns contig, length, classification and
#                         best_mito_taxids are read
#   in  --taxonomy-nodes  nodes.dmp of the NCBI taxonomy (the BLAST database
#                         folder): fields 1 (taxonomy ID), 2 (parent ID) and 9
#                         (mitochondrial genetic code) are read
#   in  --taxonomy-names  names.dmp of the same taxonomy: the scientific names
#                         and the synonyms (SYNONYM_CLASSES below)
#   out --table           mitochondrial_genetic_code.tsv, one row: sample,
#                         genetic_code, code_name, source, organism, taxid, note
#
# The log gets one "[FunFlux] NOTE" line that gives the code and where it came
# from (a WARNING instead, when the code is only the default), and the WARNING
# lines of the two checks, if any. The rule copies these lines to the console. A
# problem with the inputs stops the job with a "[FunFlux] ERROR" line.
#
# The script uses only Python's standard library, so it runs in envs/python.yaml.

import argparse
import csv
import os
import sys


# The NCBI taxonomy ID of the kingdom Fungi, used to prefer fungal taxa when a
# name belongs to taxa in two kingdoms.
FUNGI_TAXID = 4751

# The code used when nothing else gives one: code 4, the mitochondrial code of
# the filamentous fungi and of most other fungi.
DEFAULT_CODE = 4

# The names of the NCBI genetic codes, as gencode.dmp of the NCBI taxonomy dump
# gives them (July 2026). The numbers 7, 8 and 17 to 20 are not used by NCBI.
# Code 0 ("Unspecified") is what nodes.dmp gives for taxa without a
# mitochondrial code, bacteria for example; the script never uses it.
CODE_NAMES = {
    1: "Standard",
    2: "Vertebrate Mitochondrial",
    3: "Yeast Mitochondrial",
    4: "Mold Mitochondrial; Protozoan Mitochondrial; Coelenterate Mitochondrial; Mycoplasma; Spiroplasma",
    5: "Invertebrate Mitochondrial",
    6: "Ciliate Nuclear; Dasycladacean Nuclear; Hexamita Nuclear",
    9: "Echinoderm Mitochondrial; Flatworm Mitochondrial",
    10: "Euplotid Nuclear",
    11: "Bacterial, Archaeal and Plant Plastid",
    12: "Alternative Yeast Nuclear",
    13: "Ascidian Mitochondrial",
    14: "Alternative Flatworm Mitochondrial",
    15: "Blepharisma Macronuclear",
    16: "Chlorophycean Mitochondrial",
    21: "Trematode Mitochondrial",
    22: "Scenedesmus obliquus mitochondrial",
    23: "Thraustochytrium mitochondrial code",
    24: "Rhabdopleuridae Mitochondrial",
    25: "Candidate Division SR1 and Gracilibacteria",
    26: "Pachysolen tannophilus Nuclear",
    27: "Karyorelict Nuclear",
    28: "Condylostoma Nuclear",
    29: "Mesodinium Nuclear",
    30: "Peritrich Nuclear",
    31: "Blastocrithidia Nuclear",
    32: "Balanophoraceae Plastid",
    33: "Cephalodiscidae Mitochondrial",
}

# The classes of names.dmp in which the species of the annotation table is looked
# for after the scientific names. Both hold other names of the same taxon: an
# older name ("synonym": Candida glabrata for Nakaseomyces glabratus) or another
# form of the name ("equivalent name": Saccharomyces boulardii for Saccharomyces
# cerevisiae). Users often write an older name, and its genus can have another
# code (Candida: 4, Nakaseomyces: 3), so without this step the genus would give
# the wrong code. In the taxonomy of July 2026, 11 of about 40,000 fungal synonyms
# belong to more than one taxon; such a name gives a code only when its taxa agree.
# The other classes are not used: "authority" (the name with its author and year),
# "includes" and "in-part" (strains or groups that the taxon includes or only partly
# covers), "type material" (culture collection numbers), the common names,
# "acronym" and "blast name".
SYNONYM_CLASSES = {"synonym", "equivalent name"}

# The columns of the output table, in order; decide() fills them. source is one of
# setting, best_hit, species, genus and default (see the order above). taxid is the
# taxon that gave the code. organism names it: for best_hit by its scientific name (empty
# when names.dmp has none), for species and genus by the name of the annotation table that
# was found, as written there (a synonym stays as it is; only underscores become spaces).
# Both are empty for setting and default. note says in words where the code came from.
TABLE_COLUMNS = ["sample", "genetic_code", "code_name", "source", "organism", "taxid", "note"]

# The class the screen gives a contig it confirmed as the sample's own
# mitochondrial DNA. Contigs of another organism's mitochondrion
# (foreign_mitochondrial) and candidates are not used.
CONFIRMED = "confirmed_mitochondrial"


class InputError(Exception):
    """A problem with an input; main() turns it into a [FunFlux] ERROR line.

    Raised by read_confirmed_contigs(), for a table that is not the screen's or has a
    length that is not a whole number, and by main(), for a --setting that is neither auto
    nor the number of a genetic code.
    """


# =============================================================================
# READING THE INPUTS
# =============================================================================

def read_confirmed_contigs(path):
    """Read the confirmed mitochondrial contigs from the screen table.

    Takes in:  mitochondrial_screen.tsv (--screen-report), one row per contig of
               the draft assembly.
    Does:      keeps the rows whose classification is confirmed_mitochondrial,
               with the contig's length and the taxonomy ID(s) of its best BLAST
               match (best_mito_taxids). The class is read in every mode of the
               screen: in report mode the confirmed contigs stay in the
               assembly, but they are still the sample's mitochondrion.
    Gives back (contigs, has_taxid_column): contigs is a list of
    (contig, length, taxids_text), longest first (on equal lengths, the table's
    order), for example [("ctg1", 40000, "40559"), ("ctg2", 2800, "332648;40559")];
    has_taxid_column is False for a table made before FunFlux 2.2.0, which has no
    best_mito_taxids column. Without a confirmed contig the list is empty.
    Used by main().
    """
    required = {"contig", "length", "classification"}
    contigs = []
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        # errors="replace" above: a byte that is not valid text becomes a placeholder
        # character instead of stopping the job; the two files of the taxonomy are read in
        # the same way. DictReader takes the column names from the header line and gives
        # each row as {column name: text}. missing holds the needed columns that the header
        # lacks. An empty file has no header line, so it stops the job here too.
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        missing = sorted(required - columns)
        if missing:
            raise InputError(
                f"the screen table {path} lacks the column(s) {', '.join(missing)}; "
                "is it the mitochondrial_screen.tsv of rule screen_mitochondria?"
            )
        has_taxid_column = "best_mito_taxids" in columns
        for row in reader:
            # Only the confirmed contigs count. In a row that ends early the missing cells
            # are None; 'or ""' reads them as empty text, here and below.
            if (row["classification"] or "").strip() != CONFIRMED:
                continue
            # The length decides which contig is asked first, so it must be a number.
            length_text = (row["length"] or "").strip()
            if not length_text.isdigit():
                raise InputError(
                    f"the screen table {path} gives the length {length_text!r} for contig "
                    f"{row['contig']!r}, which is not a whole number"
                )
            # The taxonomy ID(s) of the best match; empty when the table lacks the column.
            taxids_text = (row.get("best_mito_taxids") or "").strip()
            contigs.append(((row["contig"] or "").strip(), int(length_text), taxids_text))
    # Longest first: item[1] is the length, and reverse=True puts the largest first. Contigs
    # of the same length keep the table's order, so the choice never depends on chance.
    contigs = sorted(contigs, key=lambda item: item[1], reverse=True)
    return contigs, has_taxid_column


def taxids_in(text):
    """Turn a best_mito_taxids cell into a list of taxonomy IDs.

    Takes in:  the cell: one ID ("40559"), several joined by ";", "0" when the
               BLAST database had no taxonomy ID for the sequence, or empty.
    Gives back the IDs above 0, as whole numbers, in their order: "332648;40559"
    gives [332648, 40559], and "0" gives an empty list. Anything that is not a whole
    number is left out. Used by main() and decide().
    """
    taxids = []
    for part in text.split(";"):
        part = part.strip()
        if part.isdigit() and int(part) > 0:
            taxids.append(int(part))
    return taxids


def names_to_try(species):
    """The names to look up for the species of the annotation table, in order.

    Takes in:  column 2 of the annotation table, for example "Botrytis cinerea"
               or "Botrytis_cinerea" (the underscore form is common in file
               names, so it is read as a space).
    Gives back a list of (source, name as written, name in lower case): the
    whole name; its first two words, when the name has more than two (a strain
    or a note added after the species); its first word, the genus, when the
    name has more than one. The first two have the source "species", the last
    "genus". Names that would repeat an earlier one are left out. The lookup
    ignores capitals, so each name also comes in lower case. For example,
    "Botrytis cinerea T4" gives
        [("species", "Botrytis cinerea T4", "botrytis cinerea t4"),
         ("species", "Botrytis cinerea", "botrytis cinerea"),
         ("genus", "Botrytis", "botrytis")]
    An empty name gives an empty list. Used by main().
    """
    words = species.replace("_", " ").split()
    candidates = []
    if words:
        candidates.append(("species", " ".join(words)))
    if len(words) > 2:
        candidates.append(("species", " ".join(words[:2])))
    if len(words) > 1:
        candidates.append(("genus", words[0]))
    # Add the lower-case form of each name.
    return [(source, name, name.lower()) for source, name in candidates]


def read_names(path, wanted_taxids, lower_names):
    """Read what the script needs from names.dmp, in one pass.

    Takes in:  names.dmp (--taxonomy-names): one name per line, the fields
               separated by a tab, a bar and a tab: taxonomy ID, name, unique
               name, name class. Two of its lines, with spaces for the tabs:
                   5478 | Candida glabrata |  | synonym |
                   5478 | Nakaseomyces glabratus |  | scientific name |
               Lines of the class "scientific name" and of the SYNONYM_CLASSES are
               used. Also the taxonomy IDs whose scientific names are wanted (those
               of the best matches), and the names to look for, in lower case (from
               names_to_try()).
    Gives back (names, scientific_taxids, synonym_taxids): the scientific name
    of each wanted ID that the file has; for each name looked for, the IDs whose
    scientific name it is; and for each name looked for, the IDs that have it as
    a synonym (empty lists where there are none). Capitals are ignored. With the
    wanted ID 40559 and the name "candida glabrata", for example:
        ({40559: "Botrytis cinerea"}, {"candida glabrata": []},
         {"candida glabrata": [5478]})
    Used by main().
    """
    # Every name looked for starts with an empty list; one name can belong to several taxa.
    names = {}
    scientific_taxids = {name: [] for name in lower_names}
    synonym_taxids = {name: [] for name in lower_names}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            # Cheap test first: about a third of the lines are of classes not
            # used here, and need not be split into fields.
            if ("scientific name" not in line and "synonym" not in line
                    and "equivalent name" not in line):
                continue
            # The four fields: taxonomy ID, name, unique name, class. A line ends with a tab
            # and a bar, which stay on the last field and are cut off. A line that is cut
            # short, or whose ID is no number, is passed over.
            fields = line.rstrip("\n").split("\t|\t")
            if len(fields) < 4:
                continue
            name_class = fields[3].rstrip("\t|").strip()
            if name_class != "scientific name" and name_class not in SYNONYM_CLASSES:
                continue
            try:
                taxid = int(fields[0])
            except ValueError:
                continue
            name = fields[1].strip()
            lower_name = name.lower()
            # A scientific name can count twice: as the name of a wanted taxon, and as one of
            # the names looked for. A synonym counts only when it is looked for.
            if name_class == "scientific name":
                if taxid in wanted_taxids:
                    names[taxid] = name
                if lower_name in scientific_taxids:
                    scientific_taxids[lower_name].append(taxid)
            elif lower_name in synonym_taxids:
                synonym_taxids[lower_name].append(taxid)
    return names, scientific_taxids, synonym_taxids


def read_nodes(path, wanted_taxids):
    """Read the family tree and the wanted mitochondrial codes from nodes.dmp.

    Takes in:  nodes.dmp (--taxonomy-nodes): one taxon per line, the fields
               separated by a tab, a bar and a tab. Field 1 is the taxonomy ID,
               field 2 the ID of its parent (the root, 1, is its own parent),
               field 9 the mitochondrial genetic code. The line of Botrytis cinerea,
               with spaces for the tabs (its field 9 is the second 4):
                   40559 | 33196 | species | BC | 4 | 1 | 1 | 1 | 4 | 1 | ...
               Also the IDs whose codes are wanted.
    Gives back (parents, codes): the parent of every taxon, {40559: 33196, ...},
    which is_in_fungi() walks up; and the mitochondrial code of each wanted ID that
    the file has, {40559: 4}. Only those codes are kept, because the whole tree of
    about 2.9 million taxa already takes a few hundred MB of memory.
    Used by main().
    """
    parents = {}
    codes = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            # Fields 1 to 9 are enough; the rest of the line stays in one piece.
            # (Python counts from 0, so field 9 is fields[8].)
            # A line that is cut short, or whose IDs are no numbers, is passed over.
            fields = line.split("\t|\t", 9)
            if len(fields) < 9:
                continue
            try:
                taxid = int(fields[0])
                parents[taxid] = int(fields[1])
            except ValueError:
                continue
            # The code, for the wanted taxa only. A field 9 that is no number counts as "no
            # code"; the taxon keeps its place in the tree.
            if taxid in wanted_taxids:
                try:
                    codes[taxid] = int(fields[8])
                except ValueError:
                    continue
    return parents, codes


# =============================================================================
# THE LOOKUP
# =============================================================================

def is_in_fungi(taxid, parents):
    """Tell whether a taxon lies inside the kingdom Fungi.

    Takes in:  the taxon's ID and the parents read by read_nodes().
    Does:      walks from the taxon up through its parents. The step limit only
               guards against a damaged file with a loop in it: the deepest taxon
               of the NCBI tree is about 40 levels down.
    Gives back True when the walk reaches Fungi, False when it ends elsewhere.
    Used by code_of_name().
    """
    # At most 200 steps up. (_ is the usual name for a value that is not used, here the number
    # of the step.)
    for _ in range(200):
        if taxid == FUNGI_TAXID:
            return True
        # The walk ends at a taxon the file does not hold, or at the root, which is its own
        # parent.
        parent = parents.get(taxid)
        if parent is None or parent == taxid:
            return False
        taxid = parent
    return False


def single_code(taxids, codes):
    """The one mitochondrial code that a list of taxa shares, if there is one.

    Takes in:  taxonomy IDs and the codes read by read_nodes().
    Does:      passes over the IDs that are missing from the taxonomy and those with
               code 0 (no mitochondrial code), then compares the codes of the rest.
    Gives back (code, taxid): the code and the first ID that has it, for example
    (4, 40559), when the rest all have the same code; (None, None) when their
    codes differ, or when no ID is left. Used by decide() and code_of_name().
    """
    found = []
    for taxid in taxids:
        # get() gives None for an ID that is not in the taxonomy. Code 0 is not in CODE_NAMES,
        # so a taxon without a mitochondrial code is passed over too.
        code = codes.get(taxid)
        if code is not None and code in CODE_NAMES:
            found.append((code, taxid))
    # A set holds each code once: exactly one code in it means that all taxa agree.
    distinct = {code for code, _ in found}
    if len(distinct) != 1:
        return None, None
    return found[0]


def code_of_name(taxids, parents, codes):
    """The code of a name looked up in names.dmp.

    Takes in:  the IDs that have the name as their scientific name, or as a
               synonym (from read_names()); an empty list when no taxon has it.
               Also the parents and codes of read_nodes().
    Does:      when some of them lie inside the fungi, keeps only those (a name
               that belongs to a fungus and to a plant, for example, is read as
               the fungus).
    Gives back (code, taxid), or (None, None) (see single_code).
    Used by main().
    """
    fungal = [taxid for taxid in taxids if is_in_fungi(taxid, parents)]
    if fungal:
        taxids = fungal
    return single_code(taxids, codes)


def describe(code):
    """'4 (Mold Mitochondrial)': a code with the first part of its NCBI name, for messages.

    NCBI names some codes after every group that uses them, separated by ";" (code 4 is
    "Mold Mitochondrial; Protozoan Mitochondrial; ..."). The first group is enough to
    recognise the code in a message; the table keeps the whole name. Used by decide().
    """
    first_part = CODE_NAMES[code].split(";")[0]
    return f"{code} ({first_part})"


def decide(sample, setting, species, contigs, has_taxid_column, names, codes, name_results):
    """Choose the code and write down where it came from.

    Takes in:  the sample; the setting ("auto" or a number as text); the species
               of the annotation table as written there; the confirmed contigs
               of read_confirmed_contigs() and whether the table had the taxonomy
               column; the scientific names of the taxa found and the codes
               (read_names(), read_nodes()); and name_results, the lookups of the
               annotation table's names in the order of names_to_try(): a list of
               (source, name, code, taxid, via_synonym), code None where the name
               gives none, via_synonym True where the name was found as a synonym.
    Does:      applies the order described at the top of this file. The lookup
               (steps 2 to 4) and the two checks come first and the setting
               (step 1) last, because the note says what the lookup gave even
               when the setting decides.
    Gives back (row, messages): the table row, as a dict of TABLE_COLUMNS; and
    the lines for the log, in the order they should be printed, each starting with
    "[FunFlux]" so that the rule copies it to the console. The first line always
    says which code is used and why: a NOTE, or a WARNING when the code is only the
    default. With the setting auto, further NOTE and WARNING lines can follow it. A row,
    for example:
        {"sample": "sample1", "genetic_code": "4", "code_name": "Mold Mitochondrial; ...",
         "source": "best_hit", "organism": "Botrytis cinerea", "taxid": "40559",
         "note": "From the best mitochondrial BLAST match of contig ctg1: ..."}
    Used by main().
    """
    # How the lines for the log begin: a NOTE informs, a WARNING asks the user to check
    # something.
    prefix_note = f"[FunFlux] NOTE mitochondrial_genetic_code {sample}:"
    prefix_warning = f"[FunFlux] WARNING mitochondrial_genetic_code {sample}:"
    # The WARNING lines of the lookup (steps 2 to 4 and the two checks). They are
    # dropped when the setting gives a number: the code is then the user's.
    lookup_warnings = []

    # The best match of each confirmed contig, longest contig first. When the match gives no
    # single code, code and taxid are None and organism is empty; it is also empty for a taxon
    # that names.dmp has no name for.
    contig_matches = []
    for contig, _, taxids_text in contigs:
        code, taxid = single_code(taxids_in(taxids_text), codes)
        organism = names.get(taxid, "") if taxid is not None else ""
        contig_matches.append({"contig": contig, "code": code, "taxid": taxid, "organism": organism})

    # Step 2 of the order: the longest confirmed contig whose best match gives a code.
    hit = None
    for match in contig_matches:
        if match["code"] is not None:
            hit = match
            break
    # Step 3: the first of the annotation table's names that gives a code. Both hit and
    # name_hit stay None when nothing gives a code.
    name_hit = None
    for source, name, code, taxid, via_synonym in name_results:
        if code is not None:
            name_hit = {"source": source, "name": name, "code": code, "taxid": taxid,
                        "via_synonym": via_synonym}
            break

    # What the lookup gives (steps 2 to 4), and where from. `note` becomes the table's note
    # column and the end of the first console line (for the default, that line is a WARNING
    # with a text of its own). `why` says what was missing, and is filled in step 4 only.
    why = ""
    if hit is not None:
        # Step 2: the best BLAST match. ("or" takes the text after it when the one before it is
        # empty: here, when the taxon has no name.)
        source = "best_hit"
        code = hit["code"]
        found_organism = hit["organism"]
        found_taxid = hit["taxid"]
        note = (f"From the best mitochondrial BLAST match of contig {hit['contig']}: "
                f"{found_organism or 'a taxon without a name in names.dmp'} (taxid {found_taxid}).")
    elif name_hit is not None:
        # Step 3: the species or the genus. The table gets the name that was found, as the
        # annotation table has it. The notes below: for a species name that is a synonym (with
        # the scientific name, when names.dmp has one), for a species name that is a scientific
        # name, and for the genus.
        source = name_hit["source"]
        name = name_hit["name"]
        code = name_hit["code"]
        taxid = name_hit["taxid"]
        found_organism = name
        found_taxid = taxid
        if source == "species" and name_hit["via_synonym"]:
            # Name the taxon's scientific name too, so that the user sees the
            # name NCBI uses now.
            current_name = names.get(taxid, "")
            if current_name:
                note = (f"From the species in the annotation table, {name}, a synonym of "
                        f"{current_name} in the NCBI taxonomy (taxid {taxid}).")
            else:
                note = f"From the species in the annotation table, {name}, a synonym in the NCBI taxonomy (taxid {taxid})."
        elif source == "species":
            note = f"From the species in the annotation table, {name} (taxid {taxid})."
        else:
            note = (f"From the genus of the species in the annotation table, {name} (taxid {taxid}), "
                    f"because the NCBI taxonomy has no code for '{species}' itself.")
    else:
        # Step 4: the default. The note uses `why`, and so does the WARNING further down.
        source = "default"
        code = DEFAULT_CODE
        found_organism = ""
        found_taxid = None
        if not contigs:
            why = "no contig was confirmed as mitochondrial"
        else:
            why = "the best BLAST matches of the mitochondrial contigs give no single code"
        note = (f"The default, code {DEFAULT_CODE}, the code of most fungi: {why}, and the NCBI taxonomy "
                f"has no code for '{species}' or its genus.")

    # The two checks that only warn. Both compare with the code of the best match (hit), and
    # what they find is added to the note. A taxon without a name is given by its taxonomy ID.
    # Check 1: the species or genus of the annotation table has another code.
    if hit is not None and name_hit is not None and name_hit["code"] != code:
        taxon = found_organism or f"taxid {found_taxid}"
        lookup_warnings.append(
            f"{prefix_warning} the best mitochondrial BLAST match, {taxon}, "
            f"uses code {code}, but the {name_hit['source']} in the annotation table, {name_hit['name']}, "
            f"uses code {name_hit['code']}. FunFlux uses code {code}, from the match. Check the species "
            "name, or set parameters.mitochondria.genetic_code."
        )
        note += (f" The {name_hit['source']} in the annotation table, {name_hit['name']}, gives code "
                 f"{name_hit['code']}.")
    # Check 2: the best match of another confirmed contig has another code. Contigs without
    # a code do not count. The list `others` holds a short text for each of these contigs, for
    # example "ctg2: code 3, Saccharomyces cerevisiae"; `listed` puts them into one line.
    if hit is not None:
        others = []
        for match in contig_matches:
            if match["code"] is not None and match["code"] != code:
                taxon = match["organism"] or f"taxid {match['taxid']}"
                others.append(f"{match['contig']}: code {match['code']}, {taxon}")
        if others:
            listed = "; ".join(others)
            lookup_warnings.append(
                f"{prefix_warning} the confirmed mitochondrial contigs match organisms with different codes "
                f"({listed}). FunFlux uses code {code}, from contig {hit['contig']}. The sample may hold the "
                "mitochondria of two organisms."
            )
            note += f" Other contigs: {listed}."

    # Step 1 of the order: a number in the setting wins over all of the above. The
    # note then says what the lookup gave, so that a slip in the number shows.
    if setting == "auto":
        # The code is that of the lookup. The first line for the log says which, and why.
        if source == "default":
            # The code is a guess: the first line is a WARNING with advice. A
            # misspelt or unknown species name is the usual cause, so the advice
            # starts there.
            messages = [
                f"{prefix_warning} code {describe(code)} is used, the code of most fungi, because the "
                f"mitochondrial genetic code could not be worked out: {why}, and the NCBI taxonomy has no "
                f"code for '{species}' or its genus. Check the species name in the annotation table; if it "
                "is right and your fungus uses another code, set parameters.mitochondria.genetic_code."
            ]
        else:
            messages = [f"{prefix_note} code {describe(code)}. {note}"]
        # A table of an older version: say why the best matches could not be used.
        if contigs and not has_taxid_column:
            messages.append(
                f"{prefix_note} the screen table has no best_mito_taxids column (it was made by FunFlux "
                "2.1.0 or older), so the code cannot come from the best BLAST match."
            )
        messages += lookup_warnings
    else:
        # The user's number. The note compares it with the code of the lookup: none found
        # (only the default was left), the same, or another one.
        set_code = int(setting)
        if source == "default":
            note = "Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives no code for this sample."
        elif code == set_code:
            note = f"Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives the same code. {note}"
        else:
            note = (f"Set in parameters.mitochondria.genetic_code; the NCBI taxonomy gives code {code} for "
                    f"this sample. {note}")
        # No taxon gave this code, so organism and taxid stay empty. The warnings of the
        # lookup are left out: the user has chosen the code, and the note holds what was found.
        code = set_code
        source = "setting"
        found_organism = ""
        found_taxid = None
        messages = [f"{prefix_note} code {describe(code)}. {note}"]

    # The row, all as text; without a taxon the cell taxid is empty.
    row = {
        "sample": sample,
        "genetic_code": str(code),
        "code_name": CODE_NAMES[code],
        "source": source,
        "organism": found_organism,
        "taxid": "" if found_taxid is None else str(found_taxid),
        "note": note,
    }
    return row, messages


def write_table(path, row):
    """Write mitochondrial_genetic_code.tsv: a header line and one row.

    row is the dictionary made by decide(); its values come out in the order of
    TABLE_COLUMNS. The table is read by rules open_mitochondrion_at_cox1 and
    annotate_mitochondrion and, when the AMR screen is on, by rule amr_chroquetas.
    Used by main().
    """
    # Make the folder of the table when it does not exist yet. (folder is empty when the path
    # is a file name alone; there is no folder to make then.)
    folder = os.path.dirname(path)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(TABLE_COLUMNS)
        writer.writerow([row[column] for column in TABLE_COLUMNS])


# =============================================================================
# THE COMMAND LINE
# =============================================================================

def build_parser():
    """The command-line options; rule mitochondrial_genetic_code gives all of them.

    What each file holds is said in the opening text (THE FILES). Used by main().
    """
    parser = argparse.ArgumentParser(
        description="Work out the genetic code of a sample's mitochondrial genome (FunFlux).")
    parser.add_argument("--screen-report", required=True,
                        help="mitochondrial_screen.tsv of rule screen_mitochondria")
    parser.add_argument("--taxonomy-nodes", required=True, help="nodes.dmp of the NCBI taxonomy")
    parser.add_argument("--taxonomy-names", required=True, help="names.dmp of the NCBI taxonomy")
    parser.add_argument("--species", required=True,
                        help="the species of the sample, column 2 of the annotation table")
    parser.add_argument("--setting", required=True,
                        help="parameters.mitochondria.genetic_code: auto, or the number of an NCBI code")
    parser.add_argument("--sample", required=True, help="the sample name, for the messages")
    parser.add_argument("--table", required=True, help="the output table, mitochondrial_genetic_code.tsv")
    return parser


def main(argv=None):
    """Read the inputs, choose the code, write the table and print the messages.

    Takes in:  argv, the command-line words (None means the real command line; the
               tests pass their own).
    Does:      1. checks the setting;
               2. reads the confirmed contigs, then the names and the codes of the
                  taxa that matter for this sample;
               3. looks up the code of each name of the annotation table;
               4. lets decide() choose, writes its row and prints its messages.
    Gives back the exit status: 0 when the table was written, 1 when an input could
    not be used (after one "[FunFlux] ERROR" line). argparse itself ends with
    status 2 on a command line it cannot read.
    """
    args = build_parser().parse_args(argv)
    try:
        # The setting. The workflow has checked it already (00_common.smk); the
        # check here guards a run of the script by hand.
        setting = args.setting.strip().lower()
        if setting != "auto" and not (setting.isdigit() and int(setting) in CODE_NAMES):
            raise InputError(f"--setting must be auto or the number of an NCBI genetic code (got {args.setting!r})")

        # Read the inputs: the confirmed contigs; then names.dmp, for the names of
        # the best matches and the taxa of the annotation table's names (as
        # scientific names and as synonyms); then nodes.dmp, for the codes of all
        # these taxa and the family tree.
        contigs, has_taxid_column = read_confirmed_contigs(args.screen_report)
        # The taxonomy IDs of all best matches, each once (a set).
        hit_taxids = set()
        for _, _, taxids_text in contigs:
            hit_taxids.update(taxids_in(taxids_text))
        # The names of the annotation table to look up, in order (the species, its first two
        # words, the genus), and the same names in lower case for the search in names.dmp.
        species = args.species.strip()
        to_try = names_to_try(species)
        lower_names = [lower for _, _, lower in to_try]
        names, scientific_taxids, synonym_taxids = read_names(args.taxonomy_names, hit_taxids, lower_names)
        # The taxa whose code is needed: those of the best matches and those of the names.
        wanted = set(hit_taxids)
        for lower in lower_names:
            wanted.update(scientific_taxids[lower])
            wanted.update(synonym_taxids[lower])
        parents, codes = read_nodes(args.taxonomy_nodes, wanted)

        # The code each of the annotation table's names gives, in order. A species
        # name is looked for among the scientific names first, then among the
        # synonyms; a genus only among the scientific names.
        name_results = []
        for source, name, lower in to_try:
            code, taxid = code_of_name(scientific_taxids[lower], parents, codes)
            via_synonym = False
            if code is None and source == "species":
                code, taxid = code_of_name(synonym_taxids[lower], parents, codes)
                via_synonym = code is not None
            name_results.append((source, name, code, taxid, via_synonym))

        # When the name that gives the code is a synonym, the note also names the
        # taxon's scientific name. The first pass kept only the scientific names of
        # the best matches: which taxon a synonym belongs to is known only when the
        # pass reaches the synonym, and names.dmp can list the scientific name
        # before it. So a second pass reads that name; it is given this one ID, and no
        # names to look for. It takes a few seconds, and runs only when the species
        # name was found as a synonym. The loop ends at the first name with a code,
        # the one that decide() uses.
        for source, name, code, taxid, via_synonym in name_results:
            if code is None:
                continue
            if via_synonym and taxid not in names:
                more_names, _, _ = read_names(args.taxonomy_names, {taxid}, [])
                names.update(more_names)
            break

        # Choose the code, and write it down with where it came from.
        row, messages = decide(args.sample, setting, species, contigs, has_taxid_column,
                               names, codes, name_results)
        write_table(args.table, row)
    except (InputError, OSError) as problem:
        # An input that cannot be used, or a file that cannot be read or written.
        print(f"[FunFlux] ERROR mitochondrial_genetic_code {args.sample}: {problem}")
        return 1

    # The lines for the log: first the code and where it came from, then any further
    # NOTE and WARNING lines. All start with "[FunFlux]", so the rule copies them to
    # the console.
    for message in messages:
        print(message)
    return 0


if __name__ == "__main__":
    sys.exit(main())

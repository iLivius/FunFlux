# FunFlux v2.2.0 — mitochondrion screen (rules/shared/15_mitochondria.smk): find the
# mitochondrial genome among the contigs, set it apart from the nuclear genome, and cut
# each mitochondrial contig down to one copy where the assembler put the genome into it
# more than once. In the long-read modes, also assemble the mitochondrion again from its
# own reads, and keep that new assembly when it is one clean circle of the same genome.
# In every mode with the screen, also work out the genetic code of the mitochondrion, let
# a circular genome begin just before the gene cox1, annotate the genes of the
# mitochondrial genome, and draw its map.
#
# Why. A fungal cell carries two genomes: the nuclear genome (the chromosomes, tens of
# megabases) and a small mitochondrial genome (usually some tens of kb) that exists in many
# copies per cell. An assembler cannot tell them apart and
# delivers the mitochondrial genome as one more ordinary contig. Left in the assembly, that
# contig would go through the nuclear gene predictor, which is wrong: fungal mitochondria
# read the genetic code differently from the nucleus (code 4 in the filamentous fungi: UGA
# means tryptophan, not "stop"), so the predictor would call false genes on it. This file
# finds the mitochondrial contig and writes it to a file of its own, so that QUAST, BUSCO,
# the ITS search and funannotate only ever see the nuclear genome.
#
# Four rules in every mode with the screen, the first three at three different places in
# the workflow:
#   screen_mitochondria    runs EARLY, on the draft assembly, right after the BLAST (rule
#                          blast_contigs in shared/10_decontam.smk). It reads that BLAST
#                          table, decides which contigs are mitochondrial, and writes a
#                          report plus the list of confirmed contig IDs.
#   separate_mitochondria  runs LATE, when the genome is finished (decontaminated and, in
#                          the long-read modes, polished). It reads that genome
#                          (CONTIGS_ALL) and the list, and writes the nuclear genome
#                          (FINAL_CONTIGS) and the mitochondrial contigs as they are
#                          (MITO_CONTIGS_UNCUT).
#   cut_mitochondria_to_one_copy
#                          runs right after the split. It compares each mitochondrial
#                          contig with itself and with the nuclear genome, cuts it down
#                          to one copy of the genome where the evidence is clear, flags
#                          whatever it cannot settle, and writes the one-copy contigs
#                          (MITO_CONTIGS_CUT) and a table (MITO_COPIES_TSV).
#   mitochondrial_genetic_code
#                          runs any time after the screen, as it needs only the screen's
#                          report. It looks the mitochondrial genetic code of the sample up
#                          in the NCBI taxonomy (code 4 in most fungi, 3 in Saccharomyces
#                          and its relatives), unless parameters.mitochondria.genetic_code
#                          gives a number, and writes it to a table (MITO_GENETIC_CODE_TSV)
#                          that the AMR screen, the opening and the annotation read.
# Six more in the long-read modes (longread and hybrid), which assemble the mitochondrion
# again from its own reads, as a second opinion on the cut (the section "The mitochondrion
# assembled again from its own reads", below, says why):
#   collect_mitochondrial_reads      the reads whose main alignment lies on a confirmed
#                                    mitochondrial contig
#   subsample_mitochondrial_reads    the best of them, about 100 times the genome length
#   assemble_mitochondrion           Flye assembles those reads
#   polish_mitochondrion_medaka      Medaka polishes the result (ONT samples with Medaka)
#   polish_mitochondrion_polypolish  Polypolish polishes it with the Illumina pairs
#                                    (hybrid)
#   choose_mitochondrion             keeps the new assembly when it passes five checks,
#                                    otherwise the cut's file as it is
#                                    (MITO_CONTIGS_CHOSEN), and writes a table that says
#                                    which, and why (MITO_CHOICE_TSV)
# Four more in every mode with the screen, at the end of this file, finish the
# mitochondrial genome file (MITO_CONTIGS), annotate it and draw it:
#   mitochondrion_reference_data     once per output folder: downloads MITOS2's reference
#                                    data and takes the proteins and rRNA models of the
#                                    fungal mitochondrial genes out of it; copies 15 Pfam
#                                    families from the funannotate database
#   open_mitochondrion_at_cox1       once per sample: writes the mitochondrial genome file
#                                    (MITO_CONTIGS), in which a closed circle begins just
#                                    before the gene cox1
#   annotate_mitochondrion           once per sample: finds the protein, rRNA and tRNA
#                                    genes, the introns, and the ORFs of homing
#                                    endonucleases and maturases, and writes thirteen
#                                    files (all of MITO_ANNOTATION_FILES but the map)
#   draw_mitochondrion_map           once per sample: draws the map of the genome from the
#                                    annotation's GenBank file (MITO_MAP)
#
# The order matters. The list is made on the draft, before the contig selector runs, because
# the selector (select_contigs in shared/10_decontam.smk) has to read it: it keeps the listed
# contigs whatever the genus filter says. If the screen waited until after the selector, a
# genus filter could already have thrown the mitochondrion away.
#
# The chain, step by step:
#   1. screen_mitochondria    BLASTOUT + DRAFT_CONTIGS + nodes.dmp (the NCBI taxonomy)
#                             -> MITO_SCREEN_TSV (the report, for people) + CONFIRMED_MITO_IDS
#   2. select_contigs         (shared/10_decontam.smk) reads CONFIRMED_MITO_IDS and keeps those
#                             contigs whatever the genus filter says
#                             -> DECONTAM_CONTIGS
#   3. polishing              longread and hybrid only (Medaka for ONT samples, Polypolish in
#                             hybrid); then, in every mode, finalize_assembly -> CONTIGS_ALL
#                             (the finished genome, mitochondrion still in it)
#   4. separate_mitochondria  CONTIGS_ALL + CONFIRMED_MITO_IDS
#                             -> FINAL_CONTIGS (the nuclear genome) + MITO_CONTIGS_UNCUT (the
#                                mitochondrial contigs as they are; an empty file if there
#                                are none)
#   5. cut_mitochondria_to_one_copy
#                             MITO_CONTIGS_UNCUT + FINAL_CONTIGS + MITO_SCREEN_TSV
#                             -> MITO_SELF_HITS (BLAST of each contig against itself)
#                                + MITO_NUCLEAR_HITS (BLAST of each contig against the
#                                  nuclear genome)
#                                + MITO_CONTIGS_CUT (one copy of the genome per contig, or
#                                  the contig as it came, flagged)
#                                + MITO_COPIES_TSV (one row per contig: what was found, what
#                                  was done, and the flags)
#   A side branch, after step 1:
#      mitochondrial_genetic_code
#                             MITO_SCREEN_TSV + nodes.dmp and names.dmp (the NCBI taxonomy)
#                             + the species of the annotation table
#                             -> MITO_GENETIC_CODE_TSV (the code and where it came from)
# In the long-read modes the chain goes on:
#   6. collect_mitochondrial_reads
#                             DECONTAM_BAM (the long reads aligned to the draft) +
#                             CONFIRMED_MITO_IDS -> MITO_READS_ALL (temporary)
#   7. subsample_mitochondrial_reads
#                             MITO_READS_ALL + MITO_CONTIGS_CUT (for the genome length)
#                             -> MITO_READS (about 100 times the genome length)
#   8. assemble_mitochondrion MITO_READS -> MITO_FLYE_FASTA + MITO_FLYE_INFO (Flye's table
#                             of contigs: which ones it closed into a circle)
#   9. polishing              polish_mitochondrion_medaka (ONT samples with Medaka)
#                             -> MITO_MEDAKA_FASTA; then, in hybrid mode,
#                             polish_mitochondrion_polypolish -> MITO_POLYPOLISH_FASTA
#  10. choose_mitochondrion   the new assembly + MITO_FLYE_INFO + MITO_READS +
#                             MITO_CONTIGS_CUT + MITO_COPIES_TSV
#                             -> MITO_REASSEMBLY_SELF_HITS + MITO_REASSEMBLY_CUT_HITS (BLAST
#                                of the new assembly against itself and against the cut's
#                                file) + MITO_REASSEMBLY_CUT_SELF_HITS (BLAST of the cut's
#                                file against itself: versions of the genome, or pieces)
#                                + MITO_CONTIGS_CHOSEN (the new assembly, or the cut's file
#                                  as it is)
#                                + MITO_CHOICE_TSV (one row per sample: what was kept, and why)
# Last, in every mode, once the sequence of the mitochondrial genome is final:
#  11. mitochondrion_reference_data
#                             the MITOS2 reference data (downloaded) + Pfam-A.hmm of the
#                             funannotate database
#                             -> MITO_REFERENCE_PROTEINS + MITO_RRNA_MODELS + MITO_ORF_MODELS
#                                + MITO_REFERENCE_PROVENANCE (once per output folder)
#  12. open_mitochondrion_at_cox1
#                             MITO_CONTIGS_UNOPENED (the file of step 10 in the long-read
#                             modes, otherwise that of step 5) + MITO_COPIES_TSV (and
#                             MITO_CHOICE_TSV in the long-read modes) +
#                             MITO_GENETIC_CODE_TSV + the proteins of step 11
#                             -> MITO_CONTIGS (the mitochondrial genome) + MITO_OPENING_TSV
#                                (one row per contig: where it begins now, and why)
#  13. annotate_mitochondrion MITO_CONTIGS + MITO_COPIES_TSV (and MITO_CHOICE_TSV in the
#                             long-read modes) + MITO_OPENING_TSV + MITO_GENETIC_CODE_TSV (+
#                             CONTIG_DEPTH in the modes with reads) + the species of the
#                             annotation table + the reference data of step 11 + Rfam's
#                             intron models (MITO_INTRON_MODELS, shipped with FunFlux)
#                             -> thirteen files, MITO_ANNOTATION_FILES without the map: the
#                                summary, the tables of genes, introns, ORFs, tRNAs, rRNAs,
#                                composition and codon usage, the gene order, and the genes
#                                as GenBank, GFF3 and two FASTA files
#  14. draw_mitochondrion_map MITO_GENBANK + the colours and names shipped with FunFlux
#                             (MITO_MAP_COLOURS, MITO_MAP_NAMES)
#                             -> MITO_MAP (the map, an SVG drawing)
#
# How a contig is called mitochondrial. The script,
# workflow/scripts/15_mitochondria/mitochondria.py, never uses circularity or read depth
# alone. It starts from the BLAST table and looks for a "direct organelle hit": a hit whose
# reference title says the reference IS a mitochondrial genome (for example "Fusarium
# graminearum mitochondrion, complete sequence"). A nuclear gene that is merely described as
# "mitochondrial ribosomal protein" does not count. For each contig it takes the direct hit
# that covers the largest percentage of the contig (the BLAST column qcovs). Then:
#   * Without assembler evidence (contigs and illumina mode, where BLAST is the only
#     information): the contig is confirmed when that hit covers at least
#     parameters.mitochondria.min_direct_blast_qcov percent of it (35 by default).
#   * With assembler evidence (the long-read modes): a hit of that size is confirmed only
#     if the assembler agrees as well, that is, the contig is much deeper than the typical
#     nuclear contig (at least parameters.mitochondria.min_assembler_coverage_ratio times
#     the median depth, 3 by default) or it is a clean circle (closed by the assembler, not
#     a repeat and not an alternative copy of another contig). A hit that covers at least
#     parameters.mitochondria.very_strong_qcov percent of the contig (70 by default) is
#     confirmed on its own.
#   * In every mode, a contig whose best direct hit comes from an animal or a plant (human
#     mitochondrial DNA from the library, for example) is not confirmed: it is reported as
#     foreign_mitochondrial and stays in the assembly (the species check, explained at rule
#     screen_mitochondria).
# Every contig gets a row in the report with its class and the reason, so each call can be
# checked afterwards.
#
# parameters.mitochondria.mode decides what the screen does with its findings:
#   off                 no contig is examined (every row says not_screened) and the list of
#                       confirmed IDs is empty.
#   report              the classes are written, but the list of confirmed IDs is left empty,
#                       so nothing is protected and nothing is split off. The assembly goes
#                       on exactly as it was.
#   separate_confirmed  (default) the confirmed contigs are written to the list.
# The rules exist whenever the screen is on, whatever parameters.mitochondria.mode says
# (the six of the long-read modes only in those modes). With off or report they simply
# produce an empty list, empty mitochondrial FASTA files, tables with their header only and
# annotation files without a gene, so a finished sample has the same set of files in every
# case.
#
# All the rules are inside `if SCREEN:`. SCREEN (00_common.smk) is true in the three read-based
# modes and, in contigs mode, only when parameters.contigs.screen is true. The `if` is
# decided once, when Snakemake reads the workflow, before any job runs. When SCREEN is false
# this file defines no rule, and in contigs mode rule filter_contigs writes the final genome
# (FINAL_CONTIGS) directly.
#
# These names come from 00_common.smk, where each is defined once and never worked out
# again: SCREEN, HAS_LONG_READS, IS_HYBRID, BLASTOUT, DRAFT_CONTIGS, ASSEMBLY_EVIDENCE,
# MITO_SCREEN_TSV, CONFIRMED_MITO_IDS, CONTIGS_ALL, FINAL_CONTIGS, MITO_CONTIGS_UNCUT,
# MITO_CONTIGS, MITO_CONTIGS_CUT, MITO_CONTIGS_CHOSEN, MITO_CONTIGS_UNOPENED,
# MITO_SELF_HITS, MITO_NUCLEAR_HITS, MITO_COPIES_TSV, MITO_OPENING_TSV,
# MITO_GENETIC_CODE_TSV, the paths of the new assembly
# (MITO_REASSEMBLY_DIR, MITO_READS_ALL, MITO_READS, MITO_FLYE_DIR, MITO_FLYE_FASTA,
# MITO_FLYE_INFO, MITO_MEDAKA_DIR, MITO_MEDAKA_FASTA, MITO_POLYPOLISH_DIR,
# MITO_POLYPOLISH_FASTA, MITO_REASSEMBLY_SELF_HITS, MITO_REASSEMBLY_CUT_HITS,
# MITO_REASSEMBLY_CUT_SELF_HITS, MITO_CHOICE_TSV), MITOCHONDRIA_SCRIPT, MITO_COPIES_SCRIPT,
# MITO_CHOICE_SCRIPT, MITO_GENETIC_CODE_SCRIPT, MITO_MODE, MITO_MIN_QCOV, MITO_MIN_RATIO,
# MITO_VERY_STRONG_QCOV, MITO_CUTS, MITO_GENETIC_CODE, MITO_REASSEMBLY_DEPTH, BLASTDB (the
# folder that holds nodes.dmp and names.dmp), species_name() (the species of the annotation
# table), the read files and settings the new assembly shares with the main one
# (DECONTAM_BAM, SEL_R1, SEL_R2, FILTLONG_MIN_LENGTH, FILTLONG_LENGTH_WEIGHT,
# MEDAKA_SAMPLES, MEDAKA_MODEL_RESOLVED, flye_read_flag(), capped_cpus(), FASTA_HEAD_CMD),
# the paths and settings of the annotation (MITO_REFERENCE_ARCHIVE,
# MITO_REFERENCE_PROTEINS, MITO_RRNA_MODELS, MITO_ORF_MODELS, MITO_REFERENCE_PROVENANCE,
# MITO_INTRON_MODELS, MITO_ORF_FAMILY_LIST, MITOS2_REFDATA_URL, MITOS2_REFDATA_SHA256,
# MITO_REFERENCE_SCRIPT, MITO_OPENING_SCRIPT, MITO_ANNOTATION_SCRIPT,
# MITO_ANNOTATION_CHOICE, MITO_ANNOTATION_DEPTH, MITO_ANNOTATION_OPTIONAL_INPUTS, the
# fourteen output paths from
# MITO_SUMMARY to MITO_MAP, MITO_ANNOTATION_TOOLS_DIR, MITO_MAP_COLOURS, MITO_MAP_NAMES), the
# funannotate database (FUNANNOTATEDB, FUNANNOTATE_DB_MARKER), CONTIG_DEPTH and LOGS.
#
# conda: the path is written relative to THIS file (workflow/rules/shared/), so
# "../../envs/python.yaml" climbs shared/ -> rules/ -> workflow/ and then goes into envs/.
# mitochondria.py and mito_genetic_code.py use only the Python standard library and call no
# other program, so the screen, the split and the genetic code run in envs/python.yaml,
# which holds a pinned Python 3.12 and nothing else. Activating that environment makes
# `python` that Python, instead of whatever `python` the computer has (a computer with only
# `python3`, or an old Python, would stop the job).
# The cut needs BLAST as well, so it runs in envs/mitochondrion.yaml, the environment of the
# steps that work on the mitochondrial contigs after the split (BLAST+ and Python 3.12,
# among others; the file lists them); so do choose_mitochondrion, the opening and the two
# rules of the annotation. The map has an environment of its own, gbdraw.yaml. The other
# rules of the
# new assembly use the environments of the same tools in the main chain: minimap.yaml (for
# samtools), filtlong.yaml, flye.yaml, medaka.yaml and polypolish.yaml.


# The rules below exist only when the contamination and mitochondrion screen is on.
if SCREEN:

    # ── The assembler evidence, or none: decided once for the whole run ──
    # In the long-read modes rule assembly_evidence (longread/20_assembly.smk and
    # hybrid/40_long_assembly.smk) writes ASSEMBLY_EVIDENCE next to the assembly, and the
    # screen reads it: it is listed as an input (so Snakemake waits for it) and its path is
    # handed to the script. Contigs and illumina mode have no such
    # table: the input is an empty list, which Snakemake accepts as "nothing to wait for",
    # and the script receives an empty value (see the rule for how that is written).
    if HAS_LONG_READS:
        _EVIDENCE_INPUT = ASSEMBLY_EVIDENCE
        _EVIDENCE_PATH = ASSEMBLY_EVIDENCE
    else:
        _EVIDENCE_INPUT = []
        _EVIDENCE_PATH = ""

    # ───────────── screen_mitochondria: decide which contigs are mitochondrial ─────────────
    # Takes in:    BLASTOUT, the BLAST table of the draft (from blast_contigs in
    #              shared/10_decontam.smk), and DRAFT_CONTIGS, the contigs that BLAST was run
    #              on. The FASTA gives the contig lengths and makes sure that every contig,
    #              with or without a hit, gets a row in the report. In the long-read modes
    #              also ASSEMBLY_EVIDENCE, the assembler's table (see below). And nodes.dmp,
    #              the family tree of the NCBI taxonomy, from the BLAST database folder (the
    #              file BlobTools reads too), for the species check below.
    # Does:        python mitochondria.py screen (MITOCHONDRIA_SCRIPT). The settings come from
    #              the configuration through `params:`, so that Snakemake re-runs the rule
    #              when one changes:
    #                --mode                         parameters.mitochondria.mode
    #                --min-direct-blast-qcov        parameters.mitochondria.min_direct_blast_qcov
    #                --min-assembler-coverage-ratio parameters.mitochondria.min_assembler_coverage_ratio
    #                --very-strong-qcov             parameters.mitochondria.very_strong_qcov
    #                --assembly-evidence            the assembler's table, or empty (see below)
    #                --taxonomy-nodes               nodes.dmp, for the species check
    # Produces:    MITO_SCREEN_TSV: the report, one row per contig, with its class and the
    #              reason (confirmed_mitochondrial, mitochondrial_candidate,
    #              foreign_mitochondrial, not_mitochondrial, ...), the best organelle hit and,
    #              in the long-read modes, the assembler's numbers. In contigs mode it is
    #              also a delivered file: rule all asks for it.
    #              CONFIRMED_MITO_IDS: the confirmed contigs, one name per line (empty unless
    #              the mode is separate_confirmed).
    # Consumed by: CONFIRMED_MITO_IDS by select_contigs in shared/10_decontam.smk (protects
    #              the listed contigs from the genus filter) and separate_mitochondria below.
    #              MITO_SCREEN_TSV by cut_mitochondria_to_one_copy (the assembler's mark of a
    #              closed circle) and mitochondrial_genetic_code (the taxonomy IDs of the
    #              best matches), below.
    #
    # The species check. The script confirms a contig from the wording of its best BLAST
    # match ("... mitochondrion, complete genome"), which says that the match IS a
    # mitochondrial genome but not whose. A few human reads in an Illumina library can
    # assemble into small contigs of human mitochondrial DNA that pass every other check.
    # So the script looks the organism of the best match up in the taxonomy: an animal or a
    # plant, and the contig is reported as foreign_mitochondrial, neither confirmed nor
    # split off. It stays in the assembly, where the genus filter of the contamination
    # screen treats it like any other contig (with the default,
    # parameters.decontamination.mode: off, it is kept), and the contig summary gives it the
    # verdict foreign_mitochondrion. FunFlux 2.0.0 confirmed these animal and plant contigs
    # and wrote them to contigs_mitochondrial.fasta with the fungus's own mitochondrion. A
    # best match that the taxonomy places in none of the three kingdoms (fungi, animals,
    # plants) changes nothing: an environmental record filed under Eukaryota only, or the
    # mitochondrion of an oomycete, which NCBI does not count among the fungi.
    #
    # The assembler evidence. In the long-read modes rule assembly_evidence writes a small
    # table next to the assembly, made from the assembler's own output (hifiasm or Flye):
    # the read depth of every contig, whether it is circular and (Flye only) whether it is
    # a repeat or an alternative copy of another contig (ASSEMBLY_EVIDENCE in 00_common.smk).
    # There the table is an input of this rule and its path goes to --assembly-evidence.
    # Contigs and illumina mode have no such table (no long-read assembler; SPAdes writes
    # the depth into its headers but not circularity), so BLAST is the only information and
    # --assembly-evidence is given an EMPTY value. The option is written with an explicit
    # pair of double quotes so that the script always receives a value, an empty one in
    # those modes: the script's argument parser rejects a bare flag without a value. With no
    # assembler evidence the script decides on --min-direct-blast-qcov alone, so
    # --min-assembler-coverage-ratio and --very-strong-qcov change nothing there; they are
    # passed anyway so that the command has the same shape in every mode.
    #
    # Notes on the command. The ratio option is --min-assembler-coverage-ratio (the script
    # also accepts its older name, --min-flye-coverage-ratio). --very-strong-qcov passes the
    # cut-off of 70 percent, which is an option of the script rather than a fixed number.
    # --assembly-evidence "" is passed in the modes without assembler evidence. The script is
    # version 0.2 of the mitochondrial screen with three small changes made for FunFlux v2
    # and the species check added in FunFlux 2.1.0. Its report has the columns assembler_*,
    # best_mito_slen (the length of the reference genome of the best organelle hit),
    # best_mito_kingdom, the answer of the species check (Fungi, Metazoa, Viridiplantae, or
    # empty), and, last, best_mito_taxids, the NCBI taxonomy ID(s) of the organism of the
    # best organelle hit, from which rule mitochondrial_genetic_code takes the genetic code
    # (added in FunFlux 2.2.0). Whether a contig holds its genome more than once is not
    # in this report: rule cut_mitochondria_to_one_copy below compares each mitochondrial
    # contig with itself. The files go to the sample's mitochondria folder,
    # 02.assembly/<sample>/mitochondria/ (MITO_DIR). The script runs with the pinned Python of
    # envs/python.yaml.
    rule screen_mitochondria:
        input:
            blast = BLASTOUT,
            contigs = DRAFT_CONTIGS,
            assembly_evidence = _EVIDENCE_INPUT,
            nodes = os.path.join(BLASTDB, "nodes.dmp"),
        output:
            report = MITO_SCREEN_TSV,
            confirmed_ids = CONFIRMED_MITO_IDS,
        params:
            script = MITOCHONDRIA_SCRIPT,
            assembly_evidence = _EVIDENCE_PATH,
            mode = MITO_MODE,
            minimum_qcov = MITO_MIN_QCOV,
            minimum_coverage_ratio = MITO_MIN_RATIO,
            very_strong_qcov = MITO_VERY_STRONG_QCOV,
        conda:
            "../../envs/python.yaml"
        log:
            LOGS + "/screen_mitochondria_{sample}.log"
        shell:
            """
            python {params.script:q} screen \
              --blast {input.blast:q} \
              --contigs {input.contigs:q} \
              --assembly-evidence "{params.assembly_evidence}" \
              --taxonomy-nodes {input.nodes:q} \
              --report {output.report:q} \
              --confirmed-ids {output.confirmed_ids:q} \
              --mode {params.mode:q} \
              --min-direct-blast-qcov {params.minimum_qcov:q} \
              --min-assembler-coverage-ratio {params.minimum_coverage_ratio:q} \
              --very-strong-qcov {params.very_strong_qcov:q} > {log} 2>&1
            """


    # ───────────── separate_mitochondria: nuclear genome and mitochondrial contigs ─────────────
    # Takes in:    CONTIGS_ALL, the complete finished genome with the mitochondrion still in it,
    #              written by the mode's own rule finalize_assembly (in contigs/20_assembly.smk,
    #              illumina/20_assembly.smk, longread/30_polish.smk or hybrid/50_polish.smk,
    #              after any polishing), and CONFIRMED_MITO_IDS from screen_mitochondria.
    # Does:        python mitochondria.py split. A contig whose name is on the list goes to the
    #              mitochondrial file, every other contig to the nuclear file. Order and
    #              headers are not changed; the sequence is written 80 bases per line. The list
    #              holds contig NAMES (the first word of the FASTA header), so every step
    #              between the screen and the split must keep them. The script stops with a
    #              message, before it writes anything, if a listed name is missing from
    #              CONTIGS_ALL (the names changed on the way) or if nothing would be left for
    #              the nuclear genome.
    # Produces:    FINAL_CONTIGS: the NUCLEAR genome. Every later step that looks at the
    #              assembly (assembly statistics, ITS search, gene prediction) reads this file
    #              and no other.
    #              MITO_CONTIGS_UNCUT: the confirmed mitochondrial contig(s) exactly as they
    #              are in CONTIGS_ALL (so after any polishing), kept as a delivered file so
    #              that the cut below can always be checked against the original; an empty
    #              file when none was confirmed (or the mode is off or report).
    # Consumed by: FINAL_CONTIGS by rule genome_assembly_evaluation and rule completeness
    #              (QUAST and BUSCO, shared/20_qc.smk), rule its_windows (shared/30_taxonomy.smk),
    #              rule funannotate_preprocess (shared/40_annotation.smk), and, with the AMR
    #              screen on, rule amr_chroquetas (shared/50_amr.smk) for the nuclear targets.
    #              Rule cut_mitochondria_to_one_copy below reads both files: it cuts
    #              MITO_CONTIGS_UNCUT down to one copy. Further rules below make
    #              MITO_CONTIGS from it, the file that the later steps read for the
    #              mitochondrial genome.
    #
    # Notes: the input is CONTIGS_ALL; the nuclear genome goes to the sample's assembly folder
    # as contigs_final.fasta, the uncut mitochondrial contigs to its mitochondria folder as
    # contigs_mitochondrial_uncut.fasta. The script runs with the pinned Python of
    # envs/python.yaml.
    rule separate_mitochondria:
        input:
            contigs = CONTIGS_ALL,
            confirmed_ids = CONFIRMED_MITO_IDS,
        output:
            nuclear = FINAL_CONTIGS,
            mitochondrial = MITO_CONTIGS_UNCUT,
        params:
            script = MITOCHONDRIA_SCRIPT,
        conda:
            "../../envs/python.yaml"
        log:
            LOGS + "/separate_mitochondria_{sample}.log"
        shell:
            """
            python {params.script:q} split \
              --fasta {input.contigs:q} \
              --confirmed-ids {input.confirmed_ids:q} \
              --nuclear-fasta {output.nuclear:q} \
              --mitochondrial-fasta {output.mitochondrial:q} > {log} 2>&1
            """


    # ───────────── cut_mitochondria_to_one_copy: one copy of the genome per contig ─────────────
    # Why. The mitochondrial genome is a small circle present in many copies per cell, so its
    # reads are far deeper than those of the nuclear genome. Long-read assemblers often go
    # round such a circle more than once: the contig then holds the genome one and a half or
    # two times, or one copy with its start repeated at its end, sometimes followed by a
    # reversed piece. Every gene on it would be there twice. SPAdes (illumina mode) closes a
    # circle with a short overlap of its two ends instead. This rule finds those contigs and
    # cuts each down to one copy of the genome, but only where the evidence is clear: the cut
    # is not proof, so everything it cannot settle is left as it came and flagged.
    #
    # Takes in:    MITO_CONTIGS_UNCUT, the mitochondrial contigs from separate_mitochondria
    #              above (an empty file when none was confirmed, or the mode is off or report);
    #              FINAL_CONTIGS, the nuclear genome from the same rule; and MITO_SCREEN_TSV,
    #              the screen's report, for the assembler's mark of a closed circle (column
    #              assembler_circular, filled in the long-read modes only).
    # Does:        three steps.
    #              1. blastn compares every mitochondrial contig with itself: the same file is
    #                 the query and the subject. Besides the match of each base with itself, a
    #                 contig that holds its genome more than once matches itself a second time,
    #                 shifted by the length of one copy, and a reversed piece at one end (a
    #                 "fold-back") matches its neighbour on the opposite strand.
    #                   -task megablast  BLAST's default mode, written out: the mode for
    #                                    near-identical sequences, which copies of one genome
    #                                    are.
    #                   -dust no         BLAST normally skips simple, low-complexity sequence
    #                                    (long runs of A and T, common in fungal mitogenomes)
    #                                    when it looks for places where a match can start.
    #                                    Turned off so that every stretch can start one; on
    #                                    the public B05.10 and GXU-8616 contigs the matches
    #                                    were the same either way.
    #                   -evalue 1e-20    keeps only matches far too long to be chance (the
    #                                    shortest on the B05.10 contigs was 82 bp); a copy is
    #                                    thousands of bases long.
    #                   -outfmt          the nine columns mito_copies.py reads, in its order.
    #              2. blastn compares the same contigs with the nuclear genome, with the same
    #                 settings. Where two copies differ, this shows whether one version is
    #                 nuclear DNA that the assembler joined into the mitochondrial contig (in
    #                 GXU-8616, 557 of 558 bp of one copy match a nuclear contig). It takes
    #                 about a second for an 82 kb mitogenome against a 42 Mb nuclear genome.
    #                 With an empty MITO_CONTIGS_UNCUT there is nothing to compare, and BLAST
    #                 would stop with an error on the empty file, so the shell writes two empty
    #                 tables of matches instead.
    #              3. python mito_copies.py cut (MITO_COPIES_SCRIPT) reads the matches and calls
    #                 each contig: one_copy; overlapping_ends (a circle closed with a short
    #                 overlap, like the 127 bp at the two ends of the SPAdes contig of B05.10);
    #                 more_than_one_copy; or fold_back (one copy with a reversed piece at one
    #                 end). It then keeps one whole copy: the first, unless the copies differ
    #                 over a stretch and only the first copy's version matches the nuclear
    #                 genome, in which case the last copy is kept. It cuts nothing, and writes
    #                 the contig as it came, when the copies are less than 99 % identical, when
    #                 they differ and the nuclear genome does not say which version is right,
    #                 or, in illumina mode, for anything but two ends that overlap exactly
    #                 (--cuts, from MITO_CUTS in 00_common.smk). Contig names and FASTA header
    #                 lines stay as they were. The script's opening text gives every rule and
    #                 the reason for each limit.
    # Produces:    MITO_CONTIGS_CUT: one copy per contig (or the contig as it came, flagged);
    #              an empty file when there is no mitochondrial contig.
    #              MITO_COPIES_TSV: one row per contig (a header line alone when there is no
    #              mitochondrial contig): the call, the number of copies, the length of one
    #              copy, where the copies differ and which version matches the nuclear genome,
    #              the reversed end piece, the longest repeat inside the genome, whether the
    #              genome is shown to be a closed circle, the action (unchanged,
    #              cut_to_one_copy, not_cut), the bases kept, the flags, and a note in plain
    #              sentences.
    #              MITO_SELF_HITS and MITO_NUCLEAR_HITS: the BLAST matches, kept as the
    #              evidence behind each decision.
    # Consumed by: MITO_CONTIGS_CUT in illumina and contigs mode by rule
    #              open_mitochondrion_at_cox1 (below), which writes the mitochondrial genome
    #              file (MITO_CONTIGS) from it, and by the contig summary (rule contig_summary,
    #              shared/25_contig_summary.smk, for the contig names); in the long-read modes by
    #              rule subsample_mitochondrial_reads (for the genome length) and rule
    #              choose_mitochondrion (both below), and there it is a delivered file too.
    #              MITO_COPIES_TSV is a delivered file, which rule all asks for; three rules
    #              read it as well: choose_mitochondrion (the copy_length and flags columns),
    #              open_mitochondrion_at_cox1 and annotate_mitochondrion (contig, circle and
    #              flags).
    #
    # Flags. Whatever needs a person's eye gets a word in the table's flags column, a sentence
    # in its note column, and a "[FunFlux] WARNING" line in the log and on the console:
    # copies_differ, copies_not_identical, extra_copy_not_removed, reversed_piece_not_removed,
    # end_overlap_not_removed, long_repeat, circle_not_shown and several_mitochondrial_contigs
    # (the script's opening text says what each means). Each contig also gets one "[FunFlux]
    # NOTE" sentence, for example "ptg000029l (122980 bp): 1.49 copies of 82369 bp (...); cut
    # to one copy, bases 1-82369 (82369 bp)." The shell copies these lines from the log to
    # the console, as rule telomere_units does (25_contig_summary.smk). The command runs in
    # envs/mitochondrion.yaml, which pins BLAST+ 2.16.0 (the version of envs/blast.yaml) and
    # Python 3.12. One thread is enough: both searches together take about two seconds.
    rule cut_mitochondria_to_one_copy:
        input:
            contigs = MITO_CONTIGS_UNCUT,
            nuclear = FINAL_CONTIGS,
            screen_report = MITO_SCREEN_TSV,
        output:
            self_hits = MITO_SELF_HITS,
            nuclear_hits = MITO_NUCLEAR_HITS,
            table = MITO_COPIES_TSV,
            one_copy = MITO_CONTIGS_CUT,
        params:
            script = MITO_COPIES_SCRIPT,
            cuts = MITO_CUTS,
        conda:
            "../../envs/mitochondrion.yaml"
        log:
            LOGS + "/cut_mitochondria_to_one_copy_{sample}.log"
        shell:
            """
            set -euo pipefail

            # Start a fresh log; the steps below add to it. (`: > file` writes an empty
            # file: ":" is the shell's command that does nothing.)
            : > {log}

            # Steps 1 and 2: the two comparisons, or two empty tables of matches when
            # there is no mitochondrial contig ([ -s file ] is true for a file that is
            # not empty).
            if [ -s {input.contigs:q} ]; then
                blastn -task megablast \
                    -query {input.contigs:q} \
                    -subject {input.contigs:q} \
                    -dust no \
                    -evalue 1e-20 \
                    -outfmt "6 qseqid sseqid qstart qend sstart send length pident qlen" \
                    -out {output.self_hits:q} 2>> {log}
                blastn -task megablast \
                    -query {input.contigs:q} \
                    -subject {input.nuclear:q} \
                    -dust no \
                    -evalue 1e-20 \
                    -outfmt "6 qseqid sseqid qstart qend sstart send length pident qlen" \
                    -out {output.nuclear_hits:q} 2>> {log}
            else
                : > {output.self_hits:q}
                : > {output.nuclear_hits:q}
            fi

            # Step 3: the decision for each contig. Keep the script's exit status instead
            # of letting a failure end the shell at once: in strict mode (set -e) the shell
            # would stop at the failing script, before the grep below, and the ERROR line
            # would stay in the log. The part after || runs only when the script fails and
            # stores its status.
            status=0
            python {params.script:q} cut \
                --contigs {input.contigs:q} \
                --self-hits {output.self_hits:q} \
                --nuclear-hits {output.nuclear_hits:q} \
                --screen-report {input.screen_report:q} \
                --cuts {params.cuts:q} \
                --table {output.table:q} \
                --one-copy-fasta {output.one_copy:q} \
                --sample {wildcards.sample:q} >> {log} 2>&1 || status=$?

            # Copy the script's NOTE and WARNING lines, or its ERROR line, to the console,
            # then end the job with the script's own status.
            grep -F '[FunFlux]' {log} >&2 || true
            exit "$status"
            """


    # ───────────── mitochondrial_genetic_code: the genetic code of the mitochondrion ─────────────
    # Why. A fungal mitochondrion reads some codons differently from the nucleus. In code 4,
    # the code of most fungi, TGA means tryptophan instead of a stop; Saccharomyces and most
    # of its relatives in the Saccharomycetaceae use code 3, which also reads ATA as
    # methionine and CTN as threonine. Every step that translates mitochondrial genes needs
    # the right code: the opening at cox1 (open_mitochondrion_at_cox1, below), the annotation
    # of the mitochondrial genome (annotate_mitochondrion, below) and the AMR screen, for
    # cytochrome b (shared/50_amr.smk). This rule works the code out once per sample, so that
    # all three use the same one.
    #
    # Takes in:    MITO_SCREEN_TSV, the report of screen_mitochondria above: which contigs are
    #              confirmed as mitochondrial, and the taxonomy ID of each one's best BLAST
    #              match (its last column, best_mito_taxids); nodes.dmp and names.dmp, the
    #              NCBI taxonomy in the BLAST database folder (BLASTDB), which record the
    #              mitochondrial code of every taxon, its scientific name and its synonyms
    #              (older names); and, through
    #              params, the species of the sample (column 2 of the annotation table,
    #              species_name) and parameters.mitochondria.genetic_code
    #              (MITO_GENETIC_CODE), so that a changed setting or species re-runs this
    #              rule and the steps that read its table.
    # Does:        python mito_genetic_code.py (MITO_GENETIC_CODE_SCRIPT). A number in the
    #              setting is used as it is. With auto (the default) the code is looked up:
    #              that of the organism of the best mitochondrial BLAST match of the confirmed
    #              contigs, the longest contig first; without one, that of the species of the
    #              annotation table (by its name, then its first two words, each among the
    #              scientific names and then the synonyms, then its genus);
    #              without either, code 4, the code of most fungi, with a WARNING. A WARNING
    #              also flags a best match and a species with different codes (a misnamed
    #              sample, or another organism's mitochondrion), and confirmed contigs that
    #              match organisms with different codes. The script's opening text gives the
    #              details. It reads the two taxonomy files from start to end, which takes
    #              about 5 s and 0.4 GB of memory (7 s when the species is found as a
    #              synonym, because the current name is then read in a second pass).
    # Produces:    MITO_GENETIC_CODE_TSV: one row (sample, genetic_code, code_name, source,
    #              organism, taxid, note). source says where the code came from: setting,
    #              best_hit, species, genus or default.
    # Consumed by: rules open_mitochondrion_at_cox1 and annotate_mitochondrion (below) and,
    #              when the AMR screen is on, rule amr_chroquetas (shared/50_amr.smk), for its
    #              run on the mitochondrial genome. It is a delivered file, which rule all
    #              asks for.
    #
    # The rule runs whatever parameters.mitochondria.mode says. With off no contig is
    # examined, so the code comes from the species; with report the confirmed contigs stay in
    # the assembly, but their best matches still give the code. The script prints one
    # "[FunFlux] NOTE" line with the code and where it came from (a WARNING instead, when the
    # code is only the default) and the WARNING lines of the checks; the shell copies them to
    # the console, as the cut above does. The script uses only Python's standard library, so
    # it runs in envs/python.yaml.
    rule mitochondrial_genetic_code:
        input:
            screen_report = MITO_SCREEN_TSV,
            nodes = os.path.join(BLASTDB, "nodes.dmp"),
            names = os.path.join(BLASTDB, "names.dmp"),
        output:
            table = MITO_GENETIC_CODE_TSV,
        params:
            script = MITO_GENETIC_CODE_SCRIPT,
            setting = MITO_GENETIC_CODE,
            species = species_name,
        conda:
            "../../envs/python.yaml"
        log:
            LOGS + "/mitochondrial_genetic_code_{sample}.log"
        shell:
            """
            set -euo pipefail

            # Keep the script's exit status instead of letting a failure end the shell at
            # once, so that the grep below still copies its ERROR line to the console (the
            # cut above does the same).
            status=0
            python {params.script:q} \
                --screen-report {input.screen_report:q} \
                --taxonomy-nodes {input.nodes:q} \
                --taxonomy-names {input.names:q} \
                --species {params.species:q} \
                --setting {params.setting:q} \
                --sample {wildcards.sample:q} \
                --table {output.table:q} > {log} 2>&1 || status=$?

            # Copy the NOTE and WARNING lines, or the ERROR line, to the console, then end
            # the job with the script's own status.
            grep -F '[FunFlux]' {log} >&2 || true
            exit "$status"
            """


    # ═══════════ The mitochondrion assembled again from its own reads (longread, hybrid) ═══════════
    # Why. The cut above can only work with the contig the assembler of the whole genome
    # made. That assembler (hifiasm or Flye) is tuned for the nuclear genome, and the
    # mitochondrion often comes out of it in an awkward shape: extra copies, a reversed piece
    # at one end, or a circle broken into two pieces. The cut repairs the clear cases and
    # flags the rest. In the long-read modes the reads of the mitochondrion are at hand, so
    # these rules also assemble them on their own, as a second opinion:
    #   collect_mitochondrial_reads      the reads whose main alignment lies on a confirmed
    #                                    mitochondrial contig
    #   subsample_mitochondrial_reads    the best of them, about 100 times the genome length
    #   assemble_mitochondrion           Flye assembles those reads
    #   polish_mitochondrion_medaka      Medaka polishes the result (ONT samples with Medaka)
    #   polish_mitochondrion_polypolish  Polypolish polishes it with the Illumina pairs
    #                                    (hybrid)
    #   choose_mitochondrion             keeps the new assembly when it is one circular copy
    #                                    of the same genome, as long as the cut said one copy
    #                                    is, and otherwise the cut's result, unchanged
    # The new assembly uses Flye whatever parameters.<mode>.assembler says: on a small
    # circle Flye closes the circle and says so in its table of contigs, which the choice
    # needs. Every step tolerates an empty input (no mitochondrial contig was confirmed, or
    # an earlier step of this chain could not deliver) and then writes empty files, so the
    # run goes on and the choice keeps the cut's result. A failure of Flye, Medaka or
    # Polypolish here is not fatal either, for the same reason: it prints a [FunFlux] WARNING
    # line, and the cut's result is kept.
    #
    # The rules exist only in the long-read modes (HAS_LONG_READS, 00_common.smk): illumina
    # and contigs mode have no long reads, and there the cut's file goes on as it is.
    if HAS_LONG_READS:

        # ── Which polished file each step reads, per sample ──
        # The polishing follows the main assembly's chain: Medaka for ONT samples when Medaka
        # is on (MEDAKA_SAMPLES, 00_common.smk section 13), then, in hybrid mode, Polypolish
        # for every sample. A PacBio HiFi sample in longread mode is not polished, as its whole
        # genome is not. Three small functions answer, for one sample, what a step reads or
        # reports; Snakemake calls them with the sample's name.
        #   mito_polypolish_input: what Polypolish corrects (hybrid only): the Medaka result,
        #                          or Flye's assembly when Medaka does not run for the sample
        #   mito_reassembly:       the finished new assembly that choose_mitochondrion judges
        #   mito_polishing:        the polishing that followed Flye, in the words the table
        #                          of choose_mitochondrion uses: medaka, polypolish,
        #                          medaka,polypolish or none
        def mito_polypolish_input(wildcards):
            if wildcards.sample in MEDAKA_SAMPLES:
                return MITO_MEDAKA_FASTA.format(sample=wildcards.sample)
            return MITO_FLYE_FASTA.format(sample=wildcards.sample)

        def mito_reassembly(wildcards):
            if IS_HYBRID:
                return MITO_POLYPOLISH_FASTA.format(sample=wildcards.sample)
            if wildcards.sample in MEDAKA_SAMPLES:
                return MITO_MEDAKA_FASTA.format(sample=wildcards.sample)
            return MITO_FLYE_FASTA.format(sample=wildcards.sample)

        def mito_polishing(wildcards):
            steps = []
            if wildcards.sample in MEDAKA_SAMPLES:
                steps.append("medaka")
            if IS_HYBRID:
                steps.append("polypolish")
            if not steps:
                return "none"
            return ",".join(steps)


        # ───────────── collect_mitochondrial_reads: the reads of the mitochondrion ─────────────
        # Takes in:    DECONTAM_BAM and its index, the filtered long reads aligned to the
        #              draft assembly (rule map_contigs, shared/10_decontam.smk), and
        #              CONFIRMED_MITO_IDS, the draft contigs the screen confirmed as
        #              mitochondrial (rule screen_mitochondria above).
        # Does:        1. samtools idxstats lists every contig of the draft with its length
        #                 (from the BAM's index); awk keeps the confirmed contigs and writes
        #                 each as one line of a BED file (name, 0, length): the whole contig as
        #                 a region. A BED file instead of names on the command line, because
        #                 samtools would read a name that contains ":" or "-" as a position.
        #              2. samtools view -F 0x904 takes the alignments on those regions, except
        #                 three kinds (0x904 is the sum of the three flags): reads that did not
        #                 align (0x4), and the secondary (0x100) and supplementary (0x800)
        #                 alignments of a read. What is left is each read's MAIN alignment, so
        #                 a read is taken when its best place in the whole draft is the
        #                 mitochondrion. A nuclear read that only carries a short piece of
        #                 mitochondrial DNA (a NUMT, a nuclear insertion of mitochondrial DNA)
        #                 has its main alignment on its nuclear contig and stays out.
        #                 --region-file uses the BAM's index to jump to the regions.
        #              3. samtools fastq writes those reads back as FASTQ.
        #              With no confirmed contig the list is empty, and an empty file is written.
        # Produces:    MITO_READS_ALL (temporary: Snakemake deletes it once the next rule has
        #              read it), and the BED file, also temporary.
        # Consumed by: subsample_mitochondrial_reads below.
        # Threads: one. The BAM's index makes this a matter of seconds to minutes.
        rule collect_mitochondrial_reads:
            input:
                bam = DECONTAM_BAM,
                bai = DECONTAM_BAM + ".bai",
                confirmed_ids = CONFIRMED_MITO_IDS,
            output:
                regions = temp(MITO_REASSEMBLY_DIR + "/mitochondrial_contigs.bed"),
                reads = temp(MITO_READS_ALL),
            conda:
                "../../envs/minimap.yaml"
            log:
                LOGS + "/collect_mitochondrial_reads_{sample}.log"
            shell:
                """
                set -euo pipefail
                : > {log}

                # 1. The confirmed contigs as whole-contig regions. awk reads two inputs:
                # first the list of confirmed names (NR == FNR is true only while it reads
                # the first file), then the idxstats table from the pipe ("-"), whose
                # columns are name, length, mapped reads, unmapped reads.
                samtools idxstats {input.bam:q} 2>> {log} | \
                    awk 'NR == FNR {{ wanted[$1] = 1; next }} ($1 in wanted) {{ print $1 "\t0\t" $2 }}' \
                        {input.confirmed_ids:q} - > {output.regions:q}

                # 2. and 3. The main alignments on those regions, as FASTQ; or an empty
                # file when no contig was confirmed ([ -s file ] is true for a file that is
                # not empty).
                if [ -s {output.regions:q} ]; then
                    samtools view -u -F 0x904 --region-file {output.regions:q} {input.bam:q} 2>> {log} | \
                        samtools fastq - > {output.reads:q} 2>> {log}
                else
                    : > {output.reads:q}
                fi
                read_count=$(( $(wc -l < {output.reads:q}) / 4 ))
                echo "reads whose main alignment lies on a confirmed mitochondrial contig: $read_count" >> {log}
                """


        # ───────────── subsample_mitochondrial_reads: about 100 times the genome length ─────────────
        # Takes in:    MITO_READS_ALL (above), and MITO_CONTIGS_CUT, the cut's one-copy file
        #              (rule cut_mitochondria_to_one_copy above), whose total length stands
        #              for the length of the genome.
        # Does:        works out the target, MITO_REASSEMBLY_DEPTH (100) times that length in
        #              bases, and runs Filtlong with it: Filtlong ranks the reads by length
        #              and quality and keeps the best ones until the target is reached. The
        #              minimum read length and the weight of length against quality are the
        #              sample's own Filtlong settings (parameters.<mode>.filtlong.min_length
        #              and length_weight). Long reads matter most here: a read longer than a
        #              repeat of the genome lets Flye tell the repeat's copies apart. When
        #              there are fewer bases than the target, Filtlong keeps them all. With
        #              no reads, or no cut file to measure, an empty file is written.
        # Produces:    MITO_READS, kept (16 MB for an 82 kb genome) so that the new assembly
        #              can be repeated by hand.
        # Consumed by: assemble_mitochondrion and the polishing rules below, and
        #              choose_mitochondrion (for the count of reads used).
        # Threads: one (Filtlong uses one).
        rule subsample_mitochondrial_reads:
            input:
                reads = MITO_READS_ALL,
                one_copy = MITO_CONTIGS_CUT,
            output:
                reads = MITO_READS,
            params:
                depth = MITO_REASSEMBLY_DEPTH,
                min_length = FILTLONG_MIN_LENGTH,
                length_weight = FILTLONG_LENGTH_WEIGHT,
            conda:
                "../../envs/filtlong.yaml"
            log:
                LOGS + "/subsample_mitochondrial_reads_{sample}.log"
            shell:
                """
                set -euo pipefail
                : > {log}

                # The genome length: every base of the cut file, header lines left out
                # (grep -v keeps the lines that do NOT start with ">"; tr -d deletes the
                # line breaks; wc -c counts what is left).
                genome_length=$(grep -v '^>' {input.one_copy:q} | tr -d '\\n' | wc -c)
                target=$(( genome_length * {params.depth} ))
                echo "genome length (the cut file): $genome_length bp; target: $target bases" >> {log}

                if [ -s {input.reads:q} ] && [ "$genome_length" -gt 0 ]; then
                    filtlong \
                        --min_length {params.min_length} \
                        --length_weight {params.length_weight} \
                        --target_bases "$target" \
                        {input.reads:q} > {output.reads:q} 2>> {log}
                else
                    : > {output.reads:q}
                fi
                read_count=$(( $(wc -l < {output.reads:q}) / 4 ))
                echo "reads kept for the new assembly: $read_count" >> {log}
                """


        # ───────────── assemble_mitochondrion: Flye assembles the mitochondrial reads ─────────────
        # Takes in:    MITO_READS (above).
        # Does:        flye with the sample's read-type option (params read_flag, from
        #              flye_read_flag() in 00_common.smk: --pacbio-hifi for PacBio HiFi,
        #              --nano-hq or --nano-raw for ONT, as for the main assembly with Flye) and
        #              --iterations 5, the polishing rounds of the main Flye assembly. Flye
        #              writes assembly.fasta and assembly_info.txt, its table of contigs, whose
        #              column circ. says Y when Flye closed the contig into a circle. When
        #              Flye stops with an error (for example "No disjointigs were assembled"
        #              when the reads are too few), the shell keeps its exit status instead of
        #              stopping (the part after || runs only when flye fails), writes a
        #              [FunFlux] WARNING line to the log and the console, and leaves two empty
        #              files, so that choose_mitochondrion keeps the cut's result. With no
        #              reads Flye is not started at all.
        # Produces:    MITO_FLYE_DIR (a directory() output: a re-run starts from an empty
        #              folder) with MITO_FLYE_FASTA and MITO_FLYE_INFO inside it.
        # Consumed by: the polishing rules below (the assembly), choose_mitochondrion (the
        #              assembly of a sample without polishing, and the table of contigs for
        #              the circle).
        # Threads: up to 8. The reads are some MB, and Flye takes a minute or two.
        rule assemble_mitochondrion:
            input:
                reads = MITO_READS,
            output:
                flye_dir = directory(MITO_FLYE_DIR),
                fasta = MITO_FLYE_FASTA,
                info = MITO_FLYE_INFO,
            params:
                read_flag = flye_read_flag,
                iterations = 5,
            threads: capped_cpus(8)
            conda:
                "../../envs/flye.yaml"
            log:
                LOGS + "/assemble_mitochondrion_{sample}.log"
            shell:
                """
                mkdir -p {output.flye_dir:q}
                : > {log}
                if [ -s {input.reads:q} ]; then
                    status=0
                    flye \
                        {params.read_flag} {input.reads:q} \
                        --out-dir {output.flye_dir:q} \
                        --threads {threads} \
                        --iterations {params.iterations} >> {log} 2>&1 || status=$?
                    if [ "$status" -ne 0 ]; then
                        echo "[FunFlux] WARNING assemble_mitochondrion {wildcards.sample}: Flye could not assemble the mitochondrial reads (exit status $status; its messages are in {log}). The mitochondrion stays as the cut to one copy left it." | tee -a {log} >&2
                        : > {output.fasta:q}
                        : > {output.info:q}
                    fi
                else
                    echo "No mitochondrial reads: nothing to assemble." >> {log}
                    : > {output.fasta:q}
                    : > {output.info:q}
                fi
                """


        # ───────────── polish_mitochondrion_medaka: Medaka polishes the new assembly ─────────────
        # Only for the samples whose whole genome Medaka polishes (MEDAKA_SAMPLES: the ONT
        # samples, unless parameters.<mode>.medaka_model is false); the wildcard constraint
        # below keeps the rule to them.
        # Takes in:    MITO_FLYE_FASTA (above), MITO_READS (the reads Flye assembled), and
        #              MEDAKA_MODEL_RESOLVED, the model rule check_medaka_model chose for the
        #              sample (shared/12_medaka_check.smk), as for the main polishing (rule
        #              long_read_consensus).
        # Does:        copies Flye's assembly into Medaka's own folder first, because Medaka
        #              writes its index files next to the assembly it polishes, and this rule
        #              must not write into Flye's folder. Then medaka_consensus as in rule
        #              long_read_consensus: -i the reads, -d the copy, -x (build the index
        #              files afresh), -t the threads, -m the model, -o the folder. When Medaka
        #              fails, a [FunFlux] WARNING line and an empty result, so that
        #              choose_mitochondrion keeps the cut's result rather than an unpolished
        #              assembly. With an empty assembly Medaka is not started.
        # Produces:    MITO_MEDAKA_DIR (a directory() output) with MITO_MEDAKA_FASTA inside.
        # Consumed by: polish_mitochondrion_polypolish (hybrid) or choose_mitochondrion.
        # Threads: up to 4.
        if MEDAKA_SAMPLES:
            # The samples the rule may run for, as a regular expression: the names joined by
            # | ("or"), each passed through re.escape() so that a dot in a name only matches
            # a dot (the same expression rule long_read_consensus builds for itself).
            _MITO_MEDAKA_SAMPLE_CONSTRAINT = "|".join(re.escape(sample) for sample in MEDAKA_SAMPLES)

            rule polish_mitochondrion_medaka:
                input:
                    assembly = MITO_FLYE_FASTA,
                    reads = MITO_READS,
                    model = MEDAKA_MODEL_RESOLVED,
                output:
                    medaka_dir = directory(MITO_MEDAKA_DIR),
                    fasta = MITO_MEDAKA_FASTA,
                wildcard_constraints:
                    sample = _MITO_MEDAKA_SAMPLE_CONSTRAINT,
                threads: capped_cpus(4)
                conda:
                    "../../envs/medaka.yaml"
                log:
                    LOGS + "/polish_mitochondrion_medaka_{sample}.log"
                shell:
                    """
                    mkdir -p {output.medaka_dir:q}
                    : > {log}
                    if [ -s {input.assembly:q} ]; then
                        model=$(cat {input.model:q})
                        cp {input.assembly:q} {output.medaka_dir:q}/draft.fasta
                        status=0
                        medaka_consensus \
                            -i {input.reads:q} \
                            -d {output.medaka_dir:q}/draft.fasta \
                            -x \
                            -t {threads} \
                            -m "$model" \
                            -o {output.medaka_dir:q} >> {log} 2>&1 || status=$?
                        if [ "$status" -ne 0 ]; then
                            echo "[FunFlux] WARNING polish_mitochondrion_medaka {wildcards.sample}: Medaka could not polish the new assembly of the mitochondrion (exit status $status, model '$model'; its messages are in {log}). The mitochondrion stays as the cut to one copy left it." | tee -a {log} >&2
                            : > {output.fasta:q}
                        fi
                    else
                        echo "No new assembly: nothing to polish." >> {log}
                        : > {output.fasta:q}
                    fi
                    """


        # ───────────── polish_mitochondrion_polypolish: the Illumina pairs correct it (hybrid) ─────────────
        # Takes in:    mito_polypolish_input(): the Medaka result for an ONT sample with
        #              Medaka, otherwise Flye's assembly; and SEL_R1, SEL_R2, the Illumina
        #              pairs that rule short_read_correction uses for the whole genome (rule
        #              map_sel_contigs, rules/hybrid/25_guide.smk).
        # Does:        what rule short_read_correction (rules/hybrid/50_polish.smk) does for the
        #              whole genome, on the new assembly: a copy into the rule's folder, bwa
        #              index, bwa mem -a once per mate file, polypolish filter, polypolish
        #              polish, then the header cut (FASTA_HEAD_CMD, 00_common.smk), which drops
        #              the word "polypolish" that Polypolish appends to every header. One
        #              difference: almost none of the reads come from the mitochondrion, and
        #              bwa writes a line for every read, aligned or not, so the two SAM files
        #              would be as large as the read files. An awk filter after each bwa mem
        #              keeps the header lines (they start with "@") and the aligned reads
        #              only. A read is unaligned when its FLAG (column 2) includes 4;
        #              int($2 / 4) % 2 reads that one bit of the number (0 = aligned), in
        #              plain awk, which has no bit operations. When a step fails, a [FunFlux]
        #              WARNING line and an empty result, so that choose_mitochondrion keeps
        #              the cut's result. With an empty input nothing runs.
        # Produces:    MITO_POLYPOLISH_FASTA, kept; the working files are temporary.
        # Consumed by: choose_mitochondrion.
        # Threads: up to 24, for bwa mem, as for the whole genome.
        if IS_HYBRID:
            rule polish_mitochondrion_polypolish:
                input:
                    assembly = mito_polypolish_input,
                    r1 = SEL_R1,
                    r2 = SEL_R2,
                output:
                    draft_copy = temp(MITO_POLYPOLISH_DIR + "/draft.fasta"),
                    sam_1 = temp(MITO_POLYPOLISH_DIR + "/align_1.sam"),
                    sam_2 = temp(MITO_POLYPOLISH_DIR + "/align_2.sam"),
                    filt_sam_1 = temp(MITO_POLYPOLISH_DIR + "/filtered_align_1.sam"),
                    filt_sam_2 = temp(MITO_POLYPOLISH_DIR + "/filtered_align_2.sam"),
                    fasta = MITO_POLYPOLISH_FASTA,
                threads: capped_cpus(24)
                conda:
                    "../../envs/polypolish.yaml"
                log:
                    LOGS + "/polish_mitochondrion_polypolish_{sample}.log"
                shell:
                    """
                    : > {log}
                    : > {output.sam_1:q}
                    : > {output.sam_2:q}
                    : > {output.filt_sam_1:q}
                    : > {output.filt_sam_2:q}
                    cp {input.assembly:q} {output.draft_copy:q}
                    if [ -s {input.assembly:q} ]; then
                        # The five steps are joined by && in one group (the round brackets),
                        # so that the first step that fails ends the group, and the part after
                        # || keeps its exit status for the warning. (set -e would not do this
                        # here: bash ignores it inside a group whose status is tested by ||.)
                        # pipefail makes a pipe fail when bwa or polypolish fails, not only
                        # when its last command, awk, does.
                        status=0
                        (
                            set -o pipefail
                            bwa index {output.draft_copy:q} >> {log} 2>&1 &&
                            bwa mem -t {threads} -a {output.draft_copy:q} {input.r1:q} 2>> {log} | \
                                awk '/^@/ || int($2 / 4) % 2 == 0' > {output.sam_1:q} &&
                            bwa mem -t {threads} -a {output.draft_copy:q} {input.r2:q} 2>> {log} | \
                                awk '/^@/ || int($2 / 4) % 2 == 0' > {output.sam_2:q} &&
                            polypolish filter \
                                --in1 {output.sam_1:q} \
                                --in2 {output.sam_2:q} \
                                --out1 {output.filt_sam_1:q} \
                                --out2 {output.filt_sam_2:q} >> {log} 2>&1 &&
                            polypolish polish \
                                {output.draft_copy:q} \
                                {output.filt_sam_1:q} \
                                {output.filt_sam_2:q} 2>> {log} | \
                                awk {FASTA_HEAD_CMD:q} > {output.fasta:q}
                        ) || status=$?
                        if [ "$status" -ne 0 ]; then
                            echo "[FunFlux] WARNING polish_mitochondrion_polypolish {wildcards.sample}: Polypolish could not polish the new assembly of the mitochondrion (exit status $status; the messages are in {log}). The mitochondrion stays as the cut to one copy left it." | tee -a {log} >&2
                            : > {output.fasta:q}
                        fi
                        rm -f {output.draft_copy:q}.amb {output.draft_copy:q}.ann {output.draft_copy:q}.bwt \
                              {output.draft_copy:q}.pac {output.draft_copy:q}.sa
                    else
                        echo "No new assembly: nothing to polish." >> {log}
                        : > {output.fasta:q}
                    fi
                    """



        # ───────────── choose_mitochondrion: the new assembly or the cut, and why ─────────────
        # Takes in:    the new assembly, as mito_reassembly() names it for the sample (Flye's,
        #              or the polished one); MITO_FLYE_INFO, Flye's table of contigs (rule
        #              assemble_mitochondrion); MITO_READS, the reads Flye assembled (counted
        #              for the table); and MITO_CONTIGS_CUT and MITO_COPIES_TSV, the cut's
        #              one-copy file and its table (rule cut_mitochondria_to_one_copy above).
        # Does:        four steps.
        #              1. blastn compares the cut's file with itself, all its contigs against
        #                 all, with the settings of the cut (rule cut_mitochondria_to_one_copy
        #                 explains each). When the cut holds more than one contig, the matches
        #                 between them tell a contig that is another version of the genome (it
        #                 lies within longer contigs) from a piece of it (it does not). An
        #                 empty cut file gives an empty table instead, because BLAST would
        #                 stop with an error on the empty file.
        #              2. blastn compares the new assembly with itself, with the same
        #                 settings, so that the cut's copy check (mito_copies.py) can look for
        #                 an extra copy, overlapping ends or a reversed piece in it.
        #              3. blastn compares the new assembly (the query) with the cut's file (the
        #                 subject), with the same settings: how much of the new assembly is
        #                 the same sequence as the cut's, and how identical.
        #                 When either file is empty there is nothing to compare, so the shell
        #                 writes two empty tables of matches instead of steps 2 and 3.
        #              4. python mito_choice.py (MITO_CHOICE_SCRIPT) makes five checks: the new
        #                 assembly is one contig; Flye closed it into a circle; the copy check
        #                 finds one copy; at least 99 % of its bases match the cut's file at
        #                 99 % identity or more; and its length lies within 1 % (at least
        #                 100 bp) of one copy by the cut (the copy_length column of
        #                 MITO_COPIES_TSV, added up over the contigs, but without a contig
        #                 that is another version of a longer one). When all five pass, it
        #                 writes the new assembly under the name of the cut's longest contig,
        #                 with "reassembled_from_reads" after the name in the header line;
        #                 otherwise it copies the cut's file unchanged. The script's opening
        #                 text gives the reason for each check and limit.
        # Produces:    MITO_CONTIGS_CHOSEN: the new assembly, or the cut's file; an empty file
        #              when there is no mitochondrial contig.
        #              MITO_CHOICE_TSV: one row per sample (a header line alone when there is
        #              no mitochondrial contig): what was kept, the reason in one word, the
        #              measures of the new assembly, the cut's contigs left out as versions,
        #              the flags and a note in plain sentences.
        #              MITO_REASSEMBLY_CUT_SELF_HITS, MITO_REASSEMBLY_SELF_HITS and
        #              MITO_REASSEMBLY_CUT_HITS: the BLAST matches, kept as the evidence
        #              behind the choice.
        # Consumed by: MITO_CONTIGS_CHOSEN by rule open_mitochondrion_at_cox1 (below), which
        #              writes the mitochondrial genome file (MITO_CONTIGS) from it, and by the
        #              contig summary (rule contig_summary, shared/25_contig_summary.smk, for the
        #              contig names).
        #              MITO_CHOICE_TSV is a delivered file, which rule all asks for; that rule
        #              and annotate_mitochondrion read its kept column.
        #
        # Flag. A new assembly that is one clean circle (the first three checks pass) but
        # disagrees with the cut in its sequence or its length gets the flag
        # reassembly_differs: a word in the table's flags column, a sentence in its note column
        # and a "[FunFlux] WARNING" line in the log and on the console. Two assemblies of the
        # same reads should agree, so one of them is wrong somewhere, and the check cannot tell
        # which; the cut's file is kept. Every outcome also gets one "[FunFlux] NOTE" line,
        # which the shell copies from the log to the console, as the cut does. The command
        # runs in envs/mitochondrion.yaml (BLAST+ 2.16.0 and Python 3.12), on one thread:
        # the three searches together take about a second.
        rule choose_mitochondrion:
            input:
                reassembly = mito_reassembly,
                flye_info = MITO_FLYE_INFO,
                reads = MITO_READS,
                cut = MITO_CONTIGS_CUT,
                copies_table = MITO_COPIES_TSV,
            output:
                cut_self_hits = MITO_REASSEMBLY_CUT_SELF_HITS,
                self_hits = MITO_REASSEMBLY_SELF_HITS,
                cut_hits = MITO_REASSEMBLY_CUT_HITS,
                table = MITO_CHOICE_TSV,
                fasta = MITO_CONTIGS_CHOSEN,
            params:
                script = MITO_CHOICE_SCRIPT,
                polishing = mito_polishing,
            conda:
                "../../envs/mitochondrion.yaml"
            log:
                LOGS + "/choose_mitochondrion_{sample}.log"
            shell:
                """
                set -euo pipefail
                : > {log}

                # Step 1: the cut's file against itself, or an empty table of matches when
                # the cut's file is empty ([ -s file ] is true for a file that is not empty).
                if [ -s {input.cut:q} ]; then
                    blastn -task megablast \
                        -query {input.cut:q} \
                        -subject {input.cut:q} \
                        -dust no \
                        -evalue 1e-20 \
                        -outfmt "6 qseqid sseqid qstart qend sstart send length pident qlen" \
                        -out {output.cut_self_hits:q} 2>> {log}
                else
                    : > {output.cut_self_hits:q}
                fi

                # Steps 2 and 3, or two empty tables of matches when there is nothing to
                # compare.
                if [ -s {input.reassembly:q} ] && [ -s {input.cut:q} ]; then
                    blastn -task megablast \
                        -query {input.reassembly:q} \
                        -subject {input.reassembly:q} \
                        -dust no \
                        -evalue 1e-20 \
                        -outfmt "6 qseqid sseqid qstart qend sstart send length pident qlen" \
                        -out {output.self_hits:q} 2>> {log}
                    blastn -task megablast \
                        -query {input.reassembly:q} \
                        -subject {input.cut:q} \
                        -dust no \
                        -evalue 1e-20 \
                        -outfmt "6 qseqid sseqid qstart qend sstart send length pident qlen" \
                        -out {output.cut_hits:q} 2>> {log}
                else
                    : > {output.self_hits:q}
                    : > {output.cut_hits:q}
                fi

                # Step 4: the choice. The script's exit status is kept rather than letting a
                # failure end the shell at once, so that the grep below still copies its
                # ERROR line to the console (rule cut_mitochondria_to_one_copy does the same).
                status=0
                python {params.script:q} \
                    --cut {input.cut:q} \
                    --copies-table {input.copies_table:q} \
                    --reassembly {input.reassembly:q} \
                    --flye-info {input.flye_info:q} \
                    --reads {input.reads:q} \
                    --self-hits {output.self_hits:q} \
                    --cut-hits {output.cut_hits:q} \
                    --hits-between-cut-contigs {output.cut_self_hits:q} \
                    --polishing {params.polishing:q} \
                    --table {output.table:q} \
                    --fasta {output.fasta:q} \
                    --sample {wildcards.sample:q} >> {log} 2>&1 || status=$?

                # Copy the NOTE and WARNING lines, or the ERROR line, to the console, then end
                # the job with the script's own status.
                grep -F '[FunFlux]' {log} >&2 || true
                exit "$status"
                """


    # ═══════ The annotation of the mitochondrial genome and its map (every mode with the screen) ═══════
    # Why. The rules above set the mitochondrial genome apart, so that funannotate never sees
    # it: the nuclear gene predictors know neither the mitochondrial genetic code nor the
    # group I and group II introns of mitochondrial genes. These four rules finish its file
    # and annotate it on its own. A fungal mitochondrial genome carries a well-known set of
    # genes (up to 15 protein genes, the two rRNA genes and about 25 tRNA genes, often split by
    # introns that hold genes of their own), so they are found by comparison with the same
    # genes of other fungi rather than by gene prediction:
    #   mitochondrion_reference_data  once per output folder: the reference proteins and rRNA
    #                                 models from MITOS2's fungal reference data, and 15 Pfam
    #                                 families from the funannotate database
    #   open_mitochondrion_at_cox1    once per sample: the mitochondrial genome file, in
    #                                 which a closed circle begins just before cox1
    #   annotate_mitochondrion        once per sample: the genes, the introns and their
    #                                 groups, the ORFs with a protein domain of homing
    #                                 endonucleases, maturases or plasmid polymerases;
    #                                 a summary, tables, and the genes as GenBank, GFF3
    #                                 and FASTA files
    #   draw_mitochondrion_map        once per sample: the map of the genome
    # MITOS2's software is not used, only its reference data. The result is an automatic
    # draft, to be checked by hand before it is published; the summary says so.

    # ───────────── mitochondrion_reference_data: the reference data of the annotation ─────────────
    # Takes in:    the funannotate database, through FUNANNOTATE_DB_MARKER (written by rule
    #              normalize_funannotate_db, 40_annotation.smk, once the database is ready):
    #              its Pfam file, Pfam-A.hmm in the database folder (FUNANNOTATEDB), pressed by
    #              hmmpress, so that single families can be fetched from it at once; the list
    #              of 15 Pfam families shipped with FunFlux (MITO_ORF_FAMILY_LIST); the address
    #              links.mitos2_refdata_link (MITOS2_REFDATA_URL) and the checksum
    #              parameters.mitochondria.reference_data_sha256 (MITOS2_REFDATA_SHA256).
    # Does:        four steps.
    #              1. curl downloads MITOS2's fungal reference data, set refseq89f (a Zenodo
    #                 record, about 2 MB), and sha256sum checks it. A file that fails the
    #                 check is renamed with a .failed suffix and kept, and the run stops with
    #                 a message, as in rule telomere_db (25_contig_summary.smk), which also
    #                 explains curl's options and the check. The download is written as
    #                 MITO_REFERENCE_ARCHIVE, a name of its own: links.mitos2_refdata_link can
    #                 point at a copy of refseq89f.tar.bz2 on this computer (file://), even
    #                 one in 00.resources/mitochondrion/ itself, and that copy is only read.
    #              2. python mito_reference_data.py (MITO_REFERENCE_SCRIPT) takes the proteins
    #                 of the 15 protein genes and the two rRNA models out of the archive,
    #                 without unpacking it to disk; the archive is then deleted.
    #              3. hmmfetch copies each of the 15 Pfam families from the Pfam file. A
    #                 family that file lacks (a Pfam release can rename one) gives a WARNING
    #                 and is skipped: ORFs with only that family's domain then go unreported.
    #                 With none found, the run stops.
    #              4. The PROVENANCE file is written last, so it marks the data as complete.
    # Produces:    MITO_REFERENCE_PROTEINS (the proteins of the 15 genes from 295 genomes,
    #              each named gene|record|species), MITO_RRNA_MODELS, MITO_ORF_MODELS and
    #              MITO_REFERENCE_PROVENANCE (the address, the date in UTC, the checksum, the
    #              licence, the number of proteins, the Pfam release and the families
    #              copied), all in 00.resources/mitochondrion/. They stay, so a later run into
    #              the same output folder does not download again.
    # Consumed by: open_mitochondrion_at_cox1 (the proteins of cox1) and
    #              annotate_mitochondrion, both below, for every sample.
    #
    # Environment: envs/mitochondrion.yaml, which holds curl, Python and HMMER (hmmfetch);
    # sha256sum, date, grep, head, sed, tee and the basic file commands (mkdir, mv, rm,
    # dirname) come from the computer (GNU coreutils, grep and sed, part of every Linux base
    # system).
    # Where it runs: on the computer that runs Snakemake itself (localrule: True), as every
    # download does (rule telomere_db says why).
    # The list of families ships with FunFlux, so it is wrapped in ancient(), Snakemake's mark
    # for an input whose date must not count: a fresh copy of the workflow gives the file a new
    # date, and without the mark the download and every sample's annotation would run again
    # although nothing changed. Rule blast_adapters (25_contig_summary.smk) explains the mark
    # and its cost.
    rule mitochondrion_reference_data:
        localrule: True
        input:
            funannotate_db = FUNANNOTATE_DB_MARKER,
            families = ancient(MITO_ORF_FAMILY_LIST),
        output:
            proteins = MITO_REFERENCE_PROTEINS,
            rrna_models = MITO_RRNA_MODELS,
            orf_models = MITO_ORF_MODELS,
            provenance = MITO_REFERENCE_PROVENANCE,
        params:
            url = MITOS2_REFDATA_URL,
            sha256 = MITOS2_REFDATA_SHA256,
            archive = MITO_REFERENCE_ARCHIVE,
            pfam = os.path.join(FUNANNOTATEDB, "Pfam-A.hmm"),
            pfam_version = os.path.join(FUNANNOTATEDB, "Pfam.version"),
            script = MITO_REFERENCE_SCRIPT,
        conda:
            "../../envs/mitochondrion.yaml"
        log:
            LOGS + "/mitochondrion_reference_data.log"
        shell:
            """
            set -euo pipefail
            mkdir -p "$(dirname {output.proteins:q})"

            # Step 1: the download and its check.
            echo "[mitochondrion_reference_data] downloading {params.url}" > {log}
            curl -L --fail -o {params.archive:q} "{params.url}" >> {log} 2>&1
            echo "[mitochondrion_reference_data] checking the file against parameters.mitochondria.reference_data_sha256 ({params.sha256})" >> {log}
            if ! echo "{params.sha256}  {params.archive}" | sha256sum -c - >> {log} 2>&1; then
                mv {params.archive:q} {params.archive:q}.failed
                echo "[FunFlux] ERROR mitochondrion_reference_data: the file downloaded from {params.url} does not match parameters.mitochondria.reference_data_sha256, so it was NOT used (details in {log}; the file is kept as {params.archive}.failed). The checksum is that of MITOS2's refseq89f archive, a Zenodo record whose files never change, so a mismatch means a cut-off download or an address that serves other data (an error page, another file). Run again to download it again; if it fails the same way, look at the kept file and at links.mitos2_refdata_link." | tee -a {log} >&2
                exit 1
            fi

            # Step 2: the proteins and the rRNA models. The script's exit status is kept
            # rather than letting a failure end the shell at once, so that the grep can copy
            # its ERROR line to the console first (rule cut_mitochondria_to_one_copy above
            # does the same).
            status=0
            python {params.script:q} \
                --archive {params.archive:q} \
                --proteins {output.proteins:q} \
                --rrna-models {output.rrna_models:q} >> {log} 2>&1 || status=$?
            grep -F '[FunFlux]' {log} >&2 || true
            if [ "$status" -ne 0 ]; then
                exit "$status"
            fi
            rm -f {params.archive:q}

            # Step 3: the Pfam families, one at a time, so that a missing one does not
            # stop the others. copied collects the names of those found.
            : > {output.orf_models:q}
            copied=""
            while read -r family; do
                if [ -z "$family" ]; then
                    continue
                fi
                if hmmfetch {params.pfam:q} "$family" >> {output.orf_models:q} 2>> {log}; then
                    copied="$copied $family"
                else
                    echo "[FunFlux] WARNING mitochondrion_reference_data: the Pfam family $family is not in {params.pfam}, so ORFs with only its domain will not be reported." | tee -a {log} >&2
                fi
            done < {input.families:q}
            if [ -z "$copied" ]; then
                echo "[FunFlux] ERROR mitochondrion_reference_data: none of the Pfam families of {input.families} could be fetched from {params.pfam} (details in {log}). Is the funannotate database complete?" | tee -a {log} >&2
                exit 1
            fi

            # Step 4: the provenance file. Pfam.version, where the funannotate database has
            # one, gives the Pfam release.
            pfam_release=$(grep -i "release" {params.pfam_version:q} 2>/dev/null | head -n 1 | sed 's/.*: *//' || true)
            {{
                echo "source_url: {params.url}"
                echo "downloaded_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
                echo "sha256: {params.sha256}"
                echo "licence: CC BY 4.0 (MITOS2 reference data refseq89f, doi:10.5281/zenodo.4284483; cite Donath et al. 2019, Nucleic Acids Research 47: 10543)"
                echo "proteins: $(grep -c '>' {output.proteins:q})"
                echo "rrna_models: rrnS-bact, rrnL-bact"
                echo "pfam_file: {params.pfam}"
                echo "pfam_release: ${{pfam_release:-unknown}}"
                echo "pfam_families:$copied"
            }} > {output.provenance:q}
            echo "[mitochondrion_reference_data] done" >> {log}
            """


    # ───────────── open_mitochondrion_at_cox1: where a circular genome begins ─────────────
    # Takes in:    MITO_CONTIGS_UNOPENED, the finished mitochondrial contigs (what rule
    #              choose_mitochondrion kept in the long-read modes, otherwise the cut's file;
    #              empty when no contig was confirmed); MITO_COPIES_TSV and, in the long-read
    #              modes, MITO_CHOICE_TSV, which together say which contigs are closed circles
    #              (MITO_ANNOTATION_CHOICE holds its path there and is empty in the other
    #              modes); MITO_GENETIC_CODE_TSV, the code to translate with; and
    #              MITO_REFERENCE_PROTEINS, of which it uses the proteins of cox1 (rule
    #              mitochondrion_reference_data above).
    # Why:         a circle has no first base, so the assembler writes it from wherever it
    #              opened it, often from inside a gene, and on either strand. The genes would
    #              then be cut in two, and two samples could not be compared.
    # Does:        python mito_opening.py (MITO_OPENING_SCRIPT). miniprot aligns the cox1
    #              proteins of about 300 fungi to each circle, and the circle is written again
    #              from 50 bases before cox1 on, in the direction of the gene (as its reverse
    #              complement when cox1 lies on the - strand). No base changes. A contig stays
    #              as it is when it is not shown to be a circle, when it has no cox1, or when
    #              the beginning of cox1 is not found. The script's opening text gives the
    #              reasons and the tests behind the 50 bases.
    # Produces:    MITO_CONTIGS, the mitochondrial genome file: the same contigs with the same
    #              names, circles opened before cox1; an empty file when there is no
    #              mitochondrial contig. MITO_OPENING_TSV: one row per contig (a header line
    #              alone when there is none): opened at cox1 or left as it was, which position
    #              of the earlier file is position 1 now, and why.
    # Consumed by: MITO_CONTIGS by rule annotate_mitochondrion (below, which finds its genes)
    #              and, with the AMR screen on, by rule amr_chroquetas (shared/50_amr.smk, for
    #              cytochrome b, which the mitochondrion encodes). Rule annotate_mitochondrion
    #              reads MITO_OPENING_TSV for its summary. Both are delivered files, which rule
    #              all asks for.
    #
    # A miniprot that fails does not stop the run: the contigs pass unchanged, with a
    # "[FunFlux] WARNING" line. Each circle also gets a "[FunFlux] NOTE" line that says where
    # it was opened; the shell copies these lines from the log to the console, as the cut does.
    #
    # Time and memory: a few seconds on one thread and about 100 MB. Environment:
    # envs/mitochondrion.yaml, which holds miniprot and Biopython. Biopython loads numpy, whose
    # maths library (OpenBLAS) would start one thread per CPU core; OPENBLAS_NUM_THREADS=1
    # keeps it to one.
    rule open_mitochondrion_at_cox1:
        input:
            contigs = MITO_CONTIGS_UNOPENED,
            copies_table = MITO_COPIES_TSV,
            # The table of the choice in the long-read modes; an empty list, which means no
            # input, in the others.
            choice_table = MITO_ANNOTATION_CHOICE or [],
            genetic_code = MITO_GENETIC_CODE_TSV,
            proteins = MITO_REFERENCE_PROTEINS,
        output:
            fasta = MITO_CONTIGS,
            table = MITO_OPENING_TSV,
        params:
            script = MITO_OPENING_SCRIPT,
            choice_table = MITO_ANNOTATION_CHOICE,
        conda:
            "../../envs/mitochondrion.yaml"
        log:
            LOGS + "/open_mitochondrion_at_cox1_{sample}.log"
        shell:
            """
            set -euo pipefail
            export OPENBLAS_NUM_THREADS=1

            # Keep the script's exit status instead of letting a failure end the shell at
            # once, so that the grep below still copies its ERROR line to the console (the
            # cut above does the same).
            status=0
            python {params.script:q} \
                --sample {wildcards.sample:q} \
                --contigs {input.contigs:q} \
                --copies-table {input.copies_table:q} \
                --choice-table {params.choice_table:q} \
                --genetic-code-table {input.genetic_code:q} \
                --proteins {input.proteins:q} \
                --threads {threads} \
                --table {output.table:q} \
                --fasta {output.fasta:q} > {log} 2>&1 || status=$?

            # Copy the NOTE and WARNING lines, or the ERROR line, to the console, then end
            # the job with the script's own status.
            grep -F '[FunFlux]' {log} >&2 || true
            exit "$status"
            """


    # ───────────── annotate_mitochondrion: the genes of the mitochondrial genome ─────────────
    # Takes in:    MITO_CONTIGS, the mitochondrial genome (rule open_mitochondrion_at_cox1
    #              above; empty when no contig was confirmed); MITO_OPENING_TSV, its table,
    #              which says where each circle begins, for the summary; MITO_COPIES_TSV, the
    #              cut's table, and in the long-read modes MITO_CHOICE_TSV, the choice's
    #              table, which together say which contigs are closed circles;
    #              MITO_GENETIC_CODE_TSV, the code to translate with (rule
    #              mitochondrial_genetic_code above); in the modes with reads CONTIG_DEPTH,
    #              the read depth of every contig of the draft (rule contig_depth,
    #              shared/10_decontam.smk), for the copy number of the genome; the reference
    #              data of rule mitochondrion_reference_data above; Rfam's two intron models,
    #              shipped with FunFlux (MITO_INTRON_MODELS); and, through params, the
    #              species of the sample (column 2 of the annotation table, species_name),
    #              which the GenBank and GFF3 files name. Section 8b of
    #              00_common.smk works out which of the two optional tables the mode has
    #              (MITO_ANNOTATION_CHOICE, MITO_ANNOTATION_DEPTH: a path, or empty); the
    #              files that exist are listed as inputs through
    #              MITO_ANNOTATION_OPTIONAL_INPUTS, so the job waits for them.
    # Does:        python mito_annotation.py (MITO_ANNOTATION_SCRIPT), which runs the tools
    #              and writes the files: miniprot (twice) for the protein genes, which
    #              mito_gene_models.py (next to it) turns into gene models; tRNAscan-SE for
    #              the tRNA genes; cmsearch for the rRNA genes and for the group of each
    #              intron; getorf and hmmsearch for the ORFs of homing endonucleases and
    #              maturases. A circular contig is searched with a copy of its first 50 kb
    #              added after its end, so that a gene across position 1 is found whole
    #              (rare since the circle begins before cox1).
    #              The script's opening text explains each step and the circle. The genes
    #              then go to the tables and, through mito_files.py (also next to it), into
    #              the GenBank, GFF3 and FASTA files: one job writes both, so that they
    #              always agree.
    # Produces:    thirteen files in 04.annotation/{sample}/mitochondrion/ (00_common.smk
    #              describes them, next to MITO_ANNOTATION_FILES), MITO_GENOME_MQC, the
    #              sample's row of the report, and the tools' own outputs in its tools/
    #              folder (MITO_ANNOTATION_TOOLS_DIR). With no mitochondrial contig, the
    #              tables hold their header line only, the GenBank, GFF3 and FASTA files hold
    #              no gene, and the summary and the row of the report say why.
    # Consumed by: draw_mitochondrion_map (below) reads the GenBank file, and rule multiqc
    #              (90_report.smk) the row. All thirteen are delivered, and rule all asks for
    #              them.
    #
    # A tool that fails does not stop the run, as only the map is made from these files: the
    # script prints a "[FunFlux] WARNING" line that says what is missing, leaves that part
    # out of the tables (for most tools, their table keeps its header line only; the
    # script's opening text lists each case) and of the other files, and says so in the
    # summary. The GenBank and GFF3 files then say INCOMPLETE at their top, and no map is
    # drawn. A table of an earlier step that the script cannot read stops the job with a
    # "[FunFlux] ERROR" line. The shell copies the NOTE, WARNING and ERROR lines from the
    # log to the console, as the cut above does.
    #
    # Rfam's intron models ship with FunFlux, so they are wrapped in ancient(), as the
    # family list of the rule above is (the reason is given there).
    #
    # Threads and memory: up to 4 threads, which miniprot, tRNAscan-SE, cmsearch and
    # hmmsearch use (the tools run one after the other). Measured on an 82 kb mitochondrial
    # genome: 5 to 6 minutes and at most about 1.3 GB of memory; most of both goes to cmsearch
    # with Rfam's intron models. That is a light step (see the resource policy in
    # 00_common.smk): the rule declares no memory, and the default suggested there
    # (--default-resources mem_mb=8000) covers it. Environment: envs/mitochondrion.yaml, which holds these tools
    # and Biopython. Biopython loads numpy, whose maths library (OpenBLAS) would start one
    # thread per CPU core; OPENBLAS_NUM_THREADS=1 keeps it to one.
    rule annotate_mitochondrion:
        input:
            contigs = MITO_CONTIGS,
            opening_table = MITO_OPENING_TSV,
            copies_table = MITO_COPIES_TSV,
            genetic_code = MITO_GENETIC_CODE_TSV,
            proteins = MITO_REFERENCE_PROTEINS,
            rrna_models = MITO_RRNA_MODELS,
            orf_models = MITO_ORF_MODELS,
            intron_models = ancient(MITO_INTRON_MODELS),
            optional_files = MITO_ANNOTATION_OPTIONAL_INPUTS,
        output:
            summary = MITO_SUMMARY,
            genes = MITO_GENES_TSV,
            introns = MITO_INTRONS_TSV,
            orfs = MITO_ORFS_TSV,
            trnas = MITO_TRNAS_TSV,
            rrnas = MITO_RRNAS_TSV,
            composition = MITO_COMPOSITION_TSV,
            codon_usage = MITO_CODON_USAGE_TSV,
            gene_order = MITO_GENE_ORDER,
            genbank = MITO_GENBANK,
            gff3 = MITO_GFF3,
            proteins_fasta = MITO_PROTEINS_FASTA,
            cds_fasta = MITO_CDS_FASTA,
            mqc = MITO_GENOME_MQC,
            tools = directory(MITO_ANNOTATION_TOOLS_DIR),
        params:
            script = MITO_ANNOTATION_SCRIPT,
            species = species_name,
            choice_table = MITO_ANNOTATION_CHOICE,
            depth_table = MITO_ANNOTATION_DEPTH,
        threads: capped_cpus(4)
        conda:
            "../../envs/mitochondrion.yaml"
        log:
            LOGS + "/annotate_mitochondrion_{sample}.log"
        shell:
            """
            set -euo pipefail
            export OPENBLAS_NUM_THREADS=1

            # Keep the script's exit status instead of letting a failure end the shell at
            # once, so that the grep below still copies its ERROR line to the console (the
            # cut above does the same).
            status=0
            python {params.script:q} \
                --sample {wildcards.sample:q} \
                --species {params.species:q} \
                --contigs {input.contigs:q} \
                --opening-table {input.opening_table:q} \
                --copies-table {input.copies_table:q} \
                --choice-table {params.choice_table:q} \
                --genetic-code-table {input.genetic_code:q} \
                --depth-table {params.depth_table:q} \
                --proteins {input.proteins:q} \
                --rrna-models {input.rrna_models:q} \
                --intron-models {input.intron_models:q} \
                --orf-families {input.orf_models:q} \
                --threads {threads} \
                --summary {output.summary:q} \
                --genes {output.genes:q} \
                --introns {output.introns:q} \
                --orfs {output.orfs:q} \
                --trnas {output.trnas:q} \
                --rrnas {output.rrnas:q} \
                --composition {output.composition:q} \
                --codon-usage {output.codon_usage:q} \
                --gene-order {output.gene_order:q} \
                --genbank {output.genbank:q} \
                --gff3 {output.gff3:q} \
                --proteins-fasta {output.proteins_fasta:q} \
                --cds-fasta {output.cds_fasta:q} \
                --mqc {output.mqc:q} \
                --tools-dir {output.tools:q} > {log} 2>&1 || status=$?

            # Copy the NOTE and WARNING lines, or the ERROR line, to the console, then end
            # the job with the script's own status.
            grep -F '[FunFlux]' {log} >&2 || true
            exit "$status"
            """


    # ───────────── draw_mitochondrion_map: the map of the mitochondrial genome ─────────────
    # Takes in:    MITO_GENBANK, the genome with its genes (from annotate_mitochondrion above);
    #              and two small tables shipped with FunFlux: MITO_MAP_COLOURS, the colour of
    #              each group of genes and the words of the legend, and MITO_MAP_NAMES, which
    #              name to write next to a gene. These two are not wrapped in ancient(), unlike
    #              the shipped files of the rules above: whoever changes a colour wants the
    #              maps drawn again, and that takes about a second per sample.
    # Does:        gbdraw draws the genes to scale, in one of two ways:
    #                * a circle, when the genome is one contig that is a closed circle.
    #                  Position 1 is at the top, and just after it cox1 (rule
    #                  open_mitochondrion_at_cox1 above), so that the maps of two samples can
    #                  be compared. The scale shows the positions of the tables;
    #                * rows, one below the other at one scale, when the genome is in several
    #                  contigs, or in one that nothing shows to be a circle: a circle would
    #                  claim more than is known.
    # Produces:    MITO_MAP, {sample}_mito_map.svg: a drawing that a web browser shows and a
    #              drawing program such as Inkscape can change. When no map can be drawn, the
    #              picture is one sentence that says why.
    # Consumed by: no rule; the map is delivered, and rule all asks for it.
    #
    # There is no map in three cases:
    #   * no mitochondrial contig was set apart. Nothing failed, so only the log says so;
    #   * the annotation is incomplete, nearly always because one of its tools failed. Its
    #     files then say INCOMPLETE at their top (the remark comes from write_files() in
    #     mito_files.py), and a gene missing from a map would look like a gene that the
    #     genome does not have;
    #   * gbdraw itself failed.
    # The last two give a "[FunFlux] WARNING" line on the console. The run goes on in every
    # case, as no other step reads the map.
    #
    # Time and memory: about 1 second and 120 MB. Environment: envs/gbdraw.yaml, which holds
    # gbdraw; grep, sed, awk and the basic file commands (mv, dirname, tee) come from the
    # computer.
    rule draw_mitochondrion_map:
        input:
            genbank = MITO_GENBANK,
            colours = MITO_MAP_COLOURS,
            names = MITO_MAP_NAMES,
        output:
            MITO_MAP,
        conda:
            "../../envs/gbdraw.yaml"
        log:
            LOGS + "/draw_mitochondrion_map_{sample}.log"
        shell:
            """
            set -euo pipefail
            : > {log}

            # gbdraw refuses a path in which a file or folder has a name that Windows reserves,
            # such as a sample called CON or a folder with a colon. So it works in the
            # sample's folder and writes mito_map.svg there, which gets the sample's name at
            # the end. (The other paths of this rule all start at the root folder, so they
            # hold here too.)
            cd "$(dirname {output:q})"

            # The options that a circle and rows have in common. The comments between them
            # say what each is for.
            options=(
                # gbdraw adds .svg to the name of the output itself. --overwrite replaces what
                # an interrupted run may have left, and it is needed on file systems without
                # hard links, which some clusters use
                --gbk {input.genbank:q} --output mito_map --overwrite
                --table {input.colours:q} --qualifier_priority {input.names:q}
                # genes that overlap by more than 10 bases, such as an ORF and the gene whose
                # intron holds it, beside each other instead of one on top of the other
                --resolve_overlaps --feature_overlap_tolerance_bp 10
                # no outlines, which would hide the colour of tRNA genes and of short exons
                --block_stroke_width 0
                --label_font_size 12
            )

            # The GenBank file has one LOCUS line per contig, which also says whether the
            # contig is a closed circle. grep -c counts these lines; it ends with an error
            # when there are none, which "|| true" passes over.
            contigs=$(grep -c '^LOCUS ' {input.genbank:q} || true)
            circles=$(grep -c '^LOCUS .* DNA  *circular ' {input.genbank:q} || true)

            # no_map says why there is no map; it stays empty when one is drawn. failed is what
            # it says when gbdraw stops with an error.
            no_map=""
            failed="gbdraw failed (its messages are in logs/draw_mitochondrion_map_{wildcards.sample}.log)"
            if [ "$contigs" -eq 0 ]; then
                no_map="no mitochondrial contig was set apart"
            elif grep -q 'INCOMPLETE:' {input.genbank:q}; then
                no_map="the annotation is incomplete (see the summary)"
            elif [ "$contigs" -eq 1 ] && [ "$circles" -eq 1 ]; then
                # One closed circle.
                # --separate_strands with --track_type middle puts the genes of the + strand
                # outside the circle and those of the - strand inside it. The three slots are,
                # from outside to inside, the genes, the scale and the GC content. The gap of
                # 40 pixels keeps the peaks of the GC content off the numbers of the scale.
                gbdraw circular "${{options[@]}}" \
                    --separate_strands --track_type middle \
                    --labels out --label_placement radial \
                    --circular_track_slot features:features \
                    --circular_track_slot ticks:ticks \
                    --circular_track_slot gc_content:dinucleotide_content@outer_gap_px=40 \
                    >> {log} 2>&1 || no_map="$failed"
            else
                # Rows. A long contig goes on in the next row (--wrap_length). All genes stand
                # above the line of their contig (--track_layout), and the scale has numbers
                # also when no contig needs a second row (--scale_style). --separate_strands is
                # left out: with it, gbdraw 0.14.5 can draw a gene of one strand on top of a
                # gene of the other. The point of a gene shows its strand. The title is the
                # species, as the GenBank file gives it, and the sample.
                species=$(awk '$1 == "ORGANISM" {{sub(/ *ORGANISM */, ""); print; exit}}' {input.genbank:q})
                gbdraw linear "${{options[@]}}" \
                    --plot_title "$species {wildcards.sample}, mitochondrion" \
                    --plot_title_position top --plot_title_font_size 22 \
                    --definition_font_size 14 --show_labels all --feature_height 24 \
                    --track_layout above --wrap_length auto --scale_style ruler --legend bottom \
                    >> {log} 2>&1 || no_map="$failed"
            fi

            if [ -z "$no_map" ]; then
                mv mito_map.svg {output:q}
            else
                message="{wildcards.sample}: no map of the mitochondrial genome, because $no_map."
                echo "<svg xmlns='http://www.w3.org/2000/svg' width='1600' height='80'><text x='20' y='45'>$message</text></svg>" > {output:q}
                if [ "$contigs" -eq 0 ]; then
                    echo "$message" >> {log}
                else
                    echo "[FunFlux] WARNING draw_mitochondrion_map $message" | tee -a {log} >&2
                fi
            fi

            # A white sheet under the drawing: gbdraw leaves the background empty, and black
            # letters cannot be read in a dark window. (& stands for the <svg ...> tag that
            # was found: the sheet goes right after it.)
            sed -i 's|<svg [^>]*>|&<rect width="100%" height="100%" fill="white"/>|' {output:q}
            """

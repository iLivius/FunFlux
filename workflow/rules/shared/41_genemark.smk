# FunFlux v2.2.0 — GeneMark-ES licence check (rules/shared/41_genemark.smk)
#
# GeneMark-ES is an optional gene finder that funannotate can use during gene prediction. It is
# licensed per user: the licence is a key file, ~/.gm_key, that EXPIRES (GeneMark's download
# page says the licence is valid for one year from the date of download). The trouble is WHEN
# the expiry shows. gmes_petap.pl, the program funannotate calls, only checks that the key file
# EXISTS; the key itself is checked later, by gmhmme3, GeneMark's compiled gene finder, when
# funannotate predict finally reaches the GeneMark step, which is well into the
# prediction. The message is "Your license period has ended", and the whole prediction has been
# wasted by then. A key that worked a few months earlier can be dead by the next
# run, so the date of the key file does not tell when the key expires.
#
# This module adds one small rule that makes the failure appear within a minute instead. It first
# asks gmhmme3 to check the key (about a second). It then runs GeneMark-ES, with the same options
# funannotate uses, on a 200 kb slice of the sample's own genome (GeneMark-ES finishes such a
# slice in about a minute when the licence is valid). It stops the run with a clear message if
# the licence or the installation is broken. funannotate_prediction takes the result as an input,
# so the gene prediction, and everything after it, cannot start before this check has passed.
#
# Where it sits: in the annotation stage, between repeat masking and gene prediction, once per
# sample ("{sample}" in the file names is a Snakemake wildcard: the rule runs once for every
# sample, with the sample name filled in).
#
#   contigs_mask.fasta (CONTIGS_MASK, from repeat_masking) -> genemark_check
#       -> 04.annotation/{sample}/genemark_check.txt (GENEMARK_CHECK) -> funannotate_prediction
#
# Only defined when GeneMark is switched on (GENEMARK_ENABLED in 00_common.smk, which is true when
# directories.genemark_dir is set and parameters.genemark.mode is not off; 00_common.smk also
# checks then, before any job starts, that gmes_petap.pl and ~/.gm_key exist). With GeneMark off
# the rule does not exist, and funannotate_prediction waits for nothing. That input of
# funannotate_prediction comes from genemark_gate in 00_common.smk, a function Snakemake calls for
# each job; with GeneMark off it returns an empty list.
#
# On a cluster, 00_common.smk looks for the key only on the computer where you start Snakemake, and
# this rule is the first step that needs it on a compute node. A node that does not see your home
# folder stops the rule with GeneMark's own message, License key ".gm_key" not found.
#
# Names used here, all defined in 00_common.smk: GENEMARK_ENABLED, CONTIGS_MASK, GENEMARK_CHECK,
# GENEMARKDIR (directories.genemark_dir), GENEMARK_KEY (the path of ~/.gm_key, used only in the
# messages) and LOGS.
#
# conda: the path is written relative to THIS file (workflow/rules/shared/), so
# "../../envs/funannotate.yaml" lands on workflow/envs/funannotate.yaml.


if GENEMARK_ENABLED:

    # ── genemark_check — does GeneMark-ES accept its licence key, and does it start? ──
    # Takes in:    CONTIGS_MASK from rule repeat_masking: the repeat-masked genome that funannotate
    #              predict will receive.
    # Does:        two tests, one after the other, inside a temporary folder that is deleted when
    #              the job ends. The job works inside that folder, because GeneMark writes its
    #              working files into the current folder.
    #              1. The key test (about a second): runs "gmhmme3 -v" from the GeneMark folder.
    #                 gmhmme3 is the only GeneMark program that checks the licence key, and it
    #                 does so as it starts, before it reads any input. -v only asks for more
    #                 messages ("verbose"), and the command names no sequence file, so with a
    #                 valid key gmhmme3 then stops at once with its usual complaint,
    #                   gmhmme3 : error, sequence file's name is not provided
    #                 That "error" is expected: it means that the key passed. gmhmme3 ends with
    #                 exit status 1 with a valid key and without one alike, so only its text is
    #                 read, never its exit status.
    #              2. The test run (about a minute): copies the first 200,000 bytes of the genome
    #                 (usually the start of scaffold_1, the longest contig) and starts
    #                 gmes_petap.pl on them exactly the way funannotate predict does (see "Which
    #                 Perl" below), on one core, with the options funannotate predict gives
    #                 GeneMark at funannotate's default settings, which FunFlux does not change:
    #                   --ES              GeneMark's self-training mode: it learns the gene model
    #                                     from the sequence itself
    #                   --fungus          adds the model of intron branch points, meant for fungi
    #                   --max_intron 3000 the longest intron allowed, in bases
    #                   --soft_mask 2000  lowercase letters are repeats; lowercase stretches longer
    #                                     than 2000 bases are left out of the gene search
    #                 This run catches what the key test cannot: a Perl, or a Perl module, that
    #                 GeneMark's scripts need and do not find.
    #              The output of both tests (standard output and standard error together) is read
    #              the same way, by the shell function check_genemark_output. These texts are
    #              failures: the rule stops with a [FunFlux] ERROR message, on the screen and in
    #              the log, that says what to do (the texts are explained under "What the texts
    #              mean" below):
    #                * GeneMark's own licence messages: "License key", "license period has ended";
    #                * the operating system's messages for a security key: "Key has",
    #                  "Key was rejected", "Required key";
    #                * signs that GeneMark could not start: "can't locate" (Perl's message for a
    #                  missing module), "bad interpreter" (the system's message for a Perl,
    #                  named in a script's first line, that does not exist), "command not found",
    #                  "no such file".
    #              One text is only a warning: "remaining in the license period" in the key test
    #              means that the key still works but nears its end. The rule then prints a
    #              [FunFlux] WARNING line, on the screen and in the log, and goes on.
    #              Any other problem on the slice (for example, too little sequence to train on in
    #              a very small genome) is NOT a licence problem and is only noted in the log:
    #              the real run decides whether the genome suits GeneMark.
    #              The log holds, for each test, the exit status, the whole output and the outcome.
    # Produces:    GENEMARK_CHECK, a small text file with the date (UTC) and the outcome of the two
    #              tests. Its only job is to exist: it is the proof funannotate_prediction waits for.
    # Consumed by: funannotate_prediction, through genemark_gate in 00_common.smk.
    #
    # What the texts mean. GeneMark's compiled programs (gmhmme3, probuild, Gibbs3) are
    # "statically linked": each one carries its own copy of the C library, the standard toolbox
    # that compiled Linux programs are built on, and with it that library's standard error
    # messages. So two kinds of key texts can appear in the output:
    #   * GeneMark's own licence messages, which only gmhmme3 prints:
    #       License key ".gm_key" not found.          no key file in the home folder
    #       License key "<file>" has been altered.     a damaged key file
    #       Your license period has ended. ...         an expired key
    #       ... remaining in the license period.       a key close to its end (only a warning)
    #   * The operating system's messages for a security key, from the C library's list:
    #       Required key not available, Key has expired, Key has been revoked,
    #       Key was rejected by service.
    #     GeneMark's licence check never prints these; probuild and Gibbs3 hold no licence check
    #     at all. A program prints one only when the system has refused it a file or a service
    #     for want of a valid key, for example after the login ticket that opens a network drive
    #     has expired, or for an encrypted folder that is locked. GeneMark-ES cannot run then
    #     either, so they stop the run too, with a message that says where they come from.
    # The key texts are matched exactly as the programs write them, capitals included (the Perl
    # and missing-program texts in any case). The check looks for these phrases only, not for
    # the bare word "license", which also occurs in "remaining in the license period": that line
    # must not stop a run whose key still works.
    #
    # The Conda environment is funannotate's, the environment funannotate predict runs GeneMark
    # in. PATH is cut down to that environment plus the system tools for the same reason as in
    # funannotate_prediction: so that no GeneMark installation that happens to sit elsewhere on
    # the PATH is picked up by accident. This rule calls gmhmme3 and gmes_petap.pl by their full
    # paths, and gmes_petap.pl finds GeneMark's other programs in its own folder. GENEMARK_PATH is
    # therefore not set here: it is the variable funannotate predict reads to find GeneMark
    # (funannotate_prediction sets it), and no file of the GeneMark-ES folder reads it.
    #
    # Which Perl. funannotate predict runs gmes_petap.pl as a program, not as `perl
    # gmes_petap.pl`, so the first line of the script (the "#!" line) chooses the Perl. GeneMark
    # ships its scripts with "#!/usr/bin/perl", the computer's own Perl, which often lacks the
    # modules GeneMark needs (YAML, Hash::Merge, MCE, Parallel::ForkManager, ...); funannotate
    # predict then stops late, at the GeneMark step, with "Can't locate ... in @INC". This check
    # starts the script the same way, so the same Perl answers and the same failure shows
    # within a minute. The fix, which the message names, is GeneMark's own script
    # change_path_in_perl_scripts.pl: run once in the GeneMark folder as
    #   perl change_path_in_perl_scripts.pl "/usr/bin/env perl"
    # it makes every GeneMark script start with "#!/usr/bin/env perl", which picks the first
    # Perl on the PATH: in FunFlux, the Perl of the funannotate environment, which holds those
    # modules. Installing the modules into the computer's Perl works too.
    #
    # v1 had no such check (new in v2).
    rule genemark_check:
        input:
            contigs = CONTIGS_MASK,
        output:
            check = GENEMARK_CHECK,
        params:
            genemark_dir = GENEMARKDIR,
            key_file = GENEMARK_KEY,
        conda:
            "../../envs/funannotate.yaml"
        log:
            LOGS + "/genemark_check_{sample}.log"
        shell:
            """
            work_dir=$(mktemp -d)
            trap 'rm -rf "$work_dir"' EXIT
            cd "$work_dir"

            export PATH="$CONDA_PREFIX/bin:/usr/bin:/bin"

            # check_genemark_output reads the output of one test, the file named as its one
            # argument ($1), and stops the job with a [FunFlux] ERROR line, on the screen and in
            # the log, when the output shows a problem that would stop GeneMark-ES in the gene
            # prediction too. Both tests below call it, so their outputs are read the same way.
            # (A shell function is a named group of commands, and its "exit 1" ends the whole
            # job. The doubled braces are Snakemake's way of writing single braces in a shell
            # command.) The two key messages quote the line GeneMark printed: grep -m 1 prints
            # the first matching line only, and sed removes a full stop at its end, because the
            # message adds its own.
            check_genemark_output() {{
                # GeneMark's own licence messages: no key, a damaged key or an expired key.
                if grep -qE "License key|license period has ended" "$1"; then
                    genemark_line=$(grep -m 1 -E "License key|license period has ended" "$1" | sed 's/[.]$//')
                    echo "[FunFlux] ERROR genemark_check {wildcards.sample}: GeneMark-ES refused to run because of its licence key ({params.key_file}): '$genemark_line'. The key is missing, damaged or expired (a key is valid for one year from its download), and gene prediction cannot use GeneMark-ES without a valid one. Download a new key from the GeneMark site and copy it to {params.key_file} (gunzip gm_key.gz, then cp gm_key ~/.gm_key), then run the same command again; or set parameters.genemark.mode: off. See {log}." | tee -a {log} >&2
                    exit 1
                fi
                # The operating system's messages for a security key (see "What the texts mean"
                # above the rule).
                if grep -qE "Key has|Key was rejected|Required key" "$1"; then
                    genemark_line=$(grep -m 1 -E "Key has|Key was rejected|Required key" "$1" | sed 's/[.]$//')
                    echo "[FunFlux] ERROR genemark_check {wildcards.sample}: GeneMark-ES stopped with the message '$genemark_line'. This is the operating system's message for a security key that is missing, expired, revoked or rejected, not GeneMark's licence check: the system refused GeneMark-ES a file or a service, for example because the login ticket of a network drive has expired or an encrypted folder is locked. Gene prediction would stop the same way. Renew that access (log in again, or ask the administrators of the computer), then run the same command again; or set parameters.genemark.mode: off. See {log}." | tee -a {log} >&2
                    exit 1
                fi
                # A Perl that is missing or lacks a module (see "Which Perl" above the rule).
                if grep -qiE "can't locate|bad interpreter" "$1"; then
                    echo "[FunFlux] ERROR genemark_check {wildcards.sample}: GeneMark-ES could not start from {params.genemark_dir}: the Perl named in the first line of gmes_petap.pl (GeneMark ships it as /usr/bin/perl, the computer's own) is missing or lacks a Perl module GeneMark needs. funannotate starts GeneMark the same way, so its gene prediction would fail too. Fix it once, in that folder: perl change_path_in_perl_scripts.pl '/usr/bin/env perl' (GeneMark's scripts then use the Perl of FunFlux's funannotate environment, which has the modules), or install the missing modules into that Perl, or set parameters.genemark.mode: off. See {log}." | tee -a {log} >&2
                    exit 1
                fi
                # A program or a file that is missing, gmhmme3 itself among them.
                if grep -qiE "command not found|no such file" "$1"; then
                    echo "[FunFlux] ERROR genemark_check {wildcards.sample}: GeneMark-ES could not start from {params.genemark_dir} (a program or a file is missing). See {log}." | tee -a {log} >&2
                    exit 1
                fi
            }}

            # Test 1: the licence key, with gmhmme3 -v (about a second). "|| key_test_status=$?"
            # keeps gmhmme3's exit status for the log instead of letting it stop the job: the
            # status is 1 even with a valid key.
            key_test_status=0
            "{params.genemark_dir}/gmhmme3" -v > key_test_output.txt 2>&1 || key_test_status=$?

            echo "Licence key test (gmhmme3 -v), exit status $key_test_status. Output follows." > {log}
            cat key_test_output.txt >> {log}
            check_genemark_output key_test_output.txt

            # No failure was found. gmhmme3's usual answer means that the key passed. Without it,
            # the key test proves nothing either way (a newer GeneMark may word its answer
            # differently), so the log says so, and the test run on the slice decides.
            if grep -qF "sequence file's name is not provided" key_test_output.txt; then
                key_outcome="Licence key: accepted by gmhmme3."
            else
                key_outcome="Licence key: gmhmme3 -v did not give its usual answer (see the log), so only the test run on the slice checked GeneMark-ES."
            fi
            # A key close to the end of its licence period still works: a WARNING, and the run
            # goes on. The WARNING quotes GeneMark's line, which says how much time is left
            # (without its final full stop, as in check_genemark_output).
            if grep -qF "remaining in the license period" key_test_output.txt; then
                remaining_line=$(grep -m 1 -F "remaining in the license period" key_test_output.txt | sed 's/[.]$//')
                echo "[FunFlux] WARNING genemark_check {wildcards.sample}: GeneMark-ES accepted its licence key ({params.key_file}) but says '$remaining_line'. The run goes on. Download a new key from the GeneMark site before the licence period ends: an expired key stops the run at this check. See {log}." | tee -a {log} >&2
                key_outcome="$key_outcome GeneMark-ES says: $remaining_line."
            fi
            echo "$key_outcome" >> {log}

            # Test 2: GeneMark-ES on the first 200,000 bytes of the masked genome (about a
            # minute). The exit status is read below instead of being allowed to stop the rule at
            # once, because a failure for a harmless reason (a slice too small to train on) must
            # not stop the run.
            head -c 200000 {input.contigs} > test_slice.fasta
            slice_status=0
            "{params.genemark_dir}/gmes_petap.pl" \
                --ES \
                --fungus \
                --max_intron 3000 \
                --soft_mask 2000 \
                --cores 1 \
                --sequence test_slice.fasta > gmes_output.txt 2>&1 || slice_status=$?

            echo "GeneMark-ES test run on a 200 kb slice, exit status $slice_status. Output follows." >> {log}
            cat gmes_output.txt >> {log}
            check_genemark_output gmes_output.txt

            if [ "$slice_status" -eq 0 ]; then
                slice_outcome="GeneMark-ES ran on the test slice."
            else
                slice_outcome="GeneMark-ES stopped on the test slice (exit status $slice_status) but not because of its licence or installation; the real run will show whether the genome suits it."
            fi
            echo "$slice_outcome" | tee -a {log}
            {{ date -u +"%Y-%m-%dT%H:%M:%SZ"; echo "$key_outcome"; echo "$slice_outcome"; }} > {output.check}
            """

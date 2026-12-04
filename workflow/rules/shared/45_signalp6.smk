# FunFlux v2.1.0 — SignalP 6: which of the predicted proteins are secreted? (optional)
# (rules/shared/45_signalp6.smk)
#
# Many proteins that matter for how a fungus lives — digestive enzymes, toxins, effectors
# that a pathogen delivers to its host, cell-wall proteins — are secreted: they start with a
# short stretch, the signal peptide, that sends them into the secretory pathway, the route
# that secreted proteins take out of the cell. SignalP 6 recognises signal peptides in
# protein sequences. funannotate annotate uses its result to build the secretome, the list
# of secreted proteins of the genome (annotations.secretome.txt).
#
# SignalP 6 is licensed software of the Technical University of Denmark (DTU): the official
# archive is handed out after the licence terms have been accepted on DTU's website. So the
# workflow never downloads it and contains no DTU address. A licensed user downloads the
# archive by hand and names it in files.signalp6_archive; the workflow installs exactly that
# archive into the output folder (00.resources/signalp6/), and nowhere else.
#
# Everything in this file is defined only when SignalP 6 is switched on
# (parameters.signalp6.mode is fast, slow or slow-sequential; SIGNALP6_ENABLED in 00_common.smk).
# With the mode off (the default) this file defines no rule at all, and funannotate_annotation
# waits for no SignalP result. The three modes, as SignalP's own README describes them:
#   fast             a smaller model that comes close to the full one, with a fraction of the
#                    memory and time
#   slow             the full model, run in parallel; needs more than 14 GB of RAM
#   slow-sequential  the full model, run one part after another: the memory of fast, but
#                    6 times slower
#
# Where it sits, and the chain. SignalP 6 comes after gene prediction and before the final
# annotation; it runs side by side with InterProScan, eggNOG and antiSMASH (40_annotation.smk).
#
#   install_signalp6    : once per output folder. Installs the archive you supplied into
#                         00.resources/signalp6/package (SIGNALP6_PACKAGE_DIR) and writes
#                         SIGNALP6_MANIFEST (installation.json), the record that says "installed".
#   signalp6_annotation : once per sample. Runs SignalP 6 from that folder on the proteins that
#                         funannotate_prediction predicted, and writes SIGNALP6_RESULTS.
#                         funannotate_annotation then hands that table to funannotate annotate.
#
# Names used here, all defined once in 00_common.smk: SIGNALP6_ENABLED, SIGNALP6_ARCHIVE,
# SIGNALP6_ARCHIVE_SHA256, SIGNALP6_MODE, SIGNALP6_TORCH_NUM_THREADS, SIGNALP6_BATCH_SIZE,
# SIGNALP6_MANIFEST, SIGNALP6_PACKAGE_DIR, SIGNALP6_RESULTS, SIGNALP6_INSTALL_SCRIPT,
# FUNANNOTATE_DIR, funannotate_proteins, LOGS and BENCHMARKS.
#
# Where SignalP 6 lives: in the output folder only. 00.resources/signalp6/package holds
# SignalP's Python package, which is written in plain Python (nothing to compile), and the
# model weights. Both rules load SignalP from there by naming that folder in PYTHONPATH, the
# environment variable that lists extra folders for Python to load packages from. Nothing is
# installed into a conda environment: every output folder run with the same --conda-prefix
# shares the environment, so an installation into it could collide with another run
# installing at the same time, or replace files under a run that is using SignalP at that
# moment. Each output folder therefore installs its own copy (1.6 GB with the fast model),
# and a conda environment that Snakemake builds again does not take SignalP with it.
#
# conda: the path is written relative to THIS file (workflow/rules/shared/), so
# "../../envs/signalp6.yaml" lands on workflow/envs/signalp6.yaml. Both rules use that one
# environment. It holds the Python packages SignalP 6 needs (PyTorch, NumPy, ...) but not
# SignalP itself, which stays in the output folder (above).

if SIGNALP6_ENABLED:

    # ── install_signalp6 — install SignalP 6 from the archive you supplied ──
    # Takes in:    nothing from other rules; the official DTU archive, files.signalp6_archive
    #              (SIGNALP6_ARCHIVE; an absolute path, checked when Snakemake reads the workflow).
    #              The settings are the mode (SIGNALP6_MODE: fast, slow or slow-sequential, which
    #              decides which model the archive must contain), optionally the checksum you
    #              expect (parameters.signalp6.archive_sha256), and the folder to install into,
    #              00.resources/signalp6/package (SIGNALP6_PACKAGE_DIR).
    # Does:        runs scripts/45_signalp6/install_signalp6.py. In order, the script:
    #                * computes the SHA-256 checksum of the archive, and stops if you gave one
    #                  and it does not match;
    #                * unpacks the archive into a temporary folder inside 00.resources/signalp6/
    #                  (removed at the end), refusing any member that could write outside it
    #                  (absolute or ".." paths, links);
    #                * checks that the archive holds the model for the chosen mode;
    #                * moves the unpacked package, which holds SignalP's Python package and the
    #                  large model weights, to 00.resources/signalp6/package, replacing an
    #                  earlier copy. That is the whole installation: pip is not used, and
    #                  nothing goes into the conda environment;
    #                * with that folder in PYTHONPATH, as signalp6_annotation will run it, asks
    #                  Python which signalp module it loads, writes the path to the log as
    #                  proof and stops unless it is the folder's own signalp/__init__.py; reads
    #                  the SignalP version (kept for the manifest, not printed); and runs
    #                  SignalP's --help once;
    #                * writes the manifest, first under a temporary name and then renamed, so a
    #                  failed job never leaves half a manifest behind.
    #              matplotlib's cache goes to 00.resources/signalp6/.matplotlib, not to your home
    #              folder. "script:" means that Snakemake runs the Python file itself and gives it
    #              an object called snakemake that holds this rule's input, output and params.
    # Produces:    SIGNALP6_MANIFEST (00.resources/signalp6/installation.json): the archive's name
    #              and checksum, the SignalP version, the mode, where the package and the model
    #              folder are (written relative to the manifest, so the output folder can be
    #              moved), and conda_prefix, the conda environment whose Python and PyTorch the
    #              check above used (for diagnosis only: SignalP is not installed there). The
    #              package folder itself is not declared as an output; the manifest stands for
    #              it, and is written only once the package is in place and has passed the check.
    # Consumed by: signalp6_annotation, which loads SignalP from SIGNALP6_PACKAGE_DIR and reads
    #              the model folder from the manifest.
    #
    # The log. Snakemake does not copy the output of a `script:` rule into its log file, so the
    # script does it itself: everything it prints, including the path of the signalp module
    # Python loaded and SignalP's --help text, goes to the screen and to this log.
    rule install_signalp6:
        input:
            archive = SIGNALP6_ARCHIVE,
        output:
            manifest = SIGNALP6_MANIFEST,
        params:
            mode = SIGNALP6_MODE,
            archive_sha256 = SIGNALP6_ARCHIVE_SHA256,
            package_dir = SIGNALP6_PACKAGE_DIR,
        conda:
            "../../envs/signalp6.yaml"
        log:
            LOGS + "/install_signalp6.log"
        script:
            SIGNALP6_INSTALL_SCRIPT


    # ── signalp6_annotation — predict the secreted proteins ──
    # Takes in:    FUNANNOTATE_DIR from rule funannotate_prediction, listed so that this rule waits
    #              for the prediction. The proteins are this file inside that folder:
    #                predict_results/<Genus_species>_<sample>.proteins.fa
    #              (found through funannotate_proteins in 00_common.smk, a function that Snakemake
    #              calls for each job). Also SIGNALP6_MANIFEST from rule install_signalp6, which
    #              says that SignalP 6 is installed and where its model is, and the folder that rule
    #              installed SignalP into (SIGNALP6_PACKAGE_DIR, handed over as params.package_dir).
    # Does:        in this order (the log is emptied first, and every check that fails writes its
    #              reason to the log and stops the job):
    #                0. makes a scratch folder next to the result folder, removed again if anything
    #                   goes wrong, and keeps matplotlib's cache inside it, so that nothing is
    #                   written into your home folder. It comes first because step 1 already
    #                   loads SignalP, and SignalP loads matplotlib, the plotting library;
    #                1. checks the SignalP 6 installation in this output folder: the package
    #                   folder holds SignalP's Python package, the manifest can be read, the
    #                   model folder it names exists, and Python can load SignalP with the
    #                   package folder in PYTHONPATH. A missing or incomplete installation stops
    #                   the job at once with a message that names the manifest file to delete.
    #                   The path of the signalp module Python loaded goes to the log as proof,
    #                   and must be the one in the package folder (see the notes below);
    #                2. checks that funannotate produced a protein file that is not empty;
    #                3. writes a copy of the proteins whose FASTA headers hold only the first word,
    #                   the transcript ID. funannotate writes, for example, ">SAMPLE1_000001-T1
    #                   SAMPLE1_000001": the transcript ID, a space, then the gene ID. SignalP copies
    #                   the whole header into the first column of its table, and funannotate takes
    #                   that column, as it is, for the transcript ID, so the column must hold the
    #                   ID alone. The copy is refused if an ID is empty or occurs twice (SignalP
    #                   would quietly rename a repeated ID by adding _2, _3, ...);
    #                4. runs SignalP 6 on that copy, from the package folder. SignalP's own
    #                   command, signalp6, is a short Python script that loads the signalp
    #                   package and calls its predict() function. No such command is installed
    #                   here, so Python is started with those two steps,
    #                   python -c 'import signalp; signalp.predict()', followed by the options:
    #                     --organism eukarya     only the standard signal peptides of eukaryotes
    #                                            (type Sec/SPI)
    #                     --format none          only the summary files: no file and no plot per
    #                                            protein, which would slow a large job down
    #                     --mode                 fast, slow or slow-sequential, as configured
    #                     --torch_num_threads    the job's threads, for PyTorch (the neural-network
    #                                            library SignalP is written with)
    #                     --bsize                parameters.signalp6.batch_size, the number of
    #                                            proteins the model takes at a time (10 by default)
    #                     --model_dir            the model folder from step 1;
    #                5. checks the result: not empty; holding a line that starts with
    #                   "# SignalP-6" (funannotate reads that line to tell the SignalP version, and
    #                   without it would read the table as an old SignalP 4 one); and at least one
    #                   protein row, every row with at least five tab-separated columns (what
    #                   funannotate reads);
    #                6. only then replaces the result folder by the scratch folder, so that a failed
    #                   or interrupted run cannot leave half a result that looks finished. Before
    #                   that, it gives the scratch folder the usual permissions of a new folder:
    #                   mktemp -d makes it readable by its owner alone, and the group could not
    #                   open the results on shared storage.
    # Produces:    SIGNALP6_RESULTS (prediction_results.txt), in the signalp6 folder of the sample
    #              (04.annotation/{sample}/signalp6/; {sample} is the Snakemake wildcard: the rule
    #              runs once per sample). The folder also holds SignalP's other summary files
    #              (output.gff3, region_output.gff3, processed_entries.fasta, output.json), the
    #              ID-only protein copy and the matplotlib cache.
    # Consumed by: funannotate_annotation, which passes it to funannotate annotate (--signalp).
    #
    # Notes:
    #   * Which SignalP Python loads. PYTHONPATH lists extra folders for Python to load packages
    #     from. Python searches them after the folder it was started in (here the one FunFlux was
    #     started from) and before the conda environment's own packages. Steps 1 and 4 set
    #     PYTHONPATH to the package folder alone, for those Python commands only (a PYTHONPATH
    #     from your shell is replaced, not extended). So a SignalP that FunFlux 2.0.0 or 2.1.0
    #     installed into the conda environment with pip cannot be loaded instead of the copy in
    #     this output folder. Only a folder or file named signalp in the folder FunFlux was
    #     started from would come first; step 1 then stops the job with a message that says so.
    #   * threads: the number of PyTorch threads, SIGNALP6_TORCH_NUM_THREADS, from
    #     parameters.signalp6.torch_num_threads (8 by default). 00_common.smk lowers it to
    #     resources.threads when it is higher, and Snakemake cuts it down to --cores if that is
    #     smaller.
    #   * --write_procs is not passed. It is the number of processes that write the files per
    #     protein, and SignalP 6 reads it only when it writes such files, which --format none
    #     switches off.
    rule signalp6_annotation:
        input:
            funannotate_dir = FUNANNOTATE_DIR,
            installation = SIGNALP6_MANIFEST,
        output:
            signalp_results = SIGNALP6_RESULTS,
        params:
            protein_file = funannotate_proteins,
            package_dir = SIGNALP6_PACKAGE_DIR,
            mode = SIGNALP6_MODE,
            batch_size = SIGNALP6_BATCH_SIZE,
        threads: SIGNALP6_TORCH_NUM_THREADS
        # Asked of a cluster scheduler: memory and a time limit (00_common.smk, section 4).
        resources:
            mem_mb = HEAVY_MEM_MB,
            runtime = LONG_RUNTIME_MINUTES,
        conda:
            "../../envs/signalp6.yaml"
        log:
            LOGS + "/signalp6_annotation_{sample}.log"
        # Snakemake records the job's time and peak memory here (00_common.smk, section 5).
        benchmark:
            BENCHMARKS + "/signalp6_annotation_{sample}.tsv"
        shell:
            """
            set -euo pipefail

            : > "{log}"

            # Step 0: the scratch folder, removed again when the job ends unless step 6 has
            # turned it into the result folder (trap: run this command when the shell exits),
            # with matplotlib's cache in it. matplotlib keeps that cache in your home folder
            # unless MPLCONFIGDIR names another place, and step 1 already loads SignalP, which
            # loads matplotlib.
            output_dir=$(dirname "{output.signalp_results}")
            output_dir=$(readlink -m "$output_dir")
            parent_dir=$(dirname "$output_dir")
            mkdir -p "$parent_dir"
            temporary_dir=$(mktemp -d "$parent_dir/.signalp6-{wildcards.sample}.XXXXXX")
            trap 'rm -rf -- "$temporary_dir"' EXIT
            export MPLCONFIGDIR="$temporary_dir/.matplotlib"
            mkdir -p "$MPLCONFIGDIR"

            # Step 1: check the SignalP 6 installation in this output folder (see
            # install_signalp6), and stop at the first problem: the package folder must hold
            # SignalP's Python package (its folder signalp); the manifest must be readable (it
            # stores the model folder relative to itself, and Python turns that into an absolute
            # path); the model folder must exist; and Python must be able to load SignalP from
            # the package folder. PYTHONPATH="$package_dir" in front of a command sets
            # PYTHONPATH for that command only (the notes above say why that makes Python load
            # this copy). Every one of these problems has the same fix, so they share one
            # message.
            package_dir=$(readlink -m "{params.package_dir}")
            installation=$(readlink -f "{input.installation}")
            problem=""
            # The two lines `elif ! <name>=$(...)` below each do two things at once: they run
            # the Python command and keep what it prints in the variable (model_dir,
            # signalp_module), and they count as true when that command fails, because an
            # assignment ends with the exit status of the command inside $(...) and ! turns it
            # around. The first Python command opens the manifest, reads its model_dir entry and
            # makes it an absolute path, starting from the manifest's folder; the second loads
            # SignalP and prints the path of the file it was loaded from.
            if [ ! -f "$package_dir/signalp/__init__.py" ]; then
                problem="$package_dir holds no SignalP package"
            elif ! model_dir=$(python -c 'import json, os, sys; manifest = os.path.abspath(sys.argv[1]); data = json.load(open(manifest)); print(os.path.abspath(os.path.join(os.path.dirname(manifest), data["model_dir"])))' "$installation" 2>> "{log}"); then
                problem="$installation cannot be read; the reason is in {log}"
            elif [ ! -d "$model_dir" ]; then
                problem="the model folder $model_dir is missing"
            elif ! signalp_module=$(PYTHONPATH="$package_dir" python -c 'import signalp; print(signalp.__file__)' 2>> "{log}"); then
                problem="Python could not load SignalP from $package_dir; the reason is in {log}"
            fi
            if [ -n "$problem" ]; then
                echo "[FunFlux] ERROR signalp6_annotation {wildcards.sample}: the SignalP 6 installation in this output folder is missing or incomplete ($problem). Delete the file {input.installation} and run the workflow again, so that install_signalp6 installs SignalP 6 again from your archive." | tee -a "{log}" >&2
                exit 1
            fi
            # The path of the signalp module Python loaded goes to the log as proof. It must be
            # the file signalp/__init__.py in the package folder; only a folder or file named
            # signalp in the folder FunFlux was started from could come first.
            echo "SignalP 6 is loaded from $signalp_module" >> "{log}"
            if [ "$signalp_module" != "$package_dir/signalp/__init__.py" ]; then
                echo "[FunFlux] ERROR signalp6_annotation {wildcards.sample}: Python loaded SignalP from $signalp_module instead of from $package_dir, because a folder or file named signalp in the folder FunFlux was started from ($PWD) is found first. Start FunFlux from another folder." | tee -a "{log}" >&2
                exit 1
            fi

            # Step 2: the proteins funannotate predicted, which must not be empty.
            proteins=$(readlink -f "{params.protein_file}")
            if [ ! -s "$proteins" ]; then
                echo "Funannotate did not produce the expected non-empty protein FASTA: $proteins" >> "{log}"
                exit 1
            fi

            # Step 3: funannotate writes each protein header as the transcript ID, a space and the
            # gene ID (>SAMPLE1_000001-T1 SAMPLE1_000001). SignalP copies the whole header into the
            # first column of its table, and funannotate annotate takes that column as the
            # transcript ID. So SignalP gets a copy of the proteins whose headers hold the
            # transcript ID alone, and funannotate can read SignalP's table as it is.
            signalp_proteins="$temporary_dir/proteins.for_signalp.faa"
            if ! awk '
                /^>/ {{
                    identifier = substr($0, 2)
                    sub(/[[:space:]].*$/, "", identifier)
                    if (identifier == "" || seen[identifier]++) exit 1
                    print ">" identifier
                    next
                }}
                {{ print }}
            ' "$proteins" > "$signalp_proteins"; then
                echo "Could not create a unique ID-only protein FASTA for SignalP." >> "{log}"
                exit 1
            fi
            if [ ! -s "$signalp_proteins" ]; then
                echo "The ID-only protein FASTA for SignalP is empty." >> "{log}"
                exit 1
            fi

            # Step 4: run SignalP 6 from the package folder. SignalP's own command, signalp6, does
            # just this: it loads the signalp package and calls its predict() function, which
            # reads the options below. No such command is installed here, so Python is started
            # with those two steps, and PYTHONPATH in front makes it load the copy in this output
            # folder, the one step 1 checked.
            echo "Running SignalP 6 from $package_dir on ID-normalized Funannotate proteins" >> "{log}"
            PYTHONPATH="$package_dir" python -c 'import signalp; signalp.predict()' \
                --fastafile "$signalp_proteins" \
                --organism eukarya \
                --output_dir "$temporary_dir" \
                --format none \
                --mode "{params.mode}" \
                --torch_num_threads {threads} \
                --bsize {params.batch_size} \
                --model_dir "$model_dir" >> "{log}" 2>&1

            # Step 5: check the result before it replaces anything.
            results="$temporary_dir/prediction_results.txt"
            if [ ! -s "$results" ]; then
                echo "SignalP 6 did not create a non-empty prediction_results.txt file." >> {log}
                exit 1
            fi
            if ! grep -q '^# SignalP-6' "$results"; then
                echo "SignalP output is not a SignalP 6 prediction summary." >> {log}
                exit 1
            fi
            if ! awk -F '\t' '
                /^#/ {{ next }}
                NF < 5 {{ invalid = 1; next }}
                {{ records += 1 }}
                END {{ exit(invalid || records == 0) }}
            ' "$results"; then
                echo "SignalP 6 summary is empty or does not have the columns Funannotate parses." >> {log}
                exit 1
            fi

            # Step 6: only now, with the result checked, replace the sample's signalp6 folder (it
            # holds nothing but this rule's files) by the scratch folder, so that a failed or
            # interrupted run cannot leave half a result that looks finished.
            # First the permissions. mktemp -d (step 0) made the scratch folder for its owner
            # alone (mode 700), so group members could not open the results on shared storage.
            # chmod gives it the permissions a folder made with mkdir gets, like every other
            # folder of the output: those your umask allows. umask prints the permissions a new
            # folder must NOT get, as an octal number (0022: no writing for the group and the
            # others), and 0777 & ~umask removes them from the full set (0777: read, write and
            # open for owner, group and others); printf '%o' writes the result in octal (755).
            folder_mode=$(printf '%o' $(( 0777 & ~$(umask) )))
            chmod "$folder_mode" "$temporary_dir"
            rm -rf -- "$output_dir"
            mv "$temporary_dir" "$output_dir"
            trap - EXIT
            """

"""Pre-launch checks for FunFlux: the machine, the databases and FunFlux's own rules.

Usage: preflight.py --config PATH [--json] [--databases-only]
Exit 0: all pass. Exit 1: warnings. Exit 2: failures. It only reads; it never deletes or changes anything.
Standard library and PyYAML only. The shared checks live in preflight_lib.py next to this file.

What it is for: a FunFlux run takes 6 to 12 hours per genome, and some problems show only hours into it
(an incomplete BLAST database, an InterProScan that is not there, an expired GeneMark-ES licence key).
This script looks for those problems before the run starts. FunFlux itself checks every setting of the run
config when it starts, so a dry run (snakemake -n) finds a wrong setting; that is not repeated here.

What reads it: the check-setup, get-databases and run skills, and launch.py, which refuses to start a run
while a check says FAIL.

How it works, top to bottom:
  1. main() reads the run config (the YAML file the configure skill wrote from config/config.yaml).
  2. Each check function looks at one thing the config names and returns a Check: a name, PASS, WARN or FAIL,
     a sentence on what was found, and a fix. PASS means ready. WARN means the run can start, but the user should
     know something first. FAIL means the run would stop, now or hours later.
  3. report() (in preflight_lib.py) prints all checks, or writes them as JSON, and sets the exit code.
No check opens a read file, a genome or a licence key.

The one program it starts, besides snakemake --version, is GeneMark-ES's own licence key test
(gmhmme3 -v, about a second), in an empty temporary folder that is removed again.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from preflight_lib import (
    FAIL,
    PASS,
    WARN,
    Check,
    check_command,
    check_conda_prefix,
    check_free_inodes,
    check_free_space,
    check_inputs_protected,
    check_machine_facts,
    check_memory,
    check_protected_roots,
    check_repo_root,
    check_snakemake,
    check_tmpdir,
    dotted_get,
    report,
)

WORKFLOW = "funflux"
REPO_ROOT = HERE.parent

# The oldest Snakemake FunFlux runs with (min_version in workflow/Snakefile).
MIN_SNAKEMAKE = "9.14.6"

# Memory. The manual asks for at least 32 GB for one sample at a time and 64 GB to be comfortable: hifiasm
# needs 17 GB, Tiberius about 16 GB and SPAdes about 15 GB on a 40 Mb genome. Linux reports a little less
# than the memory a computer is sold with (part is kept for the system), so both figures here are 2 GB lower.
NEED_MEMORY_GB = 30
WARN_MEMORY_GB = 62

# Space in the output folder for one sample, in GB: the largest output folder measured in each mode
# (docs/reference/output.md, "Disk use per run"), plus about 3.5 GB of temporary files while the genes
# are predicted, rounded up.
OUTPUT_GB_PER_SAMPLE = {"contigs": 15, "illumina": 17, "longread": 35, "hybrid": 42}
# What a sample that an earlier start has begun may still need, whatever its mode: gene prediction and
# annotation, the part of a run after the assembly.
STARTED_SAMPLE_GB = 12
# The antiSMASH database FunFlux downloads into an output folder when directories.antismash_db is empty.
ANTISMASH_GB = 9.4
# The funannotate database: the archive and the unpacked copy together take 8.1 GB.
FUNANNOTATE_DB_GB = 9
# Files funannotate predict writes while it predicts the genes of one sample (about 650,000 for a 43 Mb genome).
PREDICTION_FILES = 700_000

# Space in TMPDIR, in GB. FunFlux keeps its large temporary files in the output folder, so TMPDIR only
# receives small ones. Their size was not measured; this figure is a margin, not a measurement.
NEED_TMPDIR_GB = 2

# The input file names each mode reads (docs/modes/index.md). The part before the ending is the sample name.
FASTQ_ENDING = r"\.(?:fastq|fq)(?:\.gz)?$"
ILLUMINA_NAME = re.compile(r"^(?P<sample>.+)_R1" + FASTQ_ENDING)
LONGREAD_NAME = re.compile(r"^(?P<sample>.+)_(?:ont|pacbio)" + FASTQ_ENDING)
CONTIGS_NAME = re.compile(r"^(?P<sample>.+)\.(?:fasta|fa|fna)$")

# funannotate uses the sample name as the locus tag, the first part of every gene ID. GenBank accepts 3 to 12
# letters or digits, starting with a letter.
LOCUS_TAG = re.compile(r"[A-Za-z][A-Za-z0-9]{2,11}")

# The words that switch a setting off or on, as FunFlux reads them. YAML itself turns an unquoted off or on
# into False or True, which str() below turns into "False" or "True".
OFF_WORDS = {"", "off", "false", "0", "no", "none", "null"}
ON_WORDS = {"on", "true", "1", "yes"}

# The folders of a complete antiSMASH 8.0.4 database (docs/getting-started/databases.md, "antiSMASH databases").
ANTISMASH_FOLDERS = ["as-js", "clusterblast", "clustercompare", "comparippson", "knownclusterblast", "mite",
                     "nrps_pks", "pfam", "resfam", "tigrfam"]


# ------------------------------------------------------------- reading the run config
# Small helpers the checks below share. They answer what this run is going to do: its mode, its samples, and
# whether its optional steps take part. FunFlux works the same things out in workflow/rules/shared/00_common.smk;
# when a rule changes there, change it here too.

def setting(config: dict, key: str, default: str = "") -> str:
    """The value of a dotted config key as text without outer spaces; default when it is missing or empty."""
    value = dotted_get(config, key)
    if value is None or str(value).strip() == "":
        return default
    return str(value).strip()


def full_path(text: str) -> Path:
    """A path of the config as FunFlux reads it: a relative one starts at the launch folder.

    launch.py starts every run from the repository, so that is the launch folder here. FunFlux does not
    expand ~ or $HOME in the config, so neither does this function: such a path is reported as missing.
    """
    return Path(os.path.normpath(REPO_ROOT / text))


def run_mode(config: dict) -> str:
    """The mode of the run (illumina, longread, hybrid or contigs), which decides the input files and the steps."""
    return setting(config, "mode").lower()


def screen_runs(config: dict) -> bool:
    """Whether the contamination and mitochondrion screen runs, the only step that reads core_nt.

    It always runs in the read-based modes, and in contigs mode only when parameters.contigs.screen is true.
    """
    if run_mode(config) != "contigs":
        return True
    return setting(config, "parameters.contigs.screen").lower() in ON_WORDS


def genemark_runs(config: dict) -> bool:
    """Whether GeneMark-ES takes part: directories.genemark_dir is set and parameters.genemark.mode is not off."""
    mode = setting(config, "parameters.genemark.mode", default="auto").lower()
    return bool(setting(config, "directories.genemark_dir")) and mode not in OFF_WORDS


def names_in(folder_text: str, pattern: re.Pattern) -> set[str]:
    """The sample names of the files in an input folder whose names fit the pattern. No file is opened.

    folder_text is the value of an input.*_dir key, and pattern one of the three name patterns above. For example,
    a folder with BC01_R1.fastq.gz and BC01_R2.fastq.gz gives {"BC01"} with the Illumina pattern, which looks at
    the R1 files only. An empty value or a missing folder gives no sample; sample_checks() then reports it.
    """
    if not folder_text:
        return set()
    folder = full_path(folder_text)
    if not folder.is_dir():
        return set()
    samples = set()
    for entry in folder.iterdir():
        match = pattern.match(entry.name)
        if match:
            samples.add(match.group("sample"))
    return samples


def find_samples(config: dict) -> set[str]:
    """The samples of this run, worked out from the input file names as FunFlux does it.

    Used twice: output_checks() needs their number for the disk space, sample_checks() looks at their names.
    """
    mode = run_mode(config)
    illumina = names_in(setting(config, "input.illumina_dir"), ILLUMINA_NAME)
    longread = names_in(setting(config, "input.longread_dir"), LONGREAD_NAME)
    contigs = names_in(setting(config, "input.contigs_dir"), CONTIGS_NAME)
    if mode == "illumina":
        return illumina
    if mode == "longread":
        return longread
    if mode == "hybrid":  # every sample needs both kinds of reads; FunFlux stops when one is missing
        return illumina | longread
    if mode == "contigs":
        return contigs
    return set()


# ------------------------------------------------------------------- the databases
# One function per database or licensed archive. They look for the files each tool opens first, by name; the files
# themselves are not read, except two small text files that list what a database holds. The order is the one in
# which docs/getting-started/databases.md describes them. database_checks() at the end puts them together.

def folder_check(name: str, key: str, config: dict, needed: list[str], fix: str) -> Check:
    """One database folder: the config names it, it exists, and it holds every needed file or folder.

    name    what the report calls the database
    key     the config key that names the folder, such as directories.eggnog_db
    needed  the files and folders the tool cannot do without
    fix     what to tell the user when something is missing
    A PASS here says only that the names are there. A file that was cut short is not noticed.
    """
    text = setting(config, key)
    if not text:
        return Check(name, FAIL, f"the config has no value for {key}", fix=fix)
    folder = full_path(text)
    if not folder.is_dir():
        return Check(name, FAIL, f"{key}: {folder} does not exist", fix=fix)
    missing = [entry for entry in needed if not (folder / entry).exists()]
    if missing:
        return Check(name, FAIL, f"{key}: {folder} lacks {', '.join(missing)}", fix=fix)
    return Check(name, PASS, f"{folder} holds every file the check looks for")


def missing_blast_volumes(folder: Path, database: str) -> list[str]:
    """The volumes (parts) of a BLAST database that its list names and the folder does not hold.

    core_nt comes in about 80 volumes. The file core_nt.nal lists them on its DBLIST line, and each volume
    has a sequence file, such as core_nt.00.nsq. An interrupted download leaves the list without some of the
    volumes, and BLAST then stops hours into the run. A small database has no .nal file and one volume.
    """
    listing = folder / f"{database}.nal"
    volumes = [database]
    if listing.is_file():
        for line in listing.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("DBLIST"):
                volumes = [name.strip('"') for name in line.split()[1:]]
    return [volume for volume in volumes if not (folder / f"{volume}.nsq").is_file()]


def blast_check(config: dict) -> Check:
    """NCBI core_nt (or nt) with its taxonomy files, for the contamination and mitochondrion screen.

    Rule blast_contigs compares every contig with this database, and BlobTools turns the hits into a genus per
    contig. A missing volume stops BLAST only when it is reached, after the assembly, so it is looked for here.
    """
    name = "BLAST database"
    database = setting(config, "parameters.nt_version", default="core_nt")
    fix = ("point directories.blast_db at the folder with the BLAST database and its taxonomy files, or let the "
           "get-databases skill list the download (core_nt: 264 GB)")
    # taxdb gives BLAST the organism names; nodes.dmp and names.dmp are the NCBI taxonomy BlobTools reads.
    check = folder_check(name, "directories.blast_db", config,
                         ["taxdb.btd", "taxdb.bti", "nodes.dmp", "names.dmp"], fix)
    if check.status != PASS:
        return check
    folder = full_path(setting(config, "directories.blast_db"))
    missing = missing_blast_volumes(folder, database)
    if missing:
        shown = ", ".join(missing[:3]) + (", ..." if len(missing) > 3 else "")
        return Check(name, FAIL, f"{folder} lacks {len(missing)} volume(s) of {database}: {shown}",
                     fix=f"finish the download of {database}, or correct parameters.nt_version (the database name)")
    return Check(name, PASS, f"{database} in {folder}, every volume present")


def eggnog_check(config: dict) -> Check:
    """The data of eggNOG 5.0.2, which eggNOG-mapper 2.1.13 reads after the genes are predicted."""
    return folder_check("eggNOG database", "directories.eggnog_db", config,
                        ["eggnog.db", "eggnog_proteins.dmnd", "eggnog.taxa.db"],
                        "point directories.eggnog_db at the folder download_eggnog_data.py wrote, or let the "
                        "get-databases skill list the download (48 GB)")


def stored_paths_elsewhere(folder: Path) -> bool:
    """Whether the funannotate database still stores paths of another folder.

    Its index, funannotate-db-info.txt, names each data file by an absolute path in the third column. Right after
    unpacking, those are paths of the computer the database was built on. FunFlux's rule
    normalize_funannotate_db rewrites them to this folder.
    """
    index = (folder / "funannotate-db-info.txt").read_text(encoding="utf-8", errors="replace")
    for line in index.splitlines():
        fields = line.split("\t")
        if len(fields) < 3 or not fields[2].startswith("/"):
            continue
        if os.path.realpath(os.path.dirname(fields[2])) != os.path.realpath(folder):
            return True
    return False


def funannotate_check(config: dict) -> list[Check]:
    """The funannotate database, which FunFlux downloads itself when the folder holds none yet.

    It holds Swiss-Prot, Pfam, the conserved genes the gene finders are trained with, and more, so gene prediction
    and annotation both need it. Three situations:
      * no database in the folder: WARN with the size of the download, and a second check for the disk space;
      * a database that still stores the paths of another computer: WARN, because the first run rewrites them
        and two runs at once could damage it. FAIL when you cannot write in the folder;
      * a complete database with its own paths: PASS.
    """
    name = "funannotate database"
    key = "directories.funannotate_db"
    text = setting(config, key)
    if not text:
        return [Check(name, FAIL, f"the config has no value for {key}",
                      fix=f"set {key} to a folder outside every output folder; FunFlux downloads the database into it")]
    folder = full_path(text)
    if not (folder / "funannotate-db-info.txt").is_file():
        # Not an error: rule funannotate_db fetches it. A WARN, because it is a download the user must know of.
        return [Check(name, WARN, f"{folder} holds no funannotate database yet: the run downloads it first "
                                  "(2.1 GB from Zenodo, 8.1 GB on disk)",
                      fix="nothing to repair; tell the user about the download, and start one run first"),
                check_free_space(folder, FUNANNOTATE_DB_GB, "space for the funannotate database")]
    # The set of conserved genes (BUSCO) the gene finders are trained with: a folder of the database.
    busco_set = setting(config, "parameters.prediction.busco_db", default="dikarya")
    check = folder_check(name, key, config, ["trained_species", "Pfam-A.hmm", "uniprot_sprot.fasta", busco_set],
                         "if the unpacking was interrupted, the user deletes funannotate-db-info.txt from that folder "
                         "and the next run unpacks it again; for a missing BUSCO set, see 'Other BUSCO sets for gene "
                         "prediction' in docs/getting-started/databases.md")
    if check.status == PASS and stored_paths_elsewhere(folder):
        if not os.access(folder, os.W_OK):
            return [Check(name, FAIL, f"{folder} still stores the paths of another folder, and you cannot write in it, "
                                      "so FunFlux cannot repair them",
                          fix="make the folder writable for one run")]
        return [Check(name, WARN, f"{folder} still stores the paths of another folder; the first run repairs them in place",
                      fix="start one run only, and start others on this database after its rule "
                          "normalize_funannotate_db has finished: two repairs at once can damage the database")]
    return [check]


def interproscan_check(config: dict) -> Check:
    """InterProScan 5, installed by the user. Every run needs it, hours after the start.

    It finds the protein domains, once the genes are predicted. FunFlux itself only prints a NOTE when the path is
    wrong and fails when the step begins, so a wrong path is a FAIL here. The launcher script lies beside the
    program (interproscan-5.jar) and its data, and an unfinished installation lacks one of them.
    """
    name = "InterProScan"
    fix = ("point files.iprscan at interproscan.sh of an InterProScan 5.78-109.0 installation, or let the "
           "get-databases skill list the download (7 GB, 50 GB installed)")
    text = setting(config, "files.iprscan")
    if not text:
        return Check(name, FAIL, "the config has no value for files.iprscan", fix=fix)
    launcher = full_path(text)
    if not launcher.is_file():
        return Check(name, FAIL, f"files.iprscan: {launcher} does not exist", fix=fix)
    if not os.access(launcher, os.X_OK):
        return Check(name, FAIL, f"files.iprscan: {launcher} cannot be executed", fix=f"chmod u+x {launcher}")
    missing = [entry for entry in ("interproscan-5.jar", "data") if not (launcher.parent / entry).exists()]
    if missing:
        return Check(name, FAIL, f"{launcher.parent} lacks {', '.join(missing)}: the installation is incomplete", fix=fix)
    return Check(name, PASS, f"installed in {launcher.parent}")


def antismash_check(config: dict) -> Check:
    """The antiSMASH databases: a copy the user holds, or a download into each new output folder.

    antiSMASH finds gene clusters for secondary metabolites. Without a local copy the run works, but 9.4 GB are
    downloaded for every output folder: a WARN, so that the user can decide. An output folder that already has its
    download needs nothing.
    """
    name = "antiSMASH databases"
    if setting(config, "directories.antismash_db"):
        return folder_check(name, "directories.antismash_db", config, ANTISMASH_FOLDERS,
                            "point directories.antismash_db at a complete database made by antiSMASH 8.0.4, or leave "
                            "it empty: FunFlux then downloads its own copy")
    output = setting(config, "directories.output_dir")
    if output and (full_path(output) / "00.resources" / "antismash" / "databases").is_dir():
        return Check(name, PASS, "this output folder has its own copy from an earlier start")
    return Check(name, WARN, "directories.antismash_db is empty, so FunFlux downloads 9.4 GB into this output folder, "
                             "and again into every new one",
                 fix="to download it once for all runs, make a local copy (get-databases skill) and set "
                     "directories.antismash_db; otherwise accept the download")


def unite_check(config: dict) -> Check:
    """UNITE, the ITS reference: a copy the user holds, or a small download into each new output folder."""
    if setting(config, "directories.unite_db"):
        return folder_check("UNITE", "directories.unite_db", config, ["unite_its_sintax.fasta"],
                            "the folder must hold the UNITE SINTAX reference, uncompressed, under that name; or leave "
                            "directories.unite_db empty and FunFlux downloads it")
    return Check("UNITE", PASS, "FunFlux downloads it into the output folder (36 MB)")


def signalp_check(config: dict) -> Check | None:
    """The SignalP 6 archive the user downloaded under their own licence; None when SignalP is off.

    SignalP 6 finds secreted proteins. DTU licenses it to each user in person, so nobody else may download it for
    them, and the fix says so. FunFlux wants an absolute path, and unpacks the archive itself.
    """
    mode = setting(config, "parameters.signalp6.mode", default="off").lower()
    if mode in OFF_WORDS:
        return None
    fix = ("SignalP 6 is licensed by DTU to each user: the user downloads the archive with their own licence and sets "
           "files.signalp6_archive to its absolute path, or sets parameters.signalp6.mode to off")
    text = setting(config, "files.signalp6_archive")
    if not text:
        return Check("SignalP 6 archive", FAIL, f"parameters.signalp6.mode is {mode}, but files.signalp6_archive is empty",
                     fix=fix)
    if not os.path.isabs(text):
        return Check("SignalP 6 archive", FAIL, f"files.signalp6_archive must be an absolute path, not {text}", fix=fix)
    if not Path(text).is_file():
        return Check("SignalP 6 archive", FAIL, f"files.signalp6_archive: {text} does not exist", fix=fix)
    return Check("SignalP 6 archive", PASS, f"{text} is there; FunFlux installs it into the output folder")


def database_checks(config: dict) -> list[Check]:
    """Every database and licensed archive this run needs: present, and complete as far as file names tell.

    This is all that --databases-only prints; the get-databases skill reads it to list what is missing.
    """
    checks = []
    if screen_runs(config):
        checks.append(blast_check(config))
    checks.append(eggnog_check(config))
    checks += funannotate_check(config)
    checks.append(interproscan_check(config))
    checks.append(antismash_check(config))
    checks.append(unite_check(config))
    signalp = signalp_check(config)
    if signalp is not None:
        checks.append(signalp)
    return checks


# --------------------------------------------------------------------- GeneMark-ES
# GeneMark-ES is an optional gene finder with a licence key that is valid for one year. An expired key would stop
# the run after the assembly and the repeat masking, so it is tested here, by GeneMark's own program.

def read_genemark_answer(answer: str) -> Check:
    """What the output of `gmhmme3 -v` says about the licence key.

    The same phrases as in rule genemark_check (workflow/rules/shared/41_genemark.smk), which makes this
    test again after repeat masking. gmhmme3 checks its key first. With a valid key it goes on to look for a
    sequence file, finds none named, and says so: that complaint is the good answer. Its exit status is 1
    either way, so only the text counts. No expiry date is known unless GeneMark announces one itself.
    """
    name = "GeneMark-ES licence key"
    new_key = ("download a new key from the GeneMark site and copy it to ~/.gm_key, or set parameters.genemark.mode "
               "to off to run without GeneMark-ES")
    lines = [line.strip() for line in answer.splitlines()]

    def first_line_with(*phrases: str) -> str:
        return next((line for line in lines if any(phrase in line for phrase in phrases)), "")

    refused = first_line_with("License key", "license period has ended")
    if refused:
        return Check(name, FAIL, f"GeneMark-ES refuses the key: '{refused}'", fix=new_key)
    system = first_line_with("Key has", "Key was rejected", "Required key")
    if system:
        return Check(name, FAIL, f"the computer refused GeneMark-ES a file: '{system}' (not GeneMark's own licence check)",
                     fix="renew the access to the network drive or the encrypted folder, for example by logging in again")
    broken = first_line_with("command not found", "No such file")
    if broken:
        return Check(name, FAIL, f"gmhmme3 could not start: '{broken}'",
                     fix="correct directories.genemark_dir, or install GeneMark-ES again")
    ending = first_line_with("remaining in the license period")
    if ending:
        return Check(name, WARN, f"the key works, but GeneMark-ES says: '{ending}'",
                     fix="the user downloads a new key from the GeneMark site before the period ends")
    if first_line_with("sequence file's name is not provided"):
        return Check(name, PASS, "accepted by gmhmme3")
    return Check(name, WARN, "gmhmme3 -v gave an answer this check does not know, so the key was not tested",
                 fix="rule genemark_check tests GeneMark-ES again, on the genome, before the genes are predicted")


def genemark_checks(config: dict) -> list[Check]:
    """GeneMark-ES, the optional gene finder: the program, the Perl its scripts start, and the licence key.

    Three looks, each only when the one before it found nothing wrong: are the two programs FunFlux starts there,
    which Perl do the scripts use, and does gmhmme3 accept the key. Gives no check at all when GeneMark-ES takes no
    part in the run.
    """
    if not genemark_runs(config):
        return []
    text = setting(config, "directories.genemark_dir")
    folder = Path(text)
    fix = "set directories.genemark_dir to the absolute path of the folder that holds gmes_petap.pl, or empty it"
    if not folder.is_absolute():
        return [Check("GeneMark-ES", FAIL, f"directories.genemark_dir must be an absolute path, not {text}", fix=fix)]
    for program in ("gmes_petap.pl", "gmhmme3"):
        if not os.access(folder / program, os.X_OK):
            return [Check("GeneMark-ES", FAIL, f"{folder / program} is missing or cannot be executed", fix=fix)]

    # The first line of gmes_petap.pl names the Perl that runs it. As shipped it is the computer's own Perl, which
    # often lacks the modules GeneMark needs; "env perl" picks the Perl of FunFlux's funannotate environment.
    with open(folder / "gmes_petap.pl", encoding="utf-8", errors="replace") as handle:
        first_line = handle.readline().strip()
    if "env perl" in first_line:
        checks = [Check("GeneMark-ES", PASS, f"installed in {folder}")]
    else:
        checks = [Check("GeneMark-ES", WARN, f"gmes_petap.pl starts with '{first_line}', so it runs with the computer's "
                                             "own Perl, which often lacks modules GeneMark-ES needs",
                        fix=f"the user runs once, in {folder}: perl change_path_in_perl_scripts.pl \"/usr/bin/env perl\"")]

    # Only the presence of the key file is looked at, never what it holds. gmhmme3 reads it itself.
    if not Path("~/.gm_key").expanduser().is_file():
        return checks + [Check("GeneMark-ES licence key", FAIL, "there is no ~/.gm_key",
                               fix="download a key from the GeneMark site and copy it to ~/.gm_key, or set "
                                   "parameters.genemark.mode to off")]
    with tempfile.TemporaryDirectory(prefix="funflux-preflight-") as empty_folder:
        try:
            answer = subprocess.run([str(folder / "gmhmme3"), "-v"], cwd=empty_folder, stdin=subprocess.DEVNULL,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60, check=False,
                                    text=True, errors="replace").stdout
        except (OSError, subprocess.TimeoutExpired) as exc:
            return checks + [Check("GeneMark-ES licence key", FAIL, f"gmhmme3 -v did not run: {type(exc).__name__}",
                                   fix="install GeneMark-ES for 64-bit Linux again")]
    return checks + [read_genemark_answer(answer)]


# ------------------------------------------------------- the output folder and the samples
# These answer two questions: can this output folder be used, and is there room for what is still to do. The state
# of a sample is read from the marker files and folders FunFlux itself writes.

def cleaned_samples(output: Path) -> list[str]:
    """The finished samples whose working files clean_funflux_output.sh has deleted.

    The script leaves no mark of its own, so this looks at two files that every finished sample keeps and that only
    the script deletes: funannotate's copy of the InterProScan result and its copy of the protein evidence.
    A sample is finished when .cleanup_complete.txt is there (the marker of FunFlux's own last step, which is
    something else than the script).
    """
    cleaned = []
    for marker in sorted(output.glob("04.annotation/*/.cleanup_complete.txt")):
        funannotate = marker.parent / "funannotate"
        if not (funannotate / "annotate_misc").is_dir():
            continue
        interproscan_copy = funannotate / "annotate_misc" / "iprscan.xml"
        protein_copy = funannotate / "predict_misc" / "proteins.combined.fa"
        if not interproscan_copy.exists() and not protein_copy.exists():
            cleaned.append(marker.parent.name)
    return cleaned


def output_checks(config: dict, output_key: str, samples: set[str]) -> list[Check]:
    """The output folder: named, not cleaned, with room and enough free files for the samples still to do.

    The room is worked out from the samples: a finished one needs none, one that was started needs STARTED_SAMPLE_GB,
    a new one needs the size measured for its mode. Too little for all of them is a WARN as long as one sample fits:
    the user can free space or run fewer samples. Too little for a single one is a FAIL.
    The second check counts files instead of bytes: gene prediction writes hundreds of thousands of small ones, and
    some file systems allow only a certain number.
    """
    text = setting(config, output_key)
    if not text:
        return [Check("output folder", FAIL, f"the config has no value for {output_key}",
                      fix=f"set {output_key} in the run config")]
    output = full_path(text)
    cleaned = cleaned_samples(output)
    if cleaned:
        return [Check("output folder", FAIL, f"{output} was cleaned with clean_funflux_output.sh (sample "
                                             f"{', '.join(cleaned)}): FunFlux would repeat most of each sample",
                      fix=f"set {output_key} to a new output folder")]

    # A sample is finished, started (an earlier start made its assembly folder) or new. Only the last two need room.
    finished = {s for s in samples if (output / "04.annotation" / s / ".cleanup_complete.txt").exists()}
    started = {s for s in samples - finished if (output / "02.assembly" / s).is_dir()}
    new = samples - finished - started
    per_sample = OUTPUT_GB_PER_SAMPLE.get(run_mode(config), max(OUTPUT_GB_PER_SAMPLE.values()))
    need = len(new) * per_sample + len(started) * STARTED_SAMPLE_GB
    if not samples:
        need = per_sample  # the samples check reports the empty input folder; still show the room for one
    # The least room to go on at all: one sample. Below it the run cannot finish anything.
    least = per_sample if new or not samples else (STARTED_SAMPLE_GB if started else 0)
    if not setting(config, "directories.antismash_db") and not (output / "00.resources/antismash/databases").is_dir():
        need += ANTISMASH_GB
        least += ANTISMASH_GB

    check = check_free_space(output, need, "output folder")
    if check.status == FAIL:
        free = check_free_space(output, least, "output folder")
        if free.status != FAIL:  # room for one sample at least: the user can free space or split the batch
            check = Check("output folder", WARN, f"{check.message} for the {len(new) + len(started)} samples still to do",
                          fix="run fewer samples at a time, free up space or choose another disk")
    return [check, check_free_inodes(output, PREDICTION_FILES, "files on the output disk")]


def sample_checks(config: dict, samples: set[str]) -> list[Check]:
    """The input files: at least one has a name this mode reads, and the names can be used as locus tags.

    A name that cannot be a locus tag is a WARN and no more: it matters only for a submission to GenBank, but then
    the whole annotation would have to be repeated under another name.
    """
    mode = run_mode(config)
    if mode not in OUTPUT_GB_PER_SAMPLE:
        return [Check("samples", FAIL, f"mode is '{mode}'", fix="set mode to illumina, longread, hybrid or contigs")]
    if not samples:
        return [Check("samples", FAIL, f"no input file has a name that {mode} mode reads",
                      fix="check the input folder; names are {sample}_R1/_R2.fastq.gz (Illumina), "
                          "{sample}_ont.fastq.gz or {sample}_pacbio.fastq.gz (long reads), {sample}.fasta (contigs)")]
    checks = [Check("samples", PASS, f"{len(samples)} found: {', '.join(sorted(samples))}")]
    unfit = sorted(sample for sample in samples if not LOCUS_TAG.fullmatch(sample))
    if unfit:
        checks.append(Check("sample names", WARN, f"not valid as GenBank locus tags: {', '.join(unfit)}. The run works, "
                                                  "but its gene IDs cannot be submitted to GenBank as they are",
                            fix="if the genome will be submitted, rename the input files before the run: 3 to 12 letters "
                                "or digits, starting with a letter"))
    return checks


def tmpdir_checks(limit: int | None) -> list[Check]:
    """Two TMPDIR rules of FunFlux that the shared check does not cover: its full length, and writing in it.

    FunFlux measures the full path, so a relative TMPDIR counts from the launch folder. It also refuses a folder you
    cannot write in, because every job would then get /tmp without a word.
    """
    text = os.environ.get("TMPDIR", "")
    if not text:
        return []
    checks = []
    full_length = len(os.fsencode(str(full_path(text))))
    if limit is not None and not os.path.isabs(text) and full_length > limit:
        checks.append(Check("TMPDIR full path", FAIL, f"TMPDIR is relative, and its full path has {full_length} "
                                                      f"characters, limit {limit}", fix="set TMPDIR to a shorter path"))
    if os.path.isdir(text) and not os.access(text, os.W_OK | os.X_OK):
        checks.append(Check("TMPDIR writable", FAIL, f"you cannot write in TMPDIR={text}",
                            fix="point TMPDIR to a folder you can write in, or unset it to use /tmp"))
    return checks


def workflow_checks(config: dict, args) -> list[Check]:
    """FunFlux's own rules, beyond the machine and the databases: input names, conda and GeneMark-ES."""
    checks = sample_checks(config, find_samples(config))
    checks.append(check_command("conda", "Snakemake builds each step's software environment with it"))
    checks += genemark_checks(config)
    return checks


# ------------------------------------------------------------------- the report
# Reading the two YAML files, and putting all checks together.

def load_monitor_values() -> tuple[str, int | None, list[str], str | None, list[Check]]:
    """The output folder key, the TMPDIR length limit, the input folder keys and launch.sdm from monitor.yaml next to this file."""
    path = HERE / "monitor.yaml"
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        return "directories.output_dir", None, [], None, [
            Check("monitor.yaml", FAIL, f"cannot be read: {exc}", fix="restore tools/monitor.yaml from git")]
    launch = data.get("launch") if isinstance(data, dict) else None
    launch = launch if isinstance(launch, dict) else {}
    key = launch.get("output_dir_key") or "directories.output_dir"
    limit = launch.get("tmpdir_max_length")
    inputs = launch.get("input_dir_keys")
    inputs = [k for k in inputs if isinstance(k, str) and k.strip()] if isinstance(inputs, list) else []
    sdm = launch.get("sdm")
    return key, limit if isinstance(limit, int) else None, inputs, sdm if isinstance(sdm, str) else None, []


def load_config(path: Path) -> tuple[dict, list[Check]]:
    """The run config, and a FAIL when it cannot be read or is not a list of `key: value` lines."""
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        return {}, [Check("run config", FAIL, f"{path} cannot be read: {exc}", fix="give the path of a valid YAML run config")]
    if not isinstance(data, dict):
        return {}, [Check("run config", FAIL, f"{path} is not a YAML mapping", fix="give the path of a valid YAML run config")]
    return data, []


def main(argv=None) -> int:
    """Read the options and the config, make the checks, print the report. The number returned is the exit code.

    The order of the report: the machine (guard, conda, Snakemake, screen, TMPDIR, memory), the output folder, the
    databases, then the samples and GeneMark-ES.
    """
    parser = argparse.ArgumentParser(description=f"Pre-launch checks for {WORKFLOW}.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    parser.add_argument("--databases-only", action="store_true", help="check only the databases")
    args = parser.parse_args(argv)

    config, checks = load_config(args.config)
    if checks:  # an unreadable config: every other check would only report its missing values
        return report(checks, WORKFLOW, args.json)
    if args.databases_only:
        return report(database_checks(config), WORKFLOW, args.json)

    output_key, tmpdir_limit, input_keys, sdm, monitor_checks = load_monitor_values()
    facts, facts_check = check_machine_facts()
    checks += monitor_checks
    if facts_check is not None:
        checks.append(facts_check)
    else:
        checks.append(check_protected_roots(facts, repo=REPO_ROOT))
        if input_keys:
            checks += check_inputs_protected(config, input_keys, facts, REPO_ROOT)
        conda_check = check_conda_prefix(facts, sdm)
        if conda_check is not None:
            checks.append(conda_check)
    checks.append(check_repo_root(REPO_ROOT))
    checks.append(check_snakemake(MIN_SNAKEMAKE))
    checks.append(check_command("screen", "launch.py starts the run in a detached screen session"))
    checks.append(check_tmpdir(tmpdir_limit, NEED_TMPDIR_GB, tmpdir=None))
    checks += tmpdir_checks(tmpdir_limit)
    checks.append(check_memory(NEED_MEMORY_GB, WARN_MEMORY_GB))
    checks += output_checks(config, output_key, find_samples(config))
    checks += database_checks(config)
    checks += workflow_checks(config, args)
    return report(checks, WORKFLOW, args.json)


if __name__ == "__main__":
    sys.exit(main())

"""Install a user-supplied official SignalP 6 archive into one output folder.

SignalP 6 finds signal peptides: the short stretch at the start of a protein
that sends it into the secretory pathway, the route that secreted proteins take
out of the cell. funannotate annotate uses its result to list the secreted
proteins. SignalP 6 is licensed software of the Technical University of Denmark
(DTU), handed out after the licence has been accepted, so this script never
downloads, redistributes, or hard-codes a DTU URL. It installs exactly the
archive the user names in files.signalp6_archive.

Where it fits in the workflow
-----------------------------
Run by rule install_signalp6 (rules/shared/45_signalp6.smk), once per output
folder and only when parameters.signalp6.mode is not off. It is a ``script:``
rule: Snakemake runs this file itself, inside the rule's conda environment
(envs/signalp6.yaml: PyTorch, NumPy and the other packages SignalP needs, but
not SignalP itself), and hands it an object called ``snakemake`` that holds the
rule's input, output, params and log.

Where SignalP 6 is installed, and why there
-------------------------------------------
Into the output folder, ``00.resources/signalp6/package``, and nowhere else.
The archive holds SignalP as a Python package written in plain Python, with
nothing to compile, so it runs from the folder it is unpacked into: Python
loads it from there when that folder is named in PYTHONPATH, the environment
variable that lists extra folders for Python to load packages from. Rule
signalp6_annotation runs SignalP that way, and this script tests it that way.

Nothing is installed into the conda environment, and pip is not used. All the
output folders that are run with one --conda-prefix share that environment, so
an installation into it, as FunFlux 2.0.0 and 2.1.0 made with pip, could
collide with another run installing at the same time, or replace files under a
run that is using SignalP at that moment.

What it does, in order
----------------------
  1. checks the settings, computes the archive's SHA-256 checksum and, if the
     user gave one (parameters.signalp6.archive_sha256), compares the two;
  2. unpacks the archive into a temporary folder, refusing any member that
     could write outside it;
  3. finds the SignalP Python package in it, and the model for the chosen mode;
  4. moves the unpacked package, which holds the large model file, to
     ``00.resources/signalp6/package``, replacing an earlier copy;
  5. checks that Python loads SignalP from that folder and from nowhere else
     (the path of the module it loads goes to the log as proof), reads the
     SignalP version, and starts SignalP's ``--help`` once to show that it runs;
  6. writes the manifest, ``00.resources/signalp6/installation.json``, the
     record that SignalP 6 is installed; rule signalp6_annotation reads the
     model folder from it.

The manifest records where the package and the model are as paths relative to
the manifest itself, so the run's output folder can be moved to another
computer.

The manifest also records ``conda_prefix``, the folder of the conda
environment whose Python and PyTorch the test of step 5 used (SignalP itself is
not in it). That one is an absolute path on the computer that ran the installer
and is kept for diagnosis only; nothing uses it to find files.

Everything this script prints, including what the Python runs of step 5 print
(the module path, SignalP's help text, and any error), is also written to the
rule's log file, because Snakemake does not do that for a ``script:`` rule.

Needs Python 3.9 or newer (the environment has 3.10): the type hint list[str] in
run_python() is evaluated as soon as the script starts, and older Pythons stop
there with a TypeError.
"""

import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath


# ── Helper functions (used by the installation steps at the bottom) ──────────


class Tee:
    """Write to two places at once: the original stream (the screen) and the rule's log file."""

    # stream    the original sys.stdout or sys.stderr
    # log_file  the rule's log file, already open for writing
    # Created twice at the start of the installation (below), to replace
    # sys.stdout and sys.stderr.
    def __init__(self, stream, log_file):
        self.stream = stream
        self.log_file = log_file

    # Called by print() and by Python's error report. Returns the number of
    # characters written, as a real file does.
    def write(self, text):
        self.stream.write(text)
        self.log_file.write(text)
        return len(text)

    # Push anything still held in memory out to the screen and to the log file.
    def flush(self):
        self.stream.flush()
        self.log_file.flush()


# Stop the installation with a message that starts "SignalP 6 installation
# failed:". It raises an error and never returns. Nothing in this script catches
# that error, so Python prints it (through the Tee, so into the log as well) and
# exits with status 1, and Snakemake marks the rule as failed. Called by every
# check in this file.
def fail(message: str) -> None:
    raise RuntimeError(f"SignalP 6 installation failed: {message}")


# Return the SHA-256 checksum of a file, as 64 hexadecimal characters. A checksum
# is a fingerprint of a file: if even one byte differs, the checksum differs.
# The file is read 1 MB at a time, so a large archive never has to fit in
# memory: iter(function, b"") calls the reading function again and again until
# it returns b"", the empty read at the end of the file. Called once, on the
# archive.
def sha256sum(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_extract(archive: Path, destination: Path) -> None:
    """Unpack the .tar.gz archive into `destination`, folders and regular files only.

    EVERY member is checked before anything is unpacked. A member whose path
    is absolute, or contains ".." (one folder up), could be written outside
    the destination folder; a link could point outside it; a special file (a
    device, a pipe) has no place in a software archive. Any of these stops the
    installation. Called once, with the temporary folder as destination.
    """
    with tarfile.open(archive, "r:gz") as tar:
        members = tar.getmembers()
        for member in members:
            member_path = PurePosixPath(member.name)
            if member_path.is_absolute() or ".." in member_path.parts:
                fail(f"archive member has an unsafe path: {member.name!r}")
            if not (member.isdir() or member.isfile()):
                fail(
                    "archive contains an unsupported link or special file: "
                    f"{member.name!r}"
                )
        tar.extractall(destination, members=members)


# Return the folder of SignalP's Python package inside the unpacked archive: the
# one folder, at any depth, that holds setup.py, requirements.txt and a signalp/
# subfolder (the DTU archive wraps it in further folders, for example
# signalp6_fast/signalp-6-package/). No such folder, or more than one, stops the
# installation. Called once, on the unpacked archive.
def find_package_root(extracted: Path) -> Path:
    candidates = sorted(
        path.parent
        for path in extracted.rglob("setup.py")
        if (path.parent / "requirements.txt").is_file()
        and (path.parent / "signalp").is_dir()
    )
    if len(candidates) != 1:
        fail(
            "expected exactly one SignalP Python package (setup.py, "
            f"requirements.txt and signalp/); found {len(candidates)}"
        )
    return candidates[0]


def find_model_dir(package_root: Path, mode: str) -> Path:
    """Return the folder inside the package that holds the model for `mode`.

    What is looked for depends on the mode: distilled_model_signalp6.pt
    (fast), ensemble_model_signalp6.pt (slow) or sequential_models_signalp6
    (slow-sequential). DTU documents two places for it, and both are tried:
    models/ in the main package, and signalp/model_weights/ in a model
    downloaded separately for another mode (the README inside the package
    describes both). Both are inside the unpacked archive; no path on this
    computer is assumed. If neither holds the model, the installation stops
    (fail() never returns, so the function always returns a folder). Called
    once, after find_package_root.
    """
    required = {
        "fast": "distilled_model_signalp6.pt",
        "slow": "ensemble_model_signalp6.pt",
        "slow-sequential": "sequential_models_signalp6",
    }[mode]
    candidates = [
        package_root / "models",
        package_root / "signalp" / "model_weights",
    ]
    for candidate in candidates:
        if (candidate / required).exists():
            return candidate
    searched = ", ".join(str(candidate.relative_to(package_root)) for candidate in candidates)
    fail(
        f"the supplied archive does not contain the {mode!r} model ({required}) "
        f"in {searched}. Download the DTU archive for the selected mode."
    )


# Run a few lines of Python with the Python of this conda environment (the one
# running this script, sys.executable) and return what they printed, without
# the line break at the end.
#   code         the Python code, handed over with -c
#   arguments    words handed to that code as its command-line options, as if it
#                were a program of its own (used for SignalP's --help)
#   environment  the environment variables of that run; step 5 sets PYTHONPATH
#                in them, so that Python loads SignalP from the output folder
# The command is printed first, after "+ " (as bash does with set -x); shlex.join
# writes it as it would be typed in a shell, with the code in quotes. What the
# run prints is captured (subprocess.run alone would write it to the screen
# only, not to the log), and the caller prints what it needs. If the run fails,
# for example because SignalP cannot be loaded, everything it printed, Python's
# error message included, is printed here, and so reaches the log, and the
# installation stops. Called three times, in step 5.
def run_python(code: str, arguments: list[str], environment: dict) -> str:
    command = [sys.executable, "-c", code] + arguments
    print("+", shlex.join(command), flush=True)
    result = subprocess.run(command, env=environment, capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stdout, end="")
        print(result.stderr, end="", flush=True)
        fail(
            f"Python could not run SignalP 6 from {environment['PYTHONPATH']} "
            "(its error message is printed above)"
        )
    return result.stdout.strip()


# ── The installation, run from top to bottom when Snakemake starts the script ─
# `snakemake` is not imported: Snakemake puts it into the script before running
# it. Its input, output, params and log are those of rule install_signalp6.

# Copy everything printed from here on into the rule's log file (see the module docstring).
# buffering=1 writes every finished line to the log file at once, so the log is
# complete up to the last line even if the job is killed. The rule always
# declares a log; without one, the output goes to the screen only.
if snakemake.log:
    log_file = open(str(snakemake.log[0]), "w", buffering=1, encoding="utf-8")
    sys.stdout = Tee(sys.stdout, log_file)
    sys.stderr = Tee(sys.stderr, log_file)

# The archive (files.signalp6_archive) and the manifest to write
# (00.resources/signalp6/installation.json), both as absolute paths; then the
# mode (fast, slow or slow-sequential) and the checksum the user expects (empty
# when none was given), in lower case. params.package_dir, the folder SignalP
# is installed into (00.resources/signalp6/package), is read in step 4.
archive = Path(str(snakemake.input.archive)).resolve()
manifest = Path(str(snakemake.output.manifest)).resolve()
params = snakemake.params
mode = str(params.mode).strip().lower()
expected_sha256 = str(params.archive_sha256 or "").strip().lower()

# Step 1: check the settings. 00_common.smk has already checked the archive, the
# mode and the form of the checksum (empty, or 64 characters 0-9 and a-f) when
# Snakemake read the workflow; the three are checked again here, so that the
# script never works from a value it cannot use.
if not archive.is_file():
    fail(f"configured archive does not exist or is not a regular file: {archive}")
if mode not in {"fast", "slow", "slow-sequential"}:
    fail(f"unsupported mode {mode!r}")
if expected_sha256 and (
    len(expected_sha256) != 64
    or any(character not in "0123456789abcdef" for character in expected_sha256)
):
    fail("archive_sha256 must be a 64-character hexadecimal SHA-256 digest")

# Compute the archive's checksum before installing anything. It is compared with
# the checksum the user gave (if any), and it is written into the manifest, so
# the run records exactly which archive was installed.
archive_sha256 = sha256sum(archive)
if expected_sha256 and archive_sha256 != expected_sha256:
    fail(
        "configured archive_sha256 does not match the supplied archive "
        f"(expected {expected_sha256}, observed {archive_sha256})"
    )

# 00.resources/signalp6, the manifest's folder, receives the files this script
# leaves in the output folder: the manifest, package/ and .matplotlib/.
resource_root = manifest.parent
resource_root.mkdir(parents=True, exist_ok=True)
# Matplotlib (the plotting library in this environment) keeps a cache folder, by
# default in the home folder, which may be read-only. Point it at
# 00.resources/signalp6/.matplotlib instead; programs started from here inherit
# the setting.
os.environ["MPLCONFIGDIR"] = str(resource_root / ".matplotlib")
Path(os.environ["MPLCONFIGDIR"]).mkdir(exist_ok=True)
# A temporary working folder, .signalp6-install-<random letters> inside
# 00.resources/signalp6. The `finally:` at the end removes it, whether the
# installation worked or not.
staging_root = Path(tempfile.mkdtemp(prefix=".signalp6-install-", dir=resource_root))

try:
    # Steps 2 and 3: unpack the archive safely, then find the package and the
    # model for the chosen mode.
    extracted = staging_root / "extracted"
    extracted.mkdir()
    safe_extract(archive, extracted)
    package_root = find_package_root(extracted)
    model_dir = find_model_dir(package_root, mode)

    # Step 4: move the unpacked package, model file included, to its place in
    # the output folder. That move is the whole installation: SignalP runs from
    # this folder (see the top of this file), and nothing is copied anywhere
    # else. The place is params.package_dir, 00.resources/signalp6/package
    # (SIGNALP6_PACKAGE_DIR in 00_common.smk), the same folder rule
    # signalp6_annotation loads SignalP from. A copy from an earlier installation
    # is replaced. The manifest stores both folders relative to the manifest
    # ("package", and "package/models" or "package/signalp/model_weights"), so
    # the output folder can be moved. The model's path inside the package is
    # worked out before the move, while model_dir still points into the
    # temporary folder.
    installed_package = Path(str(params.package_dir)).resolve()
    package_relative = Path(os.path.relpath(installed_package, resource_root))
    model_relative = package_relative / model_dir.relative_to(package_root)
    if installed_package.exists():
        shutil.rmtree(installed_package)
    installed_package.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(package_root), str(installed_package))

    # Step 5: check that SignalP runs from the output folder, and from nowhere
    # else, the way rule signalp6_annotation will run it.
    #
    # The environment variables of the three Python runs below: those of this
    # script, with PYTHONPATH set to the package folder alone. Python looks for
    # a package in this order: the folder it was started in, then the PYTHONPATH
    # folders, then its own library and the conda environment's packages
    # (site-packages). So a SignalP that FunFlux 2.0.0 or 2.1.0 installed into
    # this environment with pip, still in its site-packages, cannot be loaded
    # instead of the copy in the output folder. A PYTHONPATH from your shell is
    # replaced, not extended, so that none of its folders can come first
    # either. MPLCONFIGDIR (set above) is copied with the rest: loading SignalP
    # loads matplotlib.
    signalp_environment = dict(os.environ)
    signalp_environment["PYTHONPATH"] = str(installed_package)

    # Which signalp module does Python load? The answer, the path of the
    # module's __init__.py, goes to the log as proof, and it must be the file
    # signalp/__init__.py in the package folder. The only place searched before
    # PYTHONPATH is the folder Python was started in, here the one Snakemake was
    # started from, so a folder or file named signalp there would be loaded
    # instead: that stops the installation, with a message that says so.
    signalp_module = run_python("import signalp; print(signalp.__file__)", [], signalp_environment)
    print(f"SignalP 6 is loaded from {signalp_module}", flush=True)
    expected_module = installed_package / "signalp" / "__init__.py"
    if Path(signalp_module).resolve() != expected_module:
        fail(
            f"Python loaded SignalP 6 from {signalp_module} instead of from "
            f"{installed_package}: a folder or file named signalp in the folder "
            f"FunFlux was started from ({os.getcwd()}) is found first. Start "
            "FunFlux from another folder."
        )

    # Ask the package for its version, for the manifest. Its answer is kept, not
    # printed.
    signalp_version = run_python("import signalp; print(signalp.__version__)", [], signalp_environment)

    # Start SignalP's command-line part once, with --help, to show that it runs;
    # the help text goes to the log. "import signalp; signalp.predict()" is
    # exactly what the signalp6 command that pip would have made does: it loads
    # the package and calls its predict() function, which reads the options
    # (here only --help). Rule signalp6_annotation starts SignalP the same way.
    help_text = run_python("import signalp; signalp.predict()", ["--help"], signalp_environment)
    print(help_text, flush=True)

    # The manifest also records "conda_prefix", the folder of the conda
    # environment this installer ran in: the Python and PyTorch that the test of
    # step 5 used. SignalP itself is not installed there. It is for diagnosis
    # only: if SignalP worked here but fails later in signalp6_annotation, it
    # shows which environment the installation was tested with.
    #
    # CONDA_PREFIX is set by Conda while the rule's environment is active. If this
    # script is ever started outside Conda it is not set, and sys.prefix (the
    # folder of the Python that is running this script) is recorded instead.
    #
    # Unlike package_dir and model_dir, which are paths relative to this
    # manifest, conda_prefix is an absolute path on the computer that ran the
    # installer. Nothing uses it to locate files, and once the output folder has
    # been moved to another computer it is just an out-of-date hint.
    conda_prefix = os.environ.get("CONDA_PREFIX", sys.prefix)

    # Step 6: the content of the manifest. schema_version numbers the layout of
    # this file: 2 since SignalP runs from the output folder and package_dir is
    # recorded (FunFlux 2.0.0 and 2.1.0 wrote 1). The archive's name and checksum
    # record which archive was installed; package_dir is the folder Python loads
    # SignalP from, and model_dir the model folder, both relative to the
    # manifest.
    payload = {
        "schema_version": 2,
        "archive": {"filename": archive.name, "sha256": archive_sha256},
        "mode": mode,
        "signalp_version": signalp_version,
        "package_dir": package_relative.as_posix(),
        "model_dir": model_relative.as_posix(),
        "conda_prefix": conda_prefix,
    }
    # The JSON (keys in alphabetical order, 2-space indent) goes to the hidden
    # file .installation.json.tmp next to the manifest, which is then renamed to
    # installation.json in one step. A failed job therefore leaves a complete
    # manifest or none at all, never a half-written one.
    temporary_manifest = manifest.with_name(f".{manifest.name}.tmp")
    with temporary_manifest.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(temporary_manifest, manifest)
finally:
    # Remove the temporary working folder in every case. ignore_errors: a
    # problem while cleaning up must not hide the error that stopped the
    # installation.
    shutil.rmtree(staging_root, ignore_errors=True)

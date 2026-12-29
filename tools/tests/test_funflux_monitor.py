"""Tests for tools/monitor.yaml, FunFlux's stages, stop messages and known failures.

What the file does, in one sentence: it tells tools/status.py which files show that a stage is done, which
console lines are a deliberate stop of FunFlux, and which lines of a rule's log name a known cause.

The promises these tests pin down:
  * each stop and each known failure is recognised from a line as FunFlux or the tool really writes it;
  * the shell script Snakemake prints for a failed job, which holds every message the rule could have given,
    is never taken for a stop;
  * NOTE, WARNING and summary lines are not problems;
  * the end of a real failed run is read as failed, with the rule and its cause;
  * the names used here still exist in the workflow: rules, config keys and message texts. When one of these
    tests fails after a change of the workflow, update tools/monitor.yaml and this file together.

fixtures/funflux_contigs_failed.log is an excerpt of a real console: a contigs run on the public genome
Botrytis cinerea B05.10, whose BUSCO job failed because its server did not answer. Paths and names were
replaced with "scrubbed".

Run: pytest tools/tests/test_funflux_monitor.py
"""
import re
from pathlib import Path

import pytest
import status
import yaml

REPO = Path(__file__).resolve().parents[2]
MONITOR = status.load_monitor(REPO / "tools/monitor.yaml")
RULE_FILES = sorted((REPO / "workflow").rglob("*.smk")) + [REPO / "workflow/Snakefile"]
RULE_TEXT = "\n".join(path.read_text(encoding="utf-8") for path in RULE_FILES)
SCRIPT_TEXT = "\n".join(path.read_text(encoding="utf-8") for path in sorted((REPO / "workflow/scripts").rglob("*.py"))
                        if not path.name.startswith("test_"))
WORKFLOW_TEXT = RULE_TEXT + SCRIPT_TEXT

# One line per stop, as it appears on the console or in the rule's log: (rule, where, line, a piece of the
# line that must still be in the workflow's code). <...> stands for a path.
STOPS = [
    ("start-up check", "console", "[FunFlux] ERROR TMPDIR: '<folder>' is 91 characters long, but gene prediction needs it to "
     "have at most 75: ...", "characters long, but gene"),
    ("start-up check", "console", "[FunFlux] ERROR mode: must be one of illumina | longread | hybrid | contigs (got: 'x')",
     "[FunFlux] ERROR mode: "),
    ("start-up check", "console", "[FunFlux] ERROR directories.eggnog_db: required, but it is missing or empty in the config.",
     "required, but it is missing or empty in the config."),
    ("start-up check", "console", "[FunFlux] ERROR files.annotation_params: sample 'S1' has no row in '<table>'.",
     "has no row in"),
    ("genemark_check", "console", "[FunFlux] ERROR genemark_check S1: GeneMark-ES refused to run because of its licence key "
     "(<home>/.gm_key): 'Your license period has ended'. ...", "refused to run because of its licence key"),
    ("genemark_check", "console", "[FunFlux] ERROR genemark_check S1: GeneMark-ES stopped with the message 'Key has expired'. "
     "This is the operating system's message for a security key ...", "This is the operating system's message"),
    ("genemark_check", "console", "[FunFlux] ERROR genemark_check S1: GeneMark-ES could not start from <folder> (a program or a "
     "file is missing). See <log>.", "GeneMark-ES could not start from"),
    ("install_signalp6", "rule_log", "RuntimeError: SignalP 6 installation failed: the archive has no model for mode fast",
     "SignalP 6 installation failed: "),
    ("signalp6_annotation", "console", "[FunFlux] ERROR signalp6_annotation S1: the SignalP 6 installation in this output folder "
     "is missing or incomplete (no package folder). Delete the file ...", "is missing or incomplete ($problem)"),
    ("signalp6_annotation", "console", "[FunFlux] ERROR signalp6_annotation S1: Python loaded SignalP from <a> instead of from "
     "<b>, because a folder or file named signalp in the folder FunFlux was started from ...", "a folder or file named signalp"),
    ("funannotate_db", "console", "[FunFlux] funannotate_db: <archive> does not match its checksum file <sha>, so it was NOT "
     "unpacked", "does not match its checksum file"),
    ("tiberius_model", "console", "[FunFlux] ERROR tiberius_model: the file downloaded from <url> does not match "
     "parameters.tiberius.model_sha256, ...", "does not match parameters.tiberius.model_sha256"),
    ("telomere_db", "console", "[FunFlux] ERROR telomere_db: the file downloaded from <url> does not match ...",
     "[FunFlux] ERROR telomere_db: "),
    ("univec_illumina", "console", "[FunFlux] ERROR univec_illumina: the file downloaded from <url> does not match ...",
     "[FunFlux] ERROR univec_illumina: "),
    ("chroquetas_db", "console", "[FunFlux] ERROR chroquetas_db: the database archive from <url> holds no species folder ...",
     "[FunFlux] ERROR chroquetas_db: "),
    ("mitochondrion_reference_data", "console", "[FunFlux] ERROR mitochondrion_reference_data: the archive has no file x",
     "[FunFlux] ERROR mitochondrion_reference_data: "),
    ("busco_data", "console", "[FunFlux] ERROR busco_data: BUSCO did not download the lineage x_odb12 ...",
     "[FunFlux] ERROR busco_data: "),
    ("normalize_funannotate_db", "console", "[FunFlux] ERROR normalize_funannotate_db: parameters.prediction.busco_db 'fungi' "
     "is not in the funannotate database at '<db>'. ...", "[FunFlux] ERROR normalize_funannotate_db: "),
    ("augustus_model_check", "console", "[FunFlux] ERROR augustus_model_check S1: sample 'S1' names the AUGUSTUS model 'x', ...",
     "[FunFlux] ERROR augustus_model_check "),
    ("check_medaka_model", "console", "ERROR: Medaka could not infer a model from the reads: their FASTQ headers carry ...",
     "Medaka could not infer a model"),
    ("check_medaka_model", "console", "ERROR: Configured medaka_model 'x' is not available in this Medaka version.",
     "Configured medaka_model "),
    ("check_medaka_model", "console", "ERROR: Medaka model 'x' exists, but its weights are not stored on this computer ...",
     "its weights are not stored"),
    ("filter_contigs", "console", "[FunFlux] ERROR filter_contigs S1: no contig is left (kept 0 of 12 records). ...",
     "no contig is left"),
    ("long_read_assembly", "console", "[FunFlux] ERROR long_read_assembly S1: hifiasm assembled no contig, ...",
     "hifiasm assembled no contig"),
    ("select_contigs", "rule_log", "No contigs were kept for sample 'S1' with mode 'include'. ...",
     "No contigs were kept for sample"),
    ("separate_mitochondria", "rule_log", "ValueError: Mitochondrial split would leave an empty nuclear assembly.",
     "Mitochondrial split would leave an empty nuclear assembly"),
    ("funannotate_prediction", "console", "[FunFlux] ERROR funannotate_prediction S1: the temporary folder this job got, TMPDIR "
     "'<folder>', is 91 characters long, ...", "the temporary folder this job got, TMPDIR"),
    ("funannotate_annotation", "console", "[FunFlux] ERROR funannotate_annotation S1: antiSMASH's result file <gbk> is missing or "
     "empty, ...", "antiSMASH's result file"),
]

# One line per known failure, as the tool, bash or Snakemake writes it: (where, line, a word of the cause given).
FAILURES = [
    ("rule_log", "OSError: [Errno 28] No space left on device", "disk is full"),
    ("console", "OSError: [Errno 28] No space left on device", "disk is full"),
    ("rule_log", "Your license period has ended. Please register", "GeneMark-ES"),
    ("rule_log", "OSError: AF_UNIX path too long", "TMPDIR"),
    ("rule_log", "Not enough gene models 141 to train Augustus (200 required), exiting", "AUGUSTUS"),
    ("rule_log", "Exception in thread \"main\" java.lang.OutOfMemoryError: Java heap space", "Java"),
    ("rule_log", "InterProScan XML validation failed for <xml>: no element found", "InterProScan"),
    ("rule_log", "ERROR: Cannot reach https://busco-data.s3.amazonaws.com/file_versions.tsv", "BUSCO"),
    ("rule_log", "curl: (22) The requested URL returned error: 403", "refused the download"),
    ("rule_log", "curl: (6) Could not resolve host: zenodo.org", "no internet"),
    ("rule_log", "ERROR: [Errno 13] Permission denied: '<db>/funannotate-db-info.txt'", "cannot write in its folder"),
    ("rule_log", "RepeatModeler did not produce a usable repeat library.", "RepeatModeler"),
    ("rule_log", "subprocess died: SIGKILL", "memory"),
    ("console", "/usr/bin/bash: line 23: 41234 Killed                  hifiasm -o x", "memory"),
    ("console", "[FunFlux] ERROR long_read_consensus S1: Medaka failed with model 'x' ...", "Medaka"),
    ("console", "MissingInputException in rule blob_json in file x.smk, line 84:", "taxonomy"),
    ("console", "CreateCondaEnvironmentException:", "conda environment"),
]

# Rules that can print an ERROR line without an entry in monitor.yaml, because the line itself in the rule's log is
# the best answer (a damaged or missing input, which should not happen).
NOT_LISTED = {"run", "its_windows", "trim_ont_adapters", "multiqc_partial"}


def console_of_a_failed_job(rule, log, extra_line=""):
    """The end of a Snakemake console in which one job failed. extra_line is what the job itself printed."""
    return [extra_line, "[Thu Dec 24 17:03:23 2026]", f"Error in rule {rule}:", "    message: None", "    jobid: 19",
            f"    log: {log} (check log file(s) for error details)", "    shell:", "        the script",
            "Exiting because a job execution failed. Look above for error messages"]


def find_problem(tmp_path, rule, where, line):
    """What status.py reports when this line is on the console, or in the log of the failed rule."""
    log = tmp_path / f"{rule}.log"
    log.write_text((line if where == "rule_log" else "") + "\n", encoding="utf-8")
    console = console_of_a_failed_job(rule, log, extra_line=line if where == "console" else "")
    return status.match_problem(MONITOR, status.parse_console(console), tmp_path)


# ------------------------------------------------------------------- stops and failures

@pytest.mark.parametrize("rule, where, line, piece", STOPS)
def test_each_stop_is_recognised(tmp_path, rule, where, line, piece):
    problem = find_problem(tmp_path, rule, where, line)
    assert problem["kind"] == "deliberate_stop" and problem["rule"] == rule


@pytest.mark.parametrize("rule, where, line, piece", STOPS)
def test_each_stop_text_is_still_in_the_workflow(rule, where, line, piece):
    assert piece in WORKFLOW_TEXT


def test_every_stop_has_an_example_here():
    for stop in MONITOR["stops"]:
        assert any(re.search(stop["match"], line) for _, _, line, _ in STOPS), stop["match"]


@pytest.mark.parametrize("where, line, word", FAILURES)
def test_each_known_failure_is_recognised(tmp_path, where, line, word):
    problem = find_problem(tmp_path, "some_rule", where, line)
    assert problem["kind"] == "known_failure" and word in problem["reason"]


def test_every_error_line_of_a_rule_is_listed_or_known_not_to_be():
    """A new ERROR line in a rule file needs a decision: an entry in monitor.yaml, or a name in NOT_LISTED."""
    rules_with_errors = set(re.findall(r'echo "\[FunFlux\] ERROR (\w+)', RULE_TEXT))
    listed = {stop["rule"] for stop in MONITOR["stops"]} | {"long_read_consensus"}  # the latter is under failures
    assert rules_with_errors - listed - NOT_LISTED == set()


def test_the_printed_script_of_a_failed_job_is_not_a_stop():
    """Snakemake prints a failed job's shell script. No line of any rule file may look like a message."""
    patterns = [entry["match"] for entry in MONITOR["stops"] + MONITOR["failures"] if entry["where"] == "console"]
    for line in RULE_TEXT.splitlines():
        if line.startswith((" ", "\t")):  # the lines of a shell block are indented, and Snakemake keeps that
            for pattern in patterns:
                assert not re.search(pattern, line), f"{pattern} matches: {line.strip()[:120]}"


@pytest.mark.parametrize("line", [
    "[FunFlux] NOTE: files.iprscan '<path>' does not exist on this machine; the InterProScan step will fail without it.",
    "[FunFlux] NOTE funannotate_annotation S1: antiSMASH found no gene cluster, ...",
    "[FunFlux] WARNING genemark_check S1: GeneMark-ES accepted its licence key (<home>/.gm_key) but says '12 days "
    "remaining in the license period'. ...",
    "[FunFlux] telomere_units S1: telomere repeat unit AACCCT",
    "[FunFlux] S1: ont reads -> adapter check + fastplong, Filtlong, hifiasm --ont",
])
def test_information_lines_are_not_problems(line):
    summary = status.parse_console([line, "Finished jobid: 0 (Rule: all)", "2 of 2 steps (100%) done"])
    assert status.match_problem(MONITOR, summary, None) is None


# ------------------------------------------------------------- the end of a real failed run

def test_a_real_failed_run_names_the_rule_and_the_cause(tmp_path):
    text = (REPO / "tools/tests/fixtures/funflux_contigs_failed.log").read_text(encoding="utf-8")
    # Put the run's logs folder into tmp_path, with a BUSCO log as it reads when the server does not answer.
    text = text.replace("/scrubbed/FunFlux_v2.2.0_B0510_contigs", str(tmp_path))
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs/completeness_B0510.log").write_text(
        "ERROR:\tCannot reach https://busco-data.s3.amazonaws.com/file_versions.tsv\n", encoding="utf-8")
    summary = status.parse_console(text.splitlines())
    problem = status.match_problem(MONITOR, summary, tmp_path)
    assert summary.exiting_failed and (summary.done_steps, summary.total_steps) == (45, 49)
    assert (problem["kind"], problem["rule"]) == ("known_failure", "completeness")
    assert "BUSCO" in problem["reason"]


# ------------------------------------------------------- the names still exist in the workflow

def test_every_rule_named_here_exists():
    rules = set(re.findall(r"^\s*(?:rule|checkpoint) (\w+):", RULE_TEXT, re.MULTILINE))
    named = {stage["finished_rule"] for stage in MONITOR["stages"] if stage.get("finished_rule")}
    named |= {stop["rule"] for stop in MONITOR["stops"]} - {"start-up check"}
    assert named - rules == set()


def test_every_config_key_named_here_is_in_the_template():
    config = yaml.safe_load((REPO / "config/config.yaml").read_text(encoding="utf-8"))
    launch = MONITOR["launch"]
    keys = [launch["output_dir_key"], launch["cores_key"], *launch["input_dir_keys"]]
    keys += [stage["when"]["key"] for stage in MONITOR["stages"] if stage.get("when")]
    for key in keys:
        block = config
        for part in key.split("."):
            assert part in block, key
            block = block[part]


def test_the_tmpdir_limit_is_the_one_of_the_workflow():
    assert f"at most {MONITOR['launch']['tmpdir_max_length']}" in RULE_TEXT


def test_the_clean_up_script_exists():
    for name in MONITOR["cleanup_scripts"]:
        assert (REPO / "workflow/scripts" / name).is_file()

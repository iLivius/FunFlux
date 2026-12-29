"""Tests for tools/preflight.py, FunFlux's checks before a run.

What the script does, in one sentence: it looks at the databases, the disk, the input names, TMPDIR and the
licensed tools a run config names, and says PASS, WARN or FAIL for each, with a fix.

The promises these tests pin down:
  * a BLAST database that lacks one of its volumes is found before the run, not hours into it, and it is not
    looked for at all when the contamination screen is off;
  * a missing funannotate database is a WARN (FunFlux downloads it), and one whose stored paths still need
    repair says that only one run may start;
  * SignalP 6 and GeneMark-ES, both licensed, are explained and never fetched, and nothing of the licence key
    is ever printed;
  * the answer of GeneMark's own key test is read as rule genemark_check reads it, and no expiry date is stated;
  * an output folder that clean_funflux_output.sh has cleaned is refused;
  * finished samples need no more room on the disk, started ones less than new ones.

Every test builds its folders in pytest's temporary folder (tmp_path): empty files with the right names. No real
database, no real GeneMark-ES and no real licence key is read.

Run: pytest tools/tests/test_preflight.py
"""
import json
import os

import preflight
import pytest
from preflight_lib import FAIL, PASS, WARN, Check

# What GeneMark's gmhmme3 answers to `gmhmme3 -v`. Its complaint about the missing sequence file means that the
# key was accepted, because gmhmme3 checks the key first.
KEY_ACCEPTED = "gmhmme3 : error, sequence file's name is not provided"
KEY_EXPIRED = "Your license period has ended. Please register for a new License key"


# ------------------------------------------------------------ helpers that build folders

def make_files(folder, *names):
    """Create empty files (or, for a name that ends in /, folders) below folder, and return folder."""
    folder.mkdir(parents=True, exist_ok=True)
    for name in names:
        path = folder / name
        if name.endswith("/"):
            path.mkdir(parents=True, exist_ok=True)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("", encoding="utf-8")
    return folder


def make_blast_db(folder, volumes=("core_nt.00", "core_nt.01")):
    """A core_nt folder whose list names two volumes. volumes says which of them are really there."""
    make_files(folder, "taxdb.btd", "taxdb.bti", "nodes.dmp", "names.dmp", *[f"{volume}.nsq" for volume in volumes])
    (folder / "core_nt.nal").write_text('TITLE core_nt\nDBLIST "core_nt.00" "core_nt.01"\n', encoding="utf-8")
    return folder


def make_funannotate_db(folder, stored_folder):
    """A funannotate database whose index names its files below stored_folder."""
    make_files(folder, "trained_species/", "dikarya/", "Pfam-A.hmm", "uniprot_sprot.fasta")
    index = f"pfam\thmmer3\t{stored_folder}/Pfam-A.hmm\t38.2\n"
    (folder / "funannotate-db-info.txt").write_text(index, encoding="utf-8")
    return folder


def make_genemark(folder, answer, first_line="#!/usr/bin/env perl"):
    """A stand-in for GeneMark-ES: a gmhmme3 that only prints the given answer and ends with status 1, as the
    real program does when it is started without a sequence file."""
    make_files(folder, "gmes_petap.pl", "gmhmme3")
    (folder / "gmes_petap.pl").write_text(first_line + "\n", encoding="utf-8")
    (folder / "gmhmme3").write_text(f"#!/bin/sh\ncat <<'END'\n{answer}\nEND\nexit 1\n", encoding="utf-8")
    for program in ("gmes_petap.pl", "gmhmme3"):
        (folder / program).chmod(0o755)
    return folder


@pytest.fixture
def home(tmp_path, monkeypatch):
    """An empty home folder, so that no test can reach the real ~/.gm_key."""
    folder = tmp_path / "home"
    folder.mkdir()
    monkeypatch.setenv("HOME", str(folder))
    return folder


def by_name(checks, name):
    """The one check with this name."""
    found = [check for check in checks if check.name == name]
    assert len(found) == 1, f"{name}: {[check.name for check in checks]}"
    return found[0]


# ---------------------------------------------------------------------- the BLAST database

def blast_config(folder, mode="illumina", **parameters):
    return {"mode": mode, "directories": {"blast_db": str(folder)}, "parameters": parameters}


def test_a_complete_blast_database_passes(tmp_path):
    assert preflight.blast_check(blast_config(make_blast_db(tmp_path / "nt"))).status == PASS


def test_a_missing_blast_volume_is_named(tmp_path):
    folder = make_blast_db(tmp_path / "nt", volumes=("core_nt.00",))
    check = preflight.blast_check(blast_config(folder))
    assert check.status == FAIL and "core_nt.01" in check.message


def test_a_missing_taxonomy_file_is_named(tmp_path):
    folder = make_blast_db(tmp_path / "nt")
    (folder / "nodes.dmp").unlink()
    check = preflight.blast_check(blast_config(folder))
    assert check.status == FAIL and "nodes.dmp" in check.message


def test_a_small_database_without_a_list_has_one_volume(tmp_path):
    folder = make_files(tmp_path / "small", "taxdb.btd", "taxdb.bti", "nodes.dmp", "names.dmp", "mine.nsq")
    assert preflight.blast_check(blast_config(folder, nt_version="mine")).status == PASS


@pytest.mark.parametrize("mode, screen, needed", [
    ("illumina", False, True), ("hybrid", False, True), ("contigs", False, False), ("contigs", True, True)])
def test_the_blast_database_is_checked_only_when_the_screen_runs(mode, screen, needed):
    config = {"mode": mode, "parameters": {"contigs": {"screen": screen}}}
    names = [check.name for check in preflight.database_checks(config)]
    assert ("BLAST database" in names) == needed


# --------------------------------------------------------------- the databases FunFlux fetches

def test_a_missing_funannotate_database_is_a_download_not_an_error(tmp_path):
    checks = preflight.funannotate_check({"directories": {"funannotate_db": str(tmp_path / "empty")}})
    assert checks[0].status == WARN and "downloads it" in checks[0].message


def test_a_funannotate_database_with_its_own_paths_passes(tmp_path):
    folder = make_funannotate_db(tmp_path / "db", stored_folder=tmp_path / "db")
    assert [check.status for check in preflight.funannotate_check({"directories": {"funannotate_db": str(folder)}})] == [PASS]


def test_stored_paths_of_another_folder_mean_one_run_first(tmp_path):
    folder = make_funannotate_db(tmp_path / "db", stored_folder="/build/computer/db")
    [check] = preflight.funannotate_check({"directories": {"funannotate_db": str(folder)}})
    assert check.status == WARN and "one run only" in check.fix


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write everywhere")
def test_paths_that_cannot_be_repaired_stop_the_launch(tmp_path):
    folder = make_funannotate_db(tmp_path / "db", stored_folder="/build/computer/db")
    folder.chmod(0o555)
    try:
        [check] = preflight.funannotate_check({"directories": {"funannotate_db": str(folder)}})
    finally:
        folder.chmod(0o755)  # pytest must be able to remove the folder
    assert check.status == FAIL


def test_antismash_warns_about_the_download_into_every_new_output_folder(tmp_path):
    config = {"directories": {"output_dir": str(tmp_path / "out")}}
    assert preflight.antismash_check(config).status == WARN
    # An earlier start has already downloaded it into this output folder.
    make_files(tmp_path / "out/00.resources/antismash/databases")
    assert preflight.antismash_check(config).status == PASS


def test_an_incomplete_antismash_copy_fails(tmp_path):
    folder = make_files(tmp_path / "antismash", "clusterblast/")
    check = preflight.antismash_check({"directories": {"antismash_db": str(folder)}})
    assert check.status == FAIL and "pfam" in check.message


# ---------------------------------------------------------------------------- SignalP 6

def test_signalp_is_not_checked_when_it_is_off():
    # YAML reads an unquoted off as False.
    assert preflight.signalp_check({"parameters": {"signalp6": {"mode": False}}}) is None


def test_a_missing_signalp_archive_is_the_users_to_get():
    check = preflight.signalp_check({"parameters": {"signalp6": {"mode": "fast"}}})
    assert check.status == FAIL
    assert "licensed by DTU" in check.fix and "the user downloads" in check.fix


# -------------------------------------------------------------------------- GeneMark-ES

@pytest.mark.parametrize("answer, status", [
    (KEY_ACCEPTED, PASS),
    (KEY_EXPIRED, FAIL),
    ("License key \"~/.gm_key\" not found", FAIL),
    ("Key has expired", FAIL),                              # the operating system, not GeneMark
    ("sh: gmhmme3: command not found", FAIL),
    ("12 days remaining in the license period\n" + KEY_ACCEPTED, WARN),
    ("an answer of a later version", WARN),
])
def test_the_answer_of_genemarks_key_test(answer, status):
    assert preflight.read_genemark_answer(answer).status == status


def test_no_expiry_date_is_stated_for_an_accepted_key():
    check = preflight.read_genemark_answer(KEY_ACCEPTED)
    assert "expire" not in (check.message + check.fix) and "20" not in check.message


def genemark_config(folder):
    return {"directories": {"genemark_dir": str(folder)}, "parameters": {"genemark": {"mode": "auto"}}}


def test_the_key_is_tested_and_never_printed(tmp_path, home, capsys):
    (home / ".gm_key").write_text("1234567890 made-up key", encoding="utf-8")
    checks = preflight.genemark_checks(genemark_config(make_genemark(tmp_path / "gmes", KEY_ACCEPTED)))
    assert [check.status for check in checks] == [PASS, PASS]
    preflight.report(checks, "funflux", False)
    assert "1234567890" not in capsys.readouterr().out


def test_an_expired_key_stops_the_launch(tmp_path, home):
    make_files(home, ".gm_key")
    checks = preflight.genemark_checks(genemark_config(make_genemark(tmp_path / "gmes", KEY_EXPIRED)))
    assert by_name(checks, "GeneMark-ES licence key").status == FAIL


def test_a_missing_key_is_found_without_starting_genemark(tmp_path, home):
    checks = preflight.genemark_checks(genemark_config(make_genemark(tmp_path / "gmes", KEY_ACCEPTED)))
    assert "there is no ~/.gm_key" in by_name(checks, "GeneMark-ES licence key").message


def test_genemark_with_the_computers_own_perl_warns(tmp_path, home):
    folder = make_genemark(tmp_path / "gmes", KEY_ACCEPTED, first_line="#!/usr/bin/perl")
    check = by_name(preflight.genemark_checks(genemark_config(folder)), "GeneMark-ES")
    assert check.status == WARN and "change_path_in_perl_scripts.pl" in check.fix


@pytest.mark.parametrize("config", [
    {}, {"directories": {"genemark_dir": "/anywhere"}, "parameters": {"genemark": {"mode": False}}}])
def test_genemark_is_not_checked_when_it_takes_no_part(config):
    assert preflight.genemark_checks(config) == []


# ------------------------------------------------------- the samples and the output folder

@pytest.mark.parametrize("mode, samples", [
    ("illumina", {"A1", "B2"}), ("longread", {"B2", "C3"}), ("hybrid", {"A1", "B2", "C3"}), ("contigs", {"D4"})])
def test_samples_come_from_the_input_names_of_the_mode(tmp_path, mode, samples):
    make_files(tmp_path / "short", "A1_R1.fastq.gz", "A1_R2.fastq.gz", "B2_R1.fq", "B2_R2.fq", "notes.txt")
    make_files(tmp_path / "long", "B2_ont.fastq.gz", "C3_pacbio.fastq.gz")
    make_files(tmp_path / "genomes", "D4.fasta")
    config = {"mode": mode, "input": {"illumina_dir": str(tmp_path / "short"), "longread_dir": str(tmp_path / "long"),
                                      "contigs_dir": str(tmp_path / "genomes")}}
    assert preflight.find_samples(config) == samples


def test_a_name_that_cannot_be_a_locus_tag_only_warns():
    checks = preflight.sample_checks({"mode": "contigs"}, {"GOOD1", "my_long_sample_name"})
    assert by_name(checks, "samples").status == PASS
    check = by_name(checks, "sample names")
    assert check.status == WARN and "my_long_sample_name" in check.message and "GOOD1" not in check.message


def make_finished_sample(output, sample):
    """What every finished sample of FunFlux 2.2.0 keeps, as far as the check for a cleaned folder looks."""
    make_files(output / "04.annotation" / sample, ".cleanup_complete.txt", "funannotate/annotate_misc/iprscan.xml",
               "funannotate/predict_misc/proteins.combined.fa")


def test_a_cleaned_output_folder_is_refused(tmp_path):
    output = tmp_path / "out"
    make_finished_sample(output, "A1")
    assert preflight.cleaned_samples(output) == []
    # What clean_funflux_output.sh --run does to these files.
    (output / "04.annotation/A1/funannotate/annotate_misc/iprscan.xml").unlink()
    (output / "04.annotation/A1/funannotate/predict_misc/proteins.combined.fa").unlink()
    [check] = preflight.output_checks({"directories": {"output_dir": str(output)}}, "directories.output_dir", {"A1"})
    assert check.status == FAIL and "new output folder" in check.fix


def test_the_room_needed_counts_what_is_still_to_do(tmp_path, monkeypatch):
    """Three samples: one finished, one started, one new. Only the last two need room."""
    output = tmp_path / "out"
    make_finished_sample(output, "DONE")
    make_files(output / "02.assembly/STARTED")
    asked = []

    def record_the_request(path, need, what):
        asked.append(need)
        return Check(what, PASS, "enough")

    monkeypatch.setattr(preflight, "check_free_space", record_the_request)
    config = {"mode": "hybrid", "directories": {"output_dir": str(output), "antismash_db": "/a/copy"}}
    preflight.output_checks(config, "directories.output_dir", {"DONE", "STARTED", "NEW"})
    assert asked == [preflight.OUTPUT_GB_PER_SAMPLE["hybrid"] + preflight.STARTED_SAMPLE_GB]


# ------------------------------------------------------------------------------ TMPDIR

def test_a_relative_tmpdir_is_measured_from_the_launch_folder(tmp_path, monkeypatch):
    launch_folder = tmp_path / ("a" * 80)
    make_files(launch_folder, "tmp/")
    monkeypatch.chdir(launch_folder)
    monkeypatch.setattr(preflight, "REPO_ROOT", launch_folder)
    monkeypatch.setenv("TMPDIR", "tmp")
    [check] = preflight.tmpdir_checks(75)
    assert check.status == FAIL and "limit 75" in check.message


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write everywhere")
def test_a_tmpdir_you_cannot_write_in_fails(tmp_path, monkeypatch):
    folder = make_files(tmp_path / "locked")
    folder.chmod(0o555)
    monkeypatch.setenv("TMPDIR", str(folder))
    [check] = preflight.tmpdir_checks(None)
    folder.chmod(0o755)
    assert check.status == FAIL and check.name == "TMPDIR writable"


# -------------------------------------------------------------------- the script as a whole

def test_a_complete_set_of_databases_passes_from_the_command_line(tmp_path, capsys):
    interproscan = make_files(tmp_path / "interproscan", "interproscan.sh", "interproscan-5.jar", "data/")
    (interproscan / "interproscan.sh").chmod(0o755)
    folders = {
        "blast_db": make_blast_db(tmp_path / "nt"),
        "eggnog_db": make_files(tmp_path / "eggnog", "eggnog.db", "eggnog_proteins.dmnd", "eggnog.taxa.db"),
        "funannotate_db": make_funannotate_db(tmp_path / "db", stored_folder=tmp_path / "db"),
        "antismash_db": make_files(tmp_path / "antismash", *[f"{name}/" for name in preflight.ANTISMASH_FOLDERS]),
    }
    config = {"mode": "illumina", "directories": {key: str(folder) for key, folder in folders.items()},
              "files": {"iprscan": str(interproscan / "interproscan.sh")}}
    path = tmp_path / "run.yaml"
    path.write_text(json.dumps(config), encoding="utf-8")  # JSON is valid YAML
    assert preflight.main(["--config", str(path), "--databases-only"]) == 0
    assert "InterProScan" in capsys.readouterr().out


def test_the_empty_template_config_gives_failures_not_a_crash(capsys):
    template = preflight.REPO_ROOT / "config/config.yaml"
    assert preflight.main(["--config", str(template), "--databases-only"]) == 2
    assert "directories.eggnog_db" in capsys.readouterr().out

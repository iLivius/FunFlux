# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import gzip
import json
from collections import namedtuple
from pathlib import Path
from types import SimpleNamespace

import preflight_lib as pl
import pytest

Usage = namedtuple("Usage", "total used free")
GB = 1024**3


def test_exit_code_and_text():
    checks = [pl.Check("disk", pl.PASS, "200.0 GB free"),
              pl.Check("TMPDIR", pl.FAIL, "too long (94 > 75)", fix="use a shorter TMPDIR")]
    assert pl.exit_code([]) == 0 and pl.exit_code(checks[:1]) == 0
    assert pl.exit_code([pl.Check("m", pl.WARN, "x")]) == 1 and pl.exit_code(checks) == 2
    assert pl.render_text(checks).splitlines() == [
        "PASS  disk: 200.0 GB free", "FAIL  TMPDIR: too long (94 > 75)",
        "      fix: use a shorter TMPDIR", "1 passed, 0 warnings, 1 failures"]


def test_render_json():
    data = json.loads(pl.render_json([pl.Check("a", pl.WARN, "m", "f")], "metaflux"))
    assert data["workflow"] == "metaflux" and data["template_version"] == "0.2.1"
    assert data["checks"] == [{"name": "a", "status": "WARN", "message": "m", "fix": "f"}]
    assert data["summary"] == {"pass": 0, "warn": 1, "fail": 0}


def test_machine_facts_round_trip(config_dir):
    assert pl.load_machine_facts() == {}
    facts = {"protected_roots": ["/data/db"], "tmpdir": "/data/tmp"}
    assert pl.save_machine_facts(facts) == config_dir / "machine.json"
    assert pl.load_machine_facts() == facts


def test_malformed_machine_facts(config_dir):
    config_dir.mkdir()
    (config_dir / "machine.json").write_text("{not json")
    facts, problem = pl.check_machine_facts()
    assert facts == {} and problem.status == pl.FAIL and "machine.json" in problem.message


def test_dotted_get():
    assert pl.dotted_get({"a": {"b": 3}}, "a.b") == 3
    assert pl.dotted_get({"a": {}}, "a.b", "x") == "x"


@pytest.mark.parametrize("free_gb,status", [(50, "FAIL"), (110, "WARN"), (200, "PASS")])
def test_check_free_space(monkeypatch, tmp_path, free_gb, status):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, free_gb * GB))
    check = pl.check_free_space(tmp_path / "not/yet/created", 100, "output disk")
    assert check.status == status and f"{free_gb:.1f}" in check.message


@pytest.mark.parametrize("total,warn,status", [(31, None, "FAIL"), (250, 225, "PASS"), (128, 225, "WARN")])
def test_check_memory(monkeypatch, total, warn, status):
    monkeypatch.setattr(pl, "read_meminfo_total_gb", lambda: float(total))
    assert pl.check_memory(64, warn).status == status


def test_check_tmpdir(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    long_dir = tmp_path / ("x" * 80)
    long_dir.mkdir()
    monkeypatch.setenv("TMPDIR", str(long_dir))
    assert pl.check_tmpdir(75, 4).status == "FAIL" and "75" in pl.check_tmpdir(75, 4).message
    monkeypatch.setenv("TMPDIR", str(tmp_path / "missing"))
    assert "falls back to /tmp" in pl.check_tmpdir(None, 4).message
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    assert pl.check_tmpdir(None, 4).status == "PASS"


def test_check_repo_root(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    assert pl.check_repo_root(tmp_path / "BacFlux").status == "WARN"


def test_check_paths_exist(tmp_path):
    (tmp_path / "gtdb/metadata").mkdir(parents=True)
    (tmp_path / "gtdb/metadata/metadata.txt").write_text("VERSION_DATA=r232\n")
    checks = pl.check_paths_exist([
        ("GTDB", tmp_path / "gtdb", ["metadata/metadata.txt"]),
        ("Platon", tmp_path / "platon", ["mps.dmnd"]),
        ("GTDB skani", tmp_path / "gtdb", ["skani/database"])])
    assert [c.status for c in checks] == ["PASS", "FAIL", "FAIL"]
    assert "skani/database" in checks[2].message


def test_fastq_header_tag(tmp_path):
    header = "@r1 runid=x basecall_model_version_id=dna_r9.4.1_e8_hac@v3.3 ch=1\n"
    plain, packed = tmp_path / "s_ont.fastq", tmp_path / "s_ont.fastq.gz"
    plain.write_text(header + "ACGT\n+\n!!!!\n" + "\x00garbage")
    with gzip.open(packed, "wt") as handle:
        handle.write(header + "ACGT\n+\n!!!!\n")
    assert pl.fastq_header_tag(plain) == pl.fastq_header_tag(packed) == "dna_r9.4.1_e8_hac@v3.3"
    (tmp_path / "sra.fastq").write_text("@SRR30870266.1 1 length=4\nACGT\n+\n!!!!\n")
    assert pl.fastq_header_tag(tmp_path / "sra.fastq") is None


def test_sample_reads(tmp_path):
    reads = tmp_path / "r.fastq"
    reads.write_text("".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(10)))
    assert list(pl.sample_reads(reads, 3)) == [("ACGT", "IIII")] * 3


def test_sample_reads_stops_at_a_truncated_record(tmp_path):
    reads = tmp_path / "r.fastq"
    reads.write_text("@r0\nACGT\n+\nIIII\n@r1\nACGT\n+\n")  # the last record lacks its quality line
    assert list(pl.sample_reads(reads, 5)) == [("ACGT", "IIII")]
    reads.write_text("@r0\nACGT\n")
    assert list(pl.sample_reads(reads, 5)) == []


def test_check_tmpdir_fails_when_it_is_a_file(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    afile = tmp_path / "tmp"
    afile.write_text("")
    monkeypatch.setenv("TMPDIR", str(afile))
    check = pl.check_tmpdir(None, 4)
    assert check.status == "FAIL" and "not a folder" in check.message


def test_machine_facts_read_errors_become_value_errors(config_dir, monkeypatch):
    config_dir.mkdir()
    path = config_dir / "machine.json"
    path.write_bytes(b'{"tmpdir": "\xff\xfe"}')
    with pytest.raises(ValueError, match="machine.json"):
        pl.load_machine_facts()
    path.write_text("{}")

    def refuse(self, *args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(pl.Path, "read_text", refuse)
    with pytest.raises(ValueError, match="machine.json"):
        pl.load_machine_facts()
    facts, problem = pl.check_machine_facts()
    assert facts == {} and problem.status == pl.FAIL and "machine.json" in problem.message


def test_check_command_and_snakemake(monkeypatch):
    assert pl.check_command("surely-not-a-command-xyz", "to test").status == "FAIL"
    monkeypatch.setattr(pl, "_snakemake_version", lambda: "9.23.1")
    assert pl.check_snakemake("9.14.6").status == "PASS"
    assert pl.check_snakemake("9.27.0").status == "FAIL"


# Final wave D1: file systems without an inode limit.

def test_check_free_inodes(monkeypatch, tmp_path):
    def statvfs(files, favail):
        return lambda path: SimpleNamespace(f_files=files, f_favail=favail)
    monkeypatch.setattr(pl.os, "statvfs", statvfs(0, 0))  # btrfs, ZFS
    check = pl.check_free_inodes(tmp_path, 1000, "output inodes")
    assert check.status == "PASS" and "no inode limit" in check.message
    monkeypatch.setattr(pl.os, "statvfs", statvfs(10**6, 500))
    assert pl.check_free_inodes(tmp_path, 1000, "output inodes").status == "FAIL"
    monkeypatch.setattr(pl.os, "statvfs", statvfs(10**6, 10**5))
    assert pl.check_free_inodes(tmp_path, 1000, "output inodes").status == "PASS"


# Final wave D2: arming the guard.

@pytest.mark.parametrize("facts", [None, {}, {"protected_roots": []}, {"protected_roots": "/data/db"},
                                   {"protected_roots": ["relative/db", ""]}])
def test_check_protected_roots_warns(config_dir, facts):
    if facts is not None:
        pl.save_machine_facts(facts)
    check = pl.check_protected_roots(pl.load_machine_facts())
    assert check.status == "WARN" and check.name == "protected roots"
    assert "protects no database or input folder until protected_roots lists them" in check.message
    assert "check-setup" in check.fix


def test_check_protected_roots_passes(config_dir):
    check = pl.check_protected_roots({"protected_roots": ["/data/db", "~/reads"]})
    assert check.status == "PASS" and "2 folder(s)" in check.message


def test_add_protected_roots(config_dir, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert pl.add_protected_roots(["db", str(tmp_path / "reads")]) == config_dir / "machine.json"
    assert pl.load_machine_facts() == {"protected_roots": [str(tmp_path / "db"), str(tmp_path / "reads")]}
    pl.save_machine_facts({"tmpdir": "/data/tmp", "protected_roots": ["/data/kraken2"]})
    pl.add_protected_roots(["/data/kraken2/", str(tmp_path / "reads"), "/data/kraken2", str(tmp_path / "reads")])
    assert pl.load_machine_facts() == {"tmpdir": "/data/tmp",
                                       "protected_roots": ["/data/kraken2", str(tmp_path / "reads")]}


def test_set_machine_facts_merges(config_dir):
    pl.save_machine_facts({"protected_roots": ["/data/db"], "other": 3})
    assert pl.set_machine_facts({"conda_prefix": "/data/conda"}) == config_dir / "machine.json"
    pl.set_machine_facts({"tmpdir": "/data/tmp"})
    assert pl.load_machine_facts() == {"protected_roots": ["/data/db"], "other": 3,
                                       "conda_prefix": "/data/conda", "tmpdir": "/data/tmp"}


@pytest.mark.parametrize("updates,word", [({"colour": "/data/x"}, "colour"), ({"tmpdir": "tmp"}, "tmp"),
                                          ({"tmpdir": "/ok", "conda_prefix": "rel/env"}, "rel/env")])
def test_set_machine_facts_rejects_an_unknown_key_and_a_relative_path(config_dir, updates, word):
    pl.save_machine_facts({"tmpdir": "/old"})
    with pytest.raises(ValueError, match=word):
        pl.set_machine_facts(updates)
    assert pl.load_machine_facts() == {"tmpdir": "/old"}


def test_set_machine_facts_normalizes(config_dir, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    pl.set_machine_facts({"conda_prefix": "~/envs/", "downloads_dir": "/data//dl/./"})
    assert pl.load_machine_facts() == {"conda_prefix": str(tmp_path / "envs"), "downloads_dir": "/data/dl"}


def test_remove_protected_roots(config_dir):
    pl.save_machine_facts({"tmpdir": "/t", "protected_roots": ["/data/a", "/data/b", "/data/c"]})
    assert pl.remove_protected_roots(["/data/b/", "/data/absent"]) == config_dir / "machine.json"
    assert pl.load_machine_facts() == {"tmpdir": "/t", "protected_roots": ["/data/a", "/data/c"]}
    pl.save_machine_facts({"tmpdir": "/t"})
    pl.remove_protected_roots(["/data/a"])
    assert pl.load_machine_facts() == {"tmpdir": "/t"}


@pytest.mark.parametrize("facts,sdm,status", [({}, "conda", "WARN"), ({"conda_prefix": "/data/conda"}, "conda", "PASS"),
                                              ({}, None, None), ({"conda_prefix": "/data/conda"}, "apptainer", None)])
def test_check_conda_prefix(facts, sdm, status):
    check = pl.check_conda_prefix(facts, sdm)
    if status is None:
        assert check is None
        return
    assert check.status == status and check.name == "conda_prefix"
    if status == "PASS":
        assert check.message == "conda_prefix: /data/conda"
    else:
        assert "first run builds every conda environment anew" in check.message
        assert check.fix == "record the shared conda folder with the check-setup skill"


@pytest.mark.parametrize("facts,paths", [({"protected_roots": "/data/db"}, ["/data/x"]), ({}, [" "])])
def test_add_protected_roots_refuses(config_dir, facts, paths):
    pl.save_machine_facts(facts)
    with pytest.raises(ValueError):
        pl.add_protected_roots(paths)
    assert pl.load_machine_facts() == facts


def test_check_inputs_protected(tmp_path):
    (tmp_path / "data/reads").mkdir(parents=True)
    (tmp_path / "repo").mkdir()
    (tmp_path / "repo/link").symlink_to(tmp_path / "data/reads")
    facts = {"protected_roots": [str(tmp_path / "data")]}
    config = {"reads": {"dir": "../data/reads"}, "more": {"dir": "local_reads"}, "linked": "link", "count": 3}
    checks = pl.check_inputs_protected(config, ["reads.dir", "more.dir", "linked", "count", "missing.key"],
                                       facts, tmp_path / "repo")
    assert [(c.name, c.status) for c in checks] == [
        ("input folder reads.dir", "PASS"), ("input folder more.dir", "WARN"), ("input folder linked", "PASS")]
    assert str(tmp_path / "repo/local_reads") in checks[1].message
    assert "add_protected_roots" in checks[1].fix and "agrees" in checks[1].fix
    assert [c.status for c in pl.check_inputs_protected(config, ["reads.dir"], {}, tmp_path / "repo")] == ["WARN"]


# Residual fix R2: a protected folder that is or contains the repository blocks every edit in it.

def make_repo(tmp_path):
    repo = tmp_path / "work/ToyFlux"
    repo.mkdir(parents=True)
    return repo


def test_add_protected_roots_refuses_a_folder_that_holds_the_repository(config_dir, tmp_path, monkeypatch):
    repo = make_repo(tmp_path)
    (tmp_path / "alias").symlink_to(tmp_path / "work")
    monkeypatch.chdir(repo)
    for path in (".", str(repo), str(tmp_path / "work"), str(tmp_path / "alias")):
        with pytest.raises(ValueError, match="block every edit in the repository") as refused:
            pl.add_protected_roots([str(tmp_path / "data"), path], repo=".")
        assert "data folder itself" in str(refused.value)
        assert not (config_dir / "machine.json").exists()
    pl.save_machine_facts({"protected_roots": ["/data/db"]})
    with pytest.raises(ValueError, match="is or contains the repository"):
        pl.add_protected_roots([str(tmp_path / "work")], repo=repo)
    assert pl.load_machine_facts() == {"protected_roots": ["/data/db"]}


def test_add_protected_roots_beside_the_repository(config_dir, tmp_path):
    repo = make_repo(tmp_path)
    paths = [str(tmp_path / "data/db"), str(tmp_path / "work/Toy"), str(repo / "resources/db")]
    pl.add_protected_roots(paths, repo=repo)
    assert pl.load_machine_facts() == {"protected_roots": paths}


def test_check_protected_roots_warns_when_a_root_holds_the_repository(config_dir, tmp_path):
    repo = make_repo(tmp_path)
    for held in (repo, tmp_path / "work"):
        check = pl.check_protected_roots({"protected_roots": [str(tmp_path / "data"), str(held)]}, repo=repo)
        assert (check.name, check.status) == ("protected roots", "WARN")
        assert f"the protected root {held} is or contains the repository {repo}" in check.message
        assert "blocks every edit in the repository" in check.message
        assert "remove that entry from protected_roots" in check.fix and "remove_protected_roots" in check.fix
    elsewhere = [str(tmp_path / "data"), str(tmp_path / "work/Toy"), str(repo / "resources/db")]
    assert pl.check_protected_roots({"protected_roots": elsewhere}, repo=repo).status == "PASS"
    assert pl.check_protected_roots({"protected_roots": [str(tmp_path / "work")]}).status == "PASS"  # no repo


def test_check_inputs_protected_when_the_repository_lies_in_an_input_folder(tmp_path):
    repo = make_repo(tmp_path)
    facts = {"protected_roots": [str(tmp_path / "data")]}
    config = {"up": "..", "here": ".", "reads": str(tmp_path / "data/reads"), "more": "reads"}
    checks = pl.check_inputs_protected(config, ["up", "here", "reads", "more"], facts, repo)
    assert [(c.name, c.status) for c in checks] == [("input folder up", "WARN"), ("input folder here", "WARN"),
                                                    ("input folder reads", "PASS"), ("input folder more", "WARN")]
    for check, folder in zip(checks[:2], (tmp_path / "work", repo)):
        assert f"the repository {repo} lies in the input folder {folder}" in check.message
        assert "every edit in the repository" in check.message and "protect" not in check.fix
    assert "add_protected_roots" in checks[3].fix


def test_check_tmpdir_counts_bytes(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    folder = tmp_path / ("\u00e9" * 10)
    folder.mkdir()
    monkeypatch.setenv("TMPDIR", str(folder))
    assert pl.check_tmpdir(len(str(folder)), 4).status == "FAIL"


def test_check_tmpdir_takes_the_workflows_own_folder(monkeypatch, tmp_path):
    seen = []
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: seen.append(Path(p)) or Usage(1000 * GB, 0, 500 * GB))
    monkeypatch.setenv("TMPDIR", str(tmp_path / "missing"))
    later = tmp_path / "results" / "tmp"  # the workflow makes it during the run
    assert pl.check_tmpdir(None, 4, tmpdir=later).status == "PASS"
    assert seen == [tmp_path] and not later.exists()
    assert pl.check_tmpdir(10, 4, tmpdir=later).status == "FAIL"
    (tmp_path / "file").write_text("")
    assert pl.check_tmpdir(None, 4, tmpdir=tmp_path / "file" / "tmp").status == "FAIL"


def test_check_protected_roots_names_the_removing_function(config_dir, tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    check = pl.check_protected_roots({"protected_roots": [str(tmp_path)]}, repo=repo)
    assert "remove_protected_roots" in check.fix and "by hand" not in check.fix

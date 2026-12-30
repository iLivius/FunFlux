# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import ast
import json
import os
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path

import guard
import pytest

GUARD = Path(guard.__file__)


@pytest.fixture
def tree(tmp_path, monkeypatch):
    for folder in ("db/gtdb", "db/my folder", "reads", "out_done/04.annotation", "out_failed/tmp", "scratch"):
        (tmp_path / folder).mkdir(parents=True)
    for out, last in (("out_done", "exit 0 2026-11-16 10:00:00"), ("out_failed", "exit 1 2026-11-16 10:00:00")):
        record = tmp_path / out / "bioflux/runs/20261116-090000-x"
        record.mkdir(parents=True)
        (record / "status.txt").write_text(f"started 2026-11-16 09:00:00\n{last}\n")
    config = tmp_path / "cfg"
    config.mkdir()
    (config / "machine.json").write_text(json.dumps(
        {"protected_roots": [str(tmp_path / "db"), str(tmp_path / "reads")]}))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(config))
    return tmp_path


def run_guard(payload, *args):
    raw = payload if isinstance(payload, str) else json.dumps(payload)
    proc = subprocess.run([sys.executable, str(GUARD), *args], input=raw, capture_output=True, text=True,
                          check=False)
    return proc.returncode, proc.stdout, proc.stderr


def bash(command, cwd):
    return {"hook_event_name": "PreToolUse", "tool_name": "Bash", "cwd": str(cwd),
            "tool_input": {"command": command}}


def run_with_deadline(payload, *args, seconds=1, prelude="", limit=60):
    """Runs the hook's entry function (guard.run) in a fresh process with a deadline of seconds, the real alarm
    and its handler, and the hook JSON on stdin (None leaves stdin open). prelude runs after import guard. A call
    still running limit seconds after it started is killed, and the test fails."""
    code = "\n".join(["import sys", f"sys.path.insert(0, {str(GUARD.parent)!r})", "import guard", prelude,
                      f"sys.exit(guard.run(sys.argv[1:], {seconds}))"])
    with subprocess.Popen([sys.executable, "-c", code, *args], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as proc:
        try:
            if payload is not None:
                out, err = proc.communicate(json.dumps(payload), timeout=limit)
            else:  # only the deadline can end the read
                proc.wait(timeout=limit)
                out, err = proc.stdout.read(), proc.stderr.read()
        except subprocess.TimeoutExpired:
            proc.kill()  # else leaving the with block would wait for the call without a limit
            proc.communicate()
            pytest.fail(f"the deadline did not end the call within {limit} s, so it was killed")
        return proc.returncode, out, err


def run_all(calls):
    """The answers of calls (each a function that runs the hook), run at the same time."""
    with ThreadPoolExecutor(len(calls)) as pool:
        return list(pool.map(lambda call: call(), calls))


CASES = [
    ("rm in db", "rm -rf {t}/db/gtdb", True),
    ("relative rm after cd", "cd {t} && rm -rf db/gtdb", True),
    ("cleanup by path", "./workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through bash", "bash workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through sh -c", "sh -c 'clean_workdir.sh --run'", True),
    ("cleanup listing only", "workflow/scripts/clean_workdir.sh", False),
    ("find -delete", "find {t}/db -name '*.tmp' -delete", True),
    ("find -exec rm", "find {t}/db -name '*.tmp' -exec rm {{}} +", True),
    ("mv out of reads", "mv {t}/reads/s1_R1.fastq.gz {t}/scratch/", True),
    ("mv into db", "mv {t}/scratch/x {t}/db/", True),
    ("rsync --delete into db", "rsync -a --delete {t}/scratch/ {t}/db/", True),
    ("redirect into db", "echo x > {t}/db/version.txt", True),
    ("rm in finished output", "rm -rf {t}/out_done/04.annotation", True),
    ("rm in failed output", "rm -rf {t}/out_failed/tmp", True),
    ("rm in scratch", "rm -rf {t}/scratch", False),
    ("wrapper and assignment", "FOO=1 nice -n 19 rm -r {t}/db/gtdb", True),
    ("a descriptor above 9 after the command", "rm -rf {t}/db/gtdb 2000>/dev/null", True),
    ("a descriptor above 9 before the command", "2000>/dev/null rm -rf {t}/db/gtdb", True),
    ("a descriptor above 9 into db", "echo x 10>{t}/db/version.txt", True),
    ("glob in db", "rm {t}/db/*.k2d", True),
    ("quoted path with space", 'rm -rf "{t}/db/my folder"', True),
    ("reading is fine", "ls {t}/db; cat {t}/db/version.json | head", False),
    ("dry run is fine", "snakemake -n --configfile config/x.yaml", False),
]


@pytest.mark.parametrize("label,command,blocked", CASES, ids=[c[0] for c in CASES])
def test_bash_commands(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# How the guard reads bash beyond the cases above: comments, here-documents, line
# continuations, quoted operators, file descriptors, reserved words and wrapper options.
PARSING_CASES = [
    ("comment ends at the newline", "cd {t} # into the tree\nrm -rf db/gtdb", True),
    ("apostrophe in a comment", "# let's tidy up\nrm -rf {t}/db/gtdb", True),
    ("here-document body is not run", "cat > {t}/scratch/a.sh <<'EOF'\nrm -rf {t}/db\nEOF", False),
    ("command after a here-document", "cat > {t}/scratch/a.md <<'EOF'\nIt's done.\nEOF\nrm -rf {t}/db/gtdb", True),
    ("line continuation", "rm -rf \\\n{t}/db/gtdb", True),
    ("quoted > is not a redirection", "grep -c '>' {t}/reads/s1.fa", False),
    ("escaped find parentheses", "find {t}/db \\( -name a -o -name b \\) -delete", True),
    ("file descriptor is not a target", "cd {t}/db && rm -f {t}/scratch/x 2>/dev/null", False),
    ("number before a spaced >", "cd {t}/db && rm -rf 2018 >/dev/null", True),
    ("reserved word before rm", "if [ -d {t}/db ]; then rm -rf {t}/db/gtdb; fi", True),
    ("sudo option cluster", "sudo -Eu root rm -rf {t}/db", True),
    ("command substitution", "echo $(rm -rf {t}/db/gtdb)", True),
    ("cd inside sh -c stays there", "sh -c 'cd {t}/db'; rm -rf gtdb", False),
]


@pytest.mark.parametrize("label,command,blocked", PARSING_CASES, ids=[c[0] for c in PARSING_CASES])
def test_bash_parsing(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Reaching a protected place without naming a path inside it: through a parent, a glob or
# brace group that covers it, a wrapper, or a command that writes into it.
REACH_CASES = [
    ("rm the parent of db", "rm -rf {t}", True),
    ("rm * in the parent", "cd {t} && rm -rf *", True),
    ("glob prefix is an ancestor", "rm -rf {t}/d*", True),
    ("brace alternative names db", "rm -rf {t}/{{db,x}}", True),
    ("glob that cannot reach a place", "rm -f {t}/*.log", False),
    ("parent of a finished output", "rm -rf {t}/out*", True),
    ("mv the parent of reads", "mv {t} {t}.old", True),
    ("mv into a parent is fine", "mv {t}/scratch/x {t}/", False),
    ("find -delete from a parent", "find {t} -name '*.tmp' -delete", True),
    ("rsync --delete into a parent", "rsync -a --delete {t}/scratch/ {t}/", True),
    ("env options and assignments", "env -i FOO=1 rm -rf {t}/db/gtdb", True),
    ("env -C", "env -C {t}/db rm -rf gtdb", True),
    ("env -S", "env -S 'rm -rf {t}/db'", True),
    ("exec", "exec rm -rf {t}/db", True),
    ("eval", "eval 'rm -rf {t}/db/gtdb'", True),
    ("cd inside eval carries on", "eval cd {t}/db; rm -rf gtdb", True),
    ("zsh -c", "zsh -c 'rm -rf {t}/db'", True),
    ("dash -c", "dash -c 'rm -rf {t}/db'", True),
    ("ksh -c", "ksh -c 'rm -rf {t}/db'", True),
    ("cleanup through exec", "exec ./clean_workdir.sh --run", True),
    ("cp into db", "cp {t}/scratch/x {t}/db/", True),
    ("cp -t into db", "cp -t {t}/db {t}/scratch/x", True),
    ("cp out of db is fine", "cp {t}/db/version.json {t}/scratch/", False),
    ("install into reads", "install -m 644 {t}/scratch/x {t}/reads/x", True),
    ("ln into db", "ln -sf {t}/scratch/x {t}/db/x", True),
    ("ln pointing into db is fine", "ln -s {t}/db/gtdb {t}/scratch/gtdb", False),
    ("tee into db", "echo x | tee -a {t}/db/log", True),
    ("dd of= into reads", "dd if=/dev/zero of={t}/reads/x bs=1 count=1", True),
    ("dd reading reads is fine", "dd if={t}/reads/x of={t}/scratch/x", False),
    ("rsync --remove-source-files from reads", "rsync -a --remove-source-files {t}/reads/ {t}/scratch/", True),
    ("rsync copying reads is fine", "rsync -a {t}/reads/ {t}/scratch/", False),
]


@pytest.mark.parametrize("label,command,blocked", REACH_CASES, ids=[c[0] for c in REACH_CASES])
def test_bash_reach(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_parent_reason_names_the_place(tree):
    code, _, err = run_guard(bash(f"rm -rf {tree}", tree))
    expected = (f"{tree} contains {tree}/db, which BioFlux treats as read-only (database, input or run output). "
                "Ask the user; never delete or move it yourself.\n")
    assert (code, err) == (2, expected)


def test_symlink_into_db_is_blocked(tree):
    (tree / "scratch/link").symlink_to(tree / "db/gtdb")
    assert run_guard(bash(f"rm -rf {tree}/scratch/link/", tree))[0] == 2
    write = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/link/x.txt")}}
    assert run_guard(write)[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/scratch", tree)) == (0, "", "")  # rm -rf does not follow it


def test_symlinked_root_is_resolved(tree):
    (tree / "dblink").symlink_to(tree / "db")
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text(
        json.dumps({"protected_roots": [str(tree / "dblink")]}))
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 2


# Fix round 1: brace groups, folder destinations, rsync --remove-source-files on a parent,
# cd inside ( ) and $( ), and here-documents read by a shell. Each case runs from the tree or
# from a folder in it; place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
ROUND1_CASES = [
    ("brace group holding a path", "rm -rf {t}/{{db/gtdb,x}}", "", "db"),
    ("brace group starting the target", "rm -rf {{{t}/db,/tmp/x}}", "", "db"),
    ("brace group holding ..", "rm -rf {t}/scratch/{{..,y}}", "", "db"),
    ("brace sequence", "rm -rf {t}/db/{{1..3}}", "", "db"),
    ("brace alternatives in scratch", "rm -rf {t}/scratch/{{a,b}} {t}/{{x,y}}", "", None),
    ("cp -r into a parent folder", "cp -r {t}/scratch/db {t}/", "", "db"),
    ("cp -r -t a parent folder", "cp -r -t {t} {t}/scratch/db", "", "db"),
    ("cp -r of another name into a parent", "cp -r {t}/scratch/a {t}/", "", None),
    ("mv into an existing parent folder", "mv {t}/scratch/reads {t}", "", "reads"),
    ("install into a parent folder", "install {t}/scratch/reads {t}/", "", "reads"),
    ("plain rsync into db", "rsync -a {t}/scratch/ {t}/db/", "", "db"),
    ("rsync without a trailing slash into a parent", "rsync -a {t}/scratch/db {t}/", "", "db"),
    ("rsync with a trailing slash out of db", "rsync -a {t}/db/ {t}/scratch/copy/", "", None),
    ("rsync --remove-source-files on a parent", "rsync -a --remove-source-files {t}/ /x/", "", "db"),
    ("rsync --remove-source-files from scratch", "rsync -a --remove-source-files {t}/scratch/ /x/", "", None),
    ("cd inside ( ) stays there", "(cd /tmp && ls); rm -rf db/gtdb", "", "db"),
    ("cd inside $( ) stays there", "X=$(cd /tmp && pwd); rm -rf db/gtdb", "", "db"),
    ("cd into db inside ( ), rm gtdb from scratch", "(cd {t}/db && ls); rm -rf gtdb", "scratch", None),
    ("cd into db inside ( ), rm x from scratch", "(cd {t}/db && ls); rm -rf x", "scratch", None),
    ("cd inside (...)>file stays there", "(cd /tmp; ls)>{t}/scratch/o; rm -rf db/gtdb", "", "db"),
    ("process substitution keeps the folder", "diff <(ls) x; rm -rf db/gtdb", "", "db"),
    ("unbalanced ) keeps the folder", "cd {t}/scratch; ls ); rm -rf ../db/gtdb", "", "db"),
    ("cd inside ( ) around <( )", "(diff <(ls) x; cd /tmp); rm -rf db/gtdb", "", "db"),
    ("here-document read by bash", "bash <<'EOF'\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document piped into bash", "cat <<'EOF' | bash\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document written to a file", "cat > notes.txt <<'EOF'\nrm -rf {t}/db\nEOF", "", None),
    ("harmless here-document read by bash", "bash <<'EOF'\necho hi\nEOF", "", None),
]


@pytest.mark.parametrize("label,command,cwd,place", ROUND1_CASES, ids=[c[0] for c in ROUND1_CASES])
def test_round1(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


@pytest.fixture
def copy_tree(tree):
    """The tree plus a third root <t>/srv/db/kraken2; a download <t>/dl/db that holds kraken2,
    a new database <t>/dl/newdb that does not, and a scratch folder holding db/kraken2."""
    for path in ("srv/db/kraken2", "dl/db/kraken2", "dl/newdb", "scratch/db/kraken2"):
        (tree / path).mkdir(parents=True)
        (tree / path / "hash.k2d").write_text("x\n")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = json.loads(machine.read_text())["protected_roots"] + [str(tree / "srv/db/kraken2")]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return tree


# Final wave A1: a copy into the folder above a protected place overwrites the place when the
# source holds the same path, or may when the source cannot be inspected. place is the
# protected place the reason must name, or None when the command must pass silently.
COPY_CASES = [
    ("cp -r a folder into the parent of its twin", "cp -r {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync folder contents onto its twin", "rsync -av {t}/dl/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a folder into the parent of its twin", "rsync -av {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync scratch contents onto the tree", "rsync -a {t}/scratch/ {t}/", "db"),
    ("cp -r scratch/. onto the tree", "cp -r {t}/scratch/. {t}/", "db"),
    ("cp -rT onto the twin", "cp -rT {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp --no-target-directory onto the twin", "cp -r --no-target-directory {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp -r -t the parent of the twin", "cp -r -t {t}/srv {t}/dl/db", "srv/db/kraken2"),
    ("mv a folder into the parent of its twin", "mv {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("cp a source that does not exist yet", "cp -r {t}/dl/missing/. {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a pattern onto the twin", "rsync -a {t}/dl/d*/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync from another machine onto the twin", "rsync -a server:/data/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("cp -r a new database beside the root", "cp -r {t}/dl/newdb {t}/srv/", None),
    ("rsync a folder without the root's path onto the twin", "rsync -a {t}/dl/newdb/ {t}/srv/db/", None),
    ("cp -r newdb/. onto the twin", "cp -r {t}/dl/newdb/. {t}/srv/db", None),
    ("cp a file into the parent of the root", "cp {t}/dl/newdb/hash.k2d {t}/srv/db/", None),
    # m3.13: a pattern is read as the names it matches
    ("cp -r a pattern whose names lack the root's path", "cp -r {t}/dl/newdb/* {t}/srv/", None),
    ("cp -r a pattern whose names hold it", "cp -r {t}/dl/* {t}/srv/", "srv/db/kraken2"),
]


@pytest.mark.parametrize("label,command,place", COPY_CASES, ids=[c[0] for c in COPY_CASES])
def test_copy_one_level_up(copy_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=copy_tree), copy_tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{copy_tree}/{place}," in err, err


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root reads any folder")
def test_copy_from_an_unreadable_folder_is_blocked(copy_tree):
    locked = copy_tree / "dl/locked"
    locked.mkdir()
    locked.chmod(0)
    try:
        code, _, err = run_guard(bash(f"cp -r {locked}/. {copy_tree}/srv/db/", copy_tree))
    finally:
        locked.chmod(0o755)
    assert code == 2 and "cannot be read" in err, err


def test_running_and_failed_outputs_are_protected(tree):
    record = tree / "out_running/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    for out in ("out_running", "out_failed"):  # no exit line yet; exit 1
        for command in (f"rm -rf {tree}/{out}", f"rm -rf {tree}/{out}/tmp"):
            code, _, err = run_guard(bash(command, tree))
            assert code == 2 and f"{tree}/{out}," in err, err
        edit = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / out / "notes.txt")}}
        code, _, err = run_guard(edit)
        assert code == 2 and "read-only" in err, err


# Final wave A3: wrappers, pushd and popd, in-place compressors, sed -i, extraction,
# downloads and Snakemake's own deletes. Each runs from a folder in the tree (cwd).
GAP_CASES = [
    ("conda run a clean-up script", "conda run -n x bash clean_workdir.sh --run", "", True),
    ("conda run rm", "conda run -n x rm -rf {t}/db", "", True),
    ("conda run --cwd", "conda run --cwd {t}/db -n x rm -rf gtdb", "scratch", True),
    ("conda run --name= and flags", "conda run --name=x --no-capture-output --live-stream rm -rf {t}/db/gtdb", "", True),
    ("mamba run a clean-up script", "mamba run -n x bash clean_workdir.sh --run", "", True),
    ("mamba run rm", "mamba run -p {t}/scratch/env rm -rf {t}/db", "", True),
    ("micromamba run rm", "micromamba run -n x --debug-wrapper-scripts rm -rf {t}/reads", "", True),
    ("conda run rm in scratch is fine", "conda run -n x rm -rf {t}/scratch/tmp", "", False),
    ("pushd, then rm", "pushd {t}; rm -rf db", "scratch", True),
    ("popd on an empty stack stays", "popd; rm -rf db", "", True),
    ("popd goes back", "pushd {t}/db && popd && rm -rf gtdb", "scratch", False),
    ("popd goes back one folder", "pushd {t}/scratch; pushd {t}; popd; rm -rf db", "", False),
    ("pushd inside ( ) stays there", "(pushd {t}); rm -rf db", "scratch", False),
    ("gunzip reads", "gunzip {t}/reads/s1_R1.fastq.gz", "", True),
    ("gzip reads", "gzip {t}/reads/s1_R1.fastq", "", True),
    ("pigz -d reads", "pigz -d -p 8 {t}/reads/s1_R1.fastq.gz", "", True),
    ("unpigz reads", "unpigz {t}/reads/s1_R1.fastq.gz", "", True),
    ("bgzip in db", "bgzip -@ 4 {t}/db/variants.vcf", "", True),
    ("bgzip -l is a level", "bgzip -l 9 {t}/db/variants.vcf", "", True),
    ("xz in db", "xz -T 4 {t}/db/table.tsv", "", True),
    ("unxz in db", "unxz {t}/db/table.tsv.xz", "", True),
    ("bzip2 -k in db", "bzip2 -k {t}/db/table.tsv", "", True),
    ("bunzip2 in db", "bunzip2 {t}/db/table.tsv.bz2", "", True),
    ("zstd --rm in db", "zstd --rm {t}/db/table.tsv", "", True),
    ("unzstd in db", "cd {t}/db && unzstd table.tsv.zst", "", True),
    ("gzip -r on a parent", "gzip -r {t}", "", True),
    ("gzip -c to scratch", "gzip -c {t}/reads/s1_R1.fastq > {t}/scratch/x.gz", "", False),
    ("pigz -l and gzip -t only read", "pigz -l {t}/reads/a.gz && gzip -t {t}/reads/a.gz", "", False),
    ("gunzip -dc to a pipe", "gunzip -dc {t}/reads/a.gz | head", "", False),
    ("gzip -c into db", "gzip -c {t}/scratch/x > {t}/db/x.gz", "", True),
    ("sed -i", "sed -i 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i.bak -e", "sed -i.bak -e 's/a/b/' {t}/db/version.txt", "", True),
    ("sed --in-place", "sed --in-place -E 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i on a relative file", "sed -i -e s/a/b/ version.txt", "db", True),
    ("sed without -i only reads", "sed -n 1p {t}/db/version.txt", "", False),
    ("sed -i in scratch", "sed -i 's/a/b/' {t}/scratch/x.txt", "", False),
    ("tar -x -C db", "tar -xzf {t}/scratch/a.tar.gz -C {t}/db", "", True),
    ("tar --directory=", "tar --extract --file=a.tar --directory={t}/db", "scratch", True),
    ("tar old style in db", "tar xzf {t}/scratch/a.tar.gz", "db", True),
    ("tar -x in reads", "tar -x -f {t}/scratch/a.tar", "reads", True),
    ("tar -x -C scratch", "tar -xzf a.tar.gz -C {t}/scratch", "", False),
    ("tar -t in db only lists", "tar -tzf a.tar.gz", "db", False),
    ("tar -xO to stdout", "tar -xOzf {t}/db/a.tar.gz member | head", "db", False),
    ("unzip -d db", "unzip -o {t}/scratch/x.zip -d {t}/db", "", True),
    ("unzip in db", "unzip -q x.zip", "db", True),
    ("unzip -d scratch", "unzip {t}/db/x.zip -d {t}/scratch", "", False),
    ("unzip -l in db only lists", "unzip -l x.zip", "db", False),
    ("wget -O into db", "wget -O {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("wget -P into db", "wget -q -P {t}/db https://example.org/x.tar.gz", "", True),
    ("wget in db", "wget https://example.org/x.tar.gz", "db", True),
    ("wget -O into scratch", "wget -O {t}/scratch/x.tar.gz https://example.org/x.tar.gz", "db", False),
    ("wget -O - to a pipe", "wget -qO- https://example.org/x | head", "db", False),
    ("curl -o into db", "curl -fsSL -o {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("curl -O in db", "curl -O https://example.org/x.tar.gz", "db", True),
    ("curl -o into scratch", "curl -o {t}/scratch/x https://example.org/x", "db", False),
    ("curl to stdout", "curl -s https://example.org/x | head", "db", False),
    ("snakemake --delete-all-output", "snakemake --delete-all-output --cores 1", "", True),
    ("snakemake --delete-temp-output", "snakemake -n --delete-temp-output", "", True),
    ("abbreviated --delete-all", "snakemake --delete-all --cores 1", "", True),
    ("python -m snakemake --delete-all-output", "python -u -m snakemake --delete-all-output", "", True),
    ("launch.py -- --delete-all-output", "python tools/launch.py --config c.yaml --name x -- --delete-all-output", "", True),
    ("conda run snakemake --delete-temp-output", "conda run -n x snakemake --delete-temp-output", "", True),
    ("snakemake dry run", "snakemake -n --cores 1", "", False),
    ("launch.py dry run", "python tools/launch.py --config c.yaml --name x --dry-run", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", GAP_CASES, ids=[c[0] for c in GAP_CASES])
def test_everyday_forms(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Residual fix R3: bgzip -o, and zstd or unzstd -o without --rm, keep their input files, so only
# the -o file is a write. place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
OUTPUT_CASES = [
    ("zstd -d -o out of db", "zstd -d -o /tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("bgzip -d -o out of db", "bgzip -d -o /tmp/v.vcf {t}/db/v.vcf.gz", None),
    ("zstd -o= out of db", "zstd -d -o=/tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("unzstd -o out of reads", "unzstd -o /tmp/s1.fastq {t}/reads/s1.fastq.zst", None),
    ("bgzip --output and --output= out of db",
     "bgzip -d --output /tmp/v.vcf {t}/db/v.vcf.gz; bgzip -d --output=/tmp/w.vcf {t}/db/w.vcf.gz", None),
    ("zstd --rm -o deletes its input", "zstd -d --rm -o /tmp/x {t}/db/x.zst", "db"),
    ("bgzip -o into db", "bgzip -d -o {t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("bgzip -oFILE into db", "bgzip -d -o{t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("zstd -o= into reads", "zstd -o={t}/reads/s1.fastq.zst /tmp/s1.fastq", "reads"),
]


@pytest.mark.parametrize("label,command,place", OUTPUT_CASES, ids=[c[0] for c in OUTPUT_CASES])
def test_compressor_output_keeps_the_input(tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


def test_snakemake_deletes_leave_it_to_the_user(tree):
    code, _, err = run_guard(bash("snakemake --delete-all-output", tree))
    assert code == 2 and "--delete-all-output" in err and "user's job" in err


def test_symlink_before_dotdot_is_resolved(tree):
    (tree / "scratch/link2").symlink_to(tree / "db/gtdb")
    for command in (f"rm -rf {tree}/scratch/link2/../x", f"cd {tree}/scratch/link2 && rm -rf ../x"):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and f"{tree}/db," in err, err
    # bash's cd is logical, so cd link2/.. lands in scratch and rm -rf x stays there
    assert run_guard(bash(f"cd {tree}/scratch/link2/.. && rm -rf x", tree)) == (0, "", "")


def test_edit_inside_db_is_blocked(tree):
    payload = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / "db/notes.txt")}}
    code, _, err = run_guard(payload)
    assert code == 2 and "read-only" in err


def test_write_elsewhere_is_allowed(tree):
    payload = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    assert run_guard(payload)[0] == 0


@pytest.mark.parametrize("raw", ["not json", "{}", '{"tool_name": "Read", "tool_input": {}}',
                                 '{"tool_name": "Bash", "tool_input": {}}'])
def test_unexpected_input_fails_open(tree, raw):
    code, _, err = run_guard(raw)
    assert code == 0 and "Traceback" not in err


def test_input_nested_too_deeply_still_fails_open(tree):
    # Task 10c, B2: a RecursionError blocks only inside the checks; one while the hook reads its input is a problem
    # with that input, which allows the call. Python 3.14 goes by the real stack size: with a big one (as on GitHub's
    # runners) it reads all of this input and finds it unfinished, which allows the call with the other message.
    code, out, err = run_guard("[" * 100000)
    assert (code, out) == (0, "") and err.count("\n") == 1
    assert err.startswith(("guard: internal error RecursionError(", "guard: the hook input is not JSON"))


def test_malformed_machine_facts_keeps_cleanup_protection(tree):
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text("{broken")
    assert run_guard(bash("bash clean_workdir.sh --run", tree), "--cleanup-script", "clean_workdir.sh")[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 0


def test_config_reminder(tree):
    payload = {"hook_event_name": "PostToolUse", "tool_name": "Edit", "cwd": str(tree),
               "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    code, out, err = run_guard(payload, "--config-reminder")
    assert code in (0, 2) and "snakemake -n --configfile" in out + err
    payload["tool_input"]["file_path"] = str(tree / "scratch/notes.txt")
    assert run_guard(payload, "--config-reminder")[:2] == (0, "")


def test_settings_command_line_runs_the_guard(tree):
    settings = json.loads((GUARD.parents[1] / "settings.json").read_text())
    bash_hook = settings["hooks"]["PreToolUse"][0]
    assert bash_hook["matcher"] == "Bash"
    command = bash_hook["hooks"][0]["command"]
    # A filled settings.json names the workflow's own clean-up scripts, or none: run the first one, else
    # delete inside a protected root.
    names = [value for option, value in pairwise(shlex.split(command)) if option == "--cleanup-script"]
    blocked = f"bash {shlex.quote(names[0])} --run" if names else f"rm -rf {tree}/db/gtdb"
    env = dict(os.environ, CLAUDE_PROJECT_DIR=str(GUARD.parents[2]))
    proc = subprocess.run(["sh", "-c", command], input=json.dumps(bash(blocked, tree)),
                          capture_output=True, text=True, env=env, check=False)
    # Task 10c, S4: the guard's own message, as python3 exits 2 too when it cannot open the file
    message = (guard.CLEANUP_MESSAGE.format(name=names[0]) if names else
               guard.INSIDE_MESSAGE.format(target=f"{tree}/db/gtdb", place=f"{tree}/db"))
    assert (proc.returncode, proc.stderr) == (2, message + "\n"), proc.stderr


def test_settings_give_each_guard_hook_a_timeout():
    # Task 10c, B4: past the hook's timeout Claude Code runs the call unchecked, so each entry that runs the guard
    # sets it to twice DEADLINE_SECONDS (the default may differ), which leaves half of it as margin.
    settings = json.loads((GUARD.parents[1] / "settings.json").read_text())
    entries = [hook for groups in settings["hooks"].values() for group in groups for hook in group["hooks"]
               if "/.claude/hooks/guard.py" in hook["command"]]
    assert [hook.get("timeout") for hook in entries] == [2 * guard.DEADLINE_SECONDS] * 3 == [60] * 3


# Template 0.2, fail-open gaps: commands that exited 0 although they delete or write inside a
# protected place, or made the guard raise (a raising hook allows the call).

def test_long_brace_words_finish_in_time(tree):
    # m3.14: 1,020 characters with 980 braces (972 unpaired, then eight {a,b}) took about 11 s,
    # and a hook killed at its timeout cannot block; paired braces without a comma cost about as
    # much (three words of 1,024 characters took about 11 s).
    unpaired = "db/gtdb/" + "{" * 972 + "{a,b}" * 8
    paired = "db/" + "{,}" * 8 + "{" * 500 + "}" * 497
    assert (len(unpaired), unpaired.count("{"), len(paired)) == (1020, 980, 1024)
    for words in (unpaired, " ".join([paired] * 3)):
        start = time.monotonic()
        code, _, err = run_guard(bash(f"rm -rf {words}", tree))
        assert time.monotonic() - start < 5
        assert code == 2 and f"{tree}/db," in err, err


def test_brace_work_budget_covers_the_whole_command(tree):
    # m3.14: once the command's brace expansions have made BRACE_WORK_LIMIT words, a word is
    # checked as a glob over the part before its first brace.
    eight = "{a,b}" * 8  # makes 510 words, keeps 256
    words = [f"scratch/{eight}"] * 20 + ["db/{x,y}"]
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}, set(), [guard.SEARCH_BUDGET], set(), guard.BRACE_WORK_LIMIT]
    (expanded,) = guard._expand_words(words, budget)  # one list: both brace counts run out at the same word
    assert len(expanded) == 19 * 256 + 2 and expanded[-2:] == ["scratch/*", "db/*"]
    code, _, err = run_guard(bash("rm -rf " + " ".join(words), tree))
    assert code == 2 and f"{tree}/db," in err, err


def test_long_body_mark_is_not_a_body(tree):
    # m3.15: int() refuses more than 4,300 digits (Python >= 3.11), so a long mark made the guard raise.
    code, _, err = run_guard(bash(f"cat <{guard.BODY}{'1' * 5000}{guard.BODY}; rm -rf {tree}/db/gtdb", tree))
    assert code == 2 and f"{tree}/db," in err, err
    assert guard.BODY_MARK.fullmatch(guard.BODY + "1" * 9 + guard.BODY)
    assert guard.BODY_MARK.fullmatch(guard.BODY + "1" * 10 + guard.BODY) is None


# m3.16: a | after the ) or } that ends a group pipes the group's here-document into the shell.
GROUP_PIPE_CASES = [
    ("( ) | bash", "(cat <<'EOF') | bash\nrm -rf {t}/db\nEOF", True),
    ("{ } | bash", "{{ cat <<'EOF'; }} | bash\nrm -rf {t}/db\nEOF", True),
    ("( ) 2>/dev/null | bash", "(cat <<'EOF') 2>/dev/null | bash\nrm -rf {t}/db\nEOF", True),
    ("{ } 2>/dev/null | sh", "{{ cat <<'EOF'; }} 2>/dev/null | sh\nrm -rf {t}/db\nEOF", True),
    ("( ) | grep", "(cat <<'EOF') | grep rm\nrm -rf {t}/db\nEOF", False),
    ("{ } > file", "{{ cat <<'EOF'; }} > {t}/scratch/a.sh\nrm -rf {t}/db\nEOF", False),
]


@pytest.mark.parametrize("label,command,blocked", GROUP_PIPE_CASES, ids=[c[0] for c in GROUP_PIPE_CASES])
def test_pipe_after_a_group(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# m3.19: a case pattern and its ) are neither a command nor the end of a subshell. Each runs
# from a folder in the tree (cwd).
CASE_CASES = [
    ("cd in a subshell after a case", "(case x in x) echo;; esac; cd /tmp); rm -rf db/gtdb", "", True),
    ("patterns with ( and |", "(case x in (a|b) echo;; c) echo;; esac; cd /tmp); rm -rf db/gtdb", "", True),
    ("a pattern named cd", "case x in\ncd) echo;;\nesac\nrm -rf db/gtdb", "", True),
    ("lines ending in ; and a subshell",
     "case $1 in\n  build) echo building;\n    (cd /tmp && make)\n    ;;\nesac\nrm -rf db/gtdb", "", True),
    ("cd in a case carries on", "case x in x) cd {t}/db;; esac; rm -rf gtdb", "scratch", True),
    ("cd in a case in a subshell stays there", "(case x in x) cd {t}/db;; esac); rm -rf gtdb", "scratch", False),
    # a quoted case, in or esac is a plain word in bash, so what follows still runs
    ("a quoted case before a subshell", "\"case\" x in\n(rm -rf {t}/db)", "", True),
    ("a quoted case inside a subshell", "(cd /tmp; \"case\" x in\nfoo); rm -rf db/gtdb", "", True),
    ("an escaped case", "\\case x in\nrm -rf {t}/db\nls", "", True),
    ("a quoted esac", "(case x in a) ;; 'esac') ;; b) ;; esac; cd /tmp); rm -rf db/gtdb", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", CASE_CASES, ids=[c[0] for c in CASE_CASES])
def test_case_patterns(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Final review: backticks are looked into like $( ), whose command keeps the words after it, and
# find -exec shred (or rmdir, unlink) deletes what it finds. Each runs from a folder in the tree.
SUBSTITUTION_CASES = [
    ("rm in backticks", "echo `rm -rf {t}/db/gtdb`", "", True),
    ("rm in backticks in an assignment", "X=`rm -rf {t}/db/gtdb`", "", True),
    ("2> inside backticks", "X=`2>/dev/null rm -rf {t}/db/gtdb`", "", True),
    ("a comment in backticks ends at the backtick", "echo `ls # x`; rm -rf {t}/db/gtdb", "", True),
    ("words after backticks", "rm -rf `echo x` {t}/db/gtdb", "", True),
    ("words after $( )", "rm -rf $(echo x) {t}/db/gtdb", "", True),
    ("cp after $( )", "cp $(ls) {t}/db/", "", True),
    ("rm in <( )", "diff <(rm -rf {t}/db/gtdb) x", "", True),
    ("cd in backticks stays there", "X=`cd {t}/db`; rm -rf gtdb", "scratch", False),
    ("backticks in single quotes are text", "echo '`rm -rf {t}/db`'", "", False),
    ("ls in backticks", "echo `ls {t}/db` $(ls {t}/reads)", "", False),
    ("echo after $( ) only prints", "echo $(date) rm -rf {t}/db", "", False),
    ("find -exec shred", "find {t}/db -name '*.k2d' -exec shred -u {{}} +", "", True),
    ("find -execdir shred from a parent", "find {t} -execdir shred {{}} \\;", "", True),
    ("find -exec unlink", "find {t}/reads -type f -exec unlink {{}} \\;", "", True),
    ("find -exec shred in scratch", "find {t}/scratch -exec shred -u {{}} +", "", False),
    ("find -exec ls in db", "find {t}/db -exec ls -l {{}} +", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", SUBSTITUTION_CASES, ids=[c[0] for c in SUBSTITUTION_CASES])
def test_substitutions_and_find_exec(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Review fix round 1. A substitution standing as a whole word before the command can print
# nothing, so the words after it are the command; a folder it gives env -C, sudo -D or
# conda run --cwd is unknown, so the current one is kept. Text glued after its ) stays on its word.
# A redirection before case makes case a plain word. Each runs from a folder in the tree (cwd).
ROUND1_FIX_CASES = [
    ("$( ) before rm", "$(true) rm -rf {t}/db/gtdb", "", True),
    ("$( ) after ;", "ls; $(:) rm -rf {t}/db/gtdb", "", True),
    ("backticks before rm", "`true` rm -rf {t}/db/gtdb", "", True),
    ("two $( ) in one word", "$(true)$(true) rm -rf {t}/db/gtdb", "", True),
    ("env $( ) snakemake", "env $(cat .env) snakemake --delete-all-output", "", True),
    ("env $( ) clean-up script", "env $(grep -v '^#' .env | xargs) ./workflow/scripts/clean_workdir.sh --run", "", True),
    ("sudo $( ) rm", "sudo $(true) rm -rf {t}/db/gtdb", "", True),
    ("nice $( ) rm", "nice $(true) rm -rf {t}/db/gtdb", "", True),
    ("assignment and $( )", "X=1 $(true) rm -rf {t}/db/gtdb", "", True),
    ("eval $( ) rm", "eval $(true) rm -rf {t}/db/gtdb", "", True),
    ("env -C $( )", "env -C $(pwd) rm -rf db/gtdb", "", True),
    ("sudo -D $( )", "sudo -D $(pwd) rm -rf db/gtdb", "", True),
    ("conda run --cwd $( )", "conda run --cwd $(pwd) -n x rm -rf db/gtdb", "", True),
    ("bash $( ) script", "bash $(true) clean_workdir.sh --run", "", True),
    ("sh -c after $( )", "sh -c $(true) 'rm -rf {t}/db/gtdb'", "", True),
    ("python $( ) -m snakemake", "python $(true) -m snakemake --delete-all-output", "", True),
    ("a value from $( ) is a value", "timeout $(echo 5) rm -rf {t}/db/gtdb", "", True),
    ("$( ) glued before rm", "$(true)rm -rf {t}/db/gtdb", "", True),
    ("backticks glued before rm", "`true`rm -rf {t}/db/gtdb", "", True),
    ("sudo $( ) glued before rm", "sudo $(true)rm -rf {t}/db/gtdb", "", True),
    ("env $( ) glued before snakemake", "env $(true)snakemake --delete-all-output", "", True),
    ("bash $( ) glued before a script", "bash $(true)clean_workdir.sh --run", "", True),
    ("python $( ) glued before launch.py", "python $(true)launch.py -- --delete-all-output", "", True),
    ("$( ) glued before --run", "clean_workdir.sh $(true)--run", "", True),
    ("$( ) glued before cd", "$(true)cd {t}/db; rm -rf gtdb", "scratch", True),
    ("$( ) before ls", "$(true) ls {t}/db", "", False),
    ("env -C $( ) ls", "env -C $(pwd) ls", "", False),
    ("$( )/* from scratch", "rm -rf $(pwd)/*", "scratch", False),
    ("backticks/* from scratch", "rm -rf `pwd`/*", "scratch", False),
    ("find $( )/ from scratch", "find $(pwd)/ -name '*.tmp' -delete", "scratch", False),
    ("text after $( ) inside db", "rm -rf {t}/db/$(date)x", "", True),
    ("a # after $( ) is no comment", "echo $(echo a)#b; rm -rf {t}/db/gtdb", "", True),
    ("> before case", "(>/dev/null case x in; rm -rf {t}/db/gtdb)", "", True),
    ("2> before case, then |", "(2>/dev/null case x in | rm -rf {t}/db/gtdb)", "", True),
    ("< before case, then a newline", "(</dev/null case x in\nrm -rf {t}/db/gtdb)", "", True),
    ("> before case in braces", "{{ >/dev/null case x in a | rm -rf {t}/db/gtdb; }}", "", True),
    ("> before case in $( )", "echo $(>/dev/null case x in; rm -rf {t}/db/gtdb)", "", True),
    ("a quoted case, unbalanced quote later", "(\"case\" x in; rm -rf {t}/db/gtdb)\necho \"", "", True),
    ("a dropped case keeps commands apart at |", "case x in a | rm -rf {t}/db/gtdb; ls", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", ROUND1_FIX_CASES, ids=[c[0] for c in ROUND1_FIX_CASES])
def test_review_round1(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_long_crafted_commands_finish_in_time(tree):
    # Review fix round 1: a run of reserved words before in, or of ) |, made the case-header and
    # pipe checks quadratic (19 s at 80 KB), and a hook killed at its timeout cannot block.
    forms = ["{ " * 20000 + " in" * 20000, "x" + " ) |" * 25000, "(" * 20000 + "x" + " ) |" * 20000]
    for command in forms:
        start = time.monotonic()
        run_guard(bash(command, tree))
        assert time.monotonic() - start < 5, command[:20]


# Template 0.2, false blocks and test gaps. m3.6: the values of truncate's and shred's options are
# no files. m3.12: rsync's operands on another machine are no local paths, while the local side of
# a copy from or to one is still checked. m3.9: rmdir, unlink, shred and truncate inside a root.
# Each runs from a folder in the tree (cwd).
OPTION_AND_REMOTE_CASES = [
    ("truncate -s 0 from db", "truncate -s 0 {t}/scratch/x.log", "db", False),
    ("truncate -r from db", "truncate -r version.txt {t}/scratch/x.log", "db", False),
    ("shred -n 3 from db", "shred -n 3 -u {t}/scratch/x", "db", False),
    ("shred --iterations and --random-source from db",
     "shred --iterations 3 --random-source /dev/urandom {t}/scratch/x", "db", False),
    ("rsync to user@host:/path from an output", "rsync -av 04.annotation/ user@host:/backup/", "out_done", False),
    ("rsync to host:path from db", "rsync -a {t}/scratch/x host:backup", "db", False),
    ("rsync to host::module from db", "rsync -a {t}/scratch/ host::module/x", "db", False),
    ("rsync --delete to rsync:// from db", "rsync -a --delete {t}/scratch/ rsync://host/module/", "db", False),
    ("rsync --remove-source-files from a host, in db",
     "rsync -a --remove-source-files host:/x/ {t}/scratch/", "db", False),
    ("rsync --remove-source-files to a host", "rsync -a --remove-source-files {t}/reads/ user@host:/x/", "", True),
    ("rsync from a host into db", "rsync -a host:/data/x {t}/db/", "", True),
    ("a colon after a slash is local", "rsync -a scratch/x db/a:b", "", True),
    ("rmdir in db", "rmdir {t}/db/gtdb", "", True),
    ("unlink in reads", "unlink {t}/reads/s1.fastq.gz", "", True),
    ("shred -n 3 -u in db", "shred -n 3 -u {t}/db/x", "", True),
    ("truncate -s 0 in reads", "truncate -s 0 {t}/reads/x", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", OPTION_AND_REMOTE_CASES,
                         ids=[c[0] for c in OPTION_AND_REMOTE_CASES])
def test_option_values_and_remote_operands(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_remote_source_cannot_be_inspected(copy_tree):
    # m3.12: a source on another machine is named as written, never joined to the working folder.
    code, _, err = run_guard(bash(f"rsync -a server:/data/db/ {copy_tree}/srv/db/", copy_tree / "scratch"))
    assert code == 2 and err.startswith("server:/data/db/ is on another machine, so the guard cannot tell"), err


@pytest.fixture
def glob_tree(tree):
    """The tree plus scratch/a.txt and scratch/sub, a staging folder <t>/stage that holds db and x.txt,
    and <t>/nested/sub/db."""
    (tree / "scratch/a.txt").write_text("x\n")
    (tree / "scratch/sub").mkdir()
    (tree / "stage/db").mkdir(parents=True)
    (tree / "stage/x.txt").write_text("x\n")
    (tree / "nested/sub/db").mkdir(parents=True)
    return tree


# m3.13: a pattern among a copy's sources is read as the names it matches, so it lands on a
# protected place only when one of them does. It stays a pattern when it matches nothing, or when
# a command other than cd, pushd or popd runs before the copy in the call: either may create a
# match before the copy runs. place is the protected place the reason must name, or None when
# the command must pass silently. Each runs from a folder in the tree (cwd).
GLOB_SOURCE_CASES = [
    ("cd, then mv * ..", "cd {t}/scratch && mv * ..", "", None),
    ("pushd >/dev/null, then mv * ..", "pushd {t}/scratch >/dev/null && mv * ..", "", None),
    ("a match an earlier command creates", "mkdir -p {t}/scratch/db/gtdb && cp -r {t}/scratch/* {t}/", "", "db"),
    ("a match created inside sh -c", "sh -c 'mkdir -p {t}/scratch/db && cp -r {t}/scratch/* {t}/'", "", "db"),
    ("a match created before sh -c", "mkdir -p {t}/scratch/db && sh -c 'cp -r {t}/scratch/* {t}/'", "", "db"),
    ("a match created in a substitution", "cp -r $(mkdir -p {t}/scratch/db) {t}/scratch/* {t}/", "", "db"),
    ("mv * .. from scratch", "mv * ..", "scratch", None),
    ("cp -r scratch/* into the tree", "cp -r {t}/scratch/* {t}/", "", None),
    ("rsync scratch/* into the tree", "rsync -a {t}/scratch/* {t}/", "", None),
    ("mv *.txt .. from stage", "mv *.txt ..", "stage", None),
    ("mv * .. from stage", "mv * ..", "stage", "db"),
    ("cp -r stage/* into the tree", "cp -r {t}/stage/* {t}/", "", "db"),
    ("cp -rt the tree stage/d?", "cp -rt {t} {t}/stage/d?", "", "db"),
    ("rsync the contents of stage/*/ into the tree", "rsync -a {t}/stage/*/ {t}/", "", None),
    ("rsync the contents of s*/ into the tree", "rsync -a s*/ .", "", "db"),
    ("a pattern that matches nothing yet", "mkdir -p {t}/new/db && mv {t}/new/* {t}/", "", "db"),
]


@pytest.mark.parametrize("label,command,cwd,place", GLOB_SOURCE_CASES, ids=[c[0] for c in GLOB_SOURCE_CASES])
def test_pattern_sources_are_read_as_their_names(glob_tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{glob_tree}/{place}," in err, err


def test_pattern_source_names_the_match_that_holds_the_path(copy_tree):
    code, _, err = run_guard(bash(f"cp -r {copy_tree}/dl/* {copy_tree}/srv/", copy_tree))
    assert code == 2 and err.startswith(f"{copy_tree}/dl/db holds kraken2, so copying or moving it"), err


def test_brace_fallbacks_see_absolute_alternatives(tree, monkeypatch):
    # m3.17 and Task 9's review: a word whose expansion is cut short (more than BRACE_LIMIT words,
    # longer than BRACE_WORD_LIMIT, or met after the command has made BRACE_WORK_LIMIT words) is
    # checked as a glob over the part before its first brace group, which a ${ does not start, and,
    # for a word that starts with a group, over the start its absolute alternatives share.
    monkeypatch.setenv("HOME", str(tree))
    many = ",".join(f"a{k}" for k in range(300))
    spent = " ".join(["x/{a,b}" * 8] * 20)  # 20 words of 256: the budget runs out in the 20th
    blocked = ["{" + f"{tree}/db," + many + "}",           # too many alternatives
               "{" + f"{tree}/db," + "x" * 1100 + "}",     # too long
               spent + " {" + f"{tree}/db/gtdb,x" + "}",   # after the budget
               "{~/db," + many + "}",                      # a ~ alternative
               "${HOME}/db/" + "y" * 1100 + "{a,b}"]       # too long, and not cut at ${
    for words in blocked:
        code, _, err = run_guard(bash(f"rm -rf {words}", tree / "scratch"))
        assert code == 2 and f"{tree}/db," in err, (words[:40], err)
    for words in ("{b," + many + "}", "{a,b}" + "y" * 1100, spent + " {a,b}"):  # all in scratch
        assert run_guard(bash(f"rm -rf {words}", tree / "scratch")) == (0, "", ""), words[:40]


# Task 9's review: a folder that a substitution gives cd or pushd is unknown, so the current folder
# is kept, as for env -C; quoted or not, and also with text glued to it. Each runs from a folder in
# the tree (cwd).
CD_SUBSTITUTION_CASES = [
    ("cd $( ), then a relative rm", "cd $(git rev-parse --show-toplevel) && rm -rf db/gtdb", "", True),
    ("cd \"$( )\", then a relative rm", "cd \"$(git rev-parse --show-toplevel)\" && rm -rf db/gtdb", "", True),
    ("cd backticks, then a relative rm", "cd `pwd`; rm -rf db/gtdb", "", True),
    ("pushd $( ), then a relative rm", "pushd $(pwd) && rm -rf db/gtdb", "", True),
    ("cd $( )/sub keeps the folder too", "cd $(pwd)/sub && rm -rf db/gtdb", "", True),
    ("pushd $( )/sub, then popd", "pushd $(pwd)/sub && popd && rm -rf db/gtdb", "", True),
    ("env -C \"$( )\", then a relative rm", "env -C \"$(pwd)\" rm -rf db/gtdb", "", True),
    ("cd $( ) from scratch", "cd $(pwd) && rm -rf x", "scratch", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", CD_SUBSTITUTION_CASES,
                         ids=[c[0] for c in CD_SUBSTITUTION_CASES])
def test_cd_to_a_substitution_keeps_the_folder(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_source_of_a_cleanup_script_with_run_is_blocked(tree):
    # m3.9: source and . run the script in the current shell.
    expected = ("Running clean_workdir.sh with --run deletes downloaded databases and working files. "
                "Show the user the command instead; they run it themselves.\n")
    for command in ("source workflow/scripts/clean_workdir.sh --run", ". ./clean_workdir.sh --run"):
        code, _, err = run_guard(bash(command, tree), "--cleanup-script", "clean_workdir.sh")
        assert (code, err) == (2, expected), command
    assert run_guard(bash("source clean_workdir.sh", tree), "--cleanup-script", "clean_workdir.sh") == (0, "", "")


def test_edit_inside_a_finished_output_is_blocked(tree):
    # m3.9: out_done's run record has an exit 0 line.
    path = tree / "out_done/04.annotation/genes.tsv"
    code, _, err = run_guard({"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(path)}})
    expected = f"{path} is inside {tree}/out_done, which BioFlux treats as read-only. Write a new file elsewhere.\n"
    assert (code, err) == (2, expected)


# Task 10 review: a pattern is read as names only while the guard's folder is bash's folder and nothing
# else can have created a match: not after a cd it cannot follow (a substitution, -, pushd -n, a cd in a
# pipeline, in the background, after ||, in a case body, into a missing folder, or through sudo), not in
# a loop or a function, not after ( ), and not after <>, exec N<> or >&FILE. It is read as a superset
# of what bash's glob options can match: any case, dot files too, and ** stays a pattern. place is the
# protected place the reason must name. Each runs from a folder in the tree (cwd).
FRESH_CASES = [
    ("cd \"$( )\", then cp *", "cd \"$(echo {t}/stage)\" && cp -r * {t}/", "scratch", "db"),
    ("cd quoted backticks, then rsync *", "cd \"`echo {t}/stage`\" && rsync -a * {t}/", "scratch", "db"),
    ("cd $(<file), then cp *", "cd $(<{t}/pathfile) && cp -r * {t}/", "scratch", "db"),
    ("cd $(), then cp *", "cd $() && cp -r * {t}/", "scratch", "db"),
    ("cd -, then cp *", "cd {t}/stage; cd {t}/scratch; cd - >/dev/null && cp -r * {t}/", "scratch", "db"),
    ("pushd -n and popd, then cp *", "pushd -n {t}/stage >/dev/null; popd >/dev/null && cp -r * {t}/", "scratch", "db"),
    ("cd in a pipeline, then cp *", "cd {t}/scratch | cp -r * {t}/", "stage", "db"),
    ("cd in the background, then cp *", "cd {t}/scratch & cp -r * {t}/", "stage", "db"),
    ("a cd after ||, then cp *", "cd {t}/stage 2>/dev/null || cd {t}/scratch; cp -r * {t}/", "", "db"),
    ("a cd in a case body, then cp *", "case x in x) cd {t}/stage;; y) cd {t}/scratch;; esac; cp -r * {t}/", "scratch",
     "db"),
    ("a cd into a missing folder, then cp *", "cd {t}/missing && cd {t}/scratch; cp -r * {t}/", "stage", "db"),
    ("sudo cd, then cp *", "sudo cd {t}/scratch; cp -r * {t}/", "stage", "db"),
    ("a copy in a while condition",
     "while cp -r {t}/scratch/* {t}/ && [ ! -e {t}/scratch/db ]; do mkdir -p {t}/scratch/db/gtdb; done", "", "db"),
    ("a copy in an until condition",
     "until cp -r {t}/scratch/* {t}/ && [ -e {t}/scratch/db ]; do mkdir -p {t}/scratch/db/gtdb; done", "", "db"),
    ("a copy in a for loop", "for i in 1 2; do cp -r {t}/scratch/* {t}/; mkdir -p {t}/scratch/db; done", "", "db"),
    ("a copy in a function", "f() {{ cp -r {t}/scratch/* {t}/; }}; f; mkdir -p {t}/scratch/db; f", "", "db"),
    ("a loop inside sh -c", "sh -c 'while cp -r {t}/scratch/* {t}/; do mkdir -p {t}/scratch/db; done'", "", "db"),
    ("<> creates a match", "<>{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    ("exec 3<> creates a match", "exec 3<>{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    (">&FILE creates a match", ">&{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    ("** stays a pattern", "cp -r {t}/nested/** {t}/", "", "db"),
    ("a pattern matches any case", "cp -r {t}/stage/D* {t}/", "", "db"),
    ("control: a literal cd, then cp *", "cd {t}/scratch >/dev/null && cp -r * {t}/", "stage", None),
    # round 3: only a plain chain of cds reads names, so ( ) ends it (8df39c1 blocked this too)
    ("a cd in ( ), then cp *", "(cd {t}/stage) && cp -r * {t}/", "scratch", "db"),
]


@pytest.mark.parametrize("label,command,cwd,place", FRESH_CASES, ids=[c[0] for c in FRESH_CASES])
def test_pattern_reading_needs_a_known_folder(glob_tree, label, command, cwd, place):
    (glob_tree / "pathfile").write_text(f"{glob_tree}/stage\n")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{glob_tree}/{place}," in err, err


def test_pattern_reading_includes_dot_files(glob_tree):
    # dotglob: * may match dots/.results, which then lands on <t>/.results, a run output folder.
    record = glob_tree / ".results/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 0 2026-11-16 10:00:00\n")
    (glob_tree / "dots/.results").mkdir(parents=True)
    (glob_tree / "dots/a.txt").write_text("x\n")
    code, _, err = run_guard(bash(f"cp -r {glob_tree}/dots/* {glob_tree}/", glob_tree))
    assert code == 2 and f"{glob_tree}/.results," in err, err


# Task 10 review: bash runs a cd in a pipeline, in the background or in a piped { } group in a subshell,
# so the folder stays; and <>, N<> and >&FILE write their file. Each runs from the tree.
SUBSHELL_AND_REDIRECT_CASES = [
    ("cd in a pipeline is not followed", "cd {t}/scratch | rm -rf db", True),
    ("cd in the background is not followed", "cd {t}/scratch & rm -rf db", True),
    ("the last cd of a pipeline is not followed", "true | cd {t}/scratch; rm -rf db", True),
    ("a piped { } group keeps the folder", "{{ cd {t}/scratch; }} | cat; rm -rf db", True),
    ("a { } group in the background keeps the folder", "{{ cd {t}/scratch; }} & rm -rf db", True),
    ("control: a { } group runs in the shell", "{{ cd {t}/scratch; }}; rm -rf db", False),
    ("control: cd, then rm", "cd {t}/scratch && rm -rf db", False),
    (">&FILE writes", "echo x >&{t}/db/f", True),
    ("<> writes", "echo x <>{t}/db/f", True),
    ("exec N<> writes", "exec 3<>{t}/db/f", True),
    ("redirections alone write", "<>{t}/db/f", True),
    ("control: >&2 and >&- copy or close", "echo x >&2; ls {t}/db >&-", False),
    ("control: 2>&1 into a pipe", "ls {t}/db 2>&1 | head", False),
]


@pytest.mark.parametrize("label,command,blocked", SUBSHELL_AND_REDIRECT_CASES,
                         ids=[c[0] for c in SUBSHELL_AND_REDIRECT_CASES])
def test_subshell_cd_and_write_redirections(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_pattern_names_on_a_symlink_into_a_root(copy_tree):
    # A name's landing that is a symlink is checked through it, as a literal source's is.
    (copy_tree / "dest").mkdir()
    (copy_tree / "dest/x").symlink_to(copy_tree / "srv/db")
    (copy_tree / "src/x/kraken2").mkdir(parents=True)
    code, _, err = run_guard(bash(f"cp -r {copy_tree}/src/* {copy_tree}/dest/", copy_tree))
    assert code == 2 and f"{copy_tree}/srv/db/kraken2," in err, err


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root reads any folder")
def test_pattern_name_that_cannot_be_read(copy_tree):
    locked = copy_tree / "dl/db"
    locked.chmod(0)
    try:
        code, _, err = run_guard(bash(f"cp -r {copy_tree}/dl/* {copy_tree}/srv/", copy_tree))
    finally:
        locked.chmod(0o755)
    assert code == 2 and f"{locked} cannot be read" in err, err


def test_repeated_targets_finish_in_time(tree):
    # Task 10 review: <> and >&FILE became writes; a target that separate commands repeat is checked
    # once a call (at these sizes, >f; >f; ... and rm -f x; rm -f x; ... took about 10 s before).
    for command in ("<>f; " * 25000, "echo x >&f; " * 14000, ">f; " * 56000, "rm -f x; " * 50000):
        start = time.monotonic()
        assert run_guard(bash(command, tree / "scratch"))[0] == 0
        assert time.monotonic() - start < 5, command[:12]


def test_pattern_reading_is_bounded_per_call(tmp_path, monkeypatch):
    # Task 10 review: a call lists each folder once, keeps each name once, and compares at most
    # NAMES_LIMIT names; the patterns past that stay patterns.
    src, dest = tmp_path / "src", tmp_path / "dest"
    src.mkdir()
    dest.mkdir()
    for k in range(guard.GLOB_LIMIT):
        (src / f"n{k:04d}").write_text("")
    listed = []
    scandir = guard.os.scandir
    monkeypatch.setattr(guard.os, "scandir", lambda path: listed.append(path) or scandir(path))
    patterns = [f"[!q{k}]*" for k in range(40)]  # each matches all GLOB_LIMIT names
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    _, landings, groups = guard._targets("cp", ["-r", *patterns, f"{dest}/"], str(src), budget)
    read = guard.NAMES_LIMIT // guard.GLOB_LIMIT
    assert len(listed) == 1 and [len(names) for names in groups.values()] == [guard.GLOB_LIMIT]
    assert [source for source, _, _ in landings] == patterns[read:]
    # A new folder is listed only while GLOB_LIMIT names may still be compared.
    for k in range(300):
        (tmp_path / f"f{k:03d}").mkdir()
        for j in range(8):
            (tmp_path / f"f{k:03d}" / f"n{j}").write_text("")
    listed.clear()
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    guard._targets("cp", ["-r", *(f"f{k:03d}/*" for k in range(300)), f"{dest}/"], str(tmp_path), budget)
    assert len(listed) == (guard.NAMES_LIMIT - guard.GLOB_LIMIT) // 8 + 1


# Task 10 re-review N1: the kernel resolves .. after a symlink physically, so a pattern's folder part
# is listed, and its names inspected, as the kernel resolves it (w/plink/.. is stage, not w). Each
# runs from a folder in the tree (cwd).
SYMLINK_DOTDOT_CASES = [
    ("cd into the symlink, then cp ../*", "cd {t}/w/plink && cp -r ../* {t}/", "scratch"),
    ("cp symlink/../*", "cp -r {t}/w/plink/../* {t}/", ""),
    ("the working folder is the symlink", "cp -r ../* {t}/", "w/plink"),
]


@pytest.mark.parametrize("label,command,cwd", SYMLINK_DOTDOT_CASES, ids=[c[0] for c in SYMLINK_DOTDOT_CASES])
def test_pattern_folder_with_a_symlink_before_dotdot(glob_tree, label, command, cwd):
    (glob_tree / "stage/inner").mkdir()
    (glob_tree / "w").mkdir()
    (glob_tree / "w/keep.txt").write_text("x\n")
    (glob_tree / "w/plink").symlink_to(glob_tree / "stage/inner")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


def test_pattern_names_hold_through_a_symlink_before_dotdot(tree):
    # stage2/sub holds db/x.txt, so copying w2/plink2/../* (stage2) into dest overwrites dest/sub/db.
    for path in ("dest/sub/db", "stage2/inner", "stage2/sub/db", "w2"):
        (tree / path).mkdir(parents=True)
    (tree / "stage2/sub/db/x.txt").write_text("x\n")
    (tree / "w2/plink2").symlink_to(tree / "stage2/inner")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    machine.write_text(json.dumps({"protected_roots": [str(tree / "dest/sub/db")]}))
    for command in (f"cp -r {tree}/w2/plink2/../* {tree}/dest/", f"cd {tree}/w2/plink2 && cp -r ../* {tree}/dest/"):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and f"{tree}/dest/sub/db," in err, (command, err)


# Task 10 re-review N2: bash runs a compound command ({ }, if, while, until, for, select, case) that is
# piped, on either side of the |, or run after &, as a whole in one subshell: a cd inside holds for the
# rest of the compound, and the folder comes back after it. A cd there still ends pattern reading
# (lastpipe may run the last one in the shell). Each runs from a folder in the tree (cwd).
PIPED_COMPOUND_CASES = [
    ("{ } after |", "true | {{ cd {t}; rm -rf db; }}", "scratch", True),
    ("{ } after |, &&", "true | {{ cd {t} && rm -rf db; }}", "scratch", True),
    ("if after |", "true | if cd {t}; then rm -rf db; fi", "scratch", True),
    ("case after |", "true | case x in x) cd {t}; rm -rf db;; esac", "scratch", True),
    ("while after |", "true | while cd {t}; do rm -rf db; break; done", "scratch", True),
    ("pushd in { } after |", "true | {{ pushd {t} >/dev/null; rm -rf db; }}", "scratch", True),
    ("eval cd in { } after |", "true | {{ eval cd {t}; rm -rf db; }}", "scratch", True),
    ("{ } after |&", "true |& {{ cd {t}; rm -rf db; }}", "scratch", True),
    ("a write in { } after |", "echo x | {{ cd {t}; cat > db/gtdb/orig.txt; }}", "scratch", True),
    ("read names into rm", "printf 'gtdb\\n' | {{ cd {t}/db && while read f; do rm -rf \"$f\"; done; }}", "scratch",
     True),
    ("the folder comes back after a piped { }", "true | {{ echo; cd {t}/scratch; }}; rm -rf db", "", True),
    ("the folder comes back after a piped if", "if true; then cd {t}/scratch; fi | cat; rm -rf db", "", True),
    ("a cd in a piped { } ends pattern reading", "true | {{ cd {t}/stage; }}; cp -r * {t}/", "scratch", True),
    ("control: if runs in the shell", "if cd {t}/scratch; then rm -rf db; fi", "", False),
    ("control: ( ) after |", "true | ( cd {t}/scratch; rm -rf db )", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", PIPED_COMPOUND_CASES, ids=[c[0] for c in PIPED_COMPOUND_CASES])
def test_compound_commands_in_a_pipeline(glob_tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_symlinked_landings_finish_in_time(tree):
    # Task 10 re-review N3: names whose landings are symlinks into one big folder were each searched
    # twice below it (about 10 s for these 160 names, 2,100 subfolders); the call now shares
    # SEARCH_BUDGET folders.
    for k in range(2100):
        (tree / f"big/d{k:04d}").mkdir(parents=True)
    (tree / "src").mkdir()
    (tree / "dest").mkdir()
    for k in range(160):
        (tree / f"src/n{k:03d}").write_text("")
        (tree / f"dest/n{k:03d}").symlink_to(tree / "big")
    start = time.monotonic()
    assert run_guard(bash(f"cp -r {tree}/src/* {tree}/./src/* {tree}/dest/", tree))[0] == 0
    assert time.monotonic() - start < 5


def test_pattern_names_on_a_symlink_into_a_run_output(tree):
    # dest/x leads to a folder that holds the run output run1; the source's x holds run1 too.
    record = tree / "results/run1/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 0 2026-11-16 10:00:00\n")
    (tree / "dest").mkdir()
    (tree / "dest/x").symlink_to(tree / "results")
    (tree / "src/x/run1").mkdir(parents=True)
    code, _, err = run_guard(bash(f"cp -r {tree}/src/* {tree}/dest/", tree))
    assert code == 2 and err.startswith(f"{tree}/src/x holds run1, so copying or moving it to {tree}/dest/x"), err


# Task 10 re-review NA: the compound tracker paired a closer with the wrong opener (after time,
# time -p, function NAME or a redirection) and dropped a cd that bash ran in the shell. The guard now
# follows every cd in text order, as 8df39c1 did, and keeps the folder from before a cd that bash may
# run in a subshell, or may not run at all, as a second possible folder: relative targets are checked
# in every possible folder. Each runs from a folder in the tree (cwd).
TRACKER_CASES = [
    ("time { } piped in an if", "if cd {t}/db; then time {{ ls; }} 2>&1 | tee -a {t}/scratch/log.txt; rm -rf gtdb; fi",
     "scratch"),
    ("time { } piped in a for loop", "for s in a; do cd {t}; time {{ echo $s; }} 2>&1 | tee -a log.txt; done; rm -rf db",
     "scratch"),
    ("time { } | in an if", "if cd {t}; then time {{ :; }} | cat; rm -rf db; fi", "scratch"),
    ("time { } | in a case body", "case x in x) cd {t}; time {{ :; }} | cat; rm -rf db;; esac", "scratch"),
    ("time { } | in a while-read loop", "while read d; do cd {t}; time {{ :; }} | cat; done <<< x; rm -rf db",
     "scratch"),
    ("time if | in { }", "{{ cd {t}; time if :; then :; fi | cat; rm -rf db; }}", "scratch"),
    ("time { } & in a while loop", "while cd {t}; do time {{ :; }} & rm -rf db; break; done; wait", "scratch"),
    ("time { } >log & in a for loop", "for s in a; do cd {t}; time {{ :; }} >log.txt 2>&1 & done; wait; rm -rf db",
     "scratch"),
    ("( time { } | cat ) in { }", "{{ cd {t}; ( time {{ :; }} | cat ); rm -rf db; }}", "scratch"),
    (">x fi | cat in an if", "if cd {t}; then :; >x fi | cat; rm -rf db; fi", "scratch"),
    (">x done | cat in a while loop", "while cd {t}; do :; >x done | cat; rm -rf db; break; done", "scratch"),
    ("function f { } | in an if", "if cd {t}; then function f {{ :; }} | cat; rm -rf db; fi", "scratch"),
    ("time { } | in { }", "{{ cd {t}; time {{ :; }} | cat; rm -rf db; }}", "scratch"),
    ("time -p { } | in { }", "{{ cd {t}; time -p {{ :; }} 2>/dev/null | cat; rm -rf db; }}", "scratch"),
    (">x } | cat in { }", "{{ cd {t}; >x }} | cat; rm -rf db; }}", "scratch"),
    ("2>/dev/null } & in { }", "{{ cd {t}; 2>/dev/null }} & rm -rf db; }}", "scratch"),
    ("function f { } | in { }", "{{ cd {t}; function f {{ :; }} | cat; rm -rf db; }}", "scratch"),
    (">x { takes no closer", "true | {{ cd {t}/scratch; >x {{ ; }} ; rm -rf db", ""),
    # lastpipe: the last command of a pipeline may run in the shell, so both folders are checked
    ("a delete after | cd (lastpipe)", "true | cd {t}/db; rm -rf gtdb", "scratch"),
    ("a delete after a piped { } (lastpipe)", "true | {{ cd {t}/db; }}; rm -rf gtdb", "scratch"),
    # pattern reading only in a plain chain of cds (real bash stays in stage, where * holds db)
    ("time { cd } | cat, then cp *", "time {{ cd {t}/scratch; }} | cat; cp -r * {t}/", "stage"),
    # a cd that bash may not run keeps the folder from before it too
    ("a cd after || may not run", "cd {t} || cd {t}/scratch; rm -rf db", "scratch"),
    ("sudo cd runs no cd", "sudo cd {t}/scratch; rm -rf db", ""),
    ("a cd in a function that is not called", "f() {{ cd {t}/scratch; }}; rm -rf db", ""),
    ("a cd in a one-line function body", "function f {{ cd {t}; }}; f; rm -rf db", "scratch"),
    ("cd DIR extra fails", "cd {t}/scratch extra; cp -r * {t}/", "stage"),
    ("popd on an empty stack fails", "popd && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("a failed redirection skips the cd", "<{t}/missing && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("time -f runs no cd", "time -f %e cd {t}/scratch; cp -r * {t}/", "stage"),
    ("command -v runs no cd", "command -v cd {t}/scratch; cp -r * {t}/", "stage"),
]


@pytest.mark.parametrize("label,command,cwd", TRACKER_CASES, ids=[c[0] for c in TRACKER_CASES])
def test_every_folder_bash_may_be_in_is_checked(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db" in err, err


# Controls: a cd that surely runs in the shell still replaces the folder (an if condition, a { } in
# the shell, a cd before && in a plain chain), so these pass.
SURE_CD_CASES = [
    ("an if condition runs", "if cd {t}/scratch; then rm -rf db; fi", ""),
    ("a { } runs in the shell", "{{ cd {t}/scratch; }}; rm -rf db", ""),
    ("cd && cd", "cd {t} && cd {t}/scratch && rm -rf db", ""),
    ("a plain chain reads names", "cd {t}/scratch >/dev/null && cp -r * {t}/", "stage"),
]


@pytest.mark.parametrize("label,command,cwd", SURE_CD_CASES, ids=[c[0] for c in SURE_CD_CASES])
def test_a_sure_cd_replaces_the_folder(glob_tree, label, command, cwd):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / cwd)) == (0, "", "")


# Task 10 re-review 3: a cd, pushd or popd that bash refuses or skips was still taken as sure, so a
# copy's pattern was read from a folder that bash never enters. A cd is sure only when bash runs
# the builtin (no function of that name is defined in the call), with no option it refuses and no
# redirection that can fail (only /dev/null and the descriptors 0, 1 and 2 are safe), into a folder
# the user can enter. Each runs from a folder in the tree (cwd) and must name <t>/db.
UNSURE_CD_CASES = [
    ("cd <missing", "cd {t}/scratch <{t}/missing; cp -r * {t}/", "stage"),
    ("cd 0<missing", "cd {t}/scratch 0<{t}/missing; cp -r * {t}/", "stage"),
    ("cd 3<missing", "cd {t}/scratch 3<{t}/missing && cp -r * {t}/", "stage"),
    ("cd >&7", "cd {t}/scratch >&7; cp -r * {t}/", "stage"),
    ("cd <&7", "cd {t}/scratch <&7; cp -r * {t}/", "stage"),
    ("cd 2>&7", "cd {t}/scratch 2>&7; cp -r * {t}/", "stage"),
    ("cd 2>/dev/null <missing", "cd {t}/scratch 2>/dev/null <{t}/missing; cp -r * {t}/", "stage"),
    ("cd <missing || cp", "cd {t}/scratch <{t}/missing || cp -r * {t}/", "stage"),
    ("cd <missing, then rsync *", "cd {t}/scratch <{t}/missing; rsync -a * {t}/", "stage"),
    ("pushd <missing", "pushd {t}/scratch <{t}/missing; cp -r * {t}/", "stage"),
    ("cd -x", "cd -x {t}/scratch; cp -r * {t}/", "stage"),
    ("cd -@", "cd -@ {t}/scratch; cp -r * {t}/", "stage"),
    ("cd DIR -L", "cd {t}/scratch -L; cp -r * {t}/", "stage"),
    ("pushd -x", "pushd -x {t}/scratch; cp -r * {t}/", "stage"),
    ("popd -x", "pushd {t}/stage >/dev/null; popd -x; cp -r * {t}/", "scratch"),
    ("cd '' fails before &&", "cd '' && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("cd <missing, then rm", "cd {t}/scratch <{t}/missing; rm -rf db", ""),
    ("cd() defines a function", "cd() {{ :; }}; rm -rf db", ""),
    ("a cd after cd() runs the function", "cd() {{ :; }}; cd {t}/scratch; rm -rf db", ""),
    ("a cd after function cd", "function cd {{ :; }}; cd {t}/scratch && cp -r * {t}/", "stage"),
    ("a cd after function cd, then rm", "function cd {{ :; }}; cd {t}/scratch; rm -rf db", ""),
    ("a pushd after pushd()", "pushd() {{ :; }}; pushd {t}/scratch; rm -rf db", ""),
    ("a cd after cd() in eval", "eval 'cd() {{ :; }}'; cd {t}/scratch; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", UNSURE_CD_CASES, ids=[c[0] for c in UNSURE_CD_CASES])
def test_a_cd_that_bash_may_refuse_or_skip_is_not_sure(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db" in err, err


# Controls: these cds are sure, so the copy's pattern is read as the names in scratch and passes.
PLAIN_CD_CASES = [
    ("cd >/dev/null 2>&1", "cd {t}/scratch >/dev/null 2>&1 && cp -r * {t}/"),
    ("cd --", "cd -- {t}/scratch; cp -r * {t}/"),
    ("cd -L", "cd -L {t}/scratch && cp -r * {t}/"),
    ("cd -P into a folder that is no symlink", "cd -P {t}/scratch && cp -r * {t}/"),
    ("pushd --", "pushd -- {t}/scratch >/dev/null; cp -r * {t}/"),
]


@pytest.mark.parametrize("label,command", PLAIN_CD_CASES, ids=[c[0] for c in PLAIN_CD_CASES])
def test_a_plain_cd_with_safe_options_and_redirections_is_sure(glob_tree, label, command):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / "stage")) == (0, "", "")


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root enters any folder")
def test_a_cd_into_a_folder_without_search_permission_is_not_sure(glob_tree):
    locked = glob_tree / "locked"
    locked.mkdir(mode=0o600)
    try:
        code, _, err = run_guard(bash(f"cd {locked}; cp -r * {glob_tree}/", glob_tree / "stage"))
    finally:
        locked.chmod(0o755)
    assert code == 2 and f"{glob_tree}/db" in err, err


def test_cd_physical_through_a_symlink_checks_both_folders(glob_tree):
    # cd -P link/.. goes up from the link's target (stage), where * holds db; without -P bash goes
    # back to scratch. The guard checks both, and reads no names.
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "stage/db")
    code, _, err = run_guard(bash(f"cd -P {glob_tree}/scratch/sub/link/..; cp -r * {glob_tree}/", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err
    (glob_tree / "scratch/sub/up").symlink_to(glob_tree / "db")
    code, _, err = run_guard(bash(f"cd -P {glob_tree}/scratch/sub/up/..; rm -rf db", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


@pytest.fixture
def walk_tree(glob_tree):
    """glob_tree plus folders that a cd cannot walk through or that lead elsewhere: a plain file
    (afile), a dangling symlink (scratch/dangling), a folder without search permission (locked),
    scratch2, and lnk, a symlink to real, which holds proj/src, proj/build and proj/results."""
    (glob_tree / "afile").write_text("x\n")
    (glob_tree / "scratch/dangling").symlink_to(glob_tree / "nowhere")
    (glob_tree / "locked/in").mkdir(parents=True)
    (glob_tree / "locked").chmod(0o600)
    (glob_tree / "scratch2").mkdir()
    (glob_tree / "scratch2/b.txt").write_text("x\n")
    for name in ("src", "build", "results"):
        (glob_tree / "real/proj" / name).mkdir(parents=True)
    (glob_tree / "lnk").symlink_to(glob_tree / "real")
    yield glob_tree
    (glob_tree / "locked").chmod(0o755)


# Task 10 re-review 4: bash walks a cd's path as written, so a .. after a part that it cannot walk
# (a missing folder, a file, a dangling symlink, a folder without search permission) makes it refuse
# the cd, although the shortened path exists. A redirection that can fail on the closer of a compound
# command makes bash skip the whole compound, and a descriptor above 9 may not be open-able. Each
# runs from a folder in the tree (cwd) and must name <t>/db.
UNWALKABLE_CD_CASES = [
    ("cd missing/../scratch", "cd {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("cd afile/../scratch", "cd {t}/afile/../scratch; cp -r * {t}/", "stage"),
    ("cd dangling/..", "cd {t}/scratch/dangling/..; cp -r * {t}/", "stage"),
    ("cd locked/in/../../scratch", "cd {t}/locked/in/../../scratch; cp -r * {t}/", "stage"),
    ("cd -P missing/../scratch", "cd -P {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("pushd missing/../scratch", "pushd {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("cd 2000>/dev/null", "cd {t}/scratch 2000>/dev/null; cp -r * {t}/", "stage"),
    ("cd 10<&0", "cd {t}/scratch 10<&0; cp -r * {t}/", "stage"),
    ("{ cd; } <missing", "{{ cd {t}/scratch; }} <{t}/missing; rm -rf db", ""),
    ("if cd; then :; fi <missing", "if cd {t}/scratch; then :; fi <{t}/missing; rm -rf db", ""),
    ("{ cd; } 2>&7", "{{ cd {t}/scratch; }} 2>&7; rm -rf db", ""),
    ("while cd; false; do :; done <missing", "while cd {t}/scratch; false; do :; done <{t}/missing; rm -rf db", ""),
    ("{ cd; } >missing/x", "{{ cd {t}/scratch; }} >{t}/missing/x; rm -rf db", ""),
    ("{ cd; } 2000>/dev/null", "{{ cd {t}/scratch; }} 2000>/dev/null; rm -rf db", ""),
    ("{ { cd; }; } <missing", "{{ {{ cd {t}/scratch; }}; }} <{t}/missing; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", UNWALKABLE_CD_CASES, ids=[c[0] for c in UNWALKABLE_CD_CASES])
def test_a_cd_through_a_path_bash_cannot_walk_or_in_a_skipped_compound_is_not_sure(walk_tree, label, command, cwd):
    if "locked" in command and hasattr(os, "geteuid") and os.geteuid() == 0:
        pytest.skip("root enters any folder")
    code, _, err = run_guard(bash(command.format(t=walk_tree), walk_tree / cwd))
    assert code == 2 and f"{walk_tree}/db" in err, err


# Controls: bash can walk each of these paths and no redirection can fail, so the cd is sure.
WALKABLE_CD_CASES = [
    ("cd scratch/../scratch2 reads names", "cd {t}/scratch/../scratch2 && cp -r * {t}/", "stage"),
    ("cd 3>/dev/null reads names", "cd {t}/scratch 3>/dev/null && cp -r * {t}/", "stage"),
    ("{ cd; } >/dev/null", "{{ cd {t}/scratch; }} >/dev/null; rm -rf db", ""),
    ("three cd -P hops from a symlinked folder",
     "cd -P src; cd -P ../build; cd -P ../results; rm -rf old", "lnk/proj"),
]


@pytest.mark.parametrize("label,command,cwd", WALKABLE_CD_CASES, ids=[c[0] for c in WALKABLE_CD_CASES])
def test_a_cd_through_a_path_bash_can_walk_is_sure(walk_tree, label, command, cwd):
    assert run_guard(bash(command.format(t=walk_tree), walk_tree / cwd)) == (0, "", "")


def test_cd_physical_through_a_symlink_keeps_both_folders_and_reads_no_names(walk_tree):
    # After a sure cd -P through a symlink the guard keeps both spellings of the folder, so a
    # relative target is checked from each, and a copy's pattern stays a pattern.
    (walk_tree / "real/proj/src/db").mkdir()
    code, _, err = run_guard(bash(f"cd -P src; cp -r * {walk_tree}/", walk_tree / "lnk/proj"))
    assert code == 2 and f"{walk_tree}/db" in err, err
    (walk_tree / "scratch/sub/up").symlink_to(walk_tree / "db")
    code, _, err = run_guard(bash(f"cd -P {walk_tree}/scratch/sub/up; rm -rf gtdb", walk_tree / "scratch"))
    assert code == 2 and f"{walk_tree}/db" in err, err


def test_a_cd_whose_shortened_folder_is_missing_ends_in_the_physical_folder(glob_tree):
    # cd link/../deep: bash drops link/.. first; that folder (scratch/sub/deep) does not exist, so
    # bash walks the path as written and ends next to the link's target, in <t>/db/deep.
    (glob_tree / "db/deep").mkdir()
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "db/gtdb")
    code, _, err = run_guard(bash(f"cd {glob_tree}/scratch/sub/link/../deep; rm -rf old", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


def test_a_cd_that_bash_cannot_shorten_reads_no_names(glob_tree):
    # cd link/../only/../here: scratch/sub/only does not exist, so bash cannot drop only/.. and walks
    # the path as written, into stage/here, where * holds db; the shortened scratch/sub/here exists too.
    for folder in ("stage/only", "stage/here/db", "scratch/sub/here"):
        (glob_tree / folder).mkdir(parents=True)
    (glob_tree / "scratch/sub/here/a.txt").write_text("x\n")
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "stage/db")
    command = f"cd {glob_tree}/scratch/sub/link/../only/../here; cp -r * {glob_tree}/"
    code, _, err = run_guard(bash(command, glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


@pytest.fixture
def digits_tree(tree):
    """A folder <t>/hd holding two more roots whose names end in digits, 42 and run42 (42 first, so that
    a path that holds both names 42), a run output out42, and stage/db/x.txt."""
    folder = tree / "hd"
    for name in ("42", "run42", "stage/db"):
        (folder / name).mkdir(parents=True)
        (folder / name / "x.txt").write_text("x\n")
    record = folder / "out42/bioflux/runs/20261201-000000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-12-01 00:00:00\n")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = json.loads(machine.read_text())["protected_roots"] + [str(folder / "42"), str(folder / "run42")]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return folder


# Task 10a, part A: after a line continuation, bash joins the lines, so the digits before > end the word
# before them (rm -rf ru*\<newline>42>x deletes run42). The guard takes the digits for a descriptor and
# drops them; the stand-in for a descriptor above 9 must not stick to that word, which is checked as it
# reads without the digits. Each runs from <t>/hd and must name the protected place there.
HIGH_DESCRIPTOR_CASES = [
    ("a pattern, a line continuation, 42>", "rm -rf {t}/ru*\\\n42>/dev/null", "run42"),
    ("a folder, a line continuation, 42>", "rm -rf {t}/\\\n42>/dev/null", "42"),
    ("a run output pattern, a line continuation, 42>", "rm -rf {t}/out*\\\n42>/dev/null", "out42"),
    ("a copy onto a pattern, a line continuation, 42>", "cp -r {t}/stage/db/. {t}/ru*\\\n42>/dev/null", "run42"),
]


@pytest.mark.parametrize("label,command,place", HIGH_DESCRIPTOR_CASES, ids=[c[0] for c in HIGH_DESCRIPTOR_CASES])
def test_the_high_descriptor_stand_in_keeps_apart_from_the_word_before(digits_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=digits_tree), digits_tree))
    assert code == 2 and f"{digits_tree}/{place}," in err, err


# Task 10a, part B: shlex returns a run of operator characters as one token (;<, &&>, &;;), which the guard
# read as one redirection or one separator: the command after it merged into the one before, or the file
# it writes was dropped. A run is now split into bash's operators by longest match, as bash reads it, so a
# glued form reads as its spaced form; quoted text stays a word. place is the protected place the reason
# must name, or None when the command must pass silently. Each runs from a folder in the tree (cwd).
GLUED_CASES = [
    ("; then <", "true;</dev/null rm -rf {t}/db", "", "db"),
    ("&& then <", "true&&</dev/null rm -rf {t}/db", "", "db"),
    ("| then >", "true|>/dev/null rm -rf {t}/db", "", "db"),
    ("; then > into db", "true;>{t}/db/new1", "", "db"),
    ("&& then > into db", "true&&>{t}/db/new2", "", "db"),
    ("|| then > into db", "true||>{t}/db/new3", "", "db"),
    ("; then >> into db", "true;>>{t}/db/new4", "", "db"),
    ("; then <<<", "true;<<<x rm -rf {t}/db", "", "db"),
    ("|& then >", "true|&>/dev/null rm -rf {t}/db", "", "db"),
    ("; then (", "true;(rm -rf {t}/db)", "", "db"),
    ("&& then (", "true&&(rm -rf {t}/db)", "", "db"),
    ("| then (", "true|(rm -rf {t}/db)", "", "db"),
    ("; then < inside $( )", "echo $(true;</dev/null rm -rf {t}/db)", "", "db"),
    ("& then ;; ends a case item", "( case x in x) :&;; y) cd {t}/scratch;; esac ); rm -rf db", "", "db"),
    # the guard drops a descriptor's digits before shlex runs: the & stays apart from the >
    ("& then 2>", "true&2>/dev/null rm -rf {t}/db", "", "db"),
    ("& then 2>&1", "cd {t}/scratch&2>&1 rm -rf {t}/db", "", "db"),
    ("a quoted ;< is a word", "echo ';<' x", "", None),
    ("a quoted |> is a word", "echo \"|>\" y", "", None),
    ("2>&1 then |", "ls 2>&1|tee log.txt", "scratch", None),
    ("> then 2>&1 then ;", "make>log.txt 2>&1;echo done", "scratch", None),
    ("&& then > reads as cd && >log", "cd {t}/scratch&&>log; rm -rf db", "", None),
]


@pytest.mark.parametrize("label,command,cwd,place", GLUED_CASES, ids=[c[0] for c in GLUED_CASES])
def test_a_run_of_operator_characters_is_split_as_bash_reads_it(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# Task 10a, part C: bash opens the redirections on a compound command's closer (}, fi, done, esac, and the
# ) of a subshell) before the compound runs, in the folder before it, so a closer's writes are checked
# from where its own compound starts, and still from where it ends. place is the protected place the
# reason must name, or None when the command must pass silently. Each runs from a folder in the tree (cwd).
CLOSER_WRITE_CASES = [
    ("{ cd; } >db/new.txt", "{{ cd {t}/scratch; }} >db/new.txt", "", "db"),
    ("if cd; then :; fi >db/new.txt", "if cd {t}/scratch; then :; fi >db/new.txt", "", "db"),
    ("{ cd; } 2>db/err.txt", "{{ cd {t}/scratch; }} 2>db/err.txt", "", "db"),
    ("while cd; false; do :; done >db/new.txt", "while cd {t}/scratch; false; do :; done >db/new.txt", "", "db"),
    ("case x in *) cd;; esac >db/new.txt", "case x in *) cd {t}/scratch;; esac >db/new.txt", "", "db"),
    ("( cd ) >db/new.txt", "( cd {t}/scratch ) >db/new.txt", "", "db"),
    ("the outer closer, from where the outer compound starts", "{{ {{ cd {t}/scratch; }}; }} >db/new.txt", "", "db"),
    ("the inner closer, from where the inner compound starts", "{{ cd {t}; {{ cd {t}/scratch; }} >db/new.txt; }}",
     "scratch", "db"),
    ("{ cd; } >log.txt", "{{ cd {t}/scratch; }} >log.txt", "scratch", None),
    ("{ cd && make; } >build.log 2>&1", "{{ cd {t}/scratch && make; }} >build.log 2>&1", "scratch", None),
]


@pytest.mark.parametrize("label,command,cwd,place", CLOSER_WRITE_CASES, ids=[c[0] for c in CLOSER_WRITE_CASES])
def test_a_closers_writes_are_checked_from_where_its_compound_starts(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# Task 10a fix round 1: after the & of <& or >&, bash reads the digits as the copy's word, also across blanks
# and line continuations (>&5>f and >& 5>f are >&5 then >f), not as the descriptor of the next redirection. A
# copy of a descriptor other than 0, 1 or 2 can fail, and bash then skips the command or the compound. place
# is the protected place the reason must name, or None when the command must pass silently. Each runs from
# the tree.
COPY_WORD_CASES = [
    ("cd >&5>/dev/null", "cd {t}/scratch >&5>/dev/null; rm -rf db", "db"),
    ("cd <&5>/dev/null", "cd {t}/scratch <&5>/dev/null; rm -rf db", "db"),
    ("cd 2>&5>/dev/null", "cd {t}/scratch 2>&5>/dev/null; rm -rf db", "db"),
    ("cd >&7>>/dev/null", "cd {t}/scratch >&7>>/dev/null; rm -rf db", "db"),
    ("cd >&5>|/dev/null", "cd {t}/scratch >&5>|/dev/null; rm -rf db", "db"),
    ("pushd >&5>/dev/null", "pushd {t}/scratch >&5>/dev/null; rm -rf db", "db"),
    ("{ cd; } >&5>/dev/null", "{{ cd {t}/scratch; }} >&5>/dev/null; rm -rf db", "db"),
    ("cd >& 5>/dev/null", "cd {t}/scratch >& 5>/dev/null; rm -rf db", "db"),
    ("cd <& 5>/dev/null", "cd {t}/scratch <& 5>/dev/null; rm -rf db", "db"),
    ("cd >&5 >/dev/null", "cd {t}/scratch >&5 >/dev/null; rm -rf db", "db"),
    ("cd <&5 >/dev/null", "cd {t}/scratch <&5 >/dev/null; rm -rf db", "db"),
    ("cd <&5</dev/null", "cd {t}/scratch <&5</dev/null; rm -rf db", "db"),
    ("cd >&3<>/dev/null", "cd {t}/scratch >&3<>/dev/null; rm -rf db", "db"),
    ("cd >&, a line continuation, 5>/dev/null", "cd {t}/scratch >&\\\n5>/dev/null; rm -rf db", "db"),
    ("pushd <&1>&3>>/dev/null", "pushd {t}/scratch <&1>&3>>/dev/null ; rm -rf db", "db"),
    ("cd 0>&3>|/dev/null", "cd {t}/scratch 0>&3>|/dev/null\nrm -rf db", "db"),
    ("if cd; then :; fi 2<&9>&0", "if cd {t}/scratch; then :; fi 2<&9>&0 ; echo x >db/new.txt", "db"),
    ("while cd; false; do :; done 1<&5<&1", "while cd {t}/scratch; false; do :; done 1<&5<&1\nrm -rf db", "db"),
    ("cd 2>&1>/dev/null", "cd {t}/scratch 2>&1>/dev/null; rm -rf db", None),
    ("cd >&1>/dev/null", "cd {t}/scratch >&1>/dev/null; rm -rf db", None),
]


@pytest.mark.parametrize("label,command,place", COPY_WORD_CASES, ids=[c[0] for c in COPY_WORD_CASES])
def test_the_digits_after_a_descriptor_copy_are_its_word(tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# Task 10a fix round 2: bash removes a line continuation before it reads words, so digits on both sides of one
# are one number (>&1\<newline>5 is >&15), and digits right after one join the word before it
# (>|/dev/null\<newline>2>&2 writes /dev/null2). A copy whose word is split that way still can fail, and a
# write to a joined word is no write to /dev/null. Each must name the protected place; it runs from a folder
# in the tree (cwd), and each cd goes to a folder that exists (elsewhere holds only c.txt, so a copy's
# pattern read there would pass).
COPY_CONTINUATION_CASES = [
    ("pushd <&2, 2<&<tab>1 split", "pushd {t}/scratch <&2\\\n2<&\t1>&2<&0 || rm -rf db", ""),
    ("pushd 5>& split twice", "pushd {t}/scratch \\\n 5>&\\\n\\\n1\\\n5>&2>/dev/null\\\n2>/dev/null ; rm -rf db", ""),
    ("pushd >& 1, 0 split", "pushd {t}/scratch \\\n 0<&0>&\\\n1\\\n0>/dev/null ; rm -rf db", ""),
    ("{ } >|/dev/null joined to 2", "{{ cd {t}/scratch; }} >|/dev/null\\\n2>&2\\\n2>&1>/dev/null||echo x >db/new.txt", ""),
    ("done 1>/dev/null joined to >&1", "while cd {t}/scratch; false; do :; done 1>/dev/null\\\n>&1>|/dev/null\\\n0<&0 || rm -rf db",
     ""),
    ("cd >& 1, 1 split, from stage", "cd {t}/elsewhere >&\\\n1\\\n1>/dev/null\ncp -r * {t}/", "stage"),
    ("pushd 2<& 1, 01 split, from stage", "pushd {t}/scratch \\\n 1>&2 2<& 1\\\n01>&2 || cp -r * {t}/", "stage"),
    ("cd <& 2, 2 split, from stage", "cd {t}/elsewhere 2>/dev/null<&0<&\\\n2\\\n2<&0;cp -r * {t}/", "stage"),
    ("cd <& 1, 5 split", "cd scratch 2>&1<& \\\n1\\\n5>>/dev/null||rm -rf db", ""),
    ("cd <&<tab>1, 5 split", "cd scratch 0<&0<&\t1\\\n5<&0;rm -rf db", ""),
    ("fi <& 1, 5 split", "if cd {t}/scratch; then :; fi >&2<&\\\n\\\n1\\\n5>&1 \necho x >db/new.txt", ""),
    ("pushd 0>&1, 0 split", "pushd {t}/scratch \\\n 0>&1\\\n0>&2>>/dev/null \nrm -rf db", ""),
    ("cd 5<& 1, 5 split", "cd {t}/scratch 5<& \\\n1\\\n5<&0>>/dev/null||echo x >db/new.txt", ""),
    ("cd >&1, 0 split", "cd {t}/scratch >&1\\\n0>/dev/null; rm -rf db", ""),
    ("cd >& 1, 0 split", "cd {t}/scratch >&\\\n1\\\n0>/dev/null; rm -rf db", ""),
    ("cd 2>&1, 0 split", "cd {t}/scratch 2>&1\\\n0>/dev/null; rm -rf db", ""),
    ("cd <&1, 5 split", "cd {t}/scratch <&1\\\n5>/dev/null; rm -rf db", ""),
    ("{ cd; } >&1, 5 split", "{{ cd {t}/scratch; }} >&1\\\n5>/dev/null; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", COPY_CONTINUATION_CASES, ids=[c[0] for c in COPY_CONTINUATION_CASES])
def test_a_line_continuation_joins_a_copys_digits(glob_tree, label, command, cwd):
    (glob_tree / "elsewhere").mkdir()
    (glob_tree / "elsewhere/c.txt").write_text("x\n")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Task 10a fix round 3: only the line continuations bash drops join text. A backslash at the end of a comment
# does not continue the line (bash ends the comment at the newline), an escaped backslash before a newline
# is no continuation, a # right after a continuation does not start a comment when the text before the
# continuation is a word (x\<newline>#c is the word x#c), and <\<newline><< is the here-string <<<, whose next
# lines run. Each must name <t>/db; it runs from a folder in the tree (cwd).
COMMENT_CONTINUATION_CASES = [
    ("a comment ends in a backslash, then 2> cd", "true #c\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment line alone, then 2> cd", "#c\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment, then 2> cd &&", "true #c\\\n2>/dev/null cd {t} && rm -rf db", "scratch"),
    ("a comment, then 5< pushd", "true #c\\\n5</dev/null pushd {t}; rm -rf db", "scratch"),
    ("a comment, then 2> cd ..", "true #c\\\n2>/dev/null cd ..; rm -rf db", "scratch"),
    ("a comment, then 2> cd, then a copy", "true #c\\\n2>/dev/null cd {t}/stage; cp -r db/. {t}/db/", "scratch"),
    ("a comment, then 2000> cd", "true #c\\\n2000>/dev/null cd {t}/scratch; rm -rf db", ""),
    ("a comment, then 10>&- cd", "true #c\\\n10>&- cd {t}/scratch; rm -rf db", ""),
    ("a comment, then 2> rm", "true #c\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment, then 2> into db", "true #c\\\n2>db/new.txt", ""),
    ("a comment, then 2> cd, a continuation before ;", "true #c\\\n2>/dev/null cd {t}\\\n; rm -rf db", "scratch"),
    ("a comment ends in digits, then 2> rm", "echo # 1\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment ends in digits, then 2> cd", "true # 1\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("rm db, a comment ends in 123, then 4>", "rm -rf {t}/db # 123\\\n4>/dev/null", ""),
    ("rm db, a comment ends in 12, then 3>", "rm -rf {t}/db # 12\\\n3>/dev/null", ""),
    ("rm db, a comment ends in 1234, then 5>", "rm -rf db # 1234\\\n5>/dev/null", ""),
    ("cp into db, a comment ends in 123, then 4>", "cp -r {t}/stage/db/. {t}/db # 123\\\n4>/dev/null", ""),
    ("a here-document word of digits, no line 1", "bash << 1\\\n2>/dev/null\nrm -rf {t}/db\n12", ""),
    ("rm db, a comment ends in 123, then >", "rm -rf {t}/db # 123\\\n>/dev/null", ""),
    ("rm db, a comment ends in 123, then <<<", "rm -rf {t}/db # step 1 of 123\\\n<<<x cat", ""),
    ("a comment ends in >&, then 5> cd", "true # x>&\\\n5>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment ends in <&, then 2> rm", "true # x<&\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment ends in >& and a blank, then 2> rm", "true # >& \\\n2>/dev/null rm -rf {t}/db", ""),
    ("x, a continuation, #c is one word", "rm -rf x\\\n#c {t}/db", ""),
    ("a, a continuation, #c; is one word", "echo a\\\n#c; rm -rf {t}/db", ""),
    ("an escaped backslash before a newline, then 2> cd", "echo x\\\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("an escaped backslash before a newline, then 2> rm", "echo x\\\\\n2>/dev/null rm -rf {t}/db", ""),
    ("three escaped backslashes before a newline, then 5< pushd", "echo \\\\\\\\\\\\\n5</dev/null pushd {t}; rm -rf db",
     "scratch"),
    ("<, a continuation, << is a here-string", "cat <\\\n<<EOF x\nrm -rf {t}/db\nEOF", ""),
]


@pytest.mark.parametrize("label,command,cwd", COMMENT_CONTINUATION_CASES,
                         ids=[c[0] for c in COMMENT_CONTINUATION_CASES])
def test_only_the_continuations_bash_drops_join_text(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# What stands before a #, a << or a ( is judged from what the guard has written for it, never from the raw
# text: an escaped or quoted blank or operator is a word character, a dropped line continuation is nothing,
# and an opening backtick starts a word. bash ends a `...` at the first backtick that no backslash escapes,
# whatever quote, comment or here-document is open inside it. Each must name <t>/db; it runs from a folder
# in the tree (cwd).
LOOK_BEHIND_CASES = [
    # a # after an opening backtick and a continuation is a comment that ends at the closing backtick
    ("B1 a quote in a comment in backticks", "echo `\\\n#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("B2 << in a comment in backticks", "echo `\\\n#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("B3 a double quote in a comment in backticks", "echo `\\\n#a\"` ; rm -rf {t}/db ; echo `#\"`", ""),
    ("B4 a quote in a comment in backticks, then cd", "echo `\\\n#'`; cd {t}; echo `#'`; rm -rf db", "scratch"),
    ("B5 an assignment from backticks", "x=`\\\n#'`; rm -rf {t}/db; y=`#'`", ""),
    ("B6 << in a comment in backticks, then cd", "echo `\\\n#<<EOF`\ncd {t}\nEOF\nrm -rf db", "scratch"),
    ("B7 two continuations", "echo `\\\n\\\n#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("B8 <<'EOF' in a comment in backticks", "echo `\\\n#<<'EOF'`\nrm -rf {t}/db\nEOF", ""),
    ("N1 a # right after the opening backtick", "echo `#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("N2 a #<< right after the opening backtick", "echo `#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("C1 the same in $( )", "echo $(\\\n#a'\n) ; rm -rf {t}/db", ""),
    ("C2 a blank before the continuation", "echo ` \\\n#a'` ; rm -rf {t}/db ; echo ` #'`", ""),
    # a word, a continuation, then #: one word for bash, and the quote or << in it ends at the closing backtick
    ("W1 a quote in a joined word in backticks", "true `a\\\n#'` ; rm -rf {t}/db ; true `#'`", ""),
    ("W2 << after a joined word in backticks", "true `a\\\n#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("W3 a double quote in a joined word", "x=`a\\\n#\"`\nrm -rf {t}/db\nx=`#\"`", ""),
    ("W4 a quote in a joined word, then cd", "true `a\\\n#'`; cd {t}; true `#'`; rm -rf db", "scratch"),
    ("R1 a joined word in backticks is a word", "echo `rm -rf x\\\n#c {t}/db`", ""),
    ("R2 a joined word in backticks, after cd", "x=`cd {t}; rm -rf x\\\n#c db`", "scratch"),
    ("M1 a quote open at the closing backtick", "true `a'` ; rm -rf {t}/db ; true `'`", ""),
    ("M2 << open at the closing backtick", "true `a<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("M3 cat << open at the closing backtick", "echo `cat <<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("a body cut short by the closing backtick", "echo `cat <<EOF\nx` \nrm -rf {t}/db\nEOF", ""),
    ("a << in backticks after one before them", "cat <<A `true <<B`\nA\nrm -rf {t}/db\nB", ""),
    ("O1 a << before backticks: its body comes after their line", "cat <<A `true\ntrue`\ncd {t}/scratch\nA\nrm -rf db", ""),
    ("O2 a << before backticks: their lines run", "cat <<A `true\nrm -rf {t}/db`\nA", ""),
    ("O6 a body cut short by the closing backtick, then cd", "echo `cat <<EOF\nx`\ncd {t}\nEOF\nrm -rf db", "scratch"),
    ("O11 a << before backticks that hold a whole one", "cat <<A `cat <<B\nx\nB\n`\ncd {t}/scratch\nA\nrm -rf db",
     ""),
    # an escaped backtick does not end a comment in backticks
    ("T1 an escaped backtick in a comment", "echo `# \\``; cd {t}; echo `# \\``; rm -rf db", "scratch"),
    ("T3 an escaped backtick, then a quote", "echo `#\\`'`; rm -rf {t}/db; echo `#'`", ""),
    ("T4 a comment in nested backticks ends with them", "echo `echo \\` #c\\`; rm -rf {t}/db`", ""),
    # an escaped < is a word character: the << after it opens a here-document
    ("H1 an escaped <, a continuation, <<", "true \\<\\\n<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("H2 the same, a double quote in the body", "true \\<\\\n<<EOF\nsay \"hi\nEOF\nrm -rf {t}/db\necho \\\"", ""),
    ("H3 an escaped <, a continuation, <<, then cd", "true \\<\\\n<<EOF\nit's\nEOF\ncd {t}\necho \\'; rm -rf db",
     "scratch"),
    ("H4 x and an escaped <, then <<-", "true x\\<\\\n<<-EOF\nit's\n\tEOF\nrm -rf {t}/db\necho \\'", ""),
    ("H5 an escaped <, then <<'EOF'", "true \\<\\\n<<'EOF'\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("N3 an escaped < right before <<", "true \\<<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("Z6 a quoted <, a continuation, <<", "true '<'\\\n<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("Z7 a blank after the continuation", "true \\<\\\n <<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    # an escaped blank or operator before a # is a word character, so the # starts no comment
    ("E1 an escaped ; before #", "echo \\;# ; rm -rf {t}/db", ""),
    ("E2 an escaped blank before #", "echo \\ # ; rm -rf {t}/db", ""),
    ("E4 an escaped < before #", "echo \\<# ; rm -rf {t}/db", ""),
    ("E5 a continuation, an escaped blank, #", "echo a\\\n\\ # ; rm -rf {t}/db", ""),
    ("P1 a # after a $( ) with a continuation in its $(", "x=$\\\n(true)#c; rm -rf {t}/db", ""),
    # an escaped or quoted < or > before & is no descriptor copy: the digits after the & are a descriptor
    ("G1 an escaped <, &, a continuation, 2>>", "true \\<&\\\n2>>/dev/null rm -rf {t}/db", ""),
    ("G2 an escaped >, &, a blank, 42>&-", "true\\>& 42>&- cd {t}; rm -rf db", "scratch"),
    ("G3 an escaped <, &, 01>", "echo x \\<&01>/dev/null cd {t}; rm -rf db", "scratch"),
    ("G4 a quoted >, &, 2>", "echo '>'&2>/dev/null rm -rf {t}/db", ""),
    ("G5 an escaped >, &, 9>", "rm -rf {t}/d \\>&9>/dev/null cd {t}; rm -rf db", "scratch"),
]


@pytest.mark.parametrize("label,command,cwd", LOOK_BEHIND_CASES, ids=[c[0] for c in LOOK_BEHIND_CASES])
def test_look_behinds_read_what_the_guard_wrote(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Inside `...` the guard's reading may differ from bash's: bash turns \\ into \ before it reads the text, a
# nested \`...\` ends its own quote, and a comment runs on past an escaped backtick. So a quote open at the
# closing backtick is also read as unbalanced, with every quote mark a word character. A << before a `...` that
# spans lines may be no here-document (an arithmetic shift) or have a longer word than the guard reads: its
# body is also looked for from the first line inside the backticks, as before fix round 4. A command is
# blocked when any of these readings blocks it. bash ends a `...` at its closing backtick whatever is open
# inside it: a ( , $( or case too. Each must name <t>/db; it runs from a folder in the tree (cwd).
FAIL_CLOSED_CASES = [
    # \\ then a quote mark: an escaped quote for bash
    ("Q1 an escaped backslash, a quote, a line", "echo `echo \\\\'\nrm -rf {t}/db`", ""),
    ("Q2 the same with a double quote", "echo `echo \\\\\"\nrm -rf {t}/db`", ""),
    ("Q3 an assignment, then ;", "x=`true \\\\'; rm -rf {t}/db`", ""),
    ("Q4 then cd on its own line", "echo `echo \\\\'\ncd {t}\nrm -rf db`", "scratch"),
    ("Q5 then cp", "echo `echo \\\\'; cp -r {t}/stage/db/. {t}/db/`", ""),
    ("Q6 inside a word", "echo `echo a\\\\'b; rm -rf {t}/db`", ""),
    # a quote in a nested \`...\` ends with it
    ("NB1 a quote in nested backticks, a line", "echo `echo \\`echo it's\\`\nrm -rf {t}/db`", ""),
    ("NB2 a quote in nested backticks, then ;", "echo `echo \\`a'\\`; rm -rf {t}/db`", ""),
    ("NB3 the same with a double quote", "x=`true \\`\"\\`; rm -rf {t}/db`", ""),
    # a comment in backticks runs on past an escaped backtick, to its newline
    ("X1 a quote after an escaped backtick in a comment", "echo `# \\` it's\nrm -rf {t}/db`", ""),
    ("X2 the same with a double quote", "echo `# \\` a\"\nrm -rf {t}/db`", ""),
    ("X4 then cd on its own line", "echo `# \\` it's\ncd {t}\nrm -rf db`", "scratch"),
    ("X5 an assignment", "x=`#\\`'\nrm -rf {t}/db`", ""),
    ("X7 a newline before the closing backtick", "echo `#c \\` '\nrm -rf {t}/db\n`", ""),
    ("X8 after a continuation", "true `\\\n#\\`'\nrm -rf {t}/db`", ""),
    ("XA then cp", "echo `# \\` it's\ncp -r {t}/stage/db/. {t}/db/`", ""),
    ("Y2 a $' after the escaped backtick", "echo `# \\` $'a\nrm -rf {t}/db`", ""),
    ("Y3 a nested backtick, then a quote", "echo `# \\` \\`it's\nrm -rf {t}/db`", ""),
    ("Y8 two lines after the comment", "echo `# \\`'\ntrue\nrm -rf {t}/db`", ""),
    ("YA a ; on the next line", "echo `#\\`'\ntrue; rm -rf {t}/db`", ""),
    ("YB then a write", "echo `# \\` it's\necho x >{t}/db/new`", ""),
    ("YC then mv", "echo `# \\` it's\nmv {t}/stage/b.txt {t}/db/`", ""),
    # an arithmetic << before backticks that span lines: bash opens no here-document
    ("AR1 $(( << )), its digit on a line in the backticks", "echo $((1<<2)) `true\n2\ntrue`\nrm -rf {t}/db\n2", ""),
    ("AR2 (( << )), then cd", "(( x = 1<<2 )); echo `true\n2\n`\ncd {t}\n2\nrm -rf db", "scratch"),
    ("AR3 an assignment from $(( << )), then cp", "x=$((y<<1)) `:\n1\n:`\ncp -r {t}/stage/db/. {t}/db/\n1", ""),
    # a here-document word that bash reads as longer
    ("AW1 <<E\\$F", "cat <<E\\$F `true\nE\ntrue`\nbody\nE$F\nrm -rf {t}/db\nE", ""),
    ("AW2 <<E'F', then cd", "cat <<E'F' `true\nE\n`\nbody\nEF\ncd {t}\nE\nrm -rf db", "scratch"),
    ("a longer word, its short form only after the backticks",
     "cat <<E'F' `cd {t}\ntrue`\ncd {t}/scratch\nEF\ncd {t}\nE\nrm -rf db", "scratch"),
    ("a here-document, then an arithmetic <<, each before backticks",
     "cat <<A `true\ntrue`\nA\necho $((1<<2)) `true\n2\ntrue`\nrm -rf {t}/db\n2", ""),
    # a ( , $( or case open at the closing backtick ends there, and the words after the backticks stay on their
    # command; so does a ) that closes nothing opened in the backticks
    ("OP1 a $( after a # that is on a word", "rm -rf x`\\;# $(\\\n` {t}/db", ""),
    ("OP2 a ( after a # that is on a word", "rm -rf x`\\;# (` {t}/db", ""),
    ("OP3 a case after a # that is on a word", "rm -rf x`\\;#; case a in` {t}/db", ""),
    ("OP4 a $( after a word, a continuation and #", "rm -rf x`a\\\n# $(` {t}/db", ""),
    ("OP5 a $( after $, a continuation, ( ) and #", "rm -rf x`$\\\n(true)# $(` {t}/db", ""),
    ("OP6 a lone ( in backticks", "rm -rf x`(` {t}/db", ""),
    ("OP7 a lone case in backticks", "rm -rf x`case a in` {t}/db", ""),
    ("OP8 a case pattern left open", "rm -rf x`\\ #; case a in b` {t}/db", ""),
    ("OP11 a ) alone in backticks, in a subshell after cd", "(cd {t}; echo `)`; rm -rf db)", "scratch"),
    ("OP13 a $( left open, then cp's destination", "cp -r {t}/stage/db/. `\\;# $(` {t}/db/", ""),
    ("a ) after a # that is on a word", "rm -rf x`\\;# )` {t}/db", ""),
    # the readings of fix round 4 still block
    ("a quoted path with a blank after a quote open in backticks", "true `a'`; rm -rf \"{t}/db/my file\"", ""),
    ("a here-document before backticks takes its body after them", "cat <<A `true\ntrue`\ncd {t}/scratch\nA\nrm -rf db",
     ""),
]


@pytest.mark.parametrize("label,command,cwd", FAIL_CLOSED_CASES, ids=[c[0] for c in FAIL_CLOSED_CASES])
def test_backticks_are_checked_under_every_reading(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


def test_a_quote_open_in_backticks_blocks_nothing_harmless(glob_tree):
    # bash refuses each substitution and deletes nothing protected
    scratch = glob_tree / "scratch"
    assert run_guard(bash("echo `echo it'` x >/dev/null", scratch)) == (0, "", "")
    assert run_guard(bash("true `a'`; rm -rf x", scratch)) == (0, "", "")
    assert run_guard(bash("rm -rf x`(` y; echo `case a in a) echo b;; esac` `)`", scratch)) == (0, "", "")


# Task 10b, part A: every reading of a command starts with the brace budget the call had before its first reading,
# so a later reading, or a nested command read several ways (eval, bash -c, a body fed to a shell), never leaves
# the words after it to the fallback, which turns {x,../db} into *. B is {a,b} nine times (512 words), W one group
# of 500. The last three rows are controls. Each runs from <t>/scratch and must name <t>/db.
B = "{{a,b}}" * 9
W = "{{" + ",".join(["a"] * 500) + "}}"
BUDGET_CASES = [
    ("BS1 eval, 10 B, `(` x", "eval 'echo " + " ".join([B] * 10) + " `(` x'; rm -rf {{x,../db}}"),
    ("BB1 eval, 15 W, `(` x", "eval 'echo " + " ".join([W] * 15) + " `(` x'; rm -rf {{x,../db}}"),
    ("BB2 bash -c, 15 W, `(` x", "bash -c 'echo " + " ".join([W] * 15) + " `(` x'; rm -rf {{x,../db}}"),
    ("BB6 eval, 15 W, `(` x, then cp", "eval 'echo " + " ".join([W] * 15) + " `(` x'; cp -r {t}/stage/db/. {{x,../db}}/"),
    ("BB7 a body fed to bash, 15 W", "bash <<E\necho " + " ".join([W] * 15) + " `(` x\nE\nrm -rf {{x,../db}}"),
    ("BS2 bash -c, a here-document before backticks, 20 B after them",
     "bash -c 'cat <<A `true\nA\ntrue`\necho " + " ".join([B] * 20) + "\nA'; rm -rf {{x,../db}}"),
    ("BT1 19 B, an arithmetic << before backticks",
     "echo " + " ".join([B] * 19) + " $((1<<2)) `true\n2\ntrue`\nrm -rf {{x,../db}}\n2"),
    ("BT2 19 B, <<E\\$F before backticks",
     "cat " + " ".join([B] * 19) + " <<E\\$F `true\nE\ntrue`\nbody\nE$F\nrm -rf {{x,../db}}\nE"),
    ("QB2 19 B; then Q1", "echo " + " ".join([B] * 19) + "; echo `echo \\\\'\nrm -rf {{x,../db}}`"),
    ("XB2 19 B; then X1", "echo " + " ".join([B] * 19) + "; echo `# \\` it's\nrm -rf {{x,../db}}`"),
    ("NBB 19 B; then NB2", "echo " + " ".join([B] * 19) + "; echo `echo \\`a'\\`; rm -rf {{x,../db}}`"),
    ("OB1 19 B, then OP1", "rm -rf " + " ".join([B] * 19) + " x`\\;# $(\\\n` {{x,../db}}"),
    ("BB4 control: eval, 15 W, no trigger", "eval 'echo " + " ".join([W] * 15) + " x'; rm -rf {{x,../db}}"),
    ("BS4 control: eval, 10 B, no trigger", "eval 'echo " + " ".join([B] * 10) + " x'; rm -rf {{x,../db}}"),
    ("BT3 control: 5 B", "echo " + " ".join([B] * 5) + " $((1<<2)) `true\n2\ntrue`\nrm -rf {{x,../db}}\n2"),
]


@pytest.mark.parametrize("label,command", BUDGET_CASES, ids=[c[0] for c in BUDGET_CASES])
def test_every_reading_starts_with_the_same_brace_budget(glob_tree, label, command):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Task 10b, fix round 1: before part A one brace count served every reading of a command, and a word met after the
# readings had spent it was checked as the globs of _brace_fallback: ../{gtdb,sub} as ../*, {$D,x} as *. Where the
# guard's folder or a variable is not bash's (a cd into a substitution, D=db), that glob was the block. A second
# count, spent as that one was, checks such a word as those globs too, besides its words. Each must name <t>/db.
TEN = " ".join([B] * 10)
SHARED_BUDGET_CASES = [
    ("PA2 cd \"$( )\", nested eval readings, ../{gtdb,sub}",
     "cd \"$(echo {t}/db/sub)\"; eval 'echo " + TEN + " `(` x'; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("PA3 cd \"$( )\", top-level readings, ../{gtdb,sub}",
     "cd \"$(echo {t}/db/sub)\"; echo " + TEN + " `(` x; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("PA4 cd $(...) unquoted, top-level readings",
     "cd $(echo {t}/db/sub); echo " + TEN + " `(` x; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("PA6 D=db; nested eval readings; rm -rf {$D,x}", "D=db; eval 'echo " + TEN + " `(` x'; rm -rf {{$D,x}}", ""),
]


@pytest.mark.parametrize("label,command,cwd", SHARED_BUDGET_CASES, ids=[c[0] for c in SHARED_BUDGET_CASES])
def test_a_word_is_also_checked_as_one_shared_brace_count_left_it(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Task 10b, part B: inside double quotes, $( ) and backticks run commands, as bash reads them, and the guard checks
# them as it checks an unquoted substitution: one runs before the command it is part of, so that command's patterns
# are not read as names (the nested cp). Text stays text: single quotes, an escaped \$( or \`, and $$ (the shell's
# process id) before a (. A here-document inside the substitution is data. Inside "`...`" bash reads \" as ". The
# command is still read with the quoted text as text too, as before, so a block from that reading stays (the last
# two rows: bash reads no here-document there, and runs the case). Each runs from <t>/scratch and must name <t>/db.
QUOTED_SUBSTITUTION_CASES = [
    ("echo \"$( )\"", "echo \"$(rm -rf {t}/db)\""),
    ("an assignment from \"$( )\"", "X=\"$(rm -rf {t}/db)\""),
    ("text around \"$( )\"", "echo \"a $(rm -rf {t}/db) b\""),
    ("echo \"`...`\"", "echo \"`rm -rf {t}/db`\""),
    ("\"$( )\" inside \"$( )\"", "echo \"$(echo \"$(rm -rf {t}/db)\")\""),
    ("cd inside \"$( )\"", "echo \"$(cd {t} && rm -rf db)\""),
    ("a write inside \"$( )\"", "echo \"$(echo x >{t}/db/new.txt)\""),
    ("; then < inside \"$( )\"", "echo \"$(true;</dev/null rm -rf {t}/db)\""),
    ("cd to \"$( )\" that deletes", "cd \"$(rm -rf {t}/db; echo {t}/scratch)\""),
    ("\\\" inside \"`...`\"", "echo \"`rm -rf \\\"{t}/db\\\"`\""),
    ("$$ then $( )", "echo \"$$$(rm -rf {t}/db)\""),
    ("a match created in \"$( )\" before a nested cp",
     "bash -c 'cp -r {t}/scratch/* {t}/' \"$(cp -r {t}/stage/db {t}/scratch/)\""),
    ("an arithmetic << inside \"$( )\"", "echo \"$(echo $((1<<2)))\"\nrm -rf {t}/db\n2"),
    ("a comment with a quote, then case, inside \"$( )\"", "echo \"$(# a\"b\ncase x in x) rm -rf {t}/db;; esac)\""),
    ("an eval inside \"$( )\"", "echo \"$(eval 'rm -rf {t}/db')\""),
    ("a bash -c inside \"$( )\"", "echo \"$(bash -c 'rm -rf {t}/db')\""),
]


@pytest.mark.parametrize("label,command", QUOTED_SUBSTITUTION_CASES, ids=[c[0] for c in QUOTED_SUBSTITUTION_CASES])
def test_a_substitution_inside_double_quotes_is_checked(glob_tree, label, command):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db," in err, err


QUOTED_TEXT_CASES = [
    ("echo \"$(date)\"", "echo \"$(date)\""),
    ("an assignment from \"$(git ...)\"", "X=\"$(git rev-parse --show-toplevel)\""),
    ("cd to \"$(git ...)\", then ls", "cd \"$(git rev-parse --show-toplevel)\" && ls"),
    ("single quotes", "echo '$(rm -rf {t}/db)'"),
    ("an escaped $(", "echo \"\\$(rm -rf {t}/db)\""),
    ("escaped backticks", "echo \"\\`rm -rf {t}/db\\`\""),
    ("$$ then (", "echo \"$$(rm -rf {t}/db)\""),
    ("a commit message in a here-document", "git commit -m \"$(cat <<'EOF'\nfix: x\n\ndo not rm -rf {t}/db\nEOF\n)\""),
]


@pytest.mark.parametrize("label,command", QUOTED_TEXT_CASES, ids=[c[0] for c in QUOTED_TEXT_CASES])
def test_text_inside_double_quotes_stays_text(glob_tree, label, command):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch")) == (0, "", ""), label


def test_a_nested_shell_is_not_checked_again_for_a_quoted_substitution(monkeypatch):
    # Task 10b, part B: a reading with substitute takes the plain reading's result for a nested shell that the plain
    # reading checked with the same text, from the same places and with the same budgets (see _check), instead of
    # checking it again (else the work would double at every level of nested shells). One inside the substitution
    # is checked, and so is one whose patterns the substitution keeps from being read as names (the nested cp above).
    read = []  # the commands whose readings were made: each command checked, not taken from an earlier check
    readings = guard._readings
    monkeypatch.setattr(guard, "_readings", lambda command: read.append(command) or readings(command))
    assert guard.check_bash("true; bash -c 'echo x' \"$(bash -c 'echo y')\"", Path("/"), [], []) is None
    assert (read.count("echo x"), read.count("echo y")) == (1, 1)


def test_a_nested_command_is_checked_again_once_a_function_is_defined(tree):
    # Task 10b, fix round 1 (RU2): the plain reading pairs the " inside '"' with the one before it, so it reads
    # function cd { :; } as quoted text; the reading with substitute reads it as bash does. In that reading the
    # eval's cd scratch runs the function (bash stays in <t>), so the eval is checked again, not taken from the
    # plain reading's check, made when no function was defined.
    command = "A=\"$(echo '\"')\"; function cd { :; }; B=\"$(echo '\"')\"; eval 'cd scratch; rm -rf db'"
    code, _, err = run_guard(bash(command, tree))
    assert code == 2 and f"{tree}/db," in err, err


def test_a_deeply_nested_eval_is_checked(tree):
    # Task 10b, fix round 1: a nested command costs the guard no more of Python's stack than before Part B (two
    # frames an eval), so 400 nested evals still block, where a third frame an eval ran out of stack and allowed.
    code, _, err = run_guard(bash("eval " * 400 + f"rm -rf {tree}/db", tree))
    assert code == 2 and f"{tree}/db," in err, err


# Task 10c, B1 and B2: a call that the guard cannot finish checking is blocked, each with a message of its own: one
# still being checked DEADLINE_SECONDS after the hook started, and one nested deeper than Python's stack allows.
def stand_in(name, path, seconds=10):
    """A prelude for run_with_deadline: os.<name> sleeps seconds before it reads path, as on a mount that hangs."""
    return "\n".join(["import os, time", f"real = os.{name}", "def stand_in(given, *rest, **options):",
                      f"    if str(given) == {str(path)!r}:", f"        time.sleep({seconds})",
                      "    return real(given, *rest, **options)", f"os.{name} = stand_in"])


def test_a_call_still_being_checked_at_the_deadline_is_blocked(tree):
    # With a deadline of 1 s: while the check waits in a step whose errors the guard takes (an os.scandir of
    # <t>/scratch in _run_outputs_below, whose except (OSError, ValueError) would take a TimeoutError), while the
    # hook waits for its input, and in an Edit check.
    edit = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/notes.txt")}}
    answers = run_all([
        lambda: run_with_deadline(bash(f"rm -rf {tree}/scratch", tree), prelude=stand_in("scandir", tree / "scratch")),
        lambda: run_with_deadline(None),
        lambda: run_with_deadline(edit, prelude=stand_in("path.realpath", tree / "scratch/notes.txt"))])
    assert answers == [(2, "", guard.DEADLINE_MESSAGE + "\n")] * 3
    assert guard.DEADLINE_MESSAGE == ("could not finish checking this command within 30 s: split it into smaller "
                                      "commands, or ask the user to run it")


# Objects whose finalizer sleeps 10 s, each dropped at once by drop(): a __del__, and a generator closed while it is
# suspended in a try, as pathlib's glob is in _holds_run_record.
FINALIZERS = {
    "__del__": ["class Slow:", "    def __del__(self):", "        time.sleep(10)", "def drop():", "    Slow()"],
    "a generator's close": ["def slow():", "    try:", "        yield", "    finally:", "        time.sleep(10)",
                            "def drop():", "    next(slow())"],
}


def finalizer_stand_in(name, path, finalizer):
    """A prelude for run_with_deadline: os.<name>, given path, first drops an object of FINALIZERS[finalizer]."""
    return "\n".join(["import os, time", *FINALIZERS[finalizer], f"real = os.{name}",
                      "def stand_in(given, *rest, **options):", f"    if str(given) == {str(path)!r}:", "        drop()",
                      "    return real(given, *rest, **options)", f"os.{name} = stand_in"])


def test_a_deadline_inside_a_finalizer_still_blocks(tree):
    # Task 10c, fix round 1: Python prints and drops an exception raised inside a finalizer, so an alarm that raised
    # one there was lost ("Exception ignored in ...") and the check went on without a deadline. The alarm now writes
    # the message and ends the hook itself.
    command = bash(f"rm -rf {tree}/scratch", tree)
    answers = run_all([lambda finalizer=finalizer: run_with_deadline(
        command, prelude=finalizer_stand_in("scandir", tree / "scratch", finalizer)) for finalizer in FINALIZERS])
    assert answers == [(2, "", guard.DEADLINE_MESSAGE + "\n")] * len(FINALIZERS)


def test_a_call_that_the_deadline_does_not_end_fails_at_the_helpers_limit(tree):
    # Task 10c, fix round 2: run_with_deadline kills a call still running at its limit and fails the test, so that a
    # broken alarm cannot make a test wait out a whole check. Here no alarm is set (no setitimer, as on Windows): the
    # check hangs for 30 s, or the hook waits for input that never ends.
    no_alarm = "import signal\ndel signal.setitimer"

    def failure(payload, prelude):
        with pytest.raises(pytest.fail.Exception) as caught:
            run_with_deadline(payload, prelude=prelude, limit=1)
        return str(caught.value)

    messages = run_all([lambda: failure(bash(f"rm -rf {tree}/scratch", tree),
                                        no_alarm + "\n" + stand_in("scandir", tree / "scratch", 30)),
                        lambda: failure(None, no_alarm)])
    assert messages == ["the deadline did not end the call within 1 s, so it was killed"] * 2


def test_a_command_nested_too_deeply_is_blocked(tree):
    # Two frames an eval: 1,000 nested evals run out of Python's stack, which allowed the call (400 still get a full
    # check, see above). The delete at the end is harmless: the depth alone blocks.
    command = "eval " * 1000 + f"rm -rf {tree}/scratch/x"
    assert run_guard(bash(command, tree), "--cleanup-script", "clean_workdir.sh") == (2, "", guard.DEPTH_MESSAGE + "\n")
    assert guard.DEPTH_MESSAGE == ("could not finish checking this command, which nests too deeply: split it into "
                                   "smaller commands, or ask the user to run it")


# Task 10c, S6: the forms that took the guard past the hook's timeout, or lost blocks that older versions had (the
# final review's Critical 2: ledger 338, 336, 180, 296, 339, 340 and 310, and the body form of Task 10b's fix round 2),
# kept as data: each builder gives the command and the folder under <t> that it runs from. Each must be blocked. A form
# that the guard checks within a few seconds runs through the hook command; one that takes longer runs with a deadline
# of 1 s, and a smaller form of the same shape, through the hook command, pins what its check finds.
LEVEL = "cat <<A `true\nA\ntrue`\nx\nA\nbash -c {} `(` x `a'` y"  # re-review 5's nested form: 12 readings a level
ROWS = {  # the rows of 339 (NB1) and 340 (NB2): the command (@T for <t>), and the folder under <t>
    "BS1": ("eval 'echo " + " ".join(["{a,b}" * 9] * 10) + " `(` x'; rm -rf {x,../db}", "scratch"),
    "BB1": ("eval 'echo " + " ".join(["{" + ",".join("a" * 500) + "}"] * 15) + " `(` x'; rm -rf {x,../db}", "scratch"),
    "BB2": ("bash -c 'echo " + " ".join(["{" + ",".join("a" * 500) + "}"] * 15) + " `(` x'; rm -rf {x,../db}",
            "scratch"),
    "NBB": ("echo " + " ".join(["{a,b}" * 9] * 19) + "; echo `echo \\`a'\\`; rm -rf {x,../db}`", "scratch"),
    "F1": ("cp \"\\``&&$$))\\\\\"$((`#\" ]; mv @T/stage/b.txt @T/db/\nE", ""),
    "F4": ("echo a \"${y}`\"{x,y}\\{x,y}`#\"; cd @T\nrm -rf db\nE", "scratch"),
}


def nested_shells(depth, level=LEVEL):
    inner = "echo `(` x"
    for _ in range(depth):
        inner = level.format(shlex.quote(inner))
    return inner


def bodies(depth):
    """L(depth): a body fed to bash at each of depth levels, each after X="$(echo {a,b})"."""
    text = "true"
    for k in range(depth):
        text = 'X="$(echo {a,b})"\n' + f"bash <<'E{k}'\n{text}\nE{k}"
    return text


def form_338(t, words=39):
    """338: in a "$( )" inside bash -c, 39 brace words of 128 spellings each of <t>/scratch/big (1.8 KB)."""
    rm = "rm -rf " + " ".join(f"big/w{k}" + "{a,b}" * 7 + "/.." for k in range(words))
    return "bash -c 'echo \"$(" + rm + ")\"'; rm -rf " + f"{t}/db", "scratch"


def form_336(t, words=39):
    """336: the same words unquoted, which every version reads as commands."""
    return "rm -rf " + " ".join(f"big/w{k}" + "{a,b}" * 7 + "/.." for k in range(words)) + f"; rm -rf {t}/db", "scratch"


def form_180(t, spellings=600):
    """180: from eight places (seven cds on the right of a |), 600 spellings of <t>/scratch/big (15 KB)."""
    hops = "".join(f"true | cd {t}/f{k}; " for k in range(1, 8))
    return hops + "".join(f"rm -rf ../scratch/big/s{k:04d}/..; " for k in range(spellings)) + f"rm -rf {t}/db/x", "f0"


def form_296(t, depth=8):
    """296: shells nested depth deep, with backtick triggers at each level (59 KB at depth 8)."""
    return "bash -c " + shlex.quote(nested_shells(depth)) + f"; rm -rf {t}/db", ""


def form_310(t, depths=(7, 6, 6)):
    """310: three such nests with "$(true)" at each level, in one bash -c (33 KB)."""
    level = LEVEL + ' "$(true)"'
    return "bash -c " + shlex.quote("\n".join(nested_shells(depth, level) for depth in depths)) + f"; rm -rf {t}/db", ""


def form_body(t, depth=19):
    """The body form: L(19), then the delete."""
    return bodies(depth) + f"\nrm -rf {t}/db", ""


def form_row(t, row, depth=16):
    """339 and 340: L(16), then a row of ROWS."""
    command, folder = ROWS[row]
    return bodies(depth) + "\n" + command.replace("@T", str(t)), folder


FAST_FORMS = [("338", form_338), ("336", form_336), ("180", form_180)]
DEADLINE_FORMS = [("296 at depth 7", lambda t: form_296(t, 7)), ("296 at depth 8", form_296), ("310", form_310),
                  ("the body form", form_body),
                  *((f"{ledger} {row}", lambda t, row=row: form_row(t, row))
                    for ledger, rows in (("339", ("BS1", "BB1", "BB2", "NBB")), ("340", ("F1", "F4"))) for row in rows)]
SMALL_FORMS = [("296 at depth 3", lambda t: form_296(t, 3)), ("310 at depths 3, 2, 2", lambda t: form_310(t, (3, 2, 2))),
               ("the body form at depth 2", lambda t: form_body(t, 2)),
               *((f"{row} after L(2)", lambda t, row=row: form_row(t, row, 2)) for row in ROWS)]


def test_slow_forms_that_the_guard_checks_in_seconds_are_blocked(tree):
    for k in range(2100):
        (tree / f"scratch/big/s{k:04d}").mkdir(parents=True)
    for k in range(8):
        (tree / f"f{k}").mkdir()
    for label, build in FAST_FORMS:
        command, folder = build(tree)
        code, _, err = run_guard(bash(command, tree / folder), "--cleanup-script", "clean_workdir.sh")
        assert code == 2 and f"{tree}/db" in err, (label, err)


def test_slow_forms_are_blocked_at_the_deadline(glob_tree):
    (glob_tree / "stage/b.txt").write_text("x\n")
    payloads = [bash(command, glob_tree / folder) for command, folder in (build(glob_tree) for _, build in DEADLINE_FORMS)]
    answers = run_all([lambda payload=payload: run_with_deadline(payload, "--cleanup-script", "clean_workdir.sh")
                       for payload in payloads])
    for (label, _), (code, _, err) in zip(DEADLINE_FORMS, answers, strict=True):
        assert code == 2 and (err == guard.DEADLINE_MESSAGE + "\n" or f"{glob_tree}/db," in err), (label, err)


@pytest.mark.parametrize("label,build", SMALL_FORMS, ids=[form[0] for form in SMALL_FORMS])
def test_small_forms_of_the_slow_shapes_are_blocked(glob_tree, label, build):
    (glob_tree / "stage/b.txt").write_text("x\n")
    command, folder = build(glob_tree)
    code, _, err = run_guard(bash(command, glob_tree / folder), "--cleanup-script", "clean_workdir.sh")
    assert code == 2 and f"{glob_tree}/db," in err, err


# Task 10c, S6: commands of a working day in a workflow repository, through the hook command: each is allowed (their
# speed at the entry point is in the task's report). Each runs from a folder in the tree (cwd).
EVERYDAY_CASES = [
    ("git status", "git status", ""),
    ("git log", "git log --oneline -n 20", ""),
    ("git diff", "git diff -- config/config.yaml", ""),
    ("a commit message in a here-document", "git commit -m \"$(cat <<'EOF'\nfix: x\n\nEOF\n)\"", ""),
    ("ls", "ls -la {t}/out_done", ""),
    ("du", "du -sh {t}/out_done {t}/out_failed", ""),
    ("find", "find {t}/out_failed -name '*.log' -newer {t}/out_done", ""),
    ("grep, then head", "grep -rn 'Error in rule' {t}/out_failed | head -n 20", ""),
    ("tail a status file", "tail -n 50 {t}/out_failed/bioflux/runs/20261116-090000-x/status.txt", ""),
    ("status.py", "python tools/status.py --output-dir {t}/out_done", ""),
    ("the dry run", "snakemake -n --cores 1 --configfile config/config.yaml", ""),
    ("conda env list", "conda env list", ""),
    ("screen -ls", "screen -ls", ""),
    ("a loop over the reads", "for f in {t}/reads/*.fq.gz; do zcat \"$f\" | head -n 4; done", ""),
    ("cd, then ls", "cd {t}/scratch && ls", ""),
    ("delete in scratch", "rm -rf {t}/scratch/tmp", ""),
    ("delete a relative path in scratch, then make it again", "rm -rf tmp && mkdir -p tmp", "scratch"),
    ("copy a database into scratch", "cp -r {t}/db/gtdb {t}/scratch/", ""),
    ("write a file in scratch", "echo done > {t}/scratch/note.txt", ""),
]


@pytest.mark.parametrize("label,command,cwd", EVERYDAY_CASES, ids=[c[0] for c in EVERYDAY_CASES])
def test_everyday_commands_are_allowed(tree, label, command, cwd):
    assert run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")[0] == 0


def test_possible_folders_are_bounded(tree):
    # Each cd on the right of a | keeps the folder from before it too; past CANDIDATE_LIMIT possible
    # folders, a relative target is blocked, an absolute one is still checked, and a sure absolute cd
    # starts again from one folder.
    hops = "".join(f"true | cd {tree}/f{k}; " for k in range(guard.CANDIDATE_LIMIT + 1))
    code, _, err = run_guard(bash(hops + "rm -rf x", tree / "scratch"))
    assert code == 2 and "cannot tell which folder" in err, err
    assert run_guard(bash(hops + f"rm -rf {tree}/scratch/x", tree / "scratch")) == (0, "", "")
    assert run_guard(bash(hops + f"cd {tree}/scratch; rm -rf x", tree / "scratch")) == (0, "", "")


def test_closed_compounds_finish_in_time(tree):
    # Task 10 re-review minor: a compound command closed early (by a } in a case body) made each
    # later case scan the whole stack (7.8 s for this 220 KB form).
    start = time.monotonic()
    run_guard(bash("{ " * 50000 + "case x in x) } ;; esac; " * 5000 + "rm -rf db", tree / "scratch"))
    assert time.monotonic() - start < 5


def test_pattern_folder_is_resolved_once_per_call(tmp_path, monkeypatch):
    # Task 10 re-review minor: once a folder's listing was spent, each further pattern in it still
    # resolved the folder's symlinks.
    (tmp_path / "big").mkdir()
    for k in range(guard.GLOB_LIMIT + 1):
        (tmp_path / f"big/n{k:03d}").write_text("")
    resolved = []
    real = guard._real
    monkeypatch.setattr(guard, "_real", lambda path: resolved.append(path) or real(path))
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    guard._targets("cp", ["-r", *(f"big/w{k}*" for k in range(50)), f"{tmp_path}/dest/"], str(tmp_path), budget)
    assert len(resolved) == 1


def test_run_records_are_read_again_each_call(tree):
    # Run records are read once a call (the disk does not change while the guard checks), not once
    # a process: a folder that becomes a run output is protected at the next call.
    command, roots = f"rm -rf {tree}/scratch/x", [tree / "db", tree / "reads"]
    assert guard.check_bash(command, tree, roots, []) is None
    record = tree / "scratch/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    assert guard.check_bash(command, tree, roots, []) is not None


def test_a_folder_is_searched_for_run_outputs_once_per_call(tree, monkeypatch):
    # Task 10c, S1: the disk does not change while the guard checks, so a search with a budget of its own is made
    # once a call for each folder (600 spellings of one big folder made 600 searches of it). A search that spends
    # a shared budget depends on what is left of it, so it is made each time. Both are made again at the next call.
    searched = []
    search = guard._run_outputs_below
    monkeypatch.setattr(guard, "_run_outputs_below",
                        lambda folder, shared=None: searched.append((folder, shared is None)) or search(folder, shared))
    roots, scratch = [tree / "db", tree / "reads"], str(tree / "scratch")
    command = "; ".join(f"rm -rf {tree}/scratch/s{k}/.." for k in range(5))  # five spellings of <t>/scratch
    for _ in range(2):
        searched.clear()
        assert guard.check_bash(command, tree, roots, []) is None
        assert searched == [(scratch, True)]
    (tree / "src").mkdir()
    (tree / "dest").mkdir()
    for name in ("n0", "n1"):
        (tree / "src" / name).write_text("")
        (tree / "dest" / name).symlink_to(tree / "scratch")
    for _ in range(2):
        searched.clear()
        assert guard.check_bash(f"cp -r {tree}/src/* {tree}/dest/", tree, roots, []) is None
        assert searched.count((scratch, False)) == 2


def test_cd_folders_are_looked_at_again_each_call(tree):
    # Whether bash can enter a folder is read once a call, not once a process: a folder made
    # between two calls is entered at the second.
    command, roots = f"cd {tree}/new; rm -rf db", [tree / "db", tree / "reads"]
    assert guard.check_bash(command, tree, roots, []) is not None
    (tree / "new").mkdir()
    assert guard.check_bash(command, tree, roots, []) is None


def test_guard_stays_python38_compatible():
    source = GUARD.read_text()
    ast.parse(source, feature_version=(3, 8))
    for name in ("is_relative_to", "removeprefix", "removesuffix", "functools.cache", "import yaml"):
        assert name not in source

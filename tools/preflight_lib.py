# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Shared preflight checks and the PASS/WARN/FAIL report.

Each workflow's own preflight.py imports this module. Standard library only.
Nothing here deletes anything; save_machine_facts is the only writer, and add_protected_roots
writes through it.

machine.json, in $BIOFLUX_CONFIG_DIR (default ~/.config/bioflux), holds the machine facts:
protected_roots (folders the guard keeps read-only: databases, inputs), downloads_dir (the
shared downloads folder), tmpdir (TMPDIR for runs) and conda_prefix (the shared conda
environments).
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections.abc import Iterator
from dataclasses import asdict, dataclass
from pathlib import Path

TEMPLATE_VERSION = "0.2.1"
PASS, WARN, FAIL = "PASS", "WARN", "FAIL"
GB = 1024**3


@dataclass
class Check:
    name: str
    status: str
    message: str
    fix: str = ""


# ---------------------------------------------------------------- reporting

def _count(checks: list[Check], status: str) -> int:
    return sum(1 for c in checks if c.status == status)


def exit_code(checks: list[Check]) -> int:
    if _count(checks, FAIL):
        return 2
    return 1 if _count(checks, WARN) else 0


def render_text(checks: list[Check]) -> str:
    lines = []
    for c in checks:
        lines.append(f"{c.status}  {c.name}: {c.message}")
        if c.status in (WARN, FAIL) and c.fix:
            lines.append(f"      fix: {c.fix}")
    lines.append(f"{_count(checks, PASS)} passed, {_count(checks, WARN)} warnings, "
                 f"{_count(checks, FAIL)} failures")
    return "\n".join(lines)


def render_json(checks: list[Check], workflow: str) -> str:
    data = {
        "workflow": workflow,
        "template_version": TEMPLATE_VERSION,
        "checks": [asdict(c) for c in checks],
        "summary": {"pass": _count(checks, PASS), "warn": _count(checks, WARN),
                    "fail": _count(checks, FAIL)},
    }
    return json.dumps(data, indent=2, sort_keys=True)


def report(checks: list[Check], workflow: str, as_json: bool) -> int:
    print(render_json(checks, workflow) if as_json else render_text(checks))
    return exit_code(checks)


# ------------------------------------------------------------ machine facts

def config_dir() -> Path:
    env = os.environ.get("BIOFLUX_CONFIG_DIR")
    return Path(env) if env else Path.home() / ".config" / "bioflux"


def load_machine_facts() -> dict:
    path = config_dir() / "machine.json"
    try:
        if not path.exists():
            return {}
        data = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path} is not valid JSON: {exc}") from exc
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not valid UTF-8 text: {exc}") from exc
    except OSError as exc:
        raise ValueError(f"{path} cannot be read: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")  # noqa: TRY004 (brief requires ValueError)
    return data


def check_machine_facts() -> tuple[dict, Check | None]:
    try:
        return load_machine_facts(), None
    except ValueError as exc:
        return {}, Check("machine facts", FAIL, str(exc),
                         fix="repair or remove machine.json, then re-run the preflight")


def save_machine_facts(facts: dict) -> Path:
    folder = config_dir()
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "machine.json"
    fd, tmp = tempfile.mkstemp(dir=folder, prefix=".machine.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(facts, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return path


def dotted_get(config: dict, key: str, default=None):
    node = config
    for part in key.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return node


def _absolute(path: str) -> str:
    return os.path.abspath(os.path.expandvars(os.path.expanduser(path)))


def _guarded_roots(facts: dict) -> list[str]:
    """The protected_roots entries the guard uses: absolute paths after ~ and $VAR, as guard.py reads them."""
    entries = facts.get("protected_roots")
    roots = []
    for entry in entries if isinstance(entries, list) else []:
        if isinstance(entry, str) and entry.strip():
            root = os.path.normpath(os.path.expandvars(os.path.expanduser(entry)))
            if os.path.isabs(root):
                roots.append(root)
    return roots


def _holds_repo(folder: str, repo: str | Path | None) -> bool:
    """Whether folder is the repository or contains it, comparing paths as written and resolved."""
    return repo is not None and _under(_absolute(str(repo)), [folder]) is not None


def check_protected_roots(facts: dict, repo: str | Path | None = None) -> Check:
    """WARN when the guard protects no database or input folder (no machine.json, or no usable
    protected_roots in it), or, given the repository, when a protected root is the repository or
    contains it (the guard then blocks every edit in it); PASS with the number of protected
    folders otherwise."""
    roots = _guarded_roots(facts)
    held = [root for root in roots if _holds_repo(root, repo)]
    if held:
        entry = "that entry" if len(held) == 1 else "those entries"
        call = f"remove_protected_roots({held!r})"
        return Check("protected roots", WARN,
                     "; ".join(f"the protected root {root} is or contains the repository {_absolute(str(repo))}"
                               for root in held) + ", so the guard blocks every edit in the repository",
                     fix=f"show the user {entry}, and after their yes remove {entry} from protected_roots with "
                         f"preflight_lib.{call}, as the check-setup skill shows")
    if roots:
        return Check("protected roots", PASS, f"the guard keeps {len(roots)} folder(s) read-only")
    path = config_dir() / "machine.json"
    where = f"{path} lists no protected_roots" if path.exists() else f"there is no {path}"
    return Check("protected roots", WARN,
                 f"{where}, so the guard protects no database or input folder until protected_roots lists them",
                 fix="run the check-setup skill: it shows the database and input folders and adds them after "
                     "the user agrees")


def add_protected_roots(paths: list[str], repo: str | Path | None = None) -> Path:
    """Add folders to protected_roots in machine.json, so that the guard keeps them read-only.

    Call it only after the user agreed to these exact folders, with repo naming the repository.
    Each is stored as an absolute path, once, after the entries already there; every other key is
    kept, and machine.json is created when missing. Returns its path. Raises ValueError, and writes
    nothing, for an empty path, a path that is the repository or contains it (given repo), a
    malformed machine.json, or a protected_roots that is not a list.
    """
    facts = load_machine_facts()
    entries = facts.get("protected_roots", [])
    if not isinstance(entries, list):  # a bad file, like the ValueErrors of load_machine_facts
        raise ValueError(f"protected_roots in {config_dir() / 'machine.json'} is not a list; "  # noqa: TRY004
                         "ask the user to repair it")
    seen = {_absolute(entry) for entry in entries if isinstance(entry, str) and entry.strip()}
    for path in paths:
        if not str(path).strip():
            raise ValueError("an empty path cannot be a protected root")
        absolute = _absolute(str(path))
        if _holds_repo(absolute, repo):
            raise ValueError(f"{absolute} is or contains the repository {_absolute(str(repo))}: protecting that "
                             "folder would make the guard block every edit in the repository. Name the data "
                             "folder itself")
        if absolute not in seen:
            entries.append(absolute)
            seen.add(absolute)
    facts["protected_roots"] = entries
    return save_machine_facts(facts)


def remove_protected_roots(paths: list[str]) -> Path:
    """Remove folders from protected_roots in machine.json; call it only after the user agreed to these exact folders.

    Entries are matched after the normalization add_protected_roots uses. A folder that is not listed
    is ignored, and every other key is kept. Returns machine.json's path. Raises ValueError, and
    writes nothing, for a malformed machine.json or a protected_roots that is not a list.
    """
    facts = load_machine_facts()
    entries = facts.get("protected_roots", [])
    if not isinstance(entries, list):
        raise ValueError(f"protected_roots in {config_dir() / 'machine.json'} is not a list; "  # noqa: TRY004
                         "ask the user to repair it")
    drop = {_absolute(str(path)) for path in paths if str(path).strip()}
    kept = [entry for entry in entries if not (isinstance(entry, str) and entry.strip() and _absolute(entry) in drop)]
    if "protected_roots" in facts:
        facts["protected_roots"] = kept
    return save_machine_facts(facts)


MACHINE_PATH_KEYS = ("conda_prefix", "tmpdir", "downloads_dir")


def set_machine_facts(updates: dict[str, str]) -> Path:
    """Record machine folders (MACHINE_PATH_KEYS) in machine.json; call it only after the user agreed to them.

    Each value is stored as an absolute, normalized path (~ expanded). Every other key is kept, and
    machine.json is created when missing. Returns its path. Raises ValueError, and writes nothing,
    for a key outside MACHINE_PATH_KEYS, a value that is not absolute after ~ expansion, or a
    malformed machine.json.
    """
    clean = {}
    for key, value in updates.items():
        if key not in MACHINE_PATH_KEYS:
            raise ValueError(f"{key} is not a machine fact that can be set; the keys are {', '.join(MACHINE_PATH_KEYS)}")
        expanded = os.path.expanduser(str(value))
        if not os.path.isabs(expanded):
            raise ValueError(f"{key}: {value} is not an absolute path; ask the user for the full folder")
        clean[key] = os.path.normpath(expanded)
    facts = load_machine_facts()
    facts.update(clean)
    return save_machine_facts(facts)


def check_conda_prefix(facts: dict, sdm: str | None) -> Check | None:
    """The shared conda folder is recorded; None when the workflow does not use conda."""
    if sdm != "conda":
        return None
    prefix = facts.get("conda_prefix")
    if isinstance(prefix, str) and prefix.strip():
        return Check("conda_prefix", PASS, f"conda_prefix: {prefix}")
    return Check("conda_prefix", WARN,
                 "no conda_prefix in machine.json: the first run builds every conda environment anew, often many GB",
                 fix="record the shared conda folder with the check-setup skill")


def _under(path: str, roots: list[str]) -> str | None:
    """The first root that path lies in or under, comparing paths as written and resolved."""
    for root in roots:
        for form in dict.fromkeys((path, os.path.realpath(path))):
            for top in dict.fromkeys((root, os.path.realpath(root))):
                if form == top or form.startswith(top.rstrip(os.sep) + os.sep):
                    return root
    return None


def check_inputs_protected(config: dict, keys: list[str], facts: dict, base: Path) -> list[Check]:
    """One Check per input folder named by the dotted config keys: WARN when it is not under a
    protected root, PASS when it is. A relative folder resolves against base (the repository);
    a missing key, or one whose value is not text, gives no check. When the repository lies in
    an input folder, that folder gets one WARN that says so, which does not suggest protecting it."""
    roots = _guarded_roots(facts)
    checks = []
    for key in keys:
        value = dotted_get(config, key)
        if not isinstance(value, str) or not value.strip():
            continue
        folder = os.path.normpath(os.path.join(base, os.path.expandvars(os.path.expanduser(value))))
        root = _under(folder, roots)
        if _holds_repo(folder, base):
            checks.append(Check(f"input folder {key}", WARN,
                                f"the repository {_absolute(str(base))} lies in the input folder {folder}, so the "
                                "guard cannot keep that folder read-only: it would block every edit in the repository",
                                fix=f"keep the input files in a folder of their own outside the repository, and set "
                                    f"{key} to it"))
        elif root is not None:
            checks.append(Check(f"input folder {key}", PASS, f"{folder} is under the protected root {root}"))
        else:
            checks.append(Check(f"input folder {key}", WARN,
                                f"{folder} is not under a protected root, so the guard does not keep it read-only",
                                fix=f"after the user agrees, add it with preflight_lib.add_protected_roots(['{folder}'])"))
    return checks


# ------------------------------------------------------------------- checks

def _nearest_existing(path: Path) -> Path:
    path = Path(path)
    while not path.exists() and path != path.parent:
        path = path.parent
    return path


def check_free_space(path: Path, need_gb: float, name: str) -> Check:
    probe = _nearest_existing(path)
    free_gb = shutil.disk_usage(probe).free / GB
    msg = f"{free_gb:.1f} GB free at {probe}, need {need_gb:g} GB"
    if free_gb < need_gb:
        return Check(name, FAIL, msg, fix="free up space or choose another location")
    if free_gb < 1.2 * need_gb:
        return Check(name, WARN, msg, fix="free space is tight; consider more headroom")
    return Check(name, PASS, msg)


def check_free_inodes(path: Path, need: int, name: str) -> Check:
    probe = _nearest_existing(path)
    stats = os.statvfs(probe)
    if stats.f_files == 0:  # btrfs, ZFS and others create inodes as needed
        return Check(name, PASS, f"the file system reports no inode limit at {probe}")
    free = stats.f_favail
    msg = f"{free} free inodes at {probe}, need {need}"
    if free < need:
        return Check(name, FAIL, msg, fix="remove many small files or choose another filesystem")
    if free < 1.2 * need:
        return Check(name, WARN, msg, fix="inodes are tight; consider another filesystem")
    return Check(name, PASS, msg)


def read_meminfo_total_gb() -> float:
    with open("/proc/meminfo") as handle:
        for line in handle:
            if line.startswith("MemTotal:"):
                return int(line.split()[1]) * 1024 / GB
    raise RuntimeError("MemTotal not found in /proc/meminfo")


def check_memory(need_gb: float, warn_gb: float | None = None) -> Check:
    total = read_meminfo_total_gb()
    msg = f"{total:.1f} GB total, need {need_gb:g} GB"
    if total < need_gb:
        return Check("memory", FAIL, msg, fix="run on a machine with more memory")
    if warn_gb is not None and total < warn_gb:
        return Check("memory", WARN, f"{msg}; {warn_gb:g} GB recommended",
                     fix="the largest steps may not fit")
    return Check("memory", PASS, msg)


def check_tmpdir(max_length: int | None, need_gb: float, tmpdir: str | Path | None = None) -> Check:
    """TMPDIR (or /tmp) exists, is short enough (in bytes, as socket paths count) and has room. A workflow
    that sets its own temporary folder passes it as tmpdir: it may not exist yet, so the room is then
    measured on its nearest existing parent."""
    own = tmpdir is not None
    tmp = str(tmpdir) if own else os.environ.get("TMPDIR") or "/tmp"
    name = "the workflow's temporary folder" if own else "TMPDIR"
    existing = Path(tmp)
    while own and not existing.exists() and existing != existing.parent:
        existing = existing.parent
    if not existing.exists():
        return Check("TMPDIR", FAIL,
                     f"TMPDIR={tmp} does not exist; Python falls back to /tmp without saying so",
                     fix="create the folder or point TMPDIR at an existing one")
    if not existing.is_dir():
        return Check("TMPDIR", FAIL, f"{name} {tmp}: {existing} is not a folder",
                     fix=f"point {name} at an existing folder")
    length = len(os.fsencode(tmp))
    if max_length is not None and length > max_length:
        return Check("TMPDIR", FAIL, f"{name} is {length} bytes long, limit {max_length}",
                     fix=f"use a shorter path for {name}")
    return check_free_space(existing, need_gb, "TMPDIR")


def check_command(name: str, why: str) -> Check:
    found = shutil.which(name)
    if found:
        return Check(name, PASS, f"found at {found}")
    return Check(name, FAIL, f"{name} not found on PATH ({why})",
                 fix=f"install {name} or activate the environment that provides it")


def _snakemake_version() -> str | None:
    try:
        out = subprocess.run(["snakemake", "--version"], capture_output=True, text=True,
                             timeout=60, check=True)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() or None


def _version_tuple(text: str) -> tuple[int, ...]:
    return tuple(int(m) for m in re.findall(r"\d+", text.split("+")[0]))


def check_snakemake(min_version: str) -> Check:
    version = _snakemake_version()
    if version is None:
        return Check("snakemake", FAIL, "snakemake not found or not runnable",
                     fix="activate the workflow's conda environment")
    if _version_tuple(version) < _version_tuple(min_version):
        return Check("snakemake", FAIL, f"version {version} is below the minimum {min_version}",
                     fix="update Snakemake in the workflow's conda environment")
    return Check("snakemake", PASS, f"version {version} (minimum {min_version})")


def check_repo_root(repo_root: Path) -> Check:
    cwd = Path.cwd().resolve()
    if cwd != Path(repo_root).resolve():
        return Check("repository root", WARN, f"current folder is {cwd}, not {repo_root}",
                     fix="start Claude Code inside the repository, or the skills do not load")
    return Check("repository root", PASS, f"running inside {repo_root}")


def check_paths_exist(items: list[tuple[str, Path, list[str]]]) -> list[Check]:
    checks = []
    for label, folder, markers in items:
        folder = Path(folder)
        if not folder.is_dir():
            checks.append(Check(label, FAIL, f"{folder} does not exist",
                                fix=f"set the {label} location or install it"))
            continue
        missing = next((m for m in markers if not any(folder.glob(m))), None)
        if missing is not None:
            checks.append(Check(label, FAIL, f"{folder} lacks {missing}",
                                fix=f"the {label} folder looks incomplete; re-install it"))
        else:
            checks.append(Check(label, PASS, f"{folder} looks complete"))
    return checks


# ------------------------------------------------- local reads (never printed)

def _open_text(path: Path):
    path = Path(path)
    with open(path, "rb") as raw:
        packed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if packed else open
    return opener(path, "rt", encoding="utf-8", errors="replace")


def fastq_header_tag(path: Path, tag: str = "basecall_model_version_id") -> str | None:
    with _open_text(path) as handle:
        first = handle.readline()
    match = re.search(rf"(?:^|\s){re.escape(tag)}=(\S+)", first)
    return match.group(1) if match else None


def sample_reads(path: Path, n: int = 2000) -> Iterator[tuple[str, str]]:
    with _open_text(path) as handle:
        for _ in range(n):
            header = handle.readline()
            if not header:
                return
            seq = handle.readline()
            handle.readline()
            qual = handle.readline()
            if not qual:  # a truncated record: stop, do not yield half of it
                return
            yield seq.rstrip("\n"), qual.rstrip("\n")

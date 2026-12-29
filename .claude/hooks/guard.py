# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Claude Code hook that keeps databases, inputs and run outputs read-only.

    guard.py [--cleanup-script NAME]... [--config-reminder]    (hook JSON on stdin)

PreToolUse on Bash blocks:
- a clean-up script run with --run;
- snakemake, python -m snakemake or launch.py with --delete-all-output or --delete-temp-output;
- rm, rmdir, unlink, shred, find -delete or -exec (-execdir) with one of these four,
  rsync --delete*, the sources of mv and of rsync --remove-source-files, when a target is
  inside a protected place or contains one;
- truncate, the destinations of mv, cp, install, ln and rsync (and, for a folder destination,
  where each source lands in it), the files of tee, dd of=, and of the redirections >, >>, >|,
  &>, <> and >&FILE, when the target is inside a protected place;
- a copy by cp, install, mv or rsync into a folder that holds a protected place, when the
  source holds the same path below it or cannot be inspected (it does not exist yet, cannot be
  read, is on another machine, or is a pattern that stays one); with cp -T,
  --no-target-directory, src/. or rsync's src/, the source lands in the destination itself.
  A pattern in the last part of a copy's source is read as the names that bash could match
  there under any glob options (any case, dot files too), where the kernel finds them (.. after
  a symlink goes up from its target), but only after a plain chain: nothing before the copy in
  the call but cd, pushd and popd written plainly and joined by ;, && or newlines, each of them
  sure. A cd, pushd or popd is sure when bash runs it in the shell itself, as the builtin (the
  call defines no function of that name before it), with no option that bash may refuse (only
  -L, -P and -- for cd and -- for pushd and popd count as known), with no redirection that can
  fail (only a write to /dev/null and a copy of descriptor 0, 1 or 2, as in 2>&1, count as safe,
  on a descriptor from 0 to 9: not <FILE, <>, a here-document, a here-string, >&7, >&- or
  2000>/dev/null), and into a folder that it names outright (not -, -n, +N, a substitution or a
  pattern; variables are read from the hook's own environment), that exists and that the user
  can enter (search permission). Both refer to the path as written, joined to the current folder
  and not shortened, because bash walks it that way: it refuses cd missing/../x although x
  exists. Without -P the folder must also be where bash's own shortening leads (each a/.. dropped,
  a being a folder), and with -P it must be the same with symlinks resolved, or no names are
  read. Anything else before the copy (a |, |&, &, ||, ( ), substitution, compound command, time,
  ! or function) keeps it a pattern, as does a loop or a function around it, holding **,
  matching nothing, a folder of more than GLOB_LIMIT names, a call that has compared NAMES_LIMIT
  names, starting with a dot or holding a [:class:], or a match that holds a glob character. An
  rsync operand on another machine (HOST:PATH, HOST::PATH, rsync://...) is no local path;
- the files that gzip, gunzip, pigz, unpigz, bgzip, xz, unxz, bzip2, bunzip2, zstd and unzstd
  rewrite (not with -c, -t or -l, which only read, nor when -o FILE keeps them: bgzip, and zstd
  and unzstd without --rm) and the FILE of -o, the files of sed -i, the folder tar -x and unzip
  extract into (-C or -d, else the working folder), and what wget (-O, -P, else the working
  folder) and curl (-o, and -O into the working folder) download, when inside a protected place.
Brace groups are expanded as bash does. Wrappers (nice, nohup, time, timeout, stdbuf,
command, builtin, sudo, env, exec, conda run, mamba run, micromamba run), eval,
sh/bash/zsh/dash/ksh -c, command substitutions ($( ), `...`, <( ) and >( ), and the $( ) and
`...` inside double quotes), and here-documents read by a shell are looked through. Where the
guard cannot tell how bash reads a `...` (a quote, ( , $( or case is left open inside it, a )
inside it closes nothing opened there, or a << stands before one that spans lines), the call is
checked under each reading and blocked when any of them blocks it, so a harmless call of these
kinds may be blocked; a call with a $( ) or `...` inside double quotes is also read with that
text as quoted text, as before. cd, pushd and popd are followed in text
order, and a relative path is checked from every folder that bash may be in by then: where bash
may run a cd in a subshell (it is piped, on either side of the |, or run after &, or it is
inside a compound command ({ }, if, while, until, for, select, case) that is) or the cd is not
sure in the sense above (also: after ||, after a command before && that may fail, through a
wrapper, in a branch, loop body, case body or function body, where name() defines a function),
the folder from before it stays possible too. So it does after a compound command whose closer
(}, fi, done, esac) has a redirection that can fail, as in { cd x; } <file: bash then skips the
whole compound. The files that a closer's redirections write are checked from the folders before
the compound too: bash opens them before it runs ({ cd x; } >f writes f in the folder bash was in
before x). cd -P is followed both to the folder as written and to the one with symlinks
resolved; after one that is sure, the folder from before it is dropped. A cd without -P whose
shortened folder is missing or cannot be entered is also followed to the physical folder, when
bash can walk the path as written (cd link/../x). Past CANDIDATE_LIMIT possible folders, a
relative path that a command deletes or writes is blocked, until a cd into an absolute folder.
A cd inside ( ) or a command substitution stays there. PreToolUse on Edit and Write blocks a
file_path inside a protected place. PostToolUse with --config-reminder reminds the session to
run the dry run after an edit of a .yaml or .yml file.

Protected places: the protected_roots in machine.json (in $BIOFLUX_CONFIG_DIR, default
~/.config/bioflux), and every run output folder, that is a folder holding a run record
(bioflux/runs/*/status.txt), whatever the run's state: running, failed or finished. Paths are
compared both as written and with symlinks resolved.

Exit 0 allows the call; exit 2 blocks it, and stderr tells Claude why. A call that the guard
cannot finish checking is blocked too, with a message that asks Claude to split it or to ask
the user: one still being checked DEADLINE_SECONDS (30 s) after the hook started, and one
nested deeper than Python's stack allows (several hundred levels of eval or bash -c). At the
deadline an alarm writes that message and ends the hook with exit 2 itself, whatever the
check is doing. A problem with the hook's own input allows the call, with at most one
"guard:" line on stderr, and so does any other error inside the guard. The guard is
pattern-based and best effort: a second line of defence behind scripts that never delete
and the user's approval steps, not a shell parser.

Not covered, so never count on the guard alone:
- interpreters: code given inline (python -c, perl -e, Rscript -e) or in a script file;
- ssh, or anything else that runs a command on another machine;
- xargs, which takes its targets from stdin;
- variables: only those in the hook's own environment are expanded, not one set in the
  command (D=/data/db; rm -rf $D) or earlier in the session;
- what a command substitution prints: rm -rf $(cat list) is checked without the names in
  list, one in the word that names the command is taken to print nothing ($(true)rm is rm),
  and a folder that holds one, quoted or not (cd "$(git rev-parse --show-toplevel)",
  env -C $(pwd)/x), is taken to be the current folder; elsewhere it stands for unknown text,
  so $(true)/abs/path reads as a relative path, and an option glued after one is not seen
  (find DIR $(true)-delete, cp $(true)-t DIR, dd $(true)of=FILE, tar -x $(true)-C DIR,
  sed $(true)-i);
- the commands of backticks nested inside backticks (escaped with a backslash);
- inside `...`, a \\\\ followed by a character that it escapes for bash, which first turns \\\\
  into \\ (echo `echo \\\\ #c ; rm -rf x` runs the rm, where the guard reads a comment), and a
  comment that holds an escaped backtick: the guard ends the comment there and bash at the end
  of its line, so a here-document or a quote after that backtick can hide lines that bash runs;
- a nested command written in double quotes (bash -c "...", eval "..."): the guard keeps the
  backslash before $ and before a backtick, which bash drops, so a substitution written escaped
  inside it can be read as text (eval "echo \\`rm -rf x\\`" runs the rm);
- a case statement after time or after 17 or more reserved words ({, !, then ...), or with
  its in on the next line: it is read as plain commands, so a ) that ends one of its patterns
  is taken for the end of a ( ) around it;
- a case statement inside a $( ) inside double quotes: a ) that ends one of its patterns is
  taken for the end of the $( ), and the text after it for quoted text;
- files that an earlier command of the same call creates in a copy's source: the source is
  inspected before the call runs (mkdir -p new/db && cp -r new/. /data/ when new exists);
- where a cd goes when bash finds its folder another way: CDPATH, cd - or cd "$OLDPWD", and
  the shell options set -P (every cd resolves symlinks) and cdable_vars;
  a cd in an and-or list run after & (cd x && make &) or after coproc, which is taken to run in
  the shell;
- a cd, pushd or popd that bash skips or refuses for a reason that is not in the call's own text
  or on disk before it runs:
  - an alias for it, enable -n, or a function of that name (or named command or builtin) from the
    session, or defined in code the guard does not read: source <(...), . /dev/stdin <<< ...,
    eval "$(...)", a script file;
  - such a function defined after the cd in the text but before it runs (a cd in a loop, or in a
    function called later);
  - a restricted shell (set -r), which refuses every cd; a DEBUG trap with extdebug, which can
    skip any command; break or continue before it in a loop's condition (while break; cd x; do);
  - a redirection to descriptor 0, 1 or 2 after the call has closed it (exec 1>&-; cd x 2>&1),
    or to a descriptor from 3 to 9 under an open-file limit below it (ulimit -n 4);
  - a folder that an earlier command of the same call removes, renames, locks or replaces by a
    symlink: the folder is looked at before the call runs (mv x y; cd x);
- a function's commands are checked where it is defined, not where it is called;
- shell options: extglob (the parentheses of !(x) or @(a|b) are read as a subshell), and
  nocaseglob and globstar for every pattern not read as names (rm -rf D* can delete db).
  lastpipe leaves no gap: after a cd or compound command that ends a pipeline, a relative path
  is checked both from the folder it moves to and from the folder before it;
- find ... -exec or -execdir with a command other than rm, rmdir, unlink or shred (mv,
  sh -c ...), and -ok;
- tar -x or unzip into a folder that holds a protected place (the archive is not read), and
  commands not named above (tar -c -f, zip, a program's own output options ...);
- cp --parents and rsync -R (--relative), which keep the source's path below the
  destination: a source is taken to land under its last part only;
- wget -o LOGFILE: the log file is not checked;
- combined option letters, such as python -um snakemake (-m is read only on its own, or
  as -msnakemake);
- micromamba run -e VAR=..., and the other run options of conda, mamba and micromamba that
  take a value, beyond -n, -p and --cwd: they are read as flags, so the words after them can
  be taken for the command;
- abbreviated long options, such as tar --dir for --directory (only Snakemake's deleting
  flags are recognised abbreviated);
- pushd -n DIR, which puts DIR on the folder stack without going there, so a later popd
  into DIR is not followed;
- NotebookEdit calls: the settings matchers are Edit|Write;
- an output folder equal to the repository makes the whole repository read-only once a run
  has been launched in it;
- a word with more than BRACE_LIMIT brace alternatives, longer than BRACE_WORD_LIMIT, or met
  after the command's brace expansions have made BRACE_WORK_LIMIT words is checked as a
  glob over the part before its first brace group (a ${ starts none) and, for a word that
  starts with a group, as a glob over the start its absolute alternatives share; so
  alternatives that climb out with .. are not followed;
- a hook that dies or hangs before it answers: an out-of-memory kill or a crash of the
  interpreter, or a system call that hangs where the alarm cannot interrupt it (a hung network
  mount). Claude Code then runs the call, at once or when the hook's timeout (60 s in
  settings.json) has passed. Where Python has no signal.setitimer (Windows), the guard checks
  without a deadline, so a check longer than that timeout lets the call run too;
- a here-document body is checked only when a shell reads it (bash <<EOF, or
  cat <<EOF | bash, also when cat ends a ( ) or { } group before the |); a body that reaches a
  shell another way, such as eval "$(cat <<EOF ...)" or (cat <<EOF; echo) | bash, is not, nor
  are the $( ) and backticks that bash runs in an unquoted body (<<EOF, not <<'EOF');
- the << of a shift in $(( )) or (( )): it is read as a here-document, whose body hides lines
  that bash runs, unless it stands before a `...` that spans lines or inside double quotes,
  where the call is read both ways;
- here-document words that bash reads otherwise: longer ones (bash ends <<E\\$F at a line E$F,
  the guard at a line E), words with characters outside [\\w.-], and a line continuation between
  << and its word or inside it;
- a here-document opened before a $( ) that spans lines, inside double quotes or not: bash
  reads its body after the line where the $( ) ends, the guard from the line after the <<,
  inside the $( ), so it takes the commands there for the body;
- a call whose quotes do not balance, as when a quote opens on a later line (bash runs the
  lines before it): it is read with each quote mark as a plain character, so a quoted path with
  a blank is split at the blank;
- a process substitution (<( ) or >( )), for which bash adds a word (a /dev/fd path) and the
  guard none: cd x >(cat) is taken for a cd that bash runs, although bash refuses its two words;
- a non-ASCII digit after >& (such as a superscript two): it is read as a descriptor, where
  bash writes a file of that name.

It runs under whatever python3 is first on PATH: Python >= 3.8, standard library only.
"""
from __future__ import annotations

import fnmatch
import itertools
import json
import os
import re
import shlex
import signal
import sys
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path

CLEANUP_MESSAGE = ("Running {name} with --run deletes downloaded databases and working files. "
                   "Show the user the command instead; they run it themselves.")
SNAKEMAKE_MESSAGE = ("{flag} makes Snakemake delete the workflow's outputs. Deleting outputs is the "
                     "user's job, never the assistant's: show the user the command; they run it themselves.")
INSIDE_MESSAGE = ("{target} is inside {place}, which BioFlux treats as read-only (database, input "
                  "or run output). Ask the user; never delete or move it yourself.")
CONTAINS_MESSAGE = ("{target} contains {place}, which BioFlux treats as read-only (database, "
                    "input or run output). Ask the user; never delete or move it yourself.")
HOLDS_MESSAGE = ("{source} holds {below}, so copying or moving it to {landing} overwrites {place}, which "
                 "BioFlux treats as read-only (database, input or run output). Use a new folder, or ask the user.")
UNSEEN_MESSAGE = ("{source} {state}, so the guard cannot tell whether copying or moving it to {landing} "
                  "overwrites {place}, which BioFlux treats as read-only (database, input or run output). "
                  "Use a new folder, or ask the user.")
FOLDER_MESSAGE = ("{target} is a relative path, and the guard cannot tell which folder bash is in by then: after "
                  "cd, pushd or popd that bash may or may not run, more than {limit} folders are possible. Use an "
                  "absolute path, or cd into an absolute folder first.")
PATH_MESSAGE = "{path} is inside {place}, which BioFlux treats as read-only. Write a new file elsewhere."
# A call still being checked DEADLINE_SECONDS after the hook started is blocked (see run): settings.json gives
# the hook twice that, past which Claude Code would run the call unchecked.
DEADLINE_SECONDS = 30
DEADLINE_MESSAGE = (f"could not finish checking this command within {DEADLINE_SECONDS} s: split it into smaller "
                    "commands, or ask the user to run it")
DEPTH_MESSAGE = ("could not finish checking this command, which nests too deeply: split it into smaller commands, "
                 "or ask the user to run it")
REMINDER = "You edited {file}. Run the dry run (snakemake -n --configfile {file}) before launching."

DELETERS = {"rm", "rmdir", "unlink", "shred"}
SHELLS = {"sh", "bash", "zsh", "dash", "ksh"}
OPERATOR_CHARS = "();<>|&"
SEPARATOR_CHARS = set(";&|()")
WRITE_REDIRECTS = {">", ">>", ">|", "&>", "&>>", "<>"}  # and >&WORD for a WORD that is no descriptor
SAFE_DESCRIPTORS = {"0", "1", "2"}  # taken to be open, so that >&1, 2>&1 or <&0 cannot fail
GLOB_CHARS = "*?["
RESERVED_WORDS = {"!", "{", "if", "then", "elif", "else", "while", "until", "do"}
# Words before a command that bash may not run (in a branch, a loop's body or a function's body), or
# whose status it turns around (!).
UNSURE_WORDS = {"!", "then", "elif", "else", "do", "function"}
# Words that make commands run again later: loops, and function definitions (with name() too).
REPEATS = {"while", "until", "for", "select", "function"}
# Wrappers that run a cd in the shell itself: through any other wrapper (sudo, env ...) cd changes nothing.
SHELL_WRAPPERS = {"command", "builtin", "time"}
# The words that open a compound command where a command may start, and for each word that closes
# one, the openers it closes (case and esac are read with the case statement). After a reserved word
# in BRANCHES, the commands up to the closer may not run.
OPENERS = {"{", "if", "while", "until", "for", "select"}
LOOPS = {"while", "until", "for", "select"}
CLOSERS = {"}": {"{"}, "fi": {"if"}, "done": LOOPS}
BRANCHES = {"then", "elif", "else", "do"}
# Wrapper commands dropped in front of the real command:
# name -> (options that take a value, values that precede the command).
WRAPPERS = {
    "nice": ({"-n", "--adjustment"}, 0),
    "nohup": (set(), 0),
    "time": ({"-f", "--format", "-o", "--output"}, 0),
    "timeout": ({"-s", "--signal", "-k", "--kill-after"}, 1),
    "stdbuf": ({"-i", "--input", "-o", "--output", "-e", "--error"}, 0),
    "command": (set(), 0),
    "builtin": (set(), 0),
    "sudo": ({"-u", "--user", "-g", "--group", "-h", "--host", "-p", "--prompt", "-C",
              "--close-from", "-D", "--chdir", "-R", "--chroot", "-r", "--role", "-t", "--type",
              "-T", "--command-timeout", "-U", "--other-user"}, 0),
    "env": ({"-u", "--unset", "-C", "--chdir", "-S", "--split-string"}, 0),
    "exec": ({"-a"}, 0),
}
CHDIR_OPTIONS = {"env": {"-C", "--chdir"}, "sudo": {"-D", "--chdir"}}
# conda run, mamba run and micromamba run: the options that take a value (--cwd also sets
# the folder the command runs in).
CONDA_RUNNERS = {"conda", "mamba", "micromamba"}
CONDA_RUN_OPTIONS = {"-n", "--name", "-p", "--prefix", "--cwd"}
COPY_OPTIONS = {"-t", "--target-directory", "-S", "--suffix"}
INSTALL_OPTIONS = COPY_OPTIONS | {"-m", "--mode", "-o", "--owner", "-g", "--group"}
SHRED_OPTIONS = {"-n", "--iterations", "-s", "--size", "--random-source"}
TRUNCATE_OPTIONS = {"-s", "--size", "-r", "--reference"}
RSYNC_OPTIONS = {"-e", "--rsh", "-f", "--filter", "--exclude", "--include", "--exclude-from",
                 "--include-from", "--files-from", "--log-file", "--password-file", "--rsync-path",
                 "-T", "--temp-dir", "--partial-dir", "--backup-dir", "--compare-dest",
                 "--copy-dest", "--link-dest", "--suffix", "--chmod", "--chown", "--max-size",
                 "--min-size", "--bwlimit", "--timeout", "--out-format"}
# An rsync operand on another machine: HOST: or USER@HOST: (HOST:: for a daemon) before any /,
# or rsync://.
REMOTE = re.compile(r"[^/:]+::?")
# Compressors that rewrite their files in place: name -> the options that take a value.
GZIP_OPTIONS = {"-S", "--suffix"}
PIGZ_OPTIONS = {"-A", "--alias", "-b", "--blocksize", "-C", "--comment", "-I", "--iterations",
                "-J", "--maxsplits", "-p", "--processes", "-S", "--suffix"}
BGZIP_OPTIONS = {"-b", "--offset", "-@", "--threads", "-l", "--compress-level", "-s", "--size",
                 "-I", "--index-name", "-o", "--output"}
XZ_OPTIONS = {"-S", "--suffix", "-F", "--format", "-C", "--check", "-T", "--threads", "-M",
              "--memlimit", "--block-size", "--block-list", "--memlimit-compress",
              "--memlimit-decompress"}
ZSTD_OPTIONS = {"-o", "-D", "--output-dir-flat", "--output-dir-mirror", "--filelist"}
COMPRESSORS = {"gzip": GZIP_OPTIONS, "gunzip": GZIP_OPTIONS, "pigz": PIGZ_OPTIONS,
               "unpigz": PIGZ_OPTIONS, "bgzip": BGZIP_OPTIONS, "xz": XZ_OPTIONS, "unxz": XZ_OPTIONS,
               "bzip2": set(), "bunzip2": set(), "zstd": ZSTD_OPTIONS, "unzstd": ZSTD_OPTIONS}
# Compressors whose output option writes one file and keeps the input files: bgzip (-o FILE,
# -oFILE, --output FILE or --output=FILE), and zstd and unzstd (-o FILE or -o=FILE) unless --rm.
OUTPUT_OPTIONS = {"bgzip": ("-o", "--output"), "zstd": ("-o",), "unzstd": ("-o",)}
# Flags with which a compressor only reads its files (bgzip's -l takes a level instead).
READ_ONLY_FLAGS = {"-c", "--stdout", "--to-stdout", "-t", "--test", "-l", "--list"}
TAR_VALUE_LETTERS = set("fCTXbHKNLFgVI")  # tar's short options that take a value
# Snakemake flags that delete outputs, with the shortest prefix argparse accepts for each.
SNAKEMAKE_DELETES = (("--delete-all-output", "--delete-a"), ("--delete-temp-output", "--delete-t"))
PYTHON = re.compile(r"python[0-9.]*$")
# How far below a deleted or moved folder the guard looks for run outputs: levels, and
# folders read in all (the budget keeps a huge tree from stalling the hook).
SEARCH_DEPTH = 6
SEARCH_BUDGET = 2000
# A pattern among a copy's sources is matched in a folder of at most GLOB_LIMIT names. One hook call
# compares at most NAMES_LIMIT names in all: each folder is listed once, and only while GLOB_LIMIT
# names may still be compared; a folder that cannot be listed counts as GLOB_LIMIT names.
GLOB_LIMIT = 256
NAMES_LIMIT = 1024
# Where bash may be is kept as at most CANDIDATE_LIMIT (folder, folder stack) pairs (see _moved). Past
# that, a relative path that a command deletes or writes is blocked, until a cd into an absolute folder.
CANDIDATE_LIMIT = 8
# Brace expansion stops at this many words, for a word longer than BRACE_WORD_LIMIT, or once
# the expansions of the whole command have made BRACE_WORK_LIMIT words (each step's words count).
BRACE_LIMIT = 256
BRACE_WORD_LIMIT = 1024
BRACE_WORK_LIMIT = 10_000
# The text each brace alternative starts with: after a { (not ${) or a comma, up to the next {,
# comma or }, with a ${...} kept whole.
ALTERNATIVE = re.compile(r"(?:(?<!\$)\{|,)((?:\$\{[^{}]*\}|[^{},])*)")
ASSIGNMENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\+?=")
HEREDOC = re.compile(r"<<(-?)[ \t]*(['\"]?)\\?([\w.-]+)\2")
SEQUENCE = re.compile(r"(-?[0-9]+\.\.-?[0-9]+|[A-Za-z]\.\.[A-Za-z])(\.\.-?[0-9]+)?")
# shlex returns ';' for both `a ; b` and `find ... \;`, and '>' for both `x > f` and
# `grep '>' f`. Quoted or escaped operator characters are therefore swapped for these
# private-use stand-ins before shlex runs, and swapped back in the words it returns.
HIDE = {char: chr(0xE000 + n) for n, char in enumerate(OPERATOR_CHARS)}
UNHIDE = str.maketrans({stand_in: char for char, stand_in in HIDE.items()})
# A here-document body is cut out of the command and replaced by BODY<index>BODY. The index has
# at most 9 digits: int() refuses more than 4,300 (Python >= 3.11), and a raising hook allows the call.
BODY = "\ue010"
BODY_MARK = re.compile(BODY + "([0-9]{1,9})" + BODY)
# Each quote or backslash outside quotes is marked with QUOTED, which _simple_commands drops
# from the words it returns: a word holding one ("case", \esac) is never a reserved word in bash.
QUOTED = "\ue011"
# Text glued after the ) of a $( ) or the closing backtick is marked with GLUE, so that it stays
# on the word the substitution is part of ($(pwd)/x is one word). In that word the substitution
# reads SUBSTITUTED: what it prints is unknown.
GLUE = "\ue012"
SUBSTITUTED = "$(...)"
# A descriptor number above 9 before a redirection (2000>file, 10<&0) is replaced by HIGH: bash may
# fail to open it (the open-file limit), and then skips the command. Lower numbers are dropped. HIGH
# follows a blank, so that it never sticks to the word before (after a line continuation nothing
# else ends that word), which is checked as it reads without the number.
HIGH = "\ue013"
# _prepare writes TICK for the backtick that opens a `...`, and after one of WORD_STARTS (a blank, a
# newline's " ; ", an operator or TICK) or at the start, a # starts a comment. A quoted or escaped
# character is written with its quoting or as a stand-in (see HIDE), a dropped line continuation
# as nothing, and the ) of a $( ) that text goes on with GLUE: after those, a # goes on the word.
TICK = "$("
# _prepare writes OPENED, a token of its own, after the TICK of a `...` and CLOSED before its ): bash
# ends a `...` at its closing backtick whatever is open inside it (see _simple_commands).
OPENED = "\ue014"
CLOSED = "\ue015"
# The plain reading of a command, (strict, inside, hard, substitute): see _prepare, _simple_commands and _readings.
PLAIN = (False, 0, False, False)
WORD_STARTS = frozenset((" ", "\t", " ; ", *OPERATOR_CHARS, TICK))
DIGITS = frozenset("0123456789")
# _simple_commands puts GROUP and GROUP_END around a compound command that bash runs in a subshell
# because it is piped (either side of the |) or run after &, or that bash skips when a redirection on
# its closer fails, and CASE where a case statement starts. Right after a GROUP comes a command of the
# closer's write redirections alone: bash opens them before the compound runs.
GROUP = "{("
GROUP_END = "){"
CASE = "case"
# A folder stack that the guard has lost track of (see _change_folder).
LOST = ("?",)
# bash's operators, with the <( and >( that open a process substitution. shlex returns a run of
# unquoted operator characters as one token (;<, &&>, &;; or )|); _split_operators splits it into these
# by longest match from the left, as bash reads it: &&> is && then >, >>( is >> then (.
OPERATORS = {";;&", ";;", ";&", "||", "&&", "|&", ";", "&", "|", "(", ")", "<<<", "<<-", "<<", "<>", "<&",
             ">&", ">>", ">|", "&>>", "&>", "<", ">", "<(", ">("}


# ------------------------------------------------------------ protected places

def config_dir() -> Path:
    """The user's BioFlux folder, the same lookup as preflight_lib.config_dir()."""
    env = os.environ.get("BIOFLUX_CONFIG_DIR")
    return Path(env) if env else Path(os.path.expanduser(os.path.join("~", ".config", "bioflux")))


def load_roots() -> list[Path]:
    """The protected_roots in machine.json. A missing or malformed file gives no roots."""
    try:
        data = json.loads((config_dir() / "machine.json").read_text(encoding="utf-8"))
    except (OSError, ValueError, RuntimeError):
        return []
    entries = data.get("protected_roots") if isinstance(data, dict) else None
    if not isinstance(entries, list):
        return []
    roots = []
    for entry in entries:
        if isinstance(entry, str) and entry.strip():
            root = os.path.normpath(os.path.expandvars(os.path.expanduser(entry)))
            if os.path.isabs(root):
                roots.append(Path(root))
    return roots


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _holds_run_record(folder: str) -> bool:
    """Whether folder holds a run record (bioflux/runs/*/status.txt), whatever the run's state. Each
    folder is read once a hook call: check_bash and check_path clear what is kept (the disk does not
    change while the guard checks)."""
    runs = os.path.join(folder, "bioflux", "runs")
    try:
        return os.path.isdir(runs) and next(Path(runs).glob("*/status.txt"), None) is not None
    except (OSError, ValueError):
        return False


def run_output_root(path: Path) -> Path | None:
    """The nearest folder at or above path that holds a run record, or None."""
    folder = os.path.abspath(str(path))
    while not _holds_run_record(folder):
        if os.path.dirname(folder) == folder:
            return None
        folder = os.path.dirname(folder)
    return Path(folder)


def _run_outputs_below(folder: str, shared: list[int] | None = None) -> list[str]:
    """Run output folders below folder, searched breadth first.

    Symlinks are not followed (rm -rf does not follow them either), and at most
    SEARCH_BUDGET folders down to SEARCH_DEPTH levels are read, or shared[0] of them for
    searches that share one budget (this one spends what it reads), so a huge tree is checked
    only in part.
    """
    found = []
    queue = deque([(folder, 0)])
    budget = SEARCH_BUDGET if shared is None else shared[0]
    while queue and budget > 0:
        path, depth = queue.popleft()
        budget -= 1
        try:
            with os.scandir(path) as entries:
                subfolders = [(entry.name, entry.path) for entry in entries
                              if entry.is_dir(follow_symlinks=False)]
        except (OSError, ValueError):
            continue
        if depth and any(name == "bioflux" for name, _ in subfolders) and _holds_run_record(path):
            found.append(path)
        elif depth < SEARCH_DEPTH:
            queue.extend((sub, depth + 1) for name, sub in subfolders if name != "bioflux")
    if shared is not None:
        shared[0] = budget
    return found


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _outputs_below(folder: str) -> tuple[str, ...]:
    """_run_outputs_below(folder) with a budget of its own, searched once a hook call for each folder:
    check_bash and check_path clear what is kept (the disk does not change while the guard checks).
    A search that spends a shared budget depends on what is left of it, so it is never kept."""
    return tuple(_run_outputs_below(folder))


def _real(path: str) -> str:
    try:
        return os.path.realpath(path)
    except (OSError, ValueError):
        return path


def _parts(path: str) -> list[str]:
    return [part for part in path.split(os.sep) if part]


def _root_forms(roots: list[Path]) -> list[tuple[str, list[str]]]:
    """Each root as (the place to name, its path parts), as written and with symlinks resolved."""
    forms = []
    for root in roots:
        place = os.path.normpath(str(root))
        if os.path.isabs(place):
            forms.extend((place, _parts(form)) for form in dict.fromkeys((place, _real(place))))
    return forms


def _matches(name: str, pattern: str) -> bool:
    """Whether a path part matches a glob part, the shell's way."""
    if "[:" in pattern:  # POSIX character classes, which fnmatch lacks: assume a match
        return True
    return fnmatch.fnmatchcase(name, pattern.replace("[^", "[!"))


def _relation(parts: list[str], place: list[str], literal: bool) -> str:
    """'inside' when the path lies at or under the place, 'contains' when the place lies
    under the path, '' otherwise. Parts with glob characters match the shell's way."""
    for part, place_part in zip(parts, place):
        if part != place_part and (literal or not _matches(place_part, part)):
            return ""
    return "inside" if len(parts) >= len(place) else "contains"


def _glob_base(path: str) -> str:
    """The folder part of path before its first glob character."""
    cut = min((path.index(char) for char in GLOB_CHARS if char in path), default=-1)
    return path if cut < 0 else os.path.dirname(path[:cut])


def _protected(path: str, real: str, forms: list[tuple[str, list[str]]], contains: bool,
               literal: bool = False) -> tuple[str, str, str] | None:
    """(relation, place, the path that matched) when path touches a protected place.

    path is absolute and normalised; real is the same path with symlinks resolved, taken
    before normalisation so that a .. after a symlink goes where the kernel goes. A place
    inside the path counts only with contains; glob characters count as patterns unless
    literal.
    """
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        for place, place_parts in forms:
            relation = _relation(parts, place_parts, literal)
            if relation == "inside" or (relation and contains):
                return relation, place, variant
        base = variant if literal else _glob_base(variant)
        output = run_output_root(Path(base))
        if output is not None:
            return "inside", str(output), variant
        if contains or base != variant:
            for found in _outputs_below(base):
                relation = _relation(parts, _parts(found), literal)
                if relation == "inside" or (relation and contains):
                    return relation, found, variant
    return None


def _places_under(path: str, real: str, forms: list[tuple[str, list[str]]],
                  shared: list[int] | None = None) -> list[tuple[str, str]]:
    """The protected places below a folder: (the place to name, its path below the folder).

    path is absolute and normalised, real the same with symlinks resolved; glob characters
    in them count as patterns. Run outputs are searched as in _run_outputs_below (with shared), or
    once a hook call without it (see _outputs_below).
    """
    found = []
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        base = _glob_base(variant)
        searched = _outputs_below(base) if shared is None else _run_outputs_below(base, shared)
        outputs = [(output, _parts(output)) for output in searched]
        for place, place_parts in [*forms, *outputs]:
            if _relation(parts, place_parts, literal=False) == "contains":
                found.append((place, os.sep.join(place_parts[len(parts):])))
    return found


def _resolve(target: str, folder: str) -> str:
    return os.path.normpath(os.path.join(folder, os.path.expandvars(os.path.expanduser(target))))


def _absolute(target: str) -> bool:
    return os.path.isabs(os.path.expandvars(os.path.expanduser(target)))


def _target_reason(target: str, folder: str, forms: list[tuple[str, list[str]]],
                   contains: bool) -> str | None:
    if not target:
        return None
    joined = os.path.join(folder, os.path.expandvars(os.path.expanduser(target)))
    hit = _protected(os.path.normpath(joined), _real(joined), forms, contains)
    if hit is None:
        return None
    relation, place, path = hit
    message = INSIDE_MESSAGE if relation == "inside" else CONTAINS_MESSAGE
    return message.format(target=path, place=place)


def _landing_reason(source: str, landing: str, folder: str | None, forms: list[tuple[str, list[str]]],
                    remote: bool = False) -> str | None:
    """Why copying source so that it lands at landing could overwrite a protected place
    below landing: the source holds the same path below it, or it cannot be inspected (remote:
    it is on another machine; or a relative path from an unknown folder, None)."""
    if not source or not landing:
        return None
    if folder is None and not _absolute(landing):
        return FOLDER_MESSAGE.format(target=landing, limit=CANDIDATE_LIMIT)
    joined = os.path.join(folder or os.sep, os.path.expandvars(os.path.expanduser(landing)))
    places = _places_under(os.path.normpath(joined), _real(joined), forms)
    if not places:
        return None
    if folder is None and not remote and not _absolute(source):
        return FOLDER_MESSAGE.format(target=source, limit=CANDIDATE_LIMIT)
    given = os.path.join(folder or os.sep, os.path.expandvars(os.path.expanduser(source)))
    names = {"source": source if remote else os.path.normpath(given), "landing": os.path.normpath(joined)}
    if remote:
        state = "is on another machine"
    elif any(char in source for char in GLOB_CHARS):
        state = "is a pattern"
    elif os.path.isdir(names["source"]) and not os.access(names["source"], os.R_OK | os.X_OK):
        state = "cannot be read"  # checked first: src/. of an unreadable src cannot even be seen
    elif not os.path.lexists(given):
        state = "does not exist yet"
    elif os.path.isdir(given):
        for place, below in places:
            if os.path.lexists(os.path.join(given, below)):
                return HOLDS_MESSAGE.format(below=below, place=place, **names)
        return None
    else:
        return None  # a file holds nothing below it
    return UNSEEN_MESSAGE.format(state=state, place=places[0][0], **names)


def check_path(path: Path, roots: list[Path]) -> str | None:
    """Why an Edit or Write of path must be blocked, or None to allow it (DEPTH_MESSAGE when Python's
    stack runs out)."""
    _holds_run_record.cache_clear()
    _outputs_below.cache_clear()
    given = os.path.expanduser(str(path))
    try:
        hit = _protected(os.path.abspath(given), _real(given), _root_forms(roots), contains=False,
                         literal=True)
    except RecursionError:
        return DEPTH_MESSAGE
    return PATH_MESSAGE.format(path=hit[2], place=hit[1]) if hit else None


# ------------------------------------------------------------- brace groups

def _brace_group(word: str) -> tuple[int, int, list[str]] | None:
    """The first brace group bash would expand in word, as (start, end, alternatives).

    alternatives are the comma-separated parts of {a,b}, nested groups left for later, or
    ["*"] for a {x..y} sequence. Other braces stay literal, and ${...} is not a group. One
    pass pairs all the braces, so unpaired or nested ones cost no more than the word's length.
    """
    first = None
    opened: list[list[int]] = []  # for each open brace: its index, then the commas directly inside
    for n, char in enumerate(word):
        if char == "{":
            opened.append([n])
        elif char == "," and opened:
            opened[-1].append(n)
        elif char == "}" and opened:
            cuts = opened.pop()
            start = cuts[0]
            if (first is None or start < first[0]) and word[start - 1:start] != "$" and (
                    len(cuts) > 1 or SEQUENCE.fullmatch(word, start + 1, n)):
                first = (start, n, cuts)
    if first is None:
        return None
    start, end, cuts = first
    if len(cuts) == 1:
        return start, end, ["*"]
    bounds = [*cuts, end]
    return start, end, [word[bounds[k] + 1:bounds[k + 1]] for k in range(len(cuts))]


def _brace_fallback(word: str, start: int) -> list[str]:
    """The globs checked for a word whose brace expansion is cut short: one over the part before
    its first brace group, which begins at start, and for a word that starts with a group, one
    over the start that its absolute alternatives (/, ~ or a variable of the hook's environment)
    share, the alternatives of nested and later groups included."""
    globs = [word[:start] + "*"]
    if start == 0:
        heads = {os.path.expandvars(os.path.expanduser(text)) for text in ALTERNATIVE.findall(word)
                 if text.startswith(("/", "~", "$"))}
        absolute = [head for head in heads if os.path.isabs(head)]
        if absolute:
            globs.append(os.path.commonprefix(absolute) + "*")
    return globs


def _expand_braces(word: str, budget: list) -> tuple[list[str], list[str] | None]:
    """The words bash makes of word by brace expansion, and the globs of _brace_fallback when the word
    is to be checked as them as well (else None).

    Past BRACE_LIMIT words, for a word longer than BRACE_WORD_LIMIT, or once budget[0] (how
    many more words the expansions of the reading may make, see _check) runs out, the word is
    checked instead as the globs of _brace_fallback. Once budget[6] (the same count, spent as
    when one count served every reading, see _check) runs out, a word still expanded is also
    checked as those globs.
    """
    if "{" not in word:
        return [word], None
    first = _brace_group(word)
    if first is None:
        return [word], None
    if len(word) > BRACE_WORD_LIMIT:
        return _brace_fallback(word, first[0]), None
    done: list[str] = []
    todo = [word]
    while todo:
        current = todo.pop()
        group = _brace_group(current)
        if group is None:
            done.append(current)
            continue
        start, end, alternatives = group
        todo.extend(current[:start] + alternative + current[end + 1:]
                    for alternative in reversed(alternatives))
        budget[0] -= len(alternatives)
        budget[6] -= len(alternatives)
        if len(done) + len(todo) > BRACE_LIMIT or budget[0] < 0:
            return _brace_fallback(word, first[0]), None
    return done, _brace_fallback(word, first[0]) if budget[6] < 0 else None


def _expand_words(words: list[str], budget: list) -> list[list[str]]:
    """The words bash makes of words by brace expansion and, when budget[6] has run out for one of
    them, the same list with each such word cut to its globs (see _expand_braces): the words that a
    single brace count for every reading without substitute checked (see _check). A command is checked
    with each list."""
    whole: list[str] = []
    cut: list[str] = []
    short = False
    for word in words:
        made, globs = _expand_braces(word, budget)
        whole.extend(made)
        cut.extend(made if globs is None else globs)
        short = short or globs is not None
    return [whole, cut] if short else [whole]


# --------------------------------------------------------- splitting commands

def _heredoc_bodies(command: str, start: int, limit: int, heredocs: list, bodies: list) -> int:
    """Cut out the bodies of heredocs, the here-documents (word, whether <<- strips tabs, index in
    bodies) opened on the line before start.

    Sets each one's body in bodies and returns the index past them. A body ends at the line that
    holds only its word; without that line before limit (the end of the command, or of the `...`
    the line is in) nothing is cut out (the bodies are empty and the lines are read as commands).
    """
    pos, found = start, []
    for word, strip_tabs, index in heredocs:
        lines = []
        while True:
            if pos >= limit:
                for _, _, unfound in heredocs:
                    bodies[unfound] = ""
                return start
            end = command.find("\n", pos, limit)
            end = limit if end < 0 else end
            line = command[pos:end].rstrip("\r")
            pos = end + 1
            if (line.lstrip("\t") if strip_tabs else line) == word:
                break
            lines.append(line)
        found.append((index, "\n".join(lines)))
    for index, body in found:
        bodies[index] = body
    return min(pos, limit)  # the last line may end at limit, where a closing backtick stands


def _joins(command: str, i: int) -> bool:
    """Whether command[i] goes on the word before it: it is no blank, operator or end."""
    return i < len(command) and not command[i].isspace() and command[i] not in OPERATOR_CHARS


def _copy_word(out: list[str], end: int) -> bool:
    """Whether the digits written from out[end] on are the word of a descriptor copy (<&N or >&N), not the
    descriptor of the redirection after them: bash reads the word after the &, also across blanks, so
    >&5>f and >& 5>f are >&5 then >f. An escaped or quoted < or > is written as a stand-in (see HIDE):
    after it the & is no part of a copy."""
    while end > 0 and out[end - 1] in (" ", "\t"):
        end -= 1
    return out[max(end - 2, 0):end] in (["<", "&"], [">", "&"])


def _opens_substitution(out: list[str]) -> bool:
    """Whether a ( written after out opens a $( ): out ends in an odd number of plain $ (bash reads $$ as the
    shell's process id, so in "$$(x)" the ( is text). An escaped \\$ is written as one string with its backslash,
    and a dropped line continuation as nothing (bash runs "$\\<newline>(x)")."""
    count = 0
    while count < len(out) and out[-1 - count] == "$":
        count += 1
    return count % 2 == 1


def _tick(command: str, i: int) -> int:
    """The index of the first backtick from command[i] on that no backslash escapes, or the end: there
    bash ends a `...`, whatever quote, comment or here-document is open inside it."""
    n = len(command)
    while i < n and command[i] != "`":
        i += 2 if command[i] == "\\" else 1
    return min(i, n)


def _prepare(command: str, reading: tuple = PLAIN, seen: set | None = None) -> tuple[str, list[str]]:
    """Rewrite command so that shlex splits it the way bash would run it.

    Drops line continuations and comments, cuts out here-document bodies (returned
    separately, see BODY), turns unquoted newlines into ' ; ' (spaced, so that a line ending
    in ; does not make the ;; that ends a case item), reads unquoted backticks as $( ), marks
    quoting (see QUOTED) and glued text (see GLUE), and hides quoted or escaped operator
    characters (see HIDE).

    What stands before a #, a << or the digits of a descriptor is judged from out, the text written
    so far, never from command: there a quoted or escaped character differs from a plain one, and
    a dropped line continuation or comment has left nothing (see WORD_STARTS).

    reading is (strict, inside, hard, substitute), and seen gets "quote", "heredoc" or "substitution" where
    the reading matters (see _readings; for hard see _simple_commands):
    - a quote is open where a `...` ends: it ends there too, or with strict, ValueError is raised, so
      that the command is read as one with unbalanced quotes (see _simple_commands);
    - a here-document opened before a `...` is still without a body at a newline inside it: it waits
      for the line the `...` ends on, as in bash, or its body starts right there and ends before the
      end of the command (inside 1, which can hide the closing backtick) or of the `...` (inside 2);
    - a $( ) or `...` stands inside double quotes (not after a backslash, nor a ( after $$): with
      substitute it is read as bash runs it, as a substitution outside quotes would be ($(( too), and the
      double-quoted text goes on after its ) or closing backtick; inside "`...`" a \\" is a " (bash drops
      that backslash). Else it is text, as before.
    """
    strict, inside, hard, substitute = reading
    seen = set() if seen is None else seen
    out = []
    bodies: list = []  # None for a here-document whose line is the command's last: no body is read
    quote = ""
    backtick = False  # inside an unquoted `...`
    tick_quoted = False  # that `...` stands inside double quotes (with substitute): they go on after it
    close = 0  # where that `...` ends (see _tick)
    ticked = 0  # how many of parens were open before it
    inner = 0  # how many of heredocs were opened before it: their bodies come after the line it ends on
    # for each unquoted ( still open: whether it opens a $( ); None when a line continuation parts the $ and the (;
    # '"' for a $( that stands inside double quotes (with substitute)
    parens: list = []
    heredocs: list = []  # those opened on this line and still without a body (see _heredoc_bodies)
    i, n = 0, len(command)
    while i < n:
        char = command[i]
        if quote and backtick and i == close:  # the `...` ends here, and the quote left open in it too
            seen.add("quote")
            if strict:
                raise ValueError("a quote is open at the closing backtick")
            out.append(quote)
            quote = ""
        if quote == "'":
            quote = "" if char == "'" else quote
            out.append(HIDE.get(char, char))
        elif char == "\\":
            escaped = command[i + 1:i + 2]
            if escaped == '"' and tick_quoted:  # inside "`...`" bash reads \" as "
                i += 1
                continue
            if escaped and escaped != "\n":  # a backslash before a newline joins the lines: nothing is written
                out.append(("" if quote else QUOTED) + char + HIDE.get(escaped, escaped))
            i += 2
            continue
        elif quote and ((char == "`" and not backtick) or (char == "(" and _opens_substitution(out))):
            seen.add("substitution")  # a $( ) or `...` inside double quotes
            if not substitute:
                out.append(HIDE.get(char, char))
            elif char == "(":
                out.extend(['"', "("])  # the double-quoted text ends before the (, so its $ stays on the word
                parens.append('"')
                quote = ""
            else:
                close, inner, ticked = _tick(command, i + 1), len(heredocs), len(parens)
                out.extend(['"', TICK, " " + OPENED, " "])
                backtick, tick_quoted, quote = True, True, ""
        elif quote:
            quote = "" if char == '"' else quote
            out.append(HIDE.get(char, char))
        elif char in "'\"":
            quote = char
            out.append(QUOTED + char)
        elif char == "#" and (not out or out[-1] in WORD_STARTS):
            end = command.find("\n", i)
            end = n if end < 0 else end
            if backtick:  # inside `...` a comment ends at the closing backtick
                end = min(end, close)
                # or before an escaped one (the only kind before close): a nested `...` may end there
                tick = command.find("`", i, end)
                end = end if tick < 0 else tick - 1
            i = end
            continue
        elif char == "\n":
            out.append(" ; ")
            if backtick and inner:
                seen.add("heredoc")
            if backtick and not (inner and inside):
                i = _heredoc_bodies(command, i + 1, close, heredocs[inner:], bodies)
            else:
                i = _heredoc_bodies(command, i + 1, close if backtick and inside == 2 else n, heredocs, bodies)
                inner = 0
                if backtick and i > close:  # the body holds the closing backtick: the `...` ends at the next one
                    close = _tick(command, i)
            del heredocs[inner:]
            continue
        elif char == "`":
            if backtick:  # a here-document still open inside ends with it, its body empty
                for _, _, index in heredocs[inner:]:
                    bodies[index] = ""
                del heredocs[inner:]
                if hard:  # a ( left open inside ends with it
                    del parens[ticked:]
                out.extend([" " + CLOSED + " ", ")" + (GLUE if tick_quoted or _joins(command, i + 1) else "")])
                if tick_quoted:  # the double-quoted text goes on
                    out.append('"')
                    quote, tick_quoted = '"', False
            else:
                close, inner, ticked = _tick(command, i + 1), len(heredocs), len(parens)
                out.extend([TICK, " " + OPENED, " "])
            backtick = not backtick
        else:
            if char in "<>":
                # the digits written right before it, also across a line continuation (1\<newline>5 is 15)
                first = len(out)
                while first > 0 and out[first - 1] in DIGITS:
                    first -= 1
                number = "".join(out[first:])
                before = out[first - 1] if first else " "
                if number and before in WORD_STARTS and before not in ("<", ">") and not _copy_word(out, first):
                    del out[first:]  # the 2 of 2>file is a file descriptor, not a word
                    # a blank where it stood keeps an operator before it apart: x&2>f is x & >f, not x &>f
                    high = len(number.lstrip("0")) > 1 and before != ")"
                    out.append(" " + HIGH if high else " ")  # HIGH: a descriptor above 9, a token of its own
            match = None
            # after a < it is the here-string <<<, also past a line continuation: <\<newline><<
            if command.startswith("<<", i) and command[i + 2:i + 3] != "<" and out[-1:] != ["<"]:
                match = HEREDOC.match(command, i)
            if match:
                out.append(f"<< {BODY}{len(bodies)}{BODY} ")
                heredocs.append((match.group(3), match.group(1) == "-", len(bodies)))
                bodies.append(None)
                i = match.end()
                continue
            if char == "(":
                parens.append(True if command[i - 1:i] == "$" else None if out[-1:] == ["$"] else False)
            # with hard, a ) in a `...` closes only a ( opened inside it
            elif char == ")" and parens and not (hard and backtick and len(parens) <= ticked):
                substitution = parens.pop()
                if substitution == '"':  # the double-quoted text goes on, on the same word
                    out.extend([")" + GLUE, '"'])
                    quote = '"'
                    i += 1
                    continue
                if substitution is not False and _joins(command, i + 1):  # the text after $( ) is on its word
                    # after $\<newline>( ) the words are split as before, but the text starts no word: "" is written
                    out.extend([")" + GLUE] if substitution else [")", ""])
                    i += 1
                    continue
            out.append(char)
        i += 1
    return "".join(out), bodies


def _tokens(command: str, reading: tuple, seen: set) -> tuple[list[str], list[str]]:
    text, bodies = _prepare(command, reading, seen)
    lexer = shlex.shlex(text, posix=True, punctuation_chars=True)
    lexer.whitespace_split = True
    lexer.commenters = ""
    return list(lexer), bodies


def _is_operator(token: str) -> bool:
    return bool(token) and all(char in OPERATOR_CHARS for char in token)


def _split_operators(tokens: list[str]) -> list[str]:
    """tokens with each run of operator characters split into bash's operators (see OPERATORS). Quoted
    or escaped operator characters are hidden (see HIDE), so they stay in their words."""
    split: list[str] = []
    for token in tokens:
        if not _is_operator(token) or token in OPERATORS:
            split.append(token)
            continue
        i = 0
        while i < len(token):  # each operator character is an operator itself, so a size always fits
            size = next(size for size in (3, 2, 1) if token[i:i + size] in OPERATORS)
            split.append(token[i:i + size])
            i += size
    return split


def _case_header(words: list[str]) -> bool:
    """Whether words are `case WORD` after reserved words only (then, do, ! ...). words still
    hold their QUOTED marks, so a quoted "case" or "then" does not count. A real header is
    short; the bound keeps a long run of words cheap."""
    return 2 <= len(words) <= 18 and words[-2] == "case" and all(word in RESERVED_WORDS for word in words[:-2])


def _command(words: list[str], writes: list[str], reads: list[str], piped: bool, shell: bool = True,
             sure: bool = True, chained: bool = False) -> tuple:
    """A simple command as _simple_commands returns it: its words lose their QUOTED marks."""
    return [word.replace(QUOTED, "") for word in words], writes, reads, piped, shell, sure, chained


def _alternatives(items: list, words: list[str], bars: list[int]) -> list[str]:
    """For a pattern that turns out to be none: add the words before each of its | to items as
    commands piped into the next, and return the words after the last |."""
    cuts = [0, *bars]
    for start, end in zip(cuts, bars):
        if end > start:
            items.append(_command(words[start:end], [], [], True, False, False))
    return words[cuts[-1]:]


def _close_groups(groups: list, index: int) -> list | None:
    """Close groups[index:], compound commands open one inside the other; the outermost, or None."""
    closed = groups[index:]
    for entry in closed:
        entry[3] = False
    del groups[index:]
    return closed[0] if closed else None


def _end_group(groups: list, entry: list) -> list | None:
    """Close entry and the compound commands left open inside it; entry, or None when it was closed
    already. An open entry is in groups, looked for from the top: each step closes one."""
    if not entry[3]:
        return None
    index = len(groups) - 1
    while groups[index] is not entry:
        index -= 1
    return _close_groups(groups, index)


def _unsure(groups: list) -> bool:
    """Whether the commands in the innermost open compound command may not run (see _simple_commands)."""
    return bool(groups) and groups[-1][4]


def _may_fail(redirected: int, writes: list[str]) -> bool:
    """Whether a redirection of the command so far can fail (see _simple_commands): one that can by
    its kind, or a write into a file other than /dev/null."""
    return redirected > 1 or any(write != "/dev/null" for write in writes)


def _simple_commands(command: str, reading: tuple = PLAIN, seen: set | None = None) -> list:
    """Split command on ;, &&, ||, |, &, parentheses and newlines, a run of operator characters as bash
    splits it (true;>f is true ; >f, see OPERATORS). reading and seen are _prepare's. bash ends a `...`
    at its closing backtick whatever is open inside it. Where a ( , a $( or a case is still open there
    (it would take the ) written for the backtick, and the words after the `...` would leave their
    command), or a ) inside the `...` closes what was opened before it, seen gets "open". With hard,
    the last of reading, the closing backtick ends what is open inside, and such a ) is read as a ;.

    Returns "(" and ")" around each subshell, GROUP and GROUP_END around each compound command that
    bash runs in a subshell (piped on either side of the |, or run after &) or may skip (its closer
    has a redirection that can fail, as in { ...; } <file), the closer's writes again right after that
    GROUP (bash opens them before the compound runs, as in { cd x; } >f), "$(" and ")" around the
    commands of each $( ), `...`, <( ) or >( ) substitution, CASE where a case statement starts, and
    for each simple command (redirections alone count too) a tuple (words, the files its
    redirections write, the here-document bodies it reads, whether its output is piped into the
    next command, whether it runs in the shell itself (not in a pipeline or after &), whether it
    surely runs once the commands before it have (not after ||, nor in a branch of an if, a loop's
    body, a case body, a function's body or a compound command after && or ||, nor with a
    redirection that can fail, after which bash skips the command: any but a write that needs no
    descriptor but its own (>, >>, >|, &> or >&FILE; _check asks that its file is /dev/null) and a
    copy of descriptor 0, 1 or 2, each on a descriptor from 0 to 9 (see HIGH)), whether it follows
    &&). A substitution comes before the command
    it is part of, which keeps the words around it, the substitution itself read as SUBSTITUTED.
    Case patterns are left out, and a | after the ) or } that ends a group pipes the group's last
    command.

    A compound command opens where a command may start, also after time, time -p and !, and as the
    body of name() or function name; a closer counts only as a command's first word and for an
    opener of its own kind; after a redirection a word does neither.
    """
    seen = set() if seen is None else seen
    hard = reading[2]
    try:
        tokens, bodies = _tokens(command, reading, seen)
    except ValueError:  # unbalanced quotes: bash refuses most of these; check the words anyway,
        # a quoted "case" still quoted, and a lone quote mark gone
        tokens, bodies = _tokens(command.replace("'", QUOTED).replace('"', QUOTED), reading, seen)
        tokens = [token for token in tokens if token.replace(QUOTED, "")]
    items: list = []
    words: list[str] = []  # with their QUOTED marks until _command drops them
    writes: list[str] = []
    reads: list[str] = []
    redirect = previous = ""
    # 1 when the command so far has a redirection (a word after it opens and closes nothing), 2 when
    # it has one that can fail
    redirected = 0
    bars: list[int] = []  # where in words each | of the pattern so far falls
    last = None  # the index in items of the last command; None after a ( or $(
    slot = glued = ""  # where the last word went ("words", "writes", "drop"); the same for a $( ) just closed
    after_pipe = after_or = after_and = False  # the command so far follows a |, a || or a &&
    leading = True  # the command so far holds reserved words only (or time, time -p), so a compound command may open
    naming = 0  # 1 after function at a command's start, 2 after its name: a compound command then is its body
    # The compound commands open, innermost last: [where in items it starts, after a |, its opener, whether
    # it is still open, whether the commands in it may not run (see _unsure)].
    groups: list[list] = []
    closing = None  # the compound command that the command so far closes (a }, fi, done or esac)
    # the stretches of items that a subshell runs, each with the files its closer's redirections write (see GROUP)
    wraps: list[tuple[int, int, list[str]]] = []
    # What is open, innermost last: ["(", groups open] a subshell; ["$(", words, writes, reads,
    # redirected, slot, after_pipe, after_or, after_and, leading, closing, groups open] a substitution,
    # with what the command it is part of had so far; ["case", state, depth, group] a case statement,
    # whose state is "start" (a pattern comes next), "pattern" or "body", depth counts the ( open
    # inside a pattern, as in @(a|b), and group is its entry in groups.
    nest: list[list] = []
    ticks: list[int] = []  # where in nest the $( of each `...` still open is
    queue = deque(_split_operators(tokens))
    while queue:
        token = queue.popleft()
        if token == OPENED:
            ticks.append(len(nest) - 1)
            continue
        if token == CLOSED:
            if ticks and len(nest) > ticks[-1] + 1:  # a ( , $( or case is still open in the `...`
                seen.add("open")
                if hard and nest[-1][0] == "case":  # it ends here, a pattern left open read as commands
                    entry = nest.pop()
                    _end_group(groups, entry[3])
                    if entry[1] != "body":
                        count = len(items)
                        words, bars = _alternatives(items, words, bars), []
                        last = len(items) - 1 if len(items) > count else last
                    queue.appendleft(token)
                    continue
                if hard:
                    queue.extendleft((token, ")"))  # a ) for it, then CLOSED again
                    continue
            if ticks:
                ticks.pop()
            continue
        if token == ")" and ticks and not (nest and nest[-1][0] == "case" and nest[-1][1] != "body"):
            index = len(nest) - 1
            while index >= 0 and nest[index][0] == "case":
                index -= 1
            if index <= ticks[-1]:  # it would close the `...` it is in, or what was opened before that
                seen.add("open")
                token = ";" if hard else token
        joins, glued = glued, ""
        held, slot = slot, ""
        if token.startswith(GLUE):  # text right after the ) of a $( ): it goes on the same word
            token = token[len(GLUE):]
            held_words = words if joins == "words" else writes if joins == "writes" else []
            if held_words:
                part = token.translate(UNHIDE)
                held_words[-1] += part if joins == "words" else part.replace(QUOTED, "")
                slot, previous = joins, token
                continue
            if joins == "drop" or not token:
                continue
        if token == HIGH:  # a descriptor above 9: the redirection that follows can fail
            redirected, leading, previous = 2, False, token
            continue
        top = nest[-1] if nest else [""]
        substitution = token in ("<(", ">(") or (token == "(" and previous.endswith("$"))
        previous = token
        if top[0] == "case" and top[1] != "body" and _is_operator(token) and not substitution and (
                token not in ("|", "(", ")", ";") or (token == ";" and top[1] == "pattern")):
            _end_group(groups, nest.pop()[3])  # no pattern goes on like this, and bash refuses it: read on as commands
            top = nest[-1] if nest else [""]
            count = len(items)
            words, bars = _alternatives(items, words, bars), []
            last = len(items) - 1 if len(items) > count else last
        if substitution:
            held_words = words if held == "words" else writes if held == "writes" else []
            if token == "(" and held_words and held_words[-1].endswith("$"):
                held_words[-1] = held_words[-1][:-1] + SUBSTITUTED  # the word $( ) is part of
            nest.append(["$(", words, writes, reads, redirected, held if token == "(" else "drop", after_pipe,
                         after_or, after_and, leading, closing, len(groups)])
            items.append("$(")
            last = None
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe = after_or = after_and = False
            leading, closing = True, None
        elif top[0] == "case" and top[1] != "body":  # where a pattern goes: it runs nothing
            if token == "(" and top[1] == "start":
                top[1] = "pattern"  # the optional ( before a pattern
            elif token == "(":
                top[2] += 1
            elif token == ")" and top[2]:
                top[2] -= 1
            elif token == ")":
                words, bars, top[1], leading = [], [], "body", True
            elif token == "|":
                bars.append(len(words))
            elif token == "esac" and top[1] == "start":
                closing = _end_group(groups, nest.pop()[3])
            elif not _is_operator(token):
                words.append(token.translate(UNHIDE))  # dropped at its ), but a command if bash refuses
                slot, top[1] = "words", "pattern"
        elif not _is_operator(token):
            mark = BODY_MARK.fullmatch(token)
            slot = "drop"
            word = token.translate(UNHIDE).replace(QUOTED, "")
            if redirect in WRITE_REDIRECTS or (redirect == ">&" and not (word.isdigit() or word == "-")):
                writes.append(word)  # >&FILE writes FILE (the n of n>& is dropped by _prepare)
                slot = "writes"
                redirected = 2 if redirect == "<>" else redirected  # <> reads too
            elif redirect and mark:
                redirected = 2  # a here-document: bash may fail to set it up
                index = int(mark.group(1))
                if index < len(bodies) and bodies[index] is not None:
                    reads.append(bodies[index])
            elif redirect:  # what <, <<< or <& reads, the 1 of >&1 or the - of >&-
                redirected = redirected if redirect in (">&", "<&") and word in SAFE_DESCRIPTORS else 2
            elif token == "esac" and top[0] == "case" and not words and not redirected:
                closing = _end_group(groups, nest.pop()[3])
            elif token == "in" and not redirected and _case_header(words):
                groups.append([len(items), after_pipe, "case", True, True])  # a | before the case is the compound's
                nest.append(["case", "start", 0, groups[-1]])
                items.append(CASE)
                words, bars, after_pipe = [], [], False
            else:
                if leading and token in OPENERS:  # a | before the command is the compound's
                    body = naming == 2 or (not words and items[-2:] == ["(", ")"])  # it runs when it is called
                    unsure = body or after_or or after_and or _unsure(groups)
                    groups.append([len(items), after_pipe, token, True, unsure])
                    after_pipe = False
                elif not words and not redirected and groups and groups[-1][2] in CLOSERS.get(token, ()):
                    closing = _close_groups(groups, len(groups) - 1)
                elif leading and token in BRANCHES and groups:
                    groups[-1][4] = True  # a branch of an if, or a loop's body
                timed = token == "time" or (token in ("-p", "--") and words[-1:] in (["time"], ["-p"]))
                naming = 1 if leading and token == "function" else 2 if naming == 1 else 0
                leading = leading and (token in RESERVED_WORDS or timed or naming > 0)
                words.append(token.translate(UNHIDE))
                slot = "words"
            redirect = ""
        elif token in ("(", ")"):
            if words or writes or reads or redirected:
                last = len(items)
                items.append(_command(words, writes, reads, False, not after_pipe,
                                      not (after_or or _unsure(groups) or redirected > 1), after_and))
            if closing is not None and (closing[1] or _may_fail(redirected, writes)):
                wraps.append((closing[0], len(items), writes))
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe = after_or = after_and = False  # a subshell's first command, or a | or ; still to come
            leading, closing = True, None  # after a ), a { opens a function's body
            if token == "(":
                nest.append(["(", len(groups)])
                last = None
            else:
                while nest and nest[-1][0] not in ("(", "$("):
                    _end_group(groups, nest.pop()[3])  # a case statement left open inside it
                if nest and nest[-1][0] == "$(":  # the command resumes after its substitution
                    (_, words, writes, reads, redirected, glued, after_pipe, after_or, after_and, leading, closing,
                     depth) = nest.pop()
                    _close_groups(groups, depth)
                elif nest:
                    _close_groups(groups, nest.pop()[1])
            items.append(token)
        elif set(token) <= SEPARATOR_CHARS:
            piped = "|" in token and "||" not in token
            ends_group = (words == ["}"] and closing is not None) or (not words and items[-1:] == [")"])
            if piped and last is not None and ends_group:
                items[last] = (*items[last][:3], True, *items[last][4:])  # ( ... ) | or { ...; } |: the group's last
            if words or writes or reads or redirected:
                last = len(items)
                items.append(_command(words, writes, reads, piped, not (piped or after_pipe or token == "&"),
                                      not (after_or or _unsure(groups) or redirected > 1), after_and))
            if closing is not None and (closing[1] or piped or token == "&" or _may_fail(redirected, writes)):
                wraps.append((closing[0], len(items), writes))  # { ...; } | x, x | { ...; }, { ...; } & or <file
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe, after_or, after_and = piped, token == "||", token == "&&"
            leading, closing = True, None
            if top[0] == "case" and token in (";;", ";&", ";;&"):
                top[1] = "start"
        else:
            redirect, redirected, leading = token, redirected or 1, False
    if nest and nest[-1][0] == "case" and nest[-1][1] != "body":  # a pattern left open: bash refuses it
        words = _alternatives(items, words, bars)
    if words or writes or reads or redirected:
        items.append(_command(words, writes, reads, False, not after_pipe,
                              not (after_or or _unsure(groups) or redirected > 1), after_and))
    if closing is not None and (closing[1] or _may_fail(redirected, writes)):
        wraps.append((closing[0], len(items), writes))
    for part in reversed(nest):  # left open: close it, and check the command a substitution is part of
        if part[0] in ("(", "$("):
            items.append(")")
        if part[0] == "$(" and (part[1] or part[2] or part[3]):
            items.append(_command(part[1], part[2], part[3], False, not part[6],
                                  not (part[7] or _unsure(groups) or part[4] > 1), part[8]))
    if not wraps:
        return items
    starts = Counter(start for start, end, _ in wraps if end > start)
    ends = Counter(end for start, end, _ in wraps if end > start)
    # bash opens a closer's redirections before the compound runs: they are checked where it starts too, as a
    # command of their own (taken as piped, so that _feeds_shell reads on past it)
    opened: dict = {}
    for start, end, own in wraps:
        if end > start and own:
            opened.setdefault(start, []).append(_command([], own, [], True))
    wrapped: list = []
    for index, item in enumerate(items):
        wrapped += [GROUP_END] * ends[index] + [GROUP] * starts[index] + opened.get(index, [])
        wrapped.append(item)
    return wrapped + [GROUP_END] * ends[len(items)]


def _parse_option(words: list[str], i: int, takes_value: set[str]) -> tuple[list[tuple[str, str | None]], int]:
    """The (option, value or None) pairs in words[i], and the index after it and its value.

    Reads getopt style: -n 19, -n19, -Eu root, --signal=KILL, --signal KILL.
    """
    option = words[i]
    following = words[i + 1] if i + 1 < len(words) else ""
    if option.startswith("--"):
        key, equals, value = option.partition("=")
        if equals:
            return [(key, value)], i + 1
        if key in takes_value:
            return [(key, following)], i + 2
        return [(key, None)], i + 1
    pairs: list[tuple[str, str | None]] = []
    for n in range(1, len(option)):
        key = "-" + option[n]
        if key in takes_value:
            attached = option[n + 1:]
            return ([*pairs, (key, attached)], i + 1) if attached else ([*pairs, (key, following)], i + 2)
        pairs.append((key, None))
    return pairs, i + 1


def _split_arguments(args: list[str], takes_value: set[str]) -> tuple[list[str], dict[str, str | None]]:
    """A command's operands, and its options with their values (None for a flag)."""
    operands: list[str] = []
    options: dict[str, str | None] = {}
    i = 0
    while i < len(args):
        if args[i] == "--":
            operands.extend(args[i + 1:])
            break
        if args[i].startswith("-") and args[i] != "-":
            pairs, i = _parse_option(args, i, takes_value)
            options.update(pairs)
        else:
            operands.append(args[i])
            i += 1
    return operands, options


def _split_string(text: str) -> list[str]:
    try:
        return shlex.split(text)
    except ValueError:
        return text.split()


def _unsubstituted(word: str) -> str:
    """word as it reads if its substitutions print nothing, as is assumed for the words that
    decide the command ($(true)rm runs rm)."""
    return word.replace(SUBSTITUTED, "")


def _substituted(word: str) -> bool:
    """Whether word is nothing but substitutions: what they print may be nothing, and bash then
    drops the word, so a word after it can be the command."""
    return bool(word) and not _unsubstituted(word)


def _unknown_folder(value: str) -> bool:
    """Whether a folder value holds a command substitution, quoted ("$(...)", "`...`") or not
    (SUBSTITUTED): the folder it names is unknown, so the guard keeps the current one."""
    return "$(" in value or "`" in value


def _command_words(words: list[str]) -> tuple[list[str], str | None, bool]:
    """Drop leading NAME=value assignments, reserved words (and function NAME before a function's
    body), substitutions and wrappers with their options.

    Returns the command's words, the first read as if its substitutions print nothing; the
    folder that env -C, sudo -D or conda run --cwd sets, if any; and whether a wrapper other than
    SHELL_WRAPPERS runs the command, or one of these may not run it (bash's time takes no option
    but -p, and command -v or -V only names it). A folder that holds a substitution is unknown, so
    the folder stays as it was (see _unknown_folder).
    """
    words = list(words)
    chdir = None
    wrapped = False
    start = True  # only reserved words, function NAME and time [-p] so far: bash's command position
    i = 0
    while i < len(words):
        if words[i] in RESERVED_WORDS or (words[i] == "function" and start):
            i += 2 if words[i] == "function" else 1
            continue
        if ASSIGNMENT.match(words[i]) or _substituted(words[i]):
            i, start = i + 1, False
            continue
        name = os.path.basename(_unsubstituted(words[i]))
        start = start and name == "time"
        if name in CONDA_RUNNERS and words[i + 1:i + 2] == ["run"]:
            wrapped = True
            i += 2
            while i < len(words) and words[i].startswith("-"):
                if words[i] == "--":
                    i += 1
                    break
                pairs, i = _parse_option(words, i, CONDA_RUN_OPTIONS)
                for key, value in pairs:
                    if key == "--cwd" and value is not None and not _unknown_folder(value):
                        chdir = value if chdir is None else os.path.join(chdir, value)
            continue
        if name not in WRAPPERS:
            break
        wrapped = wrapped or name not in SHELL_WRAPPERS
        takes_value, values = WRAPPERS[name]
        i += 1
        while i < len(words) and words[i].startswith("-"):
            if words[i] == "--":
                i += 1
                break
            pairs, i = _parse_option(words, i, takes_value)
            for key, value in pairs:
                wrapped = wrapped or (name == "time" and key != "-p") or (name == "command" and key in ("-v", "-V"))
                if value is not None and key in CHDIR_OPTIONS.get(name, ()):
                    if not _unknown_folder(value):
                        chdir = value if chdir is None else os.path.join(chdir, value)
                elif value is not None and name == "env" and key in ("-S", "--split-string"):
                    words[i:i] = _split_string(value)  # env -S splits its string into words
        start = start and not wrapped
        i += values
    if i < len(words):
        words[i] = _unsubstituted(words[i])
    return words[i:], chdir, wrapped


def _operands(args: list[str]) -> list[str]:
    """The arguments that are not options: everything after --, and a lone -."""
    operands, options_done = [], False
    for arg in args:
        if options_done or arg == "-" or not arg.startswith("-"):
            operands.append(arg)
        elif arg == "--":
            options_done = True
    return operands


def _shell_operands(args: list[str]) -> tuple[bool, list[str]]:
    """For a shell or source: whether -c was given, and the arguments after the options."""
    has_c, i = False, 0
    while i < len(args) and args[i][:1] in ("-", "+") and len(args[i]) > 1:
        option = args[i]
        i += 1
        if option == "--":
            break
        if option in ("-o", "+o", "-O", "+O"):
            i += 1
        elif option.startswith("-") and not option.startswith("--") and "c" in option:
            has_c = True
    return has_c, args[i:]


def _stdin_shell(words: list[str]) -> bool:
    """Whether words run a shell that reads its commands from stdin (a shell without -c)."""
    words = _command_words(words)[0]
    return bool(words) and os.path.basename(words[0]) in SHELLS and not _shell_operands(words[1:])[0]


def _feeds_shell(items: list, n: int) -> bool:
    """Whether the command at items[n], or one its output is piped into, is a stdin shell.

    The commands of a substitution, which come before the command it is part of, are passed over.
    """
    depth = 0
    for item in items[n:]:
        if item == "$(" or (item in ("(", GROUP) and depth):
            depth += 1
        elif item in (")", GROUP_END) and depth:
            depth -= 1
        elif not depth and not isinstance(item, str):
            words, piped = item[0], item[3]
            if _stdin_shell(words):
                return True
            if not piped:
                return False
    return False


def _folder_arguments(args: list[str]) -> tuple[list[str], list[str]]:
    """The options and the operands of cd, pushd or popd as bash reads them: the options come
    first, and end at --, at a lone - or at the first other word."""
    i = 0
    while i < len(args) and args[i].startswith("-") and args[i] not in ("-", "--"):
        i += 1
    return args[:i], args[i + 1:] if args[i:i + 1] == ["--"] else args[i:]


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _enters(path: str) -> bool:
    """Whether the user can enter path, walked as written (the kernel does not shorten a/..): every
    part of it exists and can be searched, and it is a folder. Each path is looked at once a hook
    call, like _shortens: check_bash clears what is kept (see _holds_run_record)."""
    try:
        return os.path.isdir(path) and os.access(path, os.X_OK)
    except (OSError, ValueError):
        return False


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _shortens(path: str) -> bool:
    """Whether bash can drop each .. of the absolute path with the part before it, as a cd without
    -P does first: the path up to each .. must be a folder then."""
    if ".." not in path:
        return True
    kept: list[str] = []
    for part in path.split(os.sep):
        if part == "..":
            if kept and not os.path.isdir(os.sep + os.sep.join(kept)):
                return False
            del kept[-1:]
        elif part not in ("", "."):
            kept.append(part)
    return True


def _enter(operand: str, folder: str, alone: bool = True, physical: bool = False) -> list[tuple[str, bool]]:
    """The folders that cd or pushd OPERAND may go to from folder, each with whether the guard is
    sure bash goes there or to another folder returned as sure: bash takes the arguments and the
    operand is the only one (alone), it names the folder outright (no variable the hook cannot
    expand, no pattern, not empty), and the user can enter it by the path as written, joined to
    folder and not shortened (every part exists, with search permission: the kernel walks a/.. through
    a). One that holds a substitution is unknown: bash may stay, or go where the text reads as written.

    Without -P bash first shortens the path (a/.. is dropped where a is a folder) and goes to the
    result, the first folder returned. Where it cannot shorten the path, or cannot enter the result,
    it walks the path as written instead and ends in the physical folder (symlinks resolved): that
    one is possible too, and the guard is sure of neither. With cd -P, or an option that may hold it
    (physical), bash walks the path as written: where that leads elsewhere than the shortened path,
    both spellings are returned, both as sure when bash can walk it."""
    target = _resolve(operand, folder)
    if _unknown_folder(operand):
        return [(folder, False), (target, False)]
    written = os.path.expandvars(os.path.expanduser(operand))
    plain = alone and bool(written) and "$" not in written and not any(char in written for char in GLOB_CHARS)
    joined = os.path.join(folder, written)  # as the kernel walks it
    if physical:
        real = _real(joined)
        walks = plain and _enters(joined)
        return [(target, walks)] if real == target else [(target, walks), (real, walks)]
    if not plain:
        return [(target, False)]
    enters = _enters(target)
    walks = enters if joined == target else _enters(joined)
    if enters and _shortens(joined):
        return [(target, walks)]
    real = _real(joined) if walks else target
    return [(target, False)] if real == target else [(target, False), (real, False)]


def _change_folder(name: str, args: list[str], folder: str, stack: tuple | None) -> tuple[list, tuple | None]:
    """The folders bash may be in after cd, pushd or popd ARGS from folder, each with whether the
    guard is sure bash goes there or to another of them returned as sure (see _enter), and bash's
    folder stack after it.

    A stack is a pair (top, the stack below), None when empty, or LOST when the guard has lost
    track of it: a folder taken from LOST is None (unknown). `cd -`, and the +N, -N and -n forms of
    pushd and popd, are not followed: the folder stays. bash refuses popd or pushd alone on an
    empty stack, popd DIR, two folders, and an option it does not know, so the guard is not sure of
    these: it is sure only of -L, -P and -- for cd (any other option, also -e, -@ or letters put
    together, counts as unknown), and of -- for pushd and popd.
    """
    options, operands = _folder_arguments(args)
    if name == "cd":
        if operands[:1] == ["-"]:
            return [(folder, False)], stack
        known = all(option in ("-L", "-P") for option in options)
        physical = any(option != "-L" for option in options)  # -P, or letters that may hold it
        return _enter(operands[0] if operands else "~", folder, known and len(operands) <= 1, physical), stack
    if "-n" in args or any(arg[:1] in "+-" and arg[1:].isdigit() for arg in args):
        return [(folder, False)], stack
    if name == "pushd" and operands:
        return _enter(operands[0], folder, not options and len(operands) == 1), (folder, stack)
    if stack is None:
        return [(folder, False)], stack
    if stack is LOST:
        return [(None, False)], stack
    if name == "popd":
        return [(stack[0], not options and not operands)], stack[1]
    return [(stack[0], not options)], (folder, stack[1])  # pushd alone swaps the folder and the top of the stack


def _bounded(places: list) -> list | None:
    """places once each (see _check), or None past CANDIDATE_LIMIT. A stack is told apart by its
    identity: hashing a deep one would cost its depth."""
    unique = list({(folder, id(stack)): (folder, stack) for folder, stack in places}.values())
    return unique if len(unique) <= CANDIDATE_LIMIT else None


def _union(first: list | None, second: list | None) -> list | None:
    """The places in first or second (see _check)."""
    return None if first is None or second is None else _bounded(first + second)


def _moved(name: str, args: list[str], places: list | None, certain: bool) -> tuple[list | None, bool]:
    """The places bash may be in after cd, pushd or popd ARGS (see _check), and whether the guard
    is sure that bash goes to one of them from each place before (a cd -P through a symlink gives
    two for one: the folder as written and the physical one).

    certain says that bash surely runs the command, in the shell itself. When it does not, or the
    guard is not sure where it goes, the place before it stays possible too. From unknown places
    (None), only a certain cd that the guard follows into an absolute folder tells where bash is,
    with its folder stack LOST.
    """
    unknown = places is None
    if places is None:
        operands = _folder_arguments(args)[1]
        target = os.path.expandvars(os.path.expanduser(operands[0] if operands else "~"))
        if name != "cd" or not certain or not os.path.isabs(target):
            return None, False
        places = [(os.sep, LOST)]
    moved, sure = [], True
    for folder, stack in places:
        outcomes, after = _change_folder(name, args, folder, stack)
        followed = all(ok for _, ok in outcomes)
        sure = sure and followed
        if not (certain and followed):
            moved.append((folder, stack))  # bash may not run it, or it may fail
        for to, _ in outcomes:
            if to is None:
                return None, False
            moved.append((to, after))
    if unknown and not sure:
        return None, False
    return _bounded(moved), sure


def _new_shell(folders: list[str] | None) -> list | None:
    """The places of a new shell started in one of folders, None when unknown (see _check)."""
    return None if folders is None else [(folder, None) for folder in folders]


def _find_targets(args: list[str]) -> list[str]:
    """The start folders of a find that deletes (-delete, or -exec/-execdir with rm, rmdir,
    unlink or shred, which get the paths it finds)."""
    deletes = "-delete" in args or any(
        arg in ("-exec", "-execdir") and os.path.basename(args[n + 1]) in DELETERS
        for n, arg in enumerate(args[:-1]))
    if not deletes:
        return []
    i = 0
    while i < len(args) and (args[i] in ("-H", "-L", "-P", "-D") or args[i].startswith("-O")):
        i += 2 if args[i] == "-D" else 1
    starts = []
    for arg in args[i:]:
        if arg.startswith("-") or arg in ("(", "!", ","):
            break
        starts.append(arg)
    return starts or ["."]


def _is_folder(path: str, folder: str) -> bool:
    """Whether a destination is a folder: it ends in / or exists as one."""
    return path.endswith("/") or os.path.isdir(_resolve(path, folder))


def _landing(source: str, destination: str) -> str:
    """Where a source copied into a folder destination lands: a subfolder of its own name,
    or the destination itself for src/. and src/.. (cp and rsync merge their contents)."""
    base = os.path.basename(source.rstrip("/"))
    return destination if base in ("", ".", "..") else os.path.join(destination, base)


def _listing(directory: str) -> list[tuple[str, bool]] | None:
    """The names in directory, each with whether it is a folder (through a symlink too); None when
    it cannot be read or holds more than GLOB_LIMIT names."""
    names: list[tuple[str, bool]] = []
    try:
        with os.scandir(directory) as entries:
            for entry in entries:
                if len(names) == GLOB_LIMIT:
                    return None
                names.append((entry.name, entry.is_dir()))
    except (OSError, ValueError):
        return None
    return names


def _pattern_names(source: str, folder: str, reading: list | None) -> tuple[str, list[str]] | None:
    """For a copy's source with a pattern in its last part: its folder part and the names there
    that bash could match under any glob options (any case, as with nocaseglob; dot files too, as
    with dotglob; with a trailing /, folders only). None keeps it a pattern.

    reading is the call's budget (see _check) while the files on disk are still those the copy
    will meet, else None. The pattern also stays as it is when it matches nothing (bash then
    passes it on unchanged, and a match may still appear), when its folder holds more than
    GLOB_LIMIT names or the call's NAMES_LIMIT is spent, and when it cannot be matched faithfully
    here: ** (recursive with globstar), a pattern in a folder part, one that starts with a dot
    (older bash also matches . and ..), a [:class:], or a match that holds a glob character.
    """
    if reading is None or reading[1] < 1 or "**" in source:
        return None
    trail = source.endswith("/")
    head, last = os.path.split(os.path.expandvars(os.path.expanduser(source)).rstrip("/"))
    if (not any(char in last for char in GLOB_CHARS) or any(char in head for char in GLOB_CHARS)
            or last.startswith(".") or "[:" in last):
        return None
    directory = os.path.join(folder, head)  # not normalised: .. after a symlink goes up from its target
    spelled = ("spelled", directory)
    if spelled not in reading[2]:
        reading[2][spelled] = _real(directory)  # the folder the kernel lists, however it is spelled
    key = reading[2][spelled]
    if key not in reading[2]:
        if reading[1] < GLOB_LIMIT:  # a listing reads up to GLOB_LIMIT names: only while they can be compared
            return None
        reading[2][key] = _listing(directory)
        if reading[2][key] is None:
            reading[1] -= GLOB_LIMIT
    entries = reading[2][key]
    if entries is None or len(entries) > reading[1]:
        return None
    reading[1] -= max(len(entries), 1)
    lower = last.lower()
    names = [name for name, is_dir in entries
             if (is_dir or not trail) and (_matches(name, last) or _matches(name.lower(), lower))]
    if not names or any(char in name for name in names for char in GLOB_CHARS):
        return None
    return head, names


def _names_reason(head: str, names: dict, destination: str, whole: bool, folder: str,
                  forms: list[tuple[str, list[str]]], budget: list) -> str | None:
    """_landing_reason for the names that a pattern was read as in folder head (see
    _pattern_names), copied to destination: each into a subfolder of its own name or, when whole,
    into the destination itself.

    The places below the destination are searched once for all the names. A name whose landing
    is a symlink is also checked through it: the roots below where it leads, and the run outputs
    there, which all such checks of a call search within budget[4] folders. The names are read
    where the kernel finds them (.. after a symlink in head goes up from its target).
    """
    joined = os.path.join(folder, os.path.expandvars(os.path.expanduser(destination)))
    landing = os.path.normpath(joined)
    base = os.path.join(folder, head)  # not normalised, as in _pattern_names
    shown = os.path.normpath(base) if os.pardir not in Path(base).parts else _real(base)

    def check(name: str, inner: str, place: str, where: str) -> str | None:
        source = os.path.join(base, name)
        found = {"source": os.path.join(shown, name), "landing": where, "place": place}
        if os.path.isdir(source) and not os.access(source, os.R_OK | os.X_OK):
            return UNSEEN_MESSAGE.format(state="cannot be read", **found)
        if os.path.lexists(os.path.join(source, inner)):
            return HOLDS_MESSAGE.format(below=inner, **found)
        return None

    for place, below in _places_under(landing, _real(joined), forms):
        first, _, rest = below.partition(os.sep)
        pairs = [(name, below) for name in names] if whole else [(first, rest)] if rest and first in names else []
        for name, inner in pairs:
            reason = check(name, inner, place, landing if whole else os.path.join(landing, name))
            if reason:
                return reason
    for name in names if not whole else ():
        link = os.path.join(joined, name)
        if os.path.islink(link):
            target = _real(link)
            for place, below in _places_under(target, target, forms, budget[4]):
                reason = check(name, below, place, os.path.normpath(link))
                if reason:
                    return reason
    return None


def _remote_path(operand: str) -> str | None:
    """For an rsync operand on another machine (HOST:PATH, USER@HOST:PATH, HOST::PATH or
    rsync://HOST/PATH), the PATH there; None for a local operand."""
    if operand[:8].lower() == "rsync://":
        return operand[8:].partition("/")[2]
    match = REMOTE.match(operand)
    return operand[match.end():] if match else None


def _copy_targets(name: str, args: list[str], folder: str, reading: list | None) -> tuple:
    """mv, cp, install and ln: the targets (the destination, where each source lands in a
    folder destination, and the sources of mv); each (source, landing, False) of mv, cp and
    install; and the names that patterns among the sources were read as (see _pattern_names),
    by (their folder part, the destination, whether they land in the destination itself)."""
    operands, options = _split_arguments(args, INSTALL_OPTIONS if name == "install" else COPY_OPTIONS)
    if name == "install" and ("-d" in options or "--directory" in options):
        return [(operand, False) for operand in operands], [], {}  # install -d creates every operand
    destination = options.get("-t") or options.get("--target-directory")
    if destination:
        sources, into = operands, name != "ln"
    elif name == "ln" and len(operands) == 1:  # ln TARGET links into the working folder
        sources, destination, into = operands, os.path.basename(operands[0].rstrip("/")), False
    else:
        sources, destination = operands[:-1], (operands[-1] if operands else "")
        whole = "-T" in options or "--no-target-directory" in options  # it lands at the destination
        into = name != "ln" and not whole and bool(destination) and _is_folder(destination, folder)
    targets = [(source, True) for source in sources] if name == "mv" else []
    targets.append((destination, False))
    if name == "ln" or not destination:
        return targets, [], {}
    # cp -r src/db parent/ merges into parent/db, cp -r src/. dest/ and cp -rT src dest into dest
    landings: dict = {}
    groups: dict = {}
    for source in dict.fromkeys(sources):
        read = _pattern_names(source, folder, reading)
        if read is None:
            landings[(source, _landing(source, destination) if into else destination, False)] = None
        else:  # each name once, whatever the patterns that matched it
            groups.setdefault((read[0], destination, not into), {}).update(dict.fromkeys(read[1]))
    targets += [(landing, False) for _, landing, _ in landings]
    targets += [(os.path.join(destination, item), False) for key, names in groups.items() if not key[2] for item in names]
    return targets, list(landings), groups


def _rsync_targets(args: list[str], folder: str, reading: list | None) -> tuple:
    """rsync writes into its destination; --delete* also empties it, and
    --remove-source-files deletes the sources. Also each (source, landing, whether the source is
    on another machine): a source ending in / (or /.) lands in the destination itself, any other
    in its subfolder of a folder; and the names local patterns were read as, as in
    _copy_targets. An operand on another machine is no local target, and nothing lands here from
    a copy to one."""
    operands, options = _split_arguments(args, RSYNC_OPTIONS)
    if len(operands) < 2:
        return [], [], {}  # with one operand, rsync only lists files
    sources, destination = operands[:-1], operands[-1]
    removed = [(source, True) for source in sources
               if "--remove-source-files" in options and _remote_path(source) is None]
    if _remote_path(destination) is not None:
        return removed, [], {}
    deletes = any(key.startswith("--delete") or key == "--del" for key in options)
    into = _is_folder(destination, folder)
    landings: dict = {}
    groups: dict = {}
    for source in dict.fromkeys(sources):
        remote = _remote_path(source)
        whole = not into or source.endswith("/")
        read = None if remote is not None else _pattern_names(source, folder, reading)
        if read is None:
            named = source if remote is None else remote  # the name it lands under
            landings[(source, destination if whole else _landing(named, destination), remote is not None)] = None
        else:
            groups.setdefault((read[0], destination, whole), {}).update(dict.fromkeys(read[1]))
    targets = [(destination, deletes), *((landing, deletes) for _, landing, _ in landings)]
    targets += [(os.path.join(destination, item), deletes) for key, names in groups.items() if not key[2] for item in names]
    return targets + removed, list(landings), groups


def _compressor_targets(name: str, args: list[str]) -> list[tuple[str, bool]]:
    """The files an in-place compressor rewrites (all of a folder with -r): none with a flag
    that only reads, nor when an output option keeps them (bgzip -o, and zstd or unzstd -o
    without --rm); and the file the output option names."""
    operands, options = _split_arguments(args, COMPRESSORS[name])
    outputs = [value for key, value in options.items() if key in OUTPUT_OPTIONS.get(name, ()) and value]
    if name != "bgzip":  # zstd reads -o=FILE as FILE
        outputs = [value[1:] if value.startswith("=") else value for value in outputs]  # Python 3.8's str has no method to remove a prefix
    written = [(value, False) for value in outputs if value]
    keeps_inputs = bool(written) and (name == "bgzip" or "--rm" not in options)
    if keeps_inputs or any(key in READ_ONLY_FLAGS and value is None for key, value in options.items()):
        return written
    recursive = "-r" in options or "--recursive" in options
    return [(operand, recursive) for operand in operands if operand != "-"] + written


def _sed_targets(args: list[str]) -> list[str]:
    """The files sed -i or --in-place rewrites: the operands after the script (which is the
    first operand unless -e, -f, --expression or --file gives it)."""
    in_place, scripted, operands = False, False, []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            operands += args[i:]
            break
        if arg.startswith("--"):
            key, equals, _ = arg.partition("=")
            in_place = in_place or key == "--in-place"
            scripted = scripted or key in ("--expression", "--file")
            if key in ("--expression", "--file", "--line-length") and not equals:
                i += 1
        elif arg.startswith("-") and arg != "-":
            for n, letter in enumerate(arg[1:], 1):
                if letter == "i":  # -i[SUFFIX]: the rest of the word is the suffix
                    in_place = True
                    break
                if letter in "efl":  # the rest of the word, or else the next word, is the value
                    scripted = scripted or letter != "l"
                    i += 0 if arg[n + 1:] else 1
                    break
        else:
            operands.append(arg)
    if not in_place:
        return []
    return operands if scripted else operands[1:]


def _tar_targets(args: list[str]) -> list[str]:
    """Where tar -x (--extract, --get) extracts: each -C or --directory folder, taken one after
    the other, else the working folder. Nothing without -x, or with -O (--to-stdout)."""
    extract, to_stdout, folders = False, False, []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            break
        if arg.startswith("--"):
            key, equals, value = arg.partition("=")
            extract = extract or key in ("--extract", "--get")
            to_stdout = to_stdout or key == "--to-stdout"
            if key == "--directory":
                if not equals:
                    value, i = (args[i] if i < len(args) else ""), i + 1
                folders.append(value)
            continue
        old_style = i == 1 and not arg.startswith("-")  # tar xzf a.tar.gz: values follow in order
        if not old_style and (not arg.startswith("-") or len(arg) < 2):
            continue
        letters = arg if old_style else arg[1:]
        for n, letter in enumerate(letters):
            extract = extract or letter == "x"
            to_stdout = to_stdout or letter == "O"
            if letter not in TAR_VALUE_LETTERS:
                continue
            if old_style or not letters[n + 1:]:
                value, i = (args[i] if i < len(args) else ""), i + 1
            else:
                value = letters[n + 1:]
            if letter == "C":
                folders.append(value)
            if not old_style:
                break
    if not extract or to_stdout:
        return []
    targets: list[str] = []
    for value in folders:
        targets.append(os.path.join(targets[-1], value) if targets else value)
    return targets or ["."]


def _unzip_targets(args: list[str]) -> list[str]:
    """Where unzip extracts: -d DIR, else the working folder. Nothing in the modes that only
    list, test or print (-l, -t, -v, -z, -Z, and -c and -p to stdout)."""
    destination = "."
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg.startswith("--") or not arg.startswith("-") or len(arg) < 2:
            continue
        for n, letter in enumerate(arg[1:], 1):
            if letter in "lptvczZ":
                return []
            if letter in "Pd":  # the rest of the word, or else the next word, is the value
                value = arg[n + 1:]
                if not value:
                    value, i = (args[i] if i < len(args) else ""), i + 1
                destination = value if letter == "d" else destination
                break
    return [destination or "."]


def _option_pairs(args: list[str], takes_value: set[str]) -> list[tuple[str, str | None]]:
    """Every (option, value or None) in args, in order and with repeats, up to --."""
    pairs: list[tuple[str, str | None]] = []
    i = 0
    while i < len(args) and args[i] != "--":
        if args[i].startswith("-") and args[i] != "-":
            found, i = _parse_option(args, i, takes_value)
            pairs += found
        else:
            i += 1
    return pairs


def _wget_targets(args: list[str]) -> list[str]:
    """What wget writes: the -O file and the -P folder, else the working folder; nothing with -O -."""
    pairs = _option_pairs(args, {"-O", "--output-document", "-P", "--directory-prefix"})
    documents = [value or "" for key, value in pairs if key in ("-O", "--output-document")]
    prefixes = [value or "" for key, value in pairs if key in ("-P", "--directory-prefix")]
    if "-" in documents:
        return []  # written to stdout
    return documents + prefixes or ["."]


def _curl_targets(args: list[str]) -> list[str]:
    """What curl writes: each -o file, and with -O the working folder (or --output-dir)."""
    pairs = _option_pairs(args, {"-o", "--output", "--output-dir"})
    folder = next((value for key, value in reversed(pairs) if key == "--output-dir" and value), "")
    files = [os.path.join(folder, value) for key, value in pairs
             if key in ("-o", "--output") and value and value != "-"]
    if any(key in ("-O", "--remote-name", "--remote-name-all") for key, _ in pairs):
        files.append(folder or ".")
    return files


def _targets(name: str, args: list[str], folder: str, reading: list | None = None) -> tuple:
    """The paths a command deletes, moves or writes, each with whether a protected place
    inside the path counts too; for a copy, each (source, where it lands, whether the source is
    on another machine); and the names that patterns among a copy's sources were read as (see
    _copy_targets), when reading is the call's budget (see _pattern_names)."""
    if name == "shred":  # the values of -n and -s are no files
        return [(arg, True) for arg in _split_arguments(args, SHRED_OPTIONS)[0]], [], {}
    if name in DELETERS:
        return [(arg, True) for arg in _operands(args)], [], {}
    if name == "find":
        return [(arg, True) for arg in _find_targets(args)], [], {}
    if name in ("mv", "cp", "install", "ln"):
        return _copy_targets(name, args, folder, reading)
    if name == "rsync":
        return _rsync_targets(args, folder, reading)
    if name in COMPRESSORS:
        return _compressor_targets(name, args), [], {}
    paths: list[str] = []
    if name == "truncate":  # the values of -s and -r are no files to write
        paths = _split_arguments(args, TRUNCATE_OPTIONS)[0]
    elif name == "tee":
        paths = _operands(args)
    elif name == "dd":
        paths = [arg.split("=", 1)[1] for arg in args if arg.startswith("of=")]
    elif name == "sed":
        paths = _sed_targets(args)
    elif name == "tar":
        paths = _tar_targets(args)
    elif name == "unzip":
        paths = _unzip_targets(args)
    elif name == "wget":
        paths = _wget_targets(args)
    elif name == "curl":
        paths = _curl_targets(args)
    return [(path, False) for path in paths], [], {}


def _runs_snakemake(name: str, args: list[str]) -> bool:
    """Whether the command is snakemake, python -m snakemake, or launch.py (run directly or by python)."""
    if name in ("snakemake", "launch.py"):
        return True
    if not PYTHON.match(name):
        return False
    skip = False
    for n, arg in enumerate(args):
        if skip:
            skip = False
        elif arg in ("-W", "-X"):  # python options that take a value
            skip = True
        elif arg == "-m":
            return args[n + 1:n + 2] == ["snakemake"]
        elif arg.startswith("-m"):
            return arg[2:] == "snakemake"
        elif not arg:
            continue  # a substitution that prints nothing (args are read as in _command_reason)
        elif not arg.startswith("-"):
            return os.path.basename(arg) == "launch.py"
        elif arg.startswith("-c"):
            return False  # python -c runs inline code
    return False


def _deleting_flag(args: list[str]) -> str | None:
    """The Snakemake flag in args that deletes outputs, also when abbreviated."""
    for arg in args:
        key = arg.split("=", 1)[0]
        for flag, shortest in SNAKEMAKE_DELETES:
            if key.startswith(shortest) and flag.startswith(key):
                return flag
    return None


def _command_reason(words: list[str], folders: list[str] | None, forms: list[tuple[str, list[str]]],
                    scripts: list[str], budget: list, fresh: bool = True, nested: list | None = None) -> str | None:
    """Why the simple command words must be blocked, or None. folders are those bash may run it in,
    None when unknown (see _check); fresh as in _check, and nested the memo that _check takes as parent."""
    name, args = os.path.basename(words[0]), words[1:]
    if name in SHELLS or name in ("source", "."):
        has_c, rest = _shell_operands(args)
        rest = list(itertools.dropwhile(_substituted, rest))  # see _command_words
        if has_c and name in SHELLS:
            return _check(rest[0], _new_shell(folders), forms, scripts, budget, fresh, nested)[0] if rest else None
        for expanded in _expand_words(rest, budget):  # bash's words, then a single brace count's (see _expand_words)
            called = [_unsubstituted(word) for word in expanded]
            if called and os.path.basename(called[0]) in scripts and "--run" in called[1:]:
                return CLEANUP_MESSAGE.format(name=os.path.basename(called[0]))
        return None
    reading = budget if fresh and folders is not None and len(folders) == 1 else None
    for expanded in _expand_words(args, budget):  # bash's words, then a single brace count's (see _expand_words)
        flags = [_unsubstituted(arg) for arg in expanded]  # read like the command name (see _command_words)
        if name in scripts and "--run" in flags:
            return CLEANUP_MESSAGE.format(name=name)
        flag = _deleting_flag(flags) if _runs_snakemake(name, flags) else None
        if flag:
            return SNAKEMAKE_MESSAGE.format(flag=flag)
        for folder in [None] if folders is None else folders:
            targets, landings, groups = _targets(name, expanded, folder or os.sep, reading)
            for target, contains in dict.fromkeys(targets):  # each once: a repeated one reads the disk again
                reason = _checked_reason(target, folder, forms, contains, budget)
                if reason:
                    return reason
            for source, landing, remote in dict.fromkeys(landings):
                reason = _landing_reason(source, landing, folder, forms, remote)
                if reason:
                    return reason
            for (head, destination, whole), names in groups.items():
                reason = _names_reason(head, names, destination, whole, folder or os.sep, forms, budget)
                if reason:
                    return reason
    return None


def _checked_reason(target: str, folder: str | None, forms: list[tuple[str, list[str]]], contains: bool,
                    budget: list) -> str | None:
    """_target_reason, read once a hook call for each target, folder and kind: budget[3] holds
    those already allowed (the disk does not change while the guard checks). An absolute target
    reads the same from every folder; a relative one from an unknown folder (None) is blocked."""
    absolute = _absolute(target)
    if folder is None and target and not absolute:
        return FOLDER_MESSAGE.format(target=target, limit=CANDIDATE_LIMIT)
    key = (target, os.sep if absolute or folder is None else folder, contains)
    if key in budget[3]:
        return None
    reason = _target_reason(target, key[1], forms, contains)
    if reason is None:
        budget[3].add(key)
    return reason


def _repeats(items: list) -> bool:
    """Whether the commands hold a loop or a function definition (REPEATS, or the empty ( ) of
    name() { ...; }): their commands can run again later, after other commands."""
    for n, item in enumerate(items):
        if item == "(" and items[n + 1:n + 2] == [")"]:
            return True
        if not isinstance(item, str) and not REPEATS.isdisjoint(item[0]):
            return True
    return False


def _readings(command: str):
    """Each reading of command (see _prepare) with its commands (see _simple_commands), the plain one first.

    Inside `...` the guard cannot always tell what bash reads. bash turns \\\\ into \\ before it
    reads the text, ends a quote with the nested \\`...\\` that holds it, and takes a comment on
    past an escaped backtick; and a << before a `...` may be no here-document at all (an arithmetic
    shift), or have a longer word than the guard reads. So where a quote is open at a closing
    backtick, a here-document waits at a newline inside a `...`, or a ( , $( , case or ) in a `...`
    reaches past its closing backtick, the command is read every way that _prepare and
    _simple_commands know, a reading that gives the same commands as an earlier one left out.
    _check blocks the command when any reading blocks it. A reading can only add a block, never
    take one away, so a harmless command of these kinds may be blocked.

    A $( ) or `...` inside double quotes runs commands as well. The plain reading keeps it as text, as
    before; the readings with substitute (see _prepare) read it as a substitution, each with the parts
    above that its own text asks for. Both are needed: read as a substitution, it can hide lines that bash
    runs (a << in $(( )) or a longer here-document word that the guard takes for a body, a case pattern's
    ) taken for its end), which the plain reading still checks.
    """
    seen: dict = {False: set(), True: set()}  # what the readings without and with substitute have seen
    done: list = []
    given: list = []
    todo = [PLAIN]
    while todo:
        done.append(todo[0])
        items = _simple_commands(command, todo[0], seen[todo[0][3]])
        if items not in given:
            given.append(items)
            yield todo[0], items
        todo = [(strict, inside, hard, substitute)
                for substitute in ((False, True) if "substitution" in seen[False] else (False,))
                for strict in ((False, True) if "quote" in seen[substitute] else (False,))
                for inside in ((0, 1, 2) if "heredoc" in seen[substitute] else (0,))
                for hard in ((False, True) if "open" in seen[substitute] else (False,))
                if (strict, inside, hard, substitute) not in done]


def _check(command: str, places: list | None, forms: list[tuple[str, list[str]]], scripts: list[str],
           budget: list, fresh: bool = True, parent: list | None = None) -> tuple[str | None, list | None]:
    """Why command must be blocked (or None), and the places bash may be in after it: the first reason
    found under any of its readings (see _readings), and the places after every one of them.

    Each reading starts with the brace budget (budget[0]) that the call had here, so that no reading is left
    the fallback of _brace_fallback by the readings before it; afterwards budget[0] holds what the plain
    reading left. budget[6] is the same count, spent as when one count served every reading: the readings
    without substitute spend it in turn and it is never restored, so a word is also checked as the globs of
    _brace_fallback wherever that one count had run out (see _expand_braces). A reading with substitute, which
    that count never served, starts with what budget[6] held before the readings, as the plain reading does,
    and hands nothing on.

    parent is given for a command nested in a reading (eval, sh -c, a body fed to a shell): the memo of the
    _check that made that reading, [the nested commands its readings have allowed so far, whether that reading
    has substitute]. Besides the disk, which does not change while the guard checks, the check of a nested
    command depends only on its text, fresh, the places it starts from and what the call has spent and read
    by then: budget[0], [1], [4] and [6], the listings of budget[2] and the functions of budget[5] (these two
    only grow, so their sizes tell them); budget[3] only spares reading the disk again. A reading with
    substitute takes the result of an earlier check of the same command when all of these were the same and
    that check allowed it, and the brace budgets it left (it cannot have changed the others, or they would
    differ now): that is what checking it again gives. Where the readings read the same commands up to it,
    the work thus does not double at every level of nested shells; where they do not (a brace word in a $( )
    inside double quotes, which only a reading with substitute expands), it doubles, until the deadline (see
    DEADLINE_SECONDS). A reading without substitute checks every nested command itself, as before. A place's
    folder stack is told by its identity (see _bounded): the places are kept with the result, so that no
    other stack takes that identity. The memo is read here, not in a function between, so that a nested
    command costs two frames of Python's stack (_check_items, _check), three through sh -c."""
    if parent is not None:
        key = (command, fresh, None if places is None else tuple((folder, id(stack)) for folder, stack in places),
               budget[0], budget[1], len(budget[2]), budget[4][0], len(budget[5]), budget[6])
        if parent[1] and key in parent[0]:
            _, after, budget[0], budget[6] = parent[0][key]
            return None, after
    after = None
    start = plain = budget[0]
    shared = budget[6]
    nested: list = [{}, False]  # the memo of this command's readings (see parent above)
    for n, (reading, items) in enumerate(_readings(command)):
        budget[0] = start
        if reading[3]:
            spent, budget[6] = budget[6], shared
        nested[1] = reading[3]
        reason, reached = _check_items(items, places, forms, scripts, budget, fresh, nested)
        if reason:
            return reason, reached
        if reading[3]:
            budget[6] = spent
        plain = plain if n else budget[0]
        after = _union(after, reached) if n else reached
    budget[0] = plain
    if parent is not None:
        parent[0][key] = (places, after, budget[0], budget[6])
    return None, after


def _check_items(items: list, places: list | None, forms: list[tuple[str, list[str]]], scripts: list[str],
                 budget: list, fresh: bool, nested: list | None = None) -> tuple[str | None, list | None]:
    """Why items, the commands of one reading of a command, must be blocked (or None), and the places
    bash may be in after them.

    places are the (folder, folder stack) pairs that bash may be in (see _change_folder), None when
    more than CANDIDATE_LIMIT are possible. Each command is checked from each of their folders; from
    unknown places, a relative path that it deletes or writes is blocked. cd, pushd and popd are
    followed in text order, wherever they are. Where bash may not run one in the shell itself (it
    is piped or run after &, or inside a compound command that is), may not run it at all (after
    ||, after a command before && that may fail, through a wrapper, in a branch, loop body, case body
    or function body, with a redirection that can fail, on its own or on the closer of a compound
    command around it, or where a function has its name) or may fail (see _change_folder), the place
    before it stays possible too. One
    inside ( ) or a substitution stays there; eval shares the places, a new shell starts from their
    folders with an empty stack.

    budget is what the whole hook call may still spend, and what it has read: budget[0] the words
    brace expansion may make (see BRACE_WORK_LIMIT), budget[1] the names pattern reading may
    compare (see NAMES_LIMIT), budget[2] the folders it has listed (and where each spelling of one
    leads), budget[3] the targets already checked and allowed (see _checked_reason), and budget[4]
    the folders that the symlink checks of _names_reason may still read, budget[5] the names
    that the call has defined as functions so far (name() or function name): a cd, pushd or popd
    after one of these may run the function, in a shell that bash -c starts too, and budget[6] the
    words brace expansion may make as one count for every reading without substitute (see _check).
    fresh says that the files on disk are still those the command will meet and that the guard is sure of bash's
    folder: before it in the call, nothing has run but plain cd, pushd and popd commands, each of
    them sure (bash runs the builtin in the shell itself, takes its options, cannot fail on a
    redirection, and the guard follows it exactly: see the module docstring), joined by ;, && or
    newlines, and after them bash is in one folder (a cd -P through a symlink leaves two spellings);
    and no loop or function holds it (see _pattern_names). nested is _check's memo for the commands nested in
    this reading (see parent in _check).
    """
    fresh = fresh and not _repeats(items)
    saved: list = []  # the places at each "(" and "$(" still open: a cd inside stays there
    # the places at each GROUP still open: bash runs it in a subshell, or in the shell (lastpipe), or skips it
    grouped: list = []
    last_ok = False  # the command before surely succeeded: a cd, pushd or popd that the guard follows exactly
    defined = budget[5]
    for n, item in enumerate(items):
        if isinstance(item, str):  # a parenthesis, or where a compound command starts or ends
            fresh = last_ok = False
            if item in ("(", "$("):
                saved.append(places)
            elif item == GROUP:
                grouped.append(places)
            elif item == ")" and saved:
                places = saved.pop()
            elif item == GROUP_END and grouped:  # bash may have run it in a subshell, or skipped it
                places = _union(grouped.pop(), places)
            continue
        raw, writes, bodies, _, shell, sure, chained = item
        folders = None if places is None else list(dict.fromkeys(folder for folder, _ in places))
        for target in dict.fromkeys(word for expanded in _expand_words(writes, budget) for word in expanded):
            for folder in [None] if folders is None else folders:
                reason = _checked_reason(target, folder, forms, False, budget)
                if reason:
                    return reason, places
        if bodies and _feeds_shell(items, n):  # bash <<EOF, or cat <<EOF | bash
            for body in bodies:
                reason = _check(body, _new_shell(folders), forms, scripts, budget, fresh, nested)[0]
                if reason:
                    return reason, places
        words, chdir, wrapped = _command_words(raw)
        lead = raw[:len(raw) - len(words)]  # the reserved words, assignments and wrappers before it
        moves = bool(words) and words[0] in ("cd", "pushd", "popd")
        if raw and items[n + 1:n + 3] == ["(", ")"]:
            defined.add(raw[-1])  # name(): it defines a function and runs nothing
        if lead:  # function name
            defined.update(raw[at + 1] for at, word in enumerate(lead[:len(raw) - 1]) if word == "function")
        # bash surely runs it, in the shell itself, as the builtin, and no redirection can make it fail
        certain = (shell and sure and not wrapped and (last_ok or not chained) and UNSURE_WORDS.isdisjoint(lead)
                   and all(target == "/dev/null" for target in writes)
                   and not (defined and words and (words[0] in defined or not defined.isdisjoint(lead))))
        reason, followed = None, False
        if moves:
            places, followed = _moved(words[0], words[1:], places, certain)
        elif words and words[0] == "eval":  # eval runs its words in this shell, so its cd carries on
            reason, after = _check(" ".join(words[1:]), places, forms, scripts, budget, fresh, nested)
            places = after if certain else _union(places, after)
        elif words:
            if chdir and (folders is not None or _absolute(chdir)):  # env -C, sudo -D or conda run --cwd
                folders = list(dict.fromkeys(_resolve(chdir, folder) for folder in folders or [os.sep]))
            reason = _command_reason(words, folders, forms, scripts, budget, fresh, nested)
        last_ok = moves and followed and certain
        # names are read from one folder: not while a cd -P has left two spellings of it
        fresh = fresh and last_ok and not lead and not bodies and places is not None and len(places) == 1
        if reason:
            return reason, places
    return None, places


def check_bash(command: str, cwd: Path, roots: list[Path], cleanup_scripts: list[str]) -> str | None:
    """Why the Bash command must be blocked, or None to allow it: DEPTH_MESSAGE when it nests deeper
    than Python's stack allows (several hundred levels of eval or bash -c)."""
    _holds_run_record.cache_clear()
    _outputs_below.cache_clear()
    _enters.cache_clear()
    _shortens.cache_clear()
    scripts = [os.path.basename(name) for name in cleanup_scripts]
    try:
        return _check(command, [(os.path.abspath(str(cwd)), None)], _root_forms(roots), scripts,
                      [BRACE_WORK_LIMIT, NAMES_LIMIT, {}, set(), [SEARCH_BUDGET], set(), BRACE_WORK_LIMIT])[0]
    except RecursionError:
        return DEPTH_MESSAGE


# ------------------------------------------------------------------ the hook

def _allow(problem: str) -> tuple[int, str, str]:
    """Allow the call after a problem with the hook's own input: one line, never a traceback."""
    return 0, "", f"guard: {problem}; allowing the call"


def _parse_args(argv: list[str]) -> tuple[list[str], bool]:
    cleanup_scripts, reminder = [], False
    args = iter(argv)
    for arg in args:
        if arg == "--config-reminder":
            reminder = True
        elif arg == "--cleanup-script":
            name = next(args, "")
            if name:
                cleanup_scripts.append(os.path.basename(name))
    return cleanup_scripts, reminder


def _remind(tool_input: dict) -> tuple[int, str, str]:
    file_path = tool_input.get("file_path")
    if not isinstance(file_path, str):
        return _allow("the tool input has no file_path")
    if file_path.endswith((".yaml", ".yml")):
        context = REMINDER.format(file=file_path)
        return 0, json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse",
                                                     "additionalContext": context}}), ""
    return 0, "", ""


def main(argv: list[str]) -> tuple[int, str, str]:
    """The hook's answer: its exit status, and what it writes to stdout and to stderr."""
    cleanup_scripts, reminder = _parse_args(argv)
    try:
        payload = json.loads(sys.stdin.buffer.read())
    except ValueError:
        return _allow("the hook input is not JSON")
    tool_input = payload.get("tool_input") if isinstance(payload, dict) else None
    if not isinstance(tool_input, dict):
        return _allow("the hook input has no tool_input")
    if reminder:
        return _remind(tool_input)
    tool = payload.get("tool_name")
    if tool == "Bash":
        command = tool_input.get("command")
        if not isinstance(command, str):
            return _allow("the Bash call has no command")
        cwd = payload.get("cwd")
        folder = cwd if isinstance(cwd, str) and cwd else os.getcwd()
        reason = check_bash(command, Path(folder), load_roots(), cleanup_scripts)
    elif tool in ("Edit", "Write"):
        file_path = tool_input.get("file_path")
        if not isinstance(file_path, str) or not file_path:
            return _allow("the tool input has no file_path")
        reason = check_path(Path(file_path), load_roots())
    else:
        return _allow(f"the guard does not check {tool!r} calls")
    return (0, "", "") if reason is None else (2, "", reason)


def _expire(signum: int, frame: object) -> None:
    """The alarm of run: DEADLINE_MESSAGE on stderr, then exit 2, at once and wherever the check is. It
    raises nothing: a handler of the guard's own errors could take an exception, and Python prints and
    drops one raised inside a finalizer (a __del__, a generator's close)."""
    try:
        os.write(2, (DEADLINE_MESSAGE + "\n").encode())
    finally:
        os._exit(2)


def run(argv: list[str], seconds: float = DEADLINE_SECONDS) -> int:
    """The hook: main's answer, or DEADLINE_MESSAGE and exit 2 when main has not given one seconds after
    the start.

    The alarm is set before stdin is read and taken off before anything is written. At the deadline its
    handler (_expire) writes the message and ends the process itself, so that nothing in the check can
    take the deadline. Where Python has no signal.setitimer (Windows), the call is checked without a
    deadline. Any other error in main allows the call, with one "guard:" line on stderr."""
    timed = hasattr(signal, "setitimer")
    try:
        if timed:
            signal.signal(signal.SIGALRM, _expire)
            signal.setitimer(signal.ITIMER_REAL, seconds)
        try:
            status, out, err = main(argv)
        finally:
            if timed:
                signal.setitimer(signal.ITIMER_REAL, 0)
    except Exception as exc:  # noqa: BLE001 (a hook must never break the session: allow the call)
        status, out, err = _allow(f"internal error {exc!r}")
    if out:
        print(out)
    if err:
        print(err, file=sys.stderr)
    return status


if __name__ == "__main__":
    sys.exit(run(sys.argv[1:]))

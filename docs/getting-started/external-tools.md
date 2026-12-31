# Licensed and external tools

Three tools are not installed by conda: InterProScan, which every run needs, and the optional
GeneMark-ES and SignalP 6. You obtain them yourself, and FunFlux calls them from its own
environments. Install InterProScan before the first run. For each tool, this page explains how to
obtain and install it, how FunFlux runs it and what happens without it.

| Tool | Needed | Licence | Config keys | Without it |
|---|---|---|---|---|
| [GeneMark-ES](#genemark-es) | optional | free for academic, non-profit and US government users; the key expires one year after download | `directories.genemark_dir`, `parameters.genemark.mode` | funannotate predict runs without GeneMark-ES |
| [SignalP 6](#signalp-6) | optional, off by default | DTU: download page for academic users, others contact DTU | `files.signalp6_archive`, `parameters.signalp6.*` | no secretome annotation |
| [InterProScan](#interproscan) 5.78-109.0 | required | Apache-2.0 | `files.iprscan` | the run stops: InterProScan cannot be switched off |

The licences of GeneMark-ES and SignalP 6 limit who may use them freely, and so do two of the
databases InterProScan searches in every run: commercial users of PROSITE pay a yearly licence fee,
and SMART is free for academic users only. The licence terms in full are on
[Licensing](../about/licensing.md).

The optional AMR screen, also called the resistance-mutation screen, runs ChroQueTas. ChroQueTas
is not installed by conda either, and its licence allows non-commercial use only. You do not
download it yourself. With `parameters.amr.chroquetas: on`, the workflow downloads it at run time,
as described in [ChroQueTas and the FungAMR database](databases.md#chroquetas).

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **self-training gene finder** | a gene finder that learns its parameters from the genome it annotates, with no stored model; GeneMark-ES works this way |
    | **licence key** | the file `~/.gm_key` that GeneMark-ES needs; it expires one year after download, and an expired key stops the run at `genemark_check`, before gene prediction |
    | **secretome** | the predicted secreted proteins, which funannotate annotate lists from the SignalP 6 result in `annotations.secretome.txt`; none without SignalP 6 |
    | **model weights** | the trained numbers that make up a model, such as a SignalP 6 model |
    | **Sec/SPI** | signal peptides of the Sec pathway, cleaved by signal peptidase I; with `--organism eukarya`, SignalP 6 predicts only these |
    | **pin file** | the file `<name>.linux-64.pin.txt` beside each environment file: the exact package builds FunFlux v2 was tested with, installed without solving dependencies |
    | **`--conda-prefix`** | the Snakemake option naming the folder the conda environments are built in, instead of `.snakemake/conda/` in the launch folder; several clones or users can share it |
    | **lookup service** | the EBI online service that returns InterProScan matches already computed for known proteins; it receives checksums, not sequences. It did not answer InterProScan 5 in November 2026, and FunFlux does not ask it |

## GeneMark-ES { #genemark-es }

GeneMark-ES is a self-training gene finder that funannotate predict adds to AUGUSTUS, SNAP and
GlimmerHMM. It is optional, and FunFlux uses it only when you name an installation.

### Licence and installation

GeneMark-ES is free ("royalty free") for academic and non-profit institutions and US government
agencies. Other users must contact the GeneMark team for a licence. Download the program and the
licence key from <https://genemark.bme.gatech.edu/license_download.cgi>. In October 2026, the
download for 64-bit Linux was GeneMark-ES/ET/EP+ 4.73.

The licence is valid for one year from the date of download, and the date of the key file does not
tell when it expires. A key file dated January 2026 worked in July and had expired in October.

Unpack the program, for example into `/path/to/gmes_linux_64_4`, and follow its `INSTALL` file:

```bash
gunzip gm_key.gz
cp gm_key ~/.gm_key
cd /path/to/gmes_linux_64_4
perl change_path_in_perl_scripts.pl "/usr/bin/env perl"
```

The last command makes GeneMark's Perl scripts start the first `perl` on the `PATH` instead of
`/usr/bin/perl`. This matters because funannotate predict starts `gmes_petap.pl` as a program, so
the first line of the script chooses the Perl. Once the command has run, FunFlux runs GeneMark-ES
with the Perl 5.32.1 of its `funannotate` environment. That environment contains the Perl modules
the `INSTALL` file lists, so nothing has to be installed from CPAN. Without the command,
GeneMark-ES runs with the computer's `/usr/bin/perl`, which often lacks those modules.

The key must be `~/.gm_key` in the home folder of the account that runs Snakemake and its jobs. On
a cluster, it must be in the home folder that the compute nodes see, as described in
[The GeneMark-ES key](../reference/running.md#cluster-genemark). Do not commit or share the key
file.

```yaml
directories:
  genemark_dir: /path/to/gmes_linux_64_4   # absolute path, holds gmes_petap.pl
parameters:
  genemark:
    mode: auto     # auto: use GeneMark-ES when genemark_dir is set; off: never
```

With GeneMark-ES enabled, the run stops before any job starts when `genemark_dir` is not an
absolute path, when `gmes_petap.pl` is missing from it or not executable, or when `~/.gm_key` does
not exist. Whether the key has expired is checked later, before gene prediction starts, as the
next section describes.

### The licence check before gene prediction

`gmes_petap.pl`, the program funannotate starts, checks only that the key file exists. The key
itself is checked by `gmhmme3`, the gene finder of GeneMark-ES, when funannotate predict reaches
it, partway through the run. funannotate predict then fails with `Your license period has ended`.
Rule `genemark_check` makes this failure show before the prediction starts. It runs once per sample,
after repeat masking, and funannotate predict waits for its result. It makes two tests:

1. **The key test**, about a second. It runs `<genemark_dir>/gmhmme3 -v`. `gmhmme3` checks the
   key as it starts, before it reads any input. The command names no sequence file, so with a
   valid key `gmhmme3` then stops with `gmhmme3 : error, sequence file's name is not provided`.
   This answer is expected: it means that the key passed.
2. **The test run**, about a minute. It starts GeneMark-ES the way funannotate does, with the
   options funannotate uses, on the first 200,000 bytes of the masked genome
   (`04.annotation/{sample}/contigs_mask.fasta`). It finds what the key test cannot, such as a
   Perl module that GeneMark-ES needs and does not find.

FunFlux reads the output of both tests the same way:

| GeneMark-ES output | FunFlux |
|---|---|
| contains `License key` or `license period has ended`: no key, a damaged key or an expired key | stops: `[FunFlux] ERROR genemark_check <sample>: GeneMark-ES refused to run because of its licence key (<home>/.gm_key): '<GeneMark's line>'. The key is missing, damaged or expired (a key is valid for one year from its download), ...`; the message says how to install a new key |
| contains `Key has`, `Key was rejected` or `Required key` | stops: `[FunFlux] ERROR genemark_check <sample>: GeneMark-ES stopped with the message '<GeneMark's line>'. This is the operating system's message for a security key that is missing, expired, revoked or rejected, not GeneMark's licence check: ...` |
| contains "can't locate" or "bad interpreter" | stops: `[FunFlux] ERROR genemark_check <sample>: GeneMark-ES could not start from <genemark_dir>: the Perl named in the first line of gmes_petap.pl (GeneMark ships it as /usr/bin/perl, the computer's own) is missing or lacks a Perl module GeneMark needs. ...`; the message names `change_path_in_perl_scripts.pl` as the fix |
| contains "command not found" or "no such file" | stops: `[FunFlux] ERROR genemark_check <sample>: GeneMark-ES could not start from <genemark_dir> (a program or a file is missing). See <log>.` |
| contains `remaining in the license period`, in the key test | warns and continues: `[FunFlux] WARNING genemark_check <sample>: GeneMark-ES accepted its licence key (<home>/.gm_key) but says '<time left> remaining in the license period'. The run goes on. ...` |
| another error in the test run | continues, because the slice may be too short to train on; `genemark_check.txt` records the exit status |
| no error | continues; `genemark_check.txt` reads `Licence key: accepted by gmhmme3.` and `GeneMark-ES ran on the test slice.` |

The check looks for these phrases, not for the word "license" alone. A key that nears the end of
its licence period still works, so GeneMark's line `... remaining in the license period.` only
gives a warning. Renew the key before the period ends. `Key has expired`, `Key has been revoked`,
`Key was rejected by service` and `Required key not available` are the operating system's
standard messages for security keys. GeneMark's own key check prints only the `License key` and
`license period` messages. A system message means that the computer refused GeneMark-ES a file or
a service, for example because the login ticket that gives access to a network drive has expired.

When `gmhmme3 -v` gives neither its usual answer nor one of the texts above, for example in a
newer GeneMark-ES that words its answer differently, the test run decides, and
`genemark_check.txt` says so.

The check therefore stops the run only when GeneMark-ES cannot use its key or cannot start.
`genemark_check.txt` is written to `04.annotation/{sample}/`, and the output of both tests to
`logs/genemark_check_{sample}.log`. After a stop, put the new key in `~/.gm_key` and start the same
command again. The check then runs again, because a failed check leaves no result.

### Without GeneMark-ES

With `genemark_dir` empty or `mode: off`, there is no `genemark_check` job, and funannotate predict
runs without GeneMark-ES. Rule `funannotate_prediction` clears `GENEMARK_PATH` and limits `PATH` to
the funannotate environment plus `/usr/bin` and `/bin`, so a GeneMark-ES installed elsewhere is not
picked up. FunFlux v2 was tested with GeneMark-ES on, and with `mode: off` on one public genome, as
reported in [Validation on public genomes](../about/validation.md#gene-finders).

## SignalP 6 { #signalp-6 }

SignalP 6 finds signal peptides in the predicted proteins, and funannotate annotate turns its
result into the secretome annotation,
`04.annotation/{sample}/funannotate/annotate_misc/annotations.secretome.txt`. SignalP 6 is
optional and off by default.

### Licence and download

The SignalP 6 page of DTU, <https://services.healthtech.dtu.dk/services/SignalP-6.0/>, states:
"There is a download page for academic users; other users are requested to contact DTU Health
Technology Software Package Manager". DTU offers version 6.0i as two packages, `fast` and
`slow_sequential`. FunFlux never downloads SignalP and contains no DTU address. It installs the
archive you name.

`parameters.signalp6.mode` chooses the model that SignalP 6 runs, and so the model that the
archive must hold:

| `parameters.signalp6.mode` | Model the archive must hold | Notes; speed and memory from the SignalP README |
|---|---|---|
| `off` (default) | none | |
| `fast` | `distilled_model_signalp6.pt` | a smaller model that approximates the full one; the DTU package `fast` holds only this model; the mode FunFlux v2 was tested with |
| `slow` | `ensemble_model_signalp6.pt` | the full model, run in parallel; needs more than 14 GB of RAM |
| `slow-sequential` | `sequential_models_signalp6` | the full model, run sequentially: the memory of `fast`, 6 times slower |

FunFlux looks for the model in `models/` and in `signalp/model_weights/` of the archive.

```yaml
files:
  signalp6_archive: /path/to/signalp-6.0i.fast.tar.gz   # absolute path
parameters:
  signalp6:
    mode: fast
    archive_sha256:          # optional: the 64-character checksum, the first field sha256sum <archive> prints
    torch_num_threads: 8     # threads of each signalp6_annotation job, at most resources.threads
    batch_size: 10           # proteins per batch (--bsize)
```

With a mode other than `off`, the run stops before any job starts when `signalp6_archive` is empty,
not an absolute path, or not a readable file. With any mode, it also stops there when
`archive_sha256` is set but is not 64 hexadecimal characters.

### How FunFlux installs it

FunFlux installs SignalP 6 from your archive once per output folder, and then runs it once per
sample. The two steps appear in the log under these names:

1. `install_signalp6` runs once per output folder, before the first SignalP job. It checks the
   archive against `archive_sha256` when that is set, and refuses an archive with absolute paths,
   `..` or links in it. It then checks that the model of the chosen mode is there. It unpacks
   SignalP 6, the program and its model weights, into `00.resources/signalp6/package/` (1.6 GB
   with the fast model), with nothing fetched from the internet. It checks that SignalP 6 runs
   from there with the Python 3.10 and PyTorch 1.13.1 (for CPU) of the `signalp6` conda
   environment, and records what it installed in `00.resources/signalp6/installation.json`.
2. `signalp6_annotation` runs once per sample. It runs SignalP 6 from
   `00.resources/signalp6/package/` on the predicted proteins with `--organism eukarya`, the
   chosen `--mode`, `torch_num_threads` and `batch_size` (`--bsize`), and writes the result to
   `04.annotation/{sample}/signalp6/prediction_results.txt`. `--organism eukarya` limits the
   prediction to the Sec/SPI signal peptides of eukaryotes.

The installation log is `logs/install_signalp6.log`, and its errors start with
`SignalP 6 installation failed:`. The package inside the 6.0i `fast` archive reports version
`6.0h`, and that is what `installation.json` records.

### Where SignalP 6 is installed

SignalP 6 is installed into the output folder only, in `00.resources/signalp6/package/`, and the
SignalP jobs of that output folder run it from there. The `signalp6` conda environment supplies
Python and PyTorch, and FunFlux installs nothing into it. So:

- runs that share one `--conda-prefix`, at the same time or one after the other, cannot change
  each other's SignalP 6;
- a conda environment that Snakemake builds again, after a FunFlux update or with another
  `--conda-prefix`, does not take SignalP 6 with it, so no SignalP job stops for that reason;
- each output folder holds its own copy, 1.6 GB with the fast model.

When the installation in an output folder is missing or incomplete, for example after
`00.resources/signalp6/package/` was deleted, the next SignalP job stops with a message that names
`00.resources/signalp6/installation.json`. Delete that file and start the same command again, and
SignalP 6 is installed again from your archive. See
[Troubleshooting](../troubleshooting.md#signalp-6).

!!! warning "The SignalP 6 archive and its model weights must not be passed on"

    Both are licensed. Do not commit, upload or pass on the archive or the model weights.
    `00.resources/signalp6/package/` holds SignalP 6 with its weights, so remove it before you
    share an output folder. FunFlux keeps no other copy: nothing goes into a conda environment
    or into the pip cache.

    FunFlux 2.0.0 and 2.1.0 installed SignalP 6 into the `signalp6` conda environment with pip,
    and pip kept a built copy in the pip cache (`~/.cache/pip`) of the account that ran the
    installation. With an archive whose weights sit in `signalp/model_weights/`, both copies hold
    the weights. FunFlux no longer uses either copy. To remove them, run `pip uninstall signalp6`
    in that environment (`conda activate <its folder>`; `--list-conda-envs` prints the folder, as
    shown under [Conda environments](../reference/running.md#conda-environments)) and
    `pip cache remove signalp6`.

### Without SignalP 6

With `mode: off`, no SignalP job runs and funannotate annotate gets no SignalP result. The log of
funannotate annotate then reads `Skipping secretome: neither SignalP nor Phobius searches were run`.
Rule `funannotate_annotation` limits `PATH` to the funannotate environment plus `/usr/bin` and
`/bin`, so a SignalP installed elsewhere is not picked up.

## InterProScan { #interproscan }

InterProScan assigns protein families, domains and GO terms to every predicted protein, and
funannotate annotate builds the domain and GO annotation from its XML. Every run needs it.
InterProScan 5 is not on bioconda, so FunFlux runs the `interproscan.sh` of your installation
inside its `interproscan` environment. That environment supplies Java (OpenJDK 11.0.30) and the
Python 3 (3.11.15) that InterProScan runs for seven of its analyses: Gene3D, FunFam, HAMAP,
MobiDB-lite, PANTHER, PIRSR and the PROSITE profiles.

!!! note "FunFlux v2 runs InterProScan 5, not InterProScan 6"

    FunFlux v2 was tested with InterProScan 5.78-109.0, the final release of InterProScan 5.
    Later InterPro releases need InterProScan 6, a different program that FunFlux v2 does not use.

### Installation

The InterProScan documentation gives these steps for 5.78-109.0, a 7.0 GB download that takes
50 GB once installed:

```bash
mkdir -p /path/to/software && cd /path/to/software
wget https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.78-109.0/interproscan-5.78-109.0-64-bit.tar.gz
wget https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.78-109.0/interproscan-5.78-109.0-64-bit.tar.gz.md5
md5sum -c interproscan-5.78-109.0-64-bit.tar.gz.md5
tar -pxvzf interproscan-5.78-109.0-64-bit.tar.gz
cd interproscan-5.78-109.0
python3 setup.py -f interproscan.properties
```

`setup.py` indexes the HMM databases, and `-f` re-indexes all of them. The InterProScan
documentation also requires Perl 5 and Python 3.8 or newer on the machine. In a FunFlux run, both
come from the `interproscan` environment (Python 3.11, Perl 5.32 with thread support), together
with Java 11.

To test the installation by hand, use the environment FunFlux runs InterProScan in. It is built
from the pinned package list in the FunFlux repository and holds the same Java, Python and Perl,
so the test runs as it would in FunFlux on any Linux system. On a system without Python 3.8 or
newer, run `setup.py` in this environment too:

```bash
conda create -n interproscan_test --file /path/to/FunFlux/workflow/envs/interproscan.linux-64.pin.txt
conda activate interproscan_test
```

The InterProScan documentation gives two test commands, run in the installation folder:

```bash
./interproscan.sh -i test_all_appl.fasta -f tsv -dp   # every analysis computed locally
./interproscan.sh -i test_all_appl.fasta -f tsv       # also contacts EBI's lookup service
```

FunFlux runs InterProScan as in the first command, with `-dp`. The second command also asks EBI's
lookup service, which did not answer InterProScan 5 in November 2026; InterProScan then printed an
error before it computed every match itself.

Then point `files.iprscan` at the `interproscan.sh` of the installation:

```yaml
files:
  iprscan: /path/to/software/interproscan-5.78-109.0/interproscan.sh
```

### What FunFlux runs

Rule `iprscan_annotation` runs InterProScan once per sample, on the protein FASTA of funannotate
predict:

```text
interproscan.sh -i <proteins> -f XML -goterms -pa -dp -cpu <threads>
                -T 04.annotation/{sample}/iprscan/tmp
                -o 04.annotation/{sample}/iprscan/interproscan_out.xml
```

- **Threads and run time.** InterProScan is capped at 10 threads (`-cpu`), because it gains little
  from more. Snakemake reserves the 10 threads for the whole job, and with `--cores 24`
  eggNOG-mapper (12 threads) runs beside it. InterProScan takes several hours for a fungal
  proteome, because it computes every match itself: 4.0 to 6.6 hours for about 11,800 proteins of
  *B. cinerea* B05.10 in the [validation runs](../about/validation.md#assembly) made with
  FunFlux 2.1.0. The XML can be a few GB.
- **The XML check.** FunFlux calls InterProScan directly, not through `funannotate iprscan`. Before
  funannotate annotate reads the XML, FunFlux checks that it parses and has the root element
  `protein-matches`. If it does not, the rule stops with
  `InterProScan XML validation failed for ...`.
- **The lookup service.** FunFlux passes `-dp`, so InterProScan does not ask EBI's lookup service
  for matches already computed for known proteins. The service did not answer InterProScan 5 in
  November 2026: run without `-dp`, InterProScan failed its version check and wrote an error into
  its log. With `-dp`, InterProScan needs no internet, and
  `precalculated.match.lookup.service.url` in `interproscan.properties` does not matter to
  FunFlux. See [Functional annotation](../analysis/functional-annotation.md#interproscan).
- **Licensed analyses.** Phobius, SignalP and TMHMM are switched off in the InterProScan download
  because they contain licensed components. FunFlux does not switch them on, and SignalP 6 is its
  own optional step.

### Missing InterProScan

InterProScan cannot be switched off, because funannotate annotate needs its result. What happens
without it depends on `files.iprscan`:

| `files.iprscan` | What happens |
|---|---|
| empty | the run stops before any job starts with `[FunFlux] ERROR files.iprscan: required, but it is missing or empty in the config.` |
| a path that does not exist | a NOTE before any job starts, `[FunFlux] NOTE: files.iprscan '<path>' does not exist on this machine; the InterProScan step will fail without it.`; then `iprscan_annotation` fails when it starts, after gene prediction |

!!! warning "A `files.iprscan` path that does not exist only prints a NOTE, and the run fails after gene prediction"

    A NOTE does not stop the run, so a missing InterProScan shows only when `iprscan_annotation`
    starts. Read the NOTEs of the [dry run](../reference/running.md#dry-run).

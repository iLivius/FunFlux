# Sources, sizes and config keys

The source for everything here is `docs/getting-started/databases.md` and `docs/getting-started/external-tools.md`, which also give the complete commands. Sizes are on disk unless they say download.

## The user provides these before the first run

| Database | Needed | Size | Config key | How to get it |
|---|---|---|---|---|
| NCBI `core_nt` | with the contamination screen: always with reads, in `contigs` mode with `parameters.contigs.screen: true` | 264 GB with the taxonomy files | `directories.blast_db`, name in `parameters.nt_version` | `update_blastdb.pl --decompress --num_threads 4 core_nt` (from BLAST+ 2.16.0), run inside the folder |
| Taxonomy files | with the screen, in the same folder as `core_nt` | 0.8 GB | the same | `taxdb.tar.gz` from `https://ftp.ncbi.nlm.nih.gov/blast/db/` and `taxdump.tar.gz` from `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/`, both unpacked there |
| eggNOG 5.0.2 | always | 48 GB | `directories.eggnog_db` | `download_eggnog_data.py --data_dir <folder> -y` of eggNOG-mapper 2.1.13. The data of version 3 do not work |
| InterProScan 5.78-109.0 | always | 7 GB download, 50 GB installed | `files.iprscan`, the path of `interproscan.sh` | archive and `.md5` file from `https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.78-109.0/`, then `python3 setup.py -f interproscan.properties` |

NCBI rebuilds `core_nt` regularly. Do not run `update_blastdb.pl` inside a folder that already holds a database: it replaces it, and other runs and workflows may be reading it. If the user wants a newer build, propose a new folder.

## FunFlux fetches these itself

| Database | Size | Where it goes | To reuse a copy |
|---|---|---|---|
| funannotate database, Zenodo record 23265189 | 2.1 GB download, 8.1 GB with the archive | `directories.funannotate_db`, once | name a folder that already holds one |
| antiSMASH 8.0.4 | 9.4 GB | `00.resources/antismash/` of every output folder | `directories.antismash_db`, made once with `download-antismash-databases --database-dir <folder>` |
| UNITE, 19.02.2025 | 36 MB download, 207 MB | `00.resources/unite/` of every output folder | `directories.unite_db`, a folder with an uncompressed `unite_its_sintax.fasta` |
| Tiberius model | 30 MB | `00.resources/tiberius/` | none |
| Telomere repeats, UniVec, MITOS2 data, PhiX, ChroQueTas with FungAMR | about 5 MB together | `00.resources/` | none |
| BUSCO gene set | 29 to 275 MB each | with `parameters.busco.lineage: auto`, downloaded inside every BUSCO job | a named lineage is downloaded once per output folder. `links.busco_data_link` can name a local copy |
| Medaka model | small, only for ONT reads | Medaka's own folder | many models come with Medaka |

`snakemake --sdm conda --cores <N> --configfile <config file> download_all` fetches this group in advance, except the BUSCO data with `auto`.

Two rules for the funannotate database:

- One run at a time on a new copy, until `normalize_funannotate_db` has finished: it rewrites the paths stored inside the database.
- Every run must reach the folder under the same path. A different path makes FunFlux rewrite the stored paths again, and the next run of any other output folder repeats its annotation.

## Licensed: only the user can get these

Explain the licence, give the address, wait. Never download them, and never copy an archive or a key from another place on the machine.

**SignalP 6** (optional, off by default)

- Licence: from DTU, Technical University of Denmark. There is a download page for academic users. Everyone else has to contact DTU.
- Address: `https://services.healthtech.dtu.dk/services/SignalP-6.0/`. The user fills in DTU's form and accepts the licence in person.
- Which package: `fast` for `parameters.signalp6.mode: fast`, `slow_sequential` for `slow-sequential`. FunFlux was tested with `fast`.
- Then: `files.signalp6_archive` gets the absolute path of the archive as downloaded. Do not unpack it. FunFlux installs it into each output folder (1.6 GB).
- The archive and the folder `00.resources/signalp6/package/` must not be passed on.
- Without it FunFlux runs normally, and the annotation has no list of secreted proteins.

**GeneMark-ES** (optional)

- Licence: free for academic and non-profit institutions and US government agencies. Others have to contact the GeneMark team.
- Address: `https://genemark.bme.gatech.edu/license_download.cgi`, for the program and for the key.
- Then: `directories.genemark_dir` gets the folder that holds `gmes_petap.pl`, and the user copies the key to `~/.gm_key` of the account that runs FunFlux.
- The key is valid for one year from its download. Never state an end date.
- Without it FunFlux predicts genes with its other gene finders. Set `parameters.genemark.mode: off` or leave `genemark_dir` empty.

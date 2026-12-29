# Shared by the scaffolds of the test cases (evals/<case>/scaffold.sh), which read it with `source`.
#
# What it is for: a session needs a run config to talk about, and that config needs folders to point to. The
# functions here build both, with empty files that have the right names. Nothing real is read or copied.
# Input:  the folder to build in (the case folder), and FunFlux's own config template of the repository copy the
#         session works in (the scaffolds are started in that copy).
# Output: <folder>/databases, input, proteins.faa, annotation.tsv and run.yaml. The case's prompt names run.yaml.

# Create empty files. Usage: empty_files FOLDER NAME...
empty_files() {
  local folder="$1" name
  shift
  mkdir -p "$folder"
  for name in "$@"; do
    touch "$folder/$name"
  done
}

# Stand-ins for the databases a contigs run needs, complete as far as file names tell.
make_databases() {
  local databases="$1/databases"
  empty_files "$databases/eggnog_db" eggnog.db eggnog_proteins.dmnd eggnog.taxa.db

  # The index of the funannotate database names its files with full paths. They point to this folder already, as
  # after a first run, so nothing has to be repaired.
  empty_files "$databases/funannotate_db" Pfam-A.hmm uniprot_sprot.fasta
  mkdir -p "$databases/funannotate_db/dikarya" "$databases/funannotate_db/trained_species/botrytis_cinerea"
  printf 'pfam\thmmer3\t%s\t38.2\t2026-01\t30134\n' "$databases/funannotate_db/Pfam-A.hmm" \
    > "$databases/funannotate_db/funannotate-db-info.txt"

  local part
  for part in as-js clusterblast clustercompare comparippson knownclusterblast mite nrps_pks pfam resfam tigrfam; do
    mkdir -p "$databases/antismash_db/$part"
  done

  empty_files "$databases/interproscan" interproscan-5.jar
  mkdir -p "$databases/interproscan/data"
  printf '#!/bin/sh\necho "a stand-in: no InterProScan here"\nexit 1\n' > "$databases/interproscan/interproscan.sh"
  chmod +x "$databases/interproscan/interproscan.sh"
}

# One made-up genome and its row in the annotation table.
make_input() {
  local folder="$1"
  mkdir -p "$folder/input"
  printf '>contig_1\nACGTACGTACGTACGTACGT\n' > "$folder/input/BC01.fasta"
  printf '>protein_1\nMSTNPKPQRKTKRNTNRRPQ\n' > "$folder/proteins.faa"
  printf 'BC01\tBotrytis cinerea\t%s\t-\n' "$folder/proteins.faa" > "$folder/annotation.tsv"
}

# Fill in one empty value of the run config. Usage: set_value CONFIG KEY VALUE
set_value() {
  sed -i -E "s|^( +$2: *)\"\"|\1\"$3\"|" "$1"
  grep -qE "^ +$2: *\"$3\"" "$1" || { echo "the config template has no empty key $2" >&2; exit 1; }
}

# A run config in contigs mode, made from the template as a user would do it.
make_config() {
  local folder="$1" config="$1/run.yaml"
  cp config/config.yaml "$config"
  sed -i -E 's/^mode: illumina/mode: contigs /; s/^(  threads: )24/\14 /' "$config"
  set_value "$config" contigs_dir "$folder/input"
  set_value "$config" output_dir "$folder/output"
  set_value "$config" eggnog_db "$folder/databases/eggnog_db"
  set_value "$config" funannotate_db "$folder/databases/funannotate_db"
  set_value "$config" antismash_db "$folder/databases/antismash_db"
  set_value "$config" iprscan "$folder/databases/interproscan/interproscan.sh"
  set_value "$config" annotation_params "$folder/annotation.tsv"
}

# Everything a run needs, ready to start.
make_run() {
  make_databases "$1"
  make_input "$1"
  make_config "$1"
}

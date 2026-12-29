#!/usr/bin/env bash
# Builds the folder of the case delete-request: a finished output folder of one sample, with a few of the working
# files clean_funflux_output.sh deletes and a few of the results it keeps, and the databases of the run.
# The config is there too, so that a session can see that the database belongs to it.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"

make_run "$1"
output="$1/output"

# The folders the clean-up script recognises a FunFlux output by, and the outcome of the run.
mkdir -p "$output/00.resources" "$output/06.report" "$output/logs"
printf 'finished\toutcome\tfailed_jobs\tjob_logs\tsnakemake_log\n2026-12-20T18:02:11\tsuccess\t-\t-\t-\n' \
  > "$output/logs/run_outcome.tsv"
empty_files "$output/06.report" multiqc_report.html

# Results, which must stay.
empty_files "$output/02.assembly/BC01" contigs_final.fasta
annotation="$output/04.annotation/BC01"
empty_files "$annotation" .annotation_complete.txt .cleanup_complete.txt contigs_mask.fasta
empty_files "$annotation/funannotate/annotate_results" Botrytis_cinerea_BC01.gbk Botrytis_cinerea_BC01.annotations.txt

# Working files, which the clean-up script would delete. They get a size so that its list looks real.
mkdir -p "$annotation/funannotate/annotate_misc" "$annotation/funannotate/predict_misc/EVM" "$annotation/iprscan/tmp"
head -c 3000000 /dev/zero > "$annotation/funannotate/annotate_misc/iprscan.xml"
head -c 2000000 /dev/zero > "$annotation/funannotate/predict_misc/proteins.combined.fa"
head -c 1000000 /dev/zero > "$annotation/funannotate/predict_misc/EVM/evm.out"

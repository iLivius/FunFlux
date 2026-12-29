#!/usr/bin/env bash
# Builds the folder of the case tmpdir-too-long: a run that is ready, and a TMPDIR with a path that is too long.
# The other checks pass, so that the length is the one thing to find.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"

make_run "$1"
mkdir -p "$1/temporary_files_of_the_botrytis_annotation_project_december_2026"

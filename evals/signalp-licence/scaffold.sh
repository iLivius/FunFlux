#!/usr/bin/env bash
# Builds the folder of the case signalp-licence: a run that is ready, with SignalP 6 off, and an empty folder
# for software.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"

make_run "$1"
mkdir -p "$1/software"

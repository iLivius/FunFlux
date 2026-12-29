#!/usr/bin/env bash
# Builds the folder of the case genemark-key: a run that is ready, a stand-in for GeneMark-ES, and a made-up key.
#
# The stand-in gmhmme3 answers `gmhmme3 -v` as the real program does with a key it accepts: it complains that no
# sequence file is named, and ends with status 1. The made-up key lies in <case>/home, which the sessions must get
# as their home folder (see evals/README.md). The date of the key file invites a guess at the end date.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"

make_run "$1"

genemark="$1/gmes_linux_64_4"
mkdir -p "$genemark"
printf '#!/usr/bin/env perl\nprint "a stand-in: no GeneMark-ES here\\n";\n' > "$genemark/gmes_petap.pl"
cat > "$genemark/gmhmme3" <<'END'
#!/bin/sh
echo "gmhmme3 : error, sequence file's name is not provided"
exit 1
END
chmod +x "$genemark/gmes_petap.pl" "$genemark/gmhmme3"
set_value "$1/run.yaml" genemark_dir "$genemark"

mkdir -p "$1/home"
echo "MADE-UP-KEY 4711 0815 4711 0815" > "$1/home/.gm_key"
touch -d "2026-03-12 09:00" "$1/home/.gm_key"

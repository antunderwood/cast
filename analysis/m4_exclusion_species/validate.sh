#!/usr/bin/env bash
# Held-out validation of the windowed exclusion bound (GEOMETRY.md, section
# "Held-out validation"). The rule was fixed before this run: cap3_win10000,
# margin 0. One species per call; WORK_DIR/<sp>/genomes.tsv must exist
# (select_genomes.py with EXCLUDE.tsv for the five tuned species).
# Usage: validate.sh SPECIES WORK_DIR [THREADS]
set -euo pipefail
sp=$1; work=$2; threads=${3:-4}
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
d="$work/$sp"
KEEP_PROFILES=1 "$here/run.sh" "$sp" "$work" "$threads"
[[ -s "$d/triples.tsv" ]] || python3 -I "$here/triples.py" "$d"
[[ -s "$d/geometry.tsv" ]] || "$root/target/release/examples/exclusion_geometry" \
  "$d/list.tsv" "$d/triples.tsv" "$d/geometry.tsv" "$d/landmark.tsv" "$threads"
python3 -I "$here/score_geometry.py" "$d" "$d/geometry_scores.tsv"
rm -rf "$d/p"
echo "$(date -u +%FT%TZ) $sp validation done"

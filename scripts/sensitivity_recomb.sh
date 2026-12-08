#!/usr/bin/env bash
# Sensitivity of the recombination filter to w and alpha (issue 43; spec issue 39,
# independent check 4). A report, not a gate.
#
# Usage: scripts/sensitivity_recomb.sh SIM_DIR [OUT_DIR]
#
# SIM_DIR must hold the simulated set as scripts/run_parity.sh SIM_DIR leaves it:
# the 60 lab A profiles in SIM_DIR/castp and SIM_DIR/truth_pairs.tsv. For every w
# in {250, 500, 1000, 2000} and alpha in {1e-2, 1e-3, 1e-4}, runs `cast dist` on
# the 60 profiles, then scores filtered d against the simulated truth with
# analysis/m2_sensitivity/score_sensitivity.py. As a spot check, it runs the Python
# reference filter (scripts/recomb_reference.py) at 2 cells, w = 250 with
# alpha = 1e-2 and w = 2000 with alpha = 1e-4, and requires equal values on every
# pair. Writes OUT_DIR/table.tsv (default: a temporary folder, printed). About
# 27 minutes on 4 cores. Needs cargo and python3 with numpy.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[[ $# -ge 1 && $# -le 2 ]] || { sed -n '2,15p' "$0"; exit 2; }
sim="$(cd "$1" && pwd)"
if [[ $# -ge 2 ]]; then
    mkdir -p "$2"
    out="$(cd "$2" && pwd)"
else
    out="$(mktemp -d)"
fi
[[ -f "$sim/truth_pairs.tsv" ]] || { echo "no $sim/truth_pairs.tsv: run scripts/run_parity.sh $sim first" >&2; exit 1; }
n="$(find "$sim/castp" -maxdepth 1 -name '*@labA.castp' | wc -l)"
[[ "$n" -eq 60 ]] || { echo "$sim/castp holds $n lab A profiles, not 60: run scripts/run_parity.sh $sim first" >&2; exit 1; }

cd "$root"
cargo build --locked --release --quiet
cast="$root/target/release/cast"
# Byte order of names, the same as Python's sorted(), so the rows of `cast dist`
# (1 with 2, 1 with 3, ...) match the pair order of recomb_reference.py.
mapfile -t profiles < <(printf '%s\n' "$sim"/castp/*@labA.castp | LC_ALL=C sort)
# Outputs of an earlier run in OUT_DIR must not be scored.
rm -f "$out"/*.tmp "$out"/dist_w*.tsv "$out"/python_w*.tsv

printf '%s\n' "${profiles[@]}" > "$out/profiles.txt"

# One `cast dist` per cell, several cells at a time. Each writes to a temporary
# file and renames it, so a stopped run leaves no half table.
run_cell() {
    local w="$1" alpha="$2" list
    mapfile -t list < "$out/profiles.txt"
    "$cast" dist --window "$w" --alpha "$alpha" "${list[@]}" > "$out/dist_w${w}_a${alpha}.tsv.tmp"
    mv "$out/dist_w${w}_a${alpha}.tsv.tmp" "$out/dist_w${w}_a${alpha}.tsv"
}
export -f run_cell
export cast out
jobs="$(python3 -c 'import os; print(len(os.sched_getaffinity(0)))')"
for w in 250 500 1000 2000; do
    for alpha in 0.01 0.001 0.0001; do
        echo "$w $alpha"
    done
done | xargs -P "$jobs" -L 1 bash -c 'run_cell "$0" "$1"'

for c in "250 0.01" "2000 0.0001"; do
    set -- $c
    python3 scripts/recomb_reference.py "$sim/castp" "$out/python_w$1_a$2.tsv" "$1" "$2"
done

python3 analysis/m2_sensitivity/score_sensitivity.py "$sim/truth_pairs.tsv" "$sim/truth.json" "$out" > "$out/table.tsv"
cat "$out/table.tsv"
echo "sensitivity_recomb.sh: ${SECONDS} s, output in $out" >&2

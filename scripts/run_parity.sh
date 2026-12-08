#!/usr/bin/env bash
# Parity with the Python PoC on the simulated set (milestone 1 ticket 5, #15).
#
# Usage: scripts/run_parity.sh [SIM_DIR]
#
# Writes the 70 simulated assemblies with poc/sim.py (seed 20261204) into SIM_DIR,
# unless SIM_DIR already holds a complete set, then runs the ignored tests in
# tests/parity_poc.rs, tests/parity_recomb.rs and tests/parity_sketch.rs in release mode. With no SIM_DIR, a temporary folder is used
# and removed at the end. Expected values are in tests/expected/m1/ (ticket 1).
# The accuracy tables are a report, except three bounds on the clonal pairs that
# fail the run (issue 32): no d above the true distance, no d more than 1 below
# it, and a total undercount of at most 39. Needs python3 with numpy (for poc/sim.py) and cargo. Prints its run
# time at the end.
#
# Then the recombination filter (issue 42): `cast profile` writes the 60 lab A
# profiles into SIM_DIR/castp, scripts/recomb_reference.py runs the Python F1
# filter on every pair into SIM_DIR/recomb_reference.tsv, and tests/parity_recomb.rs
# checks the Rust values against it (tolerance 0) and gates the filter on the
# simulation truth. Expected values are in tests/expected/m2/.
#
# Then the site-keyed sketch (issue 51): `cast sketch` writes a sketch of each of
# the 60 lab A profiles into SIM_DIR/casts, scripts/sketch_reference.py (a second
# implementation in Python) writes the expected `cast sketch-dist` rows into
# SIM_DIR/sketch_reference.tsv and the expected entries into
# SIM_DIR/sketch_reference_entries.tsv, and tests/parity_sketch.rs checks the Rust
# sketch files and `cast sketch-dist` output against them (tolerance 0) and gates
# recall, entry counts and file sizes. Expected values are in tests/expected/m3/.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
if [[ $# -ge 1 ]]; then
    mkdir -p "$1"
    sim="$(cd "$1" && pwd)"
else
    sim="$(mktemp -d)"
    trap 'rm -rf "$sim"' EXIT
fi

# A complete set: truth.json parses and 70 assemblies are present. The tests also
# check the SHA-256 of every assembly against tests/expected/m1/sim_profiles.tsv.
complete() {
    python3 -c 'import json, sys; json.load(open(sys.argv[1]))' "$sim/truth.json" 2>/dev/null \
        && [[ "$(find "$sim" -maxdepth 1 -name '*@lab?.fa' | wc -l)" -eq 70 ]]
}
if ! complete; then
    echo "writing simulated assemblies to $sim" >&2
    python3 "$root/poc/sim.py" "$sim" >&2
    complete || { echo "poc/sim.py did not write a complete set in $sim" >&2; exit 1; }
fi

# Flatten truth.json and the PoC table into TSV, so the Rust test needs no JSON
# reader. Python standard library only. A missing pair raises a KeyError naming it.
python3 - "$sim" "$root/poc/results.json" <<'PY'
import json, sys
sim, results = sys.argv[1], sys.argv[2]
truth = json.load(open(f"{sim}/truth.json"))
recomb = set(truth["recomb"])
names = truth["names"]
with open(f"{sim}/truth_pairs.tsv", "w") as fh:
    fh.write("a\tb\tpan\trecomb\n")
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            t = truth["pan"][f"{a}|{b}"]
            fh.write(f"{a}\t{b}\t{t}\t{int(a in recomb or b in recomb)}\n")
poc = json.load(open(results))["cast_close_clonal_raw"]
with open(f"{sim}/poc_close_clonal.tsv", "w") as fh:
    fh.write("measure\tpoc\n")
    for k, v in poc.items():
        fh.write(f"{k}\t{v}\n")
PY

cd "$root"
CAST_SIM_DIR="$sim" cargo test --locked --release --test parity_poc -- --ignored --nocapture --test-threads 1

# Profiles are written again on every run, so none is left from another build.
cargo build --locked --release --bin cast
rm -rf "$sim/castp"
mkdir "$sim/castp"
for fa in "$sim"/*@labA.fa; do
    name="$(basename "$fa" .fa)"
    target/release/cast profile "$fa" --output "$sim/castp/$name.castp" >/dev/null
done
python3 scripts/recomb_reference.py "$sim/castp" "$sim/recomb_reference.tsv"
CAST_SIM_DIR="$sim" cargo test --locked --release --test parity_recomb -- --ignored --nocapture --test-threads 1

# Sketches are written again on every run, as the profiles are.
rm -rf "$sim/casts"
mkdir "$sim/casts"
for p in "$sim"/castp/*.castp; do
    name="$(basename "$p" .castp)"
    target/release/cast sketch "$p" --output "$sim/casts/$name.casts" >/dev/null
done
python3 scripts/sketch_reference.py "$sim/castp" "$sim/sketch_reference.tsv" \
    "$sim/sketch_reference_entries.tsv"
CAST_SIM_DIR="$sim" cargo test --locked --release --test parity_sketch -- --ignored --nocapture --test-threads 1
echo "run_parity.sh: ${SECONDS} s" >&2

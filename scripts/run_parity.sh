#!/usr/bin/env bash
# Parity with the Python PoC on the simulated set (milestone 1 ticket 5, #15).
#
# Usage: scripts/run_parity.sh [SIM_DIR]
#
# Writes the 70 simulated assemblies with poc/sim.py (seed 20261204) into SIM_DIR,
# unless SIM_DIR already holds a complete set, then runs the ignored tests in
# tests/parity_poc.rs, tests/parity_recomb.rs, tests/parity_sketch.rs and tests/parity_name.rs in release mode. With no SIM_DIR, a temporary folder is used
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
#
# Then naming (issue 62): snapshot lists of the 60 lab A isolates (3 of 20, see
# below), `cast dist` on all pairs, `cast name build`, and
# scripts/name_reference.py (a second implementation of SPEC 7.3) into SIM_DIR/name;
# tests/parity_name.rs checks the founder tables and labels are identical
# (tolerance 0) and prints the boundary split and chaining report.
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
    target/release/cast profile "$fa" --output "$sim/castp/$name.castp" >"$sim/castp/$name.log"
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

# Naming (issue 62): the 60 lab A isolates in 3 snapshots of 20, in the publication
# order of truth.json (`deposit_order`): S1 holds positions 1 to 20, S2 21 to 40, S3
# 41 to 60. Accession: TST_<name>.1 (OB00@labA is TST_OB00.1). Position i (0 to 19)
# inside snapshot s (1 to 3) has first-public date (2021 - s)-01-01 plus i // 2 days,
# so each date holds 2 genomes (the accession breaks the tie, in deposit order) and
# every later snapshot has earlier dates than the one before it (the snapshot index
# must win). Cut-off dates: 2021-01-31, 2021-02-28, 2021-03-31. `cast dist` gives the
# distances (about 6 min on one core), `cast name build` and
# scripts/name_reference.py (a second implementation) name them, and
# tests/parity_name.rs checks that both give the same founder table and labels
# (tolerance 0). Expected values are in tests/expected/m4/.
rm -rf "$sim/name"
mkdir -p "$sim/name/profiles"
python3 - "$sim" <<'PY'
import datetime, json, sys
sim = sys.argv[1]
order = json.load(open(f"{sim}/truth.json"))["deposit_order"]
assert len(order) == 60, len(order)
cutoff = ["2021-01-31", "2021-02-28", "2021-03-31"]
sites = {}
for s in range(1, 4):
    rows = []
    for i, name in enumerate(order[20 * (s - 1):20 * s]):
        log = dict(l.split("\t") for l in open(f"{sim}/castp/{name}@labA.log").read().split("\n") if l)
        date = datetime.date(2021 - s, 1, 1) + datetime.timedelta(days=i // 2)
        rows.append(f"TST_{name}.1\t{date.isoformat()}\t{log['profile_hash']}\tillumina")
        sites[log["profile_hash"]] = log["sites"]
    with open(f"{sim}/name/S{s}.tsv", "w") as fh:
        fh.write(f"#cast_snapshot\t1\n#spec_version\tcast:1-dev.1\n#species\tTST\n"
                 f"#snapshot_id\tS{s}\n#cutoff_date\t{cutoff[s - 1]}\n"
                 "accession\tfirst_public_date\tprofile_hash\tread_platform\n")
        fh.write("".join(r + "\n" for r in rows))
with open(f"{sim}/name/sites.tsv", "w") as fh:
    fh.write("profile_hash\tsites\n")
    fh.write("".join(f"{h}\t{n}\n" for h, n in sorted(sites.items())))
PY
for p in "$sim"/castp/*@labA.castp; do
    name="$(basename "$p" @labA.castp)"
    ln -s "$p" "$sim/name/profiles/TST_$name.1.castp"
done
target/release/cast dist "$sim"/castp/*@labA.castp >"$sim/name/dist.tsv"
target/release/cast name build --species TST --snapshots "$sim"/name/S{1,2,3}.tsv \
    --profiles "$sim/name/profiles" -o "$sim/name/rust_table.tsv" \
    --records "$sim/name/rust_records.jsonl" >&2
python3 scripts/name_reference.py --species TST --dist "$sim/name/dist.tsv" \
    --sites "$sim/name/sites.tsv" --table "$sim/name/python_table.tsv" \
    --labels "$sim/name/python_labels.tsv" --report "$sim/name/python_report.tsv" \
    "$sim"/name/S{1,2,3}.tsv
CAST_SIM_DIR="$sim" cargo test --locked --release --test parity_name -- --ignored --nocapture --test-threads 1
echo "run_parity.sh: ${SECONDS} s" >&2

"""Score the recombination filter for each (w, alpha) cell (issue 43).

    python3 analysis/m2_sensitivity/score_sensitivity.py TRUTH_PAIRS.tsv TRUTH.json OUT_DIR

Called by scripts/sensitivity_recomb.sh. OUT_DIR holds profiles.txt (the 60 lab A
profile paths, in the order given to `cast dist`), one `cast dist` output per cell
(dist_w{W}_a{ALPHA}.tsv) and the Python reference output for 2 cells
(python_w{W}_a{ALPHA}.tsv). Truth is `pan` from poc/sim.py (TRUTH_PAIRS.tsv, written
by scripts/run_parity.sh).

Pairs scored, as in tests/parity_recomb.rs: lab A pairs with at most 50 true SNPs;
recombinant if either isolate carries one of the 2 simulated imports, else clonal.
Recombinant pairs are also split by the isolate that carries the import (from
`recomb` in TRUTH.json). Prints a TSV: w, alpha, set, pairs, exact share, mean
absolute error, max over, max under, pairs where the filter changed d, and the
shared sites masked in total. The first rows are unfiltered d. Fails if
the Python reference disagrees with `cast dist` on any pair of its 2 cells.
Standard library only.
"""

import json
import sys
from pathlib import Path

W = [250, 500, 1000, 2000]
ALPHA = ["0.01", "0.001", "0.0001"]


def fail(msg):
    sys.exit(f"score_sensitivity.py: {msg}")


def main(truth_path, truth_json, out):
    out = Path(out)
    names = [Path(p).name.removesuffix("@labA.castp") for p in (out / "profiles.txt").read_text().split()]
    if len(names) != 60:
        fail(f"{len(names)} profiles in profiles.txt, not 60")
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i + 1:]]
    truth = {}
    for line in Path(truth_path).read_text().splitlines()[1:]:
        a, b, pan, recomb = line.split("\t")
        truth[frozenset((a, b))] = (int(pan), recomb == "1")
    sets = {"recombinant": [], "clonal": []}
    for k, (a, b) in enumerate(pairs):
        pan, recomb = truth[frozenset((a, b))]
        if pan <= 50:
            sets["recombinant" if recomb else "clonal"].append((k, pan))
    if (len(sets["recombinant"]), len(sets["clonal"])) != (77, 703):
        fail(f"pair sets {len(sets['recombinant'])} and {len(sets['clonal'])}, not 77 and 703")
    carriers = sorted(json.loads(Path(truth_json).read_text())["recomb"])
    by_carrier = {}
    for k, pan in sets["recombinant"]:
        label = "+".join(c for c in carriers if c in pairs[k])
        by_carrier.setdefault(f"recombinant {label}", []).append((k, pan))
    groups = ["recombinant"] + sorted(by_carrier) + ["clonal"]
    sets.update(by_carrier)

    def rows(w, alpha):
        lines = (out / f"dist_w{w}_a{alpha}.tsv").read_text().splitlines()[1:]
        if len(lines) != len(pairs):
            fail(f"dist_w{w}_a{alpha}.tsv has {len(lines)} rows, not {len(pairs)}")
        got = []
        for line in lines:
            f = line.split("\t")
            if f[10:12] != [str(w), alpha]:
                fail(f"dist_w{w}_a{alpha}.tsv: row says w = {f[10]}, alpha = {f[11]}")
            got.append([int(x) for x in f[3:5] + f[6:10]])
        return got

    def emit(w, alpha, name, chosen, v, col):
        errors = [v[k][col] - pan for k, pan in chosen]
        masked = sum(v[k][4] for k, _ in chosen) if col == 2 else 0
        changed = sum(v[k][2] != v[k][0] for k, _ in chosen) if col == 2 else 0
        print("\t".join([
            w, alpha, name, str(len(chosen)),
            f"{sum(e == 0 for e in errors) / len(errors):.4f}",
            f"{sum(abs(e) for e in errors) / len(errors):.4f}",
            str(max(0, max(errors))), str(max(0, -min(errors))), str(changed), str(masked),
        ]))

    print("w\talpha\tset\tpairs\texact\tmean_abs_error\tmax_over\tmax_under\tchanged\tmasked_sites")
    # Unfiltered d is the same in every cell; it is taken from the first.
    first = rows(W[0], ALPHA[0])
    for name in groups:
        emit("NA", "NA", f"{name} unfiltered", sets[name], first, 0)
    for w in W:
        for alpha in ALPHA:
            v = rows(w, alpha)
            if [x[:2] for x in v] != [x[:2] for x in first]:
                fail(f"dist_w{w}_a{alpha}.tsv: unfiltered d or n differs from the first cell")
            for name in groups:
                emit(str(w), alpha, name, sets[name], v, 2)
            python = out / f"python_w{w}_a{alpha}.tsv"
            if python.exists():
                lines = python.read_text().splitlines()[1:]
                if len(lines) != len(pairs):
                    fail(f"{python.name} has {len(lines)} rows, not {len(pairs)}")
                for k, line in enumerate(lines):
                    f = line.split("\t")
                    if (f[0], f[1]) != (pairs[k][0] + "@labA", pairs[k][1] + "@labA"):
                        fail(f"{python.name}: row {k + 1} is {f[0]} {f[1]}")
                    if [int(x) for x in f[2:8]] != v[k]:
                        fail(f"{python.name}: {f[0]} {f[1]}: Python {f[2:8]}, Rust {v[k]}")
                print(f"spot check w = {w}, alpha = {alpha}: Rust equals Python on "
                      f"all {len(lines)} pairs", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:4])

"""Review follow-up: simulated isolates on T0, T2 and T3 against known truth.

The truth distance of a simulated pair does not depend on the reference, so any
excess of d on T2 or T3 over truth is a false difference by construction.
d = snp-dists -q -m on snippy-core core.full.aln, as in the main study.
Truth distances come from 05_check_sim.py (results/sim_check/sim_pairs.tsv).

Usage: python -I 10_sim_swap.py WORKDIR OUTDIR
Writes OUTDIR/sim_swap_pairs.tsv and OUTDIR/sim_swap_summary.tsv.
"""

import csv
import json
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TIERS = ["T0_own", "T2_mid", "T3_far"]
THRESHOLDS = [5, 10, 25]


def main(work: Path, out: Path) -> None:
    runs = work / "runs" / "sim_bareilly_swap"
    man = json.load(open(runs / "manifest.json"))
    run2s = {run: name.replace("SIM_", "") for name, run in man["isolates"]}
    truth = {frozenset((r["a"], r["b"])): int(r["truth"])
             for r in csv.DictReader(open(HERE / "results/sim_check/sim_pairs.tsv"), delimiter="\t")}
    d = {}
    for t in TIERS:
        core = work / "core" / "sim_bareilly_swap" / t
        core.parent.mkdir(parents=True, exist_ok=True)
        if not Path(f"{core}.full.aln").exists():
            subprocess.run(["snippy-core", "--ref", man["references"][t], "--prefix", str(core),
                            *[str(runs / t / r) for r in run2s]], check=True, capture_output=True)
        mat = subprocess.run(["snp-dists", "-q", "-m", f"{core}.full.aln"], check=True,
                             capture_output=True, text=True).stdout
        for line in mat.splitlines():
            a, b, v = line.split("\t")
            if a != b and a in run2s and b in run2s:
                d[(t, frozenset((run2s[a], run2s[b])))] = int(v)
    rows = []
    for pair, tv in sorted(truth.items(), key=lambda x: sorted(x[0])):
        a, b = sorted(pair)
        rows.append({"a": a, "b": b, "truth": tv, **{f"d_{t}": d[(t, pair)] for t in TIERS}})
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "sim_swap_pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summ = []
    for t in TIERS:
        for label, sel in (("all", rows), ("truth<=25", [r for r in rows if r["truth"] <= 25])):
            ex = [r[f"d_{t}"] - r["truth"] for r in sel]
            row = {"tier": t, "pairs": label, "n": len(sel), "exact": sum(e == 0 for e in ex),
                   "excess_median": statistics.median(ex), "excess_min": min(ex), "excess_max": max(ex)}
            for th in THRESHOLDS:
                row[f"wrong_side_t{th}"] = sum((r["truth"] <= th) != (r[f"d_{t}"] <= th) for r in sel)
            summ.append(row)
    with open(out / "sim_swap_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summ)
    for r in summ:
        print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

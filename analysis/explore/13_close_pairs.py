"""Lead summary chosen by Ant (2026-12-06): close pairs, per reference.

For each set, threshold t and reference Tk (k = T1, T2, T3), among QC-passing
pairs with d_T0 <= t (close on the outbreak's own reference):
  - how many have d_Tk > t (would be excluded from the cluster on Tk),
  - the shift d_Tk - d_T0 (median, min, max),
and the reverse: pairs with d_T0 > t but d_Tk <= t (would be wrongly joined).
Interval for the excluded fraction: bootstrap over isolates (2,000, seed 20261204),
a ratio of two pair counts within a resample. Also reported without the isolates
flagged by 11_mixed_check.py.

Usage: python -I 13_close_pairs.py RESULTS_ARMS
Writes RESULTS_ARMS/close_pairs.tsv.
"""

import csv
import statistics
import sys
from pathlib import Path

import numpy as np

SETS = ["ecoli_1405WAEXK", "campylobacter_0810PADBR", "bareilly_1203NYJAP", "listeria_1408MLGX6", "enteritidis_sent14b"]
THRESHOLDS = [5, 10, 25]
SEED, B = 20261204, 2000


def boot(rows: list[dict], is_close, is_cross) -> list[float]:
    iso = sorted({r["a"] for r in rows} | {r["b"] for r in rows})
    ix = {s: i for i, s in enumerate(iso)}
    P, C = np.zeros((len(iso),) * 2), np.zeros((len(iso),) * 2)
    for r in rows:
        i, j = ix[r["a"]], ix[r["b"]]
        if is_close(r):
            P[i, j] = P[j, i] = 1
            if is_cross(r):
                C[i, j] = C[j, i] = 1
    rng = np.random.default_rng(SEED)
    reps = []
    for _ in range(B):
        w = np.bincount(rng.integers(0, len(iso), len(iso)), minlength=len(iso)).astype(float)
        p = w @ P @ w
        if p:
            reps.append((w @ C @ w) / p)
    lo, hi = np.percentile(reps, [2.5, 97.5]) if reps else (float("nan"), float("nan"))
    return [round(float(lo), 4), round(float(hi), 4)]


def main(res: Path) -> None:
    flagged = {}
    for r in csv.DictReader(open(res / "mixed_check.tsv"), delimiter="\t"):
        flagged[r["set"]] = set() if r["flagged"] == "-" else {x.split(":")[0] for x in r["flagged"].split(",")}
    out = []
    for s in SETS:
        allrows = [r for r in csv.DictReader(open(res / s / "pairs.tsv"), delimiter="\t") if r["qc_pass"] == "True"]
        for subset, rows in (("qc_pass", allrows),
                             ("no_mixed", [r for r in allrows if r["a"] not in flagged[s] and r["b"] not in flagged[s]])):
            if subset == "no_mixed" and not flagged[s]:
                continue
            for k in ("T1_near", "T2_mid", "T3_far"):
                if f"d_{k}" not in allrows[0]:
                    continue
                for t in THRESHOLDS:
                    d0 = lambda r: int(r["d_T0_own"])
                    dk = lambda r, k=k: int(r[f"d_{k}"])
                    close = [r for r in rows if d0(r) <= t]
                    shift = [dk(r) - d0(r) for r in close]
                    exc = sum(dk(r) > t for r in close)
                    out.append({"set": s, "subset": subset, "tier": k, "t": t, "close_pairs": len(close),
                                "excluded_on_tier": exc,
                                "excluded_frac": round(exc / len(close), 4) if close else "",
                                "ci95": boot(rows, lambda r, t=t: d0(r) <= t, lambda r, t=t, dk=dk: dk(r) > t) if close else "",
                                "shift_median": statistics.median(shift) if shift else "",
                                "shift_min": min(shift) if shift else "", "shift_max": max(shift) if shift else "",
                                "joined_on_tier": sum(d0(r) > t >= dk(r) for r in rows)})
    with open(res / "close_pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    for r in out:
        if r["t"] == 10:
            print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

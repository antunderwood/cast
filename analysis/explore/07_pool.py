"""Crossing rates, intervals, controls and robustness (plan frozen in analysis/LOG.md).

Reads OUTDIR/<set>/pairs.tsv from 06_analyse_set.py for every finished set.
A pair crosses t when min over real tiers <= t < max over real tiers.
Negative control: the same rule over {T0_own, R0_rot} only.
Intervals: bootstrap over isolates within each set, 2,000 resamples, seed
20261204, 95% percentile. A resample counts every pair of distinct draws, so a
pair of two copies of one isolate is not a pair.

Usage: python -I 07_pool.py OUTDIR
Writes OUTDIR/summary.json and OUTDIR/summary.md.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np

SEED, B = 20261204, 2000
THRESHOLDS = [5, 10, 25]
REAL = ["T0_own", "T1_near", "T2_mid", "T3_far"]
ARMS = {"arm1": ["ecoli_1405WAEXK", "campylobacter_0810PADBR", "bareilly_1203NYJAP", "listeria_1408MLGX6"],
        "arm2": ["enteritidis_sent14b"]}


def load(p: Path) -> list[dict]:
    return list(csv.DictReader(open(p), delimiter="\t"))


def tiers_of(rows: list[dict], prefix: str) -> list[str]:
    return [t for t in REAL if f"{prefix}{t}" in rows[0] and rows[0][f"{prefix}{t}"] != ""]


def crosses(row: dict, tiers: list[str], prefix: str, t: int) -> bool:
    v = [int(row[f"{prefix}{k}"]) for k in tiers]
    return min(v) <= t < max(v)


class SetMatrix:
    """Pair indicator matrix over isolates, for the bootstrap."""

    def __init__(self, rows: list[dict], flag) -> None:
        self.iso = sorted({r["a"] for r in rows} | {r["b"] for r in rows})
        ix = {s: i for i, s in enumerate(self.iso)}
        self.C = np.zeros((len(self.iso), len(self.iso)))
        for r in rows:
            if flag(r):
                self.C[ix[r["a"]], ix[r["b"]]] = self.C[ix[r["b"]], ix[r["a"]]] = 1.0

    def counts(self, w: np.ndarray) -> tuple[float, float]:
        s = w.sum()
        return float(w @ self.C @ w) / 2.0, float(s * s - (w * w).sum()) / 2.0


def rate_with_ci(mats: list[SetMatrix], rng_seed: int = SEED) -> dict:
    """Pooled rate over sets, with a bootstrap over isolates within each set."""
    one = [m.counts(np.ones(len(m.iso))) for m in mats]
    x, n = sum(c for c, _ in one), sum(p for _, p in one)
    rng = np.random.default_rng(rng_seed)
    reps = np.empty(B)
    for b in range(B):
        cx = cn = 0.0
        for m in mats:
            w = np.bincount(rng.integers(0, len(m.iso), len(m.iso)), minlength=len(m.iso)).astype(float)
            c, p = m.counts(w)
            cx, cn = cx + c, cn + p
        reps[b] = cx / cn if cn else np.nan
    lo, hi = np.nanpercentile(reps, [2.5, 97.5])
    return {"crossing": int(round(x)), "pairs": int(round(n)), "rate": round(x / n, 5) if n else None,
            "ci95": [round(float(lo), 5), round(float(hi), 5)]}


def main(outdir: Path) -> None:
    data = {s: load(outdir / s / "pairs.tsv") for a in ARMS.values() for s in a if (outdir / s / "pairs.tsv").exists()}
    res: dict = {"sets": {}, "arms": {}, "missing_sets": [s for a in ARMS.values() for s in a if s not in data]}
    for s, rows in data.items():
        real, rows_pass = tiers_of(rows, "d_"), [r for r in rows if r["qc_pass"] == "True"]
        ref = load(outdir / s / "references.tsv")
        iso = load(outdir / s / "isolates.tsv")
        e: dict = {"tiers": real, "isolates": len(iso), "excluded": [(i["run"], i["qc_fail"]) for i in iso if i["qc_pass"] != "True"],
                   "pairs_all": len(rows), "pairs_pass": len(rows_pass), "references": ref}
        for t in THRESHOLDS:
            cr = [r for r in rows_pass if crosses(r, real, "d_", t)]
            cov = [r for r in rows_pass if any(int(r[f"d_{k}"]) <= t < int(r[f"d_{k}"]) + int(r[f"bound_{k}"]) for k in real)]
            loo = {}
            for r in cr:
                for k in (r["a"], r["b"]):
                    loo[k] = loo.get(k, 0) + 1
            e[f"t{t}"] = {
                "crossing": len(cr),
                "crossing_all_isolates": sum(crosses(r, real, "d_", t) for r in rows),
                "neg_control": sum(crosses(r, ["T0_own", "R0_rot"], "d_", t) for r in rows_pass),
                "core_only": sum(crosses(r, real, "dcore_", t) for r in rows_pass),
                "edge_mask_posthoc": sum(crosses(r, real, "dmask_", t) for r in rows_pass),
                "coverage_flagged": len(cov),
                "crossing_and_coverage_flagged": sum(r in cov for r in cr),
                "crossing_and_n_flag": sum(r["n_flag"] == "True" for r in cr),
                "max_crossings_one_isolate": max(loo.values()) if loo else 0,
                "crossing_pairs": [(r["a"], r["b"], [int(r[f"d_{k}"]) for k in real], [int(r[f"n_{k}"]) for k in real]) for r in cr],
            }
        e["n_flag_pairs"] = sum(r["n_flag"] == "True" for r in rows_pass)
        res["sets"][s] = e

    def mats(sets, prefix, tiers_fn, t, passing=True):
        out = []
        for s in sets:
            rows = [r for r in data[s] if r["qc_pass"] == "True" or not passing]
            tiers = tiers_fn(data[s])
            out.append(SetMatrix(rows, lambda r: crosses(r, tiers, prefix, t)))
        return out

    for arm, sets in ARMS.items():
        sets = [s for s in sets if s in data]
        if not sets:
            continue
        a: dict = {"sets": sets}
        for t in THRESHOLDS:
            a[f"t{t}"] = {
                "headline": rate_with_ci(mats(sets, "d_", lambda r: tiers_of(r, "d_"), t)),
                "neg_control": rate_with_ci(mats(sets, "d_", lambda r: ["T0_own", "R0_rot"], t)),
                "all_isolates": rate_with_ci(mats(sets, "d_", lambda r: tiers_of(r, "d_"), t, passing=False)),
                "core_only": rate_with_ci(mats(sets, "dcore_", lambda r: tiers_of(r, "dcore_"), t)),
                "edge_mask_posthoc": rate_with_ci(mats(sets, "dmask_", lambda r: tiers_of(r, "dmask_"), t)),
                "leave_one_set_out": {s: rate_with_ci(mats([x for x in sets if x != s], "d_", lambda r: tiers_of(r, "d_"), t))
                                      for s in sets} if len(sets) > 1 else {},
            }
        res["arms"][arm] = a
    json.dump(res, open(outdir / "summary.json", "w"), indent=1)

    lines = ["| Arm | t | Crossing / pairs | Rate (95% CI) | Neg. control | Core-only | All isolates | Edge mask (post hoc) |", "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    f = lambda r: f"{r['rate']:.4f} ({r['ci95'][0]:.4f} to {r['ci95'][1]:.4f})"
    for arm, a in res["arms"].items():
        for t in THRESHOLDS:
            h = a[f"t{t}"]
            lines.append(f"| {arm} | {t} | {h['headline']['crossing']} / {h['headline']['pairs']} | {f(h['headline'])} | "
                         f"{h['neg_control']['crossing']} | {h['core_only']['crossing']} | {h['all_isolates']['crossing']} | "
                         f"{h['edge_mask_posthoc']['crossing']} ({f(h['edge_mask_posthoc'])}) |")
    lines += ["", "| Set | t | Crossing | Neg. control | Coverage-flagged | Crossing and coverage-flagged | Crossing and n-flag | Max crossings, one isolate |",
              "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for s, e in res["sets"].items():
        for t in THRESHOLDS:
            x = e[f"t{t}"]
            lines.append(f"| {s} | {t} | {x['crossing']} / {e['pairs_pass']} | {x['neg_control']} | {x['coverage_flagged']} | "
                         f"{x['crossing_and_coverage_flagged']} | {x['crossing_and_n_flag']} | {x['max_crossings_one_isolate']} |")
    (outdir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

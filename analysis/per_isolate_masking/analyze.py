"""Tables for the per-isolate masking report.

Usage: python3 analyze.py RES_DIR REVIEW_RESULTS_DIR > tables.md
Reads RES_DIR/<set>.npz written by run_set.py. REVIEW_RESULTS_DIR holds the
repo matrices of the review bundle (labels/results/*_matrix.tsv).
"""
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pim  # noqa: E402

RES, REV = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ("", "")
MAT = {"kleb39": "kleb_h1_matrix.tsv", "ec150": "ec150_matrix.tsv",
       "ec144": "ec144_matrix.tsv", "cj300": "cj300_matrix.tsv"}


def read_matrix(path):
    rows = list(csv.reader(open(path), delimiter="\t"))
    names = rows[0][1:]
    return names, np.array([[float(x) for x in r[1:]] for r in rows[1:]])


def rate(D):
    v, t = pim.violations(D)
    return v, t, v / t


def close_rate(D, lim):
    """Violation rate among triples whose three distances are all <= lim."""
    N = len(D)
    bi, ci = np.triu_indices(N, 1)
    v = t = 0
    mx = 0
    for a in range(N):
        sel = bi > a
        ab, ac, bc = D[a][bi[sel]], D[a][ci[sel]], D[bi[sel], ci[sel]]
        c = (ab <= lim) & (ac <= lim) & (bc <= lim)
        ex = np.maximum.reduce([ab - ac - bc, ac - ab - bc, bc - ab - ac])
        v += int(((ex > 0) & c).sum())
        t += int(c.sum())
        if c.any():
            mx = max(mx, int(ex[c].max()))
    return v, t, mx


def per_mb(d, n):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(n > 0, d / n * 1e6, 0.0)


def tags(z):
    return [k[2:] for k in z.files if k.startswith("d_") and not k.startswith("d_core_") and k != "d_0"
            and k[2:] != "0"]


def lemma_sets():
    print("## Triangle violations over distinct triples\n")
    print("| set | N | arm | violating | rate | excess >= 3 | excess >= 5 | max excess | close triples (all d <= 25): violating / total | close excess >= 3 | close max | rate on d per Mb |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s, f in MAT.items():
        p = os.path.join(RES, s + ".npz")
        if not os.path.exists(p):
            continue
        z = np.load(p)
        names = [str(x) for x in z["names"]]
        rn, R = read_matrix(os.path.join(REV, f))
        idx = [rn.index(n) for n in names]
        R = R[np.ix_(idx, idx)]
        arms = [("pairwise filter (repo matrix)", R, None), ("no filter (n term only)", z["d0"], z["n0"])]
        for t in tags(z):
            arms.append((f"per-isolate {t}", z["d_" + t], z["n_" + t]))
            if "d_core_" + t in z.files:
                arms.append((f"diagnostic: frozen panel core + {t}", z["d_core_" + t], z["n_core_" + t]))
        for lab, D, Nn in arms:
            a = pim.violation_stats(D)
            c = pim.violation_stats(D, 25)
            pm = ""
            if Nn is not None:
                pm = f"{pim.violation_stats(per_mb(D, Nn))['viol'] / a['total']:.4f}"
            print(f"| {s} | {len(D)} | {lab} | {a['viol']} | {a['viol'] / a['total']:.4f} | {a['ge3']} | {a['ge5']} | {a['max']} | "
                  f"{c['viol']} / {c['total']} | {c['ge3']} | {c['max']} | {pm} |")
    print()


def agreement():
    print("## Agreement of per-isolate d with the pairwise filter (repo matrix), pairs with pairwise d <= 25\n")
    print("| set | arm | pairs | per-isolate d equal | within 1 | within 2 | per-isolate lower by 3 or more | per-isolate higher by 3 or more |")
    print("|---|---|---|---|---|---|---|---|")
    for s, f in MAT.items():
        p = os.path.join(RES, s + ".npz")
        if not os.path.exists(p):
            continue
        z = np.load(p)
        names = [str(x) for x in z["names"]]
        rn, R = read_matrix(os.path.join(REV, f))
        idx = [rn.index(n) for n in names]
        R = R[np.ix_(idx, idx)]
        iu = np.triu_indices(len(R), 1)
        close = R[iu] <= 25
        for lab, D in [("no filter", z["d0"])] + [(t, z["d_" + t]) for t in tags(z)]:
            x = D[iu][close] - R[iu][close]
            print(f"| {s} | {lab} | {close.sum()} | {np.mean(x == 0):.3f} | {np.mean(abs(x) <= 1):.3f} | "
                  f"{np.mean(abs(x) <= 2):.3f} | {int((x <= -3).sum())} | {int((x >= 3).sum())} |")
    print()


def truth_table(title, names, arms, a, b, truth):
    """arms: dict label -> function(i, j) or matrix. a, b: name arrays; truth array."""
    ix = {n: i for i, n in enumerate(names)}
    I = np.array([ix[x] for x in a])
    J = np.array([ix[x] for x in b])
    print(f"## {title}\n")
    print("| arm | " + " | ".join(f"sens t={t} | false links t={t} (truth > t) | far false links t={t} (truth >= t+3)" for t in (2, 5, 10)) + " | mean abs error truth <= 25 |")
    print("|---|" + "---|" * 10)
    for lab, M in arms.items():
        d = M[I, J] if not callable(M) else np.array([M(i, j) for i, j in zip(I, J)])
        ok = ~np.isnan(d)
        cells = []
        for t in (2, 5, 10):
            tp = (truth <= t) & ok
            sens = (d[tp] <= t).mean() if tp.any() else float("nan")
            fl = int(((truth > t) & ok & (d <= t)).sum())
            ff = int(((truth >= t + 3) & ok & (d <= t)).sum())
            cells.append(f"{sens:.3f} ({int((d[tp] <= t).sum())}/{int(tp.sum())}) | {fl} | {ff}")
        sel = (truth <= 25) & ok
        mae = np.abs(d[sel] - truth[sel]).mean()
        print(f"| {lab} | " + " | ".join(cells) + f" | {mae:.3f} |")
    print()


if __name__ == "__main__":
    lemma_sets()
    agreement()

"""Run label rules on a real pairwise table under two distance definitions.
Usage: run_real_table.py PAIRS.tsv ORDER.tsv COL_V1 COL_V2 [QC_COL]
ORDER.tsv: one genome name per line, in public order."""
import csv, json, sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from schemes import *

def load(pairs, order, c1, c2, qc=None):
    names = [l.strip() for l in open(order) if l.strip()]
    idx = {n: i for i, n in enumerate(names)}
    N = len(names)
    D1 = np.full((N, N), 10**6, dtype=np.int64); D2 = D1.copy()
    np.fill_diagonal(D1, 0); np.fill_diagonal(D2, 0)
    for r in csv.DictReader(open(pairs), delimiter="\t"):
        if qc and r.get(qc) not in (None, "True"):
            continue
        a, b = r["a"], r["b"]
        if a not in idx or b not in idx or r[c1] in ("NA", "") or r[c2] in ("NA", ""):
            continue
        i, j = idx[a], idx[b]
        D1[i, j] = D1[j, i] = int(r[c1]); D2[i, j] = D2[j, i] = int(r[c2])
    return names, D1, D2

def delta_table(D1, D2):
    N = D1.shape[0]; iu = np.triu_indices(N, 1)
    d1, dd = D1[iu], np.abs(D2[iu] - D1[iu])
    ok = d1 < 10**6
    out = {}
    for lo, hi in [(0, 5), (6, 10), (11, 25), (26, 50), (51, 100), (101, 250), (251, 400)]:
        m = ok & (d1 >= lo) & (d1 <= hi)
        if m.any():
            out[f"{lo}-{hi}"] = dict(pairs=int(m.sum()), mean=round(float(dd[m].mean()), 2),
                                     p95=float(np.percentile(dd[m], 95)), p99=float(np.percentile(dd[m], 99)), max=int(dd[m].max()))
    return out

def experiment(D1, D2, hvec):
    N = D1.shape[0]
    res = {}
    td1 = top_down(D1); bu1, a1 = bottom_up(D1); lin1, la1 = lin_typified(D1); sl1 = single_linkage(D1)
    res["within"] = {k: pair_metrics(D1, f) for k, f in [("TD", td1), ("BU", bu1), ("LIN", lin1), ("SL", sl1)]}
    iu = np.triu_indices(N, 1)
    def coarse(f, lt, lc):
        close = D1[iu] <= LEVELS[lt]
        return int((close & (f[iu[0], lc] != f[iu[1], lc])).sum()), int(close.sum())
    res["split_5_at_25"] = {k: coarse(f, 5, 3) for k, f in [("TD", td1), ("BU", bu1), ("LIN", lin1)]}
    res["split_5_at_10"] = {k: coarse(f, 5, 4) for k, f in [("TD", td1), ("BU", bu1), ("LIN", lin1)]}
    h0 = np.zeros(L, int)
    rows = {
        "TD_memoryless": top_down(D2),
        "TD_typified_h": top_down(D2, prev=td1, h=hvec),
        "BU_memoryless": bottom_up(D2)[0],
        "BU_typified_h0": bottom_up(D2, prev_attach=a1, h=h0)[0],
        "BU_typified_h": bottom_up(D2, prev_attach=a1, h=hvec)[0],
        "LIN_memoryless": lin_typified(D2)[0],
        "LIN_typified_h": lin_typified(D2, prev_attach=la1, h=hvec)[0],
        "SL_memoryless": single_linkage(D2),
    }
    base = {"TD": td1, "BU": bu1, "LIN": lin1, "SL": sl1}
    res["cross"] = {}
    for k, f2 in rows.items():
        c, p = change_rate(base[k.split("_")[0]], f2, range(N))
        res["cross"][k] = dict(cluster=c.round(3).tolist(), prefix=p.round(3).tolist())
    return res

if __name__ == "__main__":
    pairs, order, c1, c2 = sys.argv[1:5]
    qc = sys.argv[5] if len(sys.argv) > 5 else None
    hmode = sys.argv[6] if len(sys.argv) > 6 else "1+2pct"
    names, D1, D2 = load(pairs, order, c1, c2, qc)
    keep = np.flatnonzero((D1 < 10**6).sum(axis=1) > 1)
    D1, D2 = D1[np.ix_(keep, keep)], D2[np.ix_(keep, keep)]
    hfn = {"1+2pct": lambda t: 1 + int(np.ceil(0.02 * t)), "2+5pct": lambda t: 2 + int(np.ceil(0.05 * t))}[hmode]
    hvec = np.array([hfn(t) for t in LEVELS])
    out = dict(N=int(len(keep)), c1=c1, c2=c2, h=hvec.tolist(), delta=delta_table(D1, D2))
    out.update(experiment(D1, D2, hvec))
    print(json.dumps(out))

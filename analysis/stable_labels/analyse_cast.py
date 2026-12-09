"""Real CAST distances on 160 public Enteritidis assemblies: how far d moves when
the spec changes (filter on vs off at k 31; k 31 vs k 25), and what that does to
labels under recompute vs founder-anchored migration.
Usage: analyse_cast.py PAIRS_K31.tsv[.gz] [PAIRS_K25.tsv[.gz]] ORDER_LIST.tsv
ORDER_LIST: genome names in public order (first column), here the GenBank accession.
The filter ran only where unfiltered d <= 60; elsewhere filtered d := unfiltered d."""
import csv, gzip, json, sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from schemes import *
from run_real_table import delta_table

def read(p, names):
    idx = {n: i for i, n in enumerate(names)}; N = len(names)
    d = np.zeros((N, N), np.int64); f = d.copy(); n = d.copy()
    fh = gzip.open(p, "rt") if p.endswith(".gz") else open(p)
    for r in csv.DictReader(fh, delimiter="\t"):
        i, j = idx[r["a"]], idx[r["b"]]
        d[i, j] = d[j, i] = int(r["d"]); n[i, j] = n[j, i] = int(r["n"])
        x = r["d_f_1000_0.001"]
        f[i, j] = f[j, i] = int(x) if x != "NA" else int(r["d"])
    return d, f, n

def compare(D1, D2, label):
    N = D1.shape[0]
    out = dict(change=label, delta=delta_table(D1, D2))
    td1 = top_down(D1); bu1, a1 = bottom_up(D1)
    hfix = np.array([1 + int(np.ceil(0.02 * t)) for t in LEVELS])
    hcal = band_from_pairs(D1, D2, bu_pairs(a1))
    hcal_td = band_from_pairs(D1, D2, td_pairs(td1))
    out["h_calibrated_BU"] = hcal.tolist()
    out["h_calibrated_TD"] = hcal_td.tolist()
    rows = {
        "TD_recompute": (td1, top_down(D2)),
        "BU_recompute": (bu1, bottom_up(D2)[0]),
        "SL_recompute": (single_linkage(D1), single_linkage(D2)),
        "TD_migration_h0": (td1, top_down(D2, prev=td1, h=np.zeros(L, int))),
        "TD_migration_fixed": (td1, top_down(D2, prev=td1, h=hfix)),
        "TD_migration_calibrated": (td1, top_down(D2, prev=td1, h=hcal_td)),
        "BU_migration_fixed": (bu1, bottom_up(D2, prev_attach=a1, h=hfix)[0]),
        "BU_migration_calibrated": (bu1, bottom_up(D2, prev_attach=a1, h=hcal)[0]),
    }
    out["churn"] = {}
    for k, (f1, f2) in rows.items():
        c, p = change_rate(f1, f2, range(N))
        out["churn"][k] = dict(prefix_t5=round(float(p[5]), 4), prefix_t0=round(float(p[7]), 4), cluster_t5=round(float(c[5]), 4))
    return out

if __name__ == "__main__":
    names = [l.rstrip("\n").split("\t")[0] for l in open(sys.argv[-1]) if l.strip()]
    d31, f31, n31 = read(sys.argv[1], names)
    res = dict(N=len(names))
    iu = np.triu_indices(len(names), 1)
    res["pairs_by_filtered_d"] = {str(t): int((f31[iu] <= t).sum()) for t in LEVELS}
    res["filter_on_vs_off_k31"] = compare(d31, f31, "unfiltered -> filtered, k 31")
    td, bu = top_down(f31), bottom_up(f31)[0]
    w = {k: pair_metrics(f31, f)[5] for k, f in [
        ("TD", td), ("BU", bu), ("LIN", lin_codes(f31)), ("SL", single_linkage(f31)),
        ("TD_bridges", founder_bridges(f31, td)), ("BU_bridges", founder_bridges(f31, bu))]}
    res["within_k31_filtered_t5"] = w
    close = f31[iu] <= 5
    res["close_pairs_t5_by_d"] = np.bincount(f31[iu][close], minlength=6).tolist()
    sl5 = single_linkage(f31)[:, 5]
    res["single_linkage_t5_group_sizes"] = sorted((int(c) for c in np.unique(sl5, return_counts=True)[1] if c > 1), reverse=True)
    if len(sys.argv) > 3:
        d25, f25, n25 = read(sys.argv[2], names)
        res["k31_vs_k25_unfiltered"] = compare(d31, d25, "k 31 -> k 25, unfiltered")
        res["k31_vs_k25_filtered"] = compare(f31, f25, "k 31 -> k 25, filtered")
        res["n_ratio_k25_over_k31_median"] = float(np.median(n25[iu] / n31[iu]))
    print(json.dumps(res, indent=1))

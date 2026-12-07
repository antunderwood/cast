"""Why R2 and the SPEC 4 filter disagree on two PoC recombinant pairs.

1. OB05 against OB11: mismatch clusters on OB05 contig 10, which of them the filter
   masks under exact CAST and under R2, and the distance from the last import SNP to
   the next mismatch.
2. OB05 against OB17 (two imports): the filter threshold under exact CAST and R2, and
   the mismatches that R2 leaves unmasked but exact CAST masks.
3. OB05 lab B copy against OB19: filtered d under SPEC 4 and the two proposed variants.

Run: python3 diagnose_filter.py DATA
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402

D = sys.argv[1]


def prof(key):
    return R.profile(cast.read_fasta(f"{D}/{key}.fa"))


def rows_for(pa, pb):
    ia, ib, mism = R.exact(pa, pb)
    er = R.exact_rows(pa, pb, ia, ib, mism)
    brs = R.brackets(pa, pb, ia, ib)
    _, _, r2 = R.bracket_rescue(pa, pb, ia, ib, allow_dp=True, brs=brs)
    return {"exact": er, "R2": np.concatenate([er, r2]) if len(r2) else er}


def spec4_drop(rows):
    m = rows[:, 4].astype(bool)
    thr = R._threshold(int(m.sum()), len(rows), 1000, 1e-3)
    drop = R._scan(rows[:, 0], rows[:, 1], m, thr, 1000) | R._scan(rows[:, 2], rows[:, 3], m, thr, 1000)
    return m, drop, thr


P = {k: prof(k) for k in ("OB05@labA", "OB11@labA", "OB17@labA", "OB05@labB", "OB19@labA")}

print("1. OB05 against OB11 (truth 16): mismatches on OB05 contig 10")
rs = rows_for(P["OB05@labA"], P["OB11@labA"])
for nm, rows in rs.items():
    m, drop, thr = spec4_drop(rows)
    sel = (rows[:, 0] == 10) & m
    pos, dr = rows[sel, 1], drop[sel]
    o = np.argsort(pos, kind="stable")
    pos, dr = pos[o], dr[o]
    brk = np.flatnonzero(np.diff(pos) > 3000)
    st, en = np.concatenate([[0], brk + 1]), np.concatenate([brk, [len(pos) - 1]])
    print(f"  {nm}: threshold {thr}, filtered d {int((m & ~drop).sum())}")
    for s, e in zip(st, en):
        print(f"    positions {pos[s]} to {pos[e]}: {e - s + 1} mismatches, {int(dr[s:e + 1].sum())} masked")
    last = pos[np.flatnonzero(pos < 88000)[-1]]
    print(f"    last mismatch before 88,000: {last}; next mismatch: 88697 "
          f"({88697 - last} bases later), masked: {bool(dr[pos == 88697][0])}")

print("\n2. OB05 against OB17 (truth 18): threshold and import SNPs left unmasked")
rs = rows_for(P["OB05@labA"], P["OB17@labA"])
kept = {}
for nm, rows in rs.items():
    m, drop, thr = spec4_drop(rows)
    k = rows[m & ~drop]
    kept[nm] = {(int(c), int(p)) for c, p in k[:, :2]}
    d, n = int(m.sum()), len(rows)
    print(f"  {nm}: raw d {d}, n {n}, expected mismatches per 1,000 sites {1000 * d / n:.2f}, "
          f"threshold {thr}, filtered d {len(k)}")
extra = sorted(kept["R2"] - kept["exact"])
print(f"  kept by R2 only: {len(extra)} mismatches, OB05 contig and position {extra[0]} to {extra[-1]}")
used = R.recomb_filter_iter(rs["R2"])[3]
print(f"  R2 with the iterated threshold (F2): thresholds {used}, filtered d {R.recomb_filter_iter(rs['R2'])[0]}")

print("\n3. OB05 lab B copy against OB19 (truth 11)")
for a in ("OB05@labA", "OB05@labB"):
    rs = rows_for(P[a], P["OB19@labA"])
    for nm, rows in rs.items():
        print(f"  {a} {nm}: F0 {R.recomb_filter(rows)[0]}, F1 {R.recomb_filter_free(rows)[0]}, "
              f"F2 {R.recomb_filter_iter(rows)[0]}")

"""Recombination filter variants with exact CAST and R2, on PoC pairs where the filter matters.

Filters:
  F0  SPEC 4 with the union mask of decision record 0002 (rescue.recomb_filter)
  F1  forward and backward windows inside each contig (rescue.recomb_filter_free)
  F2  F1, with the background rate estimated again from unmasked positions until the
      threshold stops falling (rescue.recomb_filter_iter)

Pair sets (truth is truth.json "pan", as in poc_population.py):
  R  every lab A pair with truth <= 50 that includes a recombinant (OB05 or OB17)
  X  OB05 lab B copy (120 contig breaks, 2 injected base errors) against each lab A
     outbreak isolate with truth <= 50; compared with the lab A copy of the same pair
  C  seeded sample of 60 lab A clonal pairs with truth <= 50
  M  seeded sample of 60 lab A pairs with truth 51 to 2,000
  F  the 60 seeded pairs with truth over 2,000 from poc_population.py (optional)

Run: python3 check_filter.py DATA results        (sets R, X, C, M: results/filter_check.tsv and .md)
     python3 check_filter.py DATA results F      (set F: results/filter_check_F.tsv and .md)
"""
import itertools
import json
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402

D, OUT = sys.argv[1], sys.argv[2]
SETS = sys.argv[3] if len(sys.argv) > 3 else "RXCM"
truth = json.load(open(f"{D}/truth.json"))
names = truth["names"]
REC = set(truth["recomb"])


def T(a, b):
    return truth["pan"].get(f"{a}|{b}", truth["pan"].get(f"{b}|{a}"))


def prof(key):
    return R.profile(cast.read_fasta(f"{D}/{key}.fa"))


PROF = {}


def _pair(job):
    s, a, b = job
    pa, pb = PROF[a], PROF[b]
    ia, ib, mism = R.exact(pa, pb)
    er = R.exact_rows(pa, pb, ia, ib, mism)
    brs = R.brackets(pa, pb, ia, ib)
    _, _, r2 = R.bracket_rescue(pa, pb, ia, ib, allow_dp=True, brs=brs)
    out = {"set": s, "a": a, "b": b, "truth": T(a.split("@")[0], b.split("@")[0])}
    for m, rows in (("exact", er), ("R2", np.concatenate([er, r2]) if len(r2) else er)):
        out[f"{m}_d"] = int(rows[:, 4].sum())
        out[f"{m}_F0"] = R.recomb_filter(rows)[0]
        out[f"{m}_F1"] = R.recomb_filter_free(rows)[0]
        fd, _, _, used = R.recomb_filter_iter(rows)
        out[f"{m}_F2"] = fd
        out[f"{m}_thr"] = "/".join(map(str, used))
    return out


def main():
    rng = np.random.default_rng(20261206)
    allp = list(itertools.combinations(names, 2))
    rset = [(a, b) for a, b in allp if T(a, b) <= 50 and (a in REC or b in REC)]
    clonal = [(a, b) for a, b in allp if T(a, b) <= 50 and a not in REC and b not in REC]
    mid = [(a, b) for a, b in allp if 50 < T(a, b) <= 2000]
    cset = [clonal[i] for i in sorted(rng.choice(len(clonal), 60, replace=False))]
    mset = [mid[i] for i in sorted(rng.choice(len(mid), 60, replace=False))]
    xset = [n for n in names if n.startswith("OB") and n != "OB05" and T("OB05", n) <= 50]
    jobs = [("R", a + "@labA", b + "@labA") for a, b in rset]
    jobs += [("X", "OB05@labB", n + "@labA") for n in xset]
    jobs += [("C", a + "@labA", b + "@labA") for a, b in cset]
    jobs += [("M", a + "@labA", b + "@labA") for a, b in mset]
    far = [(a, b) for a, b in allp if T(a, b) > 2000]
    jobs += [("F", a + "@labA", b + "@labA")
             for a, b in (far[i] for i in sorted(np.random.default_rng(20261205).choice(len(far), 60, replace=False)))]
    jobs = [j for j in jobs if j[0] in SETS]
    for k in sorted({x for j in jobs for x in j[1:]}):
        PROF[k] = prof(k)
    with mp.get_context("fork").Pool(2) as pool:
        rows = pool.map(_pair, jobs, chunksize=4)
    cols = list(rows[0])
    tag = "" if SETS == "RXCM" else f"_{SETS}"
    with open(f"{OUT}/filter_check{tag}.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    lines = summarise(rows)
    open(f"{OUT}/filter_check{tag}.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def summarise(rows):
    lines = ["# Recombination filter variants (check_filter.py)", "",
             "| Pair set | Pairs | Method | Filter | Equal to truth | Mean abs error | Max over | Max under |",
             "| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |"]
    for s, label in (("R", "R: recombinant, truth <= 50"), ("X", "X: OB05 lab B copy, truth <= 50"),
                     ("C", "C: clonal sample, truth <= 50"), ("M", "M: sample, truth 51 to 2,000"),
                     ("F", "F: sample, truth over 2,000")):
        sel = [r for r in rows if r["set"] == s]
        if not sel:
            continue
        for m in ("exact", "R2"):
            for f in ("F0", "F1", "F2"):
                err = [r[f"{m}_{f}"] - r["truth"] for r in sel]
                lines.append(f"| {label} | {len(sel)} | {m} | {f} | {100 * sum(e == 0 for e in err) / len(sel):.1f}% | "
                             f"{sum(abs(e) for e in err) / len(sel):.2f} | {max(0, max(err))} | {max(0, -min(err))} |")
        if s == "F":
            for m in ("exact", "R2"):
                for f in ("d", "F0", "F1", "F2"):
                    ratio = sum(r[f"{m}_{f}"] for r in sel) / sum(r["truth"] for r in sel)
                    lines.append(f"| {label} | {len(sel)} | {m} | {f}: d / truth | {ratio:.3f} | | | |")
    # cross-lab change: OB05 lab B copy against the lab A copy of the same pair
    if not any(r["set"] == "X" for r in rows):
        return lines
    la = {(r["a"].split("@")[0], r["b"].split("@")[0]): r for r in rows if r["set"] == "R"}
    la.update({(k[1], k[0]): v for k, v in list(la.items())})
    lines += ["", "Change in filtered d when OB05 is the lab B copy instead of the lab A copy:", "",
              "| Method | Filter | Pairs | Min change | Max change | Pairs changed by more than 2 |",
              "| --- | --- | ---: | ---: | ---: | ---: |"]
    xs = [r for r in rows if r["set"] == "X"]
    for m in ("exact", "R2"):
        for f in ("F0", "F1", "F2"):
            ch = [r[f"{m}_{f}"] - la[("OB05", r["b"].split("@")[0])][f"{m}_{f}"] for r in xs]
            lines.append(f"| {m} | {f} | {len(ch)} | {min(ch)} | {max(ch)} | {sum(abs(c) > 2 for c in ch)} |")
    return lines


if __name__ == "__main__":
    main()

"""Score exclusion rules and two label rules for one species (#61, #69).

Usage: python3 -I analyse.py WORK_DIR/<species> OUT_PREFIX

Inputs: order.txt (genomes in date order), pairs.tsv (all-pairs table of
examples/stable_labels_allpairs), genomes.tsv (role, PDS cluster).

Truth for exclusion is the direct filtered d of the pair. F = the founders of
B under the leader rule (top_down of analysis/stable_labels/schemes.py), as in
the 2026-12-09 Enteritidis check. A pair is "close" at t when filtered
d(A, B) <= t; "far" when d(A, B) > 2t + 10. Exclusion rules:
  current:   L = max(0, |f(A,F) - f(B,F)| - M(A,F) - M(B,F)) > t + 2
  slack s:   L > t + 2 + s * max(f(A,F), f(B,F))
  gap g:     current, but skip F when |n(A,F) - n(B,F)| / min(...) > g
  nearF k:   current, but use F only when max(f(A,F), f(B,F)) <= k t + 10
Label rules, on filtered d:
  leader:    SPEC 7.3 leader rule (top_down)
  hiercc:    join the cluster of the nearest earlier genome within t (ties:
             oldest cluster); clusters never merge (Zhou et al. 2021)
For each label rule: pairs within t in different clusters (splits), and the
largest filtered d inside one cluster (width).
The 90% shared-site rule of SPEC 7.3 is not applied here.
Writes OUT_PREFIX.exclusion.tsv, OUT_PREFIX.labels.tsv, OUT_PREFIX.culprits.tsv.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stable_labels"))
from schemes import LEVELS, top_down  # noqa: E402

TS = (2, 5, 10, 25, 100)


def read(d):
    names = [x.strip() for x in open(os.path.join(d, "order.txt")) if x.strip()]
    idx = {n: i for i, n in enumerate(names)}
    N = len(names)
    u = np.zeros((N, N), np.int64)
    f = u.copy()
    n = u.copy()
    for r in csv.DictReader(open(os.path.join(d, "pairs.tsv")), delimiter="\t"):
        i, j = idx[r["a"]], idx[r["b"]]
        u[i, j] = u[j, i] = int(r["d"])
        n[i, j] = n[j, i] = int(r["n"])
        x = r["d_f_1000_0.001"]
        f[i, j] = f[j, i] = int(x) if x != "NA" else int(r["d"])
    return names, u, f, n


def hiercc(f):
    N = f.shape[0]
    lab = np.full((N, len(LEVELS)), -1)
    for g in range(N):
        for li, t in enumerate(LEVELS):
            if g == 0:
                lab[g, li] = 0
                continue
            e = np.arange(g)
            ok = e[f[g, e] <= t]
            if len(ok) == 0:
                lab[g, li] = g
            else:
                best = min(ok, key=lambda b: (f[g, b], lab[b, li]))
                lab[g, li] = lab[best, li]
    return lab


def label_scores(f, lab):
    N = f.shape[0]
    out = []
    for li, t in enumerate(LEVELS):
        if t not in TS and t not in (50, 250, 0):
            continue
        iu = np.triu_indices(N, 1)
        close = f[iu] <= t
        diff = lab[iu[0], li] != lab[iu[1], li]
        width = 0
        sizes = []
        for c in set(lab[:, li]):
            m = np.flatnonzero(lab[:, li] == c)
            sizes.append(len(m))
            if len(m) > 1:
                width = max(width, int(f[np.ix_(m, m)].max()))
        out.append((int(t), int(close.sum()), int((close & diff).sum()),
                    len(sizes), max(sizes), width))
    return out


def main(d, prefix):
    names, u, f, n = read(d)
    N = len(names)
    M = u - f
    td = top_down(f)
    Fs = [sorted(set(int(x) for x in td[b])) for b in range(N)]

    def L(a, b, F):
        return max(0, abs(f[a, F] - f[b, F]) - M[a, F] - M[b, F])

    rules = [("current", lambda a, b, F, t: L(a, b, F) > t + 2)]
    for s in (0.02, 0.04, 0.06):
        rules.append((f"slack_{s}", lambda a, b, F, t, s=s:
                      L(a, b, F) > t + 2 + s * max(f[a, F], f[b, F])))
    for g in (0.02, 0.01, 0.005):
        rules.append((f"gap_{g}", lambda a, b, F, t, g=g:
                      abs(n[a, F] - n[b, F]) / min(n[a, F], n[b, F]) <= g
                      and L(a, b, F) > t + 2))
    for k in (2, 4):
        rules.append((f"nearF_{k}t+10", lambda a, b, F, t, k=k:
                      max(f[a, F], f[b, F]) <= k * t + 10 and L(a, b, F) > t + 2))
    rules.append(("nearF_4t+10_slack_0.04", lambda a, b, F, t:
                  max(f[a, F], f[b, F]) <= 4 * t + 10
                  and L(a, b, F) > t + 2 + 0.04 * max(f[a, F], f[b, F])))
    culprit = {}
    with open(prefix + ".exclusion.tsv", "w") as w:
        w.write("rule\tt\tclose\tfalse_excluded\tfar\tpower\n")
        for name, rule in rules:
            for t in TS:
                close = fx = far = fex = 0
                for a in range(N):
                    for b in range(N):
                        if a == b:
                            continue
                        hit = [F for F in Fs[b] if F not in (a, b) and rule(a, b, F, t)]
                        if f[a, b] <= t:
                            close += 1
                            fx += bool(hit)
                            if name == "current":
                                for F in hit:
                                    culprit[(t, F)] = culprit.get((t, F), 0) + 1
                        elif f[a, b] > 2 * t + 10:
                            far += 1
                            fex += bool(hit)
                w.write(f"{name}\t{t}\t{close}\t{fx}\t{far}\t{fex / max(far, 1):.3f}\n")
    med = np.array([np.median(np.delete(n[i], i)) for i in range(N)])
    with open(prefix + ".culprits.tsv", "w") as w:
        w.write("t\tfounder\tfalse_exclusions\tmedian_n\tmedian_n_rank_of_N\tN\n")
        rank = {i: r + 1 for r, i in enumerate(np.argsort(-med))}
        for (t, F), c in sorted(culprit.items()):
            w.write(f"{t}\t{names[F]}\t{c}\t{int(med[F])}\t{rank[F]}\t{N}\n")
    with open(prefix + ".labels.tsv", "w") as w:
        w.write("rule\tt\tpairs_within_t\tsplits\tclusters\tlargest_cluster\twidth_max_d\n")
        for rname, lab in (("leader", td), ("hiercc", hiercc(f))):
            for row in label_scores(f, lab):
                w.write(rname + "\t" + "\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

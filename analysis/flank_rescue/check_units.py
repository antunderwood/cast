"""Unit checks for the rescue prototype. Run: python3 check_units.py
Exits non-zero on the first failed check."""
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402  (path set by rescue)

rng = np.random.default_rng(20261205)
ALPH = np.array(list("ACGT"))


def s(codes):
    return "".join(ALPH[codes])


def brute(x, y):
    """Plain O(nm) Gotoh with tuple scores (cost, subs, events), lexicographic min."""
    n, m = len(x), len(y)
    INF = (10**9, 0, 0)

    def add(t, c, sb, e):
        return (t[0] + c, t[1] + sb, t[2] + e)
    M = [[INF] * (m + 1) for _ in range(n + 1)]
    X = [[INF] * (m + 1) for _ in range(n + 1)]
    Y = [[INF] * (m + 1) for _ in range(n + 1)]
    M[0][0] = (0, 0, 0)
    for i in range(n + 1):
        for j in range(m + 1):
            if i > 0 and j > 0:
                mis = x[i - 1] != y[j - 1]
                best = min(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
                M[i][j] = add(best, R.MIS if mis else 0, 1 if mis else 0, 0)
            if i > 0:
                X[i][j] = min(add(M[i - 1][j], R.GO + R.GE, 0, 1), add(X[i - 1][j], R.GE, 0, 0),
                              add(Y[i - 1][j], R.GO + R.GE, 0, 1))
            if j > 0:
                Y[i][j] = min(add(M[i][j - 1], R.GO + R.GE, 0, 1), add(Y[i][j - 1], R.GE, 0, 0),
                              add(X[i][j - 1], R.GO + R.GE, 0, 1))
    c, sb, e = min(M[n][m], X[n][m], Y[n][m])
    gapcols = (c - R.MIS * sb - R.GO * e) // R.GE
    return sb, e, (n + m - gapcols) // 2


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        sys.exit(1)


# 1. port check against the PoC profile
seq = s(rng.integers(0, 4, 30000))
contigs = [seq[:12000], seq[12000:]]
with tempfile.TemporaryDirectory() as td:
    fa = os.path.join(td, "x.fa")
    with open(fa, "w") as fh:
        for i, c in enumerate(contigs):
            fh.write(f">c{i}\n{c}\n")
    pc = cast.profile(fa)
pr = R.profile(contigs)
check("profile keys, alleles, positions, contigs equal cast.profile",
      all(np.array_equal(pc[k], pr[k]) for k in ("key", "base", "pos", "ctg")))

# 2. alignment: vectorised DP equals brute force; symmetric; strand independent
ok = True
for t in range(300):
    n = int(rng.integers(0, 25))
    x = rng.integers(0, 4, n).astype(np.uint8)
    y = x.copy()
    for _ in range(int(rng.integers(0, 4))):  # random edits
        kind = rng.integers(0, 3)
        if kind == 0 and len(y):
            p = rng.integers(0, len(y)); y[p] = (y[p] + rng.integers(1, 4)) % 4
        elif kind == 1:
            p = rng.integers(0, len(y) + 1)
            y = np.concatenate([y[:p], rng.integers(0, 4, rng.integers(1, 4)).astype(np.uint8), y[p:]])
        elif len(y) > 1:
            p = rng.integers(0, len(y)); y = np.delete(y, p)
    a1 = R.align_cost(x, y)
    a2 = R.align_cost(y, x)
    a3 = R.align_cost(R.revcomp(x), R.revcomp(y))
    b1 = brute(list(x), list(y))
    if not (a1 == a2 == a3 == b1):
        ok = False
        print("mismatch", s(x), s(y), a1, a2, a3, b1)
        break
check("vectorised DP equals brute force, symmetric and strand independent (300 random cases)", ok)

# 3. the review's cluster examples (cast-review-2026-12-04 section 2.1)
base = rng.integers(0, 4, 20000).astype(np.uint8)
A = R.profile([s(base)])
expect = {(5000,): (1, 1), (5000, 5010): (0, 2), (5000, 5016): (2, 2), (5000, 5005, 5010): (0, 3)}
for ps, (e_exact, e_r2) in expect.items():
    b = base.copy()
    for p in ps:
        b[p] = (b[p] + 1) % 4
    B = R.profile([s(b)])
    out = R.compare_all(A, B, recomb=False)
    check(f"SNPs at {list(ps)}: exact d={out['exact_d']} (expect {e_exact}), "
          f"R2 d={out['R2_d']} (expect {e_r2}), n exact {out['exact_n']} R2 {out['R2_n']}",
          out["exact_d"] == e_exact and out["R2_d"] == e_r2)

# 4. reverse-complemented, split B gives the same R2 result
b = base.copy()
for p in (3000, 3004, 9000, 9001, 15000):
    b[p] = (b[p] + 2) % 4
bs = s(b)
B1 = R.profile([bs])
rc = s(R.revcomp(b))
B2 = R.profile([rc[7000:], rc[:7000]])
o1 = R.compare_all(A, B1, recomb=False)
o2 = R.compare_all(A, B2, recomb=False)
o3 = R.compare_all(B2, A, recomb=False)
check(f"orientation and contig order: R2 d {o1['R2_d']} vs {o2['R2_d']} vs {o3['R2_d']} (truth 5)",
      o1["R2_d"] == 5 and o2["R2_d"] == 5 and o3["R2_d"] == 5 and o2["R2_n"] == o3["R2_n"])
# 5. recombination filter variants on synthetic rows: 100,000 sites on one contig,
#    10 isolated mismatches, a dense cluster (200 in 2,000 sites) and a weak cluster
#    (10 in 800 sites). B is the same contig in reverse orientation.
n_sites = 100_000
pos_a = np.arange(n_sites, dtype=np.int64)
mm = np.zeros(n_sites, np.int64)
mm[np.arange(5_000, 100_000, 10_000)] = 1                      # 10 isolated
mm[np.linspace(40_000, 41_999, 200).astype(np.int64)] = 1       # dense cluster
mm[np.linspace(70_000, 70_799, 10).astype(np.int64)] = 1        # weak cluster
zeros = np.zeros(n_sites, np.int64)
rows = np.column_stack([zeros, pos_a, zeros, n_sites - 1 - pos_a, mm])
swapped = rows[:, [2, 3, 0, 1, 4]]
f1, f2 = R.recomb_filter_free(rows), R.recomb_filter_iter(rows)
check(f"F1 masks the dense cluster only: filtered d {f1[0]} (expect 20)", f1[0] == 20)
check(f"F2 masks both clusters: filtered d {f2[0]} (expect 10), thresholds {f2[3]}",
      f2[0] == 10 and all(x >= y for x, y in zip(f2[3], f2[3][1:])) and f2[3][-1] >= 3)
check("F1 and F2 symmetric in argument order",
      R.recomb_filter_free(swapped) == f1 and R.recomb_filter_iter(swapped) == f2)

# 6. compare_dnadiff.py on a pair with known edits. The truth is written in the dnadiff
#    .snps format (show-snps -rlTHC: P1 SUB SUB P2 BUFF DIST LEN_R LEN_Q FRM FRM TAG
#    TAG, 1-based). Edits: 3 isolated SNPs; a cluster of 3 SNPs in 10 bp; a SNP 6 bp
#    before a 2 bp deletion; a 3 bp insertion. Expected values come from the edit
#    list, not from R2.
import compare_dnadiff as CD  # noqa: E402
ga = rng.integers(0, 4, 60000).astype(np.uint8)
snps = [5000, 15000, 25000, 30000, 30004, 30009, 40000]
dels = [(40006, 2)]       # (first deleted A position, length), 0-based
ins = [(50000, 3)]        # (A position of the base before the insertion, length)
gb, lines, ia_, ib_ = [], [], 0, 0
events = sorted([(p, "snp", 1) for p in snps] + [(p, "del", n) for p, n in dels] +
                [(p, "ins", n) for p, n in ins])
for p, kind, n in events:
    gb.extend(ga[ia_:p]); ib_ += p - ia_; ia_ = p       # copy up to p
    if kind == "snp":
        nb = (ga[p] + 1) % 4
        lines.append((p + 1, "ACGT"[ga[p]], "ACGT"[nb], ib_ + 1))
        gb.append(nb); ia_ += 1; ib_ += 1
    elif kind == "del":
        for i in range(n):
            lines.append((p + 1 + i, "ACGT"[ga[p + i]], ".", ib_))
        ia_ += n
    else:
        gb.append(ga[p]); ia_ += 1; ib_ += 1             # the base before the insertion
        new = rng.integers(0, 4, n).astype(np.uint8)
        for i in range(n):
            lines.append((p + 1, ".", "ACGT"[new[i]], ib_ + 1 + i))
        gb.extend(new); ib_ += n
gb.extend(ga[ia_:])
gb = np.array(gb, np.uint8)
with tempfile.TemporaryDirectory() as td:
    for acc, g in (("TA", ga), ("TB", gb)):
        os.makedirs(os.path.join(td, acc))
        with open(os.path.join(td, acc, acc + ".fa"), "w") as fh:
            fh.write(f">{acc}\n{s(g)}\n")
    with open(os.path.join(td, "TA_vs_TB.snps"), "w") as fh:
        for p1, s1, s2, p2 in lines:
            fh.write(f"{p1}\t{s1}\t{s2}\t{p2}\t1\t1\t{len(ga)}\t{len(gb)}\t1\t1\tTA\tTB\n")
    cd = CD.compare_pair(td, td, "TA", "TB")
exp = {"dnadiff_subs": 7, "dnadiff_indel_events": 2, "dd_site_agree": 3,
       "dd_bracket": 4, "brackets_with_subs": 2, "brackets_equal_count": 2,
       "R2_subs_over_dnadiff": 0, "R2_subs_under_dnadiff": 0,
       "exact_mismatch_not_in_dnadiff": 0, "brackets_with_indels": 2,
       "brackets_equal_indel_events": 2, "dd_no_bracket": 0, "dd_end": 0}
bad = {k: (cd[k], v) for k, v in exp.items() if cd[k] != v}
check(f"compare_dnadiff classifies the known edits (differences: {bad or 'none'})", not bad)
print("all unit checks passed")

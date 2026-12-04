"""CAST: context-addressed site typing (proof of concept).

A *site* is identified by its two flanks (k=31 -> 15 + 15 bases = 60 bits),
canonicalised over strands. No hashing is needed for identity, so IDs are exact
and collision-free. A profile is the set of (site_id, middle_base) for sites
whose flanks are single-copy in that genome, plus each site's position in the
isolate's own contigs (used only for the pairwise recombination filter).
"""
import numpy as np

K = 31
F = (K - 1) // 2  # flank length 15
MASK = (1 << (2 * F)) - 1
ENC = np.full(256, 255, np.uint8)
for i, c in enumerate(b"ACGT"):
    ENC[c] = i
    ENC[c + 32] = i


def read_fasta(path):
    seqs, cur = [], []
    for line in open(path):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def _rolling(codes, L):
    """Integer value of every L-mer (2 bits/base), forward strand."""
    n = len(codes) - L + 1
    v = np.zeros(n, np.uint64)
    for j in range(L):
        v = (v << np.uint64(2)) | codes[j:j + n].astype(np.uint64)
    return v


def _rc_vals(codes, L):
    rc = (3 - codes[::-1]).astype(np.uint8)
    return _rolling(rc, L)[::-1]  # rc value of L-mer starting at i (forward index)


def split_kmers(seq):
    codes = ENC[np.frombuffer(seq.encode(), np.uint8)]
    n = len(codes) - K + 1
    if n <= 0:
        return (np.zeros(0, np.uint64),) * 1 + (np.zeros(0, np.uint8), np.zeros(0, np.int64))
    bad = codes == 255
    codes = np.where(bad, 0, codes).astype(np.uint8)
    fw = _rolling(codes, F)
    rcv = _rc_vals(codes, F)
    left = fw[:n]; right = fw[F + 1:F + 1 + n]
    rleft = rcv[:n]; rright = rcv[F + 1:F + 1 + n]
    mid = codes[F:F + n]
    k_fw = (left << np.uint64(2 * F)) | right
    k_rc = (rright << np.uint64(2 * F)) | rleft
    use_rc = k_rc < k_fw
    key = np.where(use_rc, k_rc, k_fw)
    base = np.where(use_rc, 3 - mid, mid).astype(np.uint8)
    pal = k_rc == k_fw
    # windows containing an N/ambiguous base are dropped
    badc = np.convolve(bad.astype(np.int32), np.ones(K, np.int32), "valid") > 0
    ok = ~pal & ~badc
    pos = np.arange(n)[ok] + F
    return key[ok], base[ok], pos


def profile(path):
    """Return dict with sorted keys, bases, contig index and position (own coordinates)."""
    keys, bases, ctg, pos = [], [], [], []
    for ci, s in enumerate(read_fasta(path)):
        k, b, p = split_kmers(s)
        keys.append(k); bases.append(b); pos.append(p); ctg.append(np.full(len(k), ci, np.int32))
    keys = np.concatenate(keys); bases = np.concatenate(bases)
    pos = np.concatenate(pos); ctg = np.concatenate(ctg)
    order = np.argsort(keys, kind="stable")
    keys, bases, pos, ctg = keys[order], bases[order], pos[order], ctg[order]
    # single-copy filter: drop any site whose flanks occur more than once
    u, idx, cnt = np.unique(keys, return_index=True, return_counts=True)
    keep = idx[cnt == 1]
    return {"key": keys[keep], "base": bases[keep], "pos": pos[keep], "ctg": ctg[keep]}


def mix64(x):
    """splitmix64 finaliser: deterministic, public, uniform hash of a site id."""
    x = x.astype(np.uint64)
    with np.errstate(over="ignore"):
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        x = x ^ (x >> np.uint64(31))
    return x


def site_sketch(p, scale=1000):
    """Site-keyed FracMinHash: keep a site iff hash(flanks) < 2^64/scale.
    The middle base is NOT hashed, so every isolate that has the site keeps it,
    whatever allele it carries."""
    thr = np.uint64((2**64 - 1) // scale)
    m = mix64(p["key"]) < thr
    return {"key": p["key"][m], "base": p["base"][m], "scale": scale}


def kmer_sketch_fullkmers(path, scale=1000):
    """Conventional FracMinHash over canonical 31-mers (Mash/sourmash-like baseline)."""
    allk = []
    for s in read_fasta(path):
        codes = ENC[np.frombuffer(s.encode(), np.uint8)].astype(np.uint8)
        if len(codes) < K:
            continue
        fw = _rolling(codes, K); rc = _rc_vals(codes, K)
        allk.append(np.minimum(fw, rc))
    allk = np.unique(np.concatenate(allk))
    thr = np.uint64((2**64 - 1) // scale)
    return allk[mix64(allk) < thr]


def compare(a, b):
    ka, kb = a["key"], b["key"]
    j = np.searchsorted(kb, ka); j[j == len(kb)] = 0
    hit = kb[j] == ka
    ia = np.flatnonzero(hit); ib = j[hit]; common = ka[ia]
    mism = a["base"][ia] != b["base"][ib]
    return common, ia, ib, mism


def distance(a, b, recomb_filter=False, window=1000, alpha=1e-3):
    common, ia, ib, mism = compare(a, b)
    n = len(common); d = int(mism.sum())
    masked = 0
    if recomb_filter and d >= 3:
        # Pairwise, reference-free density test in isolate A's own coordinates.
        # Under clonal descent mismatches are ~uniform over shared sites; a window
        # of `window` sites holding many mismatches is flagged and all its sites removed.
        ctg = a["ctg"][ia].astype(np.int64); pos = a["pos"][ia].astype(np.int64)
        order = np.lexsort((pos, ctg)); mm = mism[order]; c = ctg[order]
        lam = d / n * window
        # Poisson upper tail threshold with Bonferroni over n/window windows
        from math import exp
        nwin = max(1, n // window)
        thr, cdf, term = 0, 0.0, exp(-lam)
        while True:
            cdf += term
            if 1 - cdf < alpha / nwin:
                break
            thr += 1; term *= lam / thr
        thr = max(thr + 1, 3)
        cs = np.concatenate([[0], np.cumsum(mm)])
        st = np.flatnonzero(mm)
        en = np.minimum(st + window, n)
        hit = ((cs[en] - cs[st]) >= thr) & (c[st] == c[en - 1])
        diffarr = np.zeros(n + 1, np.int64)
        np.add.at(diffarr, st[hit], 1); np.add.at(diffarr, en[hit], -1)
        drop = np.cumsum(diffarr)[:n] > 0
        masked = int((mm & drop).sum())
        d = int((mm & ~drop).sum()); n = int((~drop).sum())
    return d, n, masked


def sketch_compare(sa, sb):
    common, ia, ib = np.intersect1d(sa["key"], sb["key"], assume_unique=True, return_indices=True)
    mism = int((sa["base"][ia] != sb["base"][ib]).sum())
    union = len(np.union1d(sa["key"], sb["key"]))
    return {"shared": len(common), "mism": mism, "site_jaccard": len(common) / union,
            "snp_est": mism * sa["scale"], "rate": mism / max(1, len(common))}


# ---------------- nomenclature ----------------
class DSU:
    def __init__(self, items):
        self.p = {i: i for i in items}
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def priority_names(isolates, dist, thresholds, priority):
    """Set-deterministic, merge-only nomenclature.
    Single-linkage components at each threshold are a pure function of the isolate
    set (distances are pairwise-intrinsic). Each component is named after its member
    with the earliest priority key (publication time, ties broken by content hash),
    so (i) any two nodes holding the same set derive identical names with no
    coordination, (ii) names change only when components merge, and the older name
    wins, mirroring the priority rule of biological nomenclature."""
    out = {i: [] for i in isolates}
    for t in thresholds:
        dsu = DSU(isolates)
        for i, a in enumerate(isolates):
            for b in isolates[i + 1:]:
                if dist(a, b) <= t:
                    dsu.union(a, b)
        comps = {}
        for x in isolates:
            comps.setdefault(dsu.find(x), []).append(x)
        for members in comps.values():
            founder = min(members, key=priority)
            for x in members:
                out[x].append(founder)
    return out


def greedy_names(order, dist, thresholds):
    """Strawman incremental scheme: each arrival joins the cluster of the first
    previously-seen isolate within t (no merging); else founds a new cluster with
    the next integer. Codes depend on arrival order."""
    codes = {}
    for t_i, t in enumerate(thresholds):
        seen, nxt = [], 1
        for x in order:
            hit = None
            for y in seen:
                if dist(x, y) <= t:
                    hit = codes[y][t_i]; break
            if hit is None:
                hit = nxt; nxt += 1
            codes.setdefault(x, []).append(hit)
            seen.append(x)
    return codes

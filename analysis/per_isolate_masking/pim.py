"""Per-isolate recombination masking: an experiment, not a spec change.

Idea: the SPEC 4 filter marks windows from a PAIR (A, B), so the kept difference
set K_AB changes with the partner. Here the windows are marked from one isolate X
against ONE fixed founder F of a frozen panel, and the marked sites leave X's own
profile, so that M(X) depends on X and the panel alone. d(A, B) is then plain
Hamming distance over the sites both isolates still hold.

Everything is numpy over CAST profiles written by `cast profile` (the Rust
binary). The window mark and the Poisson threshold copy src/recomb.rs; the
`check` command compares them with `cast dist` on sample pairs.

Python for the study; not the implementation (CLAUDE.md: Rust).
"""
import math
import subprocess
import sys

import numpy as np

CAST = "/home/user/cast/target/release/cast"


# ---------------------------------------------------------------- profiles
def read_castp(path):
    """ids (uint64, ascending), alleles (uint8 0..3 = ACGT), contig, offset."""
    with open(path, "rb") as f:
        head = f.read(8 + 1 + 255 + 2 + 8)
        assert head[:8] == b"CASTPROF", path
        vlen = head[8]
        off = 9 + vlen + 2
        n = int(np.frombuffer(head[off:off + 8], "<u8")[0])
        off += 8
    body = np.fromfile(path, dtype="<u8", count=n, offset=off)
    ids, al = body >> np.uint64(2), (body & np.uint64(3)).astype(np.uint8)
    poff = off + 8 * n + 16
    pos = np.fromfile(path, dtype="<u4", count=2 * n, offset=poff).reshape(n, 2)
    return ids, al, pos[:, 0].copy(), pos[:, 1].copy()


def make_profile(fasta, out):
    subprocess.run([CAST, "profile", "-o", out, fasta], check=True,
                   stdout=subprocess.DEVNULL)


# ---------------------------------------------------------------- threshold
E_INV = 0.367879441171442330


def _exp_neg(x):
    k = math.floor(x)
    f = x - k
    whole, base, e = 1.0, E_INV, int(k)
    while e > 0:
        if e & 1:
            whole *= base
        base *= base
        e >>= 1
    s, t = 1.0, 1.0
    for i in range(1, 25):
        t *= -f / i
        s += t
    return whole * s


def threshold(d, n, w=1000, alpha=1e-3):
    """SPEC 4 step 3, copied from recomb.rs `threshold`."""
    if d == 0:
        return 3
    lam = d / n * w
    m = max(n // w, 1)
    limit = alpha / m
    first = min(lam, 500.0)
    remaining = lam - first
    term = _exp_neg(first)
    cdf, thr = 0.0, 0
    while True:
        cdf += term
        if remaining == 0.0 and 1.0 - cdf < limit:
            break
        if thr >= w:
            break
        thr += 1
        term *= lam / thr
        while remaining > 0.0 and (term > 1e250 or thr >= lam):
            c = min(remaining, 500.0)
            s = _exp_neg(c)
            term *= s
            cdf *= s
            remaining -= c
    return max(thr + 1, 3)


# ---------------------------------------------------------------- the mark
def mark_ordered(seq, contig_sorted, thr, w):
    """SPEC 4 step 4 over shared sites already in one isolate's position order.

    seq: bool array, True where the shared site differs. contig_sorted: contig of
    each site in that order. Returns a bool array in the same order (sites inside
    a window that holds at least thr differences)."""
    n = len(seq)
    brk = np.flatnonzero(np.diff(contig_sorted)) + 1
    starts = np.concatenate(([0], brk))
    ends = np.concatenate((brk, [n]))
    cstart = np.repeat(starts, ends - starts)
    cend = np.repeat(ends, ends - starts)
    cs = np.concatenate(([0], np.cumsum(seq, dtype=np.int64)))
    st = np.flatnonzero(seq)
    fe = np.minimum(st + w, cend[st])
    f_hit = (cs[fe] - cs[st]) >= thr
    bs = np.maximum(st + 1 - w, cstart[st])
    b_hit = (cs[st + 1] - cs[bs]) >= thr
    s_all = np.concatenate((st[f_hit], bs[b_hit]))
    e_all = np.concatenate((fe[f_hit], st[b_hit] + 1))
    cover = np.bincount(s_all, minlength=n + 1) - np.bincount(e_all, minlength=n + 1)
    return np.cumsum(cover[:n]) > 0


def shared(ia, ib):
    """Indices of the shared sites in two ascending id arrays."""
    j = np.searchsorted(ib, ia)
    j[j == len(ib)] = len(ib) - 1
    hit = ib[j] == ia
    return np.flatnonzero(hit), j[hit]


def pair_filter(A, B, w=1000, alpha=1e-3):
    """Pairwise SPEC 4 filter. A, B are read_castp tuples. Returns
    (d, n, d_filtered, n_filtered, marked shared idx in A, marked shared idx in B,
    differs mask, (ja, jb))."""
    ja, jb = shared(A[0], B[0])
    n = len(ja)
    diff = A[1][ja] != B[1][jb]
    d = int(diff.sum())
    out = dict(d=d, n=n, df=d, nf=n, ja=ja, jb=jb, diff=diff,
               marked=np.zeros(n, bool), thr=None)
    if d < 3:
        return out
    thr = threshold(d, n, w, alpha)
    out["thr"] = thr
    if thr > d:
        return out
    marked = np.zeros(n, bool)
    for X in (A, B):
        j = ja if X is A else jb
        keys = (X[2][j].astype(np.uint64) << np.uint64(32)) | X[3][j].astype(np.uint64)
        order = np.argsort(keys, kind="stable")
        m = mark_ordered(diff[order], X[2][j][order], thr, w)
        marked[order[m]] = True
    out["marked"] = marked
    out["df"] = d - int((marked & diff).sum())
    out["nf"] = n - int(marked.sum())
    return out


def isolate_mask(X, F, w=1000, alpha=1e-3, span=False):
    """Bool mask over X's own sites: True = X's site is removed from X's profile.

    Windows come from the pair (X, F) with the SPEC 4 rule, in both isolates'
    orders (variant V1). With span=True (variant V2) every X site that lies
    between the first and last site of a marked run in X's order is removed too,
    shared or not."""
    p = pair_filter(X, F, w, alpha)
    mask = np.zeros(len(X[0]), bool)
    if p["marked"].any():
        mask[p["ja"][p["marked"]]] = True
        if span:
            ja = p["ja"]
            keys = (X[2][ja].astype(np.uint64) << np.uint64(32)) | X[3][ja].astype(np.uint64)
            order = np.argsort(keys, kind="stable")
            m = mark_ordered(p["diff"][order], X[2][ja][order], p["thr"], w)
            # runs of marked shared sites in X order
            idx = np.flatnonzero(m)
            if len(idx):
                gaps = np.flatnonzero(np.diff(idx) > 1)
                rs = np.concatenate(([idx[0]], idx[gaps + 1]))
                re = np.concatenate((idx[gaps], [idx[-1]]))
                kx = (X[2].astype(np.uint64) << np.uint64(32)) | X[3].astype(np.uint64)
                ksort = np.sort(kx)
                korder = keys[order]
                lo = np.searchsorted(ksort, korder[rs], "left")
                hi = np.searchsorted(ksort, korder[re], "right")
                cov = np.zeros(len(kx) + 1, np.int64)
                np.add.at(cov, lo, 1)
                np.add.at(cov, hi, -1)
                inside_sorted = np.cumsum(cov[:-1]) > 0
                rank = np.argsort(np.argsort(kx, kind="stable"), kind="stable")
                mask |= inside_sorted[rank]
    return mask, p


# ------------------------------------------------------- matrix machinery
def build_universe(profile_paths):
    """Sorted array of every site id seen in at least one profile."""
    U = np.empty(0, np.uint64)
    for p in profile_paths:
        ids = read_castp(p)[0]
        j = np.searchsorted(U, ids)
        j[j == len(U)] = max(len(U) - 1, 0)
        new = ids if len(U) == 0 else ids[U[j] != ids]
        if len(new):
            U = np.sort(np.concatenate((U, new)))
    return U


def gram(E, chunk=150_000):
    """n and d matrices (float64) from an allele matrix E (N x U uint8, 0 = absent,
    1..4 = ACGT)."""
    N, Ucols = E.shape
    n = np.zeros((N, N))
    same = np.zeros((N, N))
    for s in range(0, Ucols, chunk):
        blk = E[:, s:s + chunk]
        pres = (blk > 0).astype(np.float32)
        n += pres @ pres.T
        for a in (1, 2, 3, 4):
            m = (blk == a).astype(np.float32)
            same += m @ m.T
    return n - 0, n - same  # n, d


def violations(D):
    """Violating distinct triples (any orientation) and total, as in n3_triangle.py."""
    N = len(D)
    bi, ci = np.triu_indices(N, 1)
    v = tot = 0
    for a in range(N):
        sel = bi > a
        ab, ac, bc = D[a][bi[sel]], D[a][ci[sel]], D[bi[sel], ci[sel]]
        v += int(((ab > ac + bc) | (ac > ab + bc) | (bc > ab + ac)).sum())
        tot += int(sel.sum())
    return v, tot


def violation_stats(D, close=None):
    """Violation counts over distinct triples, with sizes.

    Returns dict: total, viol (excess > 0), ge3, ge5, max, p99_rel (99th percentile of
    excess / d(A, C) among violating triples, where d(A, C) is the long side).
    If close is an int, only triples whose three distances are all <= close count."""
    N = len(D)
    bi, ci = np.triu_indices(N, 1)
    tot = v = g3 = g5 = mx = 0
    rel = []
    for a in range(N):
        sel = bi > a
        ab, ac, bc = D[a][bi[sel]], D[a][ci[sel]], D[bi[sel], ci[sel]]
        ex = np.maximum.reduce([ab - ac - bc, ac - ab - bc, bc - ab - ac])
        if close is not None:
            keep = (ab <= close) & (ac <= close) & (bc <= close)
            ex = ex[keep]
            ab, ac, bc = ab[keep], ac[keep], bc[keep]
        tot += len(ex)
        pos = ex > 0
        v += int(pos.sum())
        g3 += int((ex >= 3).sum())
        g5 += int((ex >= 5).sum())
        if pos.any():
            mx = max(mx, int(ex[pos].max()))
            longest = np.maximum.reduce([ab, ac, bc])[pos]
            rel.append(ex[pos] / np.maximum(longest, 1))
    rel = np.concatenate(rel) if rel else np.array([0.0])
    return dict(total=tot, viol=v, ge3=g3, ge5=g5, max=mx, p99_rel=float(np.percentile(rel, 99)))

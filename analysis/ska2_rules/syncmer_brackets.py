"""Prototype of syncmer-bracketed loci (the SBCCT idea), for comparison only.

Not CAST, and not part of the implementation. Python and numpy.

Anchors: canonical open syncmers (Edgar 2021). A k-mer is a syncmer when the
smallest of its s-mers (canonical s-mer, ranked by a fixed 64-bit mix hash)
sits at offset t from either end, so the choice is the same on both strands.
An anchor is a syncmer whose canonical k-mer occurs once in the genome (the
same single-copy rule as CAST; the proposal concedes that repeats break
anchors). A k-mer that holds N is never an anchor.

Two ways to compare isolates A and B:
  strict: a locus is two consecutive anchors on one contig. Its ID is the
          strand-canonical pair of anchor k-mers. Loci with the same ID in A
          and B are compared; the sequence from the start of the left anchor
          to the end of the right one is the allele. This is the proposal's
          primary bracket.
  nested: anchors shared by A and B, adjacent in both genomes (as record 0009
          brackets). A SNP that destroys an anchor then falls into a wider
          bracket instead of being lost. This stands in for the proposal's
          inner/outer brackets.
n counts each compared span less one anchor length (an approximate count of
compared bases; spans of neighbouring anchors overlap). In both, alleles of equal length are compared base by base (N skipped);
otherwise they are aligned globally with the record 0009 costs and caps
(rescue.align_cost; 1,000 bases, 50 bases length difference, 20% divergence;
a length difference with an N is skipped).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "flank_rescue"))
import rescue as R  # noqa: E402

M64 = (1 << 64) - 1


def mix(x):
    x = x.astype(np.uint64)
    with np.errstate(over="ignore"):
        x ^= x >> np.uint64(33)
        x *= np.uint64(0xFF51AFD7ED558CCD)
        x ^= x >> np.uint64(33)
        x *= np.uint64(0xC4CEB9FE1A85EC53)
        x ^= x >> np.uint64(33)
    return x


def rolling(c, L):
    n = len(c) - L + 1
    v = np.zeros(max(n, 0), np.uint64)
    for j in range(L):
        v = (v << np.uint64(2)) | c[j:j + n].astype(np.uint64)
    return v


def anchors_one(codes, k, s, t):
    """Positions (start), canonical k-mer and strand of the open syncmers of one contig."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, np.int64), np.zeros(0, np.uint64), np.zeros(0, np.uint8)
    bad = codes == 255
    c = np.where(bad, 0, codes).astype(np.uint8)
    rc = (3 - c[::-1]).astype(np.uint8)
    fs, rs = rolling(c, s), rolling(rc, s)[::-1]
    hs = mix(np.minimum(fs, rs))
    m = k - s + 1
    # sliding argmin of hs over windows of m s-mers (first minimum)
    win = np.lib.stride_tricks.sliding_window_view(hs, m)
    arg = win.argmin(axis=1)
    sel = (arg == t) | (arg == m - 1 - t)
    badk = np.convolve(bad.astype(np.int32), np.ones(k, np.int32), "valid") > 0
    sel &= ~badk
    pos = np.flatnonzero(sel).astype(np.int64)
    fk = rolling(c, k)[pos]
    rk = rolling(rc, k)[::-1][pos]
    strand = (rk < fk).astype(np.uint8)
    return pos, np.minimum(fk, rk), strand


def profile(contigs, k, s, t):
    codes = [R.encode(x) for x in contigs]
    parts = [anchors_one(c, k, s, t) for c in codes]
    key = np.concatenate([p[1] for p in parts])
    u, cnt = np.unique(key, return_counts=True)
    multi = u[cnt > 1]
    out = []
    for i, (pos, kk, st) in enumerate(parts):
        keep = ~np.isin(kk, multi)
        out.append((pos[keep], kk[keep], st[keep]))
    return {"codes": codes, "anchors": out, "k": k}


def strict_loci(p):
    """dict: locus ID -> (contig, start, end, reversed). ID from the anchor pair."""
    k = p["k"]
    loci, dup = {}, set()
    for ci, (pos, kk, st) in enumerate(p["anchors"]):
        for j in range(len(pos) - 1):
            a, b = (int(kk[j]), int(st[j])), (int(kk[j + 1]), int(st[j + 1]))
            fwd = (a[0], a[1], b[0], b[1])
            rev = (b[0], 1 - b[1], a[0], 1 - a[1])
            lid, r = (fwd, 0) if fwd <= rev else (rev, 1)
            if lid in loci:
                dup.add(lid)
            loci[lid] = (ci, int(pos[j]), int(pos[j + 1]) + k, r)
    for d in dup:
        del loci[d]
    return loci


def seg(p, ci, a, b, r):
    x = p["codes"][ci][a:b]
    return R.revcomp(x) if r else x


def compare_seq(x, y):
    """(status, subs, aligned, events)."""
    la, lb = len(x), len(y)
    if la == lb and (x != 255).all() and np.array_equal(x, y):
        return "ungapped", 0, la, 0
    if max(la, lb) > R.GMAX:
        return "long", 0, 0, 0
    if abs(la - lb) > R.DMAX:
        return "sv", 0, 0, 0
    hasn = (x == 255).any() or (y == 255).any()
    if la == lb:
        ok = (x != 255) & (y != 255)
        mm = int((ok & (x != y)).sum())
        if R.MIS * mm < 2 * (R.GO + R.GE) or hasn:
            if hasn and R.MIS * mm >= 2 * (R.GO + R.GE):
                return "N", 0, 0, 0
            return "ungapped", mm, int(ok.sum()), 0
    elif hasn:
        return "N", 0, 0, 0
    subs, events, aligned = R.align_cost(x, y)
    if aligned and subs / aligned > R.PMAX:
        return "divergent", 0, 0, 0
    return ("aligned" if events else "ungapped"), subs, aligned, events


def strict(pa, pb):
    la, lb = strict_loci(pa), strict_loci(pb)
    common = sorted(set(la) & set(lb))
    d = n = ev = skipped = 0
    for lid in common:
        ca, a0, a1, ra = la[lid]
        cb, b0, b1, rb = lb[lid]
        st, subs, al, e = compare_seq(seg(pa, ca, a0, a1, ra), seg(pb, cb, b0, b1, rb))
        if st in ("ungapped", "aligned"):
            d += subs; n += max(al - pa["k"], 0); ev += e
        else:
            skipped += 1
    return {"d": d, "n": n, "events": ev, "loci_a": len(la), "loci_b": len(lb),
            "loci_shared": len(common), "skipped": skipped}


def nested(pa, pb):
    k = pa["k"]

    def flat(p):
        c = np.concatenate([np.full(len(x[0]), i, np.int32) for i, x in enumerate(p["anchors"])])
        return (np.concatenate([x[1] for x in p["anchors"]]), np.concatenate([x[0] for x in p["anchors"]]),
                c, np.concatenate([x[2] for x in p["anchors"]]))
    ka, pa_, ca, sa = flat(pa)
    kb, pb_, cb, sb = flat(pb)
    _, ia, ib = np.intersect1d(ka, kb, assume_unique=True, return_indices=True)
    A = {"ctg": ca, "pos": pa_, "strand": sa}
    B = {"ctg": cb, "pos": pb_, "strand": sb}
    brs = R.brackets(A, B, ia, ib)
    d = n = ev = skipped = 0
    for (c1, a0, a1, c2, b0, b1, rel) in brs:
        x = pa["codes"][c1][a0:a1 + k]
        y = pb["codes"][c2][b0:b1 + k] if rel == 0 else R.revcomp(pb["codes"][c2][b1:b0 + k])
        st, subs, al, e = compare_seq(x, y)
        if st in ("ungapped", "aligned"):
            d += subs; n += max(al - k, 0); ev += e
        else:
            skipped += 1
    return {"d": d, "n": n, "events": ev, "anchors_shared": len(ia), "brackets": len(brs),
            "skipped": skipped}


def payload_bytes(p):
    """gzip size of a plain serialisation: per strict locus, 8-byte ID hash, then the
    allele bases packed 2 bits each with an N bitmap omitted (lower bound)."""
    import gzip
    import hashlib
    loci = strict_loci(p)
    buf = bytearray()
    for lid in sorted(loci):
        ci, a, b, r = loci[lid]
        buf += hashlib.blake2b(repr(lid).encode(), digest_size=8).digest()
        x = seg(p, ci, a, b, r)
        x = np.where(x == 255, 0, x).astype(np.uint8)
        pad = (-len(x)) % 4
        x = np.concatenate([x, np.zeros(pad, np.uint8)]).reshape(-1, 4)
        buf += (x[:, 0] << 6 | x[:, 1] << 4 | x[:, 2] << 2 | x[:, 3]).astype(np.uint8).tobytes()
    return len(loci), len(buf), len(gzip.compress(bytes(buf), 6))

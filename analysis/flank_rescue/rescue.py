"""Prototype: rescue of CAST sites lost to nearby variation (flank SNPs, indels).

Python prototype for a design study. It is not production code and it is not part
of the PoC. It imports the PoC (poc/cast.py) for the site encoding, and it adds:

1. stranded profiles (the PoC profile does not keep which strand gave the
   canonical key; the bracket rescue needs it);
2. the exact CAST comparison (SPEC 3), as baseline;
3. R1 "ungapped bracket" rescue: andi-like, equal-length gaps only;
4. R2 "bracket alignment" rescue: R1 plus a fixed, symmetric global alignment of
   gaps that hold small indels;
5. R3 "tolerant names": match unmatched sites whose flanks differ at <= h bases;
6. the SPEC 4 recombination filter with the union mask of decision record 0002,
   applied to the compared positions of any method.

Every step is deterministic, uses only the two genomes, and is symmetric in (A, B).
"""
import os
import sys
from math import exp

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "poc"))
import cast  # noqa: E402  PoC reference behaviour

K, F = cast.K, cast.F
MASK30 = np.uint64((1 << (2 * F)) - 1)
LOW2 = np.uint64(int("01" * (2 * F), 2))  # low bit of every 2-bit base in 60 bits
COMP = np.array([3, 2, 1, 0], np.uint8)

# Fixed alignment costs (would be pinned by the spec version).
# Derived from BWA-MEM scores (match 1, mismatch 4, open 6, extend 1) rewritten as a
# global-alignment cost and doubled to stay integer: 10 per mismatch, 12 per gap
# event, 3 per gap column.
MIS, GO, GE = 10, 12, 3
COSTS = {
    "bwa": (10, 12, 3),   # default above
    # minimap2 asm5 (match 1, mismatch 19, open 39, extend 3), same rewrite: 20, 39, 3.5,
    # doubled to stay integer
    "asm5": (40, 78, 7),
}


def set_costs(name):
    """Switch the alignment costs (sensitivity runs only)."""
    global MIS, GO, GE
    MIS, GO, GE = COSTS[name]
W1, W2 = 1 << 24, 1 << 12  # lexicographic weights: cost, then substitutions, then events
INF = np.int64(1 << 61)

# Bracket caps (would be pinned by the spec version)
GMAX = 1000   # longest gap, in bases, in either genome
DMAX = 50     # largest length difference (small indels only)
PMAX = 0.20   # largest substitution fraction over aligned gap columns


# --------------------------------------------------------------------------- profiles
def encode(seq):
    return cast.ENC[np.frombuffer(seq.encode(), np.uint8)]


def split_kmers_stranded(codes):
    """Port of cast.split_kmers that also returns the strand flag (1 = the
    canonical key came from the reverse complement)."""
    n = len(codes) - K + 1
    if n <= 0:
        z = np.zeros(0, np.uint64)
        return z, np.zeros(0, np.uint8), np.zeros(0, np.int64), np.zeros(0, np.uint8)
    bad = codes == 255
    c = np.where(bad, 0, codes).astype(np.uint8)
    fw = cast._rolling(c, F)
    rcv = cast._rc_vals(c, F)
    left = fw[:n]
    right = fw[F + 1:F + 1 + n]
    rleft = rcv[:n]
    rright = rcv[F + 1:F + 1 + n]
    mid = c[F:F + n]
    sh = np.uint64(2 * F)
    k_fw = (left << sh) | right
    k_rc = (rright << sh) | rleft
    use_rc = k_rc < k_fw
    key = np.where(use_rc, k_rc, k_fw)
    base = np.where(use_rc, 3 - mid, mid).astype(np.uint8)
    pal = k_rc == k_fw
    badc = np.convolve(bad.astype(np.int32), np.ones(K, np.int32), "valid") > 0
    ok = ~pal & ~badc
    pos = np.arange(n, dtype=np.int64)[ok] + F
    return key[ok], base[ok], pos, use_rc[ok].astype(np.uint8)


def profile(contigs):
    """Stranded CAST profile of a list of contig strings (SPEC 2), plus the encoded
    contigs for gap extraction."""
    codes = [encode(s) for s in contigs]
    parts = [split_kmers_stranded(c) for c in codes]
    keys = np.concatenate([p[0] for p in parts]) if parts else np.zeros(0, np.uint64)
    bases = np.concatenate([p[1] for p in parts])
    pos = np.concatenate([p[2] for p in parts])
    strand = np.concatenate([p[3] for p in parts])
    ctg = np.concatenate([np.full(len(p[0]), i, np.int32) for i, p in enumerate(parts)])
    order = np.argsort(keys, kind="stable")
    keys, bases, pos, strand, ctg = keys[order], bases[order], pos[order], strand[order], ctg[order]
    u, idx, cnt = np.unique(keys, return_index=True, return_counts=True)
    keep = idx[cnt == 1]  # single-copy filter, as cast.profile
    return {"key": keys[keep], "base": bases[keep], "pos": pos[keep],
            "ctg": ctg[keep], "strand": strand[keep], "codes": codes}


# --------------------------------------------------------------------------- exact CAST
def exact(a, b):
    """SPEC 3: shared sites and allele mismatches."""
    common, ia, ib = np.intersect1d(a["key"], b["key"], assume_unique=True,
                                    return_indices=True)
    mism = a["base"][ia] != b["base"][ib]
    return ia, ib, mism


# --------------------------------------------------------------------------- alignment
def revcomp(codes):
    out = codes[::-1].copy()
    ok = out != 255
    out[ok] = COMP[out[ok]]
    return out


def align_cost(x, y):
    """Global alignment, affine gaps, lexicographic minimum of
    (cost, substitutions, gap events). Returns (subs, events, aligned_columns).
    The minimum triple is the same for (x, y), (y, x) and (rc x, rc y), so the result
    is symmetric and strand independent. No traceback is needed."""
    n, m = len(x), len(y)
    if n == 0 and m == 0:
        return 0, 0, 0
    if n == 0 or m == 0:
        return 0, 1, 0
    op = np.int64((GO + GE) * W1 + 1)
    ex = np.int64(GE * W1)
    sub = np.int64(MIS * W1 + W2)
    jj = np.arange(m + 1, dtype=np.int64)
    M = np.full(m + 1, INF, np.int64)
    M[0] = 0
    X = np.full(m + 1, INF, np.int64)
    Y = np.full(m + 1, INF, np.int64)
    Y[1:] = op + ex * (jj[1:] - 1)
    yv = y.astype(np.int16)
    for i in range(1, n + 1):
        diag = np.minimum(np.minimum(M[:-1], X[:-1]), Y[:-1])
        cost = np.where(yv == x[i - 1], 0, sub)
        Mn = np.empty(m + 1, np.int64)
        Mn[0] = INF
        Mn[1:] = np.minimum(diag + cost, INF)
        Xn = np.minimum(np.minimum(M + op, X + ex), Y + op)
        Xn[0] = op + ex * (i - 1)
        Xn = np.minimum(Xn, INF)
        Z = np.minimum(Mn, Xn) - ex * jj
        pz = np.minimum.accumulate(Z)
        Yn = np.empty(m + 1, np.int64)
        Yn[0] = INF
        Yn[1:] = np.minimum(op + ex * (jj[1:] - 1) + pz[:-1], INF)
        M, X, Y = Mn, Xn, Yn
    s = int(min(M[m], X[m], Y[m]))
    cost, r = divmod(s, W1)
    subs, events = divmod(r, W2)
    gapcols = (cost - MIS * subs - GO * events) // GE
    aligned = (n + m - gapcols) // 2
    return int(subs), int(events), int(aligned)


def resolve_gap(ga, gb, allow_dp=True):
    """Compare the two gap sequences between a pair of bracketing anchors.
    Returns (status, subs, aligned, events, mism_idx) where mism_idx holds gap
    offsets of mismatches when known (ungapped case) or None."""
    la, lb = len(ga), len(gb)
    if max(la, lb) > GMAX:
        return "long", 0, 0, 0, None
    if abs(la - lb) > DMAX:
        return "sv", 0, 0, 0, None
    hasN = (ga == 255).any() or (gb == 255).any()
    if la == lb:
        okpos = (ga != 255) & (gb != 255)
        mm = np.flatnonzero(okpos & (ga != gb))
        nal = int(okpos.sum())
        if not allow_dp:  # R1: andi-like, ungapped only
            if nal and len(mm) / nal > PMAX:
                return "divergent", 0, 0, 0, None
            return "ungapped", len(mm), nal, 0, mm
        if MIS * len(mm) < 2 * (GO + GE):  # no gapped alignment can be cheaper
            return "ungapped", len(mm), nal, 0, mm
        if hasN:
            return "N", 0, 0, 0, None
    else:
        if not allow_dp:
            return "indel_skipped", 0, 0, 0, None
        if hasN:
            return "N", 0, 0, 0, None
    subs, events, aligned = align_cost(ga, gb)
    if aligned and subs / aligned > PMAX:
        return "divergent", 0, 0, 0, None
    if la == lb and events == 0:  # the optimum is the ungapped alignment
        return "ungapped", len(mm), nal, 0, mm
    return "aligned", subs, aligned, events, None


def _cp(ctg, pos):
    """One sortable integer per (contig, position)."""
    return (ctg.astype(np.int64) << np.int64(32)) | pos.astype(np.int64)


def brackets(a, b, ia, ib):
    """Pairs of shared sites that are adjacent in A's order AND in B's order, on one
    contig in each genome, with the same relative strand. Symmetric by construction."""
    nsh = len(ia)
    if nsh < 2:
        return []
    ca, pa, sa = a["ctg"][ia], a["pos"][ia], a["strand"][ia]
    cb, pb, sb = b["ctg"][ib], b["pos"][ib], b["strand"][ib]
    rel = sa ^ sb
    oA = np.argsort(_cp(ca, pa), kind="stable")
    oB = np.argsort(_cp(cb, pb), kind="stable")
    rankB = np.empty(nsh, np.int64)
    rankB[oB] = np.arange(nsh)
    i0, i1 = oA[:-1], oA[1:]
    ok = (ca[i0] == ca[i1]) & (cb[i0] == cb[i1]) & (rel[i0] == rel[i1])
    fwd = (rel[i0] == 0) & (rankB[i1] == rankB[i0] + 1)
    rev = (rel[i0] == 1) & (rankB[i1] == rankB[i0] - 1)
    ok &= fwd | rev
    gA = pa[i1] - pa[i0] - 1
    gB = np.where(rel[i0] == 0, pb[i1] - pb[i0] - 1, pb[i0] - pb[i1] - 1)
    ok &= (gA > 0) | (gB > 0)
    sel = np.flatnonzero(ok)
    out = []
    for s in sel:
        j0, j1 = i0[s], i1[s]
        out.append((int(ca[j0]), int(pa[j0]), int(pa[j1]),
                    int(cb[j0]), int(pb[j0]), int(pb[j1]), int(rel[j0])))
    return out


def gap_seqs(a, b, br):
    ca, pa0, pa1, cb, pb0, pb1, rel = br
    ga = a["codes"][ca][pa0 + 1:pa1]
    if rel == 0:
        gb = b["codes"][cb][pb0 + 1:pb1]
    else:
        gb = revcomp(b["codes"][cb][pb1 + 1:pb0])
    return ga, gb


def bracket_rescue(a, b, ia, ib, allow_dp=True, brs=None, detail=False):
    """R1 (allow_dp=False) or R2 (allow_dp=True). Returns totals and the rescued
    compared positions (A and B coordinates, mismatch flag) for the filter. With
    detail=True it also returns one record per bracket: the bracket tuple, then
    (status, substitutions, aligned columns, gap events, gap length A, gap length B)."""
    tot = {"d": 0, "n": 0, "indel_events": 0, "brackets": 0}
    status = {}
    pos_rows = []  # (ctgA, posA, ctgB, posB, mism)
    recs = []
    if brs is None:
        brs = brackets(a, b, ia, ib)
    for br in brs:
        ga, gb = gap_seqs(a, b, br)
        st, subs, aligned, events, mm = resolve_gap(ga, gb, allow_dp)
        if detail:
            recs.append(br + (st, subs, aligned, events, len(ga), len(gb)))
        tot["brackets"] += 1
        status[st] = status.get(st, 0) + 1
        if st in ("ungapped", "aligned"):
            tot["d"] += subs
            tot["n"] += aligned
            tot["indel_events"] += events
            ca, pa0, pa1, cb, pb0, pb1, rel = br
            if aligned:
                if mm is not None:  # exact offsets known
                    offs = np.flatnonzero((ga != 255) & (gb != 255))
                    flag = np.zeros(len(ga), bool)
                    flag[mm] = True
                    flag = flag[offs]
                else:  # spread aligned columns evenly; mismatches in the middle
                    offs = np.linspace(0, max(len(ga), 1) - 1, aligned).round().astype(np.int64)
                    flag = np.zeros(aligned, bool)
                    st0 = (aligned - subs) // 2
                    flag[st0:st0 + subs] = True
                lb = max(len(gb), 1)
                offs_b = np.minimum((offs * lb) // max(len(ga), 1), lb - 1)
                posA = pa0 + 1 + offs
                posB = pb0 + 1 + offs_b if rel == 0 else pb0 - 1 - offs_b
                pos_rows.append(np.column_stack([
                    np.full(len(offs), ca), posA, np.full(len(offs), cb), posB,
                    flag.astype(np.int64)]))
    rows = np.concatenate(pos_rows) if pos_rows else np.zeros((0, 5), np.int64)
    if detail:
        return tot, status, rows, recs
    return tot, status, rows


# --------------------------------------------------------------------------- tolerant names
def _rc15(x):
    comp = x ^ MASK30
    out = np.zeros_like(comp)
    for i in range(F):
        out |= ((comp >> np.uint64(2 * i)) & np.uint64(3)) << np.uint64(2 * (F - 1 - i))
    return out


def other_orientation(key):
    sh = np.uint64(2 * F)
    left = key >> sh
    right = key & MASK30
    return (_rc15(right) << sh) | _rc15(left)


def hamming_bases(x, y):
    z = x ^ y
    t = (z | (z >> np.uint64(1))) & LOW2
    return np.bitwise_count(t)


def tolerant_rescue(a, b, ia, ib, h=1, cap=64):
    """R3: match sites unmatched by exact key whose flank pairs differ at <= h bases
    (either orientation), keeping only matches that are unique in both directions."""
    ua = np.setdiff1d(np.arange(len(a["key"])), ia, assume_unique=True)
    ub = np.setdiff1d(np.arange(len(b["key"])), ib, assume_unique=True)
    if len(ua) == 0 or len(ub) == 0:
        return {"d": 0, "n": 0}
    qa = np.concatenate([a["key"][ua], other_orientation(a["key"][ua])])
    qidx = np.concatenate([ua, ua])
    qflip = np.concatenate([np.zeros(len(ua), np.uint8), np.ones(len(ua), np.uint8)])
    kb = b["key"][ub]
    pairs = []
    for shift in (40, 20, 0):  # 3 blocks of 10 bases: pigeonhole for h <= 2
        bm = np.uint64(0xFFFFF)
        qb = (qa >> np.uint64(shift)) & bm
        bb = (kb >> np.uint64(shift)) & bm
        ob = np.argsort(bb, kind="stable")
        bbs = bb[ob]
        lo = np.searchsorted(bbs, qb, "left")
        hi = np.searchsorted(bbs, qb, "right")
        cnt = hi - lo
        use = np.flatnonzero((cnt > 0) & (cnt <= cap))
        if len(use) == 0:
            continue
        rep = cnt[use]
        qi = np.repeat(use, rep)
        start = np.repeat(lo[use], rep)
        within = np.arange(rep.sum()) - np.repeat(np.cumsum(rep) - rep, rep)
        bj = ob[start + within]
        hd = hamming_bases(qa[qi], kb[bj])
        keep = hd <= h
        pairs.append(np.column_stack([qi[keep], bj[keep]]))
    if not pairs:
        return {"d": 0, "n": 0}
    pr = np.unique(np.concatenate(pairs), axis=0)
    if len(pr) == 0:
        return {"d": 0, "n": 0}
    trip = np.unique(np.column_stack([qidx[pr[:, 0]], ub[pr[:, 1]],
                                      qflip[pr[:, 0]].astype(np.int64)]), axis=0)
    # one (A site, B site) pair reached through both orientations is ambiguous
    ab, abc = np.unique(trip[:, :2], axis=0, return_counts=True)
    # uniqueness in both directions (count distinct partners per site)
    ua_, ca_ = np.unique(ab[:, 0], return_counts=True)
    ub_, cb_ = np.unique(ab[:, 1], return_counts=True)
    oka = set(ua_[ca_ == 1].tolist())
    okb = set(ub_[cb_ == 1].tolist())
    single = set(map(tuple, ab[abc == 1].tolist()))
    d = n = 0
    for x, y, fl in trip.tolist():
        if x in oka and y in okb and (x, y) in single:
            alle = int(a["base"][x]) if fl == 0 else 3 - int(a["base"][x])
            n += 1
            d += int(alle != int(b["base"][y]))
    return {"d": d, "n": n}


# --------------------------------------------------------------------------- filter
def _threshold(d, n, window, alpha):
    lam = d / n * window
    nwin = max(1, n // window)
    thr, cdf, term = 0, 0.0, exp(-lam)
    while True:
        cdf += term
        if 1 - cdf < alpha / nwin:
            break
        thr += 1
        term *= lam / thr
    return max(thr + 1, 3)


def _scan(ctg, pos, mism, thr, window):
    order = np.argsort(_cp(ctg, pos), kind="stable")
    mm = mism[order]
    c = ctg[order]
    n = len(mm)
    cs = np.concatenate([[0], np.cumsum(mm)])
    st = np.flatnonzero(mm)
    en = np.minimum(st + window, n)
    hit = ((cs[en] - cs[st]) >= thr) & (c[st] == c[en - 1])
    diff = np.zeros(n + 1, np.int64)
    np.add.at(diff, st[hit], 1)
    np.add.at(diff, en[hit], -1)
    drop_sorted = np.cumsum(diff)[:n] > 0
    drop = np.zeros(n, bool)
    drop[order] = drop_sorted
    return drop


def _scan_free(ctg, pos, mism, thr, window):
    """Orientation- and contig-order-free variant of _scan: inside each contig, test
    the window of `window` sites that starts at each mismatch (forward) and the one
    that ends at it (backward), both cut at the contig ends; mark the union."""
    order = np.argsort(_cp(ctg, pos), kind="stable")
    mm = mism[order].astype(np.int64)
    c = ctg[order]
    n = len(mm)
    starts = np.flatnonzero(np.concatenate([[True], c[1:] != c[:-1]]))
    ends = np.concatenate([starts[1:], [n]])
    cstart = np.repeat(starts, ends - starts)
    cend = np.repeat(ends, ends - starts)
    cs = np.concatenate([[0], np.cumsum(mm)])
    st = np.flatnonzero(mm)
    diff = np.zeros(n + 1, np.int64)
    fe = np.minimum(st + window, cend[st])          # forward window [st, fe)
    hit = (cs[fe] - cs[st]) >= thr
    np.add.at(diff, st[hit], 1)
    np.add.at(diff, fe[hit], -1)
    bs = np.maximum(st - window + 1, cstart[st])    # backward window [bs, st]
    hit = (cs[st + 1] - cs[bs]) >= thr
    np.add.at(diff, bs[hit], 1)
    np.add.at(diff, st[hit] + 1, -1)
    drop_sorted = np.cumsum(diff)[:n] > 0
    drop = np.zeros(n, bool)
    drop[order] = drop_sorted
    return drop


def recomb_filter_free(rows, window=1000, alpha=1e-3):
    """Proposed fix: as recomb_filter, with _scan_free in both genomes' orders."""
    mism = rows[:, 4].astype(bool)
    n = len(rows)
    d = int(mism.sum())
    if d < 3 or n == 0:
        return d, n, 0
    thr = _threshold(d, n, window, alpha)
    drop = _scan_free(rows[:, 0], rows[:, 1], mism, thr, window) | \
        _scan_free(rows[:, 2], rows[:, 3], mism, thr, window)
    masked = int((mism & drop).sum())
    return int((mism & ~drop).sum()), int((~drop).sum()), masked


def recomb_filter_iter(rows, window=1000, alpha=1e-3, max_rounds=20):
    """Proposed fix 2: as recomb_filter_free, but the background SNP rate is estimated
    again from the unmasked positions, and the scan repeated, until the threshold stops
    falling. The first estimate counts the imports themselves. Bracket rescue makes an
    import fully visible, so it raises that first threshold. Returns (d, n, masked,
    thresholds used)."""
    mism = rows[:, 4].astype(bool)
    n = len(rows)
    d = int(mism.sum())
    if d < 3 or n == 0:
        return d, n, 0, []
    thr = _threshold(d, n, window, alpha)
    used = [thr]
    while True:
        drop = _scan_free(rows[:, 0], rows[:, 1], mism, thr, window) | \
            _scan_free(rows[:, 2], rows[:, 3], mism, thr, window)
        d2, n2 = int((mism & ~drop).sum()), int((~drop).sum())
        nt = _threshold(d2, n2, window, alpha) if n2 else thr
        if nt >= thr or len(used) >= max_rounds:
            break
        thr = nt
        used.append(thr)
    masked = int((mism & drop).sum())
    return int((mism & ~drop).sum()), int((~drop).sum()), masked, used


def recomb_filter(rows, window=1000, alpha=1e-3):
    """SPEC 4 with decision record 0002: scan in A's order and in B's order, mask the
    union. rows: (ctgA, posA, ctgB, posB, mism) for every compared position."""
    mism = rows[:, 4].astype(bool)
    n = len(rows)
    d = int(mism.sum())
    if d < 3 or n == 0:
        return d, n, 0
    thr = _threshold(d, n, window, alpha)
    drop = _scan(rows[:, 0], rows[:, 1], mism, thr, window) | \
        _scan(rows[:, 2], rows[:, 3], mism, thr, window)
    masked = int((mism & drop).sum())
    return int((mism & ~drop).sum()), int((~drop).sum()), masked


def exact_rows(a, b, ia, ib, mism):
    return np.column_stack([a["ctg"][ia].astype(np.int64), a["pos"][ia],
                            b["ctg"][ib].astype(np.int64), b["pos"][ib],
                            mism.astype(np.int64)])


# --------------------------------------------------------------------------- one call
def compare_all(a, b, tolerant=(1, 2), recomb=True, free_filter=False, detail=False):
    """All methods for one pair. Returns a flat dict of results. With detail=True the
    dict also holds "_R2_brackets", the per-bracket records of bracket_rescue."""
    ia, ib, mism = exact(a, b)
    out = {"exact_d": int(mism.sum()), "exact_n": len(ia)}
    er = exact_rows(a, b, ia, ib, mism)
    brs = brackets(a, b, ia, ib)
    t1, s1, r1 = bracket_rescue(a, b, ia, ib, allow_dp=False, brs=brs)
    if detail:
        t2, s2, r2, recs = bracket_rescue(a, b, ia, ib, allow_dp=True, brs=brs, detail=True)
        out["_R2_brackets"] = recs
    else:
        t2, s2, r2 = bracket_rescue(a, b, ia, ib, allow_dp=True, brs=brs)
    out.update({"R1_d": out["exact_d"] + t1["d"], "R1_n": out["exact_n"] + t1["n"]})
    out.update({"R2_d": out["exact_d"] + t2["d"], "R2_n": out["exact_n"] + t2["n"],
                "R2_indel_events": t2["indel_events"], "R2_brackets": t2["brackets"]})
    for k, v in sorted(s2.items()):
        out[f"R2_status_{k}"] = v
    for h in tolerant:
        t3 = tolerant_rescue(a, b, ia, ib, h=h)
        out[f"R3h{h}_d"] = out["exact_d"] + t3["d"]
        out[f"R3h{h}_n"] = out["exact_n"] + t3["n"]
    if recomb:
        fd, fn, fm = recomb_filter(er)
        out.update({"exact_fd": fd, "exact_fn": fn, "exact_masked": fm})
        rows2 = np.concatenate([er, r2]) if len(r2) else er
        fd, fn, fm = recomb_filter(rows2)
        out.update({"R2_fd": fd, "R2_fn": fn, "R2_masked": fm})
        if free_filter:
            fd, fn, fm = recomb_filter_free(er)
            out.update({"exact_ffd": fd, "exact_ffn": fn})
            fd, fn, fm = recomb_filter_free(rows2)
            out.update({"R2_ffd": fd, "R2_ffn": fn})
            fd, fn, fm, _ = recomb_filter_iter(er)
            out.update({"exact_ifd": fd, "exact_ifn": fn})
            fd, fn, fm, _ = recomb_filter_iter(rows2)
            out.update({"R2_ifd": fd, "R2_ifn": fn})
    return out

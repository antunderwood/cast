"""Label schemes for CAST nomenclature experiments (research code, not production).

Genomes are 0..N-1 in public order (the order key of SPEC 7.3). D is an N x N
integer matrix of filtered d for one spec version. Every scheme returns
fnd, an N x L array: fnd[g, l] is the founder (type) genome of g's cluster at
level l. Cluster identity = founder identity. Levels go coarse to fine.
"""
import numpy as np

LEVELS = np.array([250, 100, 50, 25, 10, 5, 2, 0])
L = len(LEVELS)


def first_within(D, g, cands, t):
    """Earliest candidate (list in public order) with D[g, c] <= t, else None."""
    if len(cands) == 0:
        return None
    c = np.asarray(cands)
    hit = np.flatnonzero(D[g, c] <= t)
    return int(c[hit[0]]) if len(hit) else None


def top_down(D, prev=None, h=None, genomes=None):
    """SPEC 7.3 leader rule, coarse to fine, candidates restricted to the parent
    cluster. With prev (an earlier version's fnd for genomes in it) and h (per
    level band), runs the typified migration: a type stays a type; a member keeps
    its old founder if that founder is in its new parent and d <= t + h."""
    N = D.shape[0]
    genomes = range(N) if genomes is None else genomes
    fnd = np.full((N, L), -1)
    cand = {}  # (level, parent founder or -1) -> founders in order
    for g in genomes:
        parent = -1
        for li, t in enumerate(LEVELS):
            key = (li, parent)
            hit = None
            if prev is not None and g < len(prev) and prev[g, 0] >= 0:
                if prev[g, li] == g:
                    hit = None  # type never demoted: found here
                    found = True
                else:
                    f = int(prev[g, li])
                    found = False
                    if f in cand.get(key, ()) and D[g, f] <= t + h[li]:
                        hit = f
                    else:
                        hit = first_within(D, g, cand.get(key, []), t)
                        found = hit is None
            else:
                hit = first_within(D, g, cand.get(key, []), t)
                found = hit is None
            if found:
                for lj in range(li, L):
                    fnd[g, lj] = g
                    p = parent if lj == li else g
                    cand.setdefault((lj, p), []).append(g)
                break
            fnd[g, li] = hit
            parent = hit
    return fnd


class _CandSet:
    """Founders at one level, in public order, as a growing numpy array."""
    def __init__(self, N):
        self.a = np.empty(N, dtype=np.int64)
        self.k = 0
    def add(self, g):
        self.a[self.k] = g
        self.k += 1
    def view(self):
        return self.a[: self.k]


def bottom_up(D, prev_attach=None, h=None, genomes=None, levels_new_from=None):
    """Bottom-up type inheritance (BU). A genome attaches at the finest level
    where some founder is within t (earliest such founder) and inherits that
    founder's whole coarser path; it founds every finer level. With prev_attach
    (earlier version's attachments) and h, runs the typified migration: an old
    attachment is kept if d <= t + h; otherwise the genome re-attaches at the
    finest level no finer than its old one, so it never stops being a type.
    Returns (fnd, attach) where attach[g] = (level, founder) or (-1, -1)."""
    N = D.shape[0]
    genomes = range(N) if genomes is None else genomes
    fnd = np.full((N, L), -1)
    attach = np.full((N, 2), -1)
    founders = [_CandSet(N) for _ in range(L)]

    def found_from(g, li):
        for lj in range(li, L):
            fnd[g, lj] = g
            founders[lj].add(g)

    for g in genomes:
        old = prev_attach is not None and g < len(prev_attach) and prev_attach[g, 0] != -2
        finest = L - 1
        if old:
            ol, of = prev_attach[g]
            if ol == -1:  # was a root type: stays a root type
                found_from(g, 0)
                continue
            if D[g, of] <= LEVELS[ol] + h[ol] and fnd[of, ol] == of:
                fnd[g, : ol + 1] = fnd[of, : ol + 1]
                attach[g] = (ol, of)
                found_from(g, ol + 1)
                continue
            finest = ol  # re-attach no finer than before
        done = False
        for li in range(finest, -1, -1):
            c = founders[li].view()
            if len(c) == 0:
                continue
            hit = np.flatnonzero(D[g, c] <= LEVELS[li])
            if len(hit):
                f = int(c[hit[0]])
                fnd[g, : li + 1] = fnd[f, : li + 1]
                attach[g] = (li, f)
                found_from(g, li + 1)
                done = True
                break
        if not done:
            found_from(g, 0)
    return fnd, attach


def band_from_pairs(D1, D2, pairs, upper=True):
    """Calibrated band: per level, max(1, ceil(99th percentile of |D2 - D1|))
    over the (genome, founder) pairs of that level. pairs[li] = (genomes, founders).
    upper=True uses only the pairs with D1 > t/2 (all pairs at t0): only a pair
    near t can cross t + h, and the change in d grows with d."""
    h = np.ones(L, int)
    for li, (g, f) in enumerate(pairs):
        if upper and LEVELS[li] > 0:
            keep = D1[g, f] > LEVELS[li] / 2
            g, f = g[keep], f[keep]
        if len(g):
            h[li] = max(1, int(np.ceil(np.percentile(np.abs(D2[g, f] - D1[g, f]), 99))))
    return h


def bu_pairs(attach):
    """Bottom-up attachment pairs per level: each genome with the founder it joined."""
    return [(np.flatnonzero(attach[:, 0] == li), attach[attach[:, 0] == li, 1]) for li in range(L)]


def td_pairs(fnd):
    """Top-down pairs per level: each genome with its own founder at that level."""
    out = []
    for li in range(L):
        g = np.flatnonzero((fnd[:, li] >= 0) & (fnd[:, li] != np.arange(len(fnd))))
        out.append((g, fnd[g, li]))
    return out


def lin_codes(D, genomes=None):
    """LIN-code style: attach to the nearest earlier genome (ties: earliest),
    share its clusters at every level with t >= d, found finer levels."""
    N = D.shape[0]
    genomes = list(range(N)) if genomes is None else list(genomes)
    fnd = np.full((N, L), -1)
    seen = []
    for g in genomes:
        if not seen:
            fnd[g] = g
            seen.append(g)
            continue
        s = np.asarray(seen)
        dd = D[g, s]
        j = int(np.argmin(dd))  # argmin takes the first minimum = earliest
        h, dmin = int(s[j]), int(dd[j])
        ok = np.flatnonzero(LEVELS >= dmin)
        if len(ok):
            li = ok[-1]
            fnd[g, : li + 1] = fnd[h, : li + 1]
            fnd[g, li + 1 :] = g
        else:
            fnd[g] = g
        seen.append(g)
    return fnd


def single_linkage(D, genomes=None):
    """Single-linkage components at each level, named by the earliest member."""
    N = D.shape[0]
    idx = np.arange(N) if genomes is None else np.asarray(sorted(genomes))
    fnd = np.full((N, L), -1)
    sub = D[np.ix_(idx, idx)]
    for li, t in enumerate(LEVELS):
        parent = np.arange(len(idx))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ii, jj = np.nonzero(np.triu(sub <= t, 1))
        for a, b in zip(ii, jj):
            ra, rb = find(a), find(b)
            if ra != rb:
                if ra < rb:
                    parent[rb] = ra
                else:
                    parent[ra] = rb
        roots = np.array([find(x) for x in range(len(idx))])
        fnd[idx, li] = idx[roots]
    return fnd


# ------------------------------- metrics -------------------------------------

def pair_metrics(D, fnd, mask_pairs=None):
    """Per level: false splits (d <= t, different cluster) and false links
    (same cluster, d > t). mask_pairs restricts pairs (bool N x N, upper)."""
    N = D.shape[0]
    iu = np.triu_indices(N, 1)
    d = D[iu]
    keep = np.ones(len(d), bool) if mask_pairs is None else mask_pairs[iu]
    out = []
    for li, t in enumerate(LEVELS):
        same = fnd[iu[0], li] == fnd[iu[1], li]
        close = (d <= t) & keep
        sl = same & keep
        out.append(dict(
            t=int(t),
            close_pairs=int(close.sum()),
            false_split=int((close & ~same).sum()),
            same_pairs=int(sl.sum()),
            false_link=int((sl & (d > t)).sum()),
            max_d_same=int(d[sl].max()) if sl.any() else 0,
            p99_d_same=float(np.percentile(d[sl], 99)) if sl.any() else 0.0,
            clusters=int(len(np.unique(fnd[:, li]))),
        ))
    return out


def change_rate(fnd1, fnd2, genomes):
    """Per level: fraction of genomes whose cluster (founder) changed, and
    fraction whose label prefix (this level or any coarser) changed."""
    g = np.asarray(genomes)
    diff = fnd1[g] != fnd2[g]
    prefix = np.cumsum(diff, axis=1) > 0
    return diff.mean(axis=0), prefix.mean(axis=0)


def lin_typified(D, prev_attach=None, h=None, genomes=None):
    """LIN-style attachment to the nearest earlier genome, with the typified
    migration: an old attachment (level, genome) is kept while d <= t + h;
    otherwise re-attach to the nearest earlier genome, no finer than before.
    attach[g] = (level index or -1 for a new root, parent genome)."""
    N = D.shape[0]
    genomes = list(range(N)) if genomes is None else list(genomes)
    fnd = np.full((N, L), -1)
    attach = np.full((N, 2), -1)
    seen = []
    for g in genomes:
        old = prev_attach is not None and g < len(prev_attach) and prev_attach[g, 0] != -2
        cap = L - 1
        if old:
            ol, op = prev_attach[g]
            if ol == -1:
                fnd[g] = g; seen.append(g); continue
            if D[g, op] <= LEVELS[ol] + h[ol]:
                fnd[g, : ol + 1] = fnd[op, : ol + 1]; fnd[g, ol + 1:] = g
                attach[g] = (ol, op); seen.append(g); continue
            cap = ol
        if not seen:
            fnd[g] = g; seen.append(g); continue
        s = np.asarray(seen)
        dd = D[g, s]
        j = int(np.argmin(dd)); p, dmin = int(s[j]), int(dd[j])
        ok = np.flatnonzero(LEVELS >= dmin)
        if len(ok):
            li = min(int(ok[-1]), cap)
            fnd[g, : li + 1] = fnd[p, : li + 1]; fnd[g, li + 1:] = g
            attach[g] = (li, p)
        else:
            fnd[g] = g
        seen.append(g)
    return fnd, attach


def founder_bridges(D, fnd):
    """Merge-only component view: at each level, join a genome's cluster with
    the cluster of every type (founder) of that level within t of it. Names do
    not change; the component is a derived set. Returns comp (N x L)."""
    N = D.shape[0]
    comp = np.full((N, L), -1)
    for li, t in enumerate(LEVELS):
        types = np.flatnonzero(fnd[:, li] == np.arange(N))
        parent = {int(x): int(x) for x in types}
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for g in range(N):
            near = types[D[g, types] <= t]
            a = find(int(fnd[g, li]))
            for f in near:
                b = find(int(f))
                if a != b:
                    lo, hi = min(a, b), max(a, b)
                    parent[hi] = lo
                    a = lo
        comp[:, li] = [find(int(fnd[g, li])) for g in range(N)]
    return comp

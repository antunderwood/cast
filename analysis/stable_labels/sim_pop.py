"""Simulated bacterial population for nomenclature tests (research code).

A species tree: clades, random sequential splitting inside clades, mid-scale
clonal expansions and point-source outbreaks. Each branch carries a number of
mutations. d is tree-additive per spec version: each mutation is a site that a
version can see or not, recombination imports add SNPs that a version's filter
removes or not, and each genome has private assembly errors.
"""
import numpy as np


class Tree:
    def __init__(self):
        self.parent, self.mut, self.rec, self.time = [-1], [0], [0], [0.0]
        self.kind = ["root"]

    def add(self, p, mut, t, kind, rec=0):
        self.parent.append(p); self.mut.append(mut); self.rec.append(rec)
        self.time.append(t); self.kind.append(kind)
        return len(self.parent) - 1


def split_grow(tree, rng, root, n_tips, mean_mut, t0, t1, kind, rec_p=0.0):
    """Random sequential splitting from root until n_tips tips."""
    tips = [root]
    while len(tips) < n_tips:
        i = int(rng.integers(len(tips)))
        p = tips.pop(i)
        for _ in range(2):
            rec = int(rng.lognormal(np.log(40), 0.8)) if rng.random() < rec_p else 0
            tips.append(tree.add(p, int(rng.poisson(mean_mut)), 0.0, kind, rec))
    for x in tips:
        tree.time[x] = float(rng.uniform(t0, t1))
    return tips


def simulate(seed=1, n_clades=5, bg_per_clade=300, n_mid=25, n_ob=80):
    rng = np.random.default_rng(seed)
    tr = Tree()
    tips, outbreak, mid = [], {}, {}
    for c in range(n_clades):
        stem = tr.add(0, int(rng.integers(300, 1500)), 0.0, "stem")
        bg = split_grow(tr, rng, stem, bg_per_clade, 14.0, 0, 20, "bg", rec_p=0.03)
        tips += bg
    # mid-scale clonal expansions (5 to 40 SNPs wide) hanging off background tips
    anchors = rng.choice(tips, n_mid, replace=False)
    for m, a in enumerate(anchors):
        start = float(rng.uniform(0, 17))
        r = tr.add(int(a), int(rng.poisson(5)), 0.0, "mid")
        new = split_grow(tr, rng, r, int(rng.integers(15, 60)), 2.5, start, start + 3, "mid")
        for x in new:
            mid[x] = m
        tips += new
    # point-source outbreaks (0 to 5 SNPs wide), from background or mid tips
    anchors = rng.choice(tips, n_ob, replace=False)
    for o, a in enumerate(anchors):
        start = float(rng.uniform(0, 19.5))
        r = tr.add(int(a), int(rng.poisson(3)), 0.0, "ob")
        size = int(min(60, 3 + rng.geometric(1 / 10)))
        new = split_grow(tr, rng, r, size, 0.5, start, start + 0.4, "ob")
        for x in new:
            outbreak[x] = o
        tips += new
    tips = sorted(set(tips))
    # public order: sampling time plus a publication delay
    pub = np.array([tr.time[x] + rng.exponential(0.8) for x in tips])
    order = np.argsort(pub, kind="stable")
    tips = [tips[i] for i in order]
    tr.pub_sorted = pub[order]
    return tr, tips, outbreak, mid, rng


def incidence(tr, tips):
    M = len(tr.parent)
    P = np.zeros((len(tips), M), dtype=np.float32)
    for i, x in enumerate(tips):
        while x != -1:
            P[i, x] = 1.0
            x = tr.parent[x]
    return P


def version_weights(tr, rng, p_vis=0.95, rho=0.0, rec_detect=15, base=None):
    """Visible mutations per branch for one spec version. With base (the
    previous version's visible counts), each mutation's visibility flips with
    probability rho (seen -> unseen or unseen -> seen)."""
    mut = np.array(tr.mut)
    if base is None:
        vis = rng.binomial(mut, p_vis)
    else:
        lost = rng.binomial(base, rho)
        gained = rng.binomial(mut - base, min(1.0, rho * p_vis / (1 - p_vis)) if p_vis < 1 else 0.0)
        vis = base - lost + np.minimum(gained, mut - base)
    rec = np.array(tr.rec)
    rec_left = np.where(rec >= rec_detect, 0, rec)  # filter removes detectable imports
    return vis, rec_left


def distances(P, w, errors):
    c = P @ w.astype(np.float32)
    shared = (P * w.astype(np.float32)) @ P.T
    D = c[:, None] + c[None, :] - 2 * shared
    D = D + errors[:, None] + errors[None, :]
    np.fill_diagonal(D, 0)
    return np.rint(D).astype(np.int32)

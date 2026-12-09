"""Within-version and cross-version label experiments on simulated populations."""
import json, sys, numpy as np
from sim_pop import *
from schemes import *

def outbreak_mask(tips, ob):
    lab = np.array([ob.get(x, -1) for x in tips])
    M = (lab[:, None] == lab[None, :]) & (lab[:, None] >= 0)
    return M, lab

def split_at_coarser(D, fnd, li_t, li_c):
    """Pairs with d <= LEVELS[li_t] split at coarser level li_c."""
    N = D.shape[0]; iu = np.triu_indices(N, 1)
    close = D[iu] <= LEVELS[li_t]
    diff = fnd[iu[0], li_c] != fnd[iu[1], li_c]
    return int((close & diff).sum()), int(close.sum())

def run(seed, rho, rec_detect2, err2_extra, h_fn):
    tr, tips, ob, mid, rng = simulate(seed)
    P = incidence(tr, tips)
    vis1, rec1 = version_weights(tr, rng)
    err1 = rng.poisson(0.2, len(tips))
    D1 = distances(P, vis1 + rec1, err1)
    vis2, _ = version_weights(tr, rng, rho=rho, base=vis1)
    rec2 = np.where(np.array(tr.rec) >= rec_detect2, 0, np.array(tr.rec))
    err2 = np.maximum(0, err1 - rng.binomial(err1, 0.5)) + rng.poisson(err2_extra, len(tips))
    D2 = distances(P, vis2 + rec2, err2)
    N = len(tips)
    OB, lab = outbreak_mask(tips, ob)
    res = dict(seed=seed, N=N, rho=rho)
    iu = np.triu_indices(N, 1)
    dd = (D2 - D1)[iu]
    d1 = D1[iu]
    res["delta"] = {str(t): dict(pairs=int((d1 <= t).sum()),
                                  abs_mean=float(np.abs(dd[d1 <= t]).mean()),
                                  p99=float(np.percentile(np.abs(dd[(d1 <= t)]), 99)),
                                  max=int(np.abs(dd[d1 <= t]).max()))
                    for t in [5, 10, 25, 50, 100, 250]}
    # ---- within version (v1) ----
    schemes1 = {}
    schemes1["TD"] = top_down(D1)
    bu1, att1 = bottom_up(D1)
    schemes1["BU"] = bu1
    schemes1["LIN"] = lin_codes(D1)
    schemes1["SL"] = single_linkage(D1)
    res["within"] = {}
    for k, f in schemes1.items():
        allp = pair_metrics(D1, f)
        obp = pair_metrics(D1, f, mask_pairs=OB)
        coarse = {}
        for li_t, li_c in [(5, 4), (4, 3), (5, 3)]:
            coarse[f"{LEVELS[li_t]}@{LEVELS[li_c]}"] = split_at_coarser(D1, f, li_t, li_c)
        res["within"][k] = dict(all=allp, outbreak=obp, split_at_coarser=coarse)
    # ---- SL stability as genomes are added (10 snapshots) ----
    snaps = np.linspace(N // 10, N, 10).astype(int)
    changed = np.zeros(N, bool)
    prev = None
    for s in snaps:
        f = single_linkage(D1, genomes=range(s))
        if prev is not None:
            g = np.arange(len(prev_n))
            changed[g] |= (f[g] != prev[g]).any(axis=1)
        prev, prev_n = f, range(s)
    res["SL_changed_over_snapshots"] = float(changed.mean())
    # ---- cross version ----
    h = np.array([h_fn(t) for t in LEVELS])
    res["h"] = h.tolist()
    cross = {}
    td2 = top_down(D2)
    cross["TD_memoryless"] = change_rate(schemes1["TD"], td2, range(N))
    td2h0 = top_down(D2, prev=schemes1["TD"], h=np.zeros(L, int))
    cross["TD_typified_h0"] = change_rate(schemes1["TD"], td2h0, range(N))
    td2h = top_down(D2, prev=schemes1["TD"], h=h)
    cross["TD_typified_h"] = change_rate(schemes1["TD"], td2h, range(N))
    bu2, _ = bottom_up(D2)
    cross["BU_memoryless"] = change_rate(bu1, bu2, range(N))
    bu2h0, _ = bottom_up(D2, prev_attach=att1, h=np.zeros(L, int))
    cross["BU_typified_h0"] = change_rate(bu1, bu2h0, range(N))
    bu2h, att2 = bottom_up(D2, prev_attach=att1, h=h)
    cross["BU_typified_h"] = change_rate(bu1, bu2h, range(N))
    cross["LIN_memoryless"] = change_rate(schemes1["LIN"], lin_codes(D2), range(N))
    cross["SL_memoryless"] = change_rate(schemes1["SL"], single_linkage(D2), range(N))
    res["cross"] = {k: dict(cluster=v[0].round(4).tolist(), prefix=v[1].round(4).tolist()) for k, v in cross.items()}
    # outbreak-level: fraction of outbreaks whose t5 founder changes for >10% of members
    obs = sorted(set(lab[lab >= 0]))
    li5 = list(LEVELS).index(5)
    def ob_changed(f1, f2):
        n = 0
        for o in obs:
            g = np.flatnonzero(lab == o)
            n += ((f1[g, :li5 + 1] != f2[g, :li5 + 1]).any(axis=1).mean() > 0.1)
        return n / len(obs)
    res["outbreak_label_changed"] = {
        "TD_memoryless": ob_changed(schemes1["TD"], td2),
        "TD_typified_h": ob_changed(schemes1["TD"], td2h),
        "BU_memoryless": ob_changed(bu1, bu2),
        "BU_typified_h": ob_changed(bu1, bu2h),
        "SL_memoryless": ob_changed(schemes1["SL"], single_linkage(D2)),
    }
    # certificate cost of the typified BU: kept attachments now beyond t under v2
    kept = [(g, l, f) for g, (l, f) in enumerate(att2) if l >= 0]
    beyond = sum(1 for g, l, f in kept if D2[g, f] > LEVELS[l])
    res["BU_typified_beyond_t"] = [beyond, len(kept)]
    # v2 within-version quality of the typified labels (are they still good labels?)
    res["v2_quality"] = {"BU_typified_h": pair_metrics(D2, bu2h)[li5], "BU_fresh": pair_metrics(D2, bu2)[li5],
                         "TD_typified_h": pair_metrics(D2, td2h)[li5], "TD_fresh": pair_metrics(D2, td2)[li5]}
    return res

if __name__ == "__main__":
    seed = int(sys.argv[1]); rho = float(sys.argv[2]); rec2 = int(sys.argv[3]); e2 = float(sys.argv[4])
    hmode = sys.argv[5]
    hfn = {"none": lambda t: 0, "1+2pct": lambda t: 1 + int(np.ceil(0.02 * t)),
           "2+4pct": lambda t: 2 + int(np.ceil(0.04 * t))}[hmode]
    r = run(seed, rho, rec2, e2, hfn)
    print(json.dumps(r))


def snapshot_density_order(D, pub_order_times, months=1, t=5):
    """Order key (snapshot, -density within snapshot at t, public order)."""
    N = D.shape[0]
    snap = np.floor(np.asarray(pub_order_times) * 12 / months).astype(int)
    dens = np.zeros(N, int)
    for s in np.unique(snap):
        g = np.flatnonzero(snap == s)
        sub = D[np.ix_(g, g)] <= t
        dens[g] = sub.sum(axis=1)
    return sorted(range(N), key=lambda i: (snap[i], -dens[i], i))

"""Founder-anchored migration with a band calibrated from measured version noise:
h_t = max(1, ceil(99th percentile of |d2 - d1|)) over the pairs of a genome and its
founder at level t: the attachment pairs for the bottom-up rule, and each genome's own
founder at that level for the top-down rule. Two variants: the pairs in the upper half
of the level (d1 > t/2; the proposed band) and all pairs ("_all" keys).
A spec maintainer can measure this with a few d per genome."""
import json, sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sim_pop import *; from schemes import *
from run_sim import outbreak_mask
rows = []
for seed in range(1, 6):
    for rho, rec2, e2 in [(0.01, 20, 0.05), (0.03, 30, 0.1), (0.08, 40, 0.2)]:
        tr, tips, ob, mid, rng = simulate(seed)
        P = incidence(tr, tips)
        vis1, rec1 = version_weights(tr, rng)
        err1 = rng.poisson(0.2, len(tips))
        D1 = distances(P, vis1 + rec1, err1)
        vis2, _ = version_weights(tr, rng, rho=rho, base=vis1)
        recv2 = np.where(np.array(tr.rec) >= rec2, 0, np.array(tr.rec))
        err2 = np.maximum(0, err1 - rng.binomial(err1, 0.5)) + rng.poisson(e2, len(tips))
        D2 = distances(P, vis2 + recv2, err2)
        N = len(tips)
        bu1, att1 = bottom_up(D1)
        td1 = top_down(D1)
        _, lab = outbreak_mask(tips, ob)
        obs = sorted(set(lab[lab >= 0]))

        def ob_changed(f1, f2):
            return float(np.mean([((f1[np.flatnonzero(lab == o), :6] != f2[np.flatnonzero(lab == o), :6]).any(axis=1).mean() > 0.1) for o in obs]))

        r = dict(seed=seed, rho=rho)
        for sfx, upper in [("", True), ("_all", False)]:
            h = band_from_pairs(D1, D2, bu_pairs(att1), upper)
            h_td = band_from_pairs(D1, D2, td_pairs(td1), upper)
            bu2, att2 = bottom_up(D2, prev_attach=att1, h=h)
            td2 = top_down(D2, prev=td1, h=h_td)
            cb, pb = change_rate(bu1, bu2, range(N)); ct, pt = change_rate(td1, td2, range(N))
            kept = [(g, l, f) for g, (l, f) in enumerate(att2) if l >= 0]
            beyond5 = [D2[g, f] - LEVELS[l] for g, l, f in kept if l == 5 and D2[g, f] > LEVELS[l]]
            r.update({
                "h" + sfx: h.tolist(), "h_TD" + sfx: h_td.tolist(),
                "BU_prefix" + sfx: pb.round(4).tolist(), "BU_cluster" + sfx: cb.round(4).tolist(),
                "TD_prefix" + sfx: pt.round(4).tolist(), "TD_cluster" + sfx: ct.round(4).tolist(),
                "ob_BU" + sfx: ob_changed(bu1, bu2), "ob_TD" + sfx: ob_changed(td1, td2),
                "beyond_any" + sfx: sum(1 for g, l, f in kept if D2[g, f] > LEVELS[l]) / len(kept),
                "t5_kept" + sfx: sum(1 for g, l, f in kept if l == 5), "t5_beyond" + sfx: len(beyond5),
                "t5_beyond_max" + sfx: int(max(beyond5)) if beyond5 else 0,
            })
        rows.append(r)
        print(r, flush=True)
json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "multi_calibrated.json"), "w"))

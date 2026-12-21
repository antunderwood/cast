"""Run the per-isolate masking experiment on one genome set.

Usage: python3 run_set.py NAME LIST.tsv OUT_DIR [R,R,...]
LIST.tsv: name<TAB>fasta path (plain or gzip), in the order of the matrix to
compare with. OUT_DIR gets NAME.npz (matrices) and NAME.json (summary).

Steps: profile every genome with `cast profile`; build the site universe and an
allele matrix E; unfiltered n and d by matrix products; for each panel radius R:
greedy founder panel in name order (a genome joins the panel when its unfiltered
d to every panel member is above R), nearest other founder per genome, masks from
the SPEC 4 rule on (genome, founder), masked n and d by matrix products.
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pim  # noqa: E402


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    name, lst, out = sys.argv[1:4]
    radii = [int(x) for x in (sys.argv[4] if len(sys.argv) > 4 else "50,100,250").split(",")]
    os.makedirs(out, exist_ok=True)
    rows = [l.rstrip("\n").split("\t") for l in open(lst) if l.strip()]
    names = [r[0] for r in rows]
    fasta = {r[0]: r[1] for r in rows}
    N = len(names)
    tmp = os.path.join(out, f"{name}.tmp")
    os.makedirs(tmp, exist_ok=True)
    pf = {a: os.path.join(tmp, a + ".castp") for a in names}

    def prof(a):
        if not os.path.exists(pf[a]):
            pim.make_profile(fasta[a], pf[a] + ".t")
            os.replace(pf[a] + ".t", pf[a])
        return pf[a]

    # pass 1: universe
    log("pass 1: profiles and site universe", N)
    U = np.empty(0, np.uint64)
    for a in names:
        ids = pim.read_castp(prof(a))[0]
        if len(U) == 0:
            U = ids.copy()
            continue
        j = np.searchsorted(U, ids)
        j[j == len(U)] = len(U) - 1
        new = ids[U[j] != ids]
        if len(new):
            U = np.sort(np.concatenate((U, new)))
    log("universe", len(U))
    # pass 2: allele matrix
    E = np.zeros((N, len(U)), np.uint8)
    own = {}
    for g, a in enumerate(names):
        ids, al, _, _ = pim.read_castp(pf[a])
        E[g, np.searchsorted(U, ids)] = al + 1
    log("E built", E.shape, E.nbytes / 1e9, "GB")
    # drop columns held by fewer than 2 genomes (they never enter n or d)
    keep = (E > 0).sum(0) >= 2
    log("columns held by >= 2 genomes:", int(keep.sum()), "of", len(keep))
    E = np.ascontiguousarray(E[:, keep])
    U = U[keep]

    n0, d0 = pim.gram(E)
    log("unfiltered gram done")
    res = {"n0": n0, "d0": d0}
    summary = {"name": name, "N": N, "sites_in_universe": int(len(U)), "configs": {}}
    v0, tot = pim.violations(d0)
    summary["triples"] = tot
    summary["unfiltered"] = {"violating": v0, "rate": v0 / tot}
    log("unfiltered violations", v0, tot, v0 / tot)

    configs = [(R, False, 1) for R in radii]
    configs.append((radii[len(radii) // 2], True, 1))  # span variant at the middle radius
    if N <= 400:  # the 3-founder variant costs 3 times the mask step; skipped for the largest set
        configs.append((radii[len(radii) // 2], False, 3))  # union of marks against the 3 nearest founders
    rng = np.random.default_rng(20261221)
    for R, span, K in configs:
        tag = f"R{R}" + ("_span" if span else "") + (f"_K{K}" if K > 1 else "")
        t0 = time.time()
        # panel
        panel = []
        for g in range(N):
            if not panel or d0[g, panel].min() > R:
                panel.append(g)
        founder = np.full(N, -1)
        flists = []
        for g in range(N):
            cand = [p for p in panel if p != g]
            cand.sort(key=lambda p: (d0[g, p], p))
            flists.append(cand[:K])
            if cand:
                founder[g] = cand[0]
        log(tag, "panel size", len(panel))
        # masks
        cache = {}
        masked_ids = []
        info = []
        for g in range(N):
            fl = flists[g]
            if not fl:
                masked_ids.append(np.empty(0, np.uint64))
                info.append((g, -1, 0, 0, 0))
                continue
            X = pim.read_castp(pf[names[g]])
            allm = np.zeros(len(X[0]), bool)
            for f in fl:
                if f not in cache:
                    if len(cache) > 12:
                        cache.clear()
                    cache[f] = pim.read_castp(pf[names[f]])
                m, p = pim.isolate_mask(X, cache[f], span=span)
                allm |= m
            masked_ids.append(X[0][allm])
            info.append((g, int(fl[0]), int(p["d"]), int(p["thr"] or 0), int(allm.sum())))
        # apply
        saved = []
        for g, ids in enumerate(masked_ids):
            if len(ids) == 0:
                saved.append(None)
                continue
            j = np.searchsorted(U, ids)
            ok = (j < len(U))
            j = j[ok]
            ok2 = U[j] == ids[ok]
            j = j[ok2]
            saved.append((j, E[g, j].copy()))
            E[g, j] = 0
        n1, d1 = pim.gram(E)
        # exact cap U for sampled triples (lemma 1): per-isolate d is Hamming over kept sites
        v1, _ = pim.violations(d1)
        samp = {"rate": v1 / tot, "violating": v1}
        # sample random triples and violating triples; compute U and check v <= U
        trip = []
        while len(trip) < 600:
            a, b, c = rng.choice(N, 3, replace=False)
            trip.append((a, b, c))
        chk = []
        for a, b, c in trip:
            for (x, mid, y) in ((a, b, c), (a, c, b), (b, a, c)):
                v = d1[x, y] - d1[x, mid] - d1[mid, y]
                if v > 0:
                    pa, pb, pc = E[x], E[mid], E[y]
                    diff_xy = (pa > 0) & (pc > 0) & (pa != pc)
                    cap = int((diff_xy & (pb == 0)).sum())
                    chk.append((int(v), cap))
        samp["sampled_violations_checked"] = len(chk)
        samp["sampled_v_above_cap"] = int(sum(1 for v, c in chk if v > c))
        samp["sampled_v_equals_cap"] = int(sum(1 for v, c in chk if v == c))
        samp["sampled_max_v"] = int(max([v for v, c in chk] or [0]))
        # diagnostic arm, NOT per-isolate masking: restrict to a frozen panel core (sites
        # held by at least 95% of the founders), with the per-isolate masks applied.
        core = (E[panel] > 0).mean(0) >= 0.95
        nc, dc = pim.gram(np.ascontiguousarray(E[:, core]))
        vc, _ = pim.violations(dc)
        samp["panel_core_sites"] = int(core.sum())
        samp["panel_core_rate"] = vc / tot
        res[f"d_core_{tag}"] = dc
        res[f"n_core_{tag}"] = nc
        # restore
        for g, s in enumerate(saved):
            if s is not None:
                E[g, s[0]] = s[1]
        res[f"n_{tag}"] = n1
        res[f"d_{tag}"] = d1
        res[f"founder_{tag}"] = founder
        res[f"panel_{tag}"] = np.array(panel)
        res[f"info_{tag}"] = np.array(info)
        samp["panel_size"] = len(panel)
        samp["masked_sites_median"] = float(np.median([len(m) for m in masked_ids]))
        samp["isolates_with_mask"] = int(sum(1 for m in masked_ids if len(m)))
        samp["seconds"] = round(time.time() - t0)
        summary["configs"][tag] = samp
        log(tag, json.dumps(samp))
        np.savez_compressed(os.path.join(out, f"{name}.npz"), names=np.array(names), **res)
        json.dump(summary, open(os.path.join(out, f"{name}.json"), "w"), indent=1)
    log("done")


if __name__ == "__main__":
    main()

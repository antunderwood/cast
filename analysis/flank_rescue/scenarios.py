"""Targeted simulations with known truth for the flank rescue study.

Each scenario builds a random 200 kb genome A and derives B by a known list of
edits (substitutions, insertions, deletions). Truth d is the number of
substitutions that survive in both genomes. Every method is run on (A, B) and on
(B, A); the two runs must agree exactly (symmetry check).

Run: python3 scenarios.py results/scenarios.tsv
"""
import json
import os
import zlib
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402

G = 200_000
SLOT = 400          # events sit in separate 400 bp slots, so they do not interact
NSLOT = (G - 1000) // SLOT
ALPH = np.array(list("ACGT"))
SEEDS = (1, 2, 3)
METHODS = ("exact", "R1", "R2", "R3h1", "R3h2")


def to_str(c):
    return "".join(ALPH[c])


def apply_edits(a, edits, rng):
    """edits: list of (pos, kind, arg) in A coordinates. kind: 'sub', 'ins' (arg =
    inserted codes, placed before pos), 'del' (arg = length). Returns B and the
    number of substitutions that survive (truth d)."""
    b = a.copy()
    deleted = np.zeros(len(a), bool)
    for p, kind, arg in edits:
        if kind == "del":
            deleted[p:p + arg] = True
    subs = sorted({p for p, kind, _ in edits if kind == "sub" and not deleted[p]})
    for p in subs:
        b[p] = (b[p] + rng.integers(1, 4)) % 4
    pieces, last = [], 0
    cuts = sorted([(p, kind, arg) for p, kind, arg in edits if kind in ("ins", "del")],
                  key=lambda e: (e[0], e[1]))
    for p, kind, arg in cuts:
        if p < last:  # inside an earlier deletion
            if kind == "del":
                last = max(last, p + arg)
            continue
        pieces.append(b[last:p])
        if kind == "ins":
            pieces.append(np.asarray(arg, np.uint8))
            last = p
        else:
            last = p + arg
    pieces.append(b[last:])
    return np.concatenate(pieces).astype(np.uint8), len(subs)


def slots(rng, k):
    idx = np.sort(rng.choice(NSLOT, k, replace=False))
    return 500 + idx * SLOT + 100  # 100 bases into each slot


def fragment(codes, nbreak, rng):
    if nbreak == 0:
        return [to_str(codes)]
    bps = np.sort(rng.choice(np.arange(1000, len(codes) - 1000), nbreak, replace=False))
    out, prev = [], 0
    for bp in list(bps) + [len(codes)]:
        out.append(to_str(codes[prev:bp]))
        prev = bp
    return out


# --------------------------------------------------------------------------- scenarios
def sc_isolated(rng):
    return [(p, "sub", None) for p in slots(rng, 100)]


def sc_pairs(spacing):
    def f(rng):
        e = []
        for p in slots(rng, 100):
            e += [(p, "sub", None), (p + spacing, "sub", None)]
        return e
    return f


def sc_mnv(k):
    def f(rng):
        e = []
        for p in slots(rng, 60):
            e += [(p + j, "sub", None) for j in range(k)]
        return e
    return f


def sc_cluster(m, w):
    def f(rng):
        e = []
        for p in slots(rng, 60):
            offs = np.sort(rng.choice(w, m, replace=False))
            e += [(int(p + o), "sub", None) for o in offs]
        return e
    return f


def sc_snp_indel(dist, size, kind):
    def f(rng):
        e = []
        for p in slots(rng, 80):
            e.append((p, "sub", None))
            q = p + dist
            if kind == "ins":
                e.append((q, "ins", rng.integers(0, 4, size).astype(np.uint8)))
            else:
                e.append((q, "del", size))
        return e
    return f


def sc_indel_only(rng):
    e = []
    for p in slots(rng, 100):
        size = int(rng.integers(1, 11))
        if rng.random() < 0.5:
            e.append((p, "ins", rng.integers(0, 4, size).astype(np.uint8)))
        else:
            e.append((p, "del", size))
    return e


def sc_homopolymer(a, rng):
    """Plant runs of 8 identical bases in A, then change run length by one in B."""
    e = []
    for p in slots(rng, 100):
        a[p:p + 8] = a[p]
        if rng.random() < 0.5:
            e.append((p + 4, "ins", np.array([a[p]], np.uint8)))
        else:
            e.append((p + 4, "del", 1))
    return e


def sc_compensating(dist):
    def f(rng):
        e = []
        for p in slots(rng, 80):
            e.append((p, "ins", rng.integers(0, 4, 1).astype(np.uint8)))
            e.append((p + dist, "del", 1))
        return e
    return f


def sc_density(mu):
    def f(rng):
        nsub = rng.poisson(mu * (G - 400))
        subp = rng.choice(np.arange(200, G - 200), nsub, replace=False)
        e = [(int(p), "sub", None) for p in subp]
        nind = rng.poisson(mu / 10 * (G - 400))
        taken = set(subp.tolist())
        for p in rng.choice(np.arange(200, G - 200), nind, replace=False):
            p = int(p)
            size = int(rng.integers(1, 6))
            if rng.random() < 0.5:
                e.append((p, "ins", rng.integers(0, 4, size).astype(np.uint8)))
            else:
                if any((p + j) in taken for j in range(size)):
                    continue
                e.append((p, "del", size))
        return e
    return f


def sc_recomb(div):
    """10 background SNPs plus a 10 kb import at divergence `div` (subs) with
    indels at div/10, from a donor that differs only inside the import."""
    def f(rng):
        bg = rng.choice(np.arange(1000, 90_000), 10, replace=False)
        e = [(int(p), "sub", None) for p in bg]
        lo, hi = 100_000, 110_000
        nsub = rng.binomial(hi - lo, div)
        subp = rng.choice(np.arange(lo, hi), nsub, replace=False)
        e += [(int(p), "sub", None) for p in subp]
        taken = set(subp.tolist())
        for p in rng.choice(np.arange(lo, hi), rng.binomial(hi - lo, div / 10), replace=False):
            p = int(p)
            if p in taken:
                continue
            if rng.random() < 0.5:
                e.append((p, "ins", rng.integers(0, 4, 1).astype(np.uint8)))
            else:
                e.append((p, "del", 1))
        return e
    return f


SCENARIOS = [("isolated", {}, sc_isolated, 0)]
SCENARIOS += [(f"pair_s{s}", {"spacing": s}, sc_pairs(s), 0)
              for s in (1, 2, 3, 5, 8, 10, 12, 14, 15, 16, 20, 30)]
SCENARIOS += [(f"mnv{k}", {"k": k}, sc_mnv(k), 0) for k in (2, 3, 4)]
SCENARIOS += [(f"cluster_m{m}_w{w}", {"m": m, "w": w}, sc_cluster(m, w), 0)
              for m, w in ((3, 10), (3, 30), (5, 30), (5, 60), (10, 100), (20, 200))]
SCENARIOS += [(f"snp_{k}{z}_at{dd}", {"dist": dd, "size": z, "kind": k}, sc_snp_indel(dd, z, k), 0)
              for k in ("del", "ins") for z in (1, 3, 10) for dd in (2, 5, 10, 15, 20)]
SCENARIOS += [("indel_only", {}, sc_indel_only, 0)]
SCENARIOS += [("homopolymer", {}, "homopolymer", 0)]
SCENARIOS += [(f"compensating_at{dd}", {"dist": dd}, sc_compensating(dd), 0)
              for dd in (2, 4, 8, 16)]
SCENARIOS += [(f"density_{mu:g}", {"mu": mu}, sc_density(mu), 0)
              for mu in (1e-4, 1e-3, 3e-3, 1e-2, 2e-2, 5e-2)]
SCENARIOS += [(f"recomb_{div:g}", {"div": div}, sc_recomb(div), 0) for div in (0.01, 0.03, 0.05)]
SCENARIOS += [("pair_s5_fragB50", {"spacing": 5, "breaksB": 50}, sc_pairs(5), 50)]


def run(out_tsv):
    rows = []
    t0 = time.time()
    for name, params, fn, nbreak in SCENARIOS:
        for seed in SEEDS:
            rng = np.random.default_rng([20261205, seed, zlib.crc32(name.encode())])
            a = rng.integers(0, 4, G).astype(np.uint8)
            if fn == "homopolymer":
                edits = sc_homopolymer(a, rng)
            else:
                edits = fn(rng)
            b, truth = apply_edits(a, edits, rng)
            A = R.profile([to_str(a)])
            B = R.profile(fragment(b, nbreak, rng))
            t = time.time()
            o = R.compare_all(A, B)
            o_rev = R.compare_all(B, A)
            sym = o == o_rev
            row = {"scenario": name, "params": json.dumps(params), "seed": seed,
                   "truth_d": truth, "len_A": len(a), "len_B": len(b), "symmetric": sym,
                   "seconds": round(time.time() - t, 2)}
            row.update(o)
            rows.append(row)
        print(f"{name}: truth {truth} exact {o['exact_d']} R1 {o['R1_d']} R2 {o['R2_d']} "
              f"R3h1 {o['R3h1_d']} R3h2 {o['R3h2_d']} sym {sym}  ({time.time() - t0:.0f} s)",
              flush=True)
    cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in (
        "scenario", "params", "seed", "truth_d"), k))
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print("wrote", out_tsv, len(rows), "rows")


SENSITIVITY = ("isolated", "mnv", "cluster", "snp_del1_at", "snp_ins1_at", "indel_only",
               "homopolymer", "compensating", "density", "recomb")

if __name__ == "__main__":
    # usage: scenarios.py OUT.tsv [COSTS]   (COSTS: bwa (default) or asm5)
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results", "scenarios.tsv")
    if len(sys.argv) > 2 and sys.argv[2] != "bwa":
        R.set_costs(sys.argv[2])
        SCENARIOS[:] = [s for s in SCENARIOS if s[0].startswith(SENSITIVITY)]
    print("costs MIS, GO, GE =", R.MIS, R.GO, R.GE, flush=True)
    run(out)

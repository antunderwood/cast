"""CAST invariants for the rescue prototype, on the PoC simulated population.

Checks, for exact CAST and R2 (raw and filtered):
1. symmetry: compare(A, B) == compare(B, A), every field;
2. self-distance: d(A, A) = 0 for every method;
3. determinism: profiles rebuilt from the files give identical results;
4. orientation: B with every contig reverse-complemented and the contig order
   reversed gives the same d and n (raw), and reports whether filtered values move,
   for the SPEC 4 filter (with record 0002) and for the two proposed variants:
   the orientation-free filter (rescue.recomb_filter_free, F1) and F1 with the
   iterated background rate (rescue.recomb_filter_iter, F2).

Run: python3 check_invariants.py DATA results/invariants.json
"""
import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402

D, OUT = sys.argv[1], sys.argv[2]
truth = json.load(open(f"{D}/truth.json"))
names = truth["names"]
rng = np.random.default_rng(20261205)
pairs = [tuple(p) for p in rng.choice(names, (16, 2), replace=True) if p[0] != p[1]]
pairs += [("OB05", "OB00"), ("OB17", "OB03"), ("OB00", "L3_bg0"), ("L1_bg2", "L2_bg1")]
iso = sorted({x for p in pairs for x in p})


def ctgs(n):
    return cast.read_fasta(f"{D}/{n}@labA.fa")


def rc_str(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


P = {n: R.profile(ctgs(n)) for n in iso}
P2 = {n: R.profile(ctgs(n)) for n in iso}  # rebuilt
Prc = {n: R.profile([rc_str(c) for c in ctgs(n)][::-1]) for n in iso}
res = {"pairs": len(pairs), "symmetric": 0, "deterministic": 0, "orientation_raw_same": 0,
       "orientation_filtered_same": 0, "orientation_filtered_diffs": [], "self_zero": 0,
       "free_filter_symmetric": 0, "free_filter_orientation_same": 0,
       "iter_filter_symmetric": 0, "iter_filter_orientation_same": 0, "iter_filter_deterministic": 0}
KEYS_RAW = ("exact_d", "exact_n", "R1_d", "R1_n", "R2_d", "R2_n")
KEYS_F = ("exact_fd", "exact_fn", "R2_fd", "R2_fn")
KEYS_FF = ("exact_ffd", "exact_ffn", "R2_ffd", "R2_ffn")
KEYS_IF = ("exact_ifd", "exact_ifn", "R2_ifd", "R2_ifn")
for a, b in pairs:
    o = R.compare_all(P[a], P[b], tolerant=(1, 2), free_filter=True)
    o_ba = R.compare_all(P[b], P[a], tolerant=(1, 2), free_filter=True)
    res["symmetric"] += o == o_ba
    res["free_filter_symmetric"] += all(o[k] == o_ba[k] for k in KEYS_FF)
    res["iter_filter_symmetric"] += all(o[k] == o_ba[k] for k in KEYS_IF)
    o2 = R.compare_all(P2[a], P2[b], tolerant=(1, 2), free_filter=True)
    res["deterministic"] += o == o2
    res["iter_filter_deterministic"] += all(o[k] == o2[k] for k in KEYS_IF)
    orc = R.compare_all(P[a], Prc[b], tolerant=(1, 2), free_filter=True)
    res["free_filter_orientation_same"] += all(o[k] == orc[k] for k in KEYS_FF)
    res["iter_filter_orientation_same"] += all(o[k] == orc[k] for k in KEYS_IF)
    res["orientation_raw_same"] += all(o[k] == orc[k] for k in KEYS_RAW)
    same_f = all(o[k] == orc[k] for k in KEYS_F)
    res["orientation_filtered_same"] += same_f
    if not same_f:
        res["orientation_filtered_diffs"].append(
            {"pair": f"{a}|{b}", **{k: [o[k], orc[k]] for k in KEYS_F + KEYS_FF + KEYS_IF}})
for n in iso:
    o = R.compare_all(P[n], P[n], tolerant=(1, 2))
    res["self_zero"] += all(o[k] == 0 for k in o if k.endswith("_d") or k.endswith("_fd"))
res["isolates_self_checked"] = len(iso)
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps(res, indent=1))

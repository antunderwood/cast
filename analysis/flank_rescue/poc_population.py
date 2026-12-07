"""Run the rescue prototype on the PoC simulated population (poc/sim.py output).

Usage:
  python3 ../../poc/sim.py DATA              # writes 70 assemblies + truth.json
  python3 poc_population.py DATA results/    # this script

Pairs: every lab A pair with truth <= 2,000 SNPs, plus a seeded sample of 60 more
distant pairs (to keep compute modest). Cross-lab: each lab B copy against all lab A
isolates. Truth is truth.json "pan" (substitutions in shared pangenome sequence), as
in poc/analyse.py. Uses 2 worker processes.
"""
import glob
import itertools
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402

D, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
truth = json.load(open(f"{D}/truth.json"))
names = truth["names"]


def T(a, b, kind="pan"):
    return truth[kind].get(f"{a}|{b}", truth[kind].get(f"{b}|{a}"))


PROF = {}


def _load(path):
    return os.path.basename(path)[:-3], R.profile(cast.read_fasta(path))


def _pair(job):
    a, b, with_r1 = job
    pa, pb = PROF[a], PROF[b]
    t = time.time()
    o = R.compare_all(pa, pb, tolerant=(), recomb=True)
    if not with_r1:
        o.pop("R1_d"), o.pop("R1_n")
    o["seconds"] = round(time.time() - t, 2)
    o["a"], o["b"] = a, b
    return o


if __name__ == "__main__":
    t0 = time.time()
    files = sorted(glob.glob(f"{D}/*.fa"))
    with mp.get_context("fork").Pool(2) as pool:
        for k, p in pool.map(_load, files):
            PROF[k] = p
    print(f"profiles: {len(PROF)} in {time.time() - t0:.0f} s", flush=True)

    rng = np.random.default_rng(20261205)
    allp = list(itertools.combinations(names, 2))
    near = [(a, b) for a, b in allp if T(a, b) <= 2000]
    far = [(a, b) for a, b in allp if T(a, b) > 2000]
    far_s = [far[i] for i in sorted(rng.choice(len(far), 60, replace=False))]
    jobs = [(a + "@labA", b + "@labA", True) for a, b in near] + \
           [(a + "@labA", b + "@labA", False) for a, b in far_s]
    # cross-lab: lab B copy of each re-assembled isolate against every lab A isolate
    labB = sorted(k for k in PROF if k.endswith("@labB"))
    jobs += [(kb, n + "@labA", True) for kb in labB for n in names]
    with mp.get_context("fork").Pool(2) as pool:
        rows = pool.map(_pair, jobs, chunksize=8)
    for r in rows:
        a, b = r["a"].split("@")[0], r["b"].split("@")[0]
        r["truth_pan"] = 0 if a == b else T(a, b)
        r["recomb"] = (a in truth["recomb"]) or (b in truth["recomb"])
        r["lab_pair"] = r["a"].split("@")[1] + "-" + r["b"].split("@")[1]
    cols = ["a", "b", "lab_pair", "truth_pan", "recomb"] + sorted(
        {k for r in rows for k in r} - {"a", "b", "lab_pair", "truth_pan", "recomb"})
    with open(f"{OUT}/poc_pairs.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print(f"pairs: {len(rows)} in {time.time() - t0:.0f} s", flush=True)

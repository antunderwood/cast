"""Truth tables for the two simulations. Usage: truth_sims.py RES_DIR SIM_DIR SIM2_DIR"""
import glob, json, os, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pim
from analyze import truth_table, tags

RES, SIM, SIM2 = sys.argv[1:4]


def cast_dist_matrix(name):
    files = sorted(glob.glob(f"{RES}/{name}.tmp/*.castp"))
    names = [os.path.basename(f)[:-6] for f in files]
    out = subprocess.run([pim.CAST, "dist", *files], capture_output=True, text=True, check=True).stdout.splitlines()[1:]
    N = len(names)
    M = np.zeros((N, N)); Mf = np.zeros((N, N))
    k = 0
    for i in range(N):
        for j in range(i + 1, N):
            r = out[k].split("\t"); k += 1
            M[i, j] = M[j, i] = float(r[3])
            Mf[i, j] = Mf[j, i] = float(r[6]) if r[6] != "NA" else float(r[3])
    return names, Mf


def arms_for(name, z, names):
    ordr = [list(z["names"]).index(n) for n in names] if False else None
    nm = [str(x) for x in z["names"]]
    cn, Mf = cast_dist_matrix(name)
    ix = [nm.index(n) for n in cn]
    arms = {"pairwise filter (cast dist)": Mf, "no filter": z["d0"][np.ix_(ix, ix)]}
    for t in tags(z):
        arms[f"per-isolate {t}"] = z["d_" + t][np.ix_(ix, ix)]
    return cn, arms


# poc simulation
z = np.load(f"{RES}/sim.npz")
truth = json.load(open(f"{SIM}/truth.json"))["pan"]
cn, arms = arms_for("sim", z, [str(x) for x in z["names"]])
a, b, t = [], [], []
for k, v in truth.items():
    x, y = k.split("|")
    x, y = x.replace("@labA", ""), y.replace("@labA", "")
    if x in cn and y in cn:
        a.append(x); b.append(y); t.append(v)
truth_table("poc/sim.py, 60 lab A isolates, 2 imports (truth = simulated pangenome SNPs)", cn, arms, a, b, np.array(t))
# sim2
z = np.load(f"{RES}/sim2.npz")
cn, arms = arms_for("sim2", z, [str(x) for x in z["names"]])
rows = [l.rstrip("\n").split("\t") for l in open(f"{SIM2}/truth.tsv")][1:]
truth_table("sim2.py, 84 isolates, 36 imports (truth = clonal Hamming distance)", cn, arms,
            [r[0] for r in rows], [r[1] for r in rows], np.array([int(r[2]) for r in rows]))

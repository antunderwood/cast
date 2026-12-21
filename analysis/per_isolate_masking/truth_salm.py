"""Truth tables for the Salmonella sets. Usage: truth_salm.py RES_DIR REPO_ROOT
PHE 525 against Snippy (analysis/phe_replay/results/masked/dist_agree.tsv, 140 genomes)
and UK 251 against NCBI cluster SNP distances (research/phe-replay/uk/ncbi_dist.tsv)."""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pim
from analyze import truth_table, tags

RES, ROOT = sys.argv[1:3]
UKD = "/mnt/project-files/research/phe-replay/uk/ncbi_dist.tsv"


def nan_matrix(N):
    return np.full((N, N), np.nan)


# PHE 525, Snippy truth
z = np.load(f"{RES}/phe525.npz")
names = [str(x) for x in z["names"]]
ix = {n: i for i, n in enumerate(names)}
rows = [r for r in csv.reader(open(f"{ROOT}/analysis/phe_replay/results/masked/dist_agree.tsv"), delimiter="\t")][1:]
rows = [r for r in rows if r[0] in ix and r[1] in ix]
Mf = nan_matrix(len(names))
for r in rows:
    Mf[ix[r[0]], ix[r[1]]] = Mf[ix[r[1]], ix[r[0]]] = float(r[2])
arms = {"pairwise filter (cast_d of the replay)": Mf, "no filter": z["d0"]}
for t in tags(z):
    arms[f"per-isolate {t}"] = z["d_" + t]
truth_table(f"PHE masked genomes with Snippy truth ({len(rows)} pairs)", names, arms,
            [r[0] for r in rows], [r[1] for r in rows], np.array([float(r[3]) for r in rows]))
# UK 251, NCBI SNP distance
z = np.load(f"{RES}/uk251.npz")
names = [str(x) for x in z["names"]]
ix = {n: i for i, n in enumerate(names)}
rows = [r for r in csv.reader(open(UKD), delimiter="\t")][1:]
rows = [r for r in rows if r[1] in ix and r[2] in ix]
# pairwise-filter values for the truth pairs: uk_pairwise.py wrote them while the profiles existed
Mf = np.load(f"{RES}/uk251_pairwise.npy")
arms = {"pairwise filter (SPEC 4)": Mf, "no filter": z["d0"]}
for t in tags(z):
    arms[f"per-isolate {t}"] = z["d_" + t]
truth_table(f"UK 251 with NCBI SNP distances ({len(rows)} pairs)", names, arms,
            [r[1] for r in rows], [r[2] for r in rows], np.array([float(r[3]) for r in rows]))

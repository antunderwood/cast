import json, time, glob, os, sys, itertools, random
import numpy as np, mappy
import cast
from refsnp import call, pair_dist

D = sys.argv[1]; OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
truth = json.load(open(f"{D}/truth.json"))
names = truth["names"]
def T(a, b, kind="pan"):
    return truth[kind].get(f"{a}|{b}", truth[kind].get(f"{b}|{a}"))

res = {}
print('start', flush=True)
# ---------- 1. profiles ----------
t0 = time.time()
prof = {}
for f in sorted(glob.glob(f"{D}/*.fa")):
    prof[os.path.basename(f)[:-3]] = cast.profile(f)
res["profile_seconds_per_genome"] = (time.time() - t0) / len(prof)
res["sites_per_genome_median"] = int(np.median([len(p["key"]) for p in prof.values()]))
A = {n: prof[n + "@labA"] for n in names}

# ---------- 2. CAST vs truth ----------
def _pair(ab):
    a, b = ab
    d_raw, n_sh, _ = cast.distance(A[a], A[b])
    d_f, n_f, masked = cast.distance(A[a], A[b], recomb_filter=True)
    return dict(a=a, b=b, pan=T(a, b), bb=T(a, b, "backbone"), raw=d_raw, filt=d_f,
                shared=n_sh, masked=masked,
                recomb=(a in truth["recomb"]) or (b in truth["recomb"]))
import multiprocessing as mp
with mp.get_context("fork").Pool(4) as pool:
    rows = pool.map(_pair, list(itertools.combinations(names, 2)), chunksize=20)
json.dump(rows, open(f"{OUT}/cast_pairs.json", "w"))

def summ(sel, col):
    t = np.array([r["pan"] for r in sel]); x = np.array([r[col] for r in sel])
    return dict(n=len(sel), exact=float(np.mean(x == t)), within1=float(np.mean(abs(x - t) <= 1)),
                mae=float(np.mean(abs(x - t))), recall=float(x.sum() / max(1, t.sum())),
                max_over=int((x - t).max()), max_under=int((t - x).max()))

close = [r for r in rows if r["pan"] <= 50 and not r["recomb"]]
close_rec = [r for r in rows if r["pan"] <= 50 and r["recomb"]]
mid = [r for r in rows if 50 < r["pan"] <= 2000]
far = [r for r in rows if r["pan"] > 2000]
res["cast_close_clonal_raw"] = summ(close, "raw")
res["cast_close_clonal_filt"] = summ(close, "filt")
res["cast_close_recomb_raw"] = summ(close_rec, "raw")
res["cast_close_recomb_filt"] = summ(close_rec, "filt")
res["cast_mid_raw"] = summ(mid, "raw")
res["cast_far_raw"] = summ(far, "raw")
res["cast_far_shared_frac"] = float(np.mean([r["shared"] for r in far]) / res["sites_per_genome_median"])

print('cast done', flush=True)
# ---------- 3. cross-lab replicates ----------
rep = []
for k in prof:
    if k.endswith("@labB"):
        n = k.split("@")[0]
        d, sh, _ = cast.distance(prof[k], A[n])
        # distances from lab B copy to all other isolates vs lab A copy
        deltas = []
        for o in names:
            if o == n:
                continue
            deltas.append(cast.distance(prof[k], A[o], True)[0] - cast.distance(A[n], A[o], True)[0])
        rep.append(dict(isolate=n, self_dist=d, shared_frac=sh / len(A[n]["key"]),
                        max_abs_delta=int(np.max(np.abs(deltas))),
                        sites_labA=len(A[n]["key"]), sites_labB=len(prof[k]["key"])))
res["cross_lab"] = rep

print('xlab done', flush=True)
# ---------- 4. reference-based with three references ----------
L1set = [n for n in names if n.startswith("OB") or n.startswith("L1_bg")]
refd = {}
for r in ["L1_bg0", "L2_bg0", "L3_bg1"]:
    seq = cast.read_fasta(f"{D}/REF_{r}.fasta")[0]
    al = mappy.Aligner(seq=seq, preset="asm10")
    calls = {n: call(seq, f"{D}/{n}@labA.fa", al) for n in L1set}
    refd[r] = {f"{a}|{b}": pair_dist(calls[a], calls[b])[0] for a, b in itertools.combinations(L1set, 2)}
    refd[r + "_callable_frac"] = float(np.mean([(c > 0).mean() for c in calls.values()]))
json.dump(refd, open(f"{OUT}/ref_pairs.json", "w"))
pairs = list(itertools.combinations(L1set, 2))
rowmap = {f"{r['a']}|{r['b']}": r for r in rows}
rowmap.update({f"{r['b']}|{r['a']}": r for r in rows})
cast_f = {f"{a}|{b}": rowmap[f"{a}|{b}"]["filt"] for a, b in pairs}
cast_r = {f"{a}|{b}": rowmap[f"{a}|{b}"]["raw"] for a, b in pairs}

def clusters(dmap, t, items):
    dsu = cast.DSU(items)
    for a, b in itertools.combinations(items, 2):
        if dmap[f"{a}|{b}"] <= t:
            dsu.union(a, b)
    return {x: dsu.find(x) for x in items}

def ari(c1, c2, items):
    from collections import Counter
    from math import comb
    n = len(items)
    cont = Counter((c1[x], c2[x]) for x in items)
    a = Counter(c1[x] for x in items); b = Counter(c2[x] for x in items)
    s = sum(comb(v, 2) for v in cont.values()); sa = sum(comb(v, 2) for v in a.values()); sb = sum(comb(v, 2) for v in b.values())
    e = sa * sb / comb(n, 2); m = (sa + sb) / 2
    return 1.0 if m == e else (s - e) / (m - e)

truthmap = {f"{a}|{b}": T(a, b) for a, b in pairs}
obpairs = [(a, b) for a, b in pairs if a.startswith("OB") and b.startswith("OB")]
cmp = {}
for lab, dm in [("truth", truthmap), ("CAST_raw", cast_r), ("CAST_filtered", cast_f)] + [(f"ref_{r}", refd[r]) for r in ["L1_bg0", "L2_bg0", "L3_bg1"]]:
    x = np.array([dm[f"{a}|{b}"] for a, b in obpairs]); t = np.array([truthmap[f"{a}|{b}"] for a, b in obpairs])
    entry = dict(outbreak_mae=float(np.mean(abs(x - t))), outbreak_mean_bias=float(np.mean(x - t)),
                 outbreak_recall=float(x.sum() / t.sum()))
    for th in [0, 2, 5, 10]:
        c1 = clusters(dm, th, L1set); c0 = clusters(truthmap, th, L1set)
        entry[f"ARI_vs_truth_t{th}"] = round(ari(c0, c1, L1set), 3)
        entry[f"n_clusters_t{th}"] = len(set(c1.values()))
    cmp[lab] = entry
for r in ["L1_bg0", "L2_bg0", "L3_bg1"]:
    cmp[f"ref_{r}"]["callable_frac"] = refd[r + "_callable_frac"]
res["reference_comparison"] = cmp

print('ref done', flush=True)
# ---------- 5. sketches ----------
sk = {n: cast.site_sketch(A[n], 1000) for n in names}
km = {n: cast.kmer_sketch_fullkmers(f"{D}/{n}@labA.fa", 1000) for n in names}
acc_truth = {}
sk_rows = []
for a, b in itertools.combinations(names, 2):
    s = cast.sketch_compare(sk[a], sk[b])
    ka, kb = km[a], km[b]
    j = len(np.intersect1d(ka, kb)) / len(np.union1d(ka, kb))
    mash = (-1 / 31) * np.log(2 * j / (1 + j)) if j > 0 else 1
    sk_rows.append(dict(a=a, b=b, pan=T(a, b), site_rate=s["rate"], site_snp_est=s["snp_est"],
                        site_jaccard=s["site_jaccard"], sketch_shared=s["shared"], mash=float(mash)))
json.dump(sk_rows, open(f"{OUT}/sketch_pairs.json", "w"))
res["sketch_sites_per_genome"] = int(np.median([len(s["key"]) for s in sk.values()]))
res["sketch_bytes_per_genome"] = res["sketch_sites_per_genome"] * 8 + res["sketch_sites_per_genome"] // 4

# neighbour retrieval: for each outbreak isolate, are all true <=25 SNP neighbours within
# the candidate set {sketch mismatches <= 2}?
rec, cand_sizes = [], []
for a in names:
    if not a.startswith("OB"):
        continue
    truen = {b for b in names if b != a and T(a, b) <= 25}
    cand = {r["b"] if r["a"] == a else r["a"] for r in sk_rows if a in (r["a"], r["b"]) and r["site_snp_est"] <= 2000}
    rec.append(len(truen & cand) / max(1, len(truen))); cand_sizes.append(len(cand))
res["sketch_neighbour_recall_le25"] = float(np.mean(rec))
res["sketch_candidate_set_mean"] = float(np.mean(cand_sizes))

print('sketch done', flush=True)
# ---------- 6. nomenclature order-invariance ----------
thresholds = [0, 2, 5, 10, 25, 50, 100, 250]
dfun = lambda a, b: cast_f[f"{a}|{b}"] if f"{a}|{b}" in cast_f else cast_f[f"{b}|{a}"]
pubtime = {n: i for i, n in enumerate(L1set)}  # nominal publication order
prio = lambda x: (pubtime[x], x)
rnd = random.Random(1)
pn, gn = set(), set()
for _ in range(100):
    order = L1set[:]; rnd.shuffle(order)
    p = cast.priority_names(order, dfun, thresholds, prio)
    pn.add(json.dumps(sorted((k, v) for k, v in p.items())))
    g = cast.greedy_names(order, dfun, thresholds)
    gn.add(json.dumps(sorted((k, v) for k, v in g.items())))
res["nomenclature_distinct_outcomes_over_100_orders"] = {"priority_rule": len(pn), "greedy_incremental": len(gn)}

# names stable under growth: compute names on a growing set, count renames that are not merges
grow_changes = {"renamed_without_merge": 0, "renamed_by_merge": 0}
prev = None
for i in range(5, len(L1set) + 1, 5):
    sub = L1set[:i]
    cur = cast.priority_names(sub, dfun, thresholds, prio)
    if prev:
        for x in prev:
            for ti in range(len(thresholds)):
                if prev[x][ti] != cur[x][ti]:
                    # was it a merge? i.e. old founder's cluster now shares founder with another old cluster
                    olds = {prev[y][ti] for y in prev if cur[y][ti] == cur[x][ti]}
                    grow_changes["renamed_by_merge" if len(olds) > 1 else "renamed_without_merge"] += 1
    prev = cur
res["nomenclature_growth"] = grow_changes
json.dump(res, open(f"{OUT}/results.json", "w"), indent=1)
print(json.dumps(res, indent=1))

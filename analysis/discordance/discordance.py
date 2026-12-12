"""Cross-system discordance on the PHE S. Enteritidis QC set.

Usage: python3 -I discordance.py PHE525_TSV HIERCC_TSV DIST_MASKED DIST_UNMASKED PD_PAIRS GENOMES OUTDIR

Systems and what each reports:
  snapper   SnapperDB SNP address (PHE, full PHE database context): cluster labels.
  hiercc    EnteroBase cgMLST V2 HierCC (full EnteroBase context): cluster labels.
            Counts allele differences, not SNPs.
  ncbi      NCBI Pathogen Detection pairwise SNP distance (delta_positions_unambiguous),
            reported only inside one PDS cluster; pairs in different PDS clusters are far.
  wgmlst    INNUENDO wgMLST allele distance (chewBBACA), alleles not SNPs.
  snippy    Snippy SNP distance on reads, own closed reference (M6 study).
  cast      CAST d, assemblies masked with own reads.
  cast_raw  CAST d, raw NCBI assemblies (no read mask).
Distance systems give two calls: "pair within t" and single-linkage cluster at t
inside this set. Label systems give only the cluster call.
"""
import csv
import itertools
import sys
from collections import Counter, defaultdict
from pathlib import Path

LEVELS = [  # t, SnapperDB index in t250.t100.t50.t25.t10.t5.t0, HierCC column
    (0, 6, "HC0 (indistinguishable)"), (2, None, "HC2"), (5, 5, "HC5"),
    (10, 4, "HC10"), (25, 3, "HC20"), (50, 2, "HC50")]
DIST = ["ncbi", "wgmlst", "snippy", "cast", "cast_raw"]
LABEL = ["snapper", "hiercc"]


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def single_linkage(genomes, dist, t):
    parent = {g: g for g in genomes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b), d in dist.items():
        if d is not None and d <= t and a in parent and b in parent:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    return {g: find(g) for g in genomes}


def pair_set(lab, genomes):
    return {(a, b) for a, b in itertools.combinations(genomes, 2) if lab[a] == lab[b]}


def ari_wallace(la, lb, genomes):
    n = len(genomes)
    P = n * (n - 1) / 2
    ca = Counter(la[g] for g in genomes)
    cb = Counter(lb[g] for g in genomes)
    cab = Counter((la[g], lb[g]) for g in genomes)
    c2 = lambda k: k * (k - 1) / 2
    sa = sum(c2(v) for v in ca.values())
    sb = sum(c2(v) for v in cb.values())
    sab = sum(c2(v) for v in cab.values())
    exp = sa * sb / P
    ari = (sab - exp) / (0.5 * (sa + sb) - exp) if (sa + sb) / 2 != exp else 1.0
    # Wallace A->B: of pairs together in A, fraction together in B (Severiano 2011 adjusted)
    def aw(sx, sy):
        if sx == 0:
            return float("nan")
        w = sab / sx
        wi = sy / P
        return (w - wi) / (1 - wi) if wi < 1 else float("nan")
    return ari, aw(sa, sb), aw(sb, sa)


def main(phe, hier, dm, du, pdp, gfile, out):
    out = Path(out)
    out.mkdir(exist_ok=True)
    genomes = sorted(l.split("\t")[0] for l in open(gfile).read().split("\n") if l)
    run2asm = {}
    snap = {}
    for r in read_tsv(phe):
        run2asm[r["run"]] = r["asm_acc"]
        snap[r["asm_acc"]] = r["snapper"].split(".")
    hc = {}
    for r in read_tsv(hier):
        ds = [k for k in r if k.startswith("Data Source")][0]
        run = r[ds].split(";")[0]
        if run in run2asm:
            hc[run2asm[run]] = r
    dist = defaultdict(dict)
    for name, path, col in (("cast", dm, "cast_d"), ("cast_raw", du, "cast_d"),
                            ("snippy", dm, "snippy_d_T0_own"), ("wgmlst", dm, "allele_d")):
        for r in read_tsv(path):
            v = r[col]
            dist[name][(r["genome_a"], r["genome_b"])] = int(v) if v != "" else None
    for r in read_tsv(pdp):
        dist["ncbi"][(r["genome_a"], r["genome_b"])] = int(r["delta_positions_unambiguous"])
        dist["ncbi_compat"][(r["genome_a"], r["genome_b"])] = int(r["compatible_distance"])
    pd_member = {}
    for l in open(Path(pdp).parent / "g_pd.tsv"):
        f = l.rstrip("\n").split("\t")
        pd_member[f[3]] = f[0]
    common = [g for g in genomes if g in hc and g in snap and g in pd_member]
    print(f"genomes {len(genomes)}; in all systems {len(common)}")
    raw_g = {g for p in dist["cast_raw"] for g in p}
    print(f"genomes with a raw-assembly CAST profile: {len(raw_g & set(common))}")
    pairs = list(itertools.combinations(common, 2))
    # Which pairs have a Snippy distance (QC-pass pairs only)
    known = {s: {p for p in pairs if dist[s].get(p) is not None} for s in DIST}

    def dval(s, p):
        if s == "ncbi":
            if pd_member[p[0]] != pd_member[p[1]]:
                return 10**6
            return dist[s].get(p)
        v = dist[s].get(p, 10**6)  # not listed => more than 250 CAST SNPs apart
        return v

    rows_pair, rows_clu = [], []
    labels = {}
    for t, si, hcol in LEVELS:
        lab = {}
        if si is not None:
            lab["snapper"] = {g: ".".join(snap[g][:si + 1]) for g in common}
        lab["hiercc"] = {g: hc[g][hcol] for g in common}
        for s in DIST:
            d = {p: dval(s, p) for p in pairs}
            lab[s] = single_linkage(common, d, t)
        labels[t] = lab
        names = [s for s in LABEL + DIST if s in lab]
        sets = {s: pair_set(lab[s], common) for s in names}
        for a, b in itertools.combinations(names, 2):
            gs = [g for g in common if g in raw_g] if "cast_raw" in (a, b) else common
            ari, wab, wba = ari_wallace(lab[a], lab[b], gs)
            gset = set(gs)
            sa = {p for p in sets[a] if p[0] in gset and p[1] in gset}
            sb = {p for p in sets[b] if p[0] in gset and p[1] in gset}
            both, ao, bo = len(sa & sb), len(sa - sb), len(sb - sa)
            uni = both + ao + bo
            rows_clu.append(dict(t=t, a=a, b=b, genomes=len(gs), both=both, a_only=ao, b_only=bo,
                                 discord=round((ao + bo) / uni, 4) if uni else 0,
                                 ARI=round(ari, 3), AW_a_to_b=round(wab, 3), AW_b_to_a=round(wba, 3)))
        # pairwise "within t" calls, distance systems only, pairs known to both
        for a, b in itertools.combinations(DIST, 2):
            ps = [p for p in pairs if ("cast_raw" not in (a, b)) or (p[0] in raw_g and p[1] in raw_g)]
            wa = {p for p in ps if dval(a, p) <= t}
            wb = {p for p in ps if dval(b, p) <= t}
            both, ao, bo = len(wa & wb), len(wa - wb), len(wb - wa)
            uni = both + ao + bo
            rows_pair.append(dict(t=t, a=a, b=b, pairs_compared=len(ps), both=both, a_only=ao,
                                  b_only=bo, discord=round((ao + bo) / uni, 4) if uni else 0))
    for name, rows in (("cluster_calls.tsv", rows_clu), ("pair_calls.tsv", rows_pair)):
        with open(out / name, "w") as fh:
            w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    # Per-pair table of every value, for pairs close by any system (any d <= 10 or same t10/HC10)
    with open(out / "pair_values.tsv", "w") as fh:
        cols = ["genome_a", "genome_b", "cast", "cast_raw", "snippy", "ncbi", "ncbi_compat", "wgmlst",
                "snap_t5", "snap_t10", "hc5", "hc10", "pds_same"]
        fh.write("\t".join(cols) + "\n")
        for p in pairs:
            vals = {s: dist[s].get(p) for s in ["cast", "cast_raw", "snippy", "ncbi", "ncbi_compat", "wgmlst"]}
            close = any(v is not None and v <= 10 for v in vals.values()) or \
                labels[10]["snapper"][p[0]] == labels[10]["snapper"][p[1]] or \
                labels[10]["hiercc"][p[0]] == labels[10]["hiercc"][p[1]]
            if not close:
                continue
            row = [p[0], p[1]] + ["" if vals[s] is None else str(vals[s]) for s in cols[2:8]]
            row += [str(int(labels[5]["snapper"][p[0]] == labels[5]["snapper"][p[1]])),
                    str(int(labels[10]["snapper"][p[0]] == labels[10]["snapper"][p[1]])),
                    str(int(labels[5]["hiercc"][p[0]] == labels[5]["hiercc"][p[1]])),
                    str(int(labels[10]["hiercc"][p[0]] == labels[10]["hiercc"][p[1]])),
                    str(int(pd_member[p[0]] == pd_member[p[1]]))]
            fh.write("\t".join(row) + "\n")
    with open(out / "labels.tsv", "w") as fh:
        fh.write("genome\tt\t" + "\t".join(LABEL + DIST) + "\n")
        for t in labels:
            for g in common:
                fh.write(f"{g}\t{t}\t" + "\t".join(labels[t].get(s, {}).get(g, "") for s in LABEL + DIST) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:8])

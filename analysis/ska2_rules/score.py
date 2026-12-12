"""Score cluster rules fed by several SNP distances against reference typings.

Usage: python3 -I score.py PHE_TSV DIST_AGREE_TSV OUT_TSV NAME=RULES_TSV=PAIRS_TSV ...

PHE_TSV: asm_acc, run, sample_date, SnapperDB address (t250..t0).
DIST_AGREE_TSV: analysis/phe_replay/results/masked/dist_agree.tsv (Snippy SNP
distance and wgMLST allele distance per pair); single-linkage clusters at each
level are built from it. A pair that is not listed counts as far apart.
Each NAME=RULES_TSV=PAIRS_TSV: rules.py output and the a, b, d table it used.
OUT_TSV: one row per distance, rule and level t (25, 10, 5, 2, 0): clusters,
largest, widest (largest own d inside one cluster), pairs within t by own d
that the rule splits, pairs within t by Snippy that the rule splits, and
adjusted Rand index (ARI) against SnapperDB (t25, t10, t5, t0), wgMLST and
Snippy single linkage. Standard library only.
"""
import sys
from collections import defaultdict
from itertools import combinations
from math import comb

SNAP = [250, 100, 50, 25, 10, 5, 0]
LEVELS = [25, 10, 5, 2, 0]


def ari(labels_a, labels_b, accs):
    n = len(accs)
    pa = pb = both = 0
    for x, y in combinations(accs, 2):
        sa, sb = labels_a[x] == labels_a[y], labels_b[x] == labels_b[y]
        pa += sa; pb += sb; both += sa and sb
    tot = comb(n, 2)
    exp = pa * pb / tot
    mx = (pa + pb) / 2
    return round((both - exp) / (mx - exp), 4) if mx != exp else 1.0


def single_linkage(accs, dist, t):
    root = {a: a for a in accs}

    def find(x):
        while root[x] != x:
            root[x] = root[root[x]]
            x = root[x]
        return x
    for (a, b), d in dist.items():
        if d is not None and d <= t:
            ra, rb = find(a), find(b)
            if ra != rb:
                root[max(ra, rb)] = min(ra, rb)
    return {a: find(a) for a in accs}


def read_pairs(path, col_a=0, col_b=1, col_d=2):
    out = {}
    for line in open(path).read().splitlines()[1:]:
        f = line.split("\t")
        if f[col_d] not in ("", "NA"):
            out[tuple(sorted((f[col_a], f[col_b])))] = int(float(f[col_d]))
    return out


def main(phe, agree, out_path, *methods):
    snap = {}
    for line in open(phe).read().splitlines()[1:]:
        f = line.split("\t")
        addr = f[3].split(".")
        snap[f[0]] = {t: ".".join(addr[: i + 1]) for i, t in enumerate(SNAP)}
    snippy = read_pairs(agree, 0, 1, 3)
    allele = read_pairs(agree, 0, 1, 4)
    rows = []
    for spec in methods:
        name, rules_path, pairs_path = spec.split("=")
        own = read_pairs(pairs_path)
        lab = defaultdict(dict)
        for line in open(rules_path).read().splitlines()[1:]:
            a, t, le, ne, me = line.split("\t")
            lab[int(t)][a] = {"leader": le, "nearest": ne, "merged": me}
        accs = sorted(a for a in lab[0] if a in snap)
        for t in LEVELS:
            refs = {"wgmlst": single_linkage(accs, allele, t), "snippy": single_linkage(accs, snippy, t)}
            if t in SNAP:
                refs["snapperdb"] = {a: snap[a][t] for a in accs}
            for rule in ("leader", "nearest", "merged"):
                c = {a: lab[t][a][rule] for a in accs}
                mem = defaultdict(list)
                for a in accs:
                    mem[c[a]].append(a)
                width = max((own.get(tuple(sorted(p)), 10**9) for g in mem.values()
                             for p in combinations(g, 2)), default=0)
                own_split = sum(1 for p, d in own.items() if d <= t and p[0] in c and p[1] in c
                                and c[p[0]] != c[p[1]])
                sn_split = sum(1 for p, d in snippy.items() if d <= t and p[0] in c and p[1] in c
                               and c[p[0]] != c[p[1]])
                rows.append((name, rule, t, len(mem), max(map(len, mem.values())),
                             ">250" if width == 10**9 else width, own_split, sn_split,
                             ari(c, refs["snapperdb"], accs) if "snapperdb" in refs else "",
                             ari(c, refs["wgmlst"], accs), ari(c, refs["snippy"], accs)))
    with open(out_path, "w") as fh:
        fh.write("distance\trule\tt\tclusters\tlargest\twidest_own_d\twithin_t_own_split\t"
                 "within_t_snippy_split\tari_snapperdb\tari_wgmlst\tari_snippy\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

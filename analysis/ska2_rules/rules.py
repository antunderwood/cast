"""Apply the three CAST cluster rules to any pairwise SNP distance table.

Usage: python3 -I rules.py ORDER_TSV PAIRS_TSV OUT_TSV

ORDER_TSV: accession and site count (sites or split k-mers in that genome's
own profile), one genome per line, in naming order (SPEC 7.3 step 1).
PAIRS_TSV: header line, then a, b, d, n (d = SNP distance used to assign
clusters; n = shared sites before any filter). A pair that is not listed
counts as further than 250 SNPs apart.
OUT_TSV: accession, t, leader, nearest, merged, for t in the CAST ladder.

Rules (as in cast name build and analysis/phe_replay/compare.py):
  leader:  SPEC 7.3. At each level from 250 down, among the founders inside
           the genome's cluster at the next coarser level, take the earliest
           with d <= t and n >= 0.90 of the smaller site count; if none, the
           genome founds a cluster at t and at every finer level.
  nearest: HierCC-style. Among all earlier genomes within t (same 90% rule),
           take the one with the smallest d (ties to the earliest) and join
           its cluster; if none, found a cluster. Clusters never merge.
  merged:  single linkage over every pair within t that passes the 90% rule
           (the merged view at the end of the replay); group = earliest genome.
The structural gates of SPEC 7.2 are taken as passed. Standard library only.
"""
import sys

LEVELS = [250, 100, 50, 25, 10, 5, 2, 0]


def main(order_path, pairs_path, out_path):
    order, size = [], {}
    for line in open(order_path).read().splitlines():
        a, s = line.split("\t")[:2]
        order.append(a)
        size[a] = int(s)
    pos = {a: i for i, a in enumerate(order)}
    dist = {}
    for line in open(pairs_path).read().splitlines()[1:]:
        a, b, d, n = line.split("\t")[:4]
        if a in pos and b in pos and d != "NA":
            dist[frozenset((a, b))] = (int(d), int(n))

    def within(a, b, t):
        v = dist.get(frozenset((a, b)))
        return v is not None and v[0] <= t and v[1] >= 0.9 * min(size[a], size[b])

    def d(a, b):
        return dist[frozenset((a, b))][0]

    leader = {}   # (t, genome) -> founder
    founders = {t: [] for t in LEVELS}
    nearest = {}
    for g in order:
        parent = None
        founded = False
        for i, t in enumerate(LEVELS):
            if founded:
                leader[(t, g)] = g
                founders[t].append(g)
                continue
            cands = [f for f in founders[t] if i == 0 or leader[(LEVELS[i - 1], f)] == parent]
            hit = next((f for f in cands if within(g, f, t)), None)
            if hit is None:
                founded = True
                leader[(t, g)] = g
                founders[t].append(g)
            else:
                leader[(t, g)] = hit
                parent = hit
            if not founded:
                parent = leader[(t, g)]
        for t in LEVELS:
            earlier = [e for e in order[: pos[g]] if within(g, e, t)]
            if earlier:
                e = min(earlier, key=lambda x: (d(g, x), pos[x]))
                nearest[(t, g)] = nearest[(t, e)]
            else:
                nearest[(t, g)] = g
    merged = {}
    for t in LEVELS:
        root = {a: a for a in order}

        def find(x):
            while root[x] != x:
                root[x] = root[root[x]]
                x = root[x]
            return x
        for key, (dd, _n) in dist.items():
            a, b = sorted(key, key=pos.get)
            if within(a, b, t):
                ra, rb = find(a), find(b)
                if ra != rb:
                    lo, hi = sorted((ra, rb), key=pos.get)
                    root[hi] = lo
        for a in order:
            merged[(t, a)] = find(a)
    with open(out_path, "w") as fh:
        fh.write("accession\tt\tleader\tnearest\tmerged\n")
        for a in order:
            for t in LEVELS:
                fh.write(f"{a}\t{t}\t{leader[(t, a)]}\t{nearest[(t, a)]}\t{merged[(t, a)]}\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])

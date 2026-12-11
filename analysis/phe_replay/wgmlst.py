"""wgMLST allele distances and single-linkage clusters from a chewBBACA run.

Usage: python3 -I wgmlst.py RESULTS_ALLELES_TSV OUT_PAIRS_TSV OUT_ADDRESS_TSV

RESULTS_ALLELES_TSV: chewBBACA AlleleCall results_alleles.tsv. A locus counts
for a genome only when it has an allele: a number, or INF-<id> (a new allele;
the id may carry the "*" of a local allele and is kept as it is). LNF, PLOT3,
PLOT5, LOTSC, NIPH, NIPHEM, ALM, ASM and PAMA count as missing. The allele
distance of two genomes is the number of loci, among the loci that both have,
with two different alleles (missing loci are left out, as in chewBBACA and
EnteroBase). It counts alleles, not SNPs.
OUT_PAIRS_TSV: genome_a, genome_b, allele_d, shared_loci, for every pair.
OUT_ADDRESS_TSV: asm_acc and one single-linkage cluster per threshold
250, 100, 50, 25, 10, 5, 2, 0 (cluster = smallest accession in it), with a
header "#levels" line. Needs numpy.
"""
import sys

import numpy as np

LEVELS = [250, 100, 50, 25, 10, 5, 2, 0]


def main(path, out_pairs, out_addr):
    lines = open(path).read().splitlines()
    loci = lines[0].split("\t")[1:]
    names, rows, codes = [], [], {}
    for line in lines[1:]:
        f = line.split("\t")
        names.append(f[0])
        r = []
        for v in f[1:]:
            if v.isdigit() or v.startswith("*"):
                key = v
            elif v.startswith("INF-"):
                key = v[4:]
            else:
                r.append(0)
                continue
            r.append(codes.setdefault(key, len(codes) + 1))
        rows.append(r)
    order = sorted(range(len(names)), key=lambda i: names[i])
    names = [names[i] for i in order]
    a = np.array([rows[i] for i in order], dtype=np.int64)
    # codes are per allele string over all loci; equal strings at one locus mean one allele.
    n = len(names)
    present = a > 0
    dist = np.zeros((n, n), dtype=np.int64)
    shared = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        both = present[i] & present
        diff = both & (a[i] != a)
        dist[i] = diff.sum(axis=1)
        shared[i] = both.sum(axis=1)
    with open(out_pairs, "w") as fh:
        fh.write("genome_a\tgenome_b\tallele_d\tshared_loci\n")
        for i in range(n):
            for j in range(i + 1, n):
                fh.write(f"{names[i]}\t{names[j]}\t{dist[i, j]}\t{shared[i, j]}\n")
    cols = []
    for t in LEVELS:
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ii, jj = np.nonzero(np.triu(dist <= t, 1))
        for i, j in zip(ii, jj):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
        cols.append([names[find(i)] for i in range(n)])
    with open(out_addr, "w") as fh:
        fh.write("#levels\t" + ",".join(map(str, LEVELS)) + "\n")
        fh.write("asm_acc\t" + "\t".join(f"t{t}" for t in LEVELS) + "\n")
        for i in range(n):
            fh.write(names[i] + "\t" + "\t".join(c[i] for c in cols) + "\n")
    print(f"genomes {n}, loci {len(loci)}, loci called per genome median "
          f"{int(np.median(present.sum(axis=1)))}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

"""Pairwise distance agreement: CAST d, a reference-based SNP distance and the
wgMLST allele distance, for pairs within 250 SNPs by CAST d.

Usage: python3 -I dist_agree.py WORK_DIR WG_PAIRS_TSV SNIPPY_PAIRS_TSV OUT_TSV

CAST d: d_filtered from the within_t lists of the t250 level of the records.
Reference-based SNP distance: d_T0_own of the M6 study (Snippy on reads, own
closed reference; analysis/explore/results/arms/enteritidis_sent14b/pairs.tsv),
QC-pass pairs only; empty where the pair is not in that table. Allele
distance: wgmlst.py output. Prints, per threshold 2, 5, 10 and 25, how often
the three measures agree on "within t". Python standard library only.
"""
import json
import sys
from pathlib import Path


def main(work, wg, snippy, out):
    work = Path(work)
    run = {l.split("\t")[0]: l.split("\t")[1] for l in open(work / "phe.tsv").read().splitlines()[1:]}
    cast = {}
    for p in sorted((work / "inc").glob("*.records.jsonl")):
        for line in open(p):
            r = json.loads(line)
            for w in r["levels"][0]["within_t"]:
                cast[tuple(sorted((r["accession"], w["accession"])))] = w["d_filtered"]
    allele = {}
    for line in open(wg).read().splitlines()[1:]:
        a, b, d, s = line.split("\t")
        allele[(a, b)] = (int(d), int(s))
    ref = {}
    lines = open(snippy).read().splitlines()
    h = {k: i for i, k in enumerate(lines[0].split("\t"))}
    for line in lines[1:]:
        f = line.split("\t")
        if f[h["qc_pass"]] == "True":
            ref[frozenset((f[h["a"]], f[h["b"]]))] = int(f[h["d_T0_own"]])
    rows = []
    for (a, b), d in sorted(cast.items()):
        ad, s = allele.get((a, b), (None, None))
        rd = ref.get(frozenset((run[a], run[b])))
        rows.append((a, b, d, "" if rd is None else rd, "" if ad is None else ad, "" if s is None else s))
    with open(out, "w") as fh:
        fh.write("genome_a\tgenome_b\tcast_d\tsnippy_d_T0_own\tallele_d\tshared_loci\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"pairs within 250 by CAST d: {len(rows)}; with a Snippy d: {sum(r[3] != '' for r in rows)}")
    for t in (2, 5, 10, 25):
        for name, k in (("Snippy", 3), ("allele", 4)):
            sub = [r for r in rows if r[k] != ""]
            both = sum(r[2] <= t and r[k] <= t for r in sub)
            only_c = sum(r[2] <= t and r[k] > t for r in sub)
            only_o = sum(r[2] > t and r[k] <= t for r in sub)
            print(f"t{t} CAST vs {name}: both within {both}, CAST only {only_c}, {name} only {only_o}")


if __name__ == "__main__":
    main(*sys.argv[1:5])

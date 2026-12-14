"""Select UKHSA S. Enteritidis genomes for the returning-outbreak replay.

Usage: python3 -I uk_select.py PD_METADATA_TSV PD_CLUSTER_LIST_TSV OUT_TSV

Source: NCBI Pathogen Detection (PDG000000002.4332), BioProject PRJNA248792
(UKHSA, formerly PHE), serovar Enteritidis, collection date YYYY-MM from 2015 to
2025, with a GCA assembly. Every UKHSA BioSample gives the month only.
A recurring cluster is an NCBI SNP cluster (PDS) with at least 3 such UKHSA
genomes and a gap of at least 12 months between two consecutive case months.
random.Random(20261211) draws 40 recurring clusters. From each, the 3 cases
before the largest gap and the 3 after it (nearest the gap; ties by
accession). Background: 60 further genomes drawn from the other UKHSA
Enteritidis genomes (any or no PDS), with the same seed. OUT_TSV: asm_acc, run,
target_acc, month, pds, role (before, after or background), cluster_gap_months.
Python standard library only.
"""
import random
import sys
from collections import defaultdict

N_CLUSTERS, PER_SIDE, N_BACKGROUND, MIN_GAP = 40, 3, 60, 12


def mi(m):
    return int(m[:4]) * 12 + int(m[5:7])


def main(md, clusters, out):
    pds = {}
    for line in open(clusters):
        f = line.rstrip("\n").split("\t")
        pds[f[1]] = f[0]
    h, uk = None, []
    for line in open(md):
        f = line.rstrip("\n").split("\t")
        if h is None:
            h = {k: i for i, k in enumerate(f)}
            continue
        if f[h["bioproject_acc"]] != "PRJNA248792" or "nteritidis" not in f[h["serovar"]]:
            continue
        d = f[h["collection_date"]]
        if len(d) != 7 or not ("2015" <= d[:4] <= "2025") or f[h["asm_acc"]] in ("", "NULL"):
            continue
        if f[h["Run"]] in ("", "NULL"):
            continue
        t = f[h["target_acc"]]
        uk.append((f[h["asm_acc"]], f[h["Run"]].split(",")[0], t, d, pds.get(t, "")))
    uk.sort()
    by = defaultdict(list)
    for x in uk:
        if x[4]:
            by[x[4]].append(x)
    rec = []
    for c in sorted(by):
        m = sorted(by[c], key=lambda x: (mi(x[3]), x[0]))
        if len(m) < 3:
            continue
        gaps = [(mi(b[3]) - mi(a[3]), i) for i, (a, b) in enumerate(zip(m, m[1:]))]
        g, i = max(gaps, key=lambda z: (z[0], -z[1]))
        if g >= MIN_GAP:
            rec.append((c, m, g, i))
    rng = random.Random(20261211)
    pick = rng.sample(rec, N_CLUSTERS)
    rows, used = [], set()
    for c, m, g, i in sorted(pick):
        for x in m[: i + 1][-PER_SIDE:]:
            rows.append(x + ("before", g)); used.add(x[0])
        for x in m[i + 1:][:PER_SIDE]:
            rows.append(x + ("after", g)); used.add(x[0])
    chosen = {c for c, *_ in pick}
    rest = [x for x in uk if x[4] not in chosen and x[0] not in used]
    for x in rng.sample(rest, N_BACKGROUND):
        rows.append(x + ("background", ""))
    with open(out, "w") as fh:
        fh.write("asm_acc\trun\ttarget_acc\tmonth\tpds\trole\tcluster_gap_months\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"recurring clusters {len(rec)}; drawn {len(pick)}; genomes {len(rows)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

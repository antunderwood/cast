"""Choose the 160 S. Enteritidis assemblies for the CAST part of the
stable-label study (README.md, section 5.2).

Usage: python3 select_genomes.py CLUSTER_LIST_TSV OUT_TSV

CLUSTER_LIST_TSV is the NCBI Pathogen Detection SNP cluster list used on
2026-12-09:
https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/PDG000000002.4331/Clusters/PDG000000002.4331.reference_target.cluster_list.tsv
Genomes come from the issue 52 set (../m3_dominant_clone/accessions.tsv, SISTR
Enteritidis, PASS or WARNING): every member of three NCBI SNP clusters of 33 to
49 genomes, plus 35 more drawn at random (seed 20261209). Standard library only.
"""
import csv
import random
import sys
from collections import defaultdict
from pathlib import Path

CLUSTERS = ["PDS000254120.62", "PDS000042435.335", "PDS000077444.184"]


def main():
    here = Path(__file__).resolve().parent
    acc = list(csv.DictReader(open(here.parent / "m3_dominant_clone" / "accessions.tsv"), delimiter="\t"))
    ok = {r["biosample_acc"]: r for r in acc if r["sistr_serovar"] == "Enteritidis" and r["sistr_qc"] in ("PASS", "WARNING")}
    csv.field_size_limit(1 << 30)
    pds, inpds = defaultdict(list), {}
    for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
        if r["biosample_acc"] in ok:
            a = ok[r["biosample_acc"]]["asm_acc"]
            pds[r["PDS_acc"]].append(a)
            inpds[a] = r["PDS_acc"]
    chosen = [(a, p) for p in CLUSTERS for a in sorted(pds[p])]
    taken = {a for a, _ in chosen}
    rest = sorted(r["asm_acc"] for r in ok.values() if r["asm_acc"] not in taken)
    for a in random.Random(20261209).sample(rest, 35):
        chosen.append((a, inpds.get(a, "none")))
    with open(sys.argv[2], "w") as fh:
        fh.write("asm_acc\tpds\n")
        for a, p in chosen:
            fh.write(f"{a}\t{p}\n")
    print(len(chosen), "genomes")


if __name__ == "__main__":
    main()

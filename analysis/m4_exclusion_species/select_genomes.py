"""Draw the genomes of one species for the exclusion study (#61, #69).

Usage: python3 -I select_genomes.py SPECIES METADATA.tsv CLUSTERS.tsv OUT.tsv [EXCLUDE.tsv]

Held-out draw (validation, GEOMETRY.md): with EXCLUDE.tsv (an earlier OUT.tsv),
the seed is SEED + 1, and the genomes and PDS clusters of EXCLUDE.tsv are not
drawn again (a cluster is left out with all its members).

Rule (Ant, 2026-12-11: NCBI Pathogen Detection SNP clusters plus background):
1. Keep metadata rows with a GCA assembly whose species matches SPECIES
   (see MATCH). One row per assembly.
2. Clusters: the PDS clusters with at least MIN_SIZE kept assemblies. Draw
   N_CLUSTERS of them, sorted by PDS accession, with random.Random(SEED).
   From each, draw up to PER_CLUSTER assemblies (sorted by accession).
3. Background: draw N_BACKGROUND assemblies from the kept assemblies that are
   not in a drawn cluster.
Writes OUT.tsv: asm_acc, pds_acc (or "-"), role (cluster or background),
sorted by asm_acc.
"""
import csv
import random
import sys

SEED = 20261211
MIN_SIZE = 5
N_CLUSTERS = 12
PER_CLUSTER = 8
N_BACKGROUND = 54

MATCH = {
    "tb": lambda r: r["scientific_name"].startswith("Mycobacterium tuberculosis")
    and "variant" not in r["scientific_name"] and "bovis" not in r["scientific_name"],
    "kleb": lambda r: r["scientific_name"].startswith("Klebsiella pneumoniae"),
    "saur": lambda r: r["scientific_name"].startswith("Staphylococcus aureus"),
    "campy": lambda r: r["scientific_name"].startswith("Campylobacter jejuni"),
    "salm": lambda r: "serotype=Enteritidis" in r["computed_types"],
    "list": lambda r: r["scientific_name"].startswith("Listeria monocytogenes"),
    "pneu": lambda r: r["scientific_name"].startswith("Streptococcus pneumoniae"),
}


def main(sp, meta, clusters, out, exclude=None):
    seed, old_asm, old_pds = SEED, set(), set()
    if exclude:
        seed = SEED + 1
        for r in csv.DictReader(open(exclude), delimiter="\t"):
            old_asm.add(r["asm_acc"])
            if r["pds_acc"] != "-":
                old_pds.add(r["pds_acc"])
    keep = set()
    for r in csv.DictReader(open(meta), delimiter="\t"):
        if r["asm_acc"].startswith("GCA_") and MATCH[sp](r):
            keep.add(r["asm_acc"])
    members = {}
    for r in csv.DictReader(open(clusters), delimiter="\t"):
        a = r["gencoll_acc"]
        if a in keep:
            members.setdefault(r["PDS_acc"], set()).add(a)
    for p in old_pds:
        keep -= members.pop(p, set())
    keep -= old_asm
    for p in list(members):
        members[p] &= keep
    big = sorted(p for p, m in members.items() if len(m) >= MIN_SIZE)
    rng = random.Random(seed)
    chosen = rng.sample(big, N_CLUSTERS)
    rows = []
    used = set()
    for p in sorted(chosen):
        m = sorted(members[p])
        for a in rng.sample(m, min(PER_CLUSTER, len(m))):
            rows.append((a, p, "cluster"))
        used |= set(m)
    pool = sorted(keep - used)
    for a in rng.sample(pool, N_BACKGROUND):
        rows.append((a, "-", "background"))
    with open(out, "w") as w:
        w.write("asm_acc\tpds_acc\trole\n")
        for r in sorted(rows):
            w.write("\t".join(r) + "\n")
    print(f"{sp}: kept {len(keep)}, clusters >= {MIN_SIZE}: {len(big)}, "
          f"drawn {len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])

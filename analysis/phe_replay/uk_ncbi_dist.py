"""Pairwise SNP distances from NCBI Pathogen Detection cluster VCFs.

Usage: python3 -I uk_ncbi_dist.py UK_TSV CACHE_DIR OUT_TSV

For each SNP cluster (PDS) of UK_TSV (uk_select.py output), downloads
SNP_trees/<PDS>.tar.gz of PDG000000002.4332 into CACHE_DIR (once) and reads
<PDS>.variation.vcf.gz. The distance of two selected genomes (by target_acc) is
the number of VCF positions where both have a called genotype with FT PASS and
the two genotypes differ. This is NCBI's reference-based SNP distance inside
the cluster; it is independent of CAST. OUT_TSV: pds, genome_a, genome_b
(asm_acc), ncbi_snp_d. Python standard library only.
"""
import gzip
import sys
import tarfile
import urllib.request
from collections import defaultdict
from itertools import combinations
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/PDG000000002.4332/SNP_trees/"
LATEST = "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/latest_snps/SNP_trees/"


def fetch(pds, cache):
    p = cache / f"{pds}.tar.gz"
    if not p.exists():
        for base in (BASE, LATEST):
            try:
                with urllib.request.urlopen(base + p.name, timeout=300) as r:
                    p.write_bytes(r.read())
                break
            except Exception:
                continue
    return p


def main(uk, cache, out):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    rows = [l.split("\t") for l in open(uk).read().splitlines()[1:]]
    by = defaultdict(dict)
    for r in rows:
        if r[5] in ("before", "after"):
            by[r[4]][r[2]] = r[0]
    res = []
    for pds in sorted(by):
        want = by[pds]
        tar = tarfile.open(fetch(pds, cache))
        name = next(n for n in tar.getnames() if n.endswith(".variation.vcf.gz"))
        fh = gzip.open(tar.extractfile(name), "rt")
        cols, gts = None, defaultdict(list)
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if cols is None:
                cols = {s: i for i, s in enumerate(f) if s in want}
                fmt_i = None
                continue
            fmt = f[8].split(":")
            gi, fi = fmt.index("GT"), fmt.index("FT") if "FT" in fmt else None
            for s, i in cols.items():
                v = f[i].split(":")
                ok = v[gi] not in (".", "") and (fi is None or v[fi] == "PASS")
                gts[s].append(v[gi] if ok else None)
        missing = sorted(set(want) - set(cols))
        if missing:
            print(f"{pds}: not in VCF: {missing}", file=sys.stderr)
        for a, b in combinations(sorted(cols), 2):
            d = sum(1 for x, y in zip(gts[a], gts[b]) if x is not None and y is not None and x != y)
            res.append((pds, want[a], want[b], d))
    with open(out, "w") as fh:
        fh.write("pds\tgenome_a\tgenome_b\tncbi_snp_d\n")
        for r in res:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"clusters {len(by)}, pairs {len(res)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

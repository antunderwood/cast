"""Re-pick reference tiers from saved Mash distances with species-wide bands.

Bands (Mash distance to T0), target in brackets:
  T1_near [0.0002, 0.003] (0.001)   T2_mid [0.004, 0.012] (0.008)   T3_far [0.015, 0.05] (0.025)
Pick the genome nearest the target; an empty band gives NONE (that set has one tier fewer).
Usage: python 02_repick_bands.py REFDIR
"""
import csv, sys
from pathlib import Path

BANDS = {"T1_near": (0.0002, 0.003, 0.001), "T2_mid": (0.004, 0.012, 0.008), "T3_far": (0.015, 0.05, 0.025)}
d = Path(sys.argv[1])
old = list(csv.DictReader(open(d / "references.tsv"), delimiter="\t"))
rows = []
for r in old:
    if r["tier"] != "T0_own":
        continue
    rows.append(r)
    dist = {a: float(v) for a, v in (l.rstrip("\n").split("\t") for l in open(d / f"{r['set']}.mash.tsv"))}
    for tier, (lo, hi, t) in BANDS.items():
        c = sorted((abs(v - t), a) for a, v in dist.items() if lo <= v <= hi)
        acc = c[0][1] if c else "NONE"
        rows.append({**r, "tier": tier, "accession": acc, "mash_to_T0": dist.get(acc, "nan")})
with open(d / "references.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(old[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(r["set"], r["tier"], r["accession"], r["mash_to_T0"])

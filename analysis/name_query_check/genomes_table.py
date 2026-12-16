"""One row per genome of a replay: hash, mask counts and flags (issue #93).

Usage: python3 -I genomes_table.py WORK_DIR MASK_DIR OUT_TSV

WORK_DIR is a folder of run_set.sh (hashes.tsv, sites.tsv, snapshots/,
inc/<month>.records.jsonl). MASK_DIR holds <accession>.mask.tsv of `cast mask`.
Writes accession, profile_hash, sites, bases, positions_tested,
tested_fraction, mixed_positions, mixed_per_mb and the record's flags.
Python standard library only.
"""

import json
import sys
from pathlib import Path


def main(work, masks, out):
    work, masks = Path(work), Path(masks)
    hashes = dict(l.split("\t")[:2] for l in (work / "hashes.tsv").read_text().splitlines())
    sites = dict(l.split("\t")[:2] for l in (work / "sites.tsv").read_text().splitlines())
    flags = {}
    for m in (work / "snapshots/months.txt").read_text().split():
        for line in open(work / "inc" / f"{m}.records.jsonl"):
            v = json.loads(line)
            flags[v["accession"]] = ",".join(v.get("flags", [])) or "-"
    with open(out, "w") as o:
        o.write("accession\tprofile_hash\tsites\tbases\tpositions_tested\t"
                "tested_fraction\tmixed_positions\tmixed_per_mb\tflags\n")
        for a in sorted(hashes):
            head, row = (masks / f"{a}.mask.tsv").read_text().splitlines()[-2:]
            f = dict(zip(head.split("\t"), row.split("\t")))
            tested = int(f["positions_tested"])
            bases = int(f["bases"])
            o.write("\t".join([
                a, hashes[a], sites[hashes[a]], f["bases"], f["positions_tested"],
                f"{tested / bases:.4f}", f["mixed_positions"], f["mixed_per_mb"],
                flags.get(a, "-"),
            ]) + "\n")
    print(f"{len(hashes)} genomes -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

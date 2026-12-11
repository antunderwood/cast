"""Choose the 400 Enteritidis genomes for issue 55.

Usage: python3 -I select_genomes.py ACCESSIONS_TSV OUT_TSV

ACCESSIONS_TSV is analysis/m3_dominant_clone/accessions.tsv (issue 52): asm_acc,
biosample_acc, length_bp, contigs, query (0/1), sistr_serovar, sistr_qc.

Rule (Ant, 2026-12-10):
  1. Keep the rows with sistr_serovar Enteritidis and sistr_qc PASS or WARNING,
     as issue 52 did (2,963 rows).
  2. Take every kept row with query 1. These are the issue 52 query genomes
     that passed SISTR (98 of 100; their profiles exist already).
  3. Draw the rest, up to 400 in all, from the other kept rows (sorted by
     accession) with random.Random(20261210).sample.
Python standard library only, so the draw is the same on every machine.

Writes OUT_TSV (asm_acc, biosample_acc, length_bp, contigs, issue52_query)
sorted by accession, and prints the counts.
"""

import csv
import random
import sys
from pathlib import Path

N_GENOMES = 400
SEED = 20261210


def main():
    table, out = sys.argv[1], Path(sys.argv[2])
    with open(table, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    kept = [r for r in rows
            if r["sistr_serovar"] == "Enteritidis" and r["sistr_qc"] in ("PASS", "WARNING")]
    queries = sorted((r for r in kept if r["query"] == "1"), key=lambda r: r["asm_acc"])
    rest = sorted((r for r in kept if r["query"] != "1"), key=lambda r: r["asm_acc"])
    drawn = random.Random(SEED).sample(rest, N_GENOMES - len(queries))
    chosen = sorted(queries + drawn, key=lambda r: r["asm_acc"])
    tmp = out.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        fh.write("asm_acc\tbiosample_acc\tlength_bp\tcontigs\tissue52_query\n")
        for r in chosen:
            fh.write(f"{r['asm_acc']}\t{r['biosample_acc']}\t{r['length_bp']}\t{r['contigs']}\t{r['query']}\n")
    tmp.replace(out)
    print(f"rows {len(rows)}, kept {len(kept)}, issue 52 queries kept {len(queries)}, "
          f"drawn {len(drawn)} of {len(rest)}, chosen {len(chosen)}")


if __name__ == "__main__":
    main()

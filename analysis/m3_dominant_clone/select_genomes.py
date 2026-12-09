"""Choose the Enteritidis genomes and the query genomes for issue 52.

Usage: python3 select_genomes.py METADATA_TSV OUT_DIR

METADATA_TSV is the NCBI Pathogen Detection Salmonella metadata table, for
example the file the run in README.md used,
https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/PDG000000002.4330/Metadata/PDG000000002.4330.metadata.tsv

A row is eligible if all of these hold:
  - computed_types holds serotype=Enteritidis (NCBI's own call; checked again
    with SISTR later);
  - asm_acc is a GenBank assembly accession (GCA_...);
  - asm_stats_length_bp is 4.4 to 5.2 Mb (S. Enteritidis P125109 is 4.69 Mb);
  - asm_stats_n_contig is 1 to 300 (drops very fragmented assemblies).
Each assembly accession is used once. From the eligible rows, 3,000 are drawn
at random with seed 20261208, then 100 of those 3,000 are drawn as queries with
the same generator. Python standard library only, so the draw is the same on
every machine with the same table.

Writes OUT_DIR/genomes.tsv (asm_acc, biosample_acc, length, contigs, query 0/1)
and prints the counts.
"""

import csv
import random
import sys
from pathlib import Path

N_GENOMES = 3000
N_QUERIES = 100
SEED = 20261208


def main():
    table, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    csv.field_size_limit(1 << 30)
    rows, seen, total, serovar = [], set(), 0, 0
    with open(table, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            total += 1
            if "serotype=Enteritidis" not in r["computed_types"]:
                continue
            serovar += 1
            acc = r["asm_acc"]
            if not acc.startswith("GCA_") or acc in seen:
                continue
            try:
                length = int(r["asm_stats_length_bp"])
                contigs = int(r["asm_stats_n_contig"])
            except ValueError:
                continue
            if not (4_400_000 <= length <= 5_200_000 and 1 <= contigs <= 300):
                continue
            seen.add(acc)
            rows.append((acc, r["biosample_acc"], length, contigs))
    rows.sort()
    rng = random.Random(SEED)
    chosen = sorted(rng.sample(rows, N_GENOMES))
    queries = set(a for a, *_ in rng.sample(chosen, N_QUERIES))
    tmp = out / "genomes.tsv.tmp"
    with open(tmp, "w") as fh:
        fh.write("asm_acc\tbiosample_acc\tlength_bp\tcontigs\tquery\n")
        for acc, bs, length, contigs in chosen:
            fh.write(f"{acc}\t{bs}\t{length}\t{contigs}\t{int(acc in queries)}\n")
    tmp.replace(out / "genomes.tsv")
    print(f"rows {total}, serotype=Enteritidis {serovar}, eligible {len(rows)}, "
          f"chosen {len(chosen)}, queries {len(queries)}")


if __name__ == "__main__":
    main()

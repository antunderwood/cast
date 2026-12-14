"""Turn an EnteroBase HierCC export into a reference address for compare.py.

Usage: python3 -I hiercc_address.py EXPORT_TSV ACCESSIONS_TSV OUT_TSV

EXPORT_TSV: EnteroBase Salmonella "Search Strains" export with cgMLST V2 +
HierCC V1 (columns "Data Source(Accession No.;...)" and HC0 ... HC2850).
ACCESSIONS_TSV: sra_run, biosample, assembly, set. Matched levels (HierCC
counts cgMLST allele differences in about 3,000 core genes, not SNPs):
HC100 as t100, HC50 as t50, HC20 as t25 (no HC25 exists), HC10, HC5, HC2,
HC0 as t10, t5, t2, t0. Runs missing from the export are listed on stderr.
"""
import csv
import sys

MAP = [(100, "HC100"), (50, "HC50"), (25, "HC20"), (10, "HC10"), (5, "HC5"), (2, "HC2"), (0, "HC0 (indistinguishable)")]


def main(export, accs, out):
    run2asm = {r["sra_run"]: r["assembly"] for r in csv.DictReader(open(accs), delimiter="\t")}
    rows = {}
    for r in csv.DictReader(open(export), delimiter="\t"):
        src = next(k for k in r if k.startswith("Data Source"))
        for part in r[src].split(","):
            run = part.split(";")[0].strip()
            if run in run2asm:
                rows[run2asm[run]] = [r[c] for _, c in MAP]
    missing = sorted(set(run2asm) - {k for k, v in run2asm.items() if v in rows})
    for m in missing:
        print(f"not in export: {m}", file=sys.stderr)
    with open(out, "w") as fh:
        fh.write("#levels\t" + ",".join(str(t) for t, _ in MAP) + "\n")
        fh.write("asm_acc\t" + "\t".join(c for _, c in MAP) + "\n")
        for a in sorted(rows):
            fh.write(a + "\t" + "\t".join(rows[a]) + "\n")
    print(f"genomes with HierCC {len(rows)} of {len(run2asm)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

"""Read the PHE S. Enteritidis table (SnapperDB SNP addresses, sample dates) and
join it with the NCBI assemblies of the runs.

Usage: python3 -I phe_table.py SUPP_XLSX PD_METADATA_TSV OUT_TSV

SUPP_XLSX: analysis/explore/data/sent14b/supplementary_table.xlsx.
PD_METADATA_TSV: NCBI Pathogen Detection metadata (PDG000000002.4332), for the
GCA assembly accession (asm_acc) of each SRA run.
OUT_TSV: asm_acc, run, sample_date (YYYY-MM-DD, or YYYY when the table gives a
year only), snapper (t250.t100.t50.t25.t10.t5.t0), duplicate_rows. A run that
the table lists more than once must have one date and one address; else exit 1.
A run without an NCBI assembly is reported on stderr and left out.
Needs openpyxl.
"""
import datetime
import sys

import openpyxl


def main(xlsx, md, out):
    wb = openpyxl.load_workbook(xlsx, read_only=True)
    rows = [r for r in list(wb.worksheets[0].iter_rows(values_only=True))[1:] if r[1]]
    runs = {}
    for r in rows:
        d = r[5]
        if isinstance(d, datetime.datetime):
            d = d.strftime("%Y-%m-%d")
        else:
            d = str(int(d))
        v = (d, r[6])
        if r[1] in runs and runs[r[1]][0] != v:
            sys.exit(f"run {r[1]}: two different rows {runs[r[1]][0]} and {v}")
        runs.setdefault(r[1], [v, 0])[1] += 1
    h = None
    asm = {}
    for line in open(md):
        f = line.rstrip("\n").split("\t")
        if h is None:
            h = {k: i for i, k in enumerate(f)}
            continue
        if f[h["Run"]] in runs and f[h["asm_acc"]] not in ("", "NULL"):
            asm[f[h["Run"]]] = f[h["asm_acc"]]
    for run in sorted(set(runs) - set(asm)):
        print(f"no NCBI assembly: {run}", file=sys.stderr)
    with open(out, "w") as fh:
        fh.write("asm_acc\trun\tsample_date\tsnapper\tduplicate_rows\n")
        for run in sorted(asm, key=lambda x: asm[x]):
            (d, a), n = runs[run]
            fh.write(f"{asm[run]}\t{run}\t{d}\t{a}\t{n}\n")
    print(f"runs {len(runs)}, with assembly {len(asm)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

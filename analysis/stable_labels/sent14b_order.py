"""Write the public-order stand-in for the PHE S. Enteritidis set: the QC-pass
isolates of the M6 study, sorted by sample date, then SRA run accession.

Usage: python3 sent14b_order.py OUT.txt
Reads ../explore/data/sent14b/supplementary_table.xlsx (needs openpyxl) and
../explore/results/arms/enteritidis_sent14b/isolates.tsv. A year-only date sorts
as 1 July of that year.
"""
import csv
import datetime
import sys
from pathlib import Path

import openpyxl


def key(v):
    if isinstance(v, datetime.datetime):
        return v.toordinal()
    if isinstance(v, (int, float)):
        return datetime.datetime(int(v), 7, 1).toordinal()
    return 10**7


def main():
    here = Path(__file__).resolve().parent.parent / "explore"
    wb = openpyxl.load_workbook(here / "data/sent14b/supplementary_table.xlsx", read_only=True)
    rows = list(wb.worksheets[0].iter_rows(values_only=True))[1:]
    meta = {r[1]: key(r[5]) for r in rows if r[1]}
    iso = csv.DictReader(open(here / "results/arms/enteritidis_sent14b/isolates.tsv"), delimiter="\t")
    runs = [r["run"] for r in iso if r["qc_pass"] == "True" and r["run"] in meta]
    runs.sort(key=lambda x: (meta[x], x))
    Path(sys.argv[1]).write_text("\n".join(runs) + "\n")
    print(len(runs), "isolates")


if __name__ == "__main__":
    main()

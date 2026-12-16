"""Write the two genome sets of issue #93 as asm_acc, run, date (TSV).

Usage: python3 -I make_sets.py OUT_DIR

phe525.tsv: analysis/phe_replay/results/phe525.tsv (sample date as given; a
year-only date is handled by snapshots.py). uk251.tsv:
analysis/phe_replay/results/uk/uk.tsv, where UKHSA gives the month only: the
date is the last day of that month (known at the end of the month, as a
year-only date goes to 31 December). Also writes queue.tsv (asm_acc, set, run;
every genome once) for mask_all.sh. Python standard library only.
"""
import calendar
import csv
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
res = here.parent / "phe_replay" / "results"


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    sets = {}
    phe = list(csv.DictReader(open(res / "phe525.tsv"), delimiter="\t"))
    sets["phe525"] = [(r["asm_acc"], r["run"], r["sample_date"]) for r in phe]
    uk = list(csv.DictReader(open(res / "uk" / "uk.tsv"), delimiter="\t"))
    rows = []
    for r in uk:
        y, m = map(int, r["month"].split("-"))
        rows.append((r["asm_acc"], r["run"], f"{y:04d}-{m:02d}-{calendar.monthrange(y, m)[1]:02d}"))
    sets["uk251"] = rows
    queue = {}
    for name, rows in sets.items():
        with open(out / f"{name}.tsv", "w") as o:
            o.write("asm_acc\trun\tdate\n")
            for r in rows:
                o.write("\t".join(r) + "\n")
                queue.setdefault(r[0], [r[0], [], r[1]])[1].append(name)
    with open(out / "queue.tsv", "w") as o:
        o.write("asm_acc\tset\trun\n")
        for a in sorted(queue):
            o.write(f"{a}\t{','.join(queue[a][1])}\t{queue[a][2]}\n")
    print(", ".join(f"{k} {len(v)}" for k, v in sets.items()) + f", queue {len(queue)}")


if __name__ == "__main__":
    main(sys.argv[1])

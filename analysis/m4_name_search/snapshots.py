"""Order the genomes and write one snapshot list per calendar year (issue 55).

Usage:
  python3 -I snapshots.py use GENOMES_TSV DATES_TSV SUBSET OUT_TSV
  python3 -I snapshots.py write USE_TSV HASHES_TSV SPEC_VERSION SPECIES OUT_DIR

use: joins the genomes with their release dates and sorts them by the order of
SPEC 7.3 step 1 (date, then accession bytes; the snapshot is the year of the
date, so it does not change this order). With SUBSET 0, writes every genome.
With SUBSET k > 0 (a small test run), writes k genomes spread over the order:
those at places floor(i * total / k), i = 0 to k - 1. OUT_TSV: asm_acc,
release_date, snapshot_id.

write: writes OUT_DIR/<year>.tsv, a snapshot list (record 0013) per year, with
the cut-off date <year>-12-31 and read_platform "unknown" (cast does not read
it), and OUT_DIR/years.txt, the snapshot IDs in order. HASHES_TSV holds
asm_acc and profile_hash. Python standard library only.
"""

import sys
from pathlib import Path


def use(genomes, dates, subset, out):
    accs = [l.split("\t")[0] for l in open(genomes).read().splitlines()[1:]]
    date = dict(l.split("\t")[:2] for l in open(dates).read().splitlines()[1:])
    rows = sorted(((date[a], a.encode()) for a in accs))
    if subset:
        rows = [rows[i * len(rows) // subset] for i in range(subset)]
    with open(out, "w") as fh:
        fh.write("asm_acc\trelease_date\tsnapshot_id\n")
        for d, a in rows:
            fh.write(f"{a.decode()}\t{d}\t{d[:4]}\n")
    years = {}
    for d, _ in rows:
        years[d[:4]] = years.get(d[:4], 0) + 1
    print(f"genomes {len(rows)}; per snapshot: " + ", ".join(f"{y} {n}" for y, n in years.items()))


def write(use_tsv, hashes, spec, species, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    h = dict(l.split("\t")[:2] for l in open(hashes).read().splitlines())
    by_year = {}
    for line in open(use_tsv).read().splitlines()[1:]:
        a, d, y = line.split("\t")
        by_year.setdefault(y, []).append((a, d))
    for y, rows in by_year.items():
        with open(out / f"{y}.tsv", "w") as fh:
            fh.write(f"#cast_snapshot\t1\n#spec_version\t{spec}\n#species\t{species}\n"
                     f"#snapshot_id\t{y}\n#cutoff_date\t{y}-12-31\n"
                     "accession\tfirst_public_date\tprofile_hash\tread_platform\n")
            for a, d in rows:
                fh.write(f"{a}\t{d}\t{h[a]}\tunknown\n")
    (out / "years.txt").write_text("\n".join(by_year) + "\n")


def main():
    if sys.argv[1] == "use":
        use(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
    elif sys.argv[1] == "write":
        write(*sys.argv[2:7])
    else:
        sys.exit("usage: snapshots.py use|write ...")


if __name__ == "__main__":
    main()

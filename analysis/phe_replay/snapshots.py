"""Write one snapshot list (record 0013) per calendar month of sample date.

Usage: python3 -I snapshots.py PHE_TSV HASHES_TSV SPEC_VERSION SPECIES OUT_DIR

PHE_TSV: output of phe_table.py. HASHES_TSV: asm_acc, profile_hash.
The replay stands in the sample date for the INSDC first-public date, so the
order is the order in which the reference laboratory saw the isolates. A
sample date with a year only goes into the December snapshot of that year with
the date YYYY-12-31: it is known only at the end of the year. Within a
snapshot, cast orders by date, then accession. With --partial, a genome
without a hash is allowed: only the leading months whose genomes all have one
are written (so a replay can start while profiles are still made). Writes OUT_DIR/<YYYY-MM>.tsv and
OUT_DIR/months.txt (the snapshot IDs in order). Python standard library only.
"""
import sys
from pathlib import Path


def main(phe, hashes, spec, species, out_dir, partial=False):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    h = dict(l.split("\t")[:2] for l in open(hashes).read().splitlines())
    by = {}
    for line in open(phe).read().splitlines()[1:]:
        a, _run, d = line.split("\t")[:3]
        if len(d) == 4:
            d = f"{d}-12-31"
        by.setdefault(d[:7], []).append((d, a))
    months = sorted(by)
    if partial:
        done = []
        for m in months:
            if not all(a in h for _, a in by[m]):
                break
            done.append(m)
        months = done
    for m in months:
        y, mo = m.split("-")
        last = {"02": "28"}.get(mo, "30" if mo in ("04", "06", "09", "11") else "31")
        if mo == "02" and int(y) % 4 == 0:
            last = "29"
        with open(out / f"{m}.tsv", "w") as fh:
            fh.write(f"#cast_snapshot\t1\n#spec_version\t{spec}\n#species\t{species}\n"
                     f"#snapshot_id\t{m}\n#cutoff_date\t{m}-{last}\n"
                     "accession\tfirst_public_date\tprofile_hash\tread_platform\n")
            for d, a in sorted(by[m]):
                fh.write(f"{a}\t{d}\t{h[a]}\tunknown\n")
    (out / "months.txt").write_text("\n".join(months) + "\n")
    print(f"{len(months)} snapshots: " + ", ".join(f"{m} {len(by[m])}" for m in months))


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--partial"]
    main(*args[:5], partial="--partial" in sys.argv)

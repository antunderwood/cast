"""Extract NCBI Pathogen Detection pairwise SNP distances for a set of isolates.

Usage: python3 pd_pairs.py PARQUET_URL TARGETS_TSV OUT_TSV [THREADS]
TARGETS_TSV: lines PDS_acc, target_acc, biosample_acc, gencoll_acc (cluster_list rows).
Reads only the two target columns and PDS_acc of each row group, keeps rows where
both isolates are in the set, then reads the distance columns of those rows.
"""
import sys
from concurrent.futures import ThreadPoolExecutor

import fsspec
import pyarrow.compute as pc
import pyarrow.parquet as pq

COLS = ["target_acc_1", "target_acc_2", "PDS_acc", "delta_positions_unambiguous",
        "delta_positions_one_N", "delta_positions_both_N", "compatible_distance",
        "compatible_positions", "aligned_bases_post_filtered"]


def main(url, targets, out, threads=16):
    tg = {}
    pds = set()
    for line in open(targets):
        f = line.rstrip("\n").split("\t")
        tg[f[1]] = f[3]
        pds.add(f[0])
    keys = list(tg)
    meta = pq.ParquetFile(fsspec.open(url, block_size=1 << 20).open()).metadata
    ipds = [meta.schema.names.index("PDS_acc")][0]

    def want(i):
        s = meta.row_group(i).column(ipds).statistics
        return any(s.min <= p <= s.max for p in pds)

    rgs = [i for i in range(meta.num_row_groups) if want(i)]
    print(f"row groups {len(rgs)} of {meta.num_row_groups}", file=sys.stderr)

    def one(i):
        pf = pq.ParquetFile(fsspec.open(url, block_size=4 << 20).open())
        t = pf.read_row_group(i, columns=["target_acc_1", "target_acc_2"])
        m = pc.and_(pc.is_in(t["target_acc_1"], value_set=pa_keys),
                    pc.is_in(t["target_acc_2"], value_set=pa_keys))
        if not pc.any(m).as_py():
            return []
        full = pf.read_row_group(i, columns=COLS).filter(m)
        print(f"rg {i}: {full.num_rows}", file=sys.stderr, flush=True)
        return full.to_pylist()

    import pyarrow as pa
    pa_keys = pa.array(keys)
    rows = []
    with ThreadPoolExecutor(int(threads)) as ex:
        for r in ex.map(one, rgs):
            rows.extend(r)
    with open(out, "w") as w:
        w.write("genome_a\tgenome_b\t" + "\t".join(COLS[2:]) + "\n")
        for r in sorted(rows, key=lambda r: (r["target_acc_1"], r["target_acc_2"])):
            a, b = sorted((tg[r["target_acc_1"]], tg[r["target_acc_2"]]))
            w.write(f"{a}\t{b}\t" + "\t".join(str(r[c]) for c in COLS[2:]) + "\n")
    print(f"pairs {len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])

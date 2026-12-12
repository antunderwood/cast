"""NCBI PD SNP distance drift between an old release (TSV) and the current one (Parquet).
Pairs are matched by target accession WITH version, so both isolates carry the same
assembly and reads in both releases; any change comes from the rest of the database.
Usage: drift.py ORG OLD_TSV NEW_PARQUET OUT_TSV"""
import os
import sys
import pandas as pd
import pyarrow.parquet as pq

C = ["target_acc_1", "target_acc_2", "delta_positions_unambiguous", "compatible_distance"]


def keyed(df):
    a, b = df["target_acc_1"].astype(str), df["target_acc_2"].astype(str)
    k = a.where(a < b, b) + "|" + b.where(a < b, a)
    return pd.DataFrame({"k": k.values, "raw": df["delta_positions_unambiguous"].values,
                         "tree": df["compatible_distance"].values}).drop_duplicates("k")


org, old_p, new_p, out = sys.argv[1:5]
old = keyed(pd.read_csv(old_p, sep="\t", usecols=C))
keys = set(old["k"])
parts = []
pf = pq.ParquetFile(new_p)
for i in range(pf.num_row_groups):
    n = keyed(pf.read_row_group(i, columns=C).to_pandas())
    parts.append(n[n["k"].isin(keys)])
new = pd.concat(parts).drop_duplicates("k")
mm = old.merge(new, on="k", suffixes=("_old", "_new"))
rows = []
for t in (0, 2, 5, 10, 20):
    for kind in ("tree", "raw"):
        o, n = mm[f"{kind}_old"] <= t, mm[f"{kind}_new"] <= t
        either = int((o | n).sum()); flips = int((o != n).sum())
        rows.append(dict(organism=org, t=t, distance=kind, pairs_old=len(old), pairs_same_versions=len(mm),
                         changed_any=int((mm[f"{kind}_old"] != mm[f"{kind}_new"]).sum()),
                         pairs_within_t_either=either, flips=flips, now_within=int((n & ~o).sum()),
                         now_outside=int((o & ~n).sum()), flip_share=round(flips / either, 4) if either else 0))
pd.DataFrame(rows).to_csv(out, sep="\t", index=False, mode="a", header=not os.path.exists(out))
print(org, "old pairs", len(old), "same-version pairs in new", len(mm), flush=True)

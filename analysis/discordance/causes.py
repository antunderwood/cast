"""Label the likely cause of each discordant call at t (PHE set). Usage: causes.py PAIR_VALUES OUT T"""
import csv, sys, collections
R = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
t = int(sys.argv[3])
i = lambda x: None if x == "" else int(x)
OUTLIER = "GCA_008063815.1"
rows = []
cnt = collections.Counter()
for r in R:
    c, s, n, w, raw = i(r["cast"]), i(r["snippy"]), i(r["ncbi"]), i(r["wgmlst"]), i(r["cast_raw"])
    snap = r[f"snap_t{t}"] == "1" if f"snap_t{t}" in r else None
    hc = r[f"hc{t}"] == "1" if f"hc{t}" in r else None
    snp_close = [x <= t for x in (c, s, n) if x is not None]
    causes = []
    if all(not x for x in snp_close) and (snap or hc):
        causes.append("label_chaining: " + "+".join(k for k, v in (("SnapperDB", snap), ("HierCC", hc)) if v))
    if all(snp_close) and snap is False and OUTLIER in (r["genome_a"], r["genome_b"]):
        causes.append("SnapperDB_outlier_record")
    elif all(snp_close) and (snap is False or hc is False):
        causes.append("label_split: " + "+".join(k for k, v in (("SnapperDB", snap), ("HierCC", hc)) if v is False))
    if w is not None and c is not None and (w <= t) != (c <= t):
        if raw is not None and (raw <= t) == (w <= t):
            causes.append("wgMLST_follows_raw_assembly")
        else:
            causes.append("wgMLST_allele_vs_SNP_other")
    if n is not None and c is not None and (n <= t) != (c <= t):
        causes.append("NCBI_vs_CAST" + ("(Snippy=CAST)" if s is not None and (s <= t) == (c <= t) else "(Snippy=NCBI)"))
    if s is not None and c is not None and (s <= t) != (c <= t):
        causes.append("Snippy_vs_CAST")
    if raw is not None and c is not None and (raw <= t) != (c <= t):
        causes.append("raw_vs_masked_CAST")
    if causes:
        rows.append({**r, "causes": "; ".join(causes)})
        for k in causes:
            cnt[k] += 1
with open(sys.argv[2], "w") as fh:
    w = csv.DictWriter(fh, list(R[0].keys()) + ["causes"], delimiter="\t")
    w.writeheader(); w.writerows(rows)
for k, v in cnt.most_common():
    print(f"t{t}\t{k}\t{v}")

"""Summarise the pair table of `cast name triangle` (record 0024).

Usage: python3 -I summarise.py TRI_TSV [HASHES_TSV]

Prints, per level: pairs above t, the share `hidden` and `drift`, pairs with a
break (v > 0), the hole rate q = sum U / sum d (all chains and two-link
chains), the estimate sum(q_est * d) against the exact cap sum, and how many
distinct middle genomes the breaks of two links come from. Python standard
library only.
"""
import collections
import csv
import statistics
import sys


def main(path):
    rows = list(csv.DictReader((l for l in open(path) if not l.startswith("#")), delimiter="\t"))
    levels = sorted({int(r["t"]) for r in rows}, reverse=True)
    for t in levels:
        r_t = [r for r in rows if int(r["t"]) == t]
        two = [r for r in r_t if r["hops"] == "2"]
        d = sum(int(r["d_ac"]) for r in r_t)
        u = sum(int(r["cap_u"]) for r in r_t if r["cap_u"] != "NA")
        d2 = sum(int(r["d_ac"]) for r in two)
        u2 = sum(int(r["cap_u"]) for r in two)
        hidden = sum(r["verdict"] == "hidden" for r in r_t)
        brk = [r for r in r_t if int(r["v"]) > 0]
        brk2 = [r for r in two if int(r["v"]) > 0]
        mids = collections.Counter(r["via"] for r in brk2)
        big = collections.Counter(r["via"] for r in two if int(r["v"]) >= 3)
        print(f"t{t}: pairs above t {len(r_t)}; hidden {hidden} ({100*hidden/len(r_t):.1f}%), "
              f"drift {len(r_t)-hidden}; v>0 {len(brk)}; max v {max(int(r['v']) for r in r_t)}; "
              f"median cap {statistics.median(int(r['cap_u']) for r in r_t)}")
        print(f"   q = sumU/sumd: all chains {u/d:.3f}; two-link chains {u2/max(d2,1):.3f} (n={len(two)})")
        print(f"   two-link chains with v>0: {len(brk2)}; from {len(mids)} distinct middle genomes; "
              f"v>=3: {sum(big.values())} from {len(big)} (top: {big.most_common(2)})")
        mt = [r for r in two if r["b_lacks"] != "NA"]
        if mt:
            print(f"   two-link chains: cap {sum(int(r['cap_u']) for r in mt)}, "
                  f"of it middle genome lacks the site {sum(int(r['b_lacks']) for r in mt)}, "
                  f"filter term {sum(int(r['filter_term']) for r in mt)}")
        est = [float(r["est_hidden"]) for r in r_t if r["est_hidden"] != "NA"]
        if est:
            print(f"   estimate total {sum(est):.0f} against exact cap total {u}")


if __name__ == "__main__":
    main(sys.argv[1])

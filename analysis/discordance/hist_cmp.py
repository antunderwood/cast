"""Compare NCBI PD pairwise distances for the same isolate pairs across releases.
Usage: hist_cmp.py CURRENT_PAIRS OLD_TSV [OLD_TSV...] (old: raw SNP_distances rows; current: pd_pairs.py output)"""
import csv, sys, collections
cur = {(r["genome_a"], r["genome_b"]): r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
for p in sys.argv[2:]:
    old = {}
    for r in csv.DictReader(open(p), delimiter="\t"):
        k = tuple(sorted((r["gencoll_acc_1"], r["gencoll_acc_2"])))
        old[k] = r
    com = sorted(set(old) & set(cur))
    print(f"== {p}: old pairs {len(old)}, shared with current {len(com)}")
    for c in ("delta_positions_unambiguous", "compatible_distance"):
        d = collections.Counter(int(cur[k][c]) - int(old[k][c]) for k in com)
        print(f"  {c}: changed {sum(v for k, v in d.items() if k)} of {len(com)}; change counts {sorted(d.items())}")
        for t in (0, 2, 5, 10):
            fl = [k for k in com if (int(cur[k][c]) <= t) != (int(old[k][c]) <= t)]
            gained = sum(int(cur[k][c]) <= t for k in fl)
            print(f"    t{t}: call flips {len(fl)} (now within {gained}, now outside {len(fl) - gained})")

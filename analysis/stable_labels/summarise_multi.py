import json, os, numpy as np
rows = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "multi.json")))
def fmt(v): 
    v = np.asarray(v, float); return f"{100*v.mean():.1f} ({100*v.min():.1f} to {100*v.max():.1f})"
li5 = 5; li25 = 3
print("## Within a version (v1), 5 seeds x 3 = 15 runs, but v1 is the same across rho: use rho=0.03 rows")
w = [r for r in rows if r["rho"] == 0.03]
print("N genomes:", [r["N"] for r in w])
for k in ["TD", "BU", "LIN", "SL"]:
    fs = [r["within"][k]["all"][li5]["false_split"] / r["within"][k]["all"][li5]["close_pairs"] for r in w]
    ofs = [r["within"][k]["outbreak"][li5]["false_split"] / r["within"][k]["outbreak"][li5]["close_pairs"] for r in w]
    fl = [r["within"][k]["all"][li5]["false_link"] / max(1, r["within"][k]["all"][li5]["same_pairs"]) for r in w]
    mx = [r["within"][k]["all"][li5]["max_d_same"] for r in w]
    c25 = [r["within"][k]["split_at_coarser"]["5@25"][0] / r["within"][k]["split_at_coarser"]["5@25"][1] for r in w]
    c10 = [r["within"][k]["split_at_coarser"]["5@10"][0] / r["within"][k]["split_at_coarser"]["5@10"][1] for r in w]
    print(f"{k}: t5 false split all {fmt(fs)}; outbreak pairs {fmt(ofs)}; false link share {fmt(fl)}; max d same t5 {min(mx)}-{max(mx)}; within-5 split at t10 {fmt(c10)}; at t25 {fmt(c25)}")
print("SL changed over 10 snapshots:", fmt([r["SL_changed_over_snapshots"] for r in w]))
for rho in [0.01, 0.03, 0.08]:
    rr = [r for r in rows if r["rho"] == rho]
    print(f"\n## spec change rho={rho}; h={rr[0]['h']}")
    for t in ["5", "25", "100", "250"]:
        print(f"  |delta d| at d<={t}: mean {np.mean([r['delta'][t]['abs_mean'] for r in rr]):.2f}, p99 {np.mean([r['delta'][t]['p99'] for r in rr]):.1f}, max {max(r['delta'][t]['max'] for r in rr)}")
    for k in ["TD_memoryless", "BU_memoryless", "LIN_memoryless", "SL_memoryless", "TD_typified_h0", "BU_typified_h0", "TD_typified_h", "BU_typified_h"]:
        pre = [r["cross"][k]["prefix"][li5] for r in rr]
        cl = [r["cross"][k]["cluster"][li5] for r in rr]
        print(f"  {k}: label to t5 changed {fmt(pre)}; t5 cluster itself changed {fmt(cl)}")
    for k in ["TD_memoryless", "BU_memoryless", "SL_memoryless", "TD_typified_h", "BU_typified_h"]:
        print(f"  outbreaks renamed ({k}): {fmt([r['outbreak_label_changed'][k] for r in rr])}")
    print("  BU typified kept beyond t:", fmt([r["BU_typified_beyond_t"][0] / r["BU_typified_beyond_t"][1] for r in rr]))

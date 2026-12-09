"""Does a snapshot-batch order (dense genomes first inside a monthly snapshot)
reduce false splits? Labels are then a function of each snapshot set, still with
no dependence on input order."""
import sys, json, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sim_pop import *; from schemes import *
from run_sim import snapshot_density_order, outbreak_mask
out = []
for seed in range(1, 6):
    tr, tips, ob, mid, rng = simulate(seed)
    P = incidence(tr, tips); vis, rec = version_weights(tr, rng); err = rng.poisson(0.2, len(tips))
    D = distances(P, vis + rec, err)
    OB, lab = outbreak_mask(tips, ob)
    for months in [1, 12]:
        order = snapshot_density_order(D, tr.pub_sorted, months=months)
        perm = np.asarray(order)
        Dp = D[np.ix_(perm, perm)]
        OBp = OB[np.ix_(perm, perm)]
        for nm, f in [("TD", top_down), ("BU", lambda X: bottom_up(X)[0])]:
            base = f(D); new = f(Dp)
            mb = pair_metrics(D, base, OB)[5]; mn = pair_metrics(Dp, new, OBp)[5]
            out.append(dict(seed=seed, months=months, rule=nm, date_order=[mb["false_split"], mb["false_link"], mb["close_pairs"]],
                            density_order=[mn["false_split"], mn["false_link"], mn["close_pairs"]]))
            print(out[-1], flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "density.json"), "w"))

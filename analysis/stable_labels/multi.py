import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_sim import run
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
rows = []
for seed in range(1, 6):
    for rho, rec2, e2 in [(0.01, 20, 0.05), (0.03, 30, 0.1), (0.08, 40, 0.2)]:
        r = run(seed, rho, rec2, e2, lambda t: 1 + int(np.ceil(0.02 * t)))
        rows.append(r)
        print(seed, rho, file=sys.stderr)
json.dump(rows, open(os.path.join(OUT, "multi.json"), "w"))

"""Review follow-up (post hoc, 2026-12-06): possible mixed or contaminated samples.

Flag an isolate when its HET count on T0 (snippy-core core.txt) is more than
5 times the median of its set. Rule set before looking at its effect on crossings.
Then recount the t10 crossings of QC-passing pairs with flagged isolates removed.

Usage: python -I 11_mixed_check.py WORKDIR RESULTS_ARMS
"""

import csv
import statistics
import sys
from pathlib import Path

SETS = ["ecoli_1405WAEXK", "campylobacter_0810PADBR", "bareilly_1203NYJAP", "listeria_1408MLGX6", "enteritidis_sent14b"]
REAL = ["T0_own", "T1_near", "T2_mid", "T3_far"]
FOLD = 5


def main(work: Path, res: Path) -> None:
    print("set\tmedian_het\tflagged\tt10_cross_before\tpairs_before\tt10_cross_after\tpairs_after\tT0vsT1_t10_before\tT0vsT1_t10_after")
    for s in SETS:
        het = {r["ID"]: int(r["HET"]) for r in csv.DictReader(open(work / "core" / s / "T0_own.txt"), delimiter="\t")
               if r["ID"] != "Reference"}
        med = statistics.median(het.values())
        flagged = sorted(k for k, v in het.items() if v > FOLD * med)
        rows = [r for r in csv.DictReader(open(res / s / "pairs.tsv"), delimiter="\t") if r["qc_pass"] == "True"]
        tiers = [t for t in REAL if f"d_{t}" in rows[0]]

        def cross(r, ts):
            v = [int(r[f"d_{t}"]) for t in ts]
            return min(v) <= 10 < max(v)

        keep = [r for r in rows if r["a"] not in flagged and r["b"] not in flagged]
        t01 = ["T0_own", "T1_near"] if "d_T1_near" in rows[0] else None
        print("\t".join(map(str, [s, med, ",".join(f"{k}:{het[k]}" for k in flagged) or "-",
                                  sum(cross(r, tiers) for r in rows), len(rows),
                                  sum(cross(r, tiers) for r in keep), len(keep),
                                  sum(cross(r, t01) for r in rows) if t01 else "-",
                                  sum(cross(r, t01) for r in keep) if t01 else "-"])))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

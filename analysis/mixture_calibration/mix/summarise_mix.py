"""Summarise the known-truth mixture arm of issue #84.

Usage: python3 -I summarise_mix.py PAIRS_TSV MIXARM_DIR RESULTS_DIR

Reads pairs.tsv, MIXARM_DIR/parents/<acc>.result.tsv and .mask.tsv (each
parent masked with its own full reads) and MIXARM_DIR/out/<id>.result.tsv
(one per mixture). Writes
  RESULTS_DIR/parents.tsv   one row per parent: depth, mixed counts per Mb
  RESULTS_DIR/mixtures.tsv  one row per finished mixture
  RESULTS_DIR/limits.tsv    per species, pair, p and D: mixed per Mb (20-80
                            and 10-90 windows) and whether it exceeds each
                            candidate limit
and prints a short view. Python standard library only.
"""
import sys
from pathlib import Path

LIMITS = (25, 50, 75, 100, 150, 200)  # candidate mixture limits, mixed positions per Mb
PS = ("0.05", "0.10", "0.15", "0.20", "0.30", "0.50")
DS = ("30", "60", "120")


def kv(path):
    d = {}
    for line in open(path):
        k, _, v = line.rstrip("\n").partition("\t")
        d[k] = v
    return d


def report(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    return dict(zip(rows[0], rows[1]))


def main(pairs_tsv, w, res):
    w, res = Path(w), Path(res)
    res.mkdir(parents=True, exist_ok=True)
    lines = [l.rstrip("\n").split("\t") for l in open(pairs_tsv)]
    pairs = [dict(zip(lines[0], l)) for l in lines[1:]]

    pcols = ["species", "pair", "role", "accession", "run", "full_depth", "mean_read_len",
             "median_tested_depth", "positions_tested", "mixed_positions", "mixed_per_mb",
             "mixed_10_90", "mixed_10_90_per_mb", "masked_bases"]
    prow = []
    base = {}
    for p in pairs:
        for role, acc, run in (("A", p["A"], p["A_run"]), ("B", p["B"], p["B_run"])):
            f = w / "parents" / f"{acc}.result.tsv"
            if not f.exists():
                continue
            k = kv(f)
            m = report(w / "parents" / f"{acc}.mask.tsv")
            t = int(k["mixcheck_tested"])
            r = {"species": p["species"], "pair": p["pair"], "role": role, "accession": acc,
                 "run": run, **k, **m,
                 "mixed_10_90_per_mb": f"{int(k['mixed_10_90']) / t * 1e6:.3f}" if t else "NA"}
            prow.append(r)
            base[acc] = r
    with open(res / "parents.tsv", "w") as fh:
        fh.write("\t".join(pcols) + "\n")
        for r in prow:
            fh.write("\t".join(str(r.get(c, "NA")) for c in pcols) + "\n")

    mcols = ["species", "pair", "A", "B", "d_AB", "n_AB", "d_AB_unmasked", "p_target", "p_achieved",
             "D_target", "D_achieved", "read_len_A", "read_len_B", "positions_tested",
             "median_tested_depth", "mixed_positions", "mixed_per_mb", "mixed_10_90",
             "mixed_10_90_per_mb", "masked_bases", "d_mix_A", "n_mix_A", "d_mix_B", "n_mix_B",
             "A_mixed_per_mb", "A_mixed_10_90_per_mb"]
    mrows = {}
    for p in pairs:
        for D in DS:
            for q in PS:
                f = w / "out" / f"{p['pair']}_p{q}_D{D}.result.tsv"
                if not f.exists():
                    continue
                k = kv(f)
                a = base.get(p["A"], {})
                k["A_mixed_per_mb"] = a.get("mixed_per_mb", "NA")
                k["A_mixed_10_90_per_mb"] = a.get("mixed_10_90_per_mb", "NA")
                mrows[(p["pair"], q, D)] = k
    with open(res / "mixtures.tsv", "w") as fh:
        fh.write("\t".join(mcols) + "\n")
        for k in mrows.values():
            fh.write("\t".join(str(k.get(c, "NA")) for c in mcols) + "\n")

    lcols = (["species", "pair", "kind", "d_AB", "p", "D_target", "D_achieved", "mixed_per_mb",
              "mixed_10_90_per_mb", "A_mixed_per_mb"]
             + [f"over_{x}_20_80" for x in LIMITS] + [f"over_{x}_10_90" for x in LIMITS]
             + ["d_mix_A", "d_mix_B"])
    with open(res / "limits.tsv", "w") as fh:
        fh.write("\t".join(lcols) + "\n")
        for p in pairs:
            for D in DS:
                for q in PS:
                    k = mrows.get((p["pair"], q, D))
                    if k is None:
                        continue
                    m1, m2 = float(k["mixed_per_mb"]), float(k["mixed_10_90_per_mb"])
                    row = [p["species"], p["pair"], p["kind"], k["d_AB"], q, D, k["D_achieved"],
                           k["mixed_per_mb"], k["mixed_10_90_per_mb"], k["A_mixed_per_mb"]]
                    row += ["yes" if m1 > x else "no" for x in LIMITS]
                    row += ["yes" if m2 > x else "no" for x in LIMITS]
                    row += [k["d_mix_A"], k["d_mix_B"]]
                    fh.write("\t".join(row) + "\n")

    print(f"parents {len(prow)}, mixtures {len(mrows)} of {len(pairs) * len(PS) * len(DS)}")
    print("pair\tp\tD\tD_ach\tmixed/Mb 20-80\t10-90\td(mix,A)/n\td(mix,B)/n")
    for (pr, q, D), k in mrows.items():
        print(f"{pr}\t{q}\t{D}\t{k['D_achieved']}\t{k['mixed_per_mb']}\t{k['mixed_10_90_per_mb']}\t"
              f"{k['d_mix_A']}/{k['n_mix_A']}\t{k['d_mix_B']}/{k['n_mix_B']}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

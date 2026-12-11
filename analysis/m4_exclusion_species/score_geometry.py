"""Score exclusion rules from exclusion_geometry output (GEOMETRY.md).

Usage: python3 -I score_geometry.py WORK_DIR/<species> OUT.tsv

For each ordered pair (A, B) of triples.tsv, a rule gives a bound L(A, B, F) for
each founder F of B, and excludes B at level t when max over F of
(L - M(A,F) - M(B,F)) > t + margin. M = unfiltered minus filtered d, from
pairs.tsv (0 where the filter did not run). Close at t: filtered d(A,B) <= t.
Far at t: filtered d(A,B) > 2t + 10, among the pairs of triples.tsv (all pairs
with d <= 100 plus a seeded sample of far pairs), so power is on that sample.

Rules (margin in brackets):
  current [2]      |f(A,F) - f(B,F)|, filtered d (as analyse.py)
  error_model [2]  current minus E, E = rho_A * holes(B) + rho_B * holes(A)
                   (holes from the geometry counts),
                   rho_X = d(X,F)/n(X,F), holes(X) = sites of F that X lacks
  median_F [2]     the median over F of current, not the maximum
  oracle_T [0]     |d_T(A,F) - d_T(B,F)| on sites held by A, B and F
  site [0]         sites of T where exactly one of A, B differs from F
  win<W> [0]       exact per-window bound, windows of W bases of F
  win<W>_m2 [2]    the same with margin 2
  cap<C>_win<W> [0] win<W> with each window's term capped at C SNPs, so that a
                   recombinant tract adds at most C per window (not proven)
  bucket<K> [2]    sum over K hash buckets of |d_k(A,F) - d_k(B,F)| (not proven)
  landmark [0]     d(A, B) on landmark sites (1 in 1,024 ids), no F needed
"""
import csv
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse  # noqa: E402

TS = (2, 5, 10, 25, 100)


def main(d, out):
    names, u, f, n = analyse.read(d)
    ix = {x: i for i, x in enumerate(names)}
    M = u - f
    byp = {}
    for r in csv.DictReader(open(os.path.join(d, "geometry.tsv")), delimiter="\t"):
        a, b, F = ix[r["a"]], ix[r["b"]], ix[r["f"]]
        m = M[a, F] + M[b, F]
        g = {k: int(v) for k, v in r.items() if k not in ("a", "b", "f")}
        hb, ha = g["sites_f"] - g["n_bf"], g["sites_f"] - g["n_af"]
        cur = abs(int(f[a, F]) - int(f[b, F]))  # as analyse.py: filtered
        E = g["d_af"] / g["n_af"] * hb + g["d_bf"] / g["n_bf"] * ha
        v = {
            "current": (cur - m, 2),
            "error_model": (cur - E - m, 2),
            "oracle_T": (abs(g["d_t_af"] - g["d_t_bf"]) - m, 0),
            "site": (g["l_site"] - m, 0),
        }
        for w in (100, 1000, 10000, 100000):
            v[f"win{w}"] = (g[f"l_win{w}"] - m, 0)
            v[f"win{w}_m2"] = (g[f"l_win{w}"] - m, 2)
            for c in (1, 2, 3):
                v[f"cap{c}_win{w}"] = (g[f"cap{c}_win{w}"] - m, 0)
        for k in (256, 4096):
            v[f"bucket{k}"] = (g[f"l_bucket{k}"] - m, 2)
        byp.setdefault((a, b), []).append(v)
    lm = {}
    for r in csv.DictReader(open(os.path.join(d, "landmark.tsv")), delimiter="\t"):
        lm[(ix[r["a"]], ix[r["b"]])] = int(r["d_landmark"])
    rules = list(next(iter(byp.values()))[0].keys()) + ["median_F", "landmark"]
    with open(out, "w") as w:
        w.write("rule\tt\tclose\tfalse_excluded\tfar\tpower\n")
        for rule in rules:
            for t in TS:
                close = fx = far = fex = 0
                for (a, b), vs in byp.items():
                    if rule == "median_F":
                        L = statistics.median(x["current"][0] for x in vs)
                        ex = L > t + 2
                    elif rule == "landmark":
                        ex = lm[(a, b)] > t
                    else:
                        ex = any(x[rule][0] > t + x[rule][1] for x in vs)
                    if f[a, b] <= t:
                        close += 1
                        fx += ex
                    elif f[a, b] > 2 * t + 10:
                        far += 1
                        fex += ex
                w.write(f"{rule}\t{t}\t{close}\t{fx}\t{far}\t{fex / max(far, 1):.3f}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

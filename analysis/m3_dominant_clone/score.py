"""Score the dominant-clone run of issue 52: candidate set sizes and recall.

Usage: python3 score.py WORK_DIR FILTER_MAX

Reads, from WORK_DIR (written by run.sh):
  sel/genomes.tsv        the 3,000 assemblies and the 100 queries
  sistr/all.tab          SISTR serovar calls
  profile_hashes.tsv     assembly accession -> profile hash
  sketch_dist.tsv        cast sketch-dist, all pairs
  casts/*.casts          the sketches (record 0012 layout)
  exact.tsv              exact d and n from each query (m3_exact_scan)

Kept: assemblies that SISTR calls Enteritidis with qc_status PASS or WARNING.
Candidate of X: any other assembly with sketch mismatches <= 2.
True neighbour of a query: any other assembly with filtered d <= 25 (also
reported at 5 and 10). Pairs with unfiltered d > FILTER_MAX have no filtered d;
they count as not neighbours, which is right unless the filter would remove
more than FILTER_MAX - 25 differences (README.md). The main result uses the
kept assemblies; a second recall section uses all 3,000. Python standard
library only.
"""

import csv
import math
import statistics
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

CUT = 2
NEAR = (5, 10, 25)
BANDS = ((0, 500), (501, 1000), (1001, 1500), (1501, 2500), (2501, 10**9))


def pct(v, q):
    v = sorted(v)
    return v[min(len(v) - 1, int(q * (len(v) - 1) + 0.5))]


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def poisson_le(k, lam):
    return sum(math.exp(-lam) * lam**i / math.factorial(i) for i in range(k + 1))


def recall(label, qs, pool, exact, sketch, near):
    """Recall at filtered d <= near, for queries qs against targets in pool."""
    n_true, found, with_true, missed = 0, 0, 0, []
    for (q, t), (_, _, df) in sorted(exact.items()):
        if q in qs and t in pool and df is not None and df <= near:
            n_true += 1
            m = sketch[(q, t)][0]
            if m <= CUT:
                found += 1
            else:
                missed.append((q, t, exact[(q, t)], sketch[(q, t)]))
    with_true = len({q for (q, t), (_, _, df) in exact.items()
                     if q in qs and t in pool and df is not None and df <= near})
    print(f"  {label}, filtered d <= {near}: found {found} of {n_true} "
          f"({with_true} of {len(qs)} queries have one or more)")
    for q, t, (d, n, df), sk in missed:
        print(f"    missed {q} {t}: d {d}, n {n}, filtered d {df}, sketch mismatches/shared {sk}")


def main():
    work, filter_max = Path(sys.argv[1]), int(sys.argv[2])
    genomes = tsv(work / "sel/genomes.tsv")
    every = {g["asm_acc"] for g in genomes}
    queries = {g["asm_acc"] for g in genomes if g["query"] == "1"}
    sistr = {r["genome"]: r for r in tsv(work / "sistr/all.tab")}
    assert set(sistr) == every, "SISTR results do not match genomes.tsv"
    calls = Counter(f"{r['serovar']}|{r['qc_status']}" for r in sistr.values())
    kept = {a for a, r in sistr.items()
            if r["serovar"] == "Enteritidis" and r["qc_status"] in ("PASS", "WARNING")}
    print(f"assemblies {len(genomes)}, SISTR results {len(sistr)}, kept {len(kept)}")
    print("SISTR serovar|qc not kept: " + ", ".join(
        f"{k} {v}" for k, v in sorted(calls.items()) if k not in ("Enteritidis|PASS", "Enteritidis|WARNING")))
    kq = queries & kept
    print(f"queries {len(queries)}, kept {len(kq)}")

    name = {}
    with open(work / "profile_hashes.tsv") as fh:
        for line in fh:
            a, h = line.rstrip("\n").split("\t")
            assert h and h not in name, f"empty or repeated profile hash for {a}"
            name[h] = a
    assert set(name.values()) == every, "profile_hashes.tsv does not match genomes.tsv"

    cand = defaultdict(set)
    entries, sketch = {}, {}
    with open(work / "sketch_dist.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b = name[r["a_hash"]], name[r["b_hash"]]
            entries[a], entries[b] = int(r["a_entries"]), int(r["b_entries"])
            m = int(r["mismatches"])
            if m <= CUT:
                cand[a].add(b)
                cand[b].add(a)
            for x, y in ((a, b), (b, a)):
                if x in queries:
                    sketch[(x, y)] = (m, int(r["shared"]))
    sizes = [len(cand[a] & kept) for a in sorted(kept)]
    n_other = len(kept) - 1
    # Sketch sites that vary inside the clone. With one fixed hash, every pair
    # is compared on these same few sites, so pairs do not get independent
    # Poisson counts (README.md).
    alleles = defaultdict(Counter)
    for a in sorted(kept):
        with open(work / "casts" / f"{a}.casts", "rb") as fh:
            b = fh.read()
        off = 8 + 1 + b[8] + 2 + 8 + 32
        (count,) = struct.unpack_from("<Q", b, off)
        for (x,) in struct.iter_unpack("<Q", b[off + 8:off + 8 + 8 * count]):
            alleles[x >> 2][x & 3] += 1
    poly = [c for c in alleles.values() if len(c) > 1]
    minor = Counter(min(sum(c.values()) - max(c.values()), 10) for c in poly)
    print(f"\nsketch sites in the kept genomes {len(alleles)}; with 2 or more alleles {len(poly)}; "
          "by genomes not carrying the commonest allele (10 = 10 or more): "
          + ", ".join(f"{k}: {v}" for k, v in sorted(minor.items())))

    print(f"\nsketch entries per genome: median {statistics.median(entries.values())}, "
          f"min {min(entries.values())}, max {max(entries.values())}")
    print(f"candidate set size at mismatches <= {CUT}, all {len(kept)} kept genomes "
          f"(each against {n_other} others):")
    print(f"  mean {statistics.mean(sizes):.1f} ({100 * statistics.mean(sizes) / n_other:.1f}% of {n_other}), "
          f"median {statistics.median(sizes)}, 5th pct {pct(sizes, 0.05)}, 95th pct {pct(sizes, 0.95)}, "
          f"min {min(sizes)}, max {max(sizes)}")
    hist = Counter(min(m, 10) for (q, t), (m, _) in sketch.items() if q in kq and t in kept)
    print("  kept query pairs by sketch mismatches (10 = 10 or more): "
          + ", ".join(f"{k}: {hist[k]}" for k in sorted(hist)))

    exact = {}
    with open(work / "exact.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            df = None if r["d_filtered"] == "NA" else int(r["d_filtered"])
            exact[(r["query"], r["target"])] = (int(r["d"]), int(r["n"]), df)
    assert set(exact) <= set(sketch), "an exact pair has no sketch-dist row"
    ke = {k: v for k, v in exact.items() if k[0] in kq and k[1] in kept}
    no_filter = sum(df is None for _, _, df in ke.values())
    print(f"\nexact kept query pairs {len(ke)}; filter not run (unfiltered d > {filter_max}) {no_filter}")
    du = [d for d, _, _ in ke.values()]
    print(f"unfiltered d of kept query pairs: median {statistics.median(du)}, 5th pct {pct(du, 0.05)}, "
          f"95th pct {pct(du, 0.95)}")

    print("\nrecall (true neighbours in the candidate set):")
    for near in NEAR:
        recall("kept assemblies", kq, kept, ke, sketch, near)
    for near in NEAR:
        recall("all 3,000 assemblies, SISTR FAIL included", queries, every, exact, sketch, near)

    print(f"\nmargin: sketch mismatches of true neighbours (kept), by filtered d (cutoff {CUT}):")
    for lo, hi in ((0, 5), (6, 10), (11, 25)):
        h = Counter(sketch[k][0] for k, (_, _, df) in ke.items() if df is not None and lo <= df <= hi)
        print(f"  filtered d {lo} to {hi}: {sum(h.values())} pairs; mismatches "
              + ", ".join(f"{m}: {c}" for m, c in sorted(h.items())))
    nn = [n for _, n, df in ke.values() if df is not None and df <= 25]
    print(f"n (shared sites) of true neighbours at 25: min {min(nn)}, median {statistics.median(nn)}, "
          f"max {max(nn)}")

    print("\nsketch mismatches against Poisson(d / n x shared), kept query pairs, by unfiltered d:")
    for lo, hi in BANDS:
        ks = [k for k, (d, _, _) in ke.items() if lo <= d <= hi]
        if not ks:
            continue
        lam = [ke[k][0] / ke[k][1] * sketch[k][1] for k in ks]
        o0 = sum(sketch[k][0] == 0 for k in ks) / len(ks)
        o2 = sum(sketch[k][0] <= CUT for k in ks) / len(ks)
        e0 = statistics.mean(math.exp(-x) for x in lam)
        e2 = statistics.mean(poisson_le(CUT, x) for x in lam)
        top = "+" if hi >= 10**9 else f" to {hi}"
        print(f"  d {lo}{top}: {len(ks)} pairs; mismatches 0 observed {o0:.3f} expected {e0:.3f}; "
              f"<= {CUT} observed {o2:.3f} expected {e2:.3f}")

    ratio = statistics.median(sketch[k][1] / ke[k][1] for k in ke)
    lam = 0.0
    while poisson_le(CUT, lam) > 0.05:
        lam += 0.01
    print(f"  Poisson rules a pair out with probability >= 0.95 above d = {lam / ratio:.0f} "
          f"(mean {lam:.2f} mismatches; median shared / n {ratio:.6f})")

    masked = [d - df for d, _, df in ke.values() if df is not None]
    if masked:
        print(f"\ndifferences removed by the filter, pairs with the filter run: max {max(masked)}, "
              f"pairs with any removed {sum(m > 0 for m in masked)} of {len(masked)}")
    close = [1 for d, _, df in ke.values() if df is not None and d > 25 and df <= 25]
    print(f"neighbours only after the filter (unfiltered d > 25, filtered <= 25): {len(close)}")

    # Pairs the sketch rules out. A pair with no filtered d is a missed
    # neighbour only if the filter removes at least (d - 25) differences.
    out = sorted(ke[k][0] for k in ke if sketch[k][0] > CUT)
    if out:
        print(f"kept query pairs the sketch rules out (mismatches > {CUT}): {len(out)}; "
              f"unfiltered d min {out[0]}, median {statistics.median(out)}, max {out[-1]}; "
              f"to be a missed neighbour the filter must remove at least {out[0] - 25}")

    print("\nkept assemblies with unfiltered d > 1000 to every kept query "
          "(accession, min d, max d, query pairs ruled out, SISTR cgMLST ST, cgMLST distance):")
    by_t = defaultdict(list)
    for (q, t), (d, _, _) in ke.items():
        by_t[t].append((d, sketch[(q, t)][0] > CUT))
    for t in sorted(by_t):
        ds = by_t[t]
        if min(d for d, _ in ds) > 1000:
            r = sistr[t]
            print(f"  {t}: {min(d for d, _ in ds)}, {max(d for d, _ in ds)}, "
                  f"{sum(o for _, o in ds)} of {len(ds)}, {r['cgmlst_ST']}, {float(r['cgmlst_distance']):.3f}")


if __name__ == "__main__":
    main()

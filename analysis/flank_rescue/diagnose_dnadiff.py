"""Explain each disagreement between CAST (exact, R2) and MUMmer dnadiff.

Usage:
  python3 -I diagnose_dnadiff.py DATA DNADIFF > results/diagnose_dnadiff.txt

Needs, besides the dnadiff output, all SNPs of the 1-to-1 alignment without the
unique filter (-C), with their repeat columns R and Q:
  show-snps -rlTH DNADIFF/<A>_vs_<B>.1delta > DNADIFF/<A>_vs_<B>.snps_noC
It also reads DNADIFF/<A>_vs_<B>.1coords (dnadiff output) to see whether a 1-to-1
alignment covers a position, and to which B position it maps it. If DATA/<A>/<A>.ft
(NCBI feature table of genome A) exists, each item gets the genes and repeat
features that overlap it.

Each disagreement gets one cause, tested in this order:
  not aligned    no dnadiff 1-to-1 alignment covers the A position or bracket;
  other B copy   the 1-to-1 alignment maps A more than 50 bp away from the B position
                 that CAST paired it with (a different copy of a repeat);
  repeat         dnadiff reports the SNP only without -C (R or Q above 0);
  alignment      both compare the same bases; the two alignments place the
                 differences differently (substitutions against indels).
Positions printed are 1-based, as in MUMmer output.
"""
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_dnadiff as CD  # noqa: E402
from real_pairs import PAIRS  # noqa: E402


def read_noc(path):
    """show-snps -rlTH: P1 SUB SUB P2 BUFF DIST R Q LEN_R LEN_Q FRM FRM TAG TAG."""
    by_a = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 14 or f[1] == "." or f[2] == ".":
                continue
            by_a[int(f[0]) - 1].append((int(f[3]) - 1, f[1], f[2], int(f[6]), int(f[7])))
    return by_a


def read_coords(path):
    """dnadiff .1coords (show-coords -rclTH): S1 E1 S2 E2 LEN1 LEN2 IDY ..."""
    out = []
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            out.append((int(f[0]) - 1, int(f[1]) - 1, int(f[2]) - 1, int(f[3]) - 1))
    return out


def map_b(coords, pa):
    """B positions (0-based) to which 1-to-1 alignments map A position pa."""
    out = []
    for s1, e1, s2, e2 in coords:
        if s1 <= pa <= e1:
            out.append(s2 + (pa - s1) if s2 <= e2 else s2 - (pa - s1))
    return out


def read_ft(path):
    """NCBI feature table: (lo, hi, key, qualifiers), 0-based inclusive."""
    feats, cur = [], None
    if not os.path.exists(path):
        return feats
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] and len(f) >= 2:
                a, b = (int(x.lstrip("<>")) - 1 for x in f[:2])
                lo, hi = min(a, b), max(a, b)
                if len(f) >= 3 and f[2]:
                    cur = [lo, hi, f[2], {}]
                    feats.append(cur)
                elif cur is not None:
                    cur[0], cur[1] = min(cur[0], lo), max(cur[1], hi)
            elif cur is not None and len(f) >= 5 and f[3]:
                cur[3].setdefault(f[3], f[4])
    return feats


def genes_at(feats, lo, hi):
    out = []
    for flo, fhi, key, q in feats:
        if flo <= hi and lo <= fhi:
            if key == "gene":
                out.append(q.get("gene", q.get("locus_tag", "gene")))
            elif key in ("repeat_region", "mobile_element"):
                out.append(q.get("mobile_element_type", q.get("note", key))[:40])
    seen = []
    for x in out:
        if x not in seen:
            seen.append(x)
    return ", ".join(seen[:3]) or "intergenic"


def cause(coords, noc, pa_lo, pa_hi, pb):
    """Cause of a disagreement over A interval [pa_lo, pa_hi] that CAST pairs with B
    position pb (CAST's B position of the site, or of the bracket start)."""
    full = [c for c in coords if c[0] <= pa_lo and pa_hi <= c[1]]
    if not full:
        return "not aligned"
    if all(abs(b - pb) > 50 for b in map_b(full, pa_lo)):
        return "other B copy"
    if any(h[3] > 0 or h[4] > 0 for p in range(pa_lo, pa_hi + 1) for h in noc.get(p, [])):
        return "repeat"
    return "alignment"


def runs(pos, gap=5000):
    """Group sorted 0-based positions into runs; print as 1-based ranges."""
    out, start, prev, n = [], None, None, 0
    for p in sorted(pos):
        if start is None:
            start, prev, n = p, p, 1
        elif p - prev > gap:
            out.append((start + 1, prev + 1, n))
            start, prev, n = p, p, 1
        else:
            prev, n = p, n + 1
    if start is not None:
        out.append((start + 1, prev + 1, n))
    return out


def main():
    data, dnadiff = sys.argv[1], sys.argv[2]
    for label, acc_a, acc_b in PAIRS:
        cp = CD.classify_pair(data, dnadiff, acc_a, acc_b)
        noc = read_noc(os.path.join(dnadiff, f"{acc_a}_vs_{acc_b}.snps_noC"))
        sA, sB, sM = cp["sA"], cp["sB"], cp["sM"]
        print(f"=== {label} ({acc_a} vs {acc_b})")

        coords = read_coords(os.path.join(dnadiff, f"{acc_a}_vs_{acc_b}.1coords"))
        feats = read_ft(os.path.join(data, acc_a, acc_a + ".ft"))
        tally = defaultdict(int)
        print("-- exact CAST mismatches that dnadiff (-C) does not report")
        for k in [int(i) for i in sM.nonzero()[0] if int(i) not in cp["site_hit"]]:
            pa, pb = int(sA[k]), int(sB[k])
            hits = noc.get(pa, [])
            desc = "; ".join(f"noC B {q + 1} {x}>{y} R={r} Q={qq}" for q, x, y, r, qq in hits)
            why = cause(coords, noc, pa, pa, pb)
            tally[("exact extra", why)] += 1
            print(f"  A {pa + 1}  CAST B {pb + 1}  {desc or 'not in noC either'}  "
                  f"[{why}; {genes_at(feats, pa, pa)}]")

        sc = [c for c in cp["calls"] if c[0] == "site_CAST_match"]
        print(f"-- dnadiff substitutions at a shared site where CAST sees the same base: {len(sc)}")
        if sc:
            same_b = sum(1 for c in sc if int(sB[c[5]]) == c[2])
            shift = defaultdict(int)
            for c in sc:
                shift[c[2] - int(sB[c[5]])] += 1
            print(f"  dnadiff B position equals CAST B position: {same_b}")
            print("  B offset dnadiff minus CAST (offset: count): " +
                  ", ".join(f"{k}: {v}" for k, v in sorted(shift.items(), key=lambda t: -t[1])[:8]))
            print("  A runs (start-end: count, genes): " +
                  ", ".join(f"{s}-{e}: {n} ({genes_at(feats, s - 1, e - 1)})"
                            for s, e, n in runs([c[1] for c in sc])))
            for c in sc:
                tally[("dnadiff extra at a site", cause(coords, noc, c[1], c[1], int(sB[c[5]])))] += 1

        ob = [c for c in cp["calls"] if c[0] == "bracket_other_B_position"]
        print(f"-- dnadiff substitutions inside an R2 bracket in A but outside it in B: {len(ob)}")
        if ob:
            print("  A runs (start-end: count, genes): " +
                  ", ".join(f"{s}-{e}: {n} ({genes_at(feats, s - 1, e - 1)})"
                            for s, e, n in runs([c[1] for c in ob])))

        print("-- resolved brackets where the R2 substitution count differs from dnadiff")
        print("  A start-end | B start-end | gap A, gap B | R2 subs, events | dnadiff subs "
              "(-C) | noC subs in A range (R or Q > 0) | cause | genes")
        for r in cp["recs"]:
            if r[7] not in CD.RESOLVED:
                continue
            key = (r[1], r[2])
            c, s = cp["per_br"].get(key, 0), r[8]
            if c == s:
                continue
            nc = [h for p in range(r[1] + 1, r[2]) for h in noc.get(p, [])]
            rep = sum(1 for h in nc if h[3] > 0 or h[4] > 0)
            b0, b1 = sorted((r[4], r[5]))
            why = cause(coords, noc, r[1] + 1, r[2] - 1, r[4] + 1 if r[6] == 0 else r[4] - 1)
            tally[("R2 over" if s > c else "R2 under", why)] += abs(s - c)
            print(f"  {r[1] + 2}-{r[2]} | {b0 + 2}-{b1} | {r[11]}, {r[12]} | {s}, {r[10]} | "
                  f"{c} | {len(nc)} ({rep}) | {why} | {genes_at(feats, r[1] + 1, r[2] - 1)}")
        print("-- SNP count of each disagreement, by kind and cause")
        for (kind, why), n in sorted(tally.items()):
            print(f"  {kind:25s} {why:14s} {n}")

        outside = [c for c in cp["calls"] if c[0].startswith("unresolved_") or
                   c[0] in ("no_bracket", "end")]
        rr = sorted(runs([c[1] for c in outside]), key=lambda t: -t[2])
        print(f"-- dnadiff substitutions outside the CAST compared space: {len(outside)}; "
              f"largest runs (start-end: count, genes):")
        for s, e, n in rr[:8]:
            print(f"  {s}-{e}: {n} ({genes_at(feats, s - 1, e - 1)})")
        print()


if __name__ == "__main__":
    main()

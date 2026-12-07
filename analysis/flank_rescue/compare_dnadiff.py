"""Compare exact CAST and R2 with MUMmer dnadiff on the real_pairs.py genome pairs.

Usage:
  python3 -I compare_dnadiff.py DATA DNADIFF results/

DATA is the real_pairs.py input folder. DNADIFF holds, for each pair (A, B) in
real_pairs.PAIRS, the output of
  dnadiff -p DNADIFF/<A>_vs_<B> DATA/<A>/<A>.fa DATA/<B>/<B>.fa
(A is the reference, B the query). Only <A>_vs_<B>.snps is read: the substitutions
and indels of the 1-to-1 alignment in uniquely aligned sequence
(show-snps -rlTHC .1delta). Each genome must be one contig.

Each dnadiff substitution goes in one class, by its position in A:
  site         at a CAST shared site (the exact comparison sees it);
  bracket      between two anchors that R2 resolved (ungapped or gapped);
  unresolved   between two anchors that R2 did not resolve (long, sv, N, divergent);
  no_bracket   between two shared sites that are not neighbours in B's order;
  end          before the first or after the last shared site of the contig.
Then, against the CAST calls:
  exact: a site mismatch agrees if dnadiff has a substitution at the same A and B
         positions;
  R2:    per resolved bracket, the R2 substitution count is compared with the number
         of dnadiff substitutions inside the bracket in A (R2 has no traceback, so
         positions inside a gapped bracket are not known).
"""
import os
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402
from real_pairs import PAIRS  # noqa: E402

RESOLVED = ("ungapped", "aligned")


def parse_snps(path):
    """dnadiff .snps (show-snps -rlTHC): P1 SUB SUB P2 BUFF DIST LEN_R LEN_Q FRM FRM
    TAG TAG. Returns substitutions as (posA, posB, baseA, baseB), 0-based, and indel
    events as (kind, posA) with posA the 0-based A base before an insertion, or the
    first deleted A base."""
    subs, rows = [], []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            p1, s1, s2, p2 = int(f[0]), f[1], f[2], int(f[3])
            if s1 != "." and s2 != ".":
                subs.append((p1 - 1, p2 - 1, s1, s2))
            else:
                rows.append(("ins" if s1 == "." else "del", p1, p2))
    events, prev = [], None
    for kind, p1, p2 in rows:  # group runs of indel rows into events
        if prev and kind == prev[0] and (
                (kind == "ins" and p1 == prev[1] and abs(p2 - prev[2]) == 1) or
                (kind == "del" and p1 == prev[1] + 1 and p2 == prev[2])):
            prev = (kind, p1, p2)
            continue
        events.append((kind, p1 - 1))
        prev = (kind, p1, p2)
    return subs, events


def compare_pair(data, dnadiff, acc_a, acc_b):
    ca = cast.read_fasta(os.path.join(data, acc_a, acc_a + ".fa"))
    cb = cast.read_fasta(os.path.join(data, acc_b, acc_b + ".fa"))
    assert len(ca) == 1 and len(cb) == 1, "one contig per genome"
    a, b = R.profile(ca), R.profile(cb)
    ia, ib, mism = R.exact(a, b)
    brs = R.brackets(a, b, ia, ib)
    _, _, _, recs = R.bracket_rescue(a, b, ia, ib, allow_dp=True, brs=brs, detail=True)
    o = np.argsort(a["pos"][ia])
    sA, sB, sM = a["pos"][ia][o], b["pos"][ib][o], mism[o]
    br = {(r[1], r[2]): r for r in recs}
    subs, events = parse_snps(os.path.join(dnadiff, f"{acc_a}_vs_{acc_b}.snps"))

    cls, per_br, per_br_ev = Counter(), Counter(), Counter()
    site_hit = set()
    for pa, pb, _, _ in subs:
        k = int(np.searchsorted(sA, pa))
        if k < len(sA) and sA[k] == pa:
            if sM[k] and sB[k] == pb:
                cls["site_agree"] += 1
                site_hit.add(k)
            elif sM[k]:
                cls["site_other_B_position"] += 1
            else:
                cls["site_CAST_match"] += 1
            continue
        if k == 0 or k == len(sA):
            cls["end"] += 1
            continue
        r = br.get((int(sA[k - 1]), int(sA[k])))
        if r is None:
            cls["no_bracket"] += 1
        elif r[7] in RESOLVED:
            lo, hi = sorted((r[4], r[5]))
            if lo < pb < hi:
                cls["bracket"] += 1
                per_br[(r[1], r[2])] += 1
            else:
                cls["bracket_other_B_position"] += 1
        else:
            cls["unresolved_" + r[7]] += 1
    for kind, pa in events:
        k = int(np.searchsorted(sA, pa, side="right"))
        if 0 < k < len(sA):
            r = br.get((int(sA[k - 1]), int(sA[k])))
            if r is not None and r[7] in RESOLVED:
                per_br_ev[(r[1], r[2])] += 1

    exact_only = int(sM.sum()) - len(site_hit)
    eq = over = under = n_br = 0
    ev_eq = ev_r2 = ev_dd = 0
    for r in recs:
        if r[7] not in RESOLVED:
            continue
        key = (r[1], r[2])
        c, s = per_br.get(key, 0), r[8]
        if c or s:
            n_br += 1
            eq += c == s
            over += max(s - c, 0)
            under += max(c - s, 0)
        e = per_br_ev.get(key, 0)
        if e or r[10]:
            ev_r2 += r[10]
            ev_dd += e
            ev_eq += e == r[10]
    out = {"dnadiff_subs": len(subs), "dnadiff_indel_events": len(events),
           "exact_d": int(sM.sum()), "exact_n": len(sA),
           "R2_bracket_subs": sum(r[8] for r in recs if r[7] in RESOLVED),
           "exact_mismatch_not_in_dnadiff": exact_only,
           "brackets_with_subs": n_br, "brackets_equal_count": eq,
           "R2_subs_over_dnadiff": over, "R2_subs_under_dnadiff": under,
           "brackets_with_indels": sum(1 for r in recs if r[7] in RESOLVED and
                                       (r[10] or per_br_ev.get((r[1], r[2]), 0))),
           "brackets_equal_indel_events": ev_eq,
           "R2_indel_events": ev_r2, "dnadiff_indel_events_in_brackets": ev_dd}
    for k in ("site_agree", "site_CAST_match", "site_other_B_position", "bracket",
              "bracket_other_B_position", "unresolved_long", "unresolved_sv",
              "unresolved_N", "unresolved_divergent", "no_bracket", "end"):
        out["dd_" + k] = cls.get(k, 0)
    return out


def main():
    data, dnadiff, out = sys.argv[1], sys.argv[2], sys.argv[3]
    rows = []
    for label, acc_a, acc_b in PAIRS:
        r = compare_pair(data, dnadiff, acc_a, acc_b)
        r.update({"pair": label, "a": acc_a, "b": acc_b})
        rows.append(r)
        print(label, r, flush=True)
    cols = ["pair", "a", "b"] + sorted({k for r in rows for k in r} - {"pair", "a", "b"})
    with open(f"{out}/dnadiff_compare.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    L = ["# Exact CAST and R2 against MUMmer dnadiff", "",
         "Written by `compare_dnadiff.py`. dnadiff substitutions are from the 1-to-1 "
         "alignment in uniquely aligned sequence.", "",
         "| Pair | dnadiff subs | at shared sites (exact agrees) | in R2 brackets "
         "| R2 bracket count equal / brackets | R2 over, under | unresolved | "
         "no bracket or end | exact calls not in dnadiff |",
         "|---|---:|---|---:|---|---|---:|---:|---:|"]
    for r in rows:
        unres = sum(r[k] for k in r if k.startswith("dd_unresolved_"))
        site = r["dd_site_agree"] + r["dd_site_CAST_match"] + r["dd_site_other_B_position"]
        L.append(f"| {r['pair']} | {r['dnadiff_subs']:,} | {site:,} ({r['dd_site_agree']:,}) "
                 f"| {r['dd_bracket']:,} | {r['brackets_equal_count']:,} / "
                 f"{r['brackets_with_subs']:,} | {r['R2_subs_over_dnadiff']:,}, "
                 f"{r['R2_subs_under_dnadiff']:,} | {unres:,} | "
                 f"{r['dd_no_bracket'] + r['dd_end']:,} | "
                 f"{r['exact_mismatch_not_in_dnadiff']:,} |")
    with open(f"{out}/dnadiff_compare.md", "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

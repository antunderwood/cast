"""Exact CAST and R2 bracket alignment on public closed bacterial genomes.

Usage:
  python3 -I real_pairs.py DATA results/

DATA holds one folder per accession, DATA/<acc>/<acc>.fa, one record per file, as the
download command in README.md "Reproduce" writes them. Chromosomes only: the pairs
below leave plasmids out.

For each pair the script writes:
1. exact CAST (SPEC 3) and R2, with how the R2 brackets resolved;
2. the recombination filter values: SPEC 4 with record 0002 (union of both orders),
   F1 (two-way windows cut at contig ends) and F2 (F1 plus a re-estimated rate);
3. two checks on real data: the swapped pair (B, A), and A against B
   reverse-complemented, must give the same values as (A, B).

There is no truth here. The comparison with MUMmer dnadiff is a separate step.
Uses 2 worker processes.
"""
import hashlib
import multiprocessing as mp
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rescue as R  # noqa: E402
import cast  # noqa: E402

PAIRS = [  # (label, A, B)
    ("M. tuberculosis H37Rv vs H37Ra", "NC_000962.3", "NC_009525.1"),
    ("M. tuberculosis H37Rv vs CDC1551", "NC_000962.3", "NC_002755.2"),
    ("E. coli K-12 MG1655 vs W3110", "NC_000913.3", "NC_007779.1"),
    ("S. aureus N315 vs Mu50", "NC_002745.2", "NC_002758.2"),
]
VARIANTS = ("AB", "BA", "A_rcB")
STATUSES = ("ungapped", "aligned", "long", "sv", "N", "divergent")
UNRESOLVED = ("long", "sv", "N", "divergent")
COMPL = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
CHECK_KEYS = ["exact_d", "exact_n", "R2_d", "R2_n", "R2_indel_events",
              "R2_sub_ungapped", "R2_sub_aligned", "R2_unresolved_bases",
              "exact_fd", "exact_fn", "R2_fd", "R2_fn",
              "exact_ffd", "exact_ffn", "R2_ffd", "R2_ffn",
              "exact_ifd", "exact_ifn", "R2_ifd", "R2_ifn"]

PROF = {}


def read(data, acc):
    path = os.path.join(data, acc, acc + ".fa")
    with open(path) as fh:
        head = fh.readline().rstrip("\n")[1:]
    return head, cast.read_fasta(path)


def rc(s):
    return s.translate(COMPL)[::-1]


def _profile(job):
    key, seqs = job
    return key, R.profile(seqs)


def _compare(job):
    label, acc_a, acc_b, variant = job
    if variant == "AB":
        a, b = PROF[acc_a], PROF[acc_b]
    elif variant == "BA":
        a, b = PROF[acc_b], PROF[acc_a]
    else:
        a, b = PROF[acc_a], PROF[acc_b + "_rc"]
    t = time.time()
    o = R.compare_all(a, b, tolerant=(), recomb=True, free_filter=True, detail=True)
    recs = o.pop("_R2_brackets")
    o.pop("R1_d"), o.pop("R1_n")
    for s in STATUSES:
        o.setdefault(f"R2_status_{s}", 0)
    o["R2_sub_ungapped"] = sum(r[8] for r in recs if r[7] == "ungapped")
    o["R2_sub_aligned"] = sum(r[8] for r in recs if r[7] == "aligned")
    o["R2_unresolved_bases"] = sum(max(r[11], r[12]) for r in recs if r[7] in UNRESOLVED)
    o["R2_longest_unresolved"] = max(
        [max(r[11], r[12]) for r in recs if r[7] in UNRESOLVED], default=0)
    same = [r[11] for r in recs if r[7] == "ungapped" and r[8] == 0 and r[11] == r[12]]
    o["R2_identical_brackets"] = len(same)  # same sequence in A and B between anchors
    o["R2_identical_median_gap"] = float(np.median(same)) if same else 0.0
    o["seconds"] = round(time.time() - t, 1)
    o.update({"pair": label, "variant": variant, "a": acc_a, "b": acc_b})
    return o


def main():
    data, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    accs = sorted({x for _, a, b in PAIRS for x in (a, b)})
    rc_accs = sorted({b for _, _, b in PAIRS})
    inputs, jobs = [], []
    for acc in accs:
        head, seqs = read(data, acc)
        seq = "".join(seqs).upper()
        acgt = sum(seq.count(c) for c in "ACGT")
        inputs.append((acc, head, len(seqs), len(seq), len(seq) - acgt,
                       hashlib.sha256(seq.encode()).hexdigest()))
        jobs.append((acc, seqs))
        if acc in rc_accs:
            jobs.append((acc + "_rc", [rc(s) for s in seqs][::-1]))
    with mp.get_context("fork").Pool(2) as pool:
        for k, p in pool.map(_profile, jobs):
            PROF[k] = p
    print(f"profiles: {len(PROF)} in {time.time() - t0:.0f} s", flush=True)
    with open(f"{out}/real_pairs_inputs.tsv", "w") as fh:
        fh.write("accession\tdescription\trecords\tlength\tnon_ACGT\tsha256_upper_seq\tsingle_copy_sites\n")
        for acc, head, nrec, ln, nonacgt, sha in inputs:
            desc = head.split(" ", 1)[1] if " " in head else ""
            fh.write(f"{acc}\t{desc}\t{nrec}\t{ln}\t{nonacgt}\t{sha}\t{len(PROF[acc]['key'])}\n")

    cjobs = [(lab, a, b, v) for lab, a, b in PAIRS for v in VARIANTS]
    with mp.get_context("fork").Pool(2) as pool:
        rows = pool.map(_compare, cjobs, chunksize=1)
    lens = {acc: ln for acc, _, _, ln, _, _ in inputs}
    for r in rows:
        r["len_a"], r["len_b"] = lens[r["a"]], lens[r["b"]]
    ab = {r["pair"]: r for r in rows if r["variant"] == "AB"}
    for r in rows:
        r["differs_from_AB"] = ",".join(
            k for k in CHECK_KEYS if r[k] != ab[r["pair"]][k]) or "none"
    first = ["pair", "variant", "a", "b", "len_a", "len_b"]
    cols = first + sorted({k for r in rows for k in r} - set(first) - {"differs_from_AB"}) + \
        ["differs_from_AB"]
    with open(f"{out}/real_pairs.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    write_md(f"{out}/real_pairs.md", rows, inputs)
    print(f"pairs: {len(rows)} comparisons in {time.time() - t0:.0f} s", flush=True)


def write_md(path, rows, inputs):
    ab = [r for r in rows if r["variant"] == "AB"]
    L = ["# Exact CAST and R2 on public closed genomes", "",
         "Written by `real_pairs.py`. Chromosomes only. No truth: compare with MUMmer "
         "dnadiff before any claim about accuracy.", "",
         "## Inputs", "",
         "| Accession | Description | Length (bp) | Non-ACGT | Single-copy sites |",
         "|---|---|---:|---:|---:|"]
    for acc, head, _, ln, nonacgt, _ in inputs:
        desc = head.split(" ", 1)[1] if " " in head else ""
        L.append(f"| {acc} | {desc} | {ln:,} | {nonacgt:,} | "
                 f"{len(PROF[acc]['key']):,} |")
    L += ["", "## Unfiltered values, (A, B) order", "",
          "| Pair | exact n | exact d | R2 n | R2 d | added by R2 (ungapped, gapped) "
          "| indel events | unresolved brackets | unresolved bases |",
          "|---|---:|---:|---:|---:|---|---:|---:|---:|"]
    for r in ab:
        unres = sum(r[f"R2_status_{s}"] for s in UNRESOLVED)
        L.append(f"| {r['pair']} | {r['exact_n']:,} | {r['exact_d']:,} | {r['R2_n']:,} | "
                 f"{r['R2_d']:,} | {r['R2_d'] - r['exact_d']:,} ({r['R2_sub_ungapped']:,}, "
                 f"{r['R2_sub_aligned']:,}) | {r['R2_indel_events']:,} | {unres:,} | "
                 f"{r['R2_unresolved_bases']:,} |")
    L += ["", "Unresolved brackets by reason (long: gap over 1,000 bp; sv: length "
          "difference over 50 bp; N: ambiguous base; divergent: over 20% substitutions):", "",
          "| Pair | ungapped | gapped | long | sv | N | divergent | longest unresolved (bp) "
          "| same sequence in A and B (median gap, bp) |",
          "|---|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in ab:
        L.append(f"| {r['pair']} | " + " | ".join(
            f"{r[f'R2_status_{s}']:,}" for s in STATUSES) +
            f" | {r['R2_longest_unresolved']:,} | {r['R2_identical_brackets']:,} "
            f"({r['R2_identical_median_gap']:g}) |")
    L += ["", "## Filtered d (n), (A, B) order", "",
          "| Pair | exact SPEC 4 (0002) | exact F1 | exact F2 | R2 SPEC 4 (0002) | R2 F1 "
          "| R2 F2 |", "|---|---:|---:|---:|---:|---:|---:|"]
    for r in ab:
        L.append(f"| {r['pair']} | {r['exact_fd']:,} ({r['exact_fn']:,}) | "
                 f"{r['exact_ffd']:,} ({r['exact_ffn']:,}) | {r['exact_ifd']:,} "
                 f"({r['exact_ifn']:,}) | {r['R2_fd']:,} ({r['R2_fn']:,}) | "
                 f"{r['R2_ffd']:,} ({r['R2_ffn']:,}) | {r['R2_ifd']:,} ({r['R2_ifn']:,}) |")
    L += ["", "## Checks: swapped pair and B reverse-complemented", "",
          "Keys that differ from the (A, B) value (`none` = all of: "
          + ", ".join(CHECK_KEYS) + ").", "",
          "| Pair | (B, A) | (A, reverse complement of B) |", "|---|---|---|"]
    for r in ab:
        ba = next(x for x in rows if x["pair"] == r["pair"] and x["variant"] == "BA")
        rb = next(x for x in rows if x["pair"] == r["pair"] and x["variant"] == "A_rcB")
        L.append(f"| {r['pair']} | {ba['differs_from_AB']} | {rb['differs_from_AB']} |")
    L += ["", "Run time per comparison (s): " + ", ".join(
        f"{r['pair']} {r['variant']} {r['seconds']}" for r in rows), ""]
    with open(path, "w") as fh:
        fh.write("\n".join(L))


if __name__ == "__main__":
    main()

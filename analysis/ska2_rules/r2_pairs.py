"""Bracket alignment (record 0009, R2 prototype) on pairs of masked assemblies.

Usage: python3 r2_pairs.py PAIRS_TSV MASKED_DIR ASM_DIR OUT_PREFIX [WORKERS]

PAIRS_TSV: a, b per line (header line first). MASKED_DIR holds
<acc>.masked.fa.gz (analysis/phe_replay/mask_one.sh with KEEP_MASKED=1);
ASM_DIR holds the unmasked <acc>.fna.gz, for the copy count of SPEC 2.3.
Uses analysis/flank_rescue/rescue.py unchanged (Python prototype, not the
Rust implementation). Writes:
  OUT_PREFIX.pairs.tsv     a, b, exact_d, exact_n, R2_d, R2_n, R2_indel_events,
                           added_ungapped, added_ungapped_with_N, added_aligned,
                           brackets, unresolved
  OUT_PREFIX.brackets.tsv  every resolved bracket with one or more substitutions:
                           a, b, status, subs, gap events, gap length in A and B,
                           holds a masked base (N), contig and positions in A.
As in SPEC 2.3, copies are counted in the unmasked assembly (the prototype
alone would count them after the mask). Window filters for non-ACGT bases and
palindromes follow the prototype; they can differ from `cast` at a few sites,
so exact_d is checked against `cast dist` d. The added counts
(R2 minus exact) are what this script measures. Profiles are cached per worker.
"""
import gzip
import os
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "flank_rescue"))
import rescue as R  # noqa: E402
import numpy as np  # noqa: E402

CACHE = {}
DIR = None
ASM = None


def read(acc, unmasked=False):
    path = os.path.join(ASM, acc + ".fna.gz") if unmasked else os.path.join(DIR, acc + ".masked.fa.gz")
    seqs, cur = [], []
    for line in gzip.open(path, "rt"):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur).upper())
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur).upper())
    return seqs


CACHE_DIR = os.environ.get("R2_CACHE")


def prof(acc):
    if acc not in CACHE and CACHE_DIR and os.path.exists(os.path.join(CACHE_DIR, acc + ".npz")):
        z = np.load(os.path.join(CACHE_DIR, acc + ".npz"))
        off = z["off"]
        p = {k: z[k] for k in ("key", "base", "pos", "ctg", "strand")}
        p["codes"] = [z["codes"][off[i]:off[i + 1]] for i in range(len(off) - 1)]
        if len(CACHE) >= 2:
            CACHE.pop(next(iter(CACHE)))
        CACHE[acc] = p
    if acc not in CACHE:
        if len(CACHE) >= 2:
            CACHE.pop(next(iter(CACHE)))
        p = R.profile(read(acc))
        # SPEC 2.3: copies are counted in the assembly before the mask.
        keys = np.concatenate([R.split_kmers_stranded(R.encode(c))[0] for c in read(acc, True)])
        u, cnt = np.unique(keys, return_counts=True)
        keep = ~np.isin(p["key"], u[cnt > 1])
        for k in ("key", "base", "pos", "ctg", "strand"):
            p[k] = p[k][keep]
        CACHE[acc] = p
        if CACHE_DIR:
            off = np.cumsum([0] + [len(c) for c in p["codes"]])
            tmp = os.path.join(CACHE_DIR, acc + ".tmp.npz")
            np.savez(tmp, off=off, codes=np.concatenate(p["codes"]),
                     **{k: p[k] for k in ("key", "base", "pos", "ctg", "strand")})
            os.replace(tmp, os.path.join(CACHE_DIR, acc + ".npz"))
    return CACHE[acc]


def one(job):
    a, b = job
    A, B = prof(a), prof(b)
    ia, ib, mism = R.exact(A, B)
    brs = R.brackets(A, B, ia, ib)
    tot, status, _rows, recs = R.bracket_rescue(A, B, ia, ib, allow_dp=True, brs=brs, detail=True)
    add_u = add_un = add_a = 0
    out = []
    for r in recs:
        ca, pa0, pa1, cb, pb0, pb1, rel, st, subs, aligned, events, la, lb = r
        if st not in ("ungapped", "aligned") or subs == 0:
            continue
        ga = A["codes"][ca][pa0 + 1:pa1]
        gb = R.gap_seqs(A, B, r[:7])[1]
        hasn = int((ga == 255).any() or (gb == 255).any())
        if st == "ungapped":
            add_u += subs
            add_un += subs * hasn
        else:
            add_a += subs
        out.append((a, b, st, subs, events, la, lb, hasn, ca, pa0, pa1))
    unres = sum(v for k, v in status.items() if k not in ("ungapped", "aligned"))
    row = (a, b, int(mism.sum()), len(ia), int(mism.sum()) + tot["d"], len(ia) + tot["n"],
           tot["indel_events"], add_u, add_un, add_a, tot["brackets"], unres)
    return row, out


def main(pairs, d, asm, prefix, workers=4):
    global DIR, ASM
    DIR, ASM = d, asm
    jobs = [tuple(l.split("\t")[:2]) for l in open(pairs).read().splitlines()[1:]]
    # Group jobs by first genome so each worker reuses its cached profile.
    jobs.sort()
    chunks = [jobs[i::int(workers)] for i in range(int(workers))]
    with Pool(int(workers)) as p, open(prefix + ".pairs.tsv", "w") as fp, \
            open(prefix + ".brackets.tsv", "w") as fb:
        fp.write("a\tb\texact_d\texact_n\tR2_d\tR2_n\tR2_indel_events\tadded_ungapped\t"
                 "added_ungapped_with_N\tadded_aligned\tbrackets\tunresolved\n")
        fb.write("a\tb\tstatus\tsubs\tgap_events\tlen_a\tlen_b\thas_N\tcontig_a\tstart_a\tend_a\n")
        for row, out in p.imap(one, [j for c in chunks for j in c], chunksize=8):
            fp.write("\t".join(map(str, row)) + "\n")
            for o in out:
                fb.write("\t".join(map(str, o)) + "\n")
            fp.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])

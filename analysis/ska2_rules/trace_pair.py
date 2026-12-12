"""Why does SKA2 count a SNP that CAST does not? Trace one pair.

Usage: python3 -I trace_pair.py SKA_NK_TXT FASTA_A FASTA_B
SKA_NK_TXT: `ska nk --full-info` of a 2-sample .skf (A then B).
For every split k-mer where both samples carry an unambiguous, different
middle base (a SKA2 SNP), prints the flanks' copy number in each assembly
(both strands, overlapping matches) and the distance to the nearest contig end.
CAST counts the SNP only if the flanks occur once in each assembly.
"""
import gzip
import re
import sys

COMP = str.maketrans("ACGT", "TGCA")


def read(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, cur = [], []
    for line in op(path, "rt"):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur).upper())
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur).upper())
    return seqs


def hits(seqs, left, right):
    pat = re.compile("(?=" + left + "[ACGTN]" + right + ")")
    out = []
    for i, s in enumerate(seqs):
        for m in pat.finditer(s):
            out.append((i, m.start(), len(s)))
    return out


def main(nk, fa, fb):
    lines = open(nk).read().splitlines()
    body = lines[lines.index("") + 1:]
    A, B = read(fa), read(fb)
    print("left\tright\tbase_a\tbase_b\tcopies_a\tcopies_b\tend_dist_a\tend_dist_b")
    for l in body:
        if not l:
            continue
        left, right, mids = l[:15], l[16:31], l[32:].split(",")
        if len(mids) != 2 or mids[0] == mids[1] or not all(m in "ACGT" for m in mids):
            continue
        rl, rr = right.translate(COMP)[::-1], left.translate(COMP)[::-1]
        ha = hits(A, left, right) + hits(A, rl, rr)
        hb = hits(B, left, right) + hits(B, rl, rr)
        ed = lambda h: min((min(p, n - p - 31) for _, p, n in h), default="NA")
        print(f"{left}\t{right}\t{mids[0]}\t{mids[1]}\t{len(ha)}\t{len(hb)}\t{ed(ha)}\t{ed(hb)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])

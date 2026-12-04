"""Emulate a conventional reference-based pipeline from assemblies (snippy-ctg/CSP2-like):
align contigs to a reference with minimap2 (asm10), call bases per reference position
from the cs tag, mask positions covered by >1 alignment, then pairwise SNP distance =
positions called in both isolates that differ."""
import numpy as np, mappy
from cast import read_fasta

LUT = np.frombuffer(b"ACGT", np.uint8)


def call(ref_seq, asm_path, aligner):
    L = len(ref_seq)
    calls = np.zeros(L, np.uint8)  # 0 = no call, else ASCII base
    cov = np.zeros(L, np.uint8)
    ref_b = np.frombuffer(ref_seq.encode(), np.uint8)
    for q in read_fasta(asm_path):
        for h in aligner.map(q, cs=True):
            if not h.is_primary or h.mapq < 5:
                continue
            rpos = h.r_st
            cs = h.cs
            i = 0
            while i < len(cs):
                op = cs[i]; j = i + 1
                while j < len(cs) and cs[j] not in ":*+-":
                    j += 1
                tok = cs[i + 1:j]
                if op == ":":
                    n = int(tok)
                    calls[rpos:rpos + n] = ref_b[rpos:rpos + n]
                    cov[rpos:rpos + n] += 1
                    rpos += n
                elif op == "*":
                    calls[rpos] = ord(tok[1].upper()); cov[rpos] += 1; rpos += 1
                elif op == "-":
                    rpos += len(tok)
                i = j
    calls[cov != 1] = 0
    return calls


def pair_dist(ca, cb):
    both = (ca > 0) & (cb > 0)
    return int((both & (ca != cb)).sum()), int(both.sum())

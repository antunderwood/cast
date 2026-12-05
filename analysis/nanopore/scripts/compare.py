"""Profile and compare assemblies for the CAST Nanopore check.

Uses poc/cast.py (unchanged) as the profile builder. Writes per-isolate rows:
d, n, profile sizes, shared site fraction and grade, for masked and unmasked inputs.
Also writes the sequence context of each ONT or Illumina allele that differs from truth.
Usage: compare.py WORK_DIR OUT_DIR ISOLATE [ISOLATE ...]
"""
import os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../poc"))
import numpy as np
import cast

work, out, isolates = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(out, exist_ok=True)
PAIRS = [("ill", "truth"), ("ont100", "truth"), ("ont30", "truth"), ("ont100", "ill"), ("ont30", "ill")]

def grade(d):
    return "good" if d <= 2 else ("grey" if d <= 5 else "fail")

def ctx(seqs, ci, p, w=10):
    s = seqs[ci]; return s[max(0, p - w):p + w + 1]

def max_hp(s):
    return max(len(m.group(0)) for m in re.finditer(r"(.)\1*", s)) if s else 0

comp = open(os.path.join(out, "comparisons.tsv"), "w")
comp.write("isolate\tmask\tA\tB\tsites_A\tsites_B\tn\td\tshared_frac\trecovery_B\tgrade\n")
errs = open(os.path.join(out, "errors.tsv"), "w")
errs.write("isolate\tmask\tA\tB\tctg_B\tpos_B\tallele_A\tallele_B\tcontext_B_21bp\tdcm_CCWGG\tmax_homopolymer_21bp\n")
for iso in isolates:
    d = os.path.join(work, iso)
    for mask in ("mask", "uniqfirst", "uniqfirst_ref", "nomask"):
        # mask: literal PoC order (mask, then single-copy test on the masked sequence).
        # uniqfirst: single-copy test on the unmasked assembly, then drop sites whose window holds a masked base.
        # uniqfirst_ref: as uniqfirst, but the mask also removes bases where < 90% of reads carry the assembly base.
        # nomask: unmasked assembly.
        files = {"truth": os.path.join(d, "truth.fa")}
        for arm in ("ill", "ont100", "ont30"):
            f = os.path.join(d, f"{arm}.{'mask' if mask == 'mask' else 'asm'}.fa")
            if os.path.exists(f): files[arm] = f
        prof = {k: cast.profile(v) for k, v in files.items()}
        if mask in ("uniqfirst", "uniqfirst_ref"):
            for arm in list(prof):
                if arm == "truth": continue
                p = prof[arm]
                ok = set()
                for ci, sq in enumerate(cast.read_fasta(os.path.join(d, f"{arm}.{'mask' if mask == 'uniqfirst' else 'maskref'}.fa"))):
                    ok.update((ci, int(x)) for x in cast.split_kmers(sq)[2])
                keep = np.array([(int(c), int(q)) in ok for c, q in zip(p["ctg"], p["pos"])], bool)
                prof[arm] = {k: v[keep] for k, v in p.items()}
        seqs = {k: cast.read_fasta(v) for k, v in files.items()}
        for a, b in PAIRS:
            if a not in prof or b not in prof: continue
            pa, pb = prof[a], prof[b]
            common, ia, ib, mism = cast.compare(pa, pb)
            n, dd = len(common), int(mism.sum())
            frac = n / min(len(pa["key"]), len(pb["key"]))
            comp.write(f"{iso}\t{mask}\t{a}\t{b}\t{len(pa['key'])}\t{len(pb['key'])}\t{n}\t{dd}\t{frac:.4f}\t{n / len(pb['key']):.4f}\t{grade(dd)}\n")
            for i, j in zip(ia[mism], ib[mism]):
                c = ctx(seqs[b], int(pb["ctg"][j]), int(pb["pos"][j]))
                dcm = bool(re.search(r"CC[AT]GG", c[6:15]))
                errs.write(f"{iso}\t{mask}\t{a}\t{b}\t{int(pb['ctg'][j])}\t{int(pb['pos'][j])}\t{'ACGT'[pa['base'][i]]}\t{'ACGT'[pb['base'][j]]}\t{c}\t{dcm}\t{max_hp(c)}\n")
        comp.flush(); errs.flush()

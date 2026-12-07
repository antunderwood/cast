"""Rebuild the hand-designed milestone 1 test assemblies a.fa, b.fa and c.fa.

Run from the repository root:

    python3 tests/test-files/m1/make_test_files.py

The output is fixed: a seeded random backbone, then each feature is written at a
position chosen by hand. README.md in this folder lists every feature and why it
is there. Standard library only, so the files do not depend on a numpy version.
"""
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def wrap(seq, width):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def build():
    rng = random.Random(20261207)
    c1 = list("".join(rng.choice("ACGT") for _ in range(170)))
    c2 = list("".join(rng.choice("ACGT") for _ in range(140)))

    # Palindromic window: right flank = reverse complement of left flank.
    # Centre at contig 1 offset 95 (window 80..110). Strand cannot be decided.
    left = "".join(c1[80:95])
    c1[80:111] = list(left + "A" + rc(left))

    # Duplicated 31-mer D: forward in contig 1 (offsets 125..155) and
    # reverse-complemented in contig 2 (offsets 10..40). Every window that lies
    # wholly inside D has its identifier twice in the genome, so the
    # single-copy filter removes both copies.
    d = "".join(c1[125:156])
    c2[10:41] = list(rc(d))

    # Ambiguous bases in contig 2: N at offset 85, IUPAC R at offset 125.
    c2[85] = "N"
    c2[125] = "R"

    a1 = "".join(c1)
    # Soft-masked stretch: contig 1 offsets 20..45 in lowercase in a.fa only.
    a1 = a1[:20] + a1[20:46].lower() + a1[46:]
    a2 = "".join(c2)

    # b.fa: same genome with 2 substitutions, all uppercase, contigs in the
    # other order, and contig 2 given as its reverse complement.
    b1 = list(a1.upper())
    b2 = list(a2)
    snp1, snp2 = 60, 60  # contig 1 offset 60 and contig 2 offset 60
    b1[snp1] = {"A": "G", "C": "T", "G": "A", "T": "C"}[b1[snp1]]
    b2[snp2] = {"A": "C", "C": "A", "G": "T", "T": "G"}[b2[snp2]]
    b1, b2 = "".join(b1), "".join(b2)

    a = f">a_c1\n{wrap(a1, 70)}\n>a_c2\n{wrap(a2, 70)}\n"
    b = f">b_c2_rc\n{wrap(rc(b2), 60)}\n>b_c1\n{wrap(b1, 60)}\n"
    return a, b


def build_c():
    """c.fa: repeats where one copy has an ambiguous middle base (record 0007).

    Two 31-mers each occur twice on one contig, same strand. In the second copy
    the middle base is N (repeat D) or R (repeat E). The flanks of that copy are
    clean, so its site identifier exists. SPEC 2.3 counts it, so both copies
    leave the profile. The PoC does not count it and keeps the first copy.
    """
    rng = random.Random(20261208)
    c = list("".join(rng.choice("ACGT") for _ in range(220)))
    c[80:111] = c[10:41]      # repeat D: copy 1 offsets 10..40, copy 2 offsets 80..110
    c[95] = "N"               # middle base of copy 2
    c[180:211] = c[130:161]   # repeat E: copy 1 offsets 130..160, copy 2 offsets 180..210
    c[195] = "R"              # middle base of copy 2
    return f">c_c1\n{wrap(''.join(c), 70)}\n"


if __name__ == "__main__":
    a, b = build()
    (HERE / "a.fa").write_text(a)
    (HERE / "b.fa").write_text(b)
    (HERE / "c.fa").write_text(build_c())
    print("wrote a.fa, b.fa and c.fa in", HERE)

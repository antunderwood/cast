"""Write the hand-designed mask test files of tests/test-files/outbreak/ (issue 83).

Usage: python3 tests/test-files/outbreak/make_pileup.py tests/test-files/outbreak

Writes:
  asm.fa          2 contigs, 36 bases (ctg1 30 bases on 2 lines, ctg2 6 bases in lowercase)
  asm.pileup      the text samtools mpileup -a -B -q 1 -Q 0 -d 0 would write for the reads below
  asm.q20.pileup  the same reads as samtools mpileup -Q 20 would write them (bases with base
                  quality under 20 left out), only for the cross-check with the awk rule of
                  analysis/phe_replay/mixcheck.sh

Each position is a list of read groups (kind, count, base quality). The expected mask and
mixture result of each position is worked out by hand in README.md, not by this script.
"""
import sys
from pathlib import Path

CTG1 = "ACGTTGCAACGGTACCATGNAGCTAGGTCA"  # position 20 is N
CTG2 = "acgtac"


def alt_of(ref):
    return "A" if ref.upper() in "TN" else "T"


# kind: R = read carries the assembly base, X = a different base, D = deletion ('*').
# Optional 4th item: list of literal entries that replace the generated ones (marks).
POS = {
    ("ctg1", 1): [("R", 30, 30)],
    ("ctg1", 2): [],
    ("ctg1", 3): [("R", 9, 30)],
    ("ctg1", 4): [("R", 10, 30)],
    ("ctg1", 5): [("R", 9, 30), ("X", 1, 30)],
    ("ctg1", 6): [("R", 8, 30), ("X", 2, 30)],
    ("ctg1", 7): [("X", 25, 30)],
    ("ctg1", 8): [("R", 15, 30), ("X", 15, 30)],
    ("ctg1", 9): [("R", 81, 30), ("X", 19, 30)],
    ("ctg1", 10): [("R", 80, 30), ("X", 20, 30)],
    ("ctg1", 11): [("R", 20, 30), ("X", 80, 30)],
    ("ctg1", 12): [("R", 19, 30), ("X", 81, 30)],
    ("ctg1", 13): [("R", 20, 30), ("X", 10, 10)],
    ("ctg1", 14): [("R", 16, 30), ("X", 4, 20), ("X", 5, 19)],
    ("ctg1", 15): [("R", 15, 30), ("X", 4, 30), ("X", 3, 5)],
    ("ctg1", 16): [("R", 20, 30), ("D", 3, 30)],
    # read starts (^ plus a mapping quality character, which can be any character)
    # and read ends ($); 12 reads, all carry the assembly base
    ("ctg1", 17): [("R", 12, 30, ["^].", "^+,", "^$.", ".$", ",$", "^5.$", "^^.", ",", ".", ",", ".", ","])],
    # insertion and deletion marks after a read (+2AC, -3GGT, +12...): their bases are not reads;
    # 9 reads carry the assembly base T and 1 read carries A
    ("ctg1", 18): [
        ("R", 9, 30, [".+2AC", ",+2ac", ".+2AC", ".-3GGT", ",-3ggt", ".+12ACGTACGTACGT", ".", ",", "."]),
        ("X", 1, 30),
    ],
    ("ctg1", 19): [("R", 12, 30, [","] * 12), ("X", 2, 30, ["t", "t"])],
    ("ctg1", 20): [("X", 15, 30)],
    **{("ctg1", p): [("R", 20, 30)] for p in range(21, 26)},
    **{("ctg1", p): [("R", 12, 30)] for p in range(26, 31)},
    ("ctg2", 1): [("R", 20, 30)],
    ("ctg2", 2): [("R", 10, 30), ("X", 10, 30)],
    ("ctg2", 3): [],
    ("ctg2", 4): [("R", 12, 30)],
    ("ctg2", 5): [("R", 12, 30)],
    ("ctg2", 6): [("R", 30, 30)],
}


def entries(ref, groups, min_q):
    """(bases, quals) strings for one position, keeping reads with quality >= min_q."""
    bases, quals = [], []
    for g in groups:
        kind, count, q = g[:3]
        if len(g) == 4:
            items = g[3]
        elif kind == "R":
            items = ["." if i % 2 == 0 else "," for i in range(count)]
        elif kind == "X":
            a = alt_of(ref)
            items = [a if i % 2 == 0 else a.lower() for i in range(count)]
        else:
            items = ["*"] * count
        assert len(items) == count
        for it in items:
            if q >= min_q:
                bases.append(it)
                quals.append(chr(q + 33))
    return "".join(bases), "".join(quals)


def pileup(min_q):
    lines = []
    for name, seq in (("ctg1", CTG1), ("ctg2", CTG2)):
        for p in range(1, len(seq) + 1):
            ref = seq[p - 1].upper()
            b, q = entries(ref, POS[(name, p)], min_q)
            if not b:
                lines.append(f"{name}\t{p}\t{ref}\t0\t*\t*\n")
            else:
                lines.append(f"{name}\t{p}\t{ref}\t{len(q)}\t{b}\t{q}\n")
    return "".join(lines)


def main(out):
    out = Path(out)
    assert len(POS) == len(CTG1) + len(CTG2)
    (out / "asm.fa").write_text(f">ctg1 hand-built\n{CTG1[:20]}\n{CTG1[20:]}\n>ctg2\n{CTG2}\n")
    (out / "asm.pileup").write_text(pileup(0))
    (out / "asm.q20.pileup").write_text(pileup(20))


if __name__ == "__main__":
    main(sys.argv[1])

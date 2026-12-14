"""Write TEST_M, the hand-built 50:50 mixed genome of issue 85 (record 0017).

Usage: python3 make_mixed_genome.py OUT_DIR

TEST_M is what the read mask (SPEC 7.2) leaves of a 50:50 mix of two genomes of
the milestone 4 set (tests/test-files/m4): TEST_J (lineage A) and TEST_B
(lineage B, 400 SNPs from A). At a position where J and B carry the same base,
every read agrees and the base is kept. At a position where they differ, half
the reads carry each base, so under 90% of the reads carry the assembly base
and the mask sets the base to N. Thus TEST_M is the base sequence of the m4 set
with:

- the next base at slots 0, 600 and 900 (both J and B carry them);
- N at the other 397 slots of B (B carries them, J does not);
- N at the 20 positions of J's dense block, 48,200 to 48,580 (J carries them,
  B does not).

The m4 generator makes the base sequence, the slot sets and J's block; this
script imports it and takes no random draws of its own. It does not import or
run cast.

Python standard library only; the output is the same on every platform.
"""

import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "m4"))
import make_name_genomes as m4  # noqa: E402


def mixed_genome():
    g = m4.genomes()
    j_seq, j_slots = g["TEST_J"]
    b_seq, b_slots = g["TEST_B"]
    assert set(j_slots) <= set(b_slots), "J's 3 slots are B's"
    out = []
    differ = 0
    for x, y in zip(j_seq, b_seq):
        if x == y:
            out.append(x)
        else:
            out.append("N")
            differ += 1
    # 397 slots of B that J lacks, and the 20 positions of J's block.
    assert differ == 397 + 20, differ
    return "".join(out)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    seq = mixed_genome()
    body = ">TEST_M\n" + "\n".join(seq[i:i + 80] for i in range(0, m4.L, 80)) + "\n"
    # mtime=0 keeps the gzip bytes the same on every run.
    with open(out / "TEST_M.fa.gz", "wb") as fh:
        fh.write(gzip.compress(body.encode(), mtime=0))


if __name__ == "__main__":
    main()

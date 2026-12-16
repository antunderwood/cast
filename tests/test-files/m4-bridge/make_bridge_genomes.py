"""Write the 4 hand-built genomes of the bridge test of issue 102.

Usage: python3 make_bridge_genomes.py OUT_DIR

Every genome is one random 60,000 base sequence (seed 20261216) with
substitutions at chosen "slots": positions 100 + 40 * i. Slots are 40 bases
apart, so no 31-base window holds two substitutions, each substitution adds
exactly 1 to d between two genomes that differ there, and the recombination
filter removes none. d between two genomes is the size of the symmetric
difference of their slot sets (README.md has the table).

P is 10 slots: i = 0, 100, ..., 900.
X has no slot. Y has all of P. Z has 5 of P (i = 0, 200, 400, 600, 800).
W has P without i = 100.
So d(X,Y) = 10, d(X,Z) = 5, d(Y,Z) = 5, d(Y,W) = 1, d(Z,W) = 4, d(X,W) = 9.

Python standard library only; the output is the same on every platform.
"""

import gzip
import random
import sys
from pathlib import Path

L = 60_000
BASES = "ACGT"
P = [100 * k for k in range(10)]
SETS = {
    "X": [],
    "Y": P,
    "Z": P[0::2],
    "W": [i for i in P if i != 100],
}


def genomes():
    rng = random.Random(20261216)
    base = [rng.choice(BASES) for _ in range(L)]
    out = {}
    for name, slots in SETS.items():
        seq = list(base)
        for i in slots:
            p = 100 + 40 * i
            seq[p] = BASES[(BASES.index(seq[p]) + 1) % 4]
        out[f"BR_{name}"] = "".join(seq)
    return out


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name, seq in genomes().items():
        body = f">{name}\n" + "\n".join(seq[i:i + 80] for i in range(0, L, 80)) + "\n"
        # mtime=0 keeps the gzip bytes the same on every run.
        with open(out / f"{name}.fa.gz", "wb") as fh:
            fh.write(gzip.compress(body.encode(), mtime=0))


if __name__ == "__main__":
    main()

"""Triples (A, B, F) for the exclusion geometry study.

Usage: python3 -I triples.py WORK_DIR/<species>

Pairs: every ordered pair with filtered d <= 100 (close at some level), plus
1,000 ordered pairs with filtered d > 60 and 1,000 with filtered d > 210, drawn
with random.Random(20261211) (far pairs, for power). F: the founders of B under
the leader rule, other than A and B (as analyse.py). Writes triples.tsv.
"""
import os
import random
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "stable_labels"))
import analyse  # noqa: E402
from schemes import top_down  # noqa: E402


def main(d):
    names, u, f, n = analyse.read(d)
    N = len(names)
    td = top_down(f)
    close = [(a, b) for a in range(N) for b in range(N) if a != b and f[a, b] <= 100]
    rng = random.Random(20261211)
    far60 = [(a, b) for a in range(N) for b in range(N) if a != b and f[a, b] > 60]
    far210 = [(a, b) for a in range(N) for b in range(N) if a != b and f[a, b] > 210]
    pairs = sorted(set(close) | set(rng.sample(far60, min(1000, len(far60))))
                   | set(rng.sample(far210, min(1000, len(far210)))))
    with open(os.path.join(d, "triples.tsv"), "w") as w:
        for a, b in pairs:
            for F in sorted(set(int(x) for x in td[b])):
                if F not in (a, b):
                    w.write(f"{names[a]}\t{names[b]}\t{names[F]}\n")


if __name__ == "__main__":
    main(sys.argv[1])

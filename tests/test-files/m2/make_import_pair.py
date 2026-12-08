"""Write the milestone 2 hand-built pair (issue 40): one import inside one contig.

    python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2

A is 5,000 random bases (Python `random`, seed 40). B is A with 22 substitutions:
- 2 background SNPs at offsets 300 and 3500 (0-based);
- an import of 20 SNPs at offsets 1500, 1540, ..., 2260 (40 bases apart).
Each SNP changes the base to the next one in ACGT order (A>C, C>G, G>T, T>A).
The expected values are worked out by hand in README.md.
"""

import random
import sys
from pathlib import Path

LENGTH = 5000
BACKGROUND = [300, 3500]
IMPORT = [1500 + 40 * i for i in range(20)]
NEXT = {"A": "C", "C": "G", "G": "T", "T": "A"}


def fasta(name, seq):
    lines = [seq[i : i + 60] for i in range(0, len(seq), 60)]
    return f">{name}\n" + "\n".join(lines) + "\n"


def main(out):
    rng = random.Random(40)
    a = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    b = list(a)
    for p in BACKGROUND + IMPORT:
        b[p] = NEXT[a[p]]
    out = Path(out)
    (out / "import_a.fa").write_text(fasta("contig1", a))
    (out / "import_b.fa").write_text(fasta("contig1", "".join(b)))


if __name__ == "__main__":
    main(sys.argv[1])

"""Write the milestone 2 hand-built test files (issues 40 and 41).

    python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2

A is 5,000 random bases (Python `random`, seed 40). Nothing else is random.
import_b.fa is A with 22 substitutions:
- 2 background SNPs at offsets 300 and 3500 (0-based);
- an import of 20 SNPs at offsets 1500, 1540, ..., 2260 (40 bases apart).
Each SNP changes the base to the next one in ACGT order (A>C, C>G, G>T, T>A).

Issue 41 adds, all from the same A and import_b.fa:
- cut_b.fa: import_b split at offset 1910, inside the import (2 contigs);
- reorder_b.fa: import_b split at 1480 (next to the import) and 3300, written
  in the order [3300, 5000), [1480, 3300), [0, 1480);
- rc_b.fa: the reverse complement of import_b (1 contig);
- d2_b.fa and d3_b.fa: A with 2 SNPs (2000, 2040) or 3 SNPs (2000, 2040, 2080).
The expected values are worked out by hand in README.md.
"""

import random
import sys
from pathlib import Path

LENGTH = 5000
BACKGROUND = [300, 3500]
IMPORT = [1500 + 40 * i for i in range(20)]
NEXT = {"A": "C", "C": "G", "G": "T", "T": "A"}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def fasta(name, seq):
    lines = [seq[i : i + 60] for i in range(0, len(seq), 60)]
    return f">{name}\n" + "\n".join(lines) + "\n"


def contigs(seqs):
    """One FASTA text with contigs named contig1, contig2, ... in the given order."""
    return "".join(fasta(f"contig{i + 1}", s) for i, s in enumerate(seqs))


def mutate(a, offsets):
    b = list(a)
    for p in offsets:
        b[p] = NEXT[a[p]]
    return "".join(b)


def revcomp(s):
    return "".join(COMPLEMENT[x] for x in reversed(s))


def main(out):
    rng = random.Random(40)
    a = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    b = mutate(a, BACKGROUND + IMPORT)
    out = Path(out)
    (out / "import_a.fa").write_text(fasta("contig1", a))
    (out / "import_b.fa").write_text(fasta("contig1", b))
    # Issue 41.
    (out / "cut_b.fa").write_text(contigs([b[:1910], b[1910:]]))
    (out / "reorder_b.fa").write_text(contigs([b[3300:], b[1480:3300], b[:1480]]))
    (out / "rc_b.fa").write_text(fasta("contig1", revcomp(b)))
    (out / "d2_b.fa").write_text(fasta("contig1", mutate(a, [2000, 2040])))
    (out / "d3_b.fa").write_text(fasta("contig1", mutate(a, [2000, 2040, 2080])))


if __name__ == "__main__":
    main(sys.argv[1])

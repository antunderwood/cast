"""Write the hand-built v1/v2 genomes of the migration test (issue 87).

Usage: python3 make_migrate_genomes.py OUT_DIR

The test pretends that a new spec major version (v2) gives other distances
than v1 for the same isolates. It makes the v2 profiles from other assemblies:
each assembly below stands for "what v2 sees in this isolate". The v1 and v2
profiles carry different spec version strings (the test makes them).

All genomes are the base sequence of the milestone 4 set (tests/test-files/m4,
seed 20261209) with substitutions at "slots" (positions 100 + 40 i). This
script imports the m4 generator for the base sequence and the slot positions,
and takes no random draws of its own. TEST_A (no slot) and TEST_B (every 3rd
slot) are the m4 files; this script does not write them again.

Slot sets (K7 and M8 come from slots that B does not use, so B is 400 + |set|
from each genome):

| Genome | v1 (dir v1) | v2 "up" (dir up) | v2 "low" (dir low) |
| --- | --- | --- | --- |
| K | K7[:4] | K7[:7] | K7[:2] |
| M | M8[:5] | M8[:8] | K7[:2] + M8[3:4] |
| N | M8[:4] | M8[:4] (same file as v1) | K7[:2] + M8[3:4] |

One more v1 genome, J (dir v1), for the check that the keep step reads the
filtered d: 2 of the 3 slots of the m4 J (0 and 600), without J's dense block.
Its v2 assembly is the m4 TEST_J (slots 0, 600 and 900 plus the block that the
recombination filter removes).

Python standard library only; the output is the same on every platform.
"""

import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "m4"))
import make_name_genomes as m4  # noqa: E402


def slot_sets():
    pool = [i for i in range(len(m4.SLOTS)) if i % 3 != 0]  # slots B does not use
    k7 = m4.spread(pool[0::2], 7)
    m8 = m4.spread(pool[1::2], 8)
    assert not set(k7) & set(m8)
    return {
        "v1": {"K": k7[:4], "M": m8[:5], "N": m8[:4], "J": [0, 600]},
        "up": {"K": k7[:7], "M": m8[:8]},
        "low": {"K": k7[:2], "M": k7[:2] + m8[3:4], "N": k7[:2] + m8[3:4]},
    }


def main():
    out = Path(sys.argv[1])
    base, a_slots = m4.genomes()["TEST_A"]
    assert a_slots == []
    for version, sets in slot_sets().items():
        d = out / version
        d.mkdir(parents=True, exist_ok=True)
        for name, slots in sets.items():
            seq = list(base)
            for i in slots:
                p = m4.SLOTS[i]
                seq[p] = m4.BASES[(m4.BASES.index(seq[p]) + 1) % 4]
            body = f">TEST_{name}\n" + "\n".join(
                "".join(seq[i:i + 80]) for i in range(0, m4.L, 80)) + "\n"
            # mtime=0 keeps the gzip bytes the same on every run.
            with open(d / f"TEST_{name}.fa.gz", "wb") as fh:
                fh.write(gzip.compress(body.encode(), mtime=0))


if __name__ == "__main__":
    main()

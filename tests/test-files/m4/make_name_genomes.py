"""Write the 10 hand-built genomes of the milestone 4 feedback test (issue 58).

Usage: python3 make_name_genomes.py OUT_DIR

Every genome is the same random 60,000 base sequence (seed 20261209) with
substitutions at chosen "slots": positions 100 + 40 * i, i = 0 to 1,197, all
below 48,000. Slots are 40 bases apart, so no 31-base window holds two
substitutions. Each substitution therefore adds exactly 1 to d between two
genomes that differ there, and d between two genomes is the size of the
symmetric difference of their slot sets (README.md has the table). The
substitutions of each genome are spread out, so the recombination filter
removes none of them (filtered d = d; the feedback test checks this). Genome E
has no substitution, but bases 50,000 to 58,999 are a second random sequence,
so E shares only about 85% of its sites with the others (it fails the 90% rule).
Genome I is the same sequence as H (two isolates of one clone): same profile hash.
Genome J is A plus 3 spread slots plus a dense block of 20 substitutions that the
recombination filter removes (d = 23, filtered d = 3).

Seven private isolates for `cast name assign` (issue 60) are written as
PRIV_K, PRIV_L, PRIV_M, PRIV_N, PRIV_O, PRIV_Q and PRIV_R. They take no random draws, so the 10 public genomes
are byte-identical to the ones made before they were added. K is the same
sequence as D. L is C plus 8 more slots that no public genome uses. M is A plus
55 slots that no public genome uses. N is A plus 40 unused slots. O is C plus 1
unused slot. Q is C plus J's 3 slots and J's dense block. R is A with bases
50,000 to 56,999 replaced by 7,000 random bases from a second generator (seed
20261210), so it fails the 90% rule against A, like E but with a smaller region.

Python standard library only; the output is the same on every platform.
"""

import gzip
import random
import sys
from pathlib import Path

L = 60_000
SLOTS = [100 + 40 * i for i in range(1198)]
BASES = "ACGT"


def spread(pool, k):
    """k slots from pool, evenly spaced, in pool order."""
    return [pool[(i * len(pool)) // k] for i in range(k)]


def genomes():
    rng = random.Random(20261209)
    base = [rng.choice(BASES) for _ in range(L)]
    swap = [rng.choice(BASES) for _ in range(9_000)]
    b = spread(list(range(0, 1198, 3)), 400)          # every 3rd slot
    pool = [i for i in range(1198) if i % 3 != 0]       # slots B does not use
    c = spread(pool[0::2], 30)                          # 30 slots
    rest = [i for i in pool[0::2] if i not in c]
    d_extra = spread(rest, 4)                           # D = C + 4, far apart
    h_extra = [rest[len(rest) // 8]]                    # H = C + 1
    x = spread(pool[1::2], 60)                          # F = A + 60
    g = x[:45]                                          # G = A + 45 of F's
    j = [0, 600, 900]                                   # J = A + 3 slots of B's pool
    sets = {
        "A": [], "B": b, "C": c, "D": c + d_extra, "E": [],
        "F": x, "G": g, "H": c + h_extra, "I": c + h_extra,
        "J": j,
    }
    # Private isolates (issue 60). No random draws: the public genomes above
    # do not change.
    rest2 = [i for i in rest if i not in d_extra and i not in h_extra]
    l_extra = spread(rest2, 8)                          # L = C + 8 unused slots
    rest_x = [i for i in pool[1::2] if i not in x]
    m = spread(rest_x, 55)                              # M = A + 55 unused slots
    private = {"K": c + d_extra, "L": c + l_extra, "M": m}
    # More private isolates (review of issue 60). Still no draws from rng.
    rest3 = [i for i in rest2 if i not in l_extra]
    o_extra = [rest3[1]]                                # O = C + 1 unused slot
    n_slots = spread([i for i in rest3 if i not in o_extra], 40)  # N = A + 40
    private.update({"N": n_slots, "O": c + o_extra, "Q": c + j, "R": []})
    out = {}
    for name, s in sets.items():
        seq = list(base)
        for i in s:
            p = SLOTS[i]
            seq[p] = BASES[(BASES.index(seq[p]) + 1) % 4]
        if name == "E":
            seq[50_000:59_000] = swap
        if name == "J":
            # A dense block: 20 substitutions 20 bases apart (48,200 to 48,580).
            # Each still adds 1 to d, but the recombination filter removes them.
            for p in range(48_200, 48_600, 20):
                seq[p] = BASES[(BASES.index(seq[p]) + 1) % 4]
        out[f"TEST_{name}"] = ("".join(seq), sorted(s))
    # R's own region comes from a second generator, so rng above is not touched.
    rng_r = random.Random(20261210)
    r_region = [rng_r.choice(BASES) for _ in range(7_000)]
    for name, s in private.items():
        seq = list(base)
        for i in s:
            p = SLOTS[i]
            seq[p] = BASES[(BASES.index(seq[p]) + 1) % 4]
        if name == "Q":
            # J's dense block on C: the filter removes it (as for J against A).
            for p in range(48_200, 48_600, 20):
                seq[p] = BASES[(BASES.index(seq[p]) + 1) % 4]
        if name == "R":
            # Like E, but a smaller region (7,000 bases) of other random bases.
            seq[50_000:57_000] = r_region
        out[f"PRIV_{name}"] = ("".join(seq), sorted(s))
    return out


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name, (seq, _) in genomes().items():
        body = f">{name}\n" + "\n".join(seq[i:i + 80] for i in range(0, L, 80)) + "\n"
        # mtime=0 keeps the gzip bytes the same on every run.
        with open(out / f"{name}.fa.gz", "wb") as fh:
            fh.write(gzip.compress(body.encode(), mtime=0))


if __name__ == "__main__":
    main()

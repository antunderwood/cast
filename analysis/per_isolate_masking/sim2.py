"""Simulation with known truth and many recombination imports (seed 20261221).

poc/sim.py has only 2 import events. This set has 6 clades of 14 isolates, one
outbreak per clade (0 to 8 private SNPs each) plus 4 "intermediate" isolates per
clade 20 to 60 SNPs away, and 36 import events into 24 carrier isolates. Imports
come from a donor that differs from the recipient's clade by 0.3, 1 or 3 percent in the
imported stretch (length 1.5, 4, 10 or 20 kb). Truth d(i, j) is the Hamming
distance between the two isolates' clonal genomes, before any import. Each
isolate is written as 25 contigs with its own random break points.

Usage: python3 sim2.py OUT_DIR
Writes OUT_DIR/<name>.fa, OUT_DIR/truth.tsv (a, b, truth, carrier_a, carrier_b)
and OUT_DIR/isolates.tsv (name, clade, kind, imports).
"""
import sys
from pathlib import Path

import numpy as np

L = 2_000_000
NCLADE, NOUT, NINT = 6, 10, 4
rng = np.random.default_rng(20261221)
BASES = np.frombuffer(b"ACGT", np.uint8)


def mutate(seq, n, rng):
    s = seq.copy()
    pos = rng.choice(len(s), n, replace=False)
    s[pos] = (s[pos] + rng.integers(1, 4, n, dtype=np.uint8)) % 4
    return s


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    r0 = rng.integers(0, 4, L, dtype=np.uint8)
    iso = []  # (name, clade, kind, clonal seq)
    for k in range(NCLADE):
        ck = mutate(r0, int(rng.integers(300, 3000)), rng)
        ok = mutate(ck, 20, rng)
        for i in range(NOUT):
            iso.append((f"C{k}_o{i:02d}", k, "outbreak", mutate(ok, int(rng.integers(0, 9)), rng)))
        for i in range(NINT):
            iso.append((f"C{k}_i{i:02d}", k, "intermediate", mutate(ok, int(rng.integers(20, 61)), rng)))
    n = len(iso)
    carriers = rng.choice(n, 24, replace=False)
    imports = {int(c): [] for c in carriers}
    lens = [1500, 4000, 10000, 20000]
    divs = [0.003, 0.01, 0.03]
    for e in range(36):
        c = int(carriers[e % 24])
        imports[c].append((int(rng.choice(lens)), float(rng.choice(divs))))
    # truth from the clonal genomes
    clonal = np.stack([s for _, _, _, s in iso])
    names = [x[0] for x in iso]
    truth = np.zeros((n, n), int)
    for i in range(n):
        truth[i] = (clonal != clonal[i]).sum(1)
    final = []
    desc = []
    for i, (name, clade, kind, s) in enumerate(iso):
        s = s.copy()
        d = []
        for ln, dv in imports.get(i, []):
            st = int(rng.integers(0, L - ln))
            seg = r0[st:st + ln].copy()
            nm = int(round(ln * dv))
            seg = mutate(seg, nm, rng)
            s[st:st + ln] = seg
            d.append(f"{ln}bp@{st}:{dv}")
        final.append(s)
        desc.append(";".join(d))
        cuts = np.sort(rng.choice(np.arange(1000, L - 1000), 24, replace=False))
        with open(out / f"{name}.fa", "w") as fh:
            lo = 0
            for j, hi in enumerate(list(cuts) + [L]):
                fh.write(f">{name}_c{j}\n")
                txt = BASES[s[lo:hi]].tobytes().decode()
                for p in range(0, len(txt), 80):
                    fh.write(txt[p:p + 80] + "\n")
                lo = hi
    with open(out / "isolates.tsv", "w") as fh:
        fh.write("name\tclade\tkind\timports\n")
        for (name, clade, kind, _), d in zip(iso, desc):
            fh.write(f"{name}\t{clade}\t{kind}\t{d}\n")
    carrier = np.array([bool(d) for d in desc])
    with open(out / "truth.tsv", "w") as fh:
        fh.write("a\tb\ttruth\tcarrier_a\tcarrier_b\n")
        for i in range(n):
            for j in range(i + 1, n):
                fh.write(f"{names[i]}\t{names[j]}\t{truth[i, j]}\t{int(carrier[i])}\t{int(carrier[j])}\n")
    print(n, "isolates", int(carrier.sum()), "carriers", sum(len(v) for v in imports.values()), "imports")


if __name__ == "__main__":
    main(sys.argv[1])

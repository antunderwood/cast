"""Simulate pairs of assemblies with known truth in repeats and IUPAC codes (issue 26).

Usage: python3 -I scripts/sim_repeats.py OUT_DIR

Writes one FASTA file per assembly (<pair>_A.fa, <pair>_B.fa) and truth.json into
OUT_DIR. Python standard library only, seed 20261207, so the output is the same
on every machine. This is not poc/sim.py (reference behaviour, not extended).

Genome: one 300 kb chromosome with three repeat families, placed at fixed loci:
- ISI: 1,300 bp, 6 copies, identical (a recent expansion).
- ISD: 1,300 bp, 6 copies, each with 3% substitutions from one master copy (an
  old family; most 31 bp windows in it are single-copy).
- IS2: 800 bp, 2 copies, identical.
There are no indels, so a genome position is the same locus in every isolate.

Truth (decision recorded in issue 26): a true SNP between two isolates is a locus
where their genomes carry different bases, also inside repeats. A copy is
compared with the copy at the same locus (its ortholog), not with other copies.
An IUPAC code in an assembly does not change the truth: the genome base is the
truth.

Every pair has 10 background SNPs on each side in single-copy sequence, so the
truth is 20 plus what the case adds. Cases:
  within_same         both carry the same 3 SNPs in ISI copy 2: adds 0
  between_all_copies  B carries 2 SNPs in all 6 ISI copies: adds 12
  snp_in_identical    B: 3 SNPs, each in another ISI copy, 1 in an IS2 copy: adds 4
  snp_in_diverged     B: 3 SNPs in 3 ISD copies: adds 3
  collapsed_one       as snp_in_identical; A's assembly collapses ISI and IS2
  collapsed_both      as snp_in_identical; both assemblies collapse ISI and IS2
  iupac_noise         A's assembly: 20 IUPAC codes at random single-copy loci,
                      each covering the true base and one other: adds 0
  iupac_at_snp        B: 5 more SNPs; B's assembly writes at each the IUPAC code
                      of A's base and B's base (a mixed sample): adds 5
  iupac_in_flank      B: 5 more SNPs; A's assembly has an IUPAC code 7 bp from
                      each (in the flank), covering the true base and one other:
                      adds 5
  collapsed_diverged  A's assembly collapses ISD; B's does not: adds 0. Tests a
                      collapsed copy against resolved diverged copies
  n_run_in_repeat     both carry 1 SNP in IS2 copy 1 (inherited, adds 0). A's
                      assembly has NN 5 bp from it in copy 2, B's in copy 1, so
                      each lab keeps the other copy (record 0011: a run of 2
                      ambiguous bases is not spelled out)
A collapsed family is written once, as its own contig, with the majority base of
the copies at each position; a tie gives the IUPAC code of the tied bases. The
sequence between copies stays in separate contigs.

truth.json: for each pair its case, the two assembly names, the true SNP loci
(0-based genome positions), and for each assembly its contigs as a layout. A
layout entry is ["seg", start, end] (genome[start:end]) or ["col", family,
[copy starts], length] (a collapsed copy). The scoring maps assembly positions
to genome loci with it.
"""
import json
import random
import sys
from pathlib import Path

SEED = 20261207
L = 300_000
BASES = "ACGT"
IUPAC = {frozenset(s): c for s, c in [
    ("AG", "R"), ("CT", "Y"), ("CG", "S"), ("AT", "W"), ("GT", "K"), ("AC", "M"),
    ("CGT", "B"), ("AGT", "D"), ("ACT", "H"), ("ACG", "V"),
]}
CASES = [
    ("within_same", 0), ("between_all_copies", 12), ("snp_in_identical", 4),
    ("snp_in_diverged", 3), ("collapsed_one", 4), ("collapsed_both", 4),
    ("iupac_noise", 0), ("iupac_at_snp", 5), ("iupac_in_flank", 5),
    ("collapsed_diverged", 0), ("n_run_in_repeat", 0),
]
BACKGROUND = 10


def check(ok, what):
    if not ok:
        raise SystemExit(f"sim_repeats.py: check failed: {what}")


def other_base(rng, b):
    return rng.choice([x for x in BASES if x != b])


def ancestor(rng):
    g = [rng.choice(BASES) for _ in range(L)]
    fam = {"ISI": (1300, 6), "ISD": (1300, 6), "IS2": (800, 2)}
    starts, i = {}, 0
    for name, (length, copies) in fam.items():
        master = [rng.choice(BASES) for _ in range(length)]
        starts[name] = []
        for c in range(copies):
            s = 20_000 + i * 20_000
            i += 1
            copy = list(master)
            if name == "ISD":
                for p in rng.sample(range(length), length * 3 // 100):
                    copy[p] = other_base(rng, copy[p])
            g[s:s + length] = copy
            starts[name].append(s)
    lengths = {n: v[0] for n, v in fam.items()}
    return g, starts, lengths


def repeat_mask(starts, lengths):
    """Loci inside a repeat copy or within 15 bp of one."""
    m = bytearray(L)
    for name, ss in starts.items():
        for s in ss:
            for p in range(max(0, s - 15), min(L, s + lengths[name] + 15)):
                m[p] = 1
    return m


def assembly(genome, collapse, starts, lengths, iupac):
    """Contig sequences and layout. iupac: {locus: code} written over the base."""
    seq = list(genome)
    for p, c in iupac.items():
        seq[p] = c
    cuts = sorted((s, s + lengths[n]) for n in collapse for s in starts[n])
    layout, contigs, pos = [], [], 0
    for s, e in cuts + [(L, L)]:
        if s > pos:
            layout.append(["seg", pos, s])
            contigs.append("".join(seq[pos:s]))
        pos = e
    for n in collapse:
        col = []
        for off in range(lengths[n]):
            votes = {}
            for s in starts[n]:
                votes[seq[s + off]] = votes.get(seq[s + off], 0) + 1
            top = max(votes.values())
            tied = sorted(b for b, v in votes.items() if v == top)
            check(all(b in BASES for b in tied), "IUPAC code inside a collapsed copy")
            col.append(tied[0] if len(tied) == 1 else IUPAC[frozenset(tied)])
        layout.append(["col", n, list(starts[n]), lengths[n]])
        contigs.append("".join(col))
    return contigs, layout


def main(out):
    rng = random.Random(SEED)
    anc, starts, lengths = ancestor(rng)
    mask = repeat_mask(starts, lengths)
    single = [p for p in range(100, L - 100) if not mask[p]]
    out.mkdir(parents=True, exist_ok=True)
    truth = {"seed": SEED, "genome_length": L, "repeat_starts": starts,
             "repeat_lengths": lengths, "pairs": []}
    used = set()

    def free_loci(n, pool):
        got = []
        while len(got) < n:
            p = rng.choice(pool)
            if all(abs(p - q) > 40 for q in used):
                used.add(p)
                got.append(p)
        return got

    def mutate(g, loci):
        for p in loci:
            g[p] = other_base(rng, g[p])

    for case, adds in CASES:
        used.clear()
        a, b = list(anc), list(anc)
        mutate(a, free_loci(BACKGROUND, single))
        mutate(b, free_loci(BACKGROUND, single))
        collapse_a, collapse_b, iupac_a, iupac_b = [], [], {}, {}
        if case == "within_same":
            for off in rng.sample(range(100, 1200), 3):
                p = starts["ISI"][1] + off
                a[p] = b[p] = other_base(rng, anc[p])
        elif case == "between_all_copies":
            for off in rng.sample(range(100, 1200), 2):
                new = other_base(rng, anc[starts["ISI"][0] + off])
                for s in starts["ISI"]:
                    b[s + off] = new
        elif case in ("snp_in_identical", "collapsed_one", "collapsed_both"):
            for c in rng.sample(range(6), 3):
                p = starts["ISI"][c] + rng.randrange(100, 1200)
                b[p] = other_base(rng, b[p])
            p = starts["IS2"][rng.randrange(2)] + rng.randrange(100, 700)
            b[p] = other_base(rng, b[p])
            if case != "snp_in_identical":
                collapse_a = ["ISI", "IS2"]
            if case == "collapsed_both":
                collapse_b = ["ISI", "IS2"]
        elif case == "snp_in_diverged":
            for c in rng.sample(range(6), 3):
                p = starts["ISD"][c] + rng.randrange(100, 1200)
                b[p] = other_base(rng, b[p])
        elif case == "iupac_noise":
            for p in free_loci(20, single):
                iupac_a[p] = IUPAC[frozenset((a[p], other_base(rng, a[p])))]
        elif case == "iupac_at_snp":
            for p in free_loci(5, single):
                b[p] = other_base(rng, b[p])
                iupac_b[p] = IUPAC[frozenset((a[p], b[p]))]
        elif case == "collapsed_diverged":
            collapse_a = ["ISD"]
        elif case == "n_run_in_repeat":
            off = rng.randrange(100, 700)
            s1, s2 = starts["IS2"]
            a[s1 + off] = b[s1 + off] = other_base(rng, anc[s1 + off])
            iupac_a.update({s2 + off + 5: "N", s2 + off + 6: "N"})
            iupac_b.update({s1 + off + 5: "N", s1 + off + 6: "N"})
        elif case == "iupac_in_flank":
            for p in free_loci(5, [q for q in single if not mask[q + 7]]):
                b[p] = other_base(rng, b[p])
                q = p + 7
                iupac_a[q] = IUPAC[frozenset((a[q], other_base(rng, a[q])))]
        loci = [p for p in range(L) if a[p] != b[p]]
        check(len(loci) == 2 * BACKGROUND + adds, f"{case}: {len(loci)} true SNPs")
        entry = {"case": case, "a": f"{case}_A", "b": f"{case}_B", "true_snp_loci": loci,
                 "layout": {}}
        for name, g, col, iu in ((entry["a"], a, collapse_a, iupac_a),
                                 (entry["b"], b, collapse_b, iupac_b)):
            contigs, layout = assembly(g, col, starts, lengths, iu)
            entry["layout"][name] = layout
            with open(out / f"{name}.fa", "w") as f:
                for i, c in enumerate(contigs):
                    f.write(f">{name}_c{i}\n")
                    for j in range(0, len(c), 80):
                        f.write(c[j:j + 80] + "\n")
        truth["pairs"].append(entry)
    (out / "truth.json").write_text(json.dumps(truth, indent=1) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))

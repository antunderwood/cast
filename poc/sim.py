"""Simulate a bacterial population with known truth and emit assemblies.

Population: 3 lineages, an L1 outbreak (40 isolates) plus background isolates.
Pangenome = 1 Mb backbone + 40 accessory segments. Mutations fall uniformly on
the pangenome array, so SNPs in accessory DNA are real, inherited SNPs.
Confounders: IS repeats, hypervariable loci on lineage branches, accessory
gain/loss, small indels, two recombination imports into outbreak isolates,
assembly fragmentation and lab-specific base errors.
"""
import json, pickle, sys
import numpy as np

rng = np.random.default_rng(20261204)
BB = 1_000_000
N_ACC = 40
acc_len = rng.integers(3000, 30000, N_ACC)
PAN = BB + int(acc_len.sum())
acc_start = BB + np.concatenate([[0], np.cumsum(acc_len)[:-1]])
acc_insert_at = np.sort(rng.choice(np.arange(10_000, BB - 10_000), N_ACC, replace=False))

root = rng.integers(0, 4, PAN, dtype=np.uint8)
# IS element repeats: same 1300 bp sequence copied at 10 backbone positions
IS = rng.integers(0, 4, 1300, dtype=np.uint8)
is_pos = np.sort(rng.choice(np.arange(20_000, BB - 20_000, 1500), 10, replace=False))
for p in is_pos:
    root[p:p + 1300] = IS
is_mask = np.zeros(PAN, bool)
for p in is_pos:
    is_mask[p:p + 1300] = True
hv_starts = rng.choice(np.arange(50_000, BB - 50_000, 6000), 10, replace=False)
hv_mask = np.zeros(PAN, bool)
for s in hv_starts:
    hv_mask[s:s + 5000] = True
mutable = ~is_mask  # keep IS copies identical so they remain true repeats


def mutate(seq, n, rng, mask=None):
    seq = seq.copy()
    pool = np.flatnonzero(mutable if mask is None else (mutable & mask))
    pos = rng.choice(pool, n, replace=False)
    seq[pos] = (seq[pos] + rng.integers(1, 4, n)) % 4
    return seq


class Node:
    def __init__(self, name, seq, acc, parent=None):
        self.name, self.seq, self.acc, self.parent = name, seq, acc, parent
        self.indels = [] if parent is None else list(parent.indels)
        self.recomb = None


def child(parent, name, n_snp, rng, acc_flip=0.02, hv_snp=0):
    s = mutate(parent.seq, n_snp, rng)
    if hv_snp:
        s = mutate(s, hv_snp, rng, hv_mask)
    acc = parent.acc ^ (rng.random(N_ACC) < acc_flip)
    c = Node(name, s, acc, parent)
    for _ in range(rng.poisson(n_snp / 10)):
        size = int(rng.choice([-3, -1, 1, 2, 6]))
        ins = rng.integers(0, 4, max(size, 0), dtype=np.uint8)
        c.indels.append((int(rng.integers(1000, BB - 1000)), size, ins))
    return c


root_node = Node("root", root, rng.random(N_ACC) < 0.5)
lin = {
    "L1": child(root_node, "L1anc", 3000, rng, 0.3, hv_snp=2000),
    "L2": child(root_node, "L2anc", 5000, rng, 0.3, hv_snp=2000),
    "L3": child(root_node, "L3anc", 15000, rng, 0.3, hv_snp=2000),
}
leaves = []
for L, n in [("L2", 5), ("L3", 5)]:
    for i in range(n):
        leaves.append(child(lin[L], f"{L}_bg{i}", int(rng.integers(100, 600)), rng, 0.15))
for i in range(10):
    leaves.append(child(lin["L1"], f"L1_bg{i}", int(rng.integers(60, 400)), rng, 0.1))
ob_anc = child(lin["L1"], "OBanc", 150, rng, 0.05)
# outbreak: random sequential splitting of tips
tips = [ob_anc]
while len(tips) < 40:
    i = int(rng.integers(len(tips)))
    p = tips.pop(i)
    tips += [child(p, p.name + "a", int(rng.poisson(2.5)), rng, 0.02),
             child(p, p.name + "b", int(rng.poisson(2.5)), rng, 0.02)]
for j, t in enumerate(tips):
    t.name = f"OB{j:02d}"
leaves += tips
# recombination: two outbreak isolates import 15 kb of backbone from an L3 isolate
donor = [l for l in leaves if l.name == "L3_bg0"][0]
for name, start in [("OB05", 300_000), ("OB17", 720_000)]:
    t = [l for l in leaves if l.name == name][0]
    t.recomb = (start, start + 15_000, donor.name)

# ---- build genome sequences ----
def build(node):
    seq = node.seq.copy()
    if node.recomb:
        a, b, dn = node.recomb
        seq[a:b] = donor.seq[a:b]
    # indels in pangenome (backbone) coordinates, inherited identically
    keep = np.ones(PAN, bool)
    inserts = {}
    for pos, size, ins in node.indels:
        if size < 0:
            keep[pos:pos - size] = False
        else:
            inserts[pos] = ins
    def piece(a, b):
        out, cur = [], a
        for p in sorted(x for x in inserts if a <= x < b):
            out.append(seq[cur:p][keep[cur:p]]); out.append(inserts[p]); cur = p
        out.append(seq[cur:b][keep[cur:b]])
        return np.concatenate(out)
    parts, last = [], 0
    for k in range(N_ACC):
        ins = acc_insert_at[k]
        parts.append(piece(last, ins))
        if node.acc[k]:
            parts.append(seq[acc_start[k]:acc_start[k] + acc_len[k]])
        last = ins
    parts.append(piece(last, BB))
    return np.concatenate(parts)

ALPH = np.array(list("ACGT"))

def to_str(a):
    return "".join(ALPH[a])


def assemble(g, n_breaks, n_err, rng):
    """Fragment at IS copies (collapse to one repeat contig) and at random breaks; add errors."""
    g = g.copy()
    if n_err:
        pos = rng.choice(len(g), n_err, replace=False)
        g[pos] = (g[pos] + 1) % 4
    is_str = IS.tobytes()
    s = g.tobytes()
    cuts, i = [], 0
    while True:
        j = s.find(is_str, i)
        if j < 0:
            break
        cuts.append((j, j + 1300)); i = j + 1300
    segs, last = [], 0
    for a, b in cuts:
        segs.append((last, a)); last = b
    segs.append((last, len(g)))
    contigs = []
    for a, b in segs:
        nb = rng.poisson(n_breaks * (b - a) / len(g))
        bps = np.sort(rng.integers(a, b, nb)) if nb else []
        prev = a
        for bp in list(bps) + [b]:
            if bp - prev > 500:
                contigs.append(g[prev:bp])
            prev = bp
    contigs.append(IS.copy())
    return contigs


if __name__ == "__main__":
    out = sys.argv[1]
    import os
    os.makedirs(out, exist_ok=True)
    meta = {}
    genomes = {}
    for l in leaves:
        genomes[l.name] = build(l)
    # every isolate assembled by "lab A"; outbreak isolates OB00-OB09 also by "lab B"
    # (different fragmentation and 2 base errors) to test cross-lab reproducibility
    asm = {}
    for l in leaves:
        asm[l.name + "@labA"] = assemble(genomes[l.name], 40, 0, rng)
    for l in tips[:10]:
        asm[l.name + "@labB"] = assemble(genomes[l.name], 120, 2, rng)
    for k, ctgs in asm.items():
        with open(f"{out}/{k}.fa", "w") as fh:
            for i, c in enumerate(ctgs):
                fh.write(f">{k}_c{i}\n{to_str(c)}\n")
    for r in ["L1_bg0", "L2_bg0", "L3_bg1"]:
        with open(f"{out}/REF_{r}.fasta", "w") as fh:
            fh.write(f">{r}\n{to_str(genomes[r])}\n")
    truth = {"names": [l.name for l in leaves], "pan": {}, "backbone": {}}
    names = [l.name for l in leaves]
    seqs = {l.name: l.seq for l in leaves}
    accs = {l.name: l.acc for l in leaves}
    acc_masks = []
    for k in range(N_ACC):
        m = np.zeros(PAN, bool); m[acc_start[k]:acc_start[k] + acc_len[k]] = True; acc_masks.append(m)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            diff = seqs[a] != seqs[b]
            shared = np.zeros(PAN, bool); shared[:BB] = True
            for k in range(N_ACC):
                if accs[a][k] and accs[b][k]:
                    shared |= acc_masks[k]
            truth["pan"][f"{a}|{b}"] = int((diff & shared).sum())
            truth["backbone"][f"{a}|{b}"] = int(diff[:BB].sum())
    truth["recomb"] = {l.name: l.recomb for l in leaves if l.recomb}
    truth["deposit_order"] = names  # nominal publication order for nomenclature tests
    json.dump(truth, open(f"{out}/truth.json", "w"))
    print(len(asm), "assemblies written; pangenome", PAN)

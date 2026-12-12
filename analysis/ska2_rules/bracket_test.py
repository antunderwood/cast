"""Per pair: MUMmer dnadiff truth, exact CAST, record 0009 (R2) and syncmer brackets.

Usage: python3 bracket_test.py PAIRS_TSV MASKED_DIR ASM_DIR OUT_TSV [WORKERS]

PAIRS_TSV: a, b (header line first). Both genomes are the masked assemblies,
so every method sees the same bases. dnadiff (MUMmer 4) runs on the pair with
A as reference; its substitutions with N on either side are dropped. Each
dnadiff substitution is classed, in this order, as:
  edge       within 50 bases of a contig end, or on a contig shorter than 1 kb
             in either genome (assembly ends; short repeat contigs);
  dense      3 or more substitutions within 100 bases (paralog alignment or
             import; not an outbreak SNP pattern);
  isolated   no other dnadiff variant (substitution or indel) within 15 bases in A;
  near_snp   another substitution within 15 bases, no indel;
  near_indel an indel within 15 bases.
Exact CAST and SKA2 cannot see near_snp or near_indel substitutions.
Syncmer settings come from SYNCMER (k,s,t;k,s,t...), default 21,11,5.
"""
import gzip
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2_pairs as P  # noqa: E402
import syncmer_brackets as S  # noqa: E402

SETS = [tuple(map(int, x.split(","))) for x in os.environ.get("SYNCMER", "21,11,5").split(";")]
CACHE = {}


def syn(acc, k, s, t):
    key = (acc, k, s, t)
    if key not in CACHE:
        if len(CACHE) >= 4 * len(SETS):
            CACHE.pop(next(iter(CACHE)))
        CACHE[key] = S.profile(P.read(acc), k, s, t)
    return CACHE[key]


def dnadiff(a, b):
    with tempfile.TemporaryDirectory() as tmp:
        fa, fb = os.path.join(tmp, "a.fa"), os.path.join(tmp, "b.fa")
        for acc, f in ((a, fa), (b, fb)):
            with gzip.open(os.path.join(P.DIR, acc + ".masked.fa.gz"), "rb") as src, open(f, "wb") as dst:
                dst.write(src.read())
        subprocess.run(["dnadiff", "-p", os.path.join(tmp, "o"), fa, fb], cwd=tmp,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        rows = []
        for line in open(os.path.join(tmp, "o.snps")):
            f = line.split("\t")
            rows.append((f[10], int(f[0]), f[1], f[2], int(f[5]), min(int(f[6]), int(f[7]))))
        rep = open(os.path.join(tmp, "o.report")).read()
    aligned = next((l.split()[1] for l in rep.splitlines() if l.startswith("AlignedBases")), "NA")
    subs, indel = {}, {}
    edge = {}
    for ctg, p1, s1, s2, dist, minlen in rows:
        if s1 == "." or s2 == ".":
            indel.setdefault(ctg, []).append(p1)
        elif s1 != "N" and s2 != "N":
            subs.setdefault(ctg, []).append(p1)
            edge[(ctg, p1)] = dist < 50 or minlen < 1000
    c = {"isolated": 0, "near_snp": 0, "near_indel": 0, "edge": 0, "dense": 0}
    for ctg, ps in subs.items():
        for p in ps:
            if edge[(ctg, p)]:
                c["edge"] += 1
            elif sum(abs(q - p) <= 100 for q in ps) >= 3:
                c["dense"] += 1
            elif any(abs(q - p) <= 15 for q in indel.get(ctg, [])):
                c["near_indel"] += 1
            elif any(q != p and abs(q - p) <= 15 for q in ps):
                c["near_snp"] += 1
            else:
                c["isolated"] += 1
    nind = sum(len(v) for v in indel.values())
    return c, nind, aligned


def one(job):
    a, b = job
    row, _ = P.one(job)
    c, nind, aligned = dnadiff(a, b)
    out = [a, b, sum(c.values()), c["edge"], c["dense"], c["isolated"], c["near_snp"],
           c["near_indel"], nind, aligned, row[2], row[4], row[6]]
    for k, s, t in SETS:
        pa, pb = syn(a, k, s, t), syn(b, k, s, t)
        st, ne = S.strict(pa, pb), S.nested(pa, pb)
        out += [st["d"], st["events"], st["loci_shared"], min(st["loci_a"], st["loci_b"]), ne["d"], ne["events"]]
    return out


def main(pairs, d, asm, out_path, workers=4):
    P.DIR, P.ASM = d, asm
    jobs = sorted(tuple(l.split("\t")[:2]) for l in open(pairs).read().splitlines()[1:])
    hdr = ["a", "b", "dnadiff_subs", "dd_edge", "dd_dense", "dd_isolated", "dd_near_snp", "dd_near_indel", "dd_indel_rows",
           "dd_aligned_bases", "exact_d", "R2_d", "R2_indel_events"]
    for k, s, t in SETS:
        tag = f"sync{k}_{s}_{t}"
        hdr += [f"{tag}_strict_d", f"{tag}_strict_events", f"{tag}_loci_shared", f"{tag}_loci_min",
                f"{tag}_nested_d", f"{tag}_nested_events"]
    with Pool(int(workers), initializer=lambda: setattr(P, "DIR", d) or setattr(P, "ASM", asm)) as p, \
            open(out_path, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in p.imap(one, jobs, chunksize=2):
            fh.write("\t".join(map(str, r)) + "\n")
            fh.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])

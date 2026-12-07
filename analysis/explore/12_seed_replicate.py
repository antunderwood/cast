"""Review follow-up (2026-12-06): noise floor from a repeat downsample.

Map Listeria and Campylobacter isolates to T0 again after downsampling to 50x
with a different rasusa seed (43 instead of 42). Only the read sample changes,
so any change in pairwise d measures sampling noise. These two sets still have
their raw reads on disk.

Usage: python -I 12_seed_replicate.py WORKDIR OUTDIR
Writes OUTDIR/seed_replicate_pairs.tsv and prints a summary per set.
"""

import csv
import itertools
import json
import shutil
import subprocess
import sys
from pathlib import Path

SETS = ["listeria_1408MLGX6", "campylobacter_0810PADBR"]
SEED, COVERAGE_X = 43, 50
KEEP = {"ref.fa", "ref.fa.fai", "snps.aligned.fa", "snps.vcf", "snps.tab", "snps.txt", "snps.log"}


def run(cmd: list[str]) -> str:
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{cmd[0]} failed ({r.returncode}): {r.stderr[-2000:]}")
    return r.stdout


def snp_dists(aln: str) -> dict[frozenset, int]:
    return {frozenset((a, b)): int(v) for a, b, v in (l.split("\t") for l in run(["snp-dists", "-q", "-m", aln]).splitlines()) if a != b}


def main(work: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in SETS:
        man = json.load(open(work / "runs" / s / "manifest.json"))
        ref = man["references"]["T0_own"]
        gsize = sum(len(l.strip()) for l in open(ref) if not l.startswith(">"))
        dst = work / "seed43" / s
        runs = [r for _, r in man["isolates"] if (work / "runs" / s / "T0_own" / r / "snps.aligned.fa").exists()]
        for r in runs:
            o = dst / r
            if (o / "snps.aligned.fa").exists():
                continue
            fq = sorted((work / "reads" / s / r).glob(f"{r}_[12].fastq.gz"))
            if len(fq) != 2:
                raise RuntimeError(f"{s} {r}: expected 2 FASTQ files in {work / 'reads' / s / r}, found {len(fq)}")
            ds = [dst / f"{r}_ds_{j}.fq.gz" for j in (1, 2)]
            dst.mkdir(parents=True, exist_ok=True)
            run(["rasusa", "reads", "-g", str(gsize), "-c", str(COVERAGE_X), "-s", str(SEED),
                 "-o", str(ds[0]), "-o", str(ds[1]), str(fq[0]), str(fq[1])])
            if o.exists():
                shutil.rmtree(o)
            run(["snippy", "--cpus", "4", "--quiet", "--outdir", str(o), "--prefix", "snps",
                 "--ref", ref, "--R1", str(ds[0]), "--R2", str(ds[1])])
            for p in o.iterdir():
                if p.name not in KEEP and p.name != "reference":
                    shutil.rmtree(p) if p.is_dir() else p.unlink()
            for p in ds:
                p.unlink()
            print(s, r, "done", flush=True)
        core = work / "core" / s / "T0_own.seed43"
        if not Path(f"{core}.full.aln").exists():
            run(["snippy-core", "--ref", ref, "--prefix", str(core), *[str(dst / r) for r in runs]])
        a = snp_dists(f"{core}.full.aln")
        b = snp_dists(str(work / "core" / s / "T0_own.full.aln"))
        for x, y in itertools.combinations(runs, 2):
            k = frozenset((x, y))
            rows.append({"set": s, "a": x, "b": y, "d_seed42": b[k], "d_seed43": a[k]})
        diff = [r["d_seed43"] - r["d_seed42"] for r in rows if r["set"] == s]
        close = [r for r in rows if r["set"] == s and min(r["d_seed42"], r["d_seed43"]) <= 10]
        print(s, "pairs", len(diff), "changed", sum(v != 0 for v in diff), "max_abs", max(map(abs, diff)),
              "t10_cross", sum(min(r["d_seed42"], r["d_seed43"]) <= 10 < max(r["d_seed42"], r["d_seed43"]) for r in close))
    with open(out / "seed_replicate_pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

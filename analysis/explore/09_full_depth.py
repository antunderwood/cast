"""Robustness (3): map arm 1 isolates at higher depth instead of 50x.

Reads are capped at CAP x with rasusa (seed 42); an isolate below CAP keeps all
its reads. Ant asked for similar depths across sets (2026-12-05), so the cap
replaces "full depth" in the frozen plan.

Builds a second work directory (WORKDIR_FULL) with the same references, the
same manifest and the same QC files, then runs Snippy on the full-depth reads
kept by 03_run_snippy.py. Analyse it with
  python -I 06_analyse_set.py SET WORKDIR_FULL results/full_depth
  python -I 07_pool.py results/full_depth
QC decisions are those of the 50x run (same qc/ files), so the isolate set is
the same and only the depth differs.

Usage: python -I 09_full_depth.py WORKDIR WORKDIR_FULL
Restartable: finished runs are skipped.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

SETS = ["ecoli_1405WAEXK", "bareilly_1203NYJAP", "listeria_1408MLGX6", "campylobacter_0810PADBR"]  # Campylobacter last: deepest reads
CAP = 100
KEEP = {"ref.fa", "ref.fa.fai", "snps.aligned.fa", "snps.vcf", "snps.tab", "snps.txt", "snps.log"}


def main(work: Path, full: Path) -> None:
    for s in SETS:
        src, dst = work / "runs" / s, full / "runs" / s
        dst.mkdir(parents=True, exist_ok=True)
        shutil.copy(src / "manifest.json", dst / "manifest.json")
        if not (dst / "qc").exists():
            (dst / "qc").symlink_to((src / "qc").resolve())
        man = json.load(open(src / "manifest.json"))
        for i, (_, run) in enumerate(man["isolates"]):
            if not all((src / t / run / "snps.aligned.fa").exists() for t in man["references"]):
                continue  # not in the 50x analysis either
            fq = sorted((work / "reads" / s / run).glob(f"{run}_[12].fastq.gz"))
            todo = [t for t in man["references"] if not (dst / t / run / "snps.aligned.fa").exists()]
            if todo:
                gsize = sum(len(l.strip()) for l in open(man["references"]["T0_own"]) if not l.startswith(">"))
                ds = [full / "reads" / run / f"cap_{j}.fq.gz" for j in (1, 2)]
                ds[0].parent.mkdir(parents=True, exist_ok=True)
                if not all(p.exists() for p in ds):
                    subprocess.run(["rasusa", "reads", "-g", str(gsize), "-c", str(CAP), "-s", "42",
                                    "-o", str(ds[0]), "-o", str(ds[1]), str(fq[0]), str(fq[1])],
                                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                fq = ds
            for t, ref in man["references"].items():
                out = dst / t / run
                if (out / "snps.aligned.fa").exists():
                    continue
                if out.exists():
                    shutil.rmtree(out)
                subprocess.run(["snippy", "--cpus", "4", "--quiet", "--outdir", str(out), "--prefix", "snps",
                                "--ref", ref, "--R1", str(fq[0]), "--R2", str(fq[1])],
                               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                for p in out.iterdir():
                    if p.name == "reference":
                        for q in p.iterdir():
                            if q.name not in {"ref.fa", "ref.fa.fai"}:
                                shutil.rmtree(q) if q.is_dir() else q.unlink()
                    elif p.name not in KEEP:
                        shutil.rmtree(p) if p.is_dir() else p.unlink()
            shutil.rmtree(full / "reads" / run, ignore_errors=True)
            print(f"{s} {i + 1}/{len(man['isolates'])} {run} done", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))

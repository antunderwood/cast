"""Targeted rerun (Ant, 2026-12-07): a reference base must have read support.

Snippy writes the reference base at any position with MAPQ-60 depth >= 10 where
no variant passed its filters, without checking that the reads carry the
reference allele. Ant's rule: do not fill such positions; drop them.

Rule (fixed before any result of this rerun is seen):
  At each position where snps.aligned.fa holds the reference base, count reads
  (MAPQ >= 60, base quality >= 13, no BAQ, duplicates and secondary reads
  excluded, as bcftools mpileup defaults) that carry the reference allele.
  Keep the base only if ref reads >= 10 AND ref reads >= 90% of all reads.
  Otherwise write 'N', so the position leaves every pairwise comparison.
  Variant bases (passed Snippy's own filters) and existing '-', 'N', 'n' stay.

Sets: sim_bareilly_swap (T0, T2, T3) and bareilly_1203NYJAP (T0, T2, T3, R0rot).
Same reads, same rasusa 50x seed 42 and same Snippy defaults as the main run.
Output: WORKDIR_SUP/runs/SET/TIER/RUN/{snps.aligned.fa, snps.vcf, ref.fa, ...},
laid out like the main work directory so 06 and 10 run on it unchanged.

Usage: python -I 14_supported_ref.py SET WORKDIR WORKDIR_SUP
Restartable: an isolate is done when a .done file exists in every tier.
"""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("run_snippy", HERE / "03_run_snippy.py")
rs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rs)

MIN_REF_READS, MIN_REF_FRAC = 10, 0.90
MAPQ, BASEQ = 60, 13


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        raise RuntimeError(f"{cmd[0]} failed ({r.returncode}): {r.stderr[-2000:]}")
    return r


def read_fasta(p: Path) -> tuple[list[str], dict[str, bytearray]]:
    names, seqs, name = [], {}, None
    for line in open(p):
        if line.startswith(">"):
            name = line[1:].split()[0]
            names.append(name)
            seqs[name] = bytearray()
        else:
            seqs[name] += line.strip().encode()
    return names, seqs


def supported_mask(out: Path) -> dict:
    """Rewrite snps.aligned.fa: reference bases without read support become N."""
    names, aln = read_fasta(out / "snps.aligned.fa")
    _, ref = read_fasta(out / "reference" / "ref.fa")
    ref_reads: dict[str, dict[int, tuple[int, int]]] = {n: {} for n in names}
    p = subprocess.Popen(
        f"bcftools mpileup -B -d 100000 -q {MAPQ} -Q {BASEQ} -a FORMAT/AD -f {out}/reference/ref.fa {out}/snps.bam "
        f"| bcftools query -f '%CHROM\\t%POS\\t[%AD]\\n'",
        shell=True, stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        c, pos, ad = line.rstrip("\n").split("\t")
        v = [int(x) for x in ad.split(",") if x != "."]
        if v:
            ref_reads[c][int(pos)] = (v[0], sum(v))
    if p.wait():
        raise RuntimeError(f"bcftools mpileup failed for {out}")
    stats = {"ref_called": 0, "dropped": 0}
    for n in names:
        a, r, rr = aln[n], ref[n], ref_reads[n]
        for i in range(len(a)):
            b = a[i]
            if b in b"ACGT" and b == r[i] & 0xDF:  # reference base (uppercase compare)
                stats["ref_called"] += 1
                k, tot = rr.get(i + 1, (0, 0))
                if k < MIN_REF_READS or k < MIN_REF_FRAC * tot:
                    a[i] = ord("N")
                    stats["dropped"] += 1
    tmp = out / "snps.aligned.fa.tmp"
    with open(tmp, "w") as f:
        for n in names:
            s = aln[n].decode()
            f.write(f">{n}\n" + "\n".join(s[j:j + 60] for j in range(0, len(s), 60)) + "\n")
    os.replace(tmp, out / "snps.aligned.fa")
    return stats


def main(set_name: str, work: Path, sup: Path) -> None:
    src = work / "runs" / set_name
    man = json.load(open(src / "manifest.json"))
    dst = sup / "runs" / set_name
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copy(src / "manifest.json", dst / "manifest.json")
    if not (dst / "qc").exists():
        (dst / "qc").symlink_to((src / "qc").resolve())
    refs = man["references"]
    gsize = rs.genome_size(Path(refs["T0_own"]))
    log = open(dst / "dropped.tsv", "a")
    for i, (name, r) in enumerate(man["isolates"]):
        if all((dst / t / r / ".done").exists() for t in refs):
            continue
        reads = sup / "reads" / r
        for attempt in range(3):  # ENA transfers sometimes fail MD5; start the download over
            try:
                fq = rs.fetch(r, reads)
                break
            except RuntimeError as e:
                print(f"{r}: fetch attempt {attempt + 1} failed: {e}", flush=True)
                shutil.rmtree(reads, ignore_errors=True)
        else:
            raise RuntimeError(f"{r}: download failed 3 times")
        ds = [reads / f"ds_{j}.fq.gz" for j in (1, 2)]
        if not all(x.exists() for x in ds):
            run(["rasusa", "reads", "-g", str(gsize), "-c", "50", "-s", "42",
                 "-o", str(ds[0]), "-o", str(ds[1]), str(fq[0]), str(fq[1])])
        for t, ref in refs.items():
            out = dst / t / r
            if (out / ".done").exists():
                continue
            if out.exists():
                shutil.rmtree(out)
            run(["snippy", "--cpus", "4", "--quiet", "--outdir", str(out), "--prefix", "snps",
                 "--ref", ref, "--R1", str(ds[0]), "--R2", str(ds[1])])
            st = supported_mask(out)
            for p in out.iterdir():
                if p.name == "reference":
                    for q in p.iterdir():
                        if q.name not in {"ref.fa", "ref.fa.fai"}:
                            shutil.rmtree(q) if q.is_dir() else q.unlink()
                elif p.name not in rs.KEEP:
                    shutil.rmtree(p) if p.is_dir() else p.unlink()
            log.write(f"{t}\t{r}\t{st['ref_called']}\t{st['dropped']}\n")
            log.flush()
            (out / ".done").touch()
        shutil.rmtree(reads)
        print(f"{set_name} {i + 1}/{len(man['isolates'])} {r} done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))

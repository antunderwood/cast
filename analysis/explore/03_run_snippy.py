"""Map every isolate of a set to every reference of that set with Snippy.

Per isolate: fetch paired FASTQ from ENA (MD5 checked), downsample to 50x with
rasusa (seed 42), run Snippy against each reference, keep only the files that
snippy-core needs, then delete the downsampled reads. Full-depth reads are kept
for arm 1 (robustness run 3) and deleted for arm 2.

Usage: python 03_run_snippy.py SET WORKDIR
Sets: sim_bareilly, listeria_1408MLGX6, bareilly_1203NYJAP, campylobacter_0810PADBR,
ecoli_1405WAEXK, enteritidis_sent14b.
Needs the micromamba env `study` on PATH. Restartable: finished runs are skipped.
"""

import csv
import hashlib
import json
import random
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 20261204
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=fastq_ftp,fastq_md5,base_count"
TIMME = {
    "sim_bareilly": "Salmonella_enterica_1203NYJAP-1.simulated.tsv",
    # Review follow-up (2026-12-06): simulated isolates mapped to T0, T2 and T3, to test
    # against known truth whether extra differences on distant references are false.
    "sim_bareilly_swap": "Salmonella_enterica_1203NYJAP-1.simulated.tsv",
    "listeria_1408MLGX6": "Listeria_monocytogenes_1408MLGX6-3WGS.tsv",
    "bareilly_1203NYJAP": "Salmonella_enterica_1203NYJAP-1.tsv",
    "campylobacter_0810PADBR": "Campylobacter_jejuni_0810PADBR-1.tsv",
    "ecoli_1405WAEXK": "Escherichia_coli_1405WAEXK-1.tsv",
}
KEEP = {"ref.fa", "ref.fa.fai", "snps.aligned.fa", "snps.vcf", "snps.tab", "snps.txt", "snps.log"}


def sh(*cmd: str) -> None:
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def isolates(set_name: str) -> list[tuple[str, str]]:
    """Return (isolate_id, SRR run) pairs in a fixed order."""
    if set_name in TIMME:
        rows = list(csv.reader(open(HERE / "data/timme" / TIMME[set_name]), delimiter="\t"))
        hdr = next(i for i, r in enumerate(rows) if r and r[0] == "biosample_acc")
        out = [(r[1].strip(), r[3].strip()) for r in rows[hdr + 1 :] if len(r) > 3 and r[3].startswith("SRR")]
        return sorted(out)
    import openpyxl  # arm 2 only

    ws = openpyxl.load_workbook(HERE / "data/sent14b/supplementary_table.xlsx", read_only=True).worksheets[0]
    rows = [r for r in list(ws.iter_rows(values_only=True))[1:] if r[0] is not None]
    allr = sorted((str(r[0]), r[1]) for r in rows)
    return sorted(random.Random(SEED).sample(allr, 150))


def references(set_name: str, workdir: Path) -> dict[str, Path]:
    ref_set = "bareilly_1203NYJAP" if set_name.startswith("sim_bareilly") else set_name
    rows = [r for r in csv.DictReader(open(workdir / "refs/references.tsv"), delimiter="\t") if r["set"] == ref_set]
    g = workdir / "refs/genomes"
    out = {r["tier"]: g / f"{r['accession']}.fna" for r in rows if r["accession"] != "NONE"}
    if set_name == "sim_bareilly":
        return {"T0_own": out["T0_own"]}
    if set_name == "sim_bareilly_swap":
        return {k: out[k] for k in ("T0_own", "T2_mid", "T3_far")}
    rot = workdir / "refs" / f"{ref_set}.R0rot.fna"
    if not rot.exists():
        make_rotated(out["T0_own"], rot)
    out["R0_rot"] = rot
    return out


def make_rotated(src: Path, dst: Path) -> None:
    recs, name, seq = [], None, []
    for line in open(src):
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    recs.append((name, "".join(seq)))
    with open(dst, "w") as f:
        for n, s in reversed(recs):
            h = len(s) // 2
            r = s[h:] + s[:h]
            f.write(f">{n}_rot\n" + "\n".join(r[i : i + 80] for i in range(0, len(r), 80)) + "\n")


def fetch(run: str, dest: Path) -> list[Path]:
    dest.mkdir(parents=True, exist_ok=True)
    for attempt in range(6):
        try:
            with urllib.request.urlopen(ENA.format(run), timeout=120) as r:
                lines = r.read().decode().splitlines()
            if len(lines) > 1:
                break
        except OSError:
            pass
        time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(f"ENA lookup failed for {run}")
    rec = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    urls, md5s = rec["fastq_ftp"].split(";"), rec["fastq_md5"].split(";")
    paired = [(u, m) for u, m in zip(urls, md5s) if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
    out = []
    for u, m in paired:
        p = dest / Path(u).name
        for attempt in range(6):
            if p.exists() and hashlib.md5(p.read_bytes()).hexdigest() == m:
                break
            r = subprocess.run(["curl", "-s", "-C", "-", "--retry", "5", "--retry-all-errors",
                                "-o", str(p), "https://" + u])
            if r.returncode not in (0, 33):
                time.sleep(15 * (attempt + 1))
            if r.returncode == 33 or (p.exists() and attempt >= 3):
                p.unlink(missing_ok=True)  # cannot resume, or repeated bad MD5: start over
        else:
            raise RuntimeError(f"MD5 mismatch for {p}")
        out.append(p)
    return out


def genome_size(fa: Path) -> int:
    return sum(len(l.strip()) for l in open(fa) if not l.startswith(">"))


def main(set_name: str, workdir: Path) -> None:
    refs = references(set_name, workdir)
    gsize = genome_size(refs["T0_own"])
    iso = isolates(set_name)
    runs = workdir / "runs" / set_name
    reads = workdir / "reads" / set_name
    keep_full = set_name not in ("enteritidis_sent14b", "sim_bareilly_swap")
    (runs).mkdir(parents=True, exist_ok=True)
    json.dump({"isolates": iso, "references": {k: str(v) for k, v in refs.items()}},
              open(runs / "manifest.json", "w"), indent=1)

    prefetched: dict[str, list[Path]] = {}

    def done(run: str) -> bool:
        return all((runs / k / run / "snps.aligned.fa").exists() for k in refs)

    def prefetch(i: int) -> None:
        while i < len(iso) and done(iso[i][1]):  # do not fetch reads of finished isolates
            i += 1
        if i < len(iso):
            try:
                prefetched[iso[i][1]] = fetch(iso[i][1], reads / iso[i][1])
            except Exception as e:  # logged, retried in the main loop
                print("prefetch failed", iso[i][1], e, flush=True)

    t = threading.Thread(target=prefetch, args=(0,))
    t.start()
    for i, (name, run) in enumerate(iso):
        t.join()
        todo = [k for k in refs if not (runs / k / run / "snps.aligned.fa").exists()]
        t = threading.Thread(target=prefetch, args=(i + 1,))
        t.start()
        if not todo:
            continue
        try:
            fq = prefetched.pop(run, None) or fetch(run, reads / run)
        except Exception as e:
            print(f"SKIP {run}: download failed: {e}", flush=True)
            (runs / "skipped.txt").open("a").write(f"{run}\t{e}\n")
            continue
        ds = [reads / run / f"ds_{j}.fq.gz" for j in (1, 2)]
        if not all(p.exists() for p in ds):
            sh("rasusa", "reads", "-g", str(gsize), "-c", "50", "-s", "42",
               "-o", str(ds[0]), "-o", str(ds[1]), str(fq[0]), str(fq[1]))
        qc = runs / "qc" / f"{run}.tsv"
        if not qc.exists():
            qc.parent.mkdir(exist_ok=True)
            stats = subprocess.run(["seqkit", "stats", "-T", *map(str, ds)], check=True,
                                   capture_output=True, text=True).stdout.splitlines()
            bases = sum(int(l.split("\t")[4]) for l in stats[1:])
            # mash screen: identity of T0 contained in the reads (1 - identity ~ Mash distance)
            msh = reads / run / "t0.msh"
            sh("mash", "sketch", "-s", "10000", "-o", str(msh), str(refs["T0_own"]))
            md = subprocess.run(["mash", "screen", str(msh), str(ds[0]), str(ds[1])],
                                check=True, capture_output=True, text=True).stdout.split("\t")[0]
            qc.write_text(f"{name}\t{run}\t{bases / gsize:.1f}\t{md}\n")
        for k in todo:
            out = runs / k / run
            if out.exists():
                shutil.rmtree(out)
            sh("snippy", "--cpus", "4", "--quiet", "--outdir", str(out), "--prefix", "snps",
               "--ref", str(refs[k]), "--R1", str(ds[0]), "--R2", str(ds[1]))
            for p in out.iterdir():
                if p.name == "reference":
                    for q in p.iterdir():
                        if q.name not in {"ref.fa", "ref.fa.fai"}:
                            shutil.rmtree(q) if q.is_dir() else q.unlink()
                elif p.name not in KEEP:
                    shutil.rmtree(p) if p.is_dir() else p.unlink()
        for p in ds:
            p.unlink()
        if not keep_full:
            shutil.rmtree(reads / run)
        print(f"{i + 1}/{len(iso)} {run} done", flush=True)
    t.join()


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))

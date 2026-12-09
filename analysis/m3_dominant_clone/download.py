"""Download the assemblies listed in genomes.tsv from the NCBI FTP site.

Usage: python3 download.py GENOMES_TSV OUT_DIR [THREADS]

For each GCA accession, reads the folder
https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/NNN/NNN/NNN/, takes the one entry
for that accession and version, downloads <entry>_genomic.fna.gz, and checks it
against the folder's md5checksums.txt. Writes OUT_DIR/<accession>.fna.gz and
OUT_DIR/failed.tsv (accession, reason; header only when none failed). Only when
every assembly is present does it write OUT_DIR/downloads.tsv (accession,
assembly name, MD5, bytes); otherwise it exits non-zero, and a rerun fetches
only what failed. A network error is tried 4 times; an MD5 mismatch is fetched
again up to 3 times. A file already present with the right MD5 is not
downloaded again. Python standard library only.
"""

import hashlib
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"


def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception:  # network errors: retry with back-off
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))


def one(acc, out):
    digits = acc[4:13]
    folder = f"{BASE}/GCA/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
    names = set(re.findall(r'href="(' + re.escape(acc) + r'_[^"/]+)/?"', get(folder).decode()))
    if len(names) != 1:
        raise ValueError(f"{len(names)} folders for {acc}")
    name = names.pop()
    md5s = get(f"{folder}{name}/md5checksums.txt").decode()
    want = re.search(r"^([0-9a-f]{32})\s+\./" + re.escape(name) + r"_genomic\.fna\.gz$", md5s, re.M)
    if not want:
        raise ValueError("no MD5 for the genomic FASTA")
    path = out / f"{acc}.fna.gz"
    if path.exists() and hashlib.md5(path.read_bytes()).hexdigest() == want.group(1):
        data = path.read_bytes()
    else:
        for attempt in range(3):  # a truncated body fails the MD5: fetch again
            data = get(f"{folder}{name}/{name}_genomic.fna.gz")
            if hashlib.md5(data).hexdigest() == want.group(1):
                break
        else:
            raise ValueError("MD5 differs after 3 fetches")
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(data)
        tmp.replace(path)
    return acc, name, want.group(1), len(data)


def main():
    genomes, out = sys.argv[1], Path(sys.argv[2])
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    out.mkdir(parents=True, exist_ok=True)
    accs = [l.split("\t")[0] for l in open(genomes).read().splitlines()[1:]]
    ok, failed = [], []

    def run(acc):
        try:
            ok.append(one(acc, out))
        except Exception as e:  # record and carry on
            failed.append((acc, f"{type(e).__name__}: {e}"))

    with ThreadPoolExecutor(threads) as ex:
        list(ex.map(run, accs))
    with open(out / "failed.tsv", "w") as fh:
        fh.write("asm_acc\treason\n")
        for row in sorted(failed):
            fh.write("\t".join(row) + "\n")
    print(f"downloaded {len(ok)}, failed {len(failed)}")
    # downloads.tsv marks the step as complete, so write it (atomically) only
    # when every assembly is present; a rerun then fetches only what failed.
    done = out / "downloads.tsv"
    done.unlink(missing_ok=True)
    if failed:
        sys.exit(f"{len(failed)} downloads failed: {out / 'failed.tsv'}")
    tmp = out / "downloads.tsv.tmp"
    with open(tmp, "w") as fh:
        fh.write("asm_acc\tasm_name\tmd5\tbytes\n")
        for row in sorted(ok):
            fh.write("\t".join(map(str, row)) + "\n")
    tmp.replace(done)


if __name__ == "__main__":
    main()

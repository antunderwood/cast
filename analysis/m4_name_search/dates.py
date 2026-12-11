"""Get the INSDC assembly release date of each genome from NCBI Datasets v2.

Usage: python3 -I dates.py GENOMES_TSV OUT_TSV

For each GCA accession (with version) of GENOMES_TSV, reads
https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/<acc,...>/dataset_report
and takes assembly_info.release_date (YYYY-MM-DD) and
assembly_info.assembly_status. This is the release date of that version of the
assembly, as NCBI gives it. Writes OUT_TSV (asm_acc, release_date,
assembly_status) sorted by accession, and OUT_TSV.source (the URL pattern and
the UTC date and time of the retrieval). Every accession must be in the reply
exactly once, or the script exits non-zero and writes nothing. Python standard
library only.
"""

import datetime
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/dataset_report?page_size=100"
BATCH = 50


def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception:  # network errors: retry with back-off
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))


def main():
    genomes, out = sys.argv[1], Path(sys.argv[2])
    accs = [l.split("\t")[0] for l in open(genomes).read().splitlines()[1:]]
    when = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    found = {}
    for i in range(0, len(accs), BATCH):
        part = accs[i:i + BATCH]
        reply = get(API.format(",".join(part)))
        if reply.get("next_page_token"):
            sys.exit("reply has more than one page")
        for r in reply.get("reports", []):
            acc = r["accession"]
            if acc not in part:
                continue
            if acc in found:
                sys.exit(f"{acc} twice in the reply")
            info = r["assembly_info"]
            date = info.get("release_date", "")
            if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", date):
                sys.exit(f"{acc}: release_date {date!r} is not YYYY-MM-DD")
            found[acc] = (date, info.get("assembly_status", "NA"))
        time.sleep(0.4)  # stay under 3 requests per second without an API key
    missing = [a for a in accs if a not in found]
    if missing:
        sys.exit(f"{len(missing)} accessions not in the reply, first {missing[0]}")
    tmp = out.with_suffix(".tmp")
    with open(tmp, "w") as fh:
        fh.write("asm_acc\trelease_date\tassembly_status\n")
        for a in sorted(accs):
            fh.write(f"{a}\t{found[a][0]}\t{found[a][1]}\n")
    with open(str(out) + ".source", "w") as fh:
        fh.write(f"source\t{API.format('<accessions>')}\nfield\tassembly_info.release_date\n"
                 f"retrieved_utc\t{when}\n")
    tmp.replace(out)
    years = {}
    for d, _ in found.values():
        years[d[:4]] = years.get(d[:4], 0) + 1
    print("release years: " + ", ".join(f"{y} {n}" for y, n in sorted(years.items())))


if __name__ == "__main__":
    main()

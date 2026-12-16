"""`cast dist` over every pair of many profiles, in blocks (issue #93).

Usage: python3 -I dist_blocks.py CAST PROFILE_DIR OUT_TSV [BLOCK] [WORKERS]

`cast dist` holds every profile it is given in memory (about 75 MB each for
S. Enteritidis), so 525 at once do not fit in 15 GB. The profiles
(PROFILE_DIR/*.castp, sorted by name) are cut into blocks of BLOCK (default
20); `cast dist` runs on each block alone and on each pair of blocks, WORKERS
(default 2) at a time. Two workers on blocks of 20 need about 6 GB.
Each job writes OUT_TSV.parts.<BLOCK>/<job>.tsv, so a stopped run goes on from
the jobs it finished, and a different block size uses its own folder. OUT_TSV
itself is written only when every pair is there. Each pair of profiles is then written once to OUT_TSV, as
`cast dist` writes it, in sorted order of (a_hash, b_hash) after the header.
Python standard library only.
"""

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def run(cast, paths, part):
    if not part.exists():
        r = subprocess.run([cast, "dist", *paths], check=True, capture_output=True, text=True)
        tmp = part.with_suffix(".tmp")
        tmp.write_text(r.stdout)
        tmp.rename(part)
    lines = part.read_text().splitlines()
    return lines[0], lines[1:]


def main(cast, pdir, out, block=20, workers=2):
    block, workers = int(block), int(workers)
    paths = sorted(str(p) for p in Path(pdir).glob("*.castp"))
    blocks = [paths[i:i + block] for i in range(0, len(paths), block)]
    jobs = [blocks[i] for i in range(len(blocks))]
    jobs += [blocks[i] + blocks[j] for i in range(len(blocks)) for j in range(i + 1, len(blocks))]
    parts = Path(f"{out}.parts.{block}")
    parts.mkdir(parents=True, exist_ok=True)
    rows, header = {}, None
    with ThreadPoolExecutor(workers) as ex:
        for head, lines in ex.map(lambda j: run(cast, j[1], parts / f"{j[0]:05d}.tsv"),
                                  list(enumerate(jobs))):
            header = head
            for line in lines:
                f = line.split("\t")
                k = (f[1], f[2])
                if k in rows and rows[k] != line:
                    sys.exit(f"two jobs give different distances for {k}")
                rows[k] = line
    n = len(paths)
    print(f"profiles {n} pairs {len(rows)} expected {n * (n - 1) // 2}")
    if len(rows) != n * (n - 1) // 2:
        sys.exit("not every pair was computed; OUT_TSV is not written")
    tmp = out + ".tmp"
    with open(tmp, "w") as o:
        o.write(header + "\n")
        for k in sorted(rows):
            o.write(rows[k] + "\n")
    Path(tmp).rename(out)


if __name__ == "__main__":
    main(*sys.argv[1:6])

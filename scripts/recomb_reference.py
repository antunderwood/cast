"""Second implementation of the recombination filter on the simulated set (issue 42).

    python3 scripts/recomb_reference.py CASTP_DIR OUT.tsv [W ALPHA]

Reads every `*@labA.castp` profile in CASTP_DIR (written by `cast profile`; record
0010 layout), and for every pair (a, b) with a before b in name order runs
`recomb_filter_free` from analysis/flank_rescue/rescue.py (F1, w = 1000 and
alpha = 1e-3 unless W and ALPHA are given; scripts/sensitivity_recomb.sh gives
them, issue 43) on the shared sites, with their contig and offset in each isolate.
That code was written before milestone 2 and shares no code with src/recomb.rs.

Writes a TSV with the columns a, b, d, n, d_filtered, n_filtered, masked_sites,
masked_differences. The rows come in a fixed order, so the output is the same on
every run. tests/parity_recomb.rs compares it with the Rust values.

The reader is the one in tests/test-files/m2/check_with_rescue.py, written with
numpy arrays instead of a dict, because these profiles hold about 1.2 million
sites each. Needs numpy (rescue.py imports it).
"""

import itertools
import multiprocessing as mp
import os
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "poc"))
sys.path.insert(0, str(ROOT / "analysis" / "flank_rescue"))
import rescue  # noqa: E402

COLUMNS = ["a", "b", "d", "n", "d_filtered", "n_filtered", "masked_sites", "masked_differences"]



def check(ok, what):
    """Fail on a bad input even under `python -O` (which strips assert)."""
    if not ok:
        raise ValueError(f"bad input: {what}")

def read_castp(path):
    """Site ids, alleles (0 to 3), contig indices and offsets, in ascending site id."""
    raw = Path(path).read_bytes()
    check(raw[:8] == b"CASTPROF", path)
    pos = 9 + raw[8]
    pos += 2  # k, input type
    (count,) = struct.unpack_from("<Q", raw, pos)
    pos += 8
    words = np.frombuffer(raw, dtype="<u8", count=count, offset=pos)
    pos += 8 * count
    check(raw[pos : pos + 8] == b"CASTPOS1", path)
    pos += 8
    (count2,) = struct.unpack_from("<Q", raw, pos)
    check(count2 == count, path)
    pos += 8
    where = np.frombuffer(raw, dtype="<u4", count=2 * count, offset=pos).reshape(-1, 2)
    check(pos + 8 * count == len(raw), path)
    ids = words >> np.uint64(2)
    check(np.all(ids[1:] > ids[:-1]), f"{path}: site ids not strictly ascending")
    return {
        "id": ids,
        "allele": (words & np.uint64(3)).astype(np.int8),
        "ctg": where[:, 0].astype(np.int64),
        "pos": where[:, 1].astype(np.int64),
    }


def pair(a, b):
    """d, n and the F1 values for profiles a and b."""
    ia = np.searchsorted(b["id"], a["id"])
    ia_ok = ia < len(b["id"])
    ia_ok[ia_ok] = b["id"][ia[ia_ok]] == a["id"][ia_ok]
    sa = np.flatnonzero(ia_ok)  # shared sites, indices into a, ascending site id
    sb = ia[sa]  # the same sites in b
    rows = np.column_stack([
        a["ctg"][sa], a["pos"][sa], b["ctg"][sb], b["pos"][sb],
        (a["allele"][sa] != b["allele"][sb]).astype(np.int64),
    ])
    d, n = int(rows[:, 4].sum()), len(rows)
    fd, fn, masked = rescue.recomb_filter_free(rows, WINDOW_ALPHA[0], WINDOW_ALPHA[1])
    return [d, n, fd, fn, n - fn, masked]


PROFILES = {}
WINDOW_ALPHA = [1000, 1e-3]


def job(names):
    return pair(PROFILES[names[0]], PROFILES[names[1]])


def main(castp_dir, out):
    paths = sorted(Path(castp_dir).glob("*@labA.castp"))
    check(paths, f"no *@labA.castp in {castp_dir}")
    PROFILES.update({p.name.removesuffix(".castp"): read_castp(p) for p in paths})
    names = sorted(PROFILES)
    pairs = list(itertools.combinations(names, 2))
    # The pairs run in parallel; the workers share the profiles by fork. Pool.map keeps
    # the order of `pairs`, so the output does not depend on the worker count.
    with mp.get_context("fork").Pool(len(os.sched_getaffinity(0))) as pool:
        values = pool.map(job, pairs, chunksize=8)
    # Write to a temporary file first, so a stopped run leaves no half table.
    tmp = f"{out}.tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for (x, y), v in zip(pairs, values):
            fh.write("\t".join([x, y] + [str(z) for z in v]) + "\n")
    os.replace(tmp, out)
    print(f"recomb_reference.py: {len(names)} profiles, "
          f"{len(names) * (len(names) - 1) // 2} pairs, {out}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 5):
        sys.exit(__doc__)
    if len(sys.argv) == 5:
        WINDOW_ALPHA[:] = [int(sys.argv[3]), float(sys.argv[4])]
    main(*sys.argv[1:3])

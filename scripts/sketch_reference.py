"""Second implementation of the site-keyed sketch on the simulated set (issue 51).

    python3 scripts/sketch_reference.py CASTP_DIR OUT.tsv [ENTRIES.tsv]

Written from docs/SPEC.md section 5, record 0012 and spec issue 48, by an author
other than the one of src/sketch.rs, without reading that file. It reads every
`*.castp` profile in CASTP_DIR (written by `cast profile`; record 0010 layout) and,
for each one, keeps the sites whose identifier hash H satisfies
H <= floor((2^64 - 1) / 1000). H is `mix64` from poc/cast.py (the SplitMix64
finaliser, no seed); the identifier is the stored 64-bit value shifted right by 2,
so the allele is not hashed. The PoC `site_sketch` uses `<` in place of `<=`; this
script uses `<=` as SPEC 5 says.

OUT.tsv has the columns and number formats of `cast sketch-dist`, one row per pair
of profiles in name order (1 with 2, 1 with 3, ..., 2 with 3, ...), so it can be
compared with the Rust output byte for byte. ENTRIES.tsv (default: OUT.tsv with
`.tsv` replaced by `_entries.tsv`) has one row per profile: name, profile hash,
profile site count, sketch entry count, the SHA-256 of the entries (8 bytes each,
little-endian, ascending) and the SHA-256 of the whole sketch file that record 0012
describes. tests/parity_sketch.rs compares both with the Rust values.

Python standard library plus numpy (for poc/cast.py).
"""

import hashlib
import itertools
import os
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "poc"))
from cast import mix64  # noqa: E402

SCALE = 1000
# SPEC 5: keep a site if H < 2^64 / s, which in whole numbers is exactly this.
THRESHOLD = (2**64 - 1) // SCALE
COLUMNS = ["spec_version", "a_hash", "b_hash", "scale", "a_entries", "b_entries",
           "shared", "mismatches", "site_jaccard", "mismatch_rate", "est_substitutions"]
ENTRY_COLUMNS = ["name", "profile_hash", "sites", "entries", "entries_sha256",
                 "sketch_sha256"]
M64 = 2**64 - 1


def check(ok, what):
    """Fail on a bad input even under `python -O` (which strips assert)."""
    if not ok:
        raise ValueError(f"bad input: {what}")


def mix64_int(x):
    """The SplitMix64 finaliser with Python integers, as spec issue 48 step 2."""
    x ^= x >> 30
    x = (x * 0xBF58476D1CE4E5B9) & M64
    x ^= x >> 27
    x = (x * 0x94D049BB133111EB) & M64
    return x ^ (x >> 31)


def check_mix64():
    """poc/cast.py mix64 (numpy) must equal the integer form on a few identifiers."""
    ids = [0, 1, 2**60 - 1, 12345678901234567, 0xDEADBEEFCAFE]
    got = mix64(np.array(ids, dtype=np.uint64))
    check([int(v) for v in got] == [mix64_int(i) for i in ids], "numpy mix64 differs")


def read_profile(path):
    """Header fields, the hashed part and the 64-bit site values of a profile."""
    raw = Path(path).read_bytes()
    check(raw[:8] == b"CASTPROF", f"{path}: magic")
    check(len(raw) >= 9, f"{path}: file too short for a profile header")
    vlen = raw[8]
    check(len(raw) >= 19 + vlen, f"{path}: file too short for a profile header")
    version = raw[9 : 9 + vlen].decode("ascii")
    k, input_type = raw[9 + vlen], raw[10 + vlen]
    pos = 11 + vlen
    (count,) = struct.unpack_from("<Q", raw, pos)
    pos += 8
    check(len(raw) >= pos + 8 * count + 16,
          f"{path}: file too short for {count} sites and the positions part")
    words = np.frombuffer(raw, dtype="<u8", count=count, offset=pos).astype(np.uint64)
    pos += 8 * count
    check(raw[pos : pos + 8] == b"CASTPOS1", f"{path}: positions magic")
    ids = words >> np.uint64(2)
    check(np.all(ids[1:] > ids[:-1]), f"{path}: site ids not strictly ascending")
    return {
        "version": version,
        "k": k,
        "input_type": input_type,
        "hash": hashlib.sha256(raw[:pos]).digest(),
        "words": words,
    }


def sketch(p):
    """The sketch entries of profile p, and the bytes of its sketch file (record 0012)."""
    words = p["words"]
    keep = mix64(words >> np.uint64(2)) <= np.uint64(THRESHOLD)
    entries = words[keep]
    body = entries.astype("<u8").tobytes()
    v = p["version"].encode("ascii")
    head = (b"CASTSKCH" + bytes([len(v)]) + v + bytes([p["k"], p["input_type"]])
            + struct.pack("<Q", SCALE) + p["hash"] + struct.pack("<Q", len(entries)))
    return {"id": entries >> np.uint64(2), "allele": entries & np.uint64(3),
            "body": body, "file": head + body}


def rate(num, den):
    return "NA" if den == 0 else f"{num / den:.6f}"


def compare(sa, sb):
    """shared, mismatches, site_jaccard, mismatch_rate, est_substitutions."""
    _, ia, ib = np.intersect1d(sa["id"], sb["id"], assume_unique=True, return_indices=True)
    shared = len(ia)
    mism = int(np.count_nonzero(sa["allele"][ia] != sb["allele"][ib]))
    union = len(sa["id"]) + len(sb["id"]) - shared
    est = "NA" if shared == 0 else str(mism * SCALE)
    return [str(shared), str(mism), rate(shared, union), rate(mism, shared), est]


def main(castp_dir, out, entries_out=None):
    check_mix64()
    if entries_out is None:
        entries_out = out.removesuffix(".tsv") + "_entries.tsv"
    paths = sorted(Path(castp_dir).glob("*.castp"))
    check(paths, f"no *.castp in {castp_dir}")
    names = [p.name.removesuffix(".castp") for p in paths]
    profiles = [read_profile(p) for p in paths]
    first = profiles[0]
    for path, p in zip(paths, profiles):
        for field in ("version", "k", "input_type"):
            check(p[field] == first[field],
                  f"{path}: {field} {p[field]!r} differs from {first[field]!r} in {paths[0]}")
    sketches = [sketch(p) for p in profiles]
    hexes = [p["hash"].hex() for p in profiles]

    # Temporary file first, so a stopped run leaves no half table.
    tmp = f"{out}.tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for i, j in itertools.combinations(range(len(paths)), 2):
            row = [profiles[i]["version"], hexes[i], hexes[j], str(SCALE),
                   str(len(sketches[i]["id"])), str(len(sketches[j]["id"]))]
            fh.write("\t".join(row + compare(sketches[i], sketches[j])) + "\n")
    os.replace(tmp, out)

    tmp = f"{entries_out}.tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(ENTRY_COLUMNS) + "\n")
        for name, h, p, s in zip(names, hexes, profiles, sketches):
            fh.write("\t".join([name, h, str(len(p["words"])), str(len(s["id"])),
                                hashlib.sha256(s["body"]).hexdigest(),
                                hashlib.sha256(s["file"]).hexdigest()]) + "\n")
    os.replace(tmp, entries_out)
    print(f"sketch_reference.py: {len(names)} profiles, "
          f"{len(names) * (len(names) - 1) // 2} pairs, {out}, {entries_out}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(*sys.argv[1:])

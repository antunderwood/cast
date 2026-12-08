"""Write the hand-built profiles for the milestone 3 feedback test (issue 49).

Plain Python integers only (no numpy), so the hash and the threshold here do not
share code with src/sketch.rs or with poc/cast.py.

  H(x)      SplitMix64 finaliser, no seed (SPEC 5)
  keep x    if H(x) <= (2**64 - 1) // 1000, which is exactly H(x) < 2**64 / 1000

Run from the repository root:  python3 tests/test-files/m3/make_sketch_profiles.py
It rewrites a.castp, b.castp and c.castp in this folder and prints the values
that README.md lists. The spec version is the one in src/lib.rs; when that
changes, run this script again.
"""

import hashlib
import pathlib
import re
import struct
import sys

M64 = (1 << 64) - 1
SCALE = 1000
THRESHOLD = M64 // SCALE  # 18446744073709551
K = 31
ID_LIMIT = 1 << (2 * (K - 1))


def h(x):
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9 & M64
    x = (x ^ (x >> 27)) * 0x94D049BB133111EB & M64
    return x ^ (x >> 31)


def kept(x):
    return h(x) <= THRESHOLD


def _unxorshift(y, s):
    x = y
    for _ in range(64 // s + 1):
        x = y ^ (x >> s)
    return x


def h_inverse(y):
    """The identifier whose hash is y (the finaliser is a bijection on 64 bits)."""
    x = _unxorshift(y, 31)
    x = x * pow(0x94D049BB133111EB, -1, 1 << 64) & M64
    x = _unxorshift(x, 27)
    x = x * pow(0xBF58476D1CE4E5B9, -1, 1 << 64) & M64
    return _unxorshift(x, 30)


ROOT = pathlib.Path(__file__).resolve().parents[3]
HERE = pathlib.Path(__file__).resolve().parent
VERSION = re.search(r'SPEC_VERSION: &str = "([^"]+)"', (ROOT / "src/lib.rs").read_text()).group(1)
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def write_profile(path, sites):
    """sites: dict id -> allele letter. Record 0010 layout, positions 0, 0, 1, ..."""
    ids = sorted(sites)
    v = VERSION.encode()
    hashed = b"CASTPROF" + bytes([len(v)]) + v + bytes([K, 0]) + struct.pack("<Q", len(ids))
    hashed += b"".join(struct.pack("<Q", (i << 2) | CODE[sites[i]]) for i in ids)
    pos = b"CASTPOS1" + struct.pack("<Q", len(ids))
    pos += b"".join(struct.pack("<II", 0, n) for n in range(len(ids)))
    path.write_bytes(hashed + pos)
    return hashlib.sha256(hashed).hexdigest()


def main():
    # The first kept and not-kept identifiers from 1 upwards: a plain search.
    keep, drop = [], []
    x = 1
    while len(keep) < 4 or len(drop) < 4:
        (keep if kept(x) else drop).append(x)
        x += 1
    k1, k2, k3, k4 = keep[:4]
    n1, n2, n3, n4 = drop[:4]
    a = {k1: "A", k2: "C", k3: "G", n1: "A", n2: "T", n3: "G"}
    b = {k1: "A", k2: "T", k4: "C", n1: "C", n2: "T", n4: "A"}
    c = {n1: "A", n2: "G"}
    for name, sites in (("a", a), ("b", b), ("c", c)):
        digest = write_profile(HERE / f"{name}.castp", sites)
        print(f"{name}.castp  profile_hash {digest}")
        for i in sorted(sites):
            print(f"  id {i:>6}  allele {sites[i]}  H {h(i):>20}  kept {kept(i)}")
    edge = [h_inverse(THRESHOLD), h_inverse(THRESHOLD + 1)]
    vectors = [0, 1, ID_LIMIT - 1, 0x0123456789ABCDEF & (ID_LIMIT - 1), k1] + edge
    print("hash vectors (id, H):")
    for i in vectors:
        print(f"  {i}  {h(i)}  kept {kept(i)}")
    if "--check-poc" in sys.argv:
        sys.path.insert(0, str(ROOT / "poc"))
        import numpy as np
        from cast import mix64

        ids = sorted(set(vectors) | set(a) | set(b) | set(c))
        poc = mix64(np.array(ids, dtype=np.uint64)).tolist()
        assert poc == [h(i) for i in ids], "poc/cast.py mix64 differs"
        print(f"poc/cast.py mix64 agrees on {len(ids)} identifiers")


if __name__ == "__main__":
    main()

"""Profile hash of an expected profile under the record 0010 layout.

Usage: python3 scripts/profile_hash.py tests/expected/m1/tiny_profile_a.tsv [...]

Input: a TSV with header "site_id<TAB>allele". This is the reference
construction in docs/decisions/0010-profile-file-layout.md; it shares no code
with the Rust crate. tests/feedback_m1.rs holds the hashes it prints.

The version string is part of the hash. Keep the default equal to SPEC_VERSION
in src/lib.rs (issue 31: cast:1-dev.N until the first release).
"""
import hashlib
import struct
import sys
from pathlib import Path


def profile_hash(sites, version="cast:1-dev.1", k=31, input_type=0):
    sites = sorted((i, "ACGT".index(a)) for i, a in sites)
    b = b"CASTPROF" + bytes([len(version)]) + version.encode() + bytes([k, input_type])
    b += struct.pack("<Q", len(sites))
    b += b"".join(struct.pack("<Q", (i << 2) | a) for i, a in sites)
    return hashlib.sha256(b).hexdigest()


if __name__ == "__main__":
    for path in sys.argv[1:]:
        rows = [line.split("\t") for line in Path(path).read_text().splitlines()[1:]]
        print(path, profile_hash((int(i), a) for i, a in rows))

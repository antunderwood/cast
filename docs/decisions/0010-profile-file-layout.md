# 0010. Profile file layout and what the profile hash covers

- Status: proposed
- Date: 2026-12-07
- Deciders: Ant
- Kind: engineering

## Context

SPEC 2.4 asks for a deterministic canonical serialisation: sites in ascending
identifier order, alleles in that order, and a header with the spec version, the
input type and the site count. The profile hash is the SHA-256 of it. SPEC 2.4 also
asks each implementation to keep the contig index and offset of each site, for the
recombination filter (SPEC 4). It does not fix a byte layout. Spec issue #7 lists
the layout (open question 3) and what the hash covers (open question 2) as
proposals for ticket 2 (#12).

Two labs must get the same hash from the same assembly with any implementation, so
the layout has to be exact. Rule 5 of #7 says that reordering contigs, or giving a
contig as its reverse complement, must not change the hash.

## Options considered

1. Text file (one line per site). Easy to read, but larger and with more ways to
   differ (line endings, number format).
2. Binary, positions inside each site record. The hash would change when contigs
   are reordered or reverse-complemented, which breaks rule 5.
3. Binary, two parts: a hashed part with the header and the sites, then a positions
   part outside the hash. Rule 5 holds, and the hash depends only on what the
   distance uses.

## Decision

Option 3. All integers are little-endian.

Hashed part. The profile hash is the SHA-256 of exactly these bytes, which are also
the first bytes of the file:

| Bytes | Content |
| --- | --- |
| 8 | ASCII `CASTPROF` |
| 1 | length L of the spec version string |
| L | spec version, ASCII, for example `cast:1` |
| 1 | k |
| 1 | input type: 0 = assembly, 1 = reads |
| 8 | site count S, unsigned |
| 8 x S | one unsigned 64-bit value per site: `(site_id << 2) \| allele`, with A=0, C=1, G=2, T=3, in strictly ascending order |

`site_id` uses `2(k - 1)` bits, so k is at most 31.

Positions part, not hashed:

| Bytes | Content |
| --- | --- |
| 8 | ASCII `CASTPOS1` |
| 8 | site count S again |
| 8 x S | per site, same order: contig index from 0 in the input file (u32), then the 0-based offset of the site in that contig (u32) |

Nothing follows the positions part. A reader refuses a file with a wrong magic, a
spec version that the reader does not support (issue 27), a k that is even or
outside 3 to 31, a site count that does not fit the file size, an identifier
wider than `2(k - 1)` bits, sites out of order, or extra bytes. The
writer writes to a temporary file and renames it, so a stopped run leaves no
half-written profile.

`cast dist` output, for the record: one header line, then one row per pair in
the order the files were given (1 with 2, 1 with 3, ..., 2 with 3, ...).
`d_per_mb_shared` is computed as `d / n * 1000000` in 64-bit floating point and
written with 3 decimals; it is `NA` when `n = 0`. It is SNPs per million shared
sites, not per million bases. `cast dist` checks that all profiles have the same
spec version and k before it writes anything. Since issue 40, six more columns follow
`d_per_mb_shared`: `d_filtered`, `n_filtered`, `masked_sites`, `masked_differences`,
`w` and `alpha` (the recombination filter, SPEC 4).

Reference construction of the hash, in Python, from a list of (site_id, allele)
pairs. It shares no code with the Rust crate. It is also in
`scripts/profile_hash.py`; `tests/feedback_m1.rs` uses the hashes it gives for
`tests/expected/m1/tiny_profile_{a,b,c}.tsv`. Since issue 31 the version is
`cast:1-dev.N` until the first release; the script's default follows
`SPEC_VERSION`, and the `cast:1` below is the value when this record was written.

```python
import hashlib, struct

def profile_hash(sites, version="cast:1", k=31, input_type=0):
    sites = sorted((i, "ACGT".index(a)) for i, a in sites)
    b = b"CASTPROF" + bytes([len(version)]) + version.encode() + bytes([k, input_type])
    b += struct.pack("<Q", len(sites))
    b += b"".join(struct.pack("<Q", (i << 2) | a) for i, a in sites)
    return hashlib.sha256(b).hexdigest()
```

## Consequences

- Same sites and alleles, same hash, whatever the contig order, contig strand,
  contig names, line wrapping or letter case of the input. This is rule 5 of #7.
- The hash also changes when the spec version, k or input type changes, so a hash
  never stands for two kinds of profile.
- The hash does not say where a site is. Two assemblies of one isolate that differ
  only in contig breaks get the same hash if they keep the same sites.
- 16 bytes per site in all (8 hashed, 8 positions), plus a header of under 50
  bytes. Compression is left for later; it would not change the hash, which
  covers the uncompressed hashed part.
- k above 31 needs a new layout and so a new spec version.
- Tests: `tests/feedback_m1.rs` checks the hashes of the three small test genomes
  against the Python construction above, the stored positions against the 14
  kept windows of `tests/expected/m1/hand_windows.tsv`, and that damaged files
  are refused. Ticket 5 (#15) tests rule 5 on the simulated set.

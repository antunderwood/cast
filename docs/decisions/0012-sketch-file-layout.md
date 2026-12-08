# 0012. Sketch file layout

- Status: proposed
- Date: 2026-12-08
- Deciders: Ant
- Kind: engineering

## Context

SPEC 5 defines the site-keyed sketch. The plan (milestone 3) asks for "a compact
self-describing format carrying the spec version and scale", and for
bit-identical sketches from the same profile. Spec issue 48 (approved by Ant,
2026-12-08) adds: the sketch is made from a profile file only; the scale is
pinned at 1000 by the spec version (SPEC 1), so it is not a user option; and the
file carries no hash of its own, because the source profile hash identifies it
(Ant, card, 2026-12-08).

## Options considered

1. Reuse the profile layout (record 0010) with a new magic: simple, but it has no
   place for the scale or the source profile hash.
2. A new layout with the scale and the source profile hash in the header, and the
   entries in the same 64-bit form as the profile: one reader rule for both files.
3. A compressed layout (gap coding of identifiers): smaller, but a second encoding
   to keep byte-identical across implementations, for about 10 kB per genome.

## Decision

Option 2. All integers are little-endian.

| Bytes | Content |
| --- | --- |
| 8 | ASCII `CASTSKCH` |
| 1 | length L of the spec version string |
| L | spec version, ASCII, for example `cast:1-dev.1` |
| 1 | k |
| 1 | input type: 0 = assembly, 1 = reads (copied from the profile) |
| 8 | scale s, unsigned |
| 32 | SHA-256 profile hash of the source profile (record 0010), raw bytes |
| 8 | entry count S, unsigned |
| 8 x S | one unsigned 64-bit value per entry: `(site_id << 2) \| allele`, with A=0, C=1, G=2, T=3, in strictly ascending order |

An entry is a profile site whose identifier hash `H` (SplitMix64 finaliser, no
seed) satisfies `H < 2^64 / s`, computed as `H <= floor((2^64 - 1) / s)`.
Nothing follows the entries. A reader refuses a file with a wrong magic, a spec
version that the reader does not support, a k that is even or outside 3 to 31,
an unknown input type, a scale other than the one the spec version pins, an
entry count that does not fit the file size, an identifier wider than
`2(k - 1)` bits, an entry whose hash fails the keep rule, entries out of order,
or extra bytes. The writer writes to a temporary file and renames it.

`cast sketch-dist` output: one header line, then one row per pair in the order
the files were given (as `cast dist`). Columns: `spec_version`, `a_hash`,
`b_hash` (source profile hashes, lowercase hex), `scale`, `a_entries`,
`b_entries`, `shared`, `mismatches`, `site_jaccard`, `mismatch_rate`,
`est_substitutions`. The two rates are written with 6 decimals and are `NA` when
their denominator is 0. `est_substitutions` is `NA` when `shared` is 0, because
there is no evidence and a 0 would read as "identical" (Ant, 2026-12-08).
`cast sketch-dist` checks that all sketches have the same
spec version, k and scale before it writes anything.

## Consequences

- A genome with about 1.26 million sites (`sites_per_genome_median` in `poc/results.json`) is expected to give about 1,265 entries
  and a file of about 10 kB (71 bytes of header with `cast:1-dev.1`, plus 8 bytes per entry).
- The sketch file is a fixed function of the profile's hashed part, so the
  profile hash identifies the sketch. A later change to the hash, the keep rule
  or the scale raises `cast:1-dev.N` (Ant, 2026-12-08).
- Enforced by `tests/feedback_m3.rs` (layout, size, same bytes twice) and the unit
  tests in `src/sketch.rs` (hash values, keep rule at its edge).

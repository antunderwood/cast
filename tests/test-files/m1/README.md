# Milestone 1 test assemblies

Three hand-designed assemblies: `a.fa` and `b.fa` of 310 bp each, `c.fa` of
220 bp. They are the fast test input for `cast profile` and `cast dist` (spec issue 7, section 5). Kind: synthetic, no real
isolate data. Licence: same as the repository.

Rebuild: `python3 tests/test-files/m1/make_test_files.py` (standard library only,
seed 20261207). The files are committed; the script shows how they were made.

All offsets are 0-based positions in the contig as written in that file. In
`b.fa`, contig `b_c2_rc` is reversed, so its offset x is offset 139 - x of `a_c2`.

## a.fa

| Contig | Length | Feature | Offsets | What it tests |
| --- | --- | --- | --- | --- |
| a_c1 | 170 | lowercase stretch | 20 to 45 | soft-masked bases count as uppercase |
| a_c1 | 170 | palindromic window | 80 to 110 (centre 95) | right flank = reverse complement of left flank; strand cannot be decided, window removed |
| a_c1 | 170 | duplicated 31-mer, copy 1 (forward) | 125 to 155 | single-copy filter |
| a_c2 | 140 | duplicated 31-mer, copy 2 (reverse complement) | 10 to 40 | single-copy filter counts both strands |
| a_c2 | 140 | N | 85 | every window that holds it is removed (31 windows) |
| a_c2 | 140 | IUPAC R | 125 | removed like N (15 windows, because 125 is within 15 bases of the contig end) |

Lines wrapped at 70 characters.

## b.fa

The same genome as `a.fa` with these changes:

- 2 substitutions: a_c1 offset 60 G to A, and a_c2 offset 60 A to C (`b_c2_rc`
  offset 79, where it reads C to G).
- All uppercase.
- Contigs in the other order. Contig 2 is given as its reverse complement (`b_c2_rc`).
- Lines wrapped at 60 characters.

## Expected results, by hand

- Windows in a.fa: (170 - 30) + (140 - 30) = 250.
- Removed: 1 palindromic, 2 duplicated (one window per copy), 31 around the N, 15
  around the R. Kept: 250 - 49 = **201 sites**. b.fa also keeps 201.
- A substitution changes the allele of 1 site and the flanks of the 30 windows
  around it, so those 30 identifiers are not shared. Substitution 2 is at offset
  60, and the windows centred at 70 to 75 already hold the N, so it removes only 24
  more. Shared sites **n = 201 - 30 - 24 = 147**.
- **d = 2**: the 2 substitution sites keep their identifiers and differ in allele.

## c.fa: a repeat copy with an ambiguous middle base

One contig, 220 bp, seed 20261208. Repeat D: the 31-mer at offsets 10 to 40 is
copied to offsets 80 to 110, and the copy has N at its middle base (offset 95).
Repeat E: offsets 130 to 160 copied to 180 to 210, with R at offset 195.

The flanks of each second copy are clean, so its site identifier exists. SPEC 2.3
counts it, so the first copy is not single-copy and leaves the profile (Ant's
decision, 2026-12-07). The Python PoC does not count it and keeps the first copy.
This is the only case where the expected values differ from the PoC.

Biology: one IS copy with low coverage gets an N in one lab's assembly. Under the
PoC rule the other copy then looks unique, and two labs can compare paralogs and
call a false SNP (record 0007).

Hand count: 220 - 30 = 190 windows. 31 hold the N (centres 80 to 110). 25 hold the
R (centres 180 to 204; the last window of the contig is centred at 204), so 56
are removed. The two
first-copy windows are not single-copy. Kept: 190 - 56 - 2 = **132 sites**
(the PoC keeps 134).

## Expected values

`tests/expected/m1/` holds the full expected profiles and 25 windows written out
base by base (`hand_windows.tsv`). `scripts/record_poc.py` makes them with the PoC
and checks them against a separate brute-force method.

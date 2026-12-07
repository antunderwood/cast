# Milestone 1 expected values (from the Python proof of concept)

Made by `python3 scripts/record_poc.py`. Check with `python3 scripts/record_poc.py --check`.
The Rust `cast` tool must reproduce these values with tolerance 0 (spec issue 7,
independent check 2).

| File | Content |
| --- | --- |
| `tiny_profile_a.tsv`, `tiny_profile_b.tsv`, `tiny_profile_c.tsv` | every (site_id, allele) of `tests/test-files/m1/a.fa`, `b.fa`, `c.fa`, ascending site_id |
| `poc_differs_c.tsv` | the 4 sites of `c.fa` that the PoC keeps and SPEC 2.3 removes |
| `tiny_pairs.tsv` | d and n for a and b, and for each file with itself |
| `hand_windows.tsv` | 25 windows written out base by base, with identifier, allele and filter outcome |
| `sim_profiles.tsv` | per simulated assembly: SHA-256 of the input FASTA, site count, PoC profile digest |
| `sim_pairs.tsv` | d and n for all 2,415 pairs of the 70 simulated assemblies |
| `provenance.json` | Python and numpy versions, PoC script hashes, seed, definitions |

## Read this before you use these files

- **The digest is not the profile hash.** `poc_profile_digest` is the SHA-256 of the
  text with one line `<site_id as decimal>\t<allele>\n` per site, in ascending
  site_id order. It is a test digest only. The SPEC 2.4 profile hash needs a byte
  layout, which is not decided yet (spec issue 7, open question 3). A Rust test
  must build this text to compare.
- **Pairs.** The spec gate is the 1,770 pairs of the 60 lab A assemblies (names
  ending `@labA`). `sim_pairs.tsv` also holds the 645 pairs that include one of the
  10 lab B assemblies.
- **How independent the check is.** On the tiny files, the PoC output is compared
  with a second, brute-force method written on strings by the same author. Both
  follow the same reading of the filter rules, so the agreement shows that the
  bit packing and strand handling are right. It does not show that the rules are
  right. Two parts are by hand: the site count, n and d (`tests/test-files/m1/README.md`),
  and the filter outcome of each of the 25 windows. A review agent checked the 21
  rows of a.fa and b.fa with a third program of its own. No person has yet checked
  the identifiers and alleles in `hand_windows.tsv`. On the simulated set, the PoC is
  the source of expected values; the brute-force method agrees on 2 assemblies
  (OB00 from lab A and lab B). The simulated set has no N, no lowercase and no
  reverse-complemented contigs, so it does not test those rules.
- **Planned differences from the PoC.** For the single-copy filter, a window
  still counts as a copy when its flanks are clean and its middle base is N or an
  IUPAC code (decision of 2026-12-07, issue 11), and when exactly one flank character
  is not A, C, G or T, under all 4 spellings of that position (decisions of
  2026-12-07, issue 13). The PoC counts neither. Only `c.fa` has these cases:
  `tiny_profile_c.tsv` follows SPEC 2.3 and `poc_differs_c.tsv` lists the 4
  sites the PoC keeps. The issue 13 rule changed c.fa from 132 to 130 sites; the
  2 sites it removed are copies of a planted repeat (the copies are identical; the N and R in c.fa replaced a C and a G) (`tests/test-files/m1/README.md`). On a.fa, b.fa and the simulated set the two rules give the same result.

# Milestone 3 expected values (site-keyed sketch, issue 51)

| File | Content |
| --- | --- |
| `sim_sketch_entries.tsv` | per lab A assembly of `poc/sim.py` (seed 20261204): name, profile hash, profile site count, sketch entry count, SHA-256 of the entries, SHA-256 of the whole sketch file (record 0012), from `scripts/sketch_reference.py` |

## How it was made

    scripts/run_parity.sh SIM_DIR
    cp SIM_DIR/sketch_reference_entries.tsv tests/expected/m3/sim_sketch_entries.tsv

`scripts/run_parity.sh` profiles the 60 lab A assemblies with `cast profile` into
`SIM_DIR/castp`, sketches them with `cast sketch` into `SIM_DIR/casts`, and runs
`scripts/sketch_reference.py` on the profiles. Made with Python 3 and numpy 2.5.3,
with profiles of spec version `cast:1-dev.1`.

## Results of one run (2026-12-08)

All from the output of `tests/parity_sketch.rs` in
`scripts/run_parity.sh SIM_DIR`, Linux x86_64:

| Measure | Value |
| --- | --- |
| Rust sketch files equal to the Python ones, byte for byte | 60 of 60 |
| `cast sketch-dist` rows equal to the Python rows, byte for byte | 1,770 of 1,770 |
| Recall of true neighbours within 25 SNPs at `mismatches <= 2`, 40 outbreak isolates, each with at least 1 true neighbour (gate: 100%) | mean 1.0000, min 1.0000 |
| Pairs with truth above 10,000 SNPs and 0 mismatches (gate: 0) | 0 of 281; min mismatches 5 |
| Distinct site identifiers kept, over the union of the 60 profiles (gate: 99.9% binomial interval, normal approximation, \|z\| <= 3.2905) | 2,448 of 2,555,124; interval 2,389 to 2,721; z = -2.12 |
| Sketch file size (gate: 71 + 8 x entries) | median 9,715 bytes, all 60 equal to the formula |
| Entries per sketch (report) | median 1,205.5, min 1,141, max 1,297 (PoC median 1,205) |
| Per-isolate entry count z against Binomial(sites, 1/1000) (report) | min -2.89, median -1.88, max -1.23 |
| Candidate set size per outbreak isolate, `mismatches <= 2` (report) | mean 49.0, min 49, max 49 (PoC mean 49.0): the 39 other outbreak isolates and L1_bg0 to L1_bg9 |
| Pairs with no shared sketch site | 0 |
| `run_parity.sh` run time on one machine (a cloud Linux container), with the 70 assemblies already in SIM_DIR | 420 s |

`est_substitutions` (= mismatches x 1000) against the truth `pan` and the full
profile `d` (`cast::distance`), all 1,770 lab A pairs (report):

| truth | pairs | mean truth | mean profile d | mean est | mean shared sketch sites | share est 0 | max mismatches |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0-25 | 678 | 16.4 | 26.1 | 0.0 | 1145.2 | 1.000 | 0 |
| 26-100 | 102 | 27.6 | 40.0 | 0.0 | 1127.1 | 1.000 | 0 |
| 101-1000 | 465 | 280.5 | 280.8 | 200.0 | 1117.5 | 0.802 | 2 |
| 1001-10000 | 244 | 9561.8 | 4882.5 | 6041.0 | 855.6 | 0.000 | 7 |
| 10001-100000 | 281 | 15586.0 | 7884.6 | 6206.4 | 662.4 | 0.000 | 8 |

Reading it by bin:

- Up to 100 true SNPs the estimate is 0 for every pair, as SPEC 5 says: it
  cannot tell outbreak pairs apart. It is a shortlist step, not a distance.
  Profile d is above the truth here because of the imports (see Limits).
- 101 to 1,000: profile d equals the truth on average (280.8 against 280.5).
  The gap between est (200.0) and the truth is sampling noise: with about 1,100
  shared sketch sites, a pair is expected to have about 0.28 mismatches, and est
  moves in steps of 1,000. The pairs share lineages, so the 465 values are not
  independent.
- Above 1,000: profile d is about half of `pan` between lineages (4882.5 of
  9561.8, 7884.6 of 15586.0), because `pan` also counts differences at sites
  that are not shared single-copy sites. est tracks d, not `pan`, with large
  noise (at most 8 mismatches): 6041.0 against 4882.5 and 6206.4 against 7884.6.

## How independent the check is

`scripts/sketch_reference.py` was written from SPEC 5, record 0012 and spec issue
48 by an author other than the one of `src/sketch.rs`, without reading that file.
It uses `mix64` from `poc/cast.py` (checked at start against an integer-only form
of the SplitMix64 finaliser) and the keep rule `H <= floor((2^64 - 1) / 1000)`.
It builds the sketch file bytes itself from record 0012. It reads the profile
files that the Rust code wrote, so the two share the profiles; those are checked
against the PoC separately (`tests/expected/m1/sim_profiles.tsv`).
Recall uses the simulation truth (`pan` in truth.json), not either implementation.

## Limits

- Truth `pan` excludes the imports: `poc/sim.py` computes it from the tree
  sequences before the 15 kb import is written into OB05 and OB17. So outbreak
  pairs with an import have a profile d far above the truth: OB05 with OB06,
  truth 6, profile d 95; OB17 with OB27, truth 3, profile d 118 (77 such pairs,
  mean truth 18.2, mean profile d 121.3; all printed by the test above). These
  imports add about 100 SNPs, so about 0.1 expected sketch mismatches, and all
  77 pairs have 0. They did not test the false-split risk. The chance that an
  import alone gives 3 or more mismatches at scale 1000 (Poisson, mean =
  SNPs / 1000):

  | import SNPs | P(3 or more mismatches) |
  | --- | --- |
  | 500 | 0.0144 |
  | 1,000 | 0.0803 |
  | 2,000 | 0.3233 |
  | 3,000 | 0.5768 |

  Recompute with:

      python3 -c 'import math; [print(s, round(1-math.exp(-s/1000)*(1+s/1000+(s/1000)**2/2),4)) for s in (500,1000,2000,3000)]'

  The recombination filter does not act on sketches.
- The recall gate is close to vacuous on this set. Every outbreak pair (780
  pairs, truth at most 32) has 0 mismatches, and every outbreak isolate's
  candidate set is the 39 other outbreak isolates plus L1_bg0 to L1_bg9. It
  catches nothing that the parity check misses, and every within-outbreak pair
  gives est 0. The gate on pairs above 10,000 true SNPs is the one that an
  empty sketch, or a bug that hides allele differences, would fail.
- Recall of 100% here says nothing about a real dominant clone (spec issue 48,
  independent check 5).
- The 60 per-isolate entry counts are all below their binomial mean. The isolates
  share most of their sites, so the counts are one correlated draw, not 60
  independent ones, and are a report. The gate is on the union of distinct
  sites, where z = -2.12.
- The simulated genome is uniform random sequence, so the binomial check says
  nothing about GC content or low-complexity effects on which sites are kept in
  real genomes.

## When to record again

A change to a profile (a new spec version) or to the sketch (hash, keep rule or
scale, which also raises the spec version) changes these values. Record them
again with the commands above, in the same change.

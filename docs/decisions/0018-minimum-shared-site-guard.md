# 0018. Flag a result when n is under half the species median, and keep a flagged genome out of founding and bridging

- Status: proposed (draft of 2026-12-19; revised 2026-12-22, SPEC 3.2 added, not in force)
- Date: 2026-12-19
- Deciders: Ant
- Kind: scientific

## Context

`d` is only comparable when `n` is large enough. A distance on a small shared set is
biased low, because the sites that a poor assembly loses are sites that could have
differed. The Ion Torrent and ONT genomes of the platform checks had `n` 5 to 10 times
lower than Illumina genomes of the same species. The project concluded that a call
should be refused when `n` is low, but the specification had no record for it (records
run 0000 to 0017), so nothing applied it. The manuscript reported it as adopted in
principle only.

## Options considered

1. No guard: `d` and `n` are reported and the reader judges. A low-`n` pair looks close.
2. Refuse to print `d` for a low-`n` pair. Loses the figure a reader may still want.
3. Flag, do not delete (chosen): `d` and `n` are always printed and the result carries
   `low_n`; a flagged genome keeps a label and is not eligible to found or to bridge,
   as for a `mixed` genome (record 0017).

## Decision

1. A result is flagged when `n * 2 < median_n` of the species (whole numbers, so a pair
   at exactly half the median is not flagged and one at 0.49 is). The fraction 1/2 is a
   parameter of the spec version. It was set from the 5 to 10 times `n` deficit of Ion
   Torrent and ONT genomes and has not been tuned on outcome data.
2. A genome is also flagged when its read mask has low read support (record 0017, fewer
   than half the bases tested). That condition is already the `mixed` flag, so it needs
   no second word.
3. `median_n` per species is data fixed by the spec version: `data/min_n.tsv`, read at
   build time, with the panel, the number of genomes, the date and the command beside
   each value. A species with no value has no guard, and `--min-n-guard` is refused for
   it, as `--mask-reports` is for a species with no mixture limit.
4. Values for the four species calibrated first (panel: RefSeq complete genomes,
   "latest refseq", 24 genomes spread evenly over the UID-sorted esearch list of
   2026-12-19; 23 for SAL; median of `n` over all panel pairs from `cast dist
   --recomb-filter off`; commands in `manuscript/rust/panel/`):

   | Code | Species | Panel genomes | Median n | 5th percentile n | Pairs under half the median |
   | --- | --- | --- | --- | --- | --- |
   | SAL | S. enterica | 23 | 3,236,389 | 2,921,534 | 0 of 253 |
   | KPN | K. pneumoniae | 24 | 4,094,532 | 3,992,897 | 0 of 276 |
   | MTB | M. tuberculosis | 24 | 4,239,335 | 4,197,648 | 0 of 276 |
   | SPN | S. pneumoniae | 24 | 1,477,196 | 1,441,435 | 0 of 276 |

   KPN, MTB and SPN are proposed codes: `SPECIES_CODES` holds only SAL, so they take
   effect with the species codes (spec version change, SPEC 7.5). Other species are
   listed as unset.
5. Where it acts: `cast dist --min-n-guard SPECIES` and `cast bracket --min-n-guard
   SPECIES` add a column `low_n`. `cast name build --min-n-guard` and `cast name assign
   --min-n-guard` flag a genome whose best `n` with the genomes named before it (the
   public genomes, for `assign`) is under half the median: its record carries the flag
   word `low-n`, it founds nothing, keeps the levels it joined, and the merged view joins
   no two clusters through it. The first genome of a species has no reference set and is
   not flagged. `d` and `n` are never changed by the flag.

## Consequences

- The panel is complete genomes, so a draft assembly of the same species has a lower `n`
  and is flagged more often than the panel suggests; no draft panel was run. The median
  of a whole species (S. enterica) is a median over serovars, so a distant serovar can
  sit near the 5th percentile (2.9 Mb against 3.2 Mb here) but never under half.
- The panel is public complete genomes, not the founder set, because no founder table
  exists for KPN, MTB or SPN. Using the founder set of a snapshot is an alternative; the
  data format carries the panel name for that.
- A flagged low-`n` genome that would have founded is not a founder, so labels of later
  genomes do not depend on it, as for `mixed`.
- Limits: only SAL, KPN, MTB and SPN have a median; ECO, CJE, SAU and LMO are `unset` and `--min-n-guard` is refused for them (two of the four species of the calibration study have no guard). No panel numbers exist yet for them, so none are entered; the panel script takes `SPECIES=` and can be run for them. The SAL median (3,236,389) comes from diverse complete genomes of the whole species and is lower than the 4.2 million shared sites of Illumina outbreak sets of one lineage; both are right for what they measure, and the guard floor is half of the former.
- Limits: `cast name migrate` does not re-apply the guard, so a migration drops the flag
  from the records it rebuilds; the public records of `name build` list a low-`n` genome
  without a `mixed` mark in other genomes' lists (the flag lives in its own record, and
  the merged view reads it there); the guard is not per platform (open question).
- Tests: `tests/min_n_guard.rs`, `tests/feedback_outbreak.rs::low_n_private_isolate_never_bridges`,
  unit tests in `src/minn.rs` (boundary both sides, no overflow, no-value refusal,
  per-version lookup, data format).

## Revision of 2026-12-22

- Ant kept the fraction 1/2 (card of 2026-12-22). The spec says the guard catches a gross
  loss of sites only, and gives the floor as a share of the n of a typical outbreak pair:
  0.38 (SAL), 0.25 (ECO), 0.32 (CJE).
- Medians now measured for ECO (2,433,842.5) and CJE (965,850) on 24-genome panels of
  2026-12-21 (`review3/F-cjejuni-minn.md`). They are not in `data/min_n.tsv` because the
  accession lists are not fixed, the ECO median is not a whole number and the median
  moves with the panel (ECO 2.37 to 3.09 million over 2,000 subsets of 16). SAU and LMO
  have no measurement.
- No test on fresh data exists for ECO or CJE. The read-level twin test (downsampled
  reads, 50x to 10x) is not run. It needs reads and more than 30 minutes of compute.
- The statement "1 Campylobacter pair at exactly 0.50" of the supplement used half the
  median of the study pairs. With the panel constant, 0 pairs are refused.
- Flag or refuse: flag only (decision of 2026-12-22, taken under Ant's instruction to work
  independently; Ant can reverse it). `d` and `n` are always printed, the pair carries
  `low_n`, and it cannot found a cluster or bridge two clusters.
- Higher floor: the downsampled-read twin test (50x to 10x, ECO and CJE) is the way to set
  one. Until it runs, 1/2 stays.

## Open points

1. Panel: public complete genomes (used) or the founder set of the snapshot.
2. Whether 0.5 of the median is final or should be per platform.
3. Whether a low-`n` pair should be refused in `cast dist` output (this draft only flags).

# 0008. Scan recombination filter windows in both directions and cut them at contig ends (a decision record)

- Status: accepted (Ant, 2026-12-07 at 08:44 UTC)
- Date: 2026-12-07
- Deciders: Ant
- Kind: scientific

## Context

SPEC 4 tested every window of `w` consecutive sites that starts at a mismatch and lies within a single contig. Record 0002 added the scan in B's contig order. The flank rescue study (`analysis/flank_rescue/README.md`, section "The recombination filter needs two changes") found two defects on the PoC simulated population (`poc/sim.py`):

1. A window that would cross a contig end was dropped, not cut. Import SNPs within `w` sites of a contig end then escape the scan in that genome's order. The lab B re-assembly of the recombinant OB05 (120 more contig breaks, 2 injected base errors) moved exact filtered `d` against 39 outbreak isolates by 1 to 16. For OB05 against OB19 (truth 11), it went from 11 to 27 (`python3 check_filter.py DATA results`, set X; `python3 diagnose_filter.py DATA`, part 3).
2. Windows ran forward only. With B's contigs reverse-complemented and in reverse order, filtered `n` changed in 7 of 20 PoC pairs, and exact filtered `d` changed in 2 between-lineage pairs (`python3 check_invariants.py DATA results/invariants.json`). Two labs can write the same assembly in opposite orientation.

Both break the CLAUDE.md determinism invariant in practice: the same two isolates can get different filtered values from different labs.

## Options considered

1. Test the window that starts at each mismatch and the window that ends at it, inside each contig, and cut both at the contig ends; mask the union over both genomes' orders. Free of contig orientation and contig order by construction; masks slightly more next to contig ends.
2. Keep forward windows, but cut them at contig ends instead of dropping them. Fixes defect 1 only; the result still depends on contig orientation.
3. Leave SPEC 4 as written until milestone 2 and list the defects under its known behaviour.

## Decision

For a pair (A, B), order the shared sites by A's contigs and offsets. Inside each contig, for every mismatch, take the window of up to `w` sites that starts at the mismatch and the window of up to `w` sites that ends at it. A window stops at the contig end. Mark all sites of a window that holds at least `T` mismatches. Repeat in B's contig order with the same `lambda`, `T` and `w`. Remove the union of the marked sites from `d` and `n`, and report the masked count. SPEC 4 steps 4 to 6 and SPEC 8 carry this text.

## Consequences

Filtered `(d, n)` no longer depends on contig orientation, contig order or argument order. On the PoC sets, option 1 (`recomb_filter_free` in `analysis/flank_rescue/rescue.py`) gave the lab B copy of OB05 a change of 1 to 2, which is its injected errors. It gave identical results under contig reversal for 20 of 20 pairs, and no change on 60 clonal and 60 mid-distance sample pairs. Sites within `w` of a contig end can be masked more often than before. Milestone 2 needs two property tests: filtered `(d, n)` of (A, B) equals that of (B, A), and equals that with every contig of B reverse-complemented and the contig order reversed. The estimate of `lambda` from the unfiltered `d` (review 2026-12-04, section 2.2; F2 in the study) is separate and is not decided here. Most evidence is from simulated genomes. On 4 public closed-genome pairs, F1 gave the same filtered values with B reverse-complemented, while SPEC 4 as written changed filtered `n` in 3 of 4 pairs (`python3 -I real_pairs.py REAL results` in `analysis/flank_rescue/`).

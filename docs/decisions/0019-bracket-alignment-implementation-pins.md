# 0019. Pins for the Rust implementation of bracket alignment (R2, record 0009)

- Status: proposed (draft of 2026-12-19, not posted; amends 0009 once accepted)
- Date: 2026-12-19
- Deciders: Ant
- Kind: scientific

## Context

Record 0009 states R2 in prose. Writing it as Rust (`src/bracket.rs`, `cast bracket`)
needed choices that the record does not fix, and two faults of the Python prototype
(`c21/r2_proto.py`) were not carried over.

## Decision

Each item is what the code does and what the tests check.

1. **Anchors are verified.** The profile gives each shared site's contig and offset. The
   code recomputes the identifier and the canonical allele from the assembly at that
   position and refuses the pair (an error, not a wrong answer) if either differs, so a
   profile cannot be paired with another assembly. The same read gives the strand of the
   canonical identifier.
2. **Same relative strand is checked, not inferred.** A bracket needs both anchors on
   one contig in each genome, the same relative strand for both anchors, and B's anchors
   adjacent in the order the strand predicts. The prototype took the orientation from
   the offsets only.
3. **Ambiguity is never a substitution.** For equal-length stretches a column in which
   either base is not A, C, G or T leaves both stretches before anything is counted
   (the prototype's rule, kept); with different lengths and an ambiguous base the bracket
   is skipped. The alignment only ever sees A, C, G and T, and the tests try every
   IUPAC code, a gap character and N, in one genome and in both.
4. **The filter is symmetric.** It runs in A's order and in B's order and removes the
   union (record 0008). The prototype ran it in A's order only, which broke invariance
   (F5, round 1). The items it acts on are the shared sites and the substituted bases of
   brackets, the latter placed between their two anchors in both orders; `lambda`, `T` and
   the window use the count of those items, and `T` is the code of SPEC 4 (`recomb::threshold`).
5. **n.** `n` is exact `n` plus the aligned bases of the compared brackets (match or
   mismatch columns; identical stretches count their length; ambiguous columns do not).
   After the filter, each removed position takes 1 from `n`.
6. **Alignment.** Affine global alignment, costs 10, 12 (gap open) and 3 per gap base, lowest
   (cost, substitutions, gaps) in that order, symmetric in its two arguments; a gap next
   to a gap of the other sequence is a new gap. Equal-length stretches with at most 2
   differences are counted directly, so an insertion and a deletion a few bases apart
   whose stretches have equal length and at most 2 differing columns are counted as
   substitutions (by the record's rule).
7. **Reported beside d:** exact `d` and `n`, bracket substitutions, indel events, aligned
   bases, brackets compared, skipped brackets by reason, and the filter's masked
   positions and differences.
8. **Information-theoretic ambiguity.** A SNP next to an indel is not countable when one
   indel of another stretch explains the whole difference. In the held-out spike-in this
   was 2 of 60 events (Python) and 2 of 60 (Rust, a different random stream); the Rust
   harness leaves such events out of the truth, checking each by construction.
9. **Review fixes (2026-12-19).** The divergence rule is a share of the aligned bases, and it is applied to the direct comparison too (the code had used the longer stretch and skipped the rule for 2 or fewer differences). The filter items are the shared sites plus the substituted bracket bases; the wording of record 0009 item 6 was changed to say so, not the code, because numbering every aligned base as a filter item would change the filtered `d` and has not been tested. Open: whether the filter should also count matching bracket bases as items.

## Consequences

- `cast bracket` needs both profiles and both (masked) assemblies. Names, sketches and
  indexes stay on exact sites.
- R2 `d` is never below exact `d` (property test).
- Pairs on the same genome with two close indels are a known weak spot (item 6).
- Tests: `tests/bracket_conformance.rs`, `tests/bracket_props.rs`, `tests/flank_spike.rs`,
  unit tests in `src/bracket.rs`.

# 0002. Make the recombination filter symmetric by masking the union of both scans

- Status: accepted (Ant, 2026-12-08)
- Date: 2026-12-04
- Deciders: Ant
- Kind: scientific

## Context

SPEC 4 orders shared sites by isolate A's contigs and scans windows inside A's contigs only. The 2026-12-04 review (`reviews/cast-review-2026-12-04.md`, section 2.2) showed that the filtered `n` changes with argument order: (19, 194830) for A,B and (19, 194949) for B,A, when B's assembly breaks inside a 4 kb import. This breaks the symmetry invariant in CLAUDE.md and SPEC 8. The check script (`r.py`, using `poc/cast.py`) is printed in that review, which sits in the project's shared files, not in this repo. Under the CLAUDE.md rule these numbers are not yet reproducible from the repo; add the script under `poc/` or `tests/` before citing them elsewhere.

## Options considered

1. Scan in both contig orders and mask the union: symmetric by construction, masks slightly more sites.
2. Scan only in the contig order of the isolate with the smaller profile hash: symmetric and cheaper, but the side is arbitrary.
3. Leave SPEC 4 as is until milestone 2.

## Decision

For a pair (A, B), run the SPEC 4 window scan once in A's contig order and once in B's contig order, with the same `lambda`, `T` and `w`. Remove the union of the marked sites from both `d` and `n`, and report the masked count.

## Consequences

Filtered `(d, n)` is symmetric by construction. The filter costs two scans. Milestone 2 needs a property test: filtered `(d, n)` of (A, B) equals that of (B, A). The open point on `lambda` from the unfiltered `d` (review 2.2) is separate and is not decided here. SPEC.md section 4 needs an edit to match; this is not done yet.

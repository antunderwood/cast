# 0006. Use public records only to exclude or flag; confirm a match by direct comparison

- Status: proposed
- Changed by: 0015 (public data no longer excludes; 2026-12-11)
- Date: 2026-12-04
- Deciders: Ant
- Kind: scientific

## Context

A receiving lab holds its own isolate A and reads the record of isolate B (decision 0005). For any public genome F named in B's record, the lab can compute d(A, F). The triangle rule gives L = |d(A,F) - d(B,F)| and U = d(A,F) + d(B,F). If r is the distance from A or B to the nearest such F, then L >= d(A,B) - 2r, so B is surely excluded only when the true d is above t + 2r. The triangle rule is exact only if A, B and F share the same sites. A SNP in DNA that A and B share but F lacks is invisible to F, so L can be too high and give a false exclusion.

## Options considered

1. Conclusions: exclude or flag, confirm directly (chosen); also rule in when U <= t.
2. Margin: 2 SNPs, then set by validation (chosen); none; growing with r.
3. New clone with no close public relative: sentinel deposit; bilateral anchors; both, sentinel first (chosen).

## Decision

From public records alone, a lab may conclude only:

- **Excluded** at threshold t if L > t + m, where L is the best lower bound over all founders and anchors in both records, and m = 2 SNPs until validation sets m per species.
- **Candidate** otherwise.

A match is **confirmed** only by d(A, B) computed directly after a private exchange of genomes. Shared founder names are supporting evidence, not confirmation.

When a new clone has no public genome close to it, the spec advises an early deposit of one sentinel isolate, which founds the clone for all labs. Where a lab cannot deposit, two labs may exchange one isolate privately and use it as F for their other isolates.

## Consequences

- No false rule-in from public data. The cost is more candidates in a blind band from t to t + 2r.
- Validation: measure the false-exclusion rate of the bounds as a function of r and of n, per species, and set m from it.
- The spec needs a short section on sentinel deposit and bilateral anchors.

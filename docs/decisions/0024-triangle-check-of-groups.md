# 0024. Report a triangle check with the cap and the slack for every chain in a merged group

- Status: proposed (draft of 2026-12-21; deciders to confirm)
- Date: 2026-12-21
- Deciders: Ant
- Kind: scientific

## Context

The merged view is single linkage (SPEC 7.9). Two genomes can sit in one group while
`d(A, C)` is above `t`. CAST distances are not a metric: each pair is compared on its own
shared sites and its own filter. The lemma of 20 December 2026 shows that for a
triple the break `v = d(A,C) - d(A,B) - d(B,C)` is at most `U`, the number of A to C
differences that B cannot see. The bound held on 5.5 million triples of four sets. It
also found that the uniform Poisson model of `U` is wrong (hidden differences are 4 to
118 times more frequent than chance) and that the cap cannot be computed from published
`d` and `n` alone. It needs the identifiers of the differences.

## Options considered

1. Say nothing: the report gives the chain length only (today).
2. Report a model estimate of the break from `d` and `n`: wrong by the lemma.
3. Report the exact cap from the identifiers where they are known, and an estimate,
   labelled, where they are not (chosen).
4. Remove the chain from the group when it breaks: changes labels, and breaks the rule
   that the view only merges (7.9).

## Decision

1. `cast name triangle` reports, for every pair in a group above `t`, the worst-case chain,
   `d`, the sum of link `d`, `v`, the cap `U`, the slack, and the verdict `hidden` or
   `drift` (SPEC 7.10). `cast name diffs` writes the kept differences of one pair for
   another lab.
2. The check is a report. It does not change a label, a group or a `d`, and it is not an
   exclusion test (record 0015 stays).
3. Without identifiers the cap is `NA`. The estimate `q * d` is printed only when `q` is
   given, and the column says estimate. No default `q` is set, because the measured `q`
   spans 0.03 to 0.57 across sets (lemma; this check).

## Consequences

- A lab can show, for a call that rests on a chain, which part of the gap the chain cannot
  witness. A group whose pairs are `hidden` rests on sites some genome lacks. A group
  whose pairs are `drift` has grown by real accumulated change.
- Federation: the exchange is a few hundred bytes per pair, and it shows the flanks around
  each difference (a privacy cost like record 0016). Raw `d` and `n` are enough for
  nothing: the arithmetic bound is no better than `d` itself.
- The chain shown is the worst case in a large group, so the share of pairs with `v > 0`
  overstates how often a chain that made a cluster is broken. Read it with the
  distinct-middle-genome count in the report.
- Checks: `tests/triangle_check.rs` (known-truth genomes, a diffs-only run, an estimate-only
  run, a refused file, thread independence) and the property tests in
  `src/name_triangle.rs` (`v <= U`, kept identifiers equal the filtered `d`).
- Open: the cap for bracket `d` (record 0009) has no proof. The mechanism that puts holes
  at difference sites (duplicated loci, indels) was shown in Klebsiella by the lemma and
  not here.
